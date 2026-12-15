"""Tiny portable-export fixtures; no real reference, network or scientific rerun."""

import copy
import io
import json
import subprocess
import tempfile
import unittest
import zipfile
from contextlib import redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from recombination.core import run_export as export
from recombination.cli import export_cli as cli
from recombination.core.pipeline_runner import StageError, atomic_json, read_json, file_digest
from recombination.core.artifact_refs import resolve_location
from tests import test_final_results as fixtures


class TestEncoder:
    """Test double storing ZIP bytes; never presented as proof of real 7z encoding."""
    version = "test double"

    def compress(self, staging, run_id, archive, options, emit):
        with zipfile.ZipFile(archive, "w") as target:
            for path in (staging / run_id).rglob("*"):
                if path.is_file():
                    target.write(path, path.relative_to(staging).as_posix())
        emit(phase="Compressing", done=100, total=100, detail="test encoder", status="completed")

    def test(self, archive, emit):
        with zipfile.ZipFile(archive) as source:
            if source.testzip() is not None:
                raise StageError("Bad test archive")


class ExportTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(temp.cleanup)
        self.workspace = Path(temp.name).resolve()

    def fixture(self, **choices):
        helper = fixtures.FinalTests()
        helper.workspace = self.workspace
        path = helper.small(**choices)
        helper.run_pipeline(path)
        context, data = export.open_catalog(path)
        return path, context, data

    def job(self, context, data, selected=None):
        return export.ExportJob.create(context, data, selected or [e["id"] for e in data["files"]],
                                       export.compression_settings(context.runner.stored, 1))

    def test_portable_package_has_exact_selected_payloads_and_no_source_locations(self):
        path, context, data = self.fixture(statistics=True)
        entries = [data["files"][0], data["files"][-1]]
        original = {e["id"]: resolve_location(e["location"], path.parent).read_bytes() for e in entries}
        saved = path.read_bytes()
        job = self.job(context, data, [e["id"] for e in entries])
        result = job.execute(TestEncoder())
        archive = path.parent / result["path"]
        self.assertEqual(file_digest(archive), result["sha256"])
        self.assertEqual(job.path("results.7z.sha256").read_text().split()[0], result["sha256"])
        self.assertFalse(job.path("staging").exists())
        self.assertEqual(path.read_bytes(), saved)
        with zipfile.ZipFile(archive) as source:
            root = data["run_id"] + "/"
            manifest = json.loads(source.read(root + "export_manifest.json"))
            self.assertEqual(set(source.namelist()), {root + export.package_path(e) for e in entries} |
                             {root + "export_manifest.json", root + "README_Export.txt"})
            for e in manifest["files"]:
                self.assertNotIn("location", e)
                self.assertEqual(source.read(root + e["path"]), original[e["id"]])
                self.assertNotIn("..", Path(e["path"]).parts)
            text = json.dumps(manifest)
            self.assertNotIn(str(path.parent), text)
            self.assertNotIn("artifact_id", text)
        for e in entries:
            self.assertEqual(resolve_location(e["location"], path.parent).read_bytes(), original[e["id"]])

    def test_catalog_refuses_stale_config_failed_state_and_modified_index(self):
        path, context, data = self.fixture()
        config = json.loads(path.read_text())
        modified = copy.deepcopy(config)
        modified["run"]["title"] = "changed"
        atomic_json(path, modified)
        with self.assertRaises(StageError):
            export.open_catalog(path)
        atomic_json(path, config)
        state_path = context.runner.path("state.json")
        state = read_json(state_path)
        state["stages"]["S11"]["state"] = "interrupted"
        atomic_json(state_path, state)
        with self.assertRaises(StageError):
            export.open_catalog(path)
        state["stages"]["S11"]["state"] = "completed"
        atomic_json(state_path, state)
        modified = copy.deepcopy(data)
        modified["files"].pop()
        atomic_json(context.runner.path("results.json"), modified)
        with self.assertRaises(StageError):
            export.open_catalog(path)

    def test_interrupt_copy_reuses_valid_files_and_repairs_partial(self):
        _, context, data = self.fixture()
        job, stopped = self.job(context, data), [False]
        first = data["files"][0]
        first_target = job.path("staging/" + data["run_id"] + "/" + export.package_path(first))
        def interrupt(**event):
            if first_target.exists() and event["phase"] == "Copying" and not stopped[0]:
                stopped[0] = True
                raise KeyboardInterrupt
        with self.assertRaises(KeyboardInterrupt):
            job.execute(TestEncoder(), interrupt)
        self.assertEqual(read_json(job.state_path)["status"], "interrupted")
        stamp = first_target.stat().st_mtime_ns
        class CheckEncoder(TestEncoder):
            def compress(inner, *args):
                self.assertEqual(first_target.stat().st_mtime_ns, stamp)
                super().compress(*args)
        job.execute(CheckEncoder())
        self.assertEqual(read_json(job.state_path)["status"], "completed")

    def test_failure_after_copy_repair_corrupt_staging_then_restart_compression(self):
        _, context, data = self.fixture()
        job = self.job(context, data)
        class Fail(TestEncoder):
            def test(self, archive, emit):
                raise StageError("synthetic test failure")
        with self.assertRaises(StageError):
            job.execute(Fail())
        self.assertFalse(job.path("results.7z").exists())
        target = job.path("staging/" + data["run_id"] + "/" + export.package_path(data["files"][0]))
        target.write_bytes(b"corrupt")
        self.assertEqual(len(export.ExportJob.pending(context, data)), 1)
        job.execute(TestEncoder())
        self.assertEqual(export.ExportJob.pending(context, data), [])
        with self.assertRaises(StageError):
            job.execute(TestEncoder())

    def test_unique_exports_and_invalid_selection_without_folder_creation(self):
        _, context, data = self.fixture()
        with self.assertRaises(StageError):
            export.ExportJob.create(context, data, [], {})
        self.assertFalse((context.runner.root / "archive").exists())
        self.assertNotEqual(self.job(context, data).folder, self.job(context, data).folder)

    def test_disk_shortage_and_source_damage_never_publish(self):
        _, context, data = self.fixture()
        job = self.job(context, data)
        with patch.object(export.shutil, "disk_usage", return_value=SimpleNamespace(free=0)):
            with self.assertRaisesRegex(StageError, "space"):
                job.execute(TestEncoder())
        source = resolve_location(data["files"][0]["location"], context.runner.root)
        source.write_bytes(b"bad")
        events = []
        with self.assertRaises(StageError):
            job.execute(TestEncoder(), lambda **e: events.append(e))
        self.assertEqual(events[-1]["status"], "failed")
        self.assertFalse(job.path("results.7z").exists())

    def test_copy_hash_detects_same_size_source_mutation(self):
        _, context, data = self.fixture()
        entry = data["files"][0]
        job = self.job(context, data, [entry["id"]])
        source = resolve_location(entry["location"], context.runner.root)
        original = export.validation.integrity
        def mutate(*args):
            path = original(*args)
            source.write_bytes(b"x" * entry["size"])
            return path
        with patch.object(export.validation, "integrity", side_effect=mutate):
            with self.assertRaisesRegex(StageError, "SHA-256"):
                job.execute(TestEncoder())

    def test_archive_has_all_family_paths_without_collision(self):
        _, context, data = self.fixture(statistics=True, circos=True, cenp_b=True)
        paths = [export.package_path(e) for e in data["files"]]
        self.assertEqual(len(paths), len(set(p.casefold() for p in paths)))
        self.assertEqual({e["producer_stage"] for e in data["files"]}, {"S05", "S07", "S08", "S09", "S10"})
        result = self.job(context, data).execute(TestEncoder())
        folders = {"S05": lambda e: "d3u/" + e["family"], "S07": lambda e: "d3u/statistics",
                   "S08": lambda e: "circos/" + e["family"], "S09": lambda e: "cenp_b/tables",
                   "S10": lambda e: "cenp_b/" + ("individual" if e["family"] == "individual" else "panels")}
        expected = {data["run_id"] + "/" + folders[e["producer_stage"]](e) + "/" + e["name"]
                    for e in data["files"]}
        with zipfile.ZipFile(context.runner.root / result["path"]) as archive:
            payloads = {name for name in archive.namelist() if not name.endswith(("export_manifest.json", "README_Export.txt"))}
            self.assertEqual(payloads, expected)
            for entry in data["files"]:
                self.assertEqual(export.package_path(entry), folders[entry["producer_stage"]](entry) + "/" + entry["name"])
            panel = data["run_id"] + "/circos/panel/"
            self.assertIn(panel + "genome_density_total.png", payloads)
            self.assertIn(panel + "genome_density_total.jpg", payloads)

    def test_selected_filename_collisions_fail_before_allocation_or_copy(self):
        _, context, data = self.fixture()
        first = data["files"][0]
        for name in (first["name"], first["name"].upper()):
            with self.subTest(name=name):
                other = {**first, "id": "f" * 24, "name": name}
                catalog = {**data, "files": [first, other]}
                with self.assertRaisesRegex(StageError, "filename collision"):
                    self.job(context, catalog)
                self.assertFalse((context.runner.root / "archive").exists())
        # A collision in unselected files does not block a valid subset.
        job = self.job(context, catalog, [first["id"]])
        state = read_json(job.state_path)
        state["selected"] = [first["id"], other["id"]]
        atomic_json(job.state_path, state)
        with self.assertRaisesRegex(StageError, "filename collision"):
            job.execute(TestEncoder())
        self.assertFalse(job.path("staging").exists())
        # Identical filenames in separate categories remain independent.
        export.validate_package_paths([first, {**other, "family": "paired"}])

    def test_old_layout_exports_are_preserved_but_not_resumed(self):
        _, context, data = self.fixture()
        job = self.job(context, data)
        state = read_json(job.state_path)
        state["contract"] = "portable-results-v1"
        atomic_json(job.state_path, state)
        old = job.path("staging/" + data["run_id"] + "/d3u/occurrences/" + data["files"][0]["id"] + "/old.csv")
        old.parent.mkdir(parents=True)
        old.write_bytes(b"old staging")
        self.assertEqual(export.ExportJob.pending(context, data), [])
        with self.assertRaises(StageError):
            job.execute(TestEncoder())
        self.assertEqual(old.read_bytes(), b"old staging")
        self.assertEqual(read_json(job.state_path), state)
        new = self.job(context, data)
        new.execute(TestEncoder())
        self.assertEqual(old.read_bytes(), b"old staging")

    def test_unexpected_staged_files_are_refused(self):
        _, context, data = self.fixture()
        job = self.job(context, data)
        rogue = job.path("staging/" + data["run_id"] + "/unselected.txt")
        rogue.parent.mkdir(parents=True)
        rogue.write_text("never export")
        with self.assertRaisesRegex(StageError, "Unexpected files"):
            job.execute(TestEncoder())

    def test_real_7zip_if_available(self):
        try:
            executable, version = export.find_7zip()
        except StageError:
            self.skipTest("7-Zip CLI unavailable; mocked tests do not establish 7z interoperability")
        _, context, data = self.fixture()
        job = self.job(context, data)
        result = job.execute(export.SevenZip(executable, version))
        out = self.workspace / "extracted"
        subprocess.run([executable, "x", "-o" + str(out), str(context.runner.root / result["path"])],
                       check=True, capture_output=True)
        for e in data["files"]:
            self.assertEqual(file_digest(out / data["run_id"] / export.package_path(e)), e["sha256"])

    def test_shared_cache_export_keeps_cached_bytes_and_input_unchanged(self):
        from recombination.reference.reference_demo import create_demo
        _, path = create_demo(self.workspace)
        config = read_json(path)
        config["outputs"].update(statistics=False, circos=False, dpi=24)
        config["optional_analyses"]["cenp_b"] = False
        config["execution"]["max_workers"] = 1
        atomic_json(path, config)
        helper = fixtures.FinalTests()
        helper.run_pipeline(path)
        context, data = export.open_catalog(path)
        self.assertTrue(all(isinstance(e["location"], dict) for e in data["files"]))
        before = context.runner.cache.status()
        saved = path.read_bytes()
        with patch.object(fixtures.d3u, "scan_sequence", side_effect=AssertionError("no analysis")):
            result = self.job(context, data).execute(TestEncoder())
        self.assertEqual(path.read_bytes(), saved)
        self.assertEqual(context.runner.cache.status(), before)
        with zipfile.ZipFile(path.parent / result["path"]) as archive:
            for entry in data["files"]:
                self.assertEqual(archive.read(data["run_id"] + "/" + export.package_path(entry)),
                                 resolve_location(entry["location"], path.parent).read_bytes())

    def test_cli_export_override_cancel_missing_tool_and_recovery(self):
        from recombination.cli.config_cli import main
        from recombination.core.project_paths import PROJECT_ROOT
        path, context, data = self.fixture()
        args = ["--workspace", self.workspace.relative_to(PROJECT_ROOT).as_posix(), "export", data["run_id"], "--workers", "1"]
        with redirect_stdout(io.StringIO()), patch.object(export, "find_7zip", return_value=("7z", "fake")), \
             patch.object(export, "SevenZip", return_value=TestEncoder()), patch.object(cli, "selection_dialog", return_value=None):
            self.assertEqual(main(args), 0)
        self.assertFalse((path.parent / "archive").exists())
        with redirect_stdout(io.StringIO()), patch.object(export, "find_7zip", side_effect=StageError("Install 7-Zip")), \
             patch.object(cli, "selection_dialog", side_effect=AssertionError("tool check comes first")), \
             patch("sys.stderr", new=io.StringIO()):
            self.assertEqual(main(args), 1)
        with redirect_stdout(io.StringIO()), patch.object(export, "find_7zip", return_value=("7z", "fake")), \
             patch.object(export, "SevenZip", return_value=TestEncoder()), \
             patch.object(cli, "selection_dialog", return_value=[data["files"][0]["id"]]):
            self.assertEqual(main(args), 0)
        job = self.job(context, data)
        with redirect_stdout(io.StringIO()), patch.object(export, "find_7zip", return_value=("7z", "fake")), \
             patch.object(export, "SevenZip", return_value=TestEncoder()), \
             patch.object(cli, "choice", return_value=1), \
             patch.object(cli, "selection_dialog", side_effect=AssertionError("resume selection is durable")):
            self.assertEqual(main(args), 0)
        self.assertEqual(read_json(job.state_path)["status"], "completed")

    def test_saved_copy_and_final_hash_progress_end_at_100_percent(self):
        _, context, data = self.fixture()
        events = []
        self.job(context, data).execute(TestEncoder(), lambda **e: events.append(e))
        for phase in ("Checking sources", "Checking saved copies", "Copying", "Hashing archive", "Export ready"):
            event = [e for e in events if e["phase"] == phase][-1]
            self.assertEqual(event["status"], "completed")
            self.assertEqual(event["done"], event["total"])


class ExportDialogTests(unittest.TestCase):
    def entries(self):
        return [{"id": str(n), "name": "f%d.csv" % n, "size": n, "format": "csv",
                 "producer_stage": "S05", "family": "occurrences"} for n in range(1, 7)]

    def catalog(self):
        return {"run_id": "test", "files": self.entries(), "provenance": {"configuration": {
            "run": {"title": ""}, "reference": {"species": "Homo sapiens", "assembly": "hs1"}}}}

    def test_indices_ranges_names_and_atomic_errors(self):
        entries = self.entries()
        self.assertEqual(cli.parse_selection("1,3-5,f6.csv", entries), {"1", "3", "4", "5", "6"})
        self.assertEqual(cli.parse_selection("", entries), set())
        for invalid in ("1,9", "2-1", "0", "f0.csv", "1,", "-1"):
            with self.assertRaises(ValueError):
                cli.parse_selection(invalid, entries)
        entries[-1]["name"] = entries[0]["name"]
        with self.assertRaises(ValueError):
            cli.parse_selection("f1.csv", entries)

    def test_all_skips_groups_and_requires_review(self):
        answers = iter(["1", "1"])
        text = io.StringIO()
        with redirect_stdout(text):
            selected = cli.selection_dialog(self.catalog(), lambda _: next(answers))
        self.assertEqual(len(selected), 6)
        self.assertNotIn("[1/5]", text.getvalue())
        self.assertIn("REVIEW EXPORT", text.getvalue())

    def test_cancel_and_empty_selection(self):
        with redirect_stdout(io.StringIO()):
            self.assertIsNone(cli.selection_dialog(self.catalog(), lambda _: "3"))
            answers = iter(["2", "2", "1", "3"])
            self.assertIsNone(cli.selection_dialog(self.catalog(), lambda _: next(answers)))

    def test_edit_preserves_other_files_and_invalid_leaf_reprompts(self):
        answers = iter(["1", "2", "1", "3", "3", "99", "1,3", "1"])
        with redirect_stdout(io.StringIO()):
            selected = cli.selection_dialog(self.catalog(), lambda _: next(answers))
        self.assertEqual(set(selected), {"1", "3"})

    def test_compression_limits_and_no_config_change(self):
        config = {"execution": {"max_workers": 7, "stage_workers": {}}}
        old = copy.deepcopy(config)
        with patch.object(export, "cpu_capacity", return_value=4):
            self.assertEqual(export.compression_settings(config)["threads"], 4)
            self.assertEqual(export.compression_settings(config, 1)["threads"], 1)
        self.assertEqual(config, old)
        for value in (0, -1, True, 1.5):
            with self.assertRaises(StageError):
                export.compression_settings(config, value)

    def test_missing_tool_actionable_and_no_folders(self):
        with patch.object(export.shutil, "which", return_value=None), patch.object(Path, "is_file", return_value=False):
            with self.assertRaisesRegex(StageError, "Install 7-Zip"):
                export.find_7zip()

    def test_tool_progress_success_failure_interrupt_and_exact_options(self):
        for code in (0, 2):
            process = SimpleNamespace(stdout=io.BytesIO(b" 12%\b\b\b\b 87%\r"), wait=lambda: code, poll=lambda: code)
            events = []
            with patch.object(export.subprocess, "Popen", return_value=process) as popen:
                tool = export.SevenZip("7z", "test")
                if code:
                    with self.assertRaises(StageError):
                        tool.compress(Path("."), "run", Path("result.7z"), {"threads": 3}, lambda **e: events.append(e))
                else:
                    tool.compress(Path("."), "run", Path("result.7z"), {"threads": 3}, lambda **e: events.append(e))
                args = popen.call_args.args[0]
                for option in ("-m0=LZMA2", "-mx=9", "-md=64m", "-ms=1g", "-mmt=3"):
                    self.assertIn(option, args)
            self.assertEqual(events[-1]["status"], "failed" if code else "completed")
            self.assertEqual(events[-1]["done"], 87 if code else 100)
        stream = unittest.mock.Mock()
        stream.read.side_effect = KeyboardInterrupt
        process = unittest.mock.Mock(stdout=stream)
        process.poll.return_value = None
        with patch.object(export.subprocess, "Popen", return_value=process):
            with self.assertRaises(KeyboardInterrupt):
                tool.test(Path("result.7z"), lambda **_: None)
        process.terminate.assert_called_once()


if __name__ == "__main__":
    unittest.main()
