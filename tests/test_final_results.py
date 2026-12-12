"""S11 acceptance on tiny local fixtures and low-resolution images only."""

import copy
import io
import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from recombination.core import final_results as final, deliverable_validation as validation
from recombination.core.pipeline_runner import Runner, Context, atomic_json, StageError, read_json
from recombination.core.pipeline_stages import reference_stages_for
from recombination.core.artifact_refs import resolve_location
from recombination.config import run_config as rc
from recombination.analysis import d3u_pipeline as d3u, d3u_statistics as stats, cenp_b_analysis as cenp
from recombination.analysis import cenp_b_render, circos_render
from recombination.reference.reference_demo import create_demo
from tests import test_d3u_pipeline as fixtures
from tests.test_cenp_b_analysis import HIT


class FinalTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name).resolve()

    def small(self, *, tables=True, statistics=False, circos=False, cenp_b=False, sequences=None):
        helper = fixtures.D3UTests()
        helper.workspace = self.workspace
        path = helper.small_run(sequences or {"chr1": "ATATATNN" + HIT, "chr2": "N" * 25, "chrM": "ATATAT"}, ["(AT)3", "(TA)3"])
        config = rc.load_config(path)
        config["outputs"].update(d3u_tables=tables, statistics=statistics, circos=circos, dpi=24, formats=["png", "jpg"])
        config["optional_analyses"]["cenp_b"] = cenp_b
        config["analysis"]["bin_size_bp"] = 20
        config["execution"] = {"max_workers": 1, "stage_workers": {}}
        atomic_json(path, config)
        return path

    def run_pipeline(self, path, *, code=0, on_event=None, overrides=None, strict=False):
        events = []
        def capture(event):
            events.append(event)
            if on_event:
                on_event(event)
        runner = Runner(path, lambda c: reference_stages_for(c, path.parent), on_event=capture,
                        execution_overrides=overrides or {"max_workers": 1}, verify_inputs=strict)
        self.assertEqual(runner.run(), code, runner.state)
        return runner, events

    def index(self, path):
        return read_json(path.parent / "output/results.json")

    def context(self, runner):
        return Context(runner, next(s for s in runner.stages if s.id == "S11"), runner.state["stages"]["S11"]["signature"])

    def test_requested_branches_complete_and_have_exact_delivery_families(self):
        cases = [({"tables": True}, {"S05"}),
                 ({"tables": False, "statistics": True}, {"S07"}),
                 ({"tables": False, "circos": True}, {"S08"}),
                 ({"tables": False, "cenp_b": True}, {"S09", "S10"}),
                 ({"tables": True, "statistics": True, "circos": True, "cenp_b": True}, {"S05", "S07", "S08", "S09", "S10"})]
        for choices, stages in cases:
            with self.subTest(choices=choices):
                path = self.small(**choices)
                runner, _ = self.run_pipeline(path)
                data = self.index(path)
                self.assertEqual({e["producer_stage"] for e in data["files"]}, stages)
                self.assertEqual(data["contract"], final.CONTRACT)
                self.assertEqual(runner.state["summary"]["exit_code"], 0)
                for e in data["files"]:
                    artifact = resolve_location(e["location"], path.parent)
                    self.assertEqual(artifact.name, e["name"])
                    self.assertEqual(artifact.stat().st_size, e["size"])
                    self.assertEqual(len(e["sha256"]), 64)
                    self.assertNotIn(e["format"], {"json"})
                self.assertTrue(data["publication"]["requires_completed_state"])
                receipt = read_json(path.parent / data["publication"]["completion_receipt"])
                self.assertEqual(receipt["signature"], data["publication"]["signature"])
                self.assertTrue({"results.json", "README_Results.txt"}.issubset({runner.artifact_name(a) for a in receipt["artifacts"]}))
                self.assertNotIn(str(path.parent), json.dumps(data))

    def test_effective_overrides_refresh_only_report_and_preserve_input(self):
        path = self.small(statistics=True)
        first, _ = self.run_pipeline(path)
        saved = path.read_bytes()
        old_signature = first.state["stages"]["S11"]["signature"]
        with patch.object(validation, "validate_format", side_effect=AssertionError("reuse format checks")), \
             patch.object(d3u, "scan_sequence", side_effect=AssertionError("no extraction")), \
             patch.object(stats, "build_statistics", side_effect=AssertionError("no statistics")):
            runner, _ = self.run_pipeline(path, overrides={"max_workers": 2, "S04": 1})
        self.assertEqual(path.read_bytes(), saved)
        self.assertNotEqual(runner.state["stages"]["S11"]["signature"], old_signature)
        runtime = self.index(path)["provenance"]["runtime"]
        self.assertEqual(runtime["execution"]["max_workers"], 2)
        self.assertEqual(runtime["effective_stage_limits"]["S04"], 1)
        text = (path.parent / "output/README_Results.txt").read_text()
        bh = next(line for line in text.splitlines() if line.startswith("BH correction"))
        self.assertIn("D3U Poisson", bh)
        self.assertNotIn("colony", bh.lower())
        self.assertNotIn("empirical", bh.lower())
        self.assertNotIn("article", bh.lower())
        manifest = read_json(path.parent / "output/run_manifest.json")
        self.assertEqual(manifest["execution"], runtime["execution"])
        self.assertEqual(manifest["provenance"], self.index(path)["provenance"])

    def test_output_toggle_drops_old_entries_without_deleting_valid_science(self):
        path = self.small(statistics=True)
        self.run_pipeline(path)
        occurrence = next(e for e in self.index(path)["files"] if e["family"] == "occurrences")
        old_file = resolve_location(occurrence["location"], path.parent)
        config = rc.load_config(path)
        config["outputs"]["d3u_tables"] = False
        atomic_json(path, config)
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("reuse")):
            self.run_pipeline(path)
        self.assertEqual({e["producer_stage"] for e in self.index(path)["files"]}, {"S07"})
        self.assertTrue(old_file.is_file())

    def test_interrupt_at_validation_report_and_publication_then_resume(self):
        for stop_name in ("validation", "report", "publication"):
            with self.subTest(stop_name=stop_name):
                path = self.small(statistics=True)
                original, stopped = Context.unit, [False]
                def stop(context, name, *args, **kwargs):
                    match = name.startswith("validate-") if stop_name == "validation" else name == stop_name
                    if context.stage.id == "S11" and match and not stopped[0]:
                        if stop_name != "validation" or len(context.runner.state["stages"]["S05"]["artifacts"]) > 0:
                            stopped[0] = True
                            raise KeyboardInterrupt
                    return original(context, name, *args, **kwargs)
                with patch.object(Context, "unit", stop):
                    runner, _ = self.run_pipeline(path, code=130)
                self.assertEqual(runner.state["stages"]["S11"]["state"], "interrupted")
                self.assertFalse((path.parent / "output/results.json").exists())
                with patch.object(d3u, "scan_sequence", side_effect=AssertionError("no extraction")), \
                     patch.object(stats, "build_statistics", side_effect=AssertionError("no testing")):
                    self.run_pipeline(path)

    def test_publication_failure_has_no_success_and_repairs_from_common_receipt(self):
        path = self.small()
        original = final.atomic_text
        def fail(target, text):
            if target == path.parent / "output/README_Results.txt":
                raise OSError("synthetic publication failure")
            return original(target, text)
        with patch.object(final, "atomic_text", fail):
            runner, _ = self.run_pipeline(path, code=1)
        self.assertEqual(runner.state["stages"]["S11"]["state"], "failed")
        self.assertTrue((path.parent / "output/results.json").is_file())
        self.assertFalse((path.parent / "output/README_Results.txt").is_file())
        with patch.object(final, "build_results", side_effect=AssertionError("reuse common receipt")):
            self.run_pipeline(path)
        self.assertTrue((path.parent / "output/README_Results.txt").is_file())

    def test_file_changes_after_upstream_validation_fail_then_producer_repairs(self):
        path = self.small()
        self.run_pipeline(path)
        old_index = (path.parent / "output/results.json").read_bytes()
        victim = resolve_location(self.index(path)["files"][0]["location"], path.parent)
        def corrupt(event):
            if event["stage_id"] == "S11" and event["action"] == "START":
                victim.write_text("corrupt")
        # A report-only setting changes the final signature but not scientific inputs.
        config = rc.load_config(path)
        config["run"]["title"] = "Changed title"
        atomic_json(path, config)
        runner, events = self.run_pipeline(path, code=1, on_event=corrupt)
        self.assertEqual(runner.state["stages"]["S11"]["state"], "failed")
        self.assertEqual((path.parent / "output/results.json").read_bytes(), old_index)
        self.assertTrue(any("integrity" in e["reason"] for e in events if e["stage_id"] == "S11" and e["action"] == "FAILED"))
        self.run_pipeline(path)
        self.assertEqual(self.index(path)["provenance"]["configuration"]["run"]["title"], "Changed title")

    def test_escaping_unregistered_refs_and_forbidden_table_fields_are_rejected(self):
        path = self.small()
        runner, _ = self.run_pipeline(path)
        context = self.context(runner)
        entry = copy.deepcopy(self.index(path)["files"][0])
        for value in ("../../outside.csv", "C:/private/outside.csv", "input/genome/small.fa"):
            changed = {**entry, "location": value}
            with self.assertRaises(StageError):
                validation.registered(context, "S05", value, entry["family"])
            if value != "input/genome/small.fa":
                with self.assertRaises(StageError):
                    validation.integrity(context, changed)
        bad = self.workspace / "bad.csv"
        bad.write_text(",".join(d3u.COLUMNS + ["Colony_Index"]) + "\n")
        with self.assertRaisesRegex(StageError, "schema"):
            validation.validate_format(context, rc.load_config(path), entry, bad)

    def test_empty_results_and_intentional_no_figures_are_successful(self):
        path = self.small(tables=False, statistics=True, sequences={"chr1": "N" * 25})
        self.run_pipeline(path)
        significant = next(e for e in self.index(path)["files"] if e["family"] == "significant")
        self.assertTrue(significant["empty"])
        self.assertTrue(any("No significant" in n for n in self.index(path)["notes"]))
        path = self.small(tables=False, statistics=True, circos=True, sequences={"chrM": "ATATAT"})
        (path.parent / "input/bands.tsv").write_text("chrM\t0\t6\tq1\tgneg\n")
        self.run_pipeline(path)
        self.assertFalse(any(e["producer_stage"] == "S08" for e in self.index(path)["files"]))
        self.assertTrue(any("No nuclear" in n for n in self.index(path)["notes"]))

    def test_shared_refs_without_copies_and_same_run_reuse(self):
        _, path = create_demo(self.workspace)
        config = rc.load_config(path)
        config["outputs"].update(statistics=False, circos=False, dpi=24)
        config["optional_analyses"]["cenp_b"] = False
        config["execution"]["max_workers"] = 1
        atomic_json(path, config)
        runner, _ = self.run_pipeline(path)
        self.assertTrue(all(isinstance(e["location"], dict) for e in self.index(path)["files"]))
        self.assertFalse(list((path.parent / "output/pipeline/S11").rglob("*.csv")))
        size = runner.cache.status()["object_bytes"]
        with patch.object(validation, "validate_format", side_effect=AssertionError("reuse")), \
             patch.object(d3u, "scan_sequence", side_effect=AssertionError("reuse")):
            runner, events = self.run_pipeline(path)
        self.assertEqual(runner.cache.status()["object_bytes"], size)
        self.assertTrue(any(e["stage_id"] == "S11" and e["action"] == "SKIP" for e in events))
        self.assertNotIn(str(path.parent), (path.parent / "output/README_Results.txt").read_text())

    def test_jpg_only_exports_and_grouped_console_progress(self):
        from recombination.cli.d3u_progress import D3UConsole
        from contextlib import redirect_stdout
        path = self.small(tables=False, cenp_b=True)
        config = rc.load_config(path)
        config["outputs"]["formats"] = ["jpg"]
        atomic_json(path, config)
        _, events = self.run_pipeline(path)
        images = [e for e in self.index(path)["files"] if e["producer_stage"] == "S10"]
        self.assertTrue(images)
        self.assertEqual({e["format"] for e in images}, {"jpg"})
        event = next(e for e in events if e["stage_id"] == "S11" and e["action"] == "D3U_END")
        self.assertEqual(event["d3u_batch"]["done"], len(self.index(path)["files"]))
        with redirect_stdout(io.StringIO()) as output:
            D3UConsole().render(event)
        self.assertIn("Validated requested deliverables", output.getvalue().splitlines()[0])
        self.assertNotIn("%", output.getvalue().splitlines()[1])

    def test_whole_S11_reuse_still_checks_changed_deliverables(self):
        path = self.small()
        self.run_pipeline(path)
        victim = resolve_location(self.index(path)["files"][0]["location"], path.parent)
        original = final.finish_results
        def changed_before_publication(context, config, receipt):
            victim.unlink()
            return original(context, config, receipt)
        with patch.object(final, "finish_results", changed_before_publication), \
             patch.object(final, "build_results", side_effect=AssertionError("reuse common receipt")):
            runner, _ = self.run_pipeline(path, code=1)
        self.assertEqual(runner.state["stages"]["S11"]["state"], "failed")
        self.run_pipeline(path)

    def test_new_run_uses_shared_science_but_its_own_final_provenance(self):
        def demo():
            _, path = create_demo(self.workspace)
            config = rc.load_config(path)
            config["outputs"].update(statistics=False, circos=False, dpi=24)
            config["optional_analyses"]["cenp_b"] = False
            config["execution"]["max_workers"] = 1
            atomic_json(path, config)
            return path
        first = demo()
        runner, _ = self.run_pipeline(first)
        size = runner.cache.status()["object_bytes"]
        second = demo()
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("shared extraction")):
            runner, _ = self.run_pipeline(second)
        self.assertEqual(runner.cache.status()["object_bytes"], size)
        self.assertNotEqual(self.index(first)["run_id"], self.index(second)["run_id"])
        self.assertEqual([e["location"] for e in self.index(first)["files"]],
                         [e["location"] for e in self.index(second)["files"]])
        self.assertIn(second.parent.name, (second.parent / "output/README_Results.txt").read_text())
        self.assertFalse(list((second.parent / "output/pipeline/S11").rglob("*.csv")))


if __name__ == "__main__":
    unittest.main()
