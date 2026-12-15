"""Shared-cache acceptance uses fixed tiny genomes and loopback HTTP only."""

import copy
import gzip
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from contextlib import redirect_stdout
from http.server import ThreadingHTTPServer
from pathlib import Path
from unittest.mock import patch

from recombination.core.shared_cache import SharedCache, CacheError, validate_reference
from recombination.core.artifact_refs import resolve_location
from recombination.core.pipeline_runner import Runner, atomic_json, read_json
from tests.pipeline_scope import stages_through_s10 as reference_stages_for
from recombination.reference.reference_demo import create_demo
from recombination.reference.cache_policy import PROFILE_VERSION
from recombination.config import run_config as rc
from recombination.cli import config_cli
from tests.test_reference_preparation import HTTPFixture
from recombination.reference.reference_sources import ASSEMBLIES


def concurrent_builder(workspace):
    cache = SharedCache(Path(workspace))
    def produce(folder):
        with (Path(workspace) / "builds.txt").open("a") as target:
            target.write("built\n")
        time.sleep(0.3)
        (folder / "data.txt").write_text("shared", encoding="utf-8")
        return ["data.txt"]
    cache.unit({"test": "same-recipe"}, produce, lambda paths: paths[0].read_text() == "shared")


class SharedCacheTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name)
        self.events = []

    def demo(self):
        return create_demo(self.workspace)[1]

    def run_pipeline(self, path, strict=False):
        runner = Runner(path, lambda c: reference_stages_for(c, path.parent),
                        on_event=self.events.append, verify_inputs=strict, execution_overrides={"max_workers": 1})
        code = runner.run()
        self.assertIn(code, (3, 130), runner.state)
        return runner

    def test_two_default_runs_share_all_reference_stages_without_processing(self):
        first, second = self.demo(), self.demo()
        self.run_pipeline(first)
        with patch("recombination.reference.reference_preparation.fasta_parts", side_effect=AssertionError("must not scan")):
            runner = self.run_pipeline(second)
        self.assertEqual(runner.state["summary"]["reused"], 5)
        self.assertTrue(all(runner.state["stages"][stage]["storage"] == "cache" for stage in ("S01", "S02", "S03", "S04", "S05")))
        left, right = rc.load_config(first), rc.load_config(second)
        self.assertEqual(left["reference"]["source"], right["reference"]["source"])
        self.assertEqual(left["reference"]["cytobands"], right["reference"]["cytobands"])
        self.assertFalse(any((second.parent / "output/pipeline/S02").glob("**/*.fa")))
        cache = SharedCache(self.workspace)
        for path in (cache.root / "artifacts").rglob("*.json"):
            text = path.read_text(encoding="utf-8")
            self.assertNotIn(str(self.workspace), text)
            self.assertNotIn(left["run"]["id"], text)
            self.assertNotIn(right["run"]["id"], text)

    def test_same_run_reuses_cache_and_keeps_input_bytes_stable(self):
        path = self.demo()
        self.run_pipeline(path)
        before = path.read_bytes()
        second = self.run_pipeline(path)
        self.assertEqual(second.state["summary"]["reused"], 6)
        self.assertEqual(path.read_bytes(), before)

    def test_custom_figure_dpi_preserves_reference_cache_hits(self):
        self.run_pipeline(self.demo())
        path = self.demo()
        config = rc.load_config(path)
        config["outputs"]["dpi"] = 300
        atomic_json(path, config)
        runner = self.run_pipeline(path)
        self.assertEqual(runner.state["summary"]["reused"], 5)

    def test_equivalent_chromosome_aliases_share_the_same_default_result(self):
        self.run_pipeline(self.demo())
        path = self.demo()
        config = rc.load_config(path)
        config["chromosomes"] = ["chr01", "chr02", "chrM"]
        atomic_json(path, config)
        self.assertEqual(self.run_pipeline(path).state["summary"]["reused"], 5)

    def test_custom_chromosomes_are_private_and_cannot_mutate_cache(self):
        original = self.demo()
        self.run_pipeline(original)
        shared = rc.load_config(original)["reference"]["source"]["location"]
        shared_file = resolve_location(shared, original.parent) / "chr1.fa"
        before = shared_file.read_bytes()
        path = self.demo()
        config = rc.load_config(path)
        config["chromosomes"] = ["chr1"]
        atomic_json(path, config)
        runner = self.run_pipeline(path)
        config = rc.load_config(path)
        self.assertNotIn("storage", runner.state["stages"]["S02"])
        self.assertIsInstance(config["reference"]["source"]["location"], str)
        private_file = path.parent / config["reference"]["source"]["location"] / "chr1.fa"
        private_file.write_text(">chr1\nTTTTTTTTTT\n")
        self.assertEqual(shared_file.read_bytes(), before)

    def test_custom_annotation_uses_private_s03_and_shared_genome(self):
        self.run_pipeline(self.demo())
        path = self.demo()
        config = rc.load_config(path)
        bands = path.parent / "input/custom.tsv"
        bands.write_text("chr1\t0\t10\tp1\tacen\nchr2\t0\t8\tp1\tacen\n")
        config["reference"]["cytobands"] = {"kind": "local", "location": "input/custom.tsv"}
        atomic_json(path, config)
        runner = self.run_pipeline(path)
        self.assertEqual(runner.state["summary"]["reused"], 4)
        self.assertNotIn("storage", runner.state["stages"]["S03"])

    def test_cache_off_keeps_all_generated_outputs_in_run(self):
        path = self.demo()
        config = rc.load_config(path)
        config["cache"]["mode"] = "off"
        atomic_json(path, config)
        runner = self.run_pipeline(path)
        self.assertFalse((self.workspace / "cache").exists())
        self.assertTrue(all(a.get("storage") != "cache" for s in runner.state["stages"].values() for a in s.get("artifacts", [])))

    def test_bad_cache_member_and_path_escape_rejected(self):
        for member in ("../data", "input/../data", "/etc/passwd", "C:/data"):
            with self.subTest(member=member), self.assertRaises(ValueError):
                validate_reference({"storage": "cache", "artifact_id": "a" * 64, "member": member})
        for key in ("../run", "xyz", "a" * 65):
            with self.assertRaises(ValueError):
                SharedCache(self.workspace).lookup(key)

    def test_cached_config_validates_and_relocation_keeps_references(self):
        path = self.demo()
        self.run_pipeline(path)
        rc.validate_config(rc.load_config(path), path)
        self.assertEqual(rc.prerequisite_issues(rc.validate_config(rc.load_config(path), path), path), [])
        moved = self.workspace / "relocated"
        shutil.copytree(self.workspace / "cache", moved / "cache")
        shutil.copytree(path.parent, moved / path.parent.name)
        destination = moved / path.parent.name / "input.json"
        self.assertEqual(self.run_pipeline(destination).state["summary"]["reused"], 6)

    def test_corruption_repaired_and_strict_verification_detects_preserved_metadata(self):
        path = self.demo()
        self.run_pipeline(path)
        source = rc.load_config(path)["reference"]["source"]["location"]
        fasta = resolve_location(source, path.parent) / "chr1.fa"
        stat = fasta.stat()
        fasta.write_bytes(b">chr1\nTTTTTTTTTT\n")
        os.utime(fasta, ns=(stat.st_atime_ns, stat.st_mtime_ns))
        runner = self.run_pipeline(path, strict=True)
        self.assertEqual(runner.state["stages"]["S03"]["state"], "completed")
        self.assertEqual(resolve_location(rc.load_config(path)["reference"]["source"]["location"], path.parent).joinpath("chr1.fa").read_bytes(), b">chr1\nACGTacgtNN\n")

    def test_deduplication_across_different_recipes_and_no_cache_cleanup(self):
        cache = SharedCache(self.workspace)
        def produce(folder):
            (folder / "x.txt").write_text("same bytes")
            return ["x.txt"]
        cache.unit({"version": 1}, produce, lambda paths: True)
        cache.unit({"version": 2}, produce, lambda paths: True)
        self.assertEqual(cache.status()["objects"], 1)
        self.assertFalse(cache.status()["automatic_cleanup"])

    def test_two_processes_build_one_shared_artifact(self):
        code = "import sys; from tests.test_shared_cache import concurrent_builder; concurrent_builder(sys.argv[1])"
        children = [subprocess.Popen([sys.executable, "-c", code, str(self.workspace)], stdout=subprocess.PIPE, stderr=subprocess.PIPE) for _ in range(2)]
        for child in children:
            output, error = child.communicate(timeout=30)
            self.assertEqual(child.returncode, 0, error.decode())
        self.assertEqual((self.workspace / "builds.txt").read_text().splitlines(), ["built"])

    def test_failed_or_interrupted_publication_never_looks_complete(self):
        cache = SharedCache(self.workspace)
        recipe = {"case": "interrupt"}
        def fail(folder):
            (folder / "partial.txt").write_text("partial")
            raise KeyboardInterrupt()
        with self.assertRaises(KeyboardInterrupt):
            cache.unit(recipe, fail, lambda paths: True)
        self.assertIsNone(cache.lookup(cache.key(recipe)))
        def success(folder):
            (folder / "complete.txt").write_text("complete")
            return ["complete.txt"]
        cache.unit(recipe, success, lambda paths: True)
        self.assertIsNotNone(cache.lookup(cache.key(recipe)))

    def test_deleted_run_does_not_remove_shared_data(self):
        path = self.demo()
        self.run_pipeline(path)
        reference = rc.load_config(path)["reference"]["source"]["location"]
        # Delete only this exact temporary run after confirming workspace containment.
        self.assertEqual(path.parent.parent, self.workspace)
        shutil.rmtree(path.parent)
        cache = SharedCache(self.workspace)
        self.assertTrue(cache.resolve(reference).is_dir())

    def test_schema3_remains_supported_and_does_not_require_migration(self):
        config, path = rc.new_template(self.workspace)
        config["schema_version"] = 3
        config.pop("cache")
        rc.save_new_config(config, path)
        self.assertEqual(rc.load_config(path), config)
        rc.validate_config(config, path)

    def test_cache_status_is_read_only_for_empty_workspace(self):
        with patch.object(config_cli, "PROJECT_ROOT", self.workspace), redirect_stdout(io.StringIO()) as console:
            self.assertEqual(config_cli.main(["--workspace", ".", "cache", "status"]), 0)
        self.assertIn("0 objects", console.getvalue())
        self.assertFalse((self.workspace / "cache").exists())

    def test_fast_screen_avoids_rehash_and_strict_mode_rehashes(self):
        from recombination.core.pipeline_runner import file_digest
        cache = SharedCache(self.workspace)
        recipe = {"test": "integrity-policy"}
        def produce(folder):
            (folder / "data.txt").write_text("verified bytes")
            return ["data.txt"]
        cache.unit(recipe, produce, lambda paths: True)
        fast = SharedCache(self.workspace, checksum=lambda path: self.fail("unchanged cache unexpectedly rehashed"))
        self.assertIsNotNone(fast.lookup(cache.key(recipe)))
        checked = []
        strict = SharedCache(self.workspace, strict=True, checksum=lambda path: (checked.append(path), file_digest(path))[1])
        self.assertIsNotNone(strict.lookup(cache.key(recipe)))
        self.assertTrue(checked)

    def test_reusing_runner_after_disabling_cache_keeps_new_outputs_private(self):
        path = self.demo()
        runner = self.run_pipeline(path)
        config = rc.load_config(path)
        config["cache"]["mode"] = "off"
        atomic_json(path, config)
        self.assertEqual(runner.run(), 3)
        self.assertTrue(all(a.get("storage") != "cache" for s in runner.state["stages"].values() for a in s.get("artifacts", [])))

    def test_invalid_stage_record_is_rebuilt_from_valid_cached_units(self):
        path = self.demo()
        runner = self.run_pipeline(path)
        key = runner.state["stages"]["S02"]["signature"]
        stage_file = runner.cache.path("artifacts/%s/stage.json" % key)
        data = read_json(stage_file)
        data["artifacts"] = "invalid"
        atomic_json(stage_file, data)
        repaired = self.run_pipeline(self.demo())
        self.assertEqual(repaired.state["stages"]["S03"]["state"], "completed")

    def test_redirected_cache_root_is_rejected(self):
        with patch("recombination.core.shared_cache.contained_path", return_value=self.workspace / "another-run"):
            with self.assertRaises(CacheError):
                SharedCache(self.workspace)

    def test_manifest_cannot_reference_another_run(self):
        cache = SharedCache(self.workspace)
        recipe = {"test": "traversal"}
        def produce(folder):
            (folder / "x.txt").write_text("safe")
            return ["x.txt"]
        cache.unit(recipe, produce, lambda paths: True)
        key = cache.key(recipe)
        path = cache.path("artifacts/%s/manifest.json" % key)
        data = read_json(path)
        data["files"][0]["name"] = "../../another-run/input.json"
        atomic_json(path, data)
        self.assertIsNone(cache.lookup(key))

    def test_publication_failure_has_no_usable_completion_manifest(self):
        from recombination.core.pipeline_runner import atomic_json as publish
        cache = SharedCache(self.workspace)
        recipe = {"test": "publish-failure"}
        def produce(folder):
            (folder / "x.txt").write_text("safe")
            return ["x.txt"]
        def fail_manifest(path, data):
            if path.name == "manifest.json":
                raise OSError("synthetic interrupted publication")
            return publish(path, data)
        with patch("recombination.core.pipeline_runner.atomic_json", side_effect=fail_manifest):
            with self.assertRaises(OSError):
                cache.unit(recipe, produce, lambda paths: True)
        self.assertIsNone(cache.lookup(cache.key(recipe)))
        cache.unit(recipe, produce, lambda paths: True)
        self.assertIsNotNone(cache.lookup(cache.key(recipe)))

    def http_reference(self, interrupted=False):
        names = rc.CHROMOSOMES
        genome = gzip.compress(b"".join((">" + name + "\nACGT\n").encode() for name in names), mtime=0)
        server = ThreadingHTTPServer(("127.0.0.1", 0), HTTPFixture)
        source_name = "interrupt" if interrupted else "genome.fa.gz"
        server.payloads = {"/" + source_name: genome,
            "/md5sum.txt": (hashlib.md5(genome).hexdigest() + "  " + source_name + "\n").encode(),
            "/sizes": b"".join((name + "\t4\n").encode() for name in names),
            "/bands": b"".join((name + "\t0\t4\tp1\tacen\n").encode() for name in names if name != "chrM")}
        server.requests = []
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        def cleanup():
            server.shutdown()
            server.server_close()
            thread.join()
        self.addCleanup(cleanup)
        base = "http://127.0.0.1:%d" % server.server_port
        self.enterContext(patch.dict(ASSEMBLIES, {"hs1": {"label": "Synthetic HTTP hs1 test fixture",
            "genome": base + "/" + source_name, "chromosome_sizes": base + "/sizes", "cytobands": base + "/bands"}}))
        # Exercise only this loopback HTTP fixture; keep the real local override untouched.
        self.enterContext(patch("recombination.reference.reference_io.HS1_TRANSFER_SOURCE", base + "/" + source_name))
        return server

    def standard_run(self):
        config, path = rc.new_template(self.workspace)
        rc.save_new_config(config, path)
        return path

    def test_curated_http_defaults_download_once_across_two_runs(self):
        server = self.http_reference()
        first, second = self.standard_run(), self.standard_run()
        self.run_pipeline(first)
        requests = len(server.requests)
        with patch("recombination.reference.reference_preparation.download", side_effect=AssertionError("no second download")):
            runner = self.run_pipeline(second)
        self.assertEqual(len(server.requests), requests)
        self.assertEqual(runner.state["summary"]["reused"], 5)
        self.assertFalse(list(second.parent.rglob("*.fa")))
        self.assertFalse(list(second.parent.rglob("*.gz")))

    def test_interrupted_shared_download_resumes_in_a_different_run(self):
        server = self.http_reference(interrupted=True)
        first, second = self.standard_run(), self.standard_run()
        runner = Runner(first, lambda c: reference_stages_for(c, first.parent))
        self.assertEqual(runner.run(), 1)
        self.assertEqual(rc.load_config(first)["reference"]["source"]["kind"], "url")
        recovered = self.run_pipeline(second)
        self.assertEqual(recovered.state["stages"]["S03"]["state"], "completed")
        self.assertTrue(any(path == "/interrupt" and byte_range == "bytes=13-" for path, byte_range in server.requests))
