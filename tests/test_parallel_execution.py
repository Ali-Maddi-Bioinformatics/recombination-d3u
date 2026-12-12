"""Real Windows/Linux spawn workers on tiny references; no real-genome runs."""

import io
import json
import multiprocessing
import os
import subprocess
import sys
import tempfile
import time
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from recombination.config import run_config as rc
from recombination.core.pipeline_runner import Runner, Context, StageError, atomic_json
from tests.pipeline_scope import stages_through_s07 as reference_stages_for
from recombination.core.artifact_refs import resolve_location
from recombination.analysis.d3u_workers import run_chromosome
from recombination.reference.reference_demo import create_demo
from recombination.core.project_paths import PROJECT_ROOT
from recombination.core.d3u_execution import cpu_capacity


def fail_chr_m(job, emit, cancelled):
    if job["record"]["chromosome"] == "chrM":
        time.sleep(.2)
        raise StageError("Synthetic worker failure")
    return run_chromosome(job, emit, cancelled)


def slow_first(job, emit, cancelled):
    if job["stage"] == "S04" and job["record"]["chromosome"] == "chr1":
        time.sleep(1)
    return run_chromosome(job, emit, cancelled)


def crash_chr_m(job, emit, cancelled):
    if job["record"]["chromosome"] == "chrM":
        os._exit(7)
    return run_chromosome(job, emit, cancelled)


class ParallelTests(unittest.TestCase):
    def setUp(self):
        if cpu_capacity() < 2:
            self.skipTest("Spawn acceptance requires two available logical CPUs")
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name).resolve()

    def small(self):
        config, path = create_demo(self.workspace)
        config["cache"]["mode"] = "off"
        config["outputs"]["dpi"] = 72  # Low-cost images in the CLI subprocess test.
        config["motifs"] = ["(AT)3", "(TA)3"]
        atomic_json(path, config)
        return path

    def run_pipeline(self, path, workers=2, stages=None, on_event=None, code=3):
        events = []
        def capture(event):
            events.append(event)
            if on_event:
                on_event(event)
        runner = Runner(path, lambda c: reference_stages_for(c, path.parent), on_event=capture,
                        execution_overrides={"max_workers": workers, **(stages or {})})
        self.assertEqual(runner.run(), code, runner.state)
        return runner, events

    def tables(self, path):
        data = json.loads((path.parent / "output/d3u_tables.json").read_text())
        return {resolve_location(item["location"], path.parent).name:
                resolve_location(item["location"], path.parent).read_bytes() for item in data["tables"]}

    def test_defaults_validation_and_run_overrides(self):
        config, path = rc.new_template(self.workspace)
        self.assertEqual(rc.execution_settings(config), {"max_workers": rc.default_workers(), "stage_workers": {}})
        config.pop("execution")
        self.assertEqual(rc.execution_settings(config)["max_workers"], rc.default_workers())
        self.assertEqual(rc.execution_settings(config, {"max_workers": 4, "S05": 1})["stage_workers"], {"S05": 1})
        for bad in (0, -1, True, 2.5):
            config["execution"] = {"max_workers": bad}
            with self.assertRaises(rc.ConfigError):
                rc.validate_config(config, path)
        config["execution"] = {"max_workers": 2, "stage_workers": {"S03": 2}}
        with self.assertRaises(rc.ConfigError):
            rc.validate_config(config, path)

    def test_parallel_matches_sequential_including_order_and_coordinates(self):
        serial, parallel = self.small(), self.small()
        self.run_pipeline(serial, workers=1)
        with patch("recombination.core.d3u_execution.run_chromosome", slow_first):
            runner, events = self.run_pipeline(parallel)
        self.assertEqual(self.tables(serial), self.tables(parallel))
        plans = [event for event in events if event["action"] == "WORKER_PLAN"]
        self.assertEqual([event["stage_id"] for event in plans], ["S04", "S05"])
        if cpu_capacity() >= 2:
            self.assertTrue(all(event["active_workers"] == 2 for event in plans))
            pids = {worker["pid"] for event in events for worker in event.get("d3u_batch", {}).get("workers", []) if worker["pid"]}
            self.assertTrue(pids)
            self.assertNotIn(os.getpid(), pids)
            completed = next(event for event in events if event["stage_id"] == "S04"
                             and event["action"] == "D3U_UPDATE" and event["d3u_batch"]["done"] == 1)
            self.assertTrue(any(worker["status"] == "completed" and worker["chromosome"] != "chr1"
                                for worker in completed["d3u_batch"]["workers"]))
        self.assertEqual(runner.state["stages"]["S03"]["state"], "completed")
        self.assertFalse(any(event["stage_id"] == "S03" and "worker_id" in event for event in events))
        self.assertFalse(multiprocessing.active_children())

    def test_per_stage_serial_and_transient_overrides_do_not_edit_input(self):
        path = self.small()
        runner, events = self.run_pipeline(path, stages={"S05": 1})
        plans = {event["stage_id"]: event for event in events if event["action"] == "WORKER_PLAN"}
        self.assertEqual(plans["S05"]["active_workers"], 1)
        self.assertEqual(rc.load_config(path)["execution"]["max_workers"], rc.default_workers())
        self.assertEqual(rc.load_config(path)["execution"]["stage_workers"], {})
        self.assertEqual(runner.state["stages"]["S05"]["state"], "completed")

    def test_worker_limit_change_preserves_shared_cache_keys(self):
        _, first = create_demo(self.workspace)
        old, _ = self.run_pipeline(first, workers=1)
        _, second = create_demo(self.workspace)
        current, events = self.run_pipeline(second, workers=2)
        for stage in ("S04", "S05"):
            self.assertEqual(old.state["stages"][stage]["signature"], current.state["stages"][stage]["signature"])
        self.assertFalse(any(event["action"] == "WORKER_PLAN" for event in events))
        self.assertEqual(self.tables(first), self.tables(second))

    def test_interrupt_and_resume_keep_published_checkpoints(self):
        for stage, prefix in (("S04", "extract"), ("S05", "maps")):
            with self.subTest(stage=stage):
                path = self.small()
                interrupted = [False]
                def stop(event):
                    batch = event.get("d3u_batch", {})
                    if event["stage_id"] == stage and event["action"] == "D3U_UPDATE" and batch.get("done", 0) >= 1 and not interrupted[0]:
                        interrupted[0] = True
                        raise KeyboardInterrupt
                self.run_pipeline(path, on_event=stop, code=130)
                receipts = list((path.parent / ("output/pipeline/" + stage)).glob("*/units/" + prefix + "-*/complete.json"))
                self.assertTrue(receipts)
                self.assertFalse(multiprocessing.active_children())
                _, resumed = self.run_pipeline(path)
                hits = [event for event in resumed if event["stage_id"] == stage and event["action"] == "UNIT_SKIP" and event.get("worker_id")]
                self.assertGreaterEqual(len(hits), len(receipts))

    def test_worker_failure_is_reported_and_retry_repairs_only_unfinished_work(self):
        path = self.small()
        with patch("recombination.core.d3u_execution.run_chromosome", fail_chr_m):
            runner, events = self.run_pipeline(path, code=1)
        self.assertEqual(runner.state["stages"]["S04"]["state"], "failed")
        self.assertTrue(any(event["action"] == "WORKER_FAILED" for event in events))
        self.assertFalse(multiprocessing.active_children())
        self.run_pipeline(path)

    def test_parallel_missing_map_repair_does_not_repeat_extraction(self):
        path = self.small()
        self.run_pipeline(path)
        expected = self.tables(path)
        data = json.loads((path.parent / "output/d3u_tables.json").read_text())
        location = next(item["location"] for item in data["tables"] if item["family"] == "paired")
        resolve_location(location, path.parent).unlink()
        runner, events = self.run_pipeline(path)
        self.assertEqual(self.tables(path), expected)
        self.assertFalse(any(event["stage_id"] == "S04" and event["action"] == "WORKER_PLAN" for event in events))
        self.assertEqual(runner.state["stages"]["S04"]["state"], "completed")

    def test_cli_worker_options_use_parent_only_console_and_keep_saved_settings(self):
        path = self.small()
        result = subprocess.run([sys.executable, "main.py", "--color", "never", "--workspace",
            self.workspace.relative_to(PROJECT_ROOT).as_posix(), "run", path.parent.name,
            "--workers", "2", "--s04-workers", "1"], cwd=PROJECT_ROOT, capture_output=True, text=True, timeout=90)
        self.assertEqual(result.returncode, 3, result.stderr + result.stdout)
        self.assertIn("Worker 1", result.stdout)
        self.assertIn("Worker 2", result.stdout)
        self.assertNotIn("Traceback", result.stderr)
        self.assertNotIn(str(self.workspace), result.stdout)
        self.assertEqual(rc.load_config(path)["execution"], {"max_workers": rc.default_workers(), "stage_workers": {}})

    def test_parallel_shared_publication_is_reused_by_a_sequential_run(self):
        _, first = create_demo(self.workspace)
        runner, events = self.run_pipeline(first, workers=2)
        self.assertTrue(any(event.get("worker_id") and event["action"] == "CACHE_SAVE" for event in events))
        expected = self.tables(first)
        _, second = create_demo(self.workspace)
        again, _ = self.run_pipeline(second, workers=1)
        for stage in ("S04", "S05"):
            self.assertEqual(runner.state["stages"][stage]["signature"], again.state["stages"][stage]["signature"])
        self.assertEqual(self.tables(second), expected)

    def test_abrupt_worker_exit_leaves_no_children_and_resume_uses_finished_units(self):
        path = self.small()
        with patch("recombination.core.d3u_execution.run_chromosome", crash_chr_m):
            runner, _ = self.run_pipeline(path, code=1)
        self.assertIn("exited unexpectedly", runner.state["stages"]["S04"]["reason"])
        self.assertFalse(multiprocessing.active_children())
        receipts = list((path.parent / "output/pipeline/S04").glob("*/units/extract-*/complete.json"))
        self.assertTrue(receipts)
        _, events = self.run_pipeline(path)
        self.assertTrue(any(event["action"] == "UNIT_SKIP" and event.get("worker_id") for event in events))

    def test_invalid_cli_worker_limit_does_not_start_or_mutate_the_run(self):
        from recombination.cli import config_cli
        path = self.small()
        before = path.read_bytes()
        with patch.object(config_cli, "PROJECT_ROOT", self.workspace), redirect_stdout(io.StringIO()):
            code = config_cli.main(["--workspace", ".", "run", path.parent.name, "--workers", "0"])
        self.assertEqual(code, 2)
        self.assertEqual(path.read_bytes(), before)
        self.assertFalse((path.parent / "output/state.json").exists())

    def test_partial_sequential_shared_checkpoint_resumes_with_parallel_workers(self):
        _, path = create_demo(self.workspace)
        original = Context.unit
        def stop(context, name, *args, **kwargs):
            if name == "extract-chr2":
                raise KeyboardInterrupt
            return original(context, name, *args, **kwargs)
        with patch.object(Context, "unit", stop):
            self.run_pipeline(path, workers=1, code=130)
        _, events = self.run_pipeline(path, workers=2)
        self.assertTrue(any(event["stage_id"] == "S04" and event["action"] == "CACHE_HIT"
                            and event.get("worker_id") and event.get("chromosome") == "chr1" for event in events))
        self.assertFalse(any(event["stage_id"] == "S04" and event.get("chromosome") == "chr1"
                             and event["reason"].startswith("Scanning ") for event in events))


class WorkerDisplayTests(unittest.TestCase):
    def test_worker_slots_replace_one_fixed_block(self):
        from recombination.cli.d3u_progress import D3UConsole
        from tests.test_d3u_progress import D3UConsoleTests
        event = D3UConsoleTests.event("D3U_START")
        event["d3u_batch"]["workers"] = [{"slot": n, "chromosome": "chr%d" % n,
            "status": "running", "sub_done": n, "detail": "Scanning"} for n in (1, 2)]
        with redirect_stdout(io.StringIO()) as output, patch.object(output, "isatty", return_value=True), patch(
                "recombination.cli.d3u_progress.ui.color_enabled", return_value=True), patch(
                "recombination.cli.d3u_progress.time.monotonic", side_effect=[10, 13]):
            console = D3UConsole()
            console.show(event)
            console.show({**event, "action": "D3U_UPDATE"})
        self.assertEqual(output.getvalue().count("\033[5A"), 1)
        self.assertIn("Worker 1", output.getvalue())
        self.assertIn("Worker 2", output.getvalue())

    def test_small_terminal_summarizes_excess_worker_blocks(self):
        from recombination.cli.d3u_progress import D3UConsole
        from tests.test_d3u_progress import D3UConsoleTests
        event = D3UConsoleTests.event("D3U_START")
        event["d3u_batch"]["workers"] = [{"slot": n, "chromosome": "chr%d" % n,
            "status": "running", "sub_done": 1, "detail": "Scanning"} for n in range(1, 5)]
        with redirect_stdout(io.StringIO()) as output, patch.object(output, "isatty", return_value=True), patch(
                "recombination.cli.d3u_progress.ui.color_enabled", return_value=True), patch(
                "recombination.cli.d3u_progress.shutil.get_terminal_size", return_value=os.terminal_size((100, 11))):
            D3UConsole().show(event)
        self.assertIn("2 additional workers", output.getvalue())
        self.assertNotIn("Worker 3", output.getvalue())
