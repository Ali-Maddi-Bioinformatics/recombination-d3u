"""S11 per-file multiprocessing acceptance on small synthetic data only."""

import io
import time
import unittest
from contextlib import redirect_stdout
from unittest.mock import patch

from tests import test_final_results as fixtures
from recombination.core import result_execution as execution
from recombination.core.pipeline_runner import StageError, atomic_json, read_json
from recombination.config import run_config as rc
from recombination.analysis import d3u_pipeline as d3u
from recombination.cli import config_cli


def fail_integrated(job, emit, cancelled):
    if job["mode"] == "validation" and job["entry"]["family"] == "integrated":
        time.sleep(.2)
        raise StageError("Synthetic per-file validation failure")
    return execution.run_output_check(job, emit, cancelled)


class ParallelResultsTests(unittest.TestCase):
    def setUp(self):
        from recombination.core.cpu_resources import cpu_capacity
        if cpu_capacity() < 2:
            self.skipTest("Two logical CPUs are needed for spawn acceptance")
        self.helper = fixtures.FinalTests()
        self.helper.setUp()
        self.addCleanup(self.helper.doCleanups)

    def overrides(self, count):
        return {"max_workers": count, "S04": 1, "S05": 1, "S09": 1}

    def test_all_file_types_parallel_match_serial_and_preserve_order_and_notes(self):
        first = self.helper.small(statistics=True, circos=True, cenp_b=True)
        self.helper.run_pipeline(first)
        expected = self.helper.index(first)["files"]
        second = self.helper.small(statistics=True, circos=True, cenp_b=True)
        runner, events = self.helper.run_pipeline(second, overrides=self.overrides(2))
        actual = self.helper.index(second)["files"]
        canonical = lambda entries: [{k: v for k, v in e.items() if k != "location"} for e in entries]
        self.assertEqual(canonical(actual), canonical(expected))
        plans = [e for e in events if e["stage_id"] == "S11" and e["action"] == "WORKER_PLAN"]
        self.assertEqual({e["mode"] for e in plans}, {"validation", "integrity"})
        self.assertTrue(all(e["active_workers"] == 2 for e in plans))
        self.assertEqual({e["worker_id"] for e in events if e["stage_id"] == "S11" and "worker_id" in e}, {1, 2})
        notes = {p: p.stat().st_mtime_ns for p in (second.parent / "output/pipeline/S11").glob("*/units/validate-*/complete.json")}
        self.assertEqual(len(notes), len(actual))
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("no extraction")):
            self.helper.run_pipeline(second, overrides=self.overrides(1))
        self.assertEqual({p: p.stat().st_mtime_ns for p in notes}, notes)

    def test_saved_global_limit_and_stage_override_are_used_without_input_changes(self):
        path = self.helper.small()
        config = rc.load_config(path)
        config["execution"] = {"max_workers": 3, "stage_workers": {"S04": 1, "S05": 1, "S09": 1, "S11": 2}}
        atomic_json(path, config)
        from recombination.core.pipeline_runner import Runner
        from recombination.core.pipeline_stages import reference_stages_for
        events = []
        runner = Runner(path, lambda c: reference_stages_for(c, path.parent), on_event=events.append)
        self.assertEqual(runner.run(), 0, runner.state)
        plans = [e for e in events if e["stage_id"] == "S11" and e["action"] == "WORKER_PLAN"]
        self.assertTrue(all(e["configured_workers"] == 2 for e in plans))
        saved = path.read_bytes()
        with patch.object(execution, "run_jobs", side_effect=AssertionError("S11 must stay sequential")):
            self.helper.run_pipeline(path, overrides={"max_workers": 3, "S04": 1, "S05": 1, "S09": 1, "S11": 1})
        self.assertEqual(path.read_bytes(), saved)

    def test_worker_failure_retains_completed_receipts_and_retry(self):
        path = self.helper.small()
        # A top-level spawn target is required; retain the original in the module
        # in children, where the parent mock is deliberately not inherited.
        with patch.object(execution, "run_output_check", fail_integrated):
            runner, _ = self.helper.run_pipeline(path, overrides=self.overrides(2), code=1)
        self.assertEqual(runner.state["stages"]["S11"]["state"], "failed")
        self.assertFalse((path.parent / "output/results.json").exists())
        notes = {p: p.stat().st_mtime_ns for p in (path.parent / "output/pipeline/S11").glob("*/units/validate-*/complete.json")}
        self.assertTrue(notes)
        self.helper.run_pipeline(path, overrides=self.overrides(2))
        self.assertEqual({p: p.stat().st_mtime_ns for p in notes}, notes)

    def test_interrupt_and_whole_stage_reuse_keep_integrity_guard(self):
        path = self.helper.small()
        stopped = [False]
        def stop(event):
            if (not stopped[0] and event["stage_id"] == "S11" and event["action"] == "PROGRESS"
                    and event["reason"] == "Validated requested deliverables" and event["completed"] >= 1):
                stopped[0] = True
                raise KeyboardInterrupt
        self.helper.run_pipeline(path, overrides=self.overrides(2), on_event=stop, code=130)
        notes = {p: p.stat().st_mtime_ns for p in (path.parent / "output/pipeline/S11").glob("*/units/validate-*/complete.json")}
        self.assertTrue(notes)
        self.helper.run_pipeline(path, overrides=self.overrides(2))
        self.assertEqual({p: p.stat().st_mtime_ns for p in notes}, notes)
        runner, events = self.helper.run_pipeline(path, overrides=self.overrides(2))
        self.assertTrue(any(e["stage_id"] == "S11" and e["action"] == "SKIP" for e in events))
        plans = [e for e in events if e["stage_id"] == "S11" and e["action"] == "WORKER_PLAN"]
        self.assertEqual([e["mode"] for e in plans], ["integrity"])
        from recombination.core import final_results
        from recombination.core.artifact_refs import resolve_location
        victim = resolve_location(self.helper.index(path)["files"][0]["location"], path.parent)
        original_finish = final_results.finish_results
        def deleted_before_guard(context, config, receipt):
            victim.unlink()
            return original_finish(context, config, receipt)
        with patch.object(final_results, "finish_results", deleted_before_guard):
            runner, events = self.helper.run_pipeline(path, overrides=self.overrides(2), code=1)
        self.assertEqual(runner.state["stages"]["S11"]["state"], "failed")
        self.assertTrue(any(e["stage_id"] == "S11" and e["action"] == "WORKER_FAILED" for e in events))

    def test_cli_override_uses_parent_only_console_and_preserves_input(self):
        path = self.helper.small()
        self.helper.run_pipeline(path)
        saved = path.read_bytes()
        with patch.object(config_cli, "PROJECT_ROOT", self.helper.workspace), redirect_stdout(io.StringIO()) as output:
            code = config_cli.main(["--workspace", ".", "--color", "never", "run", path.parent.name,
                                    "--workers", "2", "--s04-workers", "1", "--s05-workers", "1", "--s11-workers", "2"])
        self.assertEqual(code, 0, output.getvalue())
        self.assertIn("Worker 1", output.getvalue())
        self.assertIn("Worker 2", output.getvalue())
        self.assertNotIn(str(path.parent), output.getvalue())
        self.assertEqual(path.read_bytes(), saved)
        data = read_json(path.parent / "output/results.json")
        self.assertEqual(data["provenance"]["runtime"]["effective_stage_limits"]["S11"], 2)


if __name__ == "__main__":
    unittest.main()
