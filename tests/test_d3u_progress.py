"""Grouped M4 UI, durable units and unchanged recipes on tiny genomes only."""

import io
import os
import tempfile
import unittest
from contextlib import redirect_stdout
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

from recombination.analysis import d3u_pipeline as d3u
from recombination.cli.d3u_progress import D3UConsole
from recombination.core.pipeline_runner import Runner, Context, StageError, atomic_json
from recombination.core.pipeline_stages import reference_stages_for
from recombination.reference.reference_demo import create_demo


class D3UReportingTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name).resolve()

    def demo(self, private=True):
        config, path = create_demo(self.workspace)
        if private:
            config["chromosomes"] = ["chr2", "chrM"]
            config["motifs"] = ["(AT)3", "(TA)3"]
            atomic_json(path, config)
        return path

    def run_pipeline(self, path, *, reporting=True, code=3):
        events = []
        def stages(config):
            result = reference_stages_for(config, path.parent)
            return result if reporting else [replace(stage, reporting=None) for stage in result]
        runner = Runner(path, stages, on_event=events.append, execution_overrides={"max_workers": 1})
        self.assertEqual(runner.run(), code, runner.state)
        return runner, events

    def test_preflight_precedes_bars_and_final_integrity_follows_durable_units(self):
        path = self.demo()
        _, events = self.run_pipeline(path)
        for stage in ("S04", "S05"):
            batch = [event for event in events if event["stage_id"] == stage and "d3u_batch" in event]
            self.assertEqual(batch[0]["action"], "D3U_START")
            self.assertEqual(batch[0]["d3u_batch"]["private_candidates"], 0)
            integrity = next(i for i, event in enumerate(batch) if event["action"] == "D3U_PHASE"
                             and event["d3u_batch"]["phase"] == "integrity")
            last_unit = max(i for i, event in enumerate(batch) if event["action"] == "UNIT_DONE")
            self.assertLess(last_unit, integrity)
            self.assertEqual(batch[-1]["action"], "D3U_END")
            self.assertEqual(batch[-1]["batch_status"], "completed")
            self.assertEqual(batch[-1]["d3u_batch"]["done"], batch[-1]["d3u_batch"]["total"])
        scans = [event for event in events if event["stage_id"] == "S04" and event.get("unit") == "matches"
                 and event.get("progress_status") == "completed"]
        self.assertEqual(len(scans), 4)
        self.assertTrue(all(event["total"] is None for event in scans))
        self.assertTrue(any(event.get("d3u_batch", {}).get("sub_done") == 2 for event in scans))
        maps = [event["d3u_batch"]["sub_done"] for event in events
                if event["stage_id"] == "S05" and event["action"] == "D3U_UPDATE"
                and event["d3u_batch"]["phase"] == "chromosomes"]
        self.assertIn(1, maps)
        self.assertIn(3, maps)  # two individual maps plus one orientation pair

    def test_preexisting_shared_stage_keys_are_unchanged(self):
        first = self.demo(private=False)
        old, _ = self.run_pipeline(first, reporting=False)
        signatures = {stage: old.state["stages"][stage]["signature"] for stage in ("S04", "S05")}
        second = self.demo(private=False)
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("existing cache must survive UI changes")):
            current, events = self.run_pipeline(second)
        self.assertEqual(signatures, {stage: current.state["stages"][stage]["signature"] for stage in signatures})
        self.assertFalse(any("d3u_batch" in event for event in events))

    def test_old_partial_private_checkpoint_resumes_without_rescanning_completed_chr(self):
        path = self.demo()
        original = Context.unit
        def stop(context, name, *args, **kwargs):
            if name == "extract-chrM":
                raise KeyboardInterrupt
            return original(context, name, *args, **kwargs)
        with patch.object(Context, "unit", stop):
            self.run_pipeline(path, reporting=False, code=130)
        with patch.object(d3u, "scan_sequence", wraps=d3u.scan_sequence) as scan:
            _, events = self.run_pipeline(path)
        self.assertEqual(scan.call_count, 1)
        self.assertEqual(scan.call_args.args[1], "chrM")
        start = next(event for event in events if event["stage_id"] == "S04" and event["action"] == "D3U_START")
        self.assertEqual(start["d3u_batch"]["private_candidates"], 1)
        end = next(event for event in events if event["stage_id"] == "S04" and event["action"] == "D3U_END")
        self.assertEqual(end["d3u_batch"]["UNIT_SKIP"], 1)

    def test_interruption_reports_partial_chromosomes_and_keeps_checkpoint(self):
        path = self.demo()
        original = Context.unit
        def stop(context, name, *args, **kwargs):
            if name == "extract-chrM":
                raise KeyboardInterrupt
            return original(context, name, *args, **kwargs)
        with patch.object(Context, "unit", stop):
            _, events = self.run_pipeline(path, code=130)
        end = next(event for event in events if event["action"] == "D3U_END")
        self.assertEqual(end["batch_status"], "interrupted")
        self.assertEqual(end["d3u_batch"]["done"], 1)
        self.assertEqual(end["d3u_batch"]["total"], 2)
        self.assertTrue(list((path.parent / "output/pipeline/S04").glob("*/units/extract-chr2/complete.json")))

    def test_existing_partial_shared_cache_survives_reporting_change(self):
        path = self.demo(private=False)
        original = Context.unit
        def stop(context, name, *args, **kwargs):
            if name == "extract-chr2":
                raise KeyboardInterrupt
            return original(context, name, *args, **kwargs)
        with patch.object(Context, "unit", stop):
            self.run_pipeline(path, reporting=False, code=130)
        with patch.object(d3u, "scan_sequence", wraps=d3u.scan_sequence) as scan:
            _, events = self.run_pipeline(path)
        self.assertEqual([call.args[1] for call in scan.call_args_list], ["chr2", "chrM"])
        start = next(event for event in events if event["stage_id"] == "S04" and event["action"] == "D3U_START")
        self.assertEqual(start["d3u_batch"]["shared_candidates"], 1)
        end = next(event for event in events if event["stage_id"] == "S04" and event["action"] == "D3U_END")
        self.assertEqual(end["d3u_batch"]["CACHE_HIT"], 1)

    def test_map_checkpoint_survives_interruption_without_reextracting(self):
        path = self.demo()
        original = Context.unit
        def stop(context, name, *args, **kwargs):
            if name == "maps-chrM":
                raise KeyboardInterrupt
            return original(context, name, *args, **kwargs)
        with patch.object(Context, "unit", stop):
            self.run_pipeline(path, code=130)
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("S04 must remain reused")), patch.object(
                d3u, "chromosome_maps", wraps=d3u.chromosome_maps) as maps:
            _, events = self.run_pipeline(path)
        self.assertEqual(maps.call_count, 1)
        start = next(event for event in events if event["stage_id"] == "S05" and event["action"] == "D3U_START")
        self.assertEqual(start["d3u_batch"]["private_candidates"], 1)

    def test_failed_final_verification_keeps_durable_extractions_for_retry(self):
        path = self.demo()
        original = Runner.resolve_artifact
        def fail(runner, item):
            progress = getattr(runner, "d3u_progress", None)
            if progress is not None and progress.stage == "S04" and progress.phase == "integrity" and progress.checked == 1:
                raise StageError("Synthetic final verification failure")
            return original(runner, item)
        with patch.object(Runner, "resolve_artifact", fail):
            _, events = self.run_pipeline(path, code=1)
        end = next(event for event in events if event["stage_id"] == "S04" and event["action"] == "D3U_END")
        self.assertEqual(end["batch_status"], "failed")
        self.assertEqual(end["d3u_batch"]["done"], 1)
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("completed checkpoints survive verification failure")):
            self.run_pipeline(path)

    def test_shared_final_verification_detects_identity_disagreement_without_losing_units(self):
        from recombination.core.shared_cache import SharedCache
        path = self.demo(private=False)
        original = SharedCache.lookup
        def mismatch(cache, key):
            result = original(cache, key)
            # Only alter the observed registration during final checking;
            # the real cache files/manifests remain intact.
            owner = getattr(cache.checksum, "__self__", None)
            progress = getattr(owner, "d3u_progress", None)
            if result and progress and progress.stage == "S04" and progress.phase == "integrity":
                result["files"][0]["sha256"] = "0" * 64
            return result
        with patch.object(SharedCache, "lookup", mismatch):
            _, events = self.run_pipeline(path, code=1)
        end = next(event for event in events if event["action"] == "D3U_END")
        self.assertEqual(end["batch_status"], "failed")
        self.assertEqual(end["d3u_batch"]["done"], 0)
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("published shared units must survive")):
            self.run_pipeline(path)


class D3UConsoleTests(unittest.TestCase):
    @staticmethod
    def event(action="PROGRESS", phase="chromosomes", done=0, sub_done=0, status="running"):
        return {"stage_id": "S04", "action": action, "batch_status": status,
                "d3u_batch": {"phase": phase, "done": done, "total": 2,
                    "sub_done": sub_done, "sub_total": 12, "current": "chr1",
                    "detail": "(AC)3: 97,092 matches", "file_done": 0, "file_total": 1,
                    "shared_candidates": 0, "private_candidates": 0, "chromosomes": 2,
                    "CACHE_HIT": 0, "CACHE_MISS": 1, "CACHE_SAVE": 1,
                    "UNIT_SKIP": 0, "UNIT_START": 0, "UNIT_DONE": 0}}

    def test_plain_output_throttles_pattern_logs_and_finishes_previous_phase(self):
        with redirect_stdout(io.StringIO()) as output, patch(
                "recombination.cli.d3u_progress.time.monotonic", return_value=10):
            console = D3UConsole()
            console.show(self.event("D3U_START"))
            for number in range(12):
                console.show(self.event(sub_done=number))
            console.show(self.event("D3U_UPDATE", done=2, sub_done=12))
            console.show(self.event("D3U_PHASE", phase="integrity"))
            console.show(self.event("D3U_END", phase="integrity", done=2, status="completed"))
        text = output.getvalue()
        self.assertLess(text.index("Cache preflight"), text.index("Extracted D3U chromosomes"))
        self.assertEqual(text.count("Extracted D3U chromosomes"), 2)
        self.assertIn("12 / 12 patterns (100.0%) | COMPLETED", text)
        self.assertNotIn("CACHE_MISS", text)
        self.assertNotIn("\033[", text)

    def test_ansi_terminal_replaces_two_rows_instead_of_appending_pattern_lines(self):
        with redirect_stdout(io.StringIO()) as output, patch.object(output, "isatty", return_value=True), patch(
                "recombination.cli.d3u_progress.ui.color_enabled", return_value=True), patch(
                "recombination.cli.d3u_progress.shutil.get_terminal_size", return_value=os.terminal_size((120, 40))), patch(
                "recombination.cli.d3u_progress.time.monotonic", side_effect=[10, 13, 16]):
            console = D3UConsole()
            console.show(self.event("D3U_START"))
            console.show(self.event(sub_done=1))
            console.show(self.event("D3U_END", done=1, sub_done=2, status="interrupted"))
        self.assertEqual(output.getvalue().count("\033[2A"), 2)
        self.assertIn("INTERRUPTED", output.getvalue())
        self.assertNotIn("100.0%", output.getvalue())

    def test_invalid_cache_and_wait_messages_are_not_hidden(self):
        console = D3UConsole()
        self.assertFalse(console.show(self.event("CACHE_INVALID")))
        self.assertFalse(console.show(self.event("CACHE_WAIT")))

    def test_failed_integrity_retains_group_and_file_progress(self):
        with redirect_stdout(io.StringIO()) as output:
            D3UConsole().show(self.event("D3U_END", phase="integrity", done=1, status="failed"))
        self.assertIn("1 / 2 checkpoints (50.0%) | FAILED", output.getvalue())
        self.assertIn("Stopped at chr1: 0 / 1 files verified", output.getvalue())
        self.assertNotIn("100.0%", output.getvalue())

    def test_eighty_column_console_keeps_final_counts_and_status_visible(self):
        with redirect_stdout(io.StringIO()) as output, patch.object(output, "isatty", return_value=True), patch(
                "recombination.cli.d3u_progress.ui.color_enabled", return_value=True), patch(
                "recombination.cli.d3u_progress.shutil.get_terminal_size", return_value=os.terminal_size((80, 40))):
            D3UConsole().show(self.event("D3U_END", done=2, sub_done=12, status="completed"))
        rows = [line.split("\033[2K", 1)[1] for line in output.getvalue().splitlines() if "\033[2K" in line]
        self.assertEqual(len(rows), 2)
        self.assertTrue(all(len(row) <= 79 and "COMPLETED" in row for row in rows))
