"""Final progress measurements must precede the next activity, without real data."""

import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from recombination.core.progress_lifecycle import ProgressLifecycle
from recombination.core.pipeline_runner import Runner, Stage, Blocked
from recombination.config.run_config import new_template, save_new_config, reserve_output
from recombination.reference.reference_io import download


class ProgressLifecycleTests(unittest.TestCase):
    def setUp(self):
        self.events = []
        def emit(stage, state, action, reason, **data):
            self.events.append(dict(stage=stage, state=state, action=action, reason=reason, **data))
        self.tracker = ProgressLifecycle(emit)

    def test_quick_success_finishes_at_100_even_if_last_callback_was_throttled(self):
        with patch("recombination.core.progress_lifecycle.time.monotonic", return_value=1):
            with self.tracker.scope():
                self.tracker.update("S01", "Copying", 1, 100, "bytes")
                self.tracker.update("S01", "Copying", 100, 100, "bytes")
                self.assertEqual(len(self.events), 1)
        self.assertEqual(self.events[-1]["progress_status"], "completed")
        self.assertEqual(self.events[-1]["completed"], 100)
        self.assertEqual(self.events[-1]["remaining_seconds"], 0)

    def test_successful_scope_completes_an_underreported_bar(self):
        with self.tracker.scope():
            self.tracker.update("S01", "Validated publication", 50, 100, "bytes")
        self.assertEqual(self.events[-1]["completed"], 100)
        self.assertEqual(self.events[-1]["progress_status"], "completed")

    def test_failure_interrupt_and_blocked_preserve_latest_throttled_count(self):
        for error, status in ((RuntimeError("failure"), "failed"), (KeyboardInterrupt(), "interrupted"), (Blocked("missing"), "blocked")):
            with self.subTest(status=status):
                self.tracker.reset()
                self.events.clear()
                with patch("recombination.core.progress_lifecycle.time.monotonic", return_value=1):
                    with self.assertRaises(type(error)), self.tracker.scope():
                        self.tracker.update("S01", "Copying", 1, 100, "bytes")
                        self.tracker.update("S01", "Copying", 45, 100, "bytes")
                        raise error
                self.assertEqual(self.events[-1]["completed"], 45)
                self.assertEqual(self.events[-1]["progress_status"], status)
                self.assertIsNone(self.events[-1]["remaining_seconds"])

    def test_nested_unit_does_not_finish_outer_stage_early(self):
        with self.assertRaises(RuntimeError), self.tracker.scope():
            self.tracker.update("S02", "Chromosomes", 1, 25, "chromosomes")
            with self.tracker.scope():
                self.tracker.update("S02", "File copy", 4, 10, "bytes")
            self.assertFalse(any(e["reason"] == "Chromosomes" and e.get("progress_status") == "completed" for e in self.events))
            raise RuntimeError("remaining chromosomes failed")
        chromosome = [e for e in self.events if e["reason"] == "Chromosomes"][-1]
        self.assertEqual(chromosome["completed"], 1)
        self.assertEqual(chromosome["progress_status"], "failed")

    def test_completed_download_is_not_relabelled_when_later_checksum_fails(self):
        with self.assertRaises(RuntimeError), self.tracker.scope():
            self.tracker.update("S01", "source: Connecting to reference server", 40, None, "bytes", True)
            self.tracker.update("S01", "source: Downloading reference", 40, 100, "bytes", True)
            self.tracker.update("S01", "source: Download complete", 100, 100, "bytes", True)
            self.tracker.update("S01", "Checking provider checksum", 5, 10, "bytes")
            raise RuntimeError("checksum mismatch")
        download_events = [e for e in self.events if e["reason"].startswith("source:") and e.get("progress_status") != "running"]
        self.assertEqual(len(download_events), 1)
        self.assertEqual(download_events[0]["progress_status"], "completed")
        self.assertEqual(download_events[0]["state"], "running")
        self.assertEqual(self.events[-1]["progress_status"], "failed")

    def test_unknown_download_total_is_known_only_after_successful_eof(self):
        with self.tracker.scope():
            self.tracker.update("S01", "Downloading reference", 3, None, "bytes", True)
            self.assertIsNone(self.events[-1]["total"])
            self.tracker.update("S01", "Download complete", 7, None, "bytes", True)
        self.assertEqual(self.events[-1]["total"], 7)
        self.assertEqual(self.events[-1]["completed"], 7)
        self.assertEqual(self.events[-1]["progress_status"], "completed")

    def test_ignored_range_restarts_transfer_rate_from_zero(self):
        clock = [0]
        with patch("recombination.core.progress_lifecycle.time.monotonic", side_effect=lambda: clock[0]):
            with self.assertRaises(RuntimeError), self.tracker.scope():
                self.tracker.update("S01", "Connecting to reference server", 80, None, "bytes", True)
                clock[0] = 2
                self.tracker.update("S01", "Downloading reference", 0, 100, "bytes", True)
                clock[0] = 4
                self.tracker.update("S01", "Downloading reference", 20, 100, "bytes", True)
                self.assertEqual(self.events[-1]["rate_per_second"], 10)
                raise RuntimeError("stop")
        self.assertEqual(self.events[-1]["completed"], 20)

    def test_download_failure_reports_persisted_bytes_after_partial_write(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as folder:
            partial = Path(folder) / "test.part"
            def failing_transfer(url, target, progress, **kwargs):
                progress("Downloading reference", 8, 100, "bytes", True)
                target.write_bytes(b"x" * 13)  # Simulate bytes stored before a write failure.
                raise OSError("synthetic disk error")
            with patch("recombination.reference.reference_io._download", side_effect=failing_transfer):
                with self.assertRaises(OSError), self.tracker.scope():
                    download("https://example.org/test.fa", partial,
                             lambda *args: self.tracker.update("S01", *args))
        self.assertEqual(self.events[-1]["completed"], 13)
        self.assertEqual(self.events[-1]["progress_status"], "failed")

    def test_fast_file_integrity_check_reports_final_100(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as workspace:
            config, path = new_template(workspace)
            save_new_config(config, path)
            reserve_output(config, path)
            source = path.parent / "input/file.bin"
            with source.open("wb") as target:
                for _ in range(9):
                    target.write(b"A" * 1048576)
            events = []
            runner = Runner(path, [], on_event=events.append)
            runner.checksum(source)
            final = [e for e in events if e["action"] == "PROGRESS"][-1]
            self.assertEqual(final["completed"], source.stat().st_size)
            self.assertEqual(final["progress_status"], "completed")

    def test_runner_closes_final_bar_before_starting_next_stage(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as workspace:
            config, path = new_template(workspace)
            save_new_config(config, path)
            events = []
            def handler(context, config):
                def produce(folder):
                    context.progress("Writing synthetic table", 20, 100, "bytes")
                    (folder / "table.txt").write_bytes(b"A" * 100)
                    return ["table.txt"]
                context.unit("table", produce, lambda paths: paths[0].stat().st_size == 100)
            runner = Runner(path, [Stage("first", "First", handler=handler), Stage("next", "Next", ("first",), handler=handler)], on_event=events.append)
            self.assertEqual(runner.run(), 0)
            end = next(i for i, e in enumerate(events) if e["stage_id"] == "first" and e.get("progress_status") == "completed")
            start = next(i for i, e in enumerate(events) if e["stage_id"] == "next" and e["action"] == "START")
            self.assertLess(end, start)
            self.assertEqual(events[end]["completed"], 100)

    def test_each_private_reference_copy_finishes_before_the_next_file(self):
        from recombination.core.pipeline_runner import Context
        from recombination.reference.reference_preparation import linked_copy
        with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as workspace:
            config, path = new_template(workspace)
            save_new_config(config, path)
            reserve_output(config, path)
            events = []
            runner = Runner(path, [], on_event=events.append)
            context = Context(runner, Stage("copy", "Copy"), "synthetic")
            for index in (1, 2):
                # Sources outside this run force a private streamed copy.
                source = Path(workspace) / ("source%d.bin" % index)
                source.write_bytes(b"A" * (index * 1048576))
                linked_copy(context, source, path.parent / "input" / source.name)
            finals = [e for e in events if e.get("progress_status") == "completed"]
            self.assertEqual([e["completed"] for e in finals], [1048576, 2 * 1048576])


if __name__ == "__main__":
    unittest.main()
