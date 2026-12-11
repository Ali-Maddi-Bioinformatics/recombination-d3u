"""Batch reporting acceptance with tiny isolated references only."""

import io
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from recombination.cli.chromosome_progress import ChromosomeConsole
from recombination.core.pipeline_runner import Runner, atomic_json
from recombination.core.chromosome_progress import ChromosomeProgress
from recombination.config.run_config import load_config
from recombination.core.pipeline_stages import reference_stages_for
from recombination.reference.reference_demo import create_demo


class ChromosomeProgressTests(unittest.TestCase):
    def run_demo(self, workspace):
        _, path = create_demo(workspace)
        events = []
        runner = Runner(path, lambda c: reference_stages_for(c, path.parent), on_event=events.append,
                        execution_overrides={"max_workers": 1})
        self.assertEqual(runner.run(), 3)
        return events

    def test_batch_end_is_complete_and_detailed_events_remain(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
            events = self.run_demo(Path(temporary))
        batch = [event for event in events if "chromosome_batch" in event]
        end = next(event for event in batch if event["action"] == "BATCH_END")
        self.assertEqual(end["batch_status"], "completed")
        self.assertEqual(end["chromosome_batch"]["done"], 3)
        self.assertEqual(end["chromosome_batch"]["checked"], 3)
        self.assertEqual(end["chromosome_batch"]["CACHE_SAVE"], 3)
        self.assertEqual(sum(event["action"] == "BATCH_START" for event in batch), 1)
        with redirect_stdout(io.StringIO()) as output:
            console = ChromosomeConsole()
            for event in batch:
                console.show(event)
        text = output.getvalue()
        self.assertIn("3 / 3 chromosomes (100.0%)", text)
        self.assertEqual(text.count("Cache preflight:"), 1)
        self.assertEqual(text.count("Chromosome cache summary:"), 1)
        self.assertNotIn("CACHE_MISS", text)
        self.assertNotIn("CACHE_SAVE", text)

    @staticmethod
    def event(action="PROGRESS", done=4, status="running"):
        return {"action": action, "stage_id": "S02", "batch_status": status,
                "chromosome_batch": {"done": done, "checked": done + .5,
                  "total": 25, "candidates": 3, "current": "chr5", "bases": 500,
                  "CACHE_HIT": 3, "CACHE_MISS": 2, "CACHE_SAVE": 1}}

    def test_failed_or_interrupted_bar_retains_actual_progress(self):
        for status in ("failed", "interrupted", "blocked"):
            with self.subTest(status=status), redirect_stdout(io.StringIO()) as output:
                ChromosomeConsole().show(self.event("BATCH_END", status=status))
                self.assertIn("4 / 25 chromosomes (16.0%)", output.getvalue())
                self.assertIn(status.upper(), output.getvalue())
                self.assertNotIn("100.0%", output.getvalue())

    def test_redirected_updates_are_throttled_and_final_is_always_printed(self):
        with redirect_stdout(io.StringIO()) as output, patch(
                "recombination.cli.chromosome_progress.time.monotonic", return_value=10):
            console = ChromosomeConsole()
            console.show(self.event("BATCH_START"))
            for _ in range(25):
                console.show(self.event())
            console.show(self.event("BATCH_END", status="interrupted"))
        self.assertEqual(output.getvalue().count("Prepared selected chromosomes"), 2)
        self.assertNotIn("\033[", output.getvalue())

    def test_invalid_cache_and_wait_messages_are_not_hidden(self):
        console = ChromosomeConsole()
        self.assertFalse(console.show(self.event("CACHE_INVALID")))
        self.assertFalse(console.show(self.event("CACHE_WAIT")))

    def test_terminal_redraws_two_rows(self):
        with redirect_stdout(io.StringIO()) as output, patch.object(
                output, "isatty", return_value=True), patch(
                "recombination.cli.chromosome_progress.ui.color_enabled", return_value=True):
            console = ChromosomeConsole()
            console.show(self.event("BATCH_START"))
            console.show(self.event("BATCH_END", status="failed"))
        self.assertIn("\033[2A", output.getvalue())
        self.assertEqual(output.getvalue().count("\033[2K"), 4)

    def test_shared_whole_stage_reuse_has_no_fake_chromosome_batch(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
            workspace = Path(temporary)
            self.run_demo(workspace)
            events = self.run_demo(workspace)
        self.assertTrue(any(event["stage_id"] == "S02" and event["action"] == "CACHE_HIT"
                            for event in events))
        self.assertFalse(any("chromosome_batch" in event for event in events))

    def test_partial_cache_is_preflighted_and_only_missing_chromosomes_saved(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
            workspace = Path(temporary)
            _, path = create_demo(workspace)
            config = load_config(path)
            config["chromosomes"] = ["chr1"]
            atomic_json(path, config)
            self.assertEqual(Runner(path, lambda c: reference_stages_for(c, path.parent)).run(), 3)
            events = self.run_demo(workspace)
        start = next(event for event in events if event["action"] == "BATCH_START")
        end = next(event for event in events if event["action"] == "BATCH_END")
        self.assertEqual(start["chromosome_batch"]["candidates"], 1)
        self.assertEqual(end["chromosome_batch"]["CACHE_HIT"], 1)
        self.assertEqual(end["chromosome_batch"]["CACHE_SAVE"], 2)

    def test_interrupt_reports_partial_batch_and_preserves_completed_checkpoint(self):
        original = ChromosomeProgress.item_done

        def stop_after_first(batch):
            original(batch)
            raise KeyboardInterrupt

        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
            workspace = Path(temporary)
            _, path = create_demo(workspace)
            events = []
            with patch.object(ChromosomeProgress, "item_done", stop_after_first):
                runner = Runner(path, lambda c: reference_stages_for(c, path.parent), on_event=events.append)
                self.assertEqual(runner.run(), 130)
            end = next(event for event in events if event["action"] == "BATCH_END")
            self.assertEqual(end["batch_status"], "interrupted")
            self.assertEqual(end["chromosome_batch"]["done"], 1)
            resumed = self.run_demo(workspace)
            start = next(event for event in resumed if event["action"] == "BATCH_START")
            self.assertEqual(start["chromosome_batch"]["candidates"], 1)
