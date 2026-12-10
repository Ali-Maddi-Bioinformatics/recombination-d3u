"""Console readability and optional color without changing run configuration."""

import io
import os
import re
import unittest
from contextlib import redirect_stdout
from unittest.mock import patch

from recombination.cli import config_cli
from recombination.cli import console_ui as ui
from recombination.cli import setup_form as form
class ConsoleTests(unittest.TestCase):
    def setUp(self):
        ui.configure("auto")
        self.addCleanup(ui.configure, "auto")

    def test_error_retry_and_next_question_have_distinct_boundaries(self):
        answers = iter(["bad", "1", ""])
        def input_fn(prompt):
            print(prompt, end="")
            return next(answers)
        with redirect_stdout(io.StringIO()) as output:
            self.assertEqual(form.choice("First question", "", ["One", "Two"], input_fn), 1)
            self.assertEqual(form.choice("Second question", "", ["One", "Two"], input_fn), 1)
        transcript = output.getvalue()
        self.assertIn("\n\n" + "!" * 72 + "\n[ERROR]", transcript)
        self.assertIn("Please answer the same question again.", transcript)
        self.assertEqual(transcript.count("[ERROR]"), 1)
        self.assertGreater(transcript.index("Second question"), transcript.index("Please answer the same question again."))
        self.assertIn("\n\n" + "-" * 72 + "\nSecond question", transcript)
        self.assertNotIn("\033[", transcript)

    def test_color_auto_is_plain_when_redirected(self):
        with redirect_stdout(io.StringIO()) as output:
            ui.section("Heading")
            ui.error("Invalid value")
            ui.warning("Reference preparation pending")
        self.assertNotIn("\033[", output.getvalue())
        self.assertIn("[WARNING]", output.getvalue())

    def test_forced_colors_have_resets_and_never_mode_has_no_ansi(self):
        ui.configure("always")
        with redirect_stdout(io.StringIO()) as output:
            ui.error("Invalid value")
            ui.warning("Check the reference")
            ui.section("Next section")
        transcript = output.getvalue()
        self.assertIn("\033[1;31m", transcript)
        self.assertIn("\033[1;33m", transcript)
        self.assertIn("\033[1;36m", transcript)
        self.assertIn("\033[0m", transcript)
        ui.configure("never")
        with redirect_stdout(io.StringIO()) as plain:
            ui.error("Invalid value")
            ui.warning("Check the reference")
            ui.section("Next section")
        self.assertEqual(re.sub(r"\033\[[0-9;]*m", "", transcript), plain.getvalue())

    def test_no_color_and_dumb_term_disable_auto(self):
        class Terminal(io.StringIO):
            def isatty(self):
                return True
        for environment in ({"NO_COLOR": "1"}, {"TERM": "dumb"}):
            with self.subTest(environment=environment), patch.dict(os.environ, environment, clear=True):
                self.assertFalse(ui.color_enabled(Terminal()))

    def test_terminal_auto_supports_ansi_when_detected(self):
        class Terminal(io.StringIO):
            def isatty(self):
                return True
            def fileno(self):
                return 1
        with patch.dict(os.environ, {"TERM": "xterm"}, clear=True), patch.object(ui, "_windows_vt", return_value=True):
            self.assertTrue(ui.color_enabled(Terminal()))

    def test_cli_color_controls_are_available_without_running_analysis(self):
        with redirect_stdout(io.StringIO()) as help_text, self.assertRaises(SystemExit) as result:
            config_cli.main(["init", "--help"])
        self.assertEqual(result.exception.code, 0)
        self.assertIn("--color", help_text.getvalue())
        for mode, colored in (("always", True), ("never", False)):
            with self.subTest(mode=mode), patch("sys.stdin.isatty", return_value=False), \
                    patch("sys.stderr", new_callable=io.StringIO) as errors:
                status = config_cli.main(["init", "--interactive", "--color", mode])
            self.assertEqual(status, 2)
            self.assertEqual("\033[" in errors.getvalue(), colored)
            self.assertNotIn("Please answer the same question again", errors.getvalue())

    def test_answers_and_defaults_are_not_reprinted(self):
        ui.configure("always")
        with redirect_stdout(io.StringIO()) as output:
            value = form.text_input("Title", "", lambda prompt: "my run")
            selected = form.choice("Setting", "", ["One", "Two"], lambda prompt: "", default=2)
        self.assertEqual(value, "my run")
        self.assertEqual(selected, 2)
        self.assertNotIn("Answer:", output.getvalue())
        self.assertNotIn("Answer (default):", output.getvalue())
        self.assertNotIn("my run", output.getvalue())

    def test_live_input_sets_green_before_read_and_resets_after_interrupt(self):
        ui.configure("always")
        for error in (None, EOFError, KeyboardInterrupt):
            with self.subTest(error=error), redirect_stdout(io.StringIO()) as output, \
                    patch.object(ui, "_live_input_supported", return_value=True):
                def input_fn(prompt):
                    self.assertEqual(prompt, "")
                    self.assertTrue(output.getvalue().endswith("\033[92m"))
                    if error:
                        raise error()
                    return "answer"
                if error:
                    with self.assertRaises(error):
                        ui.read_input("Your input: ", input_fn)
                else:
                    self.assertEqual(ui.read_input("Your input: ", input_fn), "answer")
                self.assertTrue(output.getvalue().endswith("\033[0m"))

    def test_live_color_is_not_emitted_into_non_terminal_input(self):
        ui.configure("always")
        with redirect_stdout(io.StringIO()) as output:
            self.assertEqual(ui.read_input("Your input: ", lambda prompt: "value"), "value")
        self.assertNotIn("\033[", output.getvalue())

    def test_unknown_reference_location_heading_uses_question_renderer(self):
        from pathlib import Path
        import tempfile
        from recombination.config import run_config as rc
        with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as workspace:
            config, path = rc.new_template(workspace)
            config["reference"]["species"] = "Mus musculus"
            config["reference"]["assembly"] = "GRCm39"
            ui.configure("always")
            with redirect_stdout(io.StringIO()) as output:
                source = form.source_question(config["reference"], path, lambda prompt: "input/mouse.fa")
            self.assertEqual(source["location"], "input/mouse.fa")
            self.assertIn("-" * 72 + "\n\033[1;36m04. Genome input location\033[0m", output.getvalue())
            self.assertLess(output.getvalue().index("-" * 72), output.getvalue().index("04. Genome input location"))

    def test_nonhuman_validation_limitation_is_a_final_note_not_a_missing_prerequisite(self):
        from recombination.config import run_config as rc
        from pathlib import Path
        import tempfile
        with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as workspace:
            config, path = rc.new_template(workspace)
            config["reference"].update(species="Mus musculus", assembly="GRCm39",
                source={"kind": "fasta", "location": "input/mouse.fa"},
                chromosome_sizes={"kind": "local", "location": "input/sizes.csv"},
                cytobands={"kind": "local", "location": "input/bands.tsv"})
            rc.save_new_config(config, path)
            for name in ("mouse.fa", "sizes.csv", "bands.tsv"):
                (path.parent / "input" / name).write_text("fixture", encoding="utf-8")
            with redirect_stdout(io.StringIO()) as output:
                self.assertEqual(config_cli.report(path), 0)
            self.assertIn("Automatic species/assembly validation is limited to human references", output.getvalue())
            self.assertNotIn("Scientific analysis supports Homo sapiens only", output.getvalue())

    def test_download_progress_bar_preserves_metrics_in_terminal_and_redirected_output(self):
        import tempfile
        from pathlib import Path
        from recombination.config.run_config import new_template, save_new_config

        with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as workspace:
            config, path = new_template(workspace)
            save_new_config(config, path)
            for terminal in (True, False):
                with self.subTest(terminal=terminal):
                    output = io.StringIO()
                    with patch.object(config_cli, "PROJECT_ROOT", Path(workspace)), \
                            patch("recombination.core.pipeline_runner.Runner") as runner, \
                            redirect_stdout(output), patch.object(output, "isatty", return_value=terminal):
                        def emit_progress():
                            show = runner.call_args.kwargs["on_event"]
                            common = {"action": "PROGRESS", "stage_id": "S01", "unit": "bytes",
                                      "elapsed_seconds": 10, "rate_per_second": 5 * 1048576,
                                      "remaining_seconds": 10}
                            # Includes the offset already downloaded before a resumed transfer.
                            show({**common, "reason": "source: Downloading reference",
                                  "completed": 50 * 1048576, "total": 100 * 1048576})
                            show({**common, "reason": "source: Download complete",
                                  "completed": 100 * 1048576, "total": 100 * 1048576,
                                  "remaining_seconds": 0})
                            show({"action": "DONE", "stage_id": "S01", "state": "completed",
                                  "reason": "Download validated."})
                            return 3
                        runner.return_value.run.side_effect = emit_progress
                        self.assertEqual(config_cli.main(["--workspace", ".", "run", config["run"]["id"]]), 3)
                    transcript = output.getvalue()
                    self.assertIn("[########--------] 50.0 MiB / 100.0 MiB (50.0%)", transcript)
                    self.assertIn("[################] 100.0 MiB / 100.0 MiB (100.0%)", transcript)
                    self.assertIn("5.0 MiB/s", transcript)
                    self.assertIn("ETA 0m 10s", transcript)
                    self.assertIn("Download validated.", transcript)
                    self.assertEqual("\r" in transcript, terminal)

    def test_unknown_download_total_is_not_displayed_as_a_percentage(self):
        self.assertEqual(ui.progress_bar(4096, None), "[total unknown]")

    def test_terminal_progress_status_is_printed_before_next_stage(self):
        import tempfile
        from pathlib import Path
        from recombination.config.run_config import new_template, save_new_config
        from recombination.core.progress_lifecycle import ProgressLifecycle

        with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as workspace:
            config, path = new_template(workspace)
            save_new_config(config, path)
            for terminal in (True, False):
                for error, status, expected in ((None, "COMPLETED", "100.0%"),
                        (RuntimeError("failure"), "FAILED", "45.0%"),
                        (KeyboardInterrupt(), "INTERRUPTED", "45.0%")):
                    with self.subTest(terminal=terminal, status=status):
                        output = io.StringIO()
                        with patch.object(config_cli, "PROJECT_ROOT", Path(workspace)), \
                                patch("recombination.core.pipeline_runner.Runner") as runner, \
                                redirect_stdout(output), patch.object(output, "isatty", return_value=terminal):
                            def emit_progress():
                                show = runner.call_args.kwargs["on_event"]
                                tracker = ProgressLifecycle(lambda stage, state, action, reason, **data:
                                    show(dict(stage_id=stage, state=state, action=action, reason=reason, **data)))
                                try:
                                    with tracker.scope():
                                        tracker.update("S01", "Transfer", 1, 100, "bytes")
                                        tracker.update("S01", "Transfer", 45, 100, "bytes")
                                        if error is not None:
                                            raise error
                                except (RuntimeError, KeyboardInterrupt):
                                    pass
                                show({"action": "START", "state": "running", "stage_id": "S02", "reason": "Next operation"})
                                return 3
                            runner.return_value.run.side_effect = emit_progress
                            config_cli.main(["--workspace", ".", "run", config["run"]["id"]])
                        transcript = output.getvalue()
                        final = transcript[:transcript.index("S02 | START")].splitlines()[-2:]
                        self.assertTrue(any(expected in line and status in line for line in final), transcript)


if __name__ == "__main__":
    unittest.main()
