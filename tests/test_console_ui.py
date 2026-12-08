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


if __name__ == "__main__":
    unittest.main()
