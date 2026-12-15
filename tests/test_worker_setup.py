"""Worker setup prompts and saved initial settings; never starts the pipeline."""

import io
import tempfile
import unittest
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
from unittest.mock import patch

from recombination.cli import config_cli, setup_form as form
from recombination.config import run_config as rc
from recombination.core.pipeline_stages import default_stages


class WorkerSetupTests(unittest.TestCase):
    def setUp(self):
        capacity = patch("recombination.core.cpu_resources.cpu_capacity", return_value=3)
        capacity.start()
        self.addCleanup(capacity.stop)
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name).resolve()
        self.config, self.path = rc.new_template(self.workspace)

    @staticmethod
    def answers(values):
        values = iter(values)
        return lambda prompt: next(values)

    def test_default_global_limit_and_no_stage_questions(self):
        with redirect_stdout(io.StringIO()) as output:
            form.execution_questions(self.config, self.answers(["", ""]))
        self.assertEqual(self.config["execution"], {"max_workers": 2, "stage_workers": {}})
        self.assertIn("Default: 2\n", output.getvalue())
        self.assertIn("Default: [1] No", output.getvalue())
        self.assertNotIn("S04 worker limit", output.getvalue())

    def test_yes_asks_every_registered_parallel_stage_in_order(self):
        with redirect_stdout(io.StringIO()) as output:
            form.execution_questions(self.config, self.answers(["4", "2", "4", "1", "2", "3"]))
        self.assertEqual(self.config["execution"], {"max_workers": 4, "stage_workers": {"S04": 4, "S05": 1, "S09": 2, "S11": 3}})
        text = output.getvalue()
        self.assertLess(text.index("Maximum worker"), text.index("Set worker limits"))
        self.assertLess(text.index("Set worker limits"), text.index("S04 worker limit"))
        self.assertLess(text.index("S04 worker limit"), text.index("S05 worker limit"))
        self.assertLess(text.index("S05 worker limit"), text.index("S09 worker limit"))
        self.assertLess(text.index("S09 worker limit"), text.index("S11 worker limit"))
        self.assertEqual(set(rc.PARALLEL_STAGES), {stage.id for stage in default_stages() if stage.executor is not None})

    def test_invalid_values_retry_and_stage_limits_cannot_exceed_global(self):
        with redirect_stdout(io.StringIO()) as output:
            form.execution_questions(self.config, self.answers(["0", "-1", "1.5", "bad", "", "2", "3", "0", "2", "2.2", "", "", ""]))
        self.assertEqual(self.config["execution"], {"max_workers": 2, "stage_workers": {"S04": 2, "S05": 2, "S09": 2, "S11": 2}})
        self.assertEqual(output.getvalue().count("[ERROR]"), 7)
        self.assertIn("global maximum", output.getvalue())

    def test_existing_stage_defaults_are_preserved_and_clamped_to_new_ceiling(self):
        self.config["execution"] = {"max_workers": 4, "stage_workers": {"S04": 4, "S05": 1}}
        with redirect_stdout(io.StringIO()) as output:
            form.execution_questions(self.config, self.answers(["2", "", "", "", "", ""]))
        self.assertEqual(self.config["execution"], {"max_workers": 2, "stage_workers": {"S04": 2, "S05": 1, "S09": 2, "S11": 2}})
        self.assertIn("Default: [2] Yes", output.getvalue())

    def test_no_clears_previous_stage_overrides(self):
        self.config["execution"] = {"max_workers": 4, "stage_workers": {"S05": 1}}
        with redirect_stdout(io.StringIO()):
            form.execution_questions(self.config, self.answers(["3", "1"]))
        self.assertEqual(self.config["execution"], {"max_workers": 3, "stage_workers": {}})

    def test_setup_saves_custom_limits_and_summary_before_reference_review(self):
        answers = ["", "4", "2", "4", "1", "2", "3"] + [""] * 20
        with redirect_stdout(io.StringIO()) as output, patch.object(config_cli, "new_template", return_value=(self.config, self.path)), patch.object(config_cli, "report", return_value=3):
            self.assertEqual(config_cli.setup(self.workspace, interactive=True, input_fn=self.answers(answers)), 3)
        saved = rc.load_config(self.path)
        self.assertEqual(saved["execution"], {"max_workers": 4, "stage_workers": {"S04": 4, "S05": 1, "S09": 2, "S11": 3}})
        rc.validate_config(saved, self.path)
        text = output.getvalue()
        self.assertLess(text.index("[2/8] EXECUTION SETTINGS"), text.index("[3/8] REFERENCE GENOME"))
        self.assertIn("Maximum workers:", text)
        self.assertIn("S04 worker ceiling:", text)
        self.assertIn("S05 worker ceiling:", text)
        self.assertIn("S09 worker ceiling:", text)
        self.assertIn("S11 worker ceiling:", text)
        self.assertFalse(list(self.path.parent.rglob("*.csv")))

    def test_cancel_after_worker_selection_writes_nothing(self):
        answers = ["", "4", "2", "4", "1", "2", "3"] + [""] * 19 + ["2"]
        with redirect_stdout(io.StringIO()), patch.object(config_cli, "new_template", return_value=(self.config, self.path)):
            self.assertEqual(config_cli.setup(self.workspace, interactive=True, input_fn=self.answers(answers)), 0)
        self.assertFalse(self.path.parent.exists())

    def test_init_and_demo_flags_save_initial_limits_without_prompting(self):
        for demo in (False, True):
            with self.subTest(demo=demo), patch.object(config_cli, "PROJECT_ROOT", self.workspace), redirect_stdout(io.StringIO()), patch.object(
                    config_cli, "guided_config", side_effect=AssertionError("noninteractive init must not prompt")):
                before = set(self.workspace.glob("*/input.json"))
                arguments = ["--workspace", ".", "init", "--workers", "4", "--s05-workers", "1", "--s09-workers", "2", "--s11-workers", "3"] + (["--demo"] if demo else [])
                self.assertEqual(config_cli.main(arguments), 0)
                created = (set(self.workspace.glob("*/input.json")) - before).pop()
                self.assertEqual(rc.load_config(created)["execution"], {"max_workers": 4, "stage_workers": {"S05": 1, "S09": 2, "S11": 3}})

    def test_interactive_init_flags_seed_form_defaults(self):
        with patch.object(config_cli, "PROJECT_ROOT", self.workspace), patch("sys.stdin.isatty", return_value=True), patch.object(
                config_cli, "setup", return_value=0) as setup:
            self.assertEqual(config_cli.main(["--workspace", ".", "init", "--interactive", "--workers", "4", "--s05-workers", "1"]), 0)
        self.assertEqual(setup.call_args.kwargs["execution_defaults"], {"max_workers": 4, "S04": None, "S05": 1, "S09": None, "S11": None})
        self.assertTrue(setup.call_args.kwargs["interactive"])

    def test_invalid_init_limit_fails_before_creating_a_run(self):
        with patch.object(config_cli, "PROJECT_ROOT", self.workspace), redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()):
            self.assertEqual(config_cli.main(["--workspace", ".", "init", "--demo", "--workers", "0"]), 2)
        self.assertEqual(list(self.workspace.iterdir()), [])
