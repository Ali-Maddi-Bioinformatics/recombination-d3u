"""M1 acceptance checks with temporary, tiny files; no scientific analysis."""

import copy
import io
import json
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from recombination.cli import config_cli
import main
from recombination.config import run_config as rc
from recombination.core.path_utils import to_relative


class ConfigurationTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.config, self.path = rc.new_template(self.root)
        self.workspace = self.root
        self.root = self.path.parent
        self.root.mkdir(parents=True, exist_ok=True)
        self.config["reference"]["assembly"] = "hs1"
        self.config["reference"]["source"] = {"kind": "fasta", "location": "references/tiny.fa"}
        self.config["reference"]["chromosome_sizes"] = None
        self.config["reference"]["cytobands"] = None

    def ready(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        references = self.path.parent / "references"
        references.mkdir(exist_ok=True)
        (references / "tiny.fa").write_text(">chr1\nACACAC\n", encoding="utf-8")
        for key in ("chromosome_sizes", "cytobands"):
            (references / key).write_text("fixture\n", encoding="utf-8")
            self.config["reference"][key] = "references/" + key
        rc.save_new_config(self.config, self.path)

    def test_roundtrip_preserves_identity_and_resolves_relative_paths(self):
        rc.save_new_config(self.config, self.path)
        before = self.path.read_bytes()
        first = rc.validate_config(rc.load_config(self.path), self.path)
        second = rc.validate_config(rc.load_config(self.path), self.path)
        self.assertEqual(first, second)
        self.assertEqual(before, self.path.read_bytes())
        self.assertEqual(first["reference"]["source"]["location"],
                         str(self.path.parent / "references" / "tiny.fa"))
        self.assertEqual(first["run"]["id"], self.config["run"]["id"])
        self.assertFalse(Path(first["paths"]["output_dir"]).exists())

    def test_templates_unique_with_approved_defaults(self):
        first, first_path = rc.new_template(self.workspace)
        second, _ = rc.new_template(self.workspace)
        self.assertNotEqual(first["run"]["id"], second["run"]["id"])
        self.assertEqual(first_path.parent.name, first["run"]["id"])
        self.assertEqual(first["paths"], {"input_dir": "input", "output_dir": "output"})
        rc.validate_config(first, first_path)
        self.assertEqual(first["reference"]["assembly"], "hs1")
        self.assertTrue(first["optional_analyses"]["cenp_b"])

    def test_never_overwrite_input(self):
        rc.save_new_config(self.config, self.path)
        before = self.path.read_bytes()
        with self.assertRaises(FileExistsError):
            rc.save_new_config({}, self.path)
        self.assertEqual(self.path.read_bytes(), before)

    def test_invalid_fields_and_aliases(self):
        cases = [("schema_version", True), ("chromosomes", ["chr1", "chr01"]),
                 ("motifs", ["(AT)3", "(at)3"]), ("motifs", ["(AT)2"])]
        for field, value in cases:
            with self.subTest(field=field, value=value):
                config = copy.deepcopy(self.config)
                config[field] = value
                with self.assertRaisesRegex(rc.ConfigError, field):
                    rc.validate_config(config, self.path)
        for key, value in (("bin_size_bp", -1), ("bin_size_bp", True),
                           ("alpha", float("nan")), ("alpha", 1), ("local_radius_bins", 1.5)):
            config = copy.deepcopy(self.config)
            config["analysis"][key] = value
            with self.subTest(field=key), self.assertRaisesRegex(rc.ConfigError, key):
                rc.validate_config(config, self.path)
        config = copy.deepcopy(self.config)
        config["outputs"]["statistcs"] = True
        with self.assertRaisesRegex(rc.ConfigError, "unknown field"):
            rc.validate_config(config, self.path)

    def test_invalid_json_and_duplicate_fields(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        for content in ('{"schema_version":', '{"schema_version":1,"schema_version":2}'):
            self.path.write_text(content, encoding="utf-8")
            with self.assertRaises(rc.ConfigError):
                rc.load_config(self.path)

    def test_output_is_separate_and_owned(self):
        config = copy.deepcopy(self.config)
        config["paths"]["output_dir"] = "input/results"
        with self.assertRaisesRegex(rc.ConfigError, "without nesting"):
            rc.validate_config(config, self.path)
        rc.reserve_output(self.config, self.path)
        rc.reserve_output(self.config, self.path)
        rc.validate_config(self.config, self.path)
        other, _ = rc.new_template(self.root)
        other["paths"]["output_dir"] = self.config["paths"]["output_dir"]
        with self.assertRaisesRegex(rc.ConfigError, "another run"):
            rc.reserve_output(other, self.path)
        # A copied config cannot take over an output directory bound to its old file.
        with self.assertRaisesRegex(rc.ConfigError, "input.json"):
            rc.check_output_location(self.config, self.path.with_name("copy.json"))

    def test_existing_unowned_output_not_adopted(self):
        output = rc.resolve_path(self.config["paths"]["output_dir"], self.path)
        output.mkdir(parents=True)
        with self.assertRaisesRegex(rc.ConfigError, "unowned"):
            rc.reserve_output(self.config, self.path)
        self.assertEqual(list(output.iterdir()), [])

    def test_reserving_relative_output_uses_input_file_directory(self):
        self.config["paths"]["output_dir"] = "results/relative_run"
        expected = rc.resolve_path(self.config["paths"]["output_dir"], self.path)
        rc.save_new_config(self.config, self.path)
        rc.reserve_output(rc.load_config(self.path), self.path)
        self.assertTrue((expected / ".run_identity.json").is_file())
        resolved = rc.validate_config(rc.load_config(self.path), self.path)
        self.assertEqual(resolved["paths"]["output_dir"], str(expected))

    def test_missing_prerequisites_are_not_invalid_configuration(self):
        config = rc.validate_config(self.config, self.path)
        issues = rc.prerequisite_issues(config)
        self.assertEqual(len(issues), 3)
        self.config["reference"]["source"] = {"kind": "url", "location": "https://example.org/ref.fa.gz"}
        config = rc.validate_config(self.config, self.path)
        self.assertIn("no network request", rc.prerequisite_issues(config)[0])
        self.config["reference"]["source"]["location"] = "https://user:password@example.org/ref.fa"
        with self.assertRaisesRegex(rc.ConfigError, "without embedded credentials"):
            rc.validate_config(self.config, self.path)

    def test_validation_from_another_cwd_is_read_only(self):
        self.ready()
        result = subprocess.run([sys.executable, str(Path(main.__file__).resolve()),
                                 "--workspace", to_relative(self.workspace, Path(main.__file__).resolve().parent),
                                 "validate", self.config["run"]["id"]], cwd=self.root,
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("paths are available", result.stdout)
        self.assertFalse(rc.resolve_path(self.config["paths"]["output_dir"], self.path).exists())

    def test_noninteractive_missing_input_never_prompts(self):
        result = subprocess.run([sys.executable, str(Path(main.__file__).resolve()),
                                 "--workspace", to_relative(self.workspace, Path(main.__file__).resolve().parent),
                                 "--run", self.config["run"]["id"]], input="", capture_output=True, text=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn("cannot read", result.stderr)
        self.assertFalse(self.path.exists())

    def test_template_cli_and_blocked_exit_status(self):
        with redirect_stdout(io.StringIO()):
            status = config_cli.main(["init", "--workspace", to_relative(self.workspace, config_cli.PROJECT_ROOT)])
        self.assertEqual(status, 0)
        path = next(self.workspace.glob("run_*/input.json"))
        template = rc.load_config(path)
        self.assertTrue((rc.resolve_path(template["paths"]["output_dir"], path) / ".run_identity.json").is_file())
        template["reference"] = self.config["reference"]
        # Simulate the documented manual editing of the generated template.
        path.write_text(json.dumps(template), encoding="utf-8")
        with redirect_stdout(io.StringIO()) as console:
            status = config_cli.main(["--workspace", to_relative(self.workspace, config_cli.PROJECT_ROOT),
                                      "validate", template["run"]["id"]])
        self.assertEqual(status, 3)
        self.assertIn("Configuration valid", console.getvalue())
        self.assertIn("Reference preparation pending", console.getvalue())

    def test_wizard_persists_same_contract_and_reloads(self):
        # Fill required fields and accept all other defaults, including missing annotations.
        answers = iter(["", "", "", "", "", "2", "references/tiny.fa"] + [""] * 17)
        with redirect_stdout(io.StringIO()), patch.object(config_cli, "report", return_value=3) as report, \
                patch.object(config_cli, "new_template", return_value=(self.config, self.path)):
            status = config_cli.setup(self.workspace, interactive=True, input_fn=lambda prompt: next(answers))
        self.assertEqual(status, 3)
        report.assert_called_once_with(self.path, prepare_output=True, show_notes=False)
        saved = rc.load_config(self.path)
        self.assertEqual(set(saved), set(self.config))
        self.assertEqual(saved["reference"]["source"]["kind"], "fasta")
        self.assertEqual(saved["reference"]["assembly"], "hs1")
        rc.validate_config(saved, self.path)

    def test_legacy_two_path_dispatch_cannot_bypass_run_selection(self):
        with patch.object(main, "legacy_main") as legacy, patch("sys.stderr", new_callable=io.StringIO), \
                self.assertRaises(SystemExit) as status:
            main.main(["genome", "patterns.txt"])
        self.assertEqual(status.exception.code, 2)
        legacy.assert_not_called()

    def test_guided_cancellation_writes_nothing(self):
        answers = iter([""] * 22 + ["2"])
        with redirect_stdout(io.StringIO()), patch.object(config_cli, "new_template", return_value=(self.config, self.path)):
            self.assertEqual(config_cli.setup(self.workspace, interactive=True,
                                              input_fn=lambda prompt: next(answers)), 0)
        self.assertFalse(self.path.exists())
        self.assertFalse((self.root / "output").exists())

    def test_setup_without_arguments_is_noninteractive_error(self):
        result = subprocess.run([sys.executable, str(Path(main.__file__).resolve())],
                                input="", capture_output=True, text=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn("supply --run", result.stderr)

    def test_configuration_entry_point_does_not_import_scientific_modules(self):
        result = subprocess.run([sys.executable, "-c",
            "import main, sys; "
            "assert not any(name in sys.modules for name in "
            "('recombination.legacy.circos_plot', 'recombination.legacy.statistics_analysis', "
            "'recombination.legacy.colonies', 'matplotlib', 'pandas')); "
            "raise SystemExit(main.main(['--help']))"],
            cwd=Path(main.__file__).resolve().parent, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("--config", result.stdout)

if __name__ == "__main__":
    unittest.main()
