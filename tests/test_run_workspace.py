"""Run confinement, traversal rejection and filesystem-link regression tests."""

import copy
import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import Mock, patch

from recombination.cli import config_cli
from recombination.config import run_config as rc
from recombination.cli import setup_form as form
from recombination.core.path_utils import contained_path, require_relative, to_relative


class WorkspaceTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name)
        self.config, self.path = rc.new_template(self.workspace)
        self.root = self.path.parent
        self.root.mkdir()

    def inputs(self, values):
        values = iter(values)
        return lambda prompt: next(values)

    def test_new_run_has_one_common_root_and_no_parent_paths(self):
        rc.save_new_config(self.config, self.path)
        rc.reserve_output(self.config, self.path)
        self.assertEqual(self.root.parent, self.workspace)
        self.assertEqual(self.root.name, self.config["run"]["id"])
        self.assertTrue((self.root / "input").is_dir())
        self.assertTrue((self.root / "output").is_dir())
        marker = json.loads((self.root / "output" / ".run_identity.json").read_text())
        self.assertEqual(marker["input_file"], "input.json")
        self.assertNotIn("..", self.path.read_text())

    def test_parent_segments_rejected_in_all_local_config_fields(self):
        for value in ("../file", r"..\file", "input/../output", "input/sub/../../file", "input/.. /file"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                require_relative(value)
        for field in ("output_dir", "source", "chromosome_sizes", "cytobands"):
            config = copy.deepcopy(self.config)
            if field == "output_dir":
                config["paths"][field] = "../another-run/output"
            else:
                config["reference"][field] = {"kind": "fasta" if field == "source" else "local", "location": "../other/file"}
            with self.subTest(field=field), self.assertRaises(rc.ConfigError):
                rc.validate_config(config, self.path)

    def test_source_and_annotation_prompts_request_another_path(self):
        with redirect_stdout(io.StringIO()) as console:
            source = form.source_question(self.config["reference"], self.path,
                self.inputs(["2", "../shared.fa", "2", "input/genome.fa"]))
            annotation = form.annotation_question(self.config["reference"], "chromosome_sizes",
                self.inputs(["2", r"..\shared.csv", "input/lengths.csv"]), config_path=self.path)
        self.assertEqual(source["location"], "input/genome.fa")
        self.assertEqual(annotation["location"], "input/lengths.csv")
        self.assertIn("enter another path", " ".join(console.getvalue().split()))
        self.assertNotIn("../shared.fa", console.getvalue())

    def test_custom_output_prompt_retries_then_keeps_contained_path(self):
        answers = [""] * 10 + ["2", "../escape", "output/custom"] + [""] * 12
        with redirect_stdout(io.StringIO()) as console:
            config = form.guided_config(self.config, self.path, self.inputs(answers))
        self.assertEqual(config["paths"]["output_dir"], "output/custom")
        self.assertIn("enter another path", " ".join(console.getvalue().split()))
        self.assertNotIn("../escape", console.getvalue())

    def test_prepared_artifact_outside_run_is_rejected_before_validation(self):
        rc.save_new_config(self.config, self.path)
        external = self.workspace / "shared.fa"
        external.write_text(">chr1\nACGT\n")
        before = self.path.read_bytes()
        validator = Mock(return_value=True)
        with self.assertRaises(ValueError):
            rc.record_prepared_reference(self.path, "source", external, kind="fasta", validator=validator)
        validator.assert_not_called()
        self.assertEqual(before, self.path.read_bytes())

    def test_resolved_link_escape_is_rejected_even_without_link_permissions(self):
        # Simulate the OS returning another run as a symlink/junction destination.
        original_resolve = Path.resolve
        target = self.root / "linked"
        outside = self.workspace / "other-run"
        def resolve(path, *args, **kwargs):
            if path == target:
                return outside
            return original_resolve(path, *args, **kwargs)
        with patch.object(Path, "resolve", resolve), self.assertRaisesRegex(ValueError, "filesystem link"):
            contained_path("linked", self.root)

    def test_actual_directory_link_cannot_escape_run(self):
        outside = self.workspace / "outside"
        outside.mkdir()
        link = self.root / "linked"
        try:
            link.symlink_to(outside, target_is_directory=True)
        except OSError:
            self.skipTest("OS account cannot create directory symlinks; resolved-link behavior is tested separately")
        self.addCleanup(lambda: link.unlink(missing_ok=True))
        with self.assertRaises(ValueError):
            contained_path("linked/file.fa", self.root)

    def test_history_cannot_store_a_parent_path(self):
        self.config["reference"]["history"] = [{"asset": "source", "previous": self.config["reference"]["source"],
            "current": {"kind": "fasta", "location": "../outside.fa"}, "validated_at": "2026-12-08T00:00:00+00:00"}]
        with self.assertRaises(rc.ConfigError):
            rc.validate_config(self.config, self.path)

    def test_cli_selects_only_runs_inside_configured_workspace(self):
        rc.save_new_config(self.config, self.path)
        args = ["--workspace", to_relative(self.workspace, config_cli.PROJECT_ROOT)]
        with redirect_stdout(io.StringIO()):
            self.assertEqual(config_cli.main(args + ["validate", self.config["run"]["id"]]), 3)
            self.assertEqual(config_cli.main(args + ["--run", self.config["run"]["id"]]), 3)
        for selector in ("../outside/input.json", "other/input.json"):
            with patch("sys.stderr", new_callable=io.StringIO):
                self.assertEqual(config_cli.main(args + ["validate", selector]), 2)

    def test_run_selection_link_cannot_redirect_to_another_run(self):
        rc.save_new_config(self.config, self.path)
        alias, alias_path = rc.new_template(self.workspace)
        original_resolve = Path.resolve
        def resolve(path, *args, **kwargs):
            if path == alias_path:
                return self.path
            return original_resolve(path, *args, **kwargs)
        args = ["--workspace", to_relative(self.workspace, config_cli.PROJECT_ROOT), "validate", alias["run"]["id"]]
        with patch.object(Path, "resolve", resolve), patch("sys.stderr", new_callable=io.StringIO) as errors:
            self.assertEqual(config_cli.main(args), 2)
        self.assertIn("cannot redirect", errors.getvalue())

    def test_invalid_cli_command_does_not_echo_parent_path(self):
        with patch("sys.stderr", new_callable=io.StringIO) as errors, self.assertRaises(SystemExit) as status:
            config_cli.main(["../private/input.json"])
        self.assertEqual(status.exception.code, 2)
        self.assertNotIn("../private", errors.getvalue())


if __name__ == "__main__":
    unittest.main()
