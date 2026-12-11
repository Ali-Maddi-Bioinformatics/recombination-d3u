"""Approved form behavior and prepared-reference updates on tiny fixtures."""

import copy
import io
import json
import shutil
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from recombination.cli import config_cli
from recombination.reference import reference_sources as sources
from recombination.config import run_config as rc
from recombination.cli import setup_form as form
from recombination.core.path_utils import to_relative
from recombination.core.path_utils import require_relative


class FormTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.config, self.path = rc.new_template(self.root)
        self.workspace = self.root
        self.root = self.path.parent
        self.root.mkdir(parents=True, exist_ok=True)

    def answers(self, values):
        answers = iter(values)
        return lambda prompt: next(answers)

    def test_all_defaults_form_has_approved_text_and_saves_human_defaults(self):
        with redirect_stdout(io.StringIO()) as console:
            result = form.guided_config(self.config, self.path, self.answers([""] * 23))
        self.assertIsNotNone(result)
        self.assertEqual(result["reference"]["source"]["kind"], "url")
        self.assertEqual(result["reference"]["source"]["location"], sources.ASSEMBLIES["hs1"]["genome"])
        self.assertEqual(result["reference"]["verification"]["assembly"]["status"], "matched")
        self.assertTrue(result["optional_analyses"]["cenp_b"])
        output = console.getvalue()
        for heading in ("[1/8] RUN INFORMATION", "[2/8] EXECUTION SETTINGS", "[3/8] REFERENCE GENOME", "[4/8] CHROMOSOMES AND SEQUENCE PATTERNS",
                        "[5/8] OUTPUT LOCATION", "[6/8] ANALYSIS SETTINGS", "[7/8] REQUESTED RESULTS", "[8/8] REVIEW AND SAVE"):
            self.assertIn(heading, output)
        self.assertIn("23. Save these settings?", output)
        self.assertEqual(result["execution"], {"max_workers": rc.default_workers(), "stage_workers": {}})
        self.assertNotIn("Genome input type\n", output)
        for removed in ("This title does not change", "Your answers will be saved", "does not start scientific analysis"):
            self.assertNotIn(removed, output)
        self.assertIn("Default: [1] hs1", output)
        self.assertIn("Input file:", output)

    def test_numeric_menu_and_required_text_repeat_without_consuming_next_field(self):
        with redirect_stdout(io.StringIO()) as console:
            selected = form.choice("Question", "", ["One", "Two"], self.answers(["yes", "3", ""]), default=2)
            required = form.text_input("Location", "", self.answers(["", "data.fa"]))
        self.assertEqual(selected, 2)
        self.assertEqual(required, "data.fa")
        self.assertIn("Please choose one of: 1, 2", console.getvalue())
        self.assertIn("This field is required and has no default", console.getvalue())

    def test_custom_examples_use_defaults_and_reject_bad_numbers(self):
        cases = [(1000000, 1, False), (15, 1, False), (1000000, 0, False),
                 (2500000, 0, False), (0.05, 0, True), (600, 1, False)]
        for value, minimum, fraction in cases:
            with self.subTest(value=value), redirect_stdout(io.StringIO()) as console:
                result = form.custom_number("Setting", "", value, str(value),
                    self.answers(["2", "nan" if fraction else "-1", str(value)]), minimum=minimum, fraction=fraction)
            self.assertEqual(result, value)
            self.assertIn("Example: " + str(value), console.getvalue())

    def test_custom_motifs_retry_before_moving_to_output_question(self):
        answers = [""] * 9 + ["2", "(AA)3", "(AT)3,(AT)3", "(AT)3,", "(AT)2", "(at)3, (ta)3"] + [""] * 13
        with redirect_stdout(io.StringIO()) as console:
            result = form.guided_config(self.config, self.path, self.answers(answers))
        self.assertEqual(result["motifs"], ["(AT)3", "(TA)3"])
        transcript = console.getvalue()
        before_output = transcript.split("11. Output folder")[0]
        self.assertEqual(before_output.count("[ERROR]"), 4)
        self.assertNotIn("[ERROR]", transcript.split("11. Output folder")[1])
        self.assertIn("12 default D3U patterns", before_output)

    def test_motif_validation_allows_only_default_subset_for_file_inputs(self):
        self.assertEqual(rc.validate_motifs(list(rc.MOTIFS)), rc.MOTIFS)
        self.assertEqual(rc.validate_motifs([" (at)3 ", "(TA)3"]), ["(AT)3", "(TA)3"])
        for values in ([], [""], ["(AA)3"], ["(CC)3"], ["(GG)3"], ["(TT)3"],
                       ["(AT)2"], ["(AT)3", "(at)3"], ["(AT)3", None]):
            with self.subTest(values=values), self.assertRaises(rc.ConfigError):
                rc.validate_motifs(values)
        self.config["motifs"] = ["(AA)3"]
        with self.assertRaisesRegex(rc.ConfigError, "12 default"):
            rc.validate_config(self.config, self.path)

    def test_path_detection_and_ambiguous_path_menu(self):
        directory = self.root / "chromosomes"
        directory.mkdir()
        with redirect_stdout(io.StringIO()):
            self.assertEqual(form.detect_source(to_relative(directory, self.path.parent), self.path, self.answers([]))["kind"], "chromosome_directory")
            self.assertEqual(form.detect_source("data.fa.gz", self.path, self.answers([]))["kind"], "fasta")
            self.assertEqual(form.detect_source("future_folder", self.path, self.answers(["2"]))["kind"], "chromosome_directory")
            self.assertIsNone(form.detect_source("future_folder", self.path, self.answers(["3"])))
        with self.assertRaises(rc.ConfigError):
            form.detect_source("ftp://example.org/data.fa", self.path, self.answers([]))

    def test_mismatch_override_is_explicit_and_saved(self):
        ref = self.config["reference"]
        ref["assembly"] = "hg38"
        with redirect_stdout(io.StringIO()) as console:
            self.assertTrue(form.review_identity(ref, self.path, self.answers(["2"])))
        record = ref["verification"]["assembly"]
        self.assertEqual(record["status"], "user_override")
        self.assertEqual(record["selected"], "hg38")
        self.assertEqual(record["reported"], "hs1")
        self.assertIn("REFERENCE MISMATCH", console.getvalue())
        self.assertFalse(any("identity review is required" in issue for issue in rc.prerequisite_issues(self.config, self.path)))

    def test_use_source_identity_refreshes_annotation_suggestions(self):
        ref = self.config["reference"]
        ref["assembly"] = "hg38"
        with redirect_stdout(io.StringIO()):
            form.review_identity(ref, self.path, self.answers(["1"]))
            asset = form.annotation_question(ref, "chromosome_sizes", self.answers([""]))
        self.assertEqual(ref["assembly"], "hs1")
        self.assertEqual(asset["location"], sources.ASSEMBLIES["hs1"]["chromosome_sizes"])

    def test_change_input_location_does_not_create_an_override(self):
        ref = self.config["reference"]
        ref["assembly"] = "hg38"
        with redirect_stdout(io.StringIO()):
            self.assertFalse(form.review_identity(ref, self.path, self.answers(["3"])))
        self.assertEqual(ref["verification"], {})

    def test_species_mismatch_can_use_reported_species(self):
        ref = self.config["reference"]
        ref["species"] = "Mus musculus"
        with redirect_stdout(io.StringIO()) as console:
            form.review_identity(ref, self.path, self.answers(["1"]))
        self.assertEqual(ref["species"], sources.HUMAN)
        self.assertEqual(ref["verification"]["species"]["reported"], sources.HUMAN)
        self.assertIn("REFERENCE MISMATCH — SPECIES", console.getvalue())

    def test_existing_unknown_extension_needs_type_confirmation(self):
        artifact = self.root / "untyped.data"
        artifact.write_text(">chr1\nACGT\n", encoding="utf-8")
        with redirect_stdout(io.StringIO()):
            source = form.detect_source(to_relative(artifact, self.path.parent), self.path, self.answers(["1"]))
        self.assertEqual(source["kind"], "fasta")

    def test_unknown_local_identity_does_not_guess_from_filename(self):
        source = {"kind": "fasta", "location": to_relative(self.root / "hg38.fa", self.path.parent)}
        self.assertEqual(sources.identify_reference(source, self.path), {})
        self.assertEqual(sources.url_identity("https://example.org/goldenPath/hs1/bigZips/hs1.fa.gz"), {})
        self.config["reference"]["source"] = source
        with redirect_stdout(io.StringIO()) as console:
            form.review_identity(self.config["reference"], self.path, self.answers([]))
        self.assertIn("Not verified", console.getvalue())

    def test_small_local_assembly_report_can_report_species_and_assembly(self):
        report = self.root / "assembly_report.txt"
        report.write_text("# Organism name: Homo sapiens (human)\n# Assembly name: GRCh38.p14\n"
                          "# GenBank assembly accession: GCA_000001405.29\n", encoding="utf-8")
        found = sources.identify_reference({"kind": "fasta", "location": to_relative(self.root / "sequence.fa", self.path.parent)}, self.path)
        self.assertEqual(found["species"], sources.HUMAN)
        self.assertEqual(found["assembly"], "hg38")
        self.assertIn("sequence linkage pending", found["evidence"])

    def test_nonhuman_has_no_automatic_assembly_or_human_chromosome_menu(self):
        answers = ["", "", "", "2", "Mus musculus", "GRCm39", to_relative(self.root / "mouse.fa", self.path.parent),
                   "", "", "chr1"] + [""] * 14
        with redirect_stdout(io.StringIO()) as console:
            result = form.guided_config(self.config, self.path, self.answers(answers))
        self.assertIsNotNone(result)
        self.assertNotIn("[1] hs1", console.getvalue())
        self.assertNotIn("All 25 human chromosomes", console.getvalue())
        self.assertFalse(any("Homo sapiens only" in issue for issue in rc.prerequisite_issues(result)))
        self.assertNotIn("Scientific analysis supports Homo sapiens only", console.getvalue())
        self.assertGreater(console.getvalue().index("Automatic species/assembly validation"),
                           console.getvalue().index("[8/8] REVIEW AND SAVE"))
        self.assertNotIn("[WARNING]", console.getvalue().split("[8/8] REVIEW AND SAVE")[0])
        self.assertEqual(result["reference"]["chromosome_sizes"]["kind"], "calculate")

    def test_custom_url_annotations_and_format_options(self):
        with redirect_stdout(io.StringIO()):
            asset = form.annotation_question(self.config["reference"], "cytobands",
                self.answers(["2", "https://example.org/cytobands.json"]))
        self.config["reference"]["cytobands"] = asset
        rc.validate_config(self.config, self.path)
        self.assertEqual(asset["kind"], "url")

    def test_noninteractive_mismatch_requires_explicit_review(self):
        self.config["reference"]["assembly"] = "hg38"
        self.assertTrue(any("identity review is required" in issue for issue in rc.prerequisite_issues(self.config, self.path)))

    def test_old_layout_requires_explicit_migration_without_mutation(self):
        self.config["schema_version"] = 1
        self.config["reference"]["chromosome_sizes"] = None
        self.config["reference"]["cytobands"] = None
        del self.config["reference"]["history"]
        del self.config["reference"]["verification"]
        before = copy.deepcopy(self.config)
        with self.assertRaisesRegex(rc.ConfigError, "migration"):
            rc.validate_config(self.config, self.path)
        self.assertEqual(before, self.config)

    def test_update_after_validation_preserves_original_source_and_run_paths(self):
        rc.save_new_config(self.config, self.path)
        rc.reserve_output(self.config, self.path)
        local = rc.resolve_path(self.config["paths"]["output_dir"], self.path) / "prepared.fa"
        local.write_text(">chr1\nACGT\n", encoding="utf-8")
        updated = rc.record_prepared_reference(self.path, "source", local, kind="fasta",
            validator=lambda artifact: artifact.read_text().startswith(">chr1"))
        self.assertEqual(updated["run"], self.config["run"])
        self.assertEqual(updated["paths"], self.config["paths"])
        self.assertEqual(updated["reference"]["history"][0]["previous"], self.config["reference"]["source"])
        self.assertEqual(updated["reference"]["source"]["kind"], "fasta")
        self.assertEqual(rc.load_config(self.path), updated)
        self.assertFalse(any("download/preparation" in issue for issue in rc.prerequisite_issues(rc.validate_config(updated, self.path))))
        unchanged = self.path.read_bytes()
        rc.record_prepared_reference(self.path, "source", local, kind="fasta", validator=lambda artifact: True)
        self.assertEqual(unchanged, self.path.read_bytes())

    def test_failed_or_interrupted_preparation_does_not_change_input(self):
        rc.save_new_config(self.config, self.path)
        local = self.root / "sizes.csv"
        local.write_text("Chromosome,Size\nchr1,4\n", encoding="utf-8")
        before = self.path.read_bytes()
        with self.assertRaises(rc.ConfigError):
            rc.record_prepared_reference(self.path, "chromosome_sizes", local, validator=lambda artifact: False)
        self.assertEqual(before, self.path.read_bytes())
        with patch.object(rc.os, "replace", side_effect=OSError("interrupted")), self.assertRaises(OSError):
            rc.record_prepared_reference(self.path, "chromosome_sizes", local, validator=lambda artifact: True)
        self.assertEqual(before, self.path.read_bytes())
        from recombination.core.pipeline_runner import run_lock
        with run_lock(self.path.with_name("input.json.update.lock")):
            pass  # The persistent lock file must be unlocked after either failure.
        self.assertFalse(list(self.path.parent.glob(".input-*.tmp")))

    def test_prepared_annotations_and_directory_are_reusable(self):
        rc.save_new_config(self.config, self.path)
        for asset in ("chromosome_sizes", "cytobands"):
            local = self.root / (asset + ".txt")
            local.write_text("validated fixture", encoding="utf-8")
            rc.record_prepared_reference(self.path, asset, local, validator=lambda artifact: True)
        folder = self.root / "chromosomes"
        folder.mkdir()
        (folder / "chr1.fa").write_text(">chr1\nACGT\n", encoding="utf-8")
        rc.record_prepared_reference(self.path, "source", folder, kind="chromosome_directory", validator=lambda artifact: True)
        config = rc.validate_config(rc.load_config(self.path), self.path)
        self.assertEqual(rc.prerequisite_issues(config), [])
        self.assertEqual(len(config["reference"]["history"]), 3)

    def test_absolute_user_paths_are_rejected_on_every_platform(self):
        invalid = ["/var/private/data.fa", "C:/Users/private/data.fa", r"C:\Users\private\data.fa",
                   r"\\server\private\data.fa", "C:private/data.fa", "~/private/data.fa"]
        for value in invalid:
            with self.subTest(value=value):
                with self.assertRaises(ValueError):
                    require_relative(value)
                config = copy.deepcopy(self.config)
                config["reference"]["source"] = {"kind": "fasta", "location": value}
                with self.assertRaises(rc.ConfigError) as error:
                    rc.validate_config(config, self.path)
                self.assertNotIn(value, str(error.exception))
                with redirect_stdout(io.StringIO()), self.assertRaises(SystemExit) as status:
                    with patch("sys.stderr", new_callable=io.StringIO) as errors:
                        config_cli.main(["--config", value])
                self.assertEqual(status.exception.code, 2)
                self.assertNotIn(value, errors.getvalue())
        self.assertEqual(require_relative(r"references\hs1.fa"), "references/hs1.fa")

    def test_form_reports_and_saved_records_do_not_expose_absolute_paths(self):
        with redirect_stdout(io.StringIO()) as console, \
                patch.object(config_cli, "new_template", return_value=(self.config, self.path)):
            self.assertEqual(config_cli.setup(self.workspace, interactive=True, input_fn=self.answers([""] * 23)), 3)
        self.assertNotIn(str(self.root), console.getvalue())
        self.assertNotIn(self.root.as_posix(), console.getvalue())
        saved = self.path.read_text(encoding="utf-8")
        output = rc.resolve_path(json.loads(saved)["paths"]["output_dir"], self.path)
        marker = (output / ".run_identity.json").read_text(encoding="utf-8")
        self.assertNotIn(str(self.root), saved)
        self.assertNotIn(str(self.root), marker)
        self.assertEqual(json.loads(saved)["paths"]["input_dir"], "input")
        self.assertFalse(Path(json.loads(marker)["input_file"]).is_absolute())
        with redirect_stdout(io.StringIO()) as report:
            config_cli.report(self.path)
        self.assertNotIn(str(self.root), report.getvalue())
        with self.assertRaises(rc.ConfigError) as error:
            rc.load_config(self.root / "missing.json")
        self.assertNotIn(str(self.root), str(error.exception))

    def test_workspace_relocation_keeps_ownership_and_relative_links_valid(self):
        rc.save_new_config(self.config, self.path)
        rc.reserve_output(self.config, self.path)
        moved = self.workspace / "relocated" / self.config["run"]["id"]
        shutil.copytree(self.root, moved)
        moved_input = moved / self.path.relative_to(self.root)
        loaded = rc.load_config(moved_input)
        resolved = rc.validate_config(loaded, moved_input)
        self.assertEqual(resolved["paths"]["input_dir"], str(moved_input.parent / "input"))
        self.assertTrue(Path(resolved["paths"]["output_dir"]).is_dir())

    def test_internal_preparation_paths_are_saved_as_relative_history(self):
        rc.save_new_config(self.config, self.path)
        rc.reserve_output(self.config, self.path)
        artifact = self.root / "sizes.csv"
        artifact.write_text("Chromosome,Size\nchr1,4\n", encoding="utf-8")
        updated = rc.record_prepared_reference(self.path, "chromosome_sizes", artifact, validator=lambda value: True)
        current = updated["reference"]["history"][-1]["current"]["location"]
        self.assertFalse(Path(current).is_absolute())
        self.assertEqual(rc.resolve_path(current, self.path), artifact)


if __name__ == "__main__":
    unittest.main()
