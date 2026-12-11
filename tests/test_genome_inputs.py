"""Genome suggestions and explicit reuse, using tiny local FASTA fixtures."""

import copy
import gzip
import io
import json
import tempfile
import unittest
import zipfile
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from recombination.cli import config_cli
from recombination.reference import genome_inputs as gi
from recombination.config import run_config as rc
from recombination.cli import setup_form as form
class GenomeInputTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name)
        self.config, self.path = rc.new_template(self.workspace)

    def inputs(self, values):
        values = iter(values)
        return lambda prompt: next(values)

    def genome(self, config_path, name="hs1.fa.gz"):
        path = config_path.parent / "input" / "genome" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        if name.endswith(".gz"):
            with gzip.open(path, "wb") as handle:
                handle.write(b">chr1\nACGTACGT\n")
        else:
            path.write_bytes(b">chr1\nACGTACGT\n")
        return path

    def test_empty_folder_is_explicit_and_new_runs_create_genome_subfolder(self):
        with redirect_stdout(io.StringIO()) as console:
            source = form.source_question(self.config["reference"], self.path, self.inputs([""]))
        self.assertIn("No genome FASTA files, compressed genome archives, or chromosome folders", console.getvalue())
        self.assertEqual(source["kind"], "url")
        rc.save_new_config(self.config, self.path)
        self.assertTrue((self.path.parent / "input" / "genome").is_dir())

    def test_plain_gzip_zip_and_chromosome_folder_are_listed(self):
        self.genome(self.path, "reference.fa")
        self.genome(self.path)
        self.genome(self.path, "chromosomes/chr1.txt")
        self.genome(self.path, "chromosomes/chr2.fa")
        folder = self.path.parent / "input" / "genome"
        with zipfile.ZipFile(folder / "genome.zip", "w") as archive:
            archive.writestr("genome.fa", ">chr1\nACGT\n")
        (folder / "unrelated.txt").write_text("not a FASTA")
        (folder / "unfinished.fa.gz").write_bytes(b"not gzip")
        with zipfile.ZipFile(folder / "unsafe.zip", "w") as archive:
            archive.writestr("../genome.fa", ">chr1\nACGT\n")
        current, previous = gi.discover_genomes(self.path)
        self.assertEqual(len(current), 4)
        self.assertEqual(previous, [])
        self.assertEqual({candidate["kind"] for candidate in current}, {"fasta", "chromosome_directory"})
        self.assertFalse(any("unsafe.zip" in candidate["relative"] for candidate in current))

    def test_current_run_selection_needs_no_copy(self):
        self.genome(self.path)
        pending = []
        with redirect_stdout(io.StringIO()) as console:
            source = form.source_question(self.config["reference"], self.path, self.inputs(["1"]), pending)
        self.assertEqual(source, {"kind": "fasta", "location": "input/genome/hs1.fa.gz"})
        self.assertEqual(pending, [])
        self.assertIn("Gzip-compressed FASTA", console.getvalue())
        self.assertNotIn(str(self.workspace), console.getvalue())

    def test_previous_run_copy_is_deferred_and_stays_inside_new_run(self):
        older, older_path = rc.new_template(self.workspace)
        rc.save_new_config(older, older_path)
        original = self.genome(older_path)
        pending = []
        with redirect_stdout(io.StringIO()) as console:
            source = form.source_question(self.config["reference"], self.path, self.inputs(["1"]), pending)
        self.assertEqual(len(pending), 1)
        self.assertFalse(self.path.parent.exists())
        self.assertNotIn("..", source["location"])
        self.assertIn("after you confirm Save", console.getvalue())
        self.config["reference"]["source"] = source
        rc.save_new_config(self.config, self.path)
        gi.materialize_reuse(pending[0], self.path, progress=lambda message: None)
        local = rc.resolve_path(source["location"], self.path)
        self.assertEqual(local.read_bytes(), original.read_bytes())
        record = json.loads(local.with_name(local.name + ".source.json").read_text())
        self.assertEqual(record["origin_run_id"], older["run"]["id"])
        self.assertEqual(record["identity_status"], "not_verified")
        with self.assertRaises(rc.ConfigError):
            gi.materialize_reuse(pending[0], self.path, progress=lambda message: None)

    def test_prior_chromosome_folder_copies_only_detected_fasta_files(self):
        older, older_path = rc.new_template(self.workspace)
        rc.save_new_config(older, older_path)
        original = self.genome(older_path, "chromosomes/chr1.fa").parent
        self.genome(older_path, "chromosomes/chr2.fa")
        (original / "notes.txt").write_text("unrelated notes")
        _, previous = gi.discover_genomes(self.path)
        source, plan = gi.plan_reuse(previous[0], self.path)
        self.config["reference"]["source"] = source
        rc.save_new_config(self.config, self.path)
        gi.materialize_reuse(plan, self.path, progress=lambda message: None)
        destination = rc.resolve_path(source["location"], self.path)
        self.assertTrue((destination / "chr1.fa").is_file())
        self.assertTrue((destination / "chr2.fa").is_file())
        self.assertFalse((destination / "notes.txt").exists())
        self.assertFalse((destination / ".genome-copy-incomplete").exists())

    def test_cancel_does_not_create_new_run_or_copy_genome(self):
        older, older_path = rc.new_template(self.workspace)
        rc.save_new_config(older, older_path)
        original = self.genome(older_path)
        # Select earlier input at question 06, then cancel at question 23.
        answers = [""] * 5 + ["1"] + [""] * 16 + ["2"]
        with redirect_stdout(io.StringIO()), patch.object(config_cli, "new_template", return_value=(self.config, self.path)):
            self.assertEqual(config_cli.setup(self.workspace, interactive=True, input_fn=self.inputs(answers)), 0)
        self.assertFalse(self.path.parent.exists())
        self.assertTrue(original.is_file())

    def test_save_uses_selected_previous_input_not_a_download_url(self):
        older, older_path = rc.new_template(self.workspace)
        rc.save_new_config(older, older_path)
        self.genome(older_path)
        answers = [""] * 5 + ["1"] + [""] * 17
        with redirect_stdout(io.StringIO()), patch.object(config_cli, "new_template", return_value=(self.config, self.path)):
            self.assertEqual(config_cli.setup(self.workspace, interactive=True, input_fn=self.inputs(answers)), 3)
        saved = rc.load_config(self.path)
        self.assertEqual(saved["reference"]["source"]["kind"], "fasta")
        self.assertTrue(rc.resolve_path(saved["reference"]["source"]["location"], self.path).is_file())

    def test_incomplete_folder_is_not_suggested(self):
        folder = self.genome(self.path, "chromosomes/chr1.fa").parent
        (folder / ".genome-copy-incomplete").write_text("incomplete")
        self.assertEqual(gi.discover_genomes(self.path)[0], [])

    def test_source_changed_after_listing_is_not_copied(self):
        older, older_path = rc.new_template(self.workspace)
        rc.save_new_config(older, older_path)
        original = self.genome(older_path, "genome.fa")
        _, candidates = gi.discover_genomes(self.path)
        source, plan = gi.plan_reuse(candidates[0], self.path)
        self.config["reference"]["source"] = source
        rc.save_new_config(self.config, self.path)
        original.write_bytes(b">chr1\nACGTACGTACGTACGT\n")
        with self.assertRaisesRegex(rc.ConfigError, "changed after"):
            gi.materialize_reuse(plan, self.path, progress=lambda message: None)
        self.assertFalse(rc.resolve_path(source["location"], self.path).exists())

    def test_interrupted_copy_reports_that_configuration_was_saved(self):
        older, older_path = rc.new_template(self.workspace)
        rc.save_new_config(older, older_path)
        self.genome(older_path)
        answers = [""] * 5 + ["1"] + [""] * 17
        with redirect_stdout(io.StringIO()) as console, \
                patch.object(config_cli, "new_template", return_value=(self.config, self.path)), \
                patch.object(config_cli, "materialize_reuse", side_effect=KeyboardInterrupt):
            status = config_cli.setup(self.workspace, interactive=True, input_fn=self.inputs(answers))
        self.assertEqual(status, 130)
        self.assertTrue(self.path.is_file())
        self.assertIn("input.json was saved", console.getvalue())
        self.assertNotIn("No input file was saved", console.getvalue())


if __name__ == "__main__":
    unittest.main()
