"""M3 acceptance on tiny sequences and loopback HTTP; never downloads a genome."""

import copy
import gzip
import io
import json
import tempfile
import threading
import unittest
import zipfile
from contextlib import redirect_stdout
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from unittest.mock import patch

from recombination.cli import config_cli
from recombination.config import run_config as rc
from recombination.core.pipeline_runner import Runner, StageError, atomic_json, read_json
from recombination.core.pipeline_stages import reference_stages_for
from recombination.reference.reference_io import download, canonical_name, read_lengths, read_cytobands, fasta_parts, BLOCK
from recombination.reference.reference_preparation import original_asset

FASTA = b">1 synthetic\nACGTacgtNN\n>chr02\nATATATRY\n>MT\nACGT\n"
BANDS = b"chr1\t0\t5\tp1\tgneg\nchr1\t5\t10\tq1\tacen\nchr2\t0\t8\tp1\tacen\n"
LENGTHS = b"chr1\t10\nchr2\t8\nchrM\t4\n"


class HTTPFixture(BaseHTTPRequestHandler):
    def log_message(self, *args):
        pass

    def do_GET(self):
        self.server.requests.append((self.path, self.headers.get("Range")))
        if self.path not in self.server.payloads:
            self.send_error(404)
            return
        data = self.server.payloads[self.path]
        ranged = self.headers.get("Range") and self.headers.get("If-Range") == '"fixture-v1"'
        offset = int(self.headers["Range"].split("=")[1].split("-")[0]) if ranged else 0
        if self.path == "/ignore-range":
            ranged, offset = False, 0
        self.send_response(206 if ranged else 200)
        self.send_header("ETag", '"fixture-v1"')
        self.send_header("Content-Length", str(len(data) - offset))
        if ranged:
            self.send_header("Content-Range", "bytes %d-%d/%d" % (offset, len(data) - 1, len(data)))
        self.end_headers()
        if self.path == "/interrupt" and not ranged:
            self.wfile.write(data[:13])
            self.wfile.flush()
            self.close_connection = True
        else:
            self.wfile.write(data[offset:])


class PreparationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.server = ThreadingHTTPServer(("127.0.0.1", 0), HTTPFixture)
        cls.server.payloads = {"/genome.fa.gz": gzip.compress(FASTA), "/sizes": LENGTHS, "/bands": BANDS,
                               "/interrupt": FASTA, "/ignore-range": FASTA}
        cls.server.requests = []
        cls.thread = threading.Thread(target=cls.server.serve_forever, daemon=True)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.server.server_close()
        cls.thread.join()

    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name)
        self.config, self.path = rc.new_template(self.workspace)
        self.root = self.path.parent
        self.config["chromosomes"] = ["chr1", "chr2", "chrM"]
        self.config["outputs"]["dpi"] = 72  # Tiny images for reference/CLI regression.
        self.config["reference"].update({"source": {"kind": "fasta", "location": "input/genome/test.fa"},
                                         "chromosome_sizes": {"kind": "calculate", "location": None},
                                         "cytobands": {"kind": "local", "location": "input/bands.tsv"}})
        self.config["execution"]["max_workers"] = 1
        rc.save_new_config(self.config, self.path)
        (self.root / "input/genome/test.fa").write_bytes(FASTA)
        (self.root / "input/bands.tsv").write_bytes(BANDS)
        self.events = []

    def url(self, path):
        return "http://127.0.0.1:%d%s" % (self.server.server_port, path)

    def change(self, edit):
        config = rc.load_config(self.path)
        edit(config)
        atomic_json(self.path, config)

    def run_pipeline(self):
        runner = Runner(self.path, lambda c: reference_stages_for(c, self.root), on_event=self.events.append)
        code = runner.run()
        return code, runner.state

    def assert_prepared(self, state):
        for stage in ("S00", "S01", "S02", "S03"):
            self.assertEqual(state["stages"][stage]["state"], "completed", state["stages"][stage])
        self.assertEqual(state["stages"]["S04"]["state"], "completed")
        self.assertEqual(state["stages"]["S05"]["state"], "completed")
        self.assertEqual(state["stages"]["S06"]["state"], "completed")
        self.assertEqual(state["stages"]["S07"]["state"], "completed")

    def test_local_fasta_prepares_lengths_bands_and_stable_configuration(self):
        code, state = self.run_pipeline()
        self.assertEqual(code, 3)
        self.assert_prepared(state)
        config = rc.load_config(self.path)
        self.assertEqual(config["reference"]["source"]["kind"], "chromosome_directory")
        folder = self.root / config["reference"]["source"]["location"]
        self.assertEqual((folder / "chr1.fa").read_bytes(), b">chr1\nACGTacgtNN\n")
        self.assertEqual(sorted(p.name for p in folder.glob("*.fa")), ["chr1.fa", "chr2.fa", "chrM.fa"])
        lengths = read_lengths(self.root / config["reference"]["chromosome_sizes"]["location"], "Homo sapiens")
        self.assertEqual(lengths, {"chr1": 10, "chr2": 8, "chrM": 4})
        self.assertEqual(original_asset(config, "source"), self.config["reference"]["source"])
        before = self.path.read_bytes()
        self.events.clear()
        _, state = self.run_pipeline()
        self.assert_prepared(state)
        self.assertEqual(self.path.read_bytes(), before)
        self.assertEqual(state["summary"]["reused"], 9)
        for path in (self.root / "output").rglob("*.json"):
            self.assertNotIn(str(self.workspace), path.read_text(encoding="utf-8"))

    def test_http_download_then_relaunch_makes_no_more_requests(self):
        self.change(lambda c: c["reference"].update({
            "source": {"kind": "url", "location": self.url("/genome.fa.gz")},
            "chromosome_sizes": {"kind": "url", "location": self.url("/sizes")},
            "cytobands": {"kind": "url", "location": self.url("/bands")}}))
        _, state = self.run_pipeline()
        self.assert_prepared(state)
        count = len(self.server.requests)
        self.run_pipeline()
        self.assertEqual(len(self.server.requests), count)
        config = rc.load_config(self.path)
        self.assertEqual(original_asset(config, "source")["kind"], "url")
        self.assertTrue(any((self.root / "input/genome").glob("source-*.fa.gz")))

    def test_range_resume_of_interrupted_response(self):
        partial = self.root / "input/partial.part"
        measurements = []
        progress = lambda *args: measurements.append(args)
        with self.assertRaises(StageError):
            download(self.url("/interrupt"), partial, progress)
        self.assertEqual(partial.read_bytes(), FASTA[:13])
        self.assertEqual(measurements[-1][1:3], (13, len(FASTA)))
        self.assertTrue(measurements[-1][-1])
        download(self.url("/interrupt"), partial, progress)
        self.assertEqual(partial.read_bytes(), FASTA)
        self.assertEqual(self.server.requests[-1][1], "bytes=13-")

    def test_server_ignoring_range_restarts_without_duplicate_bytes(self):
        partial = self.root / "input/partial.part"
        partial.write_bytes(FASTA[:13])
        atomic_json(partial.with_suffix(".http.json"), {"url": self.url("/ignore-range"), "validator": '"fixture-v1"'})
        download(self.url("/ignore-range"), partial, lambda *args: None)
        self.assertEqual(partial.read_bytes(), FASTA)

    def test_changed_remote_validator_restarts_instead_of_appending(self):
        partial = self.root / "input/partial.part"
        partial.write_bytes(b"old reference")
        atomic_json(partial.with_suffix(".http.json"), {"url": self.url("/genome.fa.gz"), "validator": '"old"'})
        download(self.url("/genome.fa.gz"), partial, lambda *args: None)
        self.assertEqual(partial.read_bytes(), self.server.payloads["/genome.fa.gz"])

    def test_http_error_has_no_absolute_path_or_url(self):
        with self.assertRaises(StageError) as error:
            download(self.url("/missing"), self.root / "input/partial.part", lambda *args: None)
        self.assertIn("HTTP 404", str(error.exception))
        self.assertNotIn(str(self.workspace), str(error.exception))

    def test_gzip_and_zip_inputs(self):
        for suffix in ("gz", "zip"):
            with self.subTest(suffix=suffix):
                path = self.root / ("input/genome/archive." + suffix)
                if suffix == "gz":
                    path.write_bytes(gzip.compress(FASTA))
                else:
                    with zipfile.ZipFile(path, "w") as archive:
                        archive.writestr("nested/sequences.fa", FASTA)
                self.change(lambda c: c["reference"].update(source={"kind": "fasta", "location": "input/genome/archive." + suffix}))
                self.assert_prepared(self.run_pipeline()[1])

    def test_chromosome_directory_with_individual_files(self):
        folder = self.root / "input/genome/directory"
        folder.mkdir()
        (folder / "1.fa").write_bytes(b">1\nACGTacgtNN\n")
        (folder / "2.fa.gz").write_bytes(gzip.compress(b">2\nATATATRY\n"))
        (folder / "M.fa").write_bytes(b">MT\nACGT\n")
        self.change(lambda c: c["reference"].update(source={"kind": "chromosome_directory", "location": "input/genome/directory"}))
        self.assert_prepared(self.run_pipeline()[1])

    def test_missing_requested_chromosome_blocks_without_publishing_source(self):
        self.change(lambda c: c.update(chromosomes=["chr1", "chr3"]))
        _, state = self.run_pipeline()
        self.assertEqual(state["stages"]["S02"]["state"], "blocked")
        self.assertIn("chr3", state["stages"]["S02"]["reason"])
        self.assertEqual(rc.load_config(self.path)["reference"]["source"]["kind"], "fasta")

    def test_duplicate_alias_invalid_symbol_empty_and_truncated_genomes(self):
        cases = [b">chr1\nACGT\n>1\nAAAA\n", b">chr1\nAC-GT\n", b">chr1\n>chr2\nACGT\n", gzip.compress(FASTA)[:-6]]
        for data in cases:
            with self.subTest(data=data[:16]):
                (self.root / "input/genome/test.fa").write_bytes(data)
                _, state = self.run_pipeline()
                self.assertIn(state["stages"]["S02"]["state"], ("failed", "blocked"))

    def test_zip_parent_traversal_is_rejected(self):
        path = self.root / "input/genome/bad.zip"
        with zipfile.ZipFile(path, "w") as archive:
            archive.writestr("../escape.fa", FASTA)
        self.change(lambda c: c["reference"].update(source={"kind": "fasta", "location": "input/genome/bad.zip"}))
        _, state = self.run_pipeline()
        self.assertEqual(state["stages"]["S01"]["state"], "failed")
        self.assertFalse((self.root / "input/escape.fa").exists())

    def test_mismatching_sizes_block_reference_completion(self):
        (self.root / "input/sizes.csv").write_text("Chromosome,Size\nchr1,11\nchr2,8\nchrM,4\n")
        self.change(lambda c: c["reference"].update(chromosome_sizes={"kind": "local", "location": "input/sizes.csv"}))
        _, state = self.run_pipeline()
        self.assertEqual(state["stages"]["S03"]["state"], "failed")
        self.assertIn("chr1", state["stages"]["S03"]["reason"])

    def test_cytoband_overlap_out_of_bounds_and_missing_chromosome(self):
        for data in (BANDS + b"chr1\t1\t3\tp2\tgneg\n", BANDS.replace(b"5\t10", b"5\t11"), BANDS.split(b"chr2")[0]):
            with self.subTest(data=data):
                (self.root / "input/bands.tsv").write_bytes(data)
                _, state = self.run_pipeline()
                self.assertTrue(any(state["stages"][stage]["state"] == "failed" for stage in ("S01", "S03")))

    def test_deferred_cytoband_is_explicitly_blocked(self):
        self.change(lambda c: c["reference"].update(cytobands={"kind": "deferred", "location": None}))
        _, state = self.run_pipeline()
        self.assertEqual(state["stages"]["S03"]["state"], "blocked")
        self.assertIn("deferred", state["stages"]["S03"]["reason"])

    def test_source_change_after_preparation_is_honored(self):
        self.run_pipeline()
        replacement = self.root / "input/genome/new.fa"
        replacement.write_bytes(FASTA)
        self.change(lambda c: c["reference"].update(source={"kind": "fasta", "location": "input/genome/new.fa"}))
        _, state = self.run_pipeline()
        self.assert_prepared(state)
        self.assertEqual(original_asset(rc.load_config(self.path), "source")["location"], "input/genome/new.fa")

    def test_annotation_change_reuses_genome_and_sequence_preparation(self):
        _, before = self.run_pipeline()
        (self.root / "input/new_bands.tsv").write_bytes(BANDS)
        self.change(lambda c: c["reference"].update(cytobands={"kind": "local", "location": "input/new_bands.tsv"}))
        _, after = self.run_pipeline()
        self.assert_prepared(after)
        for stage in ("S01", "S02"):
            self.assertEqual(before["stages"][stage]["completion_id"], after["stages"][stage]["completion_id"])

    def test_chromosome_selection_change_uses_original_full_fasta(self):
        self.run_pipeline()
        self.change(lambda c: c.update(chromosomes=["chr1"]))
        self.assert_prepared(self.run_pipeline()[1])
        folder = self.root / rc.load_config(self.path)["reference"]["source"]["location"]
        self.assertEqual([p.name for p in folder.glob("*.fa")], ["chr1.fa"])

    def test_mitochondrial_only_selection_does_not_invent_cytobands(self):
        self.change(lambda c: c.update(chromosomes=["chrM"]))
        self.assert_prepared(self.run_pipeline()[1])
        config = rc.load_config(self.path)
        self.assertEqual((self.root / config["reference"]["cytobands"]["location"]).read_bytes(), b"")

    def test_interruption_after_download_before_input_update_reuses_receipt(self):
        self.change(lambda c: c["reference"].update(source={"kind": "url", "location": self.url("/genome.fa.gz")}))
        with patch("recombination.reference.reference_preparation.finish_acquisition", side_effect=KeyboardInterrupt):
            code, state = self.run_pipeline()
        self.assertEqual(code, 130)
        count = len(self.server.requests)
        self.assertEqual(rc.load_config(self.path)["reference"]["source"]["kind"], "url")
        self.assert_prepared(self.run_pipeline()[1])
        self.assertEqual(len(self.server.requests), count)

    def test_corrupt_generated_chromosome_is_repaired(self):
        self.run_pipeline()
        config = rc.load_config(self.path)
        folder = self.root / config["reference"]["source"]["location"]
        (folder / "chr1.fa").write_bytes(b">chr1\nTTTTTTTTTT\n")
        _, state = self.run_pipeline()
        self.assert_prepared(state)
        folder = self.root / rc.load_config(self.path)["reference"]["source"]["location"]
        self.assertEqual((folder / "chr1.fa").read_bytes(), b">chr1\nACGTacgtNN\n")

    def test_interruption_resumes_prepared_chromosome_checkpoints(self):
        from recombination.core.pipeline_runner import Context
        original = Context.unit

        def stop_after_first(context, name, producer, validator, **kwargs):
            result = original(context, name, producer, validator, **kwargs)
            if context.stage.id == "S02":
                raise KeyboardInterrupt()
            return result

        with patch.object(Context, "unit", stop_after_first):
            code, state = self.run_pipeline()
        self.assertEqual(code, 130)
        self.assertEqual(state["stages"]["S02"]["state"], "interrupted")
        self.events.clear()
        self.assert_prepared(self.run_pipeline()[1])
        self.assertTrue(any(e["stage_id"] == "S02" and e["action"] == "UNIT_SKIP" for e in self.events))

    def test_mismatching_provider_identity_blocks_before_download(self):
        self.change(lambda c: c["reference"].update({"assembly": "hg38", "source": {
            "kind": "url", "location": "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.fa.gz"}}))
        with patch("recombination.reference.reference_preparation.download") as transfer:
            _, state = self.run_pipeline()
        transfer.assert_not_called()
        self.assertEqual(state["stages"]["S01"]["state"], "blocked")

    def test_changed_adjacent_assembly_report_invalidates_identity_review(self):
        self.run_pipeline()
        report = self.root / "input/genome/test_assembly_report.txt"
        report.write_text("# Organism name: Homo sapiens (human)\n# Assembly name: GRCh38\n", encoding="utf-8")
        _, state = self.run_pipeline()
        self.assertEqual(state["stages"]["S01"]["state"], "blocked")
        self.assertIn("identity mismatch", state["stages"]["S01"]["reason"])

    def test_ucsc_json_and_gzip_annotations(self):
        data = {"genome": "hs1", "itemsReturned": 1, "cytoBandIdeo": {"chr1": [
            {"chrom": "chr1", "chromStart": 0, "chromEnd": 10, "name": "p1", "gieStain": "acen"}]}}
        path = self.root / "input/bands.json.gz"
        path.write_bytes(gzip.compress(json.dumps(data).encode()))
        self.assertEqual(read_cytobands(path, "Homo sapiens", "hs1"), [("chr1", 0, 10, "p1", "acen")])
        with self.assertRaises(StageError):
            read_cytobands(path, "Homo sapiens", "hg38")

    def test_unwrapped_sequence_is_read_in_bounded_chunks(self):
        pieces = list(fasta_parts(io.BytesIO(b">chr1\n" + b"A" * (BLOCK * 2 + 3))))
        bases = [chunk for kind, chunk in pieces if kind == "bases"]
        self.assertEqual(sum(map(len, bases)), BLOCK * 2 + 3)
        self.assertLessEqual(max(map(len, bases)), BLOCK)

    def test_cli_dynamic_progress_and_s08_boundary(self):
        with patch.object(config_cli, "PROJECT_ROOT", self.workspace), redirect_stdout(io.StringIO()) as console:
            code = config_cli.main(["--workspace", ".", "run", self.config["run"]["id"]])
        self.assertEqual(code, 3)
        self.assertIn("Prepared selected chromosomes", console.getvalue())
        self.assertIn("3 / 3 chromosomes", console.getvalue())
        self.assertIn("Binned D3U chromosomes", console.getvalue())
        self.assertIn("Completed Circos figures", console.getvalue())
        self.assertIn("S09 | DONE", console.getvalue())
        self.assertIn("S10 | DONE", console.getvalue())
        self.assertIn("S11 | BLOCKED", console.getvalue())
        self.assertNotIn(str(self.workspace), console.getvalue())

    def test_demo_can_be_created_and_run_without_network(self):
        from recombination.reference.reference_demo import create_demo
        with patch("recombination.reference.reference_preparation.download") as transfer:
            config, path = create_demo(self.workspace)
            config["outputs"]["dpi"] = 72
            atomic_json(path, config)
            runner = Runner(path, lambda c: reference_stages_for(c, path.parent))
            self.assertEqual(runner.run(), 3, {key: value.get("reason") for key, value in runner.state["stages"].items()
                                             if value.get("state") == "failed"})
        transfer.assert_not_called()
        self.assertIn("synthetic", config["run"]["title"])
        for stage in ("S00", "S01", "S02", "S03"):
            self.assertEqual(runner.state["stages"][stage]["state"], "completed")

    def test_known_provider_checksum_mismatch_prevents_genome_publication(self):
        from recombination.reference import reference_preparation as preparation
        self.change(lambda c: c["reference"].update(source={"kind": "url", "location":
            "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.fa.gz"}))

        def fake_download(url, partial, progress, **kwargs):
            partial.parent.mkdir(parents=True, exist_ok=True)
            partial.write_bytes(b"0" * 32 + b"  hs1.fa.gz\n" if url.endswith("md5sum.txt") else gzip.compress(FASTA))
            return partial

        with patch.object(preparation, "download", fake_download), patch.object(preparation, "hs1_local_source", return_value=None):
            _, state = self.run_pipeline()
        self.assertEqual(state["stages"]["S01"]["state"], "failed")
        self.assertIn("checksum", state["stages"]["S01"]["reason"])
        self.assertEqual(rc.load_config(self.path)["reference"]["source"]["kind"], "url")


if __name__ == "__main__":
    unittest.main()
