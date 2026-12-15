"""Assembly-correct D3U links, unchanged scientific payloads, tiny references only."""

import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from urllib.parse import parse_qs, urlparse

import pandas as pd

from recombination.analysis import d3u_pipeline as d3u
from recombination.core.pipeline_runner import atomic_json, read_json
from recombination.core.artifact_refs import resolve_location
from recombination.reference.reference_demo import create_demo
from tests import test_final_results as fixtures


def old_scanner(scanner):
    def scan(sequence, chromosome, motifs, *args, **kwargs):
        frame = scanner(sequence, chromosome, motifs, *args, **kwargs)
        number = chromosome.split("_")[0].split("chr")[1]
        frame["Link_to_Location"] = [
            "https://asia.ensembl.org/Homo_sapiens/Location/View?r=%s:%d-%d;db=core" %
            (number, start, end) for start, end in zip(frame["Start_Locus"], frame["End_Locus"])]
        return frame
    return scan


class LinkTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name).resolve()
        self.helper = fixtures.FinalTests()
        self.helper.workspace = self.workspace

    def payloads(self, path):
        data = read_json(path.parent / "output/results.json")
        return {(e["producer_stage"], e["family"], e["name"]):
                resolve_location(e["location"], path.parent).read_bytes() for e in data["files"]}

    def test_correct_assembly_chromosome_aliases_and_legacy_bounds(self):
        for assembly, expected in (("hs1", "hs1"), ("T2T-CHM13v2.0", "hs1"), ("GRCh38", "hg38")):
            for name, browser in (("chr01", "chr1"), ("chrX", "chrX"), ("chrY", "chrY"), ("chrM", "chrM")):
                frame = d3u.scan_sequence("ATATATN", name, ["(AT)3"], assembly=assembly)
                row = frame.iloc[0]
                url = urlparse(row["Link_to_Location"])
                self.assertEqual((url.scheme, url.netloc, url.path), ("https", "genome.ucsc.edu", "/cgi-bin/hgTracks"))
                self.assertEqual(parse_qs(url.query), {"db": [expected], "position": [browser + ":1-6"]})
                self.assertEqual((row["Start_Locus"], row["End_Locus"]), (1, 7))
        # A match at the chromosome end must not link to a base beyond the sequence.
        row = d3u.scan_sequence("NNATATAT", "chr1", ["(AT)3"], assembly="hs1").iloc[0]
        self.assertEqual((row["Start_Locus"], row["End_Locus"]), (3, 9))
        self.assertEqual(parse_qs(urlparse(row["Link_to_Location"]).query)["position"], ["chr1:3-8"])
        unknown = d3u.scan_sequence("ATATAT", "chr1", ["(AT)3"], assembly="custom")
        self.assertEqual(unknown.iloc[0]["Link_to_Location"], "")

    def test_link_assembly_is_explicit_in_recipe_and_unknown_species_is_not_mislabeled(self):
        config, _ = create_demo(self.workspace)
        config["reference"]["assembly"] = "hs1"
        hs1 = d3u.settings(config)
        config["reference"]["assembly"] = "hg38"
        self.assertNotEqual(hs1, d3u.settings(config))
        config["reference"]["species"] = "Mus musculus"
        self.assertEqual(d3u.settings(config)["link_assembly"], "")

    def test_before_after_only_d3u_link_cells_change_stats_and_figures_are_byte_identical(self):
        path = self.helper.small(statistics=True, circos=True, cenp_b=True)
        config = read_json(path)
        config["reference"]["assembly"] = "hs1"
        atomic_json(path, config)
        with patch.object(d3u, "scan_sequence", side_effect=old_scanner(d3u.scan_sequence)), \
             patch.object(d3u, "method_fingerprint_for_adapter", return_value="before-ucsc-fix"):
            old_runner, _ = self.helper.run_pipeline(path)
        before = self.payloads(path)
        runner, _ = self.helper.run_pipeline(path)
        after = self.payloads(path)
        self.assertEqual(before.keys(), after.keys())
        for key in before:
            with self.subTest(file=key):
                if key[0] == "S05":
                    old = pd.read_csv(io.BytesIO(before[key]), keep_default_na=False)
                    new = pd.read_csv(io.BytesIO(after[key]), keep_default_na=False)
                    pd.testing.assert_frame_equal(old.drop(columns="Link_to_Location"), new.drop(columns="Link_to_Location"))
                    for link in new["Link_to_Location"]:
                        self.assertEqual(parse_qs(urlparse(link).query)["db"], ["hs1"])
                    self.assertTrue(all("ensembl.org" in link for link in old["Link_to_Location"]))
                else:
                    self.assertEqual(before[key], after[key])
        for stage in ("S01", "S02", "S03", "S09", "S10"):
            self.assertEqual(old_runner.state["stages"][stage]["signature"], runner.state["stages"][stage]["signature"])
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("corrected extraction must be reused")):
            self.helper.run_pipeline(path)
        self.assertEqual(after, self.payloads(path))

    def test_old_shared_units_invalidated_without_redownloading_or_preparing_reference(self):
        _, path = create_demo(self.workspace)
        config = read_json(path)
        config["outputs"].update(statistics=False, circos=False)
        config["optional_analyses"]["cenp_b"] = False
        config["execution"]["max_workers"] = 1
        atomic_json(path, config)
        with patch.object(d3u, "scan_sequence", side_effect=old_scanner(d3u.scan_sequence)), \
             patch.object(d3u, "method_fingerprint_for_adapter", return_value="before-ucsc-fix"):
            first, _ = self.helper.run_pipeline(path)
        self.assertEqual(first.state["stages"]["S04"]["storage"], "cache")
        from recombination.reference import reference_preparation
        with patch.object(reference_preparation, "download", side_effect=AssertionError("must not download")):
            second, _ = self.helper.run_pipeline(path)
        for stage in ("S01", "S02", "S03"):
            self.assertEqual(first.state["stages"][stage]["signature"], second.state["stages"][stage]["signature"])
        self.assertNotEqual(first.state["stages"]["S04"]["signature"], second.state["stages"]["S04"]["signature"])
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("must reuse corrected shared units")):
            self.helper.run_pipeline(path)

    def test_spawn_workers_use_saved_assembly_not_hs1_default(self):
        from recombination.core.cpu_resources import cpu_capacity
        if cpu_capacity() < 2:
            self.skipTest("Two logical CPUs needed for spawn acceptance")
        path = self.helper.small()
        config = read_json(path)
        config["reference"]["assembly"] = "hg38"
        atomic_json(path, config)
        self.helper.run_pipeline(path, overrides={"max_workers": 2})
        for key, payload in self.payloads(path).items():
            if key[0] == "S05":
                frame = pd.read_csv(io.BytesIO(payload), keep_default_na=False)
                for link in frame["Link_to_Location"]:
                    self.assertEqual(parse_qs(urlparse(link).query)["db"], ["hg38"])


if __name__ == "__main__":
    unittest.main()
