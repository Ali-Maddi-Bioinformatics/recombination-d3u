"""M4 acceptance: tiny sequences, actual legacy oracle, no real genome scans."""

import csv
import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout, redirect_stderr
from pathlib import Path
from unittest.mock import patch

from recombination.analysis import d3u_pipeline as d3u
from recombination.config import run_config as rc
from recombination.core.pipeline_runner import Runner, atomic_json, Context
from tests.pipeline_scope import stages_through_s07 as reference_stages_for
from recombination.core.artifact_refs import resolve_location
from recombination.reference.reference_demo import create_demo


class D3UTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name).resolve()

    def run_pipeline(self, path, code=3):
        events = []
        runner = Runner(path, lambda c: reference_stages_for(c, path.parent), on_event=events.append,
                        execution_overrides={"max_workers": 1})
        self.assertEqual(runner.run(), code, runner.state)
        return runner, events

    def small_run(self, sequences, motifs=None, cache="off"):
        config, path = rc.new_template(self.workspace)
        config["chromosomes"] = list(sequences)
        config["motifs"] = motifs or rc.MOTIFS
        config["cache"]["mode"] = cache
        config["reference"].update({"assembly": "synthetic-M4",
            "source": {"kind": "fasta", "location": "input/genome/small.fa"},
            "chromosome_sizes": {"kind": "calculate", "location": None},
            "cytobands": {"kind": "local", "location": "input/bands.tsv"}})
        rc.save_new_config(config, path)
        (path.parent / "input/genome/small.fa").write_text(
            "".join(">" + name + "\n" + sequence + "\n" for name, sequence in sequences.items()))
        (path.parent / "input/bands.tsv").write_text(
            "".join("%s\t0\t%d\tp1\tacen\n" % (name, len(sequence))
                    for name, sequence in sequences.items() if name != "chrM"))
        return path

    def output(self, path):
        return json.loads((path.parent / "output/d3u_tables.json").read_text())

    def tables(self, path):
        return {resolve_location(item["location"], path.parent).name:
                resolve_location(item["location"], path.parent).read_bytes()
                for item in self.output(path)["tables"]}

    def test_exact_legacy_regex_coordinates_case_and_empty(self):
        frame = d3u.scan_sequence("ATATATATNacacacNN", "chr1", ["(AT)3", "(TA)3", "(AC)3"])
        self.assertEqual(frame["Start_Locus"].tolist(), [1, 2, 10])
        self.assertEqual(frame["End_Locus"].tolist(), [7, 8, 16])
        self.assertEqual(frame["Core"].tolist(), ["AT", "TA", "ac"])
        self.assertEqual(frame["Chromosome_Name"].tolist(), ["chr01"] * 3)
        self.assertEqual(frame.iloc[0]["Link_to_Location"],
                         "https://genome.ucsc.edu/cgi-bin/hgTracks?db=hs1&position=chr1:1-6")
        self.assertEqual(list(frame.columns), d3u.COLUMNS)
        self.assertTrue(d3u.scan_sequence("NNNNNN", "chrM", rc.MOTIFS).empty)

    def test_all_four_table_families_match_actual_legacy_process(self):
        from recombination.legacy import colonies, utilities
        from tqdm import tqdm
        import pandas as pd
        sequence = "N".join(motif[1:3] * 3 for motif in rc.MOTIFS) + "NATATATATATATNacacac"
        sequences = {"chr1": sequence, "chr2": sequence[::-1], "chrM": "ATATAT"}
        folder = self.workspace / "legacy-genome"
        folder.mkdir()
        for name, sequence in sequences.items():
            (folder / (name + ".fa")).write_text(">" + name + "\n" + sequence + "\n")
        patterns = self.workspace / "patterns.txt"
        patterns.write_text("\n".join(rc.MOTIFS))
        quiet = lambda *args, **kwargs: tqdm(*args, **dict(kwargs, disable=True))
        with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()), patch.object(
                colonies, "tqdm", quiet), patch.object(utilities, "tqdm", quiet):
            legacy_pickle = Path(colonies.process(str(folder), str(patterns)))
        legacy_root = legacy_pickle.parent.parent
        path = self.small_run(sequences)
        with patch.object(colonies, "calculate_colonies", side_effect=AssertionError("no colony analysis in M4")):
            runner, runner_events = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S05"]["state"], "completed")
        for name in ("chr1", "chr2", "chrM"):
            # Reading has a measured total and closes before regex activity.
            read_end = next(i for i, event in enumerate(runner_events)
                            if event.get("reason") == "Reading prepared chromosome " + name
                            and event.get("progress_status") == "completed")
            scan_start = next(i for i, event in enumerate(runner_events)
                              if event.get("reason", "").startswith("Scanning " + name + " for "))
            self.assertLess(read_end, scan_start)
        scans = [event for event in runner_events if event.get("reason", "").startswith("Scanning ")]
        for previous, current in zip(scans, scans[1:]):
            if previous["reason"] != current["reason"]:
                self.assertEqual(previous.get("progress_status"), "completed")
        self.assertTrue(all(event.get("total") is None for event in scans))
        exports = self.output(path)["tables"]
        for old in (legacy_root / "Colonies_members").glob("*.csv"):
            new = next(item for item in exports if resolve_location(item["location"], path.parent).name == old.name)
            actual = pd.read_csv(resolve_location(new["location"], path.parent))
            expected = pd.read_csv(old)[d3u.COLUMNS]
            # Only browser links intentionally differ from the preserved legacy oracle.
            pd.testing.assert_frame_equal(actual.drop(columns="Link_to_Location"), expected.drop(columns="Link_to_Location"))
        old_maps = list((legacy_root / "STRs_Map").glob("*.csv"))
        for old in old_maps:
            name = old.stem.split("_")[0]
            new = next(item for item in exports if item["family"] == "occurrences" and item["chromosome"] == name)
            pd.testing.assert_frame_equal(
                pd.read_csv(resolve_location(new["location"], path.parent)).drop(columns="Link_to_Location"),
                pd.read_csv(old)[d3u.COLUMNS].drop(columns="Link_to_Location"))
        self.assertEqual(len([item for item in exports if item["family"] == "occurrences"]), 3)
        self.assertTrue(all("Colony" not in column and "Distance" not in column for column in d3u.COLUMNS))

    def test_subset_does_not_add_partner_and_empty_tables_have_headers(self):
        path = self.small_run({"chr1": "ATATATAT", "chr2": "NNNNNN"}, ["(AT)3"])
        self.run_pipeline(path)
        data = self.output(path)
        counts = {row["Chromosome_Name"] + row["Signal"]: row["Count"] for row in data["counts"]}
        self.assertEqual(counts["chr01(AT)3"], 1)
        self.assertEqual(counts["chr01(AT)3-(TA)3"], 1)
        self.assertEqual(counts["chr02(AT)3"], 0)
        for raw in self.tables(path).values():
            self.assertEqual(next(csv.reader(io.StringIO(raw.decode()))), d3u.COLUMNS)

    def test_shared_cache_off_and_cross_run_outputs_identical(self):
        _, first = create_demo(self.workspace)
        self.run_pipeline(first)
        expected = self.tables(first)
        _, second = create_demo(self.workspace)
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("must reuse cache")):
            runner, _ = self.run_pipeline(second)
        self.assertEqual(runner.state["stages"]["S04"]["storage"], "cache")
        self.assertEqual(self.tables(second), expected)
        _, private = create_demo(self.workspace)
        config = rc.load_config(private)
        config["cache"]["mode"] = "off"
        atomic_json(private, config)
        self.run_pipeline(private)
        self.assertEqual(self.tables(private), expected)

    def test_resume_reuses_finished_chromosome(self):
        path = self.small_run({"chr1": "ATATAT", "chr2": "CACACA"})
        original = Context.unit

        def stop(context, name, *args, **kwargs):
            if context.stage.id == "S04" and name == "extract-chr2":
                raise KeyboardInterrupt
            return original(context, name, *args, **kwargs)

        with patch.object(Context, "unit", stop):
            self.run_pipeline(path, code=130)
        scanner = d3u.scan_sequence
        with patch.object(d3u, "scan_sequence", wraps=scanner) as scan:
            runner, events = self.run_pipeline(path)
        self.assertEqual(scan.call_count, 1)
        self.assertEqual(scan.call_args.args[1], "chr2")
        self.assertTrue(any(event["action"] == "UNIT_SKIP" and event.get("unit") == "extract-chr1" for event in events))
        self.assertEqual(runner.state["stages"]["S05"]["state"], "completed")

    def test_missing_shared_map_and_occurrence_repair_only_the_required_work(self):
        _, path = create_demo(self.workspace)
        self.run_pipeline(path)
        expected = self.tables(path)
        data = self.output(path)
        missing_map = next(item["location"] for item in data["tables"]
                           if item["family"] == "paired" and item["chromosome"] == "chr2")
        resolve_location(missing_map, path.parent).unlink()
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("derived map must not rescan")):
            self.run_pipeline(path)
        self.assertEqual(self.tables(path), expected)
        missing_occurrence = next(item["location"] for item in data["tables"]
                                  if item["family"] == "occurrences" and item["chromosome"] == "chr2")
        resolve_location(missing_occurrence, path.parent).unlink()
        with patch.object(d3u, "scan_sequence", wraps=d3u.scan_sequence) as scan:
            self.run_pipeline(path)
        self.assertEqual(scan.call_count, 1)
        self.assertEqual(scan.call_args.args[1], "chr2")
        self.assertEqual(self.tables(path), expected)

    def test_damaged_map_rebuilt_without_extraction_and_export_toggle(self):
        path = self.small_run({"chr1": "ATATATAT"}, ["(AT)3", "(TA)3"])
        self.run_pipeline(path)
        expected = self.tables(path)
        location = next(item["location"] for item in self.output(path)["tables"] if item["family"] == "integrated")
        resolve_location(location, path.parent).write_text("damaged")
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("must not rescan")):
            self.run_pipeline(path)
        self.assertEqual(self.tables(path), expected)
        config = rc.load_config(path)
        config["outputs"]["d3u_tables"] = False
        config["outputs"]["dpi"] = 300
        config["analysis"]["bin_size_bp"] = 500
        atomic_json(path, config)
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("plot/export settings")):
            runner, _ = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S05"]["state"], "completed")
        self.assertFalse((path.parent / "output/d3u_tables.json").exists())

    def test_changed_single_chromosome_reuses_other_private_checkpoint(self):
        path = self.small_run({"chr1": "ATATAT", "chr2": "CACACA"}, ["(AT)3"])
        self.run_pipeline(path)
        config = rc.load_config(path)
        folder = resolve_location(config["reference"]["source"]["location"], path.parent)
        (folder / "chr2.fa").write_text(">chr2\nATATAT\n")
        # Select the prepared directory as the new source rather than its old history.
        config["reference"]["history"] = [record for record in config["reference"].get("history", [])
                                             if record["asset"] != "source"]
        atomic_json(path, config)
        with patch.object(d3u, "scan_sequence", wraps=d3u.scan_sequence) as scan:
            self.run_pipeline(path)
        self.assertEqual(scan.call_count, 1)
        self.assertEqual(scan.call_args.args[1], "chr2")

    def test_disable_all_d3u_branches_removes_only_export_index(self):
        path = self.small_run({"chr1": "ATATAT"}, ["(AT)3"])
        self.run_pipeline(path)
        self.assertTrue((path.parent / "output/d3u_tables.json").is_file())
        config = rc.load_config(path)
        for key in ("d3u_tables", "statistics", "circos"):
            config["outputs"][key] = False
        atomic_json(path, config)
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("disabled")):
            runner, _ = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S04"]["state"], "disabled")
        self.assertFalse((path.parent / "output/d3u_tables.json").exists())
        self.assertTrue(list((path.parent / "output/pipeline/S04").rglob("chr1.csv")))
