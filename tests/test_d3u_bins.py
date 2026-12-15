"""S06 acceptance on tiny fixtures only; no real genome downloads or scans."""

import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import pandas as pd

from recombination.analysis import d3u_bins as bins, d3u_pipeline as d3u
from recombination.config import run_config as rc
from recombination.core.pipeline_runner import Runner, Context, atomic_json, StageError
from tests.pipeline_scope import stages_through_s07 as reference_stages_for
from recombination.core.artifact_refs import resolve_location
from recombination.reference.reference_demo import create_demo
from recombination.legacy import statistics_analysis as legacy
from tests import test_d3u_pipeline as fixtures


class BinTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name).resolve()

    def small(self, sequences=None, motifs=None, width=10):
        helper = fixtures.D3UTests()
        helper.workspace = self.workspace
        path = helper.small_run(sequences or {"chr1": "ATATATNNNNNNNNNNNNNNNACACAC", "chr2": "NNNNNNNNNNN", "chrM": "ATATAT"},
                                motifs or ["(AT)3", "(AC)3"])
        config = rc.load_config(path)
        config["analysis"]["bin_size_bp"] = width
        atomic_json(path, config)
        return path

    def run_pipeline(self, path, code=3, on_event=None):
        events = []
        def capture(event):
            events.append(event)
            if on_event:
                on_event(event)
        runner = Runner(path, lambda c: reference_stages_for(c, path.parent), on_event=capture,
                        execution_overrides={"max_workers": 1})
        self.assertEqual(runner.run(), code, runner.state)
        return runner, events

    def index(self, path):
        return json.loads((path.parent / "output/d3u_bins.json").read_text())

    def tables(self, path):
        return {resolve_location(item["location"], path.parent).name:
                resolve_location(item["location"], path.parent).read_bytes() for item in self.index(path)["tables"]}

    def test_exact_legacy_counts_boundaries_zero_bins_and_short_final_bin(self):
        base = bins.base_table([{"chromosome": "chr1", "length": 27}], 10)
        for midpoints in ([10, 11, 20, 21, 24], [4, 24], []):
            frame = pd.DataFrame({"Chromosome_Name": ["chr01"] * len(midpoints),
                "Start_Locus": [m - 3 for m in midpoints], "End_Locus": [m + 3 for m in midpoints],
                "Core": ["AT"] * len(midpoints), "Colony_Index": list(range(len(midpoints))),
                "Colony_Member_Count": [1] * len(midpoints), "Colony_Type": ["C(1)"] * len(midpoints)})
            expected, _ = legacy.build_pair_bin_counts(frame, base, "(AT)3-(TA)3", bin_size=10)
            with patch.object(legacy, "build_colony_map", side_effect=AssertionError("no colonies in S06")):
                actual = bins.count_pair(frame, base, "(AT)3-(TA)3", 10)
            pd.testing.assert_frame_equal(actual, expected[bins.COLUMNS])
            self.assertEqual(actual["Bin_Length"].tolist(), [10, 10, 7])
            if len(midpoints) == 5:
                self.assertEqual(actual["D3U_Count"].tolist(), [1, 2, 2])
            if len(midpoints) == 2:
                self.assertEqual(actual["D3U_Count"].tolist(), [1, 0, 1])
                self.assertAlmostEqual(actual.iloc[-1]["D3U_Density_Per_Mb"], 1_000_000 / 7)

    def test_out_of_range_midpoint_is_rejected_not_silently_discarded(self):
        frame = pd.DataFrame({"Chromosome_Name": ["chr01"], "Start_Locus": [28], "End_Locus": [34]})
        with self.assertRaises(StageError):
            bins.count_pair(frame, bins.base_table([{"chromosome": "chr1", "length": 27}], 10), "(AT)3-(TA)3", 10)

    def test_checkpoint_roundtrip_preserves_exact_density_floats(self):
        import numpy as np
        frame = pd.DataFrame({"D3U_Density_Per_Mb": np.arange(1, 1000) * (1_000_000 / np.arange(3, 1002))})
        path = self.workspace / "densities.csv"
        frame.to_csv(path, index=False)
        pd.testing.assert_frame_equal(bins.read_bins(path), frame, check_exact=True)

    def test_pipeline_chromosome_policy_columns_order_and_hidden_export(self):
        path = self.small()
        config = rc.load_config(path)
        config["outputs"]["d3u_tables"] = False
        atomic_json(path, config)
        with patch.object(legacy, "build_colony_map", side_effect=AssertionError("no colonies")):
            runner, events = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S06"]["state"], "completed")
        self.assertEqual(runner.state["stages"]["S07"]["state"], "completed")
        self.assertFalse((path.parent / "output/d3u_tables.json").exists())
        index = self.index(path)
        self.assertEqual(index["chromosomes"], ["chr1", "chr2"])
        self.assertEqual(index["signals"], ["(AC)3-(CA)3", "(AT)3-(TA)3"])
        combined = next(item for item in index["tables"] if item["family"] == "all_pairs")
        frame = pd.read_csv(resolve_location(combined["location"], path.parent))
        self.assertEqual(list(frame.columns), bins.COLUMNS)
        self.assertNotIn("chrM", frame["Chromosome_Name"].tolist())
        self.assertEqual(frame["D3U_Count"].sum(), 2)
        self.assertEqual(frame[frame["Chromosome_Name"] == "chr02"]["D3U_Count"].sum(), 0)
        self.assertEqual(frame["D3U_Pair"].tolist(), [index["signals"][0]] * 5 + [index["signals"][1]] * 5)
        # Compare the complete ordered integrated output against the actual old
        # binning function; colony columns exist only in this oracle fixture.
        from recombination.reference.reference_preparation import parent_manifest
        stage = next(s for s in reference_stages_for(rc.load_config(path), path.parent) if s.id == "S06")
        internal = parent_manifest(Context(runner, stage, "oracle"), "S05", "d3u_maps.json")
        base = bins.base_table([{"chromosome": "chr1", "length": 27}, {"chromosome": "chr2", "length": 11}], 10)
        expected = []
        for signal in index["signals"]:
            sources = [pd.read_csv(resolve_location(item["location"], path.parent)) for item in internal["tables"]
                       if item["family"] == "paired" and item["signal"] == signal and item["chromosome"] != "chrM"]
            source = pd.concat(sources, ignore_index=True)
            source["Colony_Index"] = range(len(source))
            source["Colony_Member_Count"], source["Colony_Type"] = 1, "C(1)"
            legacy_bins, _ = legacy.build_pair_bin_counts(source, base, signal, bin_size=10)
            expected.append(legacy_bins[bins.COLUMNS])
        pd.testing.assert_frame_equal(frame, pd.concat(expected, ignore_index=True))
        self.assertEqual(resolve_location(combined["location"], path.parent).read_bytes(),
                         pd.concat(expected, ignore_index=True).to_csv(index=False).encode("utf-8-sig"))
        final = next(e for e in events if e["stage_id"] == "S06" and e["action"] == "D3U_END")
        self.assertEqual(final["batch_status"], "completed")
        self.assertEqual(final["d3u_batch"]["done"], final["d3u_batch"]["total"])

    def test_chrm_only_has_empty_valid_tables(self):
        path = self.small({"chrM": "ATATAT"}, ["(AT)3"])
        # Retain S03's nonempty-source requirement; an unselected nuclear band
        # is harmless when the selected reference consists only of chrM.
        (path.parent / "input/bands.tsv").write_text("chr1\t0\t1\tp1\tacen\n")
        self.run_pipeline(path)
        self.assertEqual(self.index(path)["chromosomes"], [])
        for raw in self.tables(path).values():
            self.assertTrue(pd.read_csv(io.BytesIO(raw)).empty)

    def test_shared_cache_and_private_results_are_identical(self):
        _, first = create_demo(self.workspace)
        old, _ = self.run_pipeline(first)
        expected = self.tables(first)
        _, second = create_demo(self.workspace)
        with patch.object(bins, "count_pair", side_effect=AssertionError("must reuse cache")):
            current, _ = self.run_pipeline(second)
            self.run_pipeline(first)
        self.assertEqual(current.state["stages"]["S06"]["storage"], "cache")
        self.assertEqual(old.state["stages"]["S06"]["signature"], current.state["stages"]["S06"]["signature"])
        self.assertEqual(self.tables(second), expected)
        _, private = create_demo(self.workspace)
        config = rc.load_config(private)
        config["cache"]["mode"] = "off"
        atomic_json(private, config)
        self.run_pipeline(private)
        self.assertEqual(self.tables(private), expected)

    def test_interrupt_resume_reuses_completed_chromosome(self):
        path = self.small()
        original = Context.unit
        def stop(context, name, *args, **kwargs):
            if context.stage.id == "S06" and name == "maps-chr2":
                raise KeyboardInterrupt
            return original(context, name, *args, **kwargs)
        with patch.object(Context, "unit", stop):
            _, events = self.run_pipeline(path, code=130)
        final = next(e for e in events if e["stage_id"] == "S06" and e["action"] == "D3U_END")
        self.assertEqual(final["batch_status"], "interrupted")
        self.assertEqual(final["d3u_batch"]["done"], 1)
        with patch.object(bins, "count_pair", wraps=bins.count_pair) as counter:
            _, events = self.run_pipeline(path)
        self.assertEqual(counter.call_count, 2)  # two signals on chr2 only
        self.assertTrue(any(e.get("unit") == "maps-chr1" and e["action"] == "UNIT_SKIP" for e in events))

    def test_missing_and_corrupt_bins_repair_without_rescanning(self):
        for shared in (False, True):
            with self.subTest(shared=shared):
                path = create_demo(self.workspace)[1] if shared else self.small()
                self.run_pipeline(path)
                expected = self.tables(path)
                index = self.index(path)
                target = next(item for item in index["tables"] if item["family"] == "chromosome")
                resolve_location(target["location"], path.parent).write_text("damaged")
                with patch.object(d3u, "scan_sequence", side_effect=AssertionError("no rescan")), patch.object(
                        bins, "count_pair", wraps=bins.count_pair) as counter:
                    self.run_pipeline(path)
                self.assertEqual(counter.call_count, len(index["signals"]))
                self.assertEqual(self.tables(path), expected)
                target = next(item for item in self.index(path)["tables"] if item["family"] == "all_pairs")
                resolve_location(target["location"], path.parent).unlink()
                with patch.object(bins, "count_pair", side_effect=AssertionError("derived repair must not recount")):
                    self.run_pipeline(path)
                self.assertEqual(self.tables(path), expected)

    def test_relevant_and_unrelated_settings_invalidation(self):
        path = self.small()
        old, _ = self.run_pipeline(path)
        config = rc.load_config(path)
        config["outputs"]["dpi"] = 300
        config["analysis"]["alpha"] = .01
        config["analysis"]["local_radius_bins"] = 4
        config["execution"]["max_workers"] = 1
        atomic_json(path, config)
        with patch.object(bins, "count_pair", side_effect=AssertionError("unrelated settings")):
            new, _ = self.run_pipeline(path)
        self.assertEqual(old.state["stages"]["S06"]["signature"], new.state["stages"]["S06"]["signature"])
        config["analysis"]["bin_size_bp"] = 7
        atomic_json(path, config)
        with patch.object(d3u, "scan_sequence", side_effect=AssertionError("bin width must not rescan")), patch.object(
                bins, "count_pair", wraps=bins.count_pair) as counter:
            new, _ = self.run_pipeline(path)
        self.assertEqual(counter.call_count, 4)
        self.assertNotEqual(old.state["stages"]["S06"]["signature"], new.state["stages"]["S06"]["signature"])

    def test_disable_bins_removes_index_only(self):
        path = self.small()
        self.run_pipeline(path)
        config = rc.load_config(path)
        config["outputs"]["statistics"] = config["outputs"]["circos"] = False
        atomic_json(path, config)
        runner, _ = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S06"]["state"], "disabled")
        self.assertFalse((path.parent / "output/d3u_bins.json").exists())
        self.assertTrue(list((path.parent / "output/pipeline/S06").rglob("chr1_D3U_Bins.csv")))

    def test_failed_calculation_preserves_previous_checkpoint(self):
        path = self.small()
        original = bins.count_pair
        def fail(frame, *args):
            if not frame.empty and frame["Chromosome_Name"].iloc[0] == "chr01":
                return original(frame, *args)
            raise StageError("Synthetic counting failure")
        with patch.object(bins, "count_pair", side_effect=fail):
            _, events = self.run_pipeline(path, code=1)
        final = next(e for e in events if e["stage_id"] == "S06" and e["action"] == "D3U_END")
        self.assertEqual(final["batch_status"], "failed")
        self.assertEqual(final["d3u_batch"]["done"], 1)
        # A failed unit is never advertised as a completed chromosome.
        self.assertLess(final["d3u_batch"]["done"], final["d3u_batch"]["total"])
        self.run_pipeline(path)


class BinConsoleTests(unittest.TestCase):
    def test_fixed_rows_show_chromosomes_then_pairs(self):
        from recombination.cli.d3u_progress import D3UConsole
        event = {"stage_id": "S06", "d3u_batch": {"phase": "chromosomes", "done": 1, "total": 2,
                 "current": "chr2", "sub_done": 1, "sub_total": 6, "detail": "Reading paired map"}}
        with redirect_stdout(io.StringIO()) as output:
            D3UConsole().render(event)
        rows = output.getvalue().splitlines()
        self.assertIn("Binned D3U chromosomes", rows[0])
        self.assertIn("Counted D3U pairs", rows[1])
