"""S07 Poisson-only acceptance on tiny fixtures, never real-genome data."""

import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd

from recombination.analysis import d3u_statistics as stats, poisson_kernels as kernels, d3u_bins as bins, d3u_pipeline as d3u
from recombination.config import run_config as rc
from recombination.core.pipeline_runner import Runner, Context, StageError, atomic_json
from tests.pipeline_scope import stages_through_s07 as reference_stages_for
from recombination.core.artifact_refs import resolve_location
from recombination.reference.reference_demo import create_demo
from recombination.legacy import statistics_analysis as legacy
from tests import test_d3u_bins as fixtures


class KernelTests(unittest.TestCase):
    def test_poisson_tail_known_values_and_preserved_fallback_identity(self):
        import math
        expected = 1 - 5 * math.exp(-2)
        self.assertAlmostEqual(kernels.poisson_upper_tail(3, 2), expected, places=14)
        config, _ = rc.new_template("workspace")
        backend = stats.numeric_settings(config)["poisson_backend"]
        with patch.object(legacy, "_scipy_poisson", None):
            self.assertAlmostEqual(kernels.poisson_upper_tail(3, 2), expected, places=14)
            self.assertEqual(stats.numeric_settings(config)["poisson_backend"], "legacy-fallback")
            self.assertEqual(kernels.poisson_upper_tail(1, 0), 0)
            self.assertEqual(kernels.poisson_upper_tail(0, 0), 1)
        if backend.startswith("scipy-"):
            self.assertNotEqual(backend, "legacy-fallback")

    def frame(self, counts, length=None, width=10):
        length = length or len(counts) * width
        frame = bins.base_table([{"chromosome": "chr1", "length": length}], width)
        frame["D3U_Pair"], frame["D3U_Count"] = "(AT)3-(TA)3", counts
        frame["D3U_Density_Per_Mb"] = frame["D3U_Count"] * (1_000_000 / frame["Bin_Length"])
        return frame[bins.COLUMNS]

    def test_numeric_exact_parity_ties_zeros_short_bin_and_no_neighbors(self):
        for counts, length, radius in (([0, 0, 0], 30, 15), ([2, 2, 1], 30, 1), ([0, 4, 1, 2], 37, 1), ([4], 10, 15), ([0], 10, 15)):
            with self.subTest(counts=counts):
                frame = self.frame(counts, length)
                old = legacy.calculate_peak_statistics_for_signal(frame, "(AT)3-(TA)3", "D3U", "D3U_Count", "D3U_Density_Per_Mb", local_radius_bins=radius)
                with patch.object(legacy, "empirical_upper_tail", side_effect=AssertionError("disabled empirical")):
                    new = kernels.calculate_poisson_peaks(frame, "(AT)3-(TA)3", "D3U", "D3U_Count", "D3U_Density_Per_Mb", local_radius_bins=radius)
                pd.testing.assert_frame_equal(pd.DataFrame(new)[kernels.NUMERIC_COLUMNS], pd.DataFrame(old)[kernels.NUMERIC_COLUMNS], check_exact=True)
                if len(counts) == 1:
                    self.assertEqual(new[0]["Poisson_Local_One_Sided_P"], 0 if counts[0] else 1)
                if counts == [2, 2, 1]:
                    self.assertEqual(new[0]["Peak_Bin_Index"], 0)
        # Equal density is resolved by count before the earliest bin.
        frame = self.frame([1, 2, 1], 25)
        frame["D3U_Density_Per_Mb"] = [1., 2., 2.]
        result = kernels.calculate_poisson_peaks(frame, "(AT)3-(TA)3", "D3U", "D3U_Count", "D3U_Density_Per_Mb")
        self.assertEqual(result[0]["Peak_Bin_Index"], 1)

    def test_bh_exact_old_family_order_ties_nan_and_filter_boundary(self):
        p = [.04, .01, np.nan, 0., 1., .01]
        frame = pd.DataFrame({"Signal_Type": ["D3U"] * len(p), "Poisson_Local_One_Sided_P": p,
                              "Empirical_Local_One_Sided_P": p})
        old = legacy.add_fdr_columns(frame)
        new = stats.correct_bh(frame.drop(columns="Empirical_Local_One_Sided_P"))
        for column in kernels.Q_COLUMNS:
            np.testing.assert_array_equal(new[column], old[column])
        shuffled = frame.sample(frac=1, random_state=4)
        np.testing.assert_array_equal(stats.correct_bh(shuffled)[kernels.Q_COLUMNS[0]].sort_index(), new[kernels.Q_COLUMNS[0]])
        new["D3U_Pair"], new["Chromosome"] = "(AT)3-(TA)3", "chr01"
        self.assertEqual(len(stats.significant_peaks(new, float(new.iloc[0][kernels.Q_COLUMNS[0]]))), 4)

    def test_removing_colony_tests_changes_only_correction_family(self):
        frame = pd.DataFrame({"Signal_Type": ["D3U", "D3U", "Colony", "Colony"],
                              "Poisson_Local_One_Sided_P": [.01, .04, .9, .9],
                              "Empirical_Local_One_Sided_P": [.01, .04, .9, .9]})
        old = legacy.add_fdr_columns(frame)
        new = stats.correct_bh(frame.iloc[:2].drop(columns="Empirical_Local_One_Sided_P"))
        np.testing.assert_array_equal(new[kernels.Q_COLUMNS[1]], old.iloc[:2][kernels.Q_COLUMNS[1]])
        self.assertFalse(np.array_equal(new[kernels.Q_COLUMNS[0]], old.iloc[:2][kernels.Q_COLUMNS[0]]))
        np.testing.assert_allclose(new[kernels.Q_COLUMNS[0]], [.02, .04])

    def test_annotation_priority_missing_acen_and_coordinate_loading(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
            folder = Path(temporary)
            text = "chr1\t0\t30\tp1\tgneg\nchr1\t30\t40\tp2\tacen\nchr1\t40\t50\tq1\tacen\nchr1\t50\t100\tq2\tgneg\n"
            (folder / "cytobands.tsv").write_text(text)
            (folder / "Human_Cytobands.tsv").write_text(text)
            bands = kernels.load_annotations(folder / "cytobands.tsv")
            pd.testing.assert_frame_equal(bands, legacy.load_cytobands(folder), check_exact=True)
            self.assertEqual(legacy.get_centromere_bounds("chr1", bands), (31, 50))
            for start, end, expected in ((25, 35, "centromeric"), (1, 10, "p_terminal"), (91, 100, "q_terminal"),
                                         (21, 30, "p_pericentromeric"), (51, 60, "q_pericentromeric"), (70, 75, "internal")):
                self.assertEqual(legacy.get_peak_region_annotation("chr1", start, end, 100, bands, 10, 5)["Region_Class"], expected)
            result = legacy.get_peak_region_annotation("chr1", 45, 50, 100, None, 10, 5)
            self.assertFalse(result["Centromere_Annotation_Available"])
            self.assertEqual(result["Peak_Chromosome_Arm"], "unknown")
            self.assertEqual(result["Region_Class"], "internal")


class StatisticsTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name).resolve()

    def small(self, **kwargs):
        helper = fixtures.BinTests()
        helper.workspace = self.workspace
        return helper.small(**kwargs)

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
        return json.loads((path.parent / "output/d3u_statistics.json").read_text())

    def location(self, path, family):
        item = next(item for item in self.index(path)["tables"] if item["family"] == family)
        return resolve_location(item["location"], path.parent)

    def tables(self, path):
        return {item["family"]: resolve_location(item["location"], path.parent).read_bytes() for item in self.index(path)["tables"]}

    def change(self, path, callback):
        config = rc.load_config(path)
        callback(config)
        atomic_json(path, config)

    def test_full_output_matches_old_poisson_only_records_and_summary(self):
        path = self.small()
        with patch.object(legacy, "empirical_upper_tail", side_effect=AssertionError("no empirical")), patch.object(
                legacy, "build_colony_map", side_effect=AssertionError("no colony")):
            runner, events = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S07"]["state"], "completed")
        self.assertEqual(self.index(path)["test_count"], 4)
        context = Context(runner, next(s for s in reference_stages_for(rc.load_config(path), path.parent) if s.id == "S07"), "oracle")
        records, signals, pairs, bands = stats.plan(context, rc.load_config(path))
        old_records, old_summaries = [], []
        for signal in signals:
            frame = bins.read_bins(pairs[signal])
            old_records.extend(legacy.calculate_peak_statistics_for_signal(frame, signal, "D3U", "D3U_Count", "D3U_Density_Per_Mb",
                local_radius_bins=15, cytobands_df=kernels.load_annotations(bands), telomere_radius_bp=1_000_000, pericentromere_radius_bp=2_500_000))
            frame["Colony_Count"], frame["Colony_Density_Per_Mb"] = 0, 0.
            old_summaries.append(legacy.summarize_pair(frame, pd.DataFrame(), signal))
        expected = stats.ordered_peaks(legacy.add_fdr_columns(pd.DataFrame(old_records)))[kernels.PEAK_COLUMNS]
        actual = stats.read_table(self.location(path, "peaks"))
        pd.testing.assert_frame_equal(actual, expected, check_exact=True, check_dtype=False)
        self.assertEqual(self.location(path, "peaks").read_bytes(), expected.to_csv(index=False).encode("utf-8-sig"))
        expected_summary = pd.DataFrame(old_summaries)[kernels.SUMMARY_COLUMNS]
        pd.testing.assert_frame_equal(stats.read_table(self.location(path, "summary")), expected_summary, check_exact=True)
        pd.testing.assert_frame_equal(stats.read_table(self.location(path, "significant")), stats.significant_peaks(expected, .05), check_dtype=False)
        self.assertFalse(any("Empirical" in c or "Colony" in c for c in actual.columns))
        final = next(e for e in events if e["stage_id"] == "S07" and e["action"] == "D3U_END")
        self.assertEqual(final["batch_status"], "completed")
        self.assertEqual(final["d3u_batch"]["done"], final["d3u_batch"]["total"])

    def test_shared_private_and_cross_run_cache_parity(self):
        _, first = create_demo(self.workspace)
        self.run_pipeline(first)
        expected = self.tables(first)
        _, second = create_demo(self.workspace)
        with patch.object(kernels, "calculate_poisson_peaks", side_effect=AssertionError("reuse")), patch.object(stats, "correct_bh", side_effect=AssertionError("reuse BH")):
            runner, _ = self.run_pipeline(second)
            self.run_pipeline(first)
        self.assertEqual(runner.state["stages"]["S07"]["storage"], "cache")
        self.assertEqual(self.tables(second), expected)
        _, third = create_demo(self.workspace)
        self.change(third, lambda c: c["cache"].update(mode="off"))
        self.run_pipeline(third)
        self.assertEqual(self.tables(third), expected)

    def test_alpha_only_rebuilds_filter_and_report_for_private_and_shared(self):
        for shared in (False, True):
            with self.subTest(shared=shared):
                path = create_demo(self.workspace)[1] if shared else self.small()
                self.run_pipeline(path)
                before = self.tables(path)
                self.change(path, lambda c: c["analysis"].update(alpha=.01))
                with patch.object(kernels, "calculate_poisson_peaks", side_effect=AssertionError("no tests")), patch.object(
                        stats, "correct_bh", side_effect=AssertionError("no BH")), patch.object(
                        legacy, "get_peak_region_annotation", side_effect=AssertionError("no annotation")):
                    self.run_pipeline(path)
                self.assertEqual(self.tables(path)["peaks"], before["peaks"])
                self.assertEqual(self.tables(path)["summary"], before["summary"])
                self.assertIn("0_01", self.location(path, "significant").name)

    def test_annotation_settings_only_preserve_tests_and_bh(self):
        path = self.small()
        self.run_pipeline(path)
        self.change(path, lambda c: c["analysis"].update(telomere_radius_bp=0, pericentromere_radius_bp=0))
        with patch.object(kernels, "calculate_poisson_peaks", side_effect=AssertionError("no tests")), patch.object(
                stats, "correct_bh", side_effect=AssertionError("no BH")), patch.object(legacy, "get_peak_region_annotation", wraps=legacy.get_peak_region_annotation) as annotation:
            self.run_pipeline(path)
        self.assertEqual(annotation.call_count, 4)

    def test_cytoband_only_change_targets_one_chromosome_annotation(self):
        path = self.small()
        self.run_pipeline(path)
        # Edit the original input, not S03's regenerable prepared artifact.
        source = path.parent / "input/bands.tsv"
        source.write_text(source.read_text().replace("chr1\t0\t27", "chr1\t0\t26"))
        with patch.object(kernels, "calculate_poisson_peaks", side_effect=AssertionError("no tests")), patch.object(
                stats, "correct_bh", side_effect=AssertionError("no BH")), patch.object(legacy, "get_peak_region_annotation", wraps=legacy.get_peak_region_annotation) as annotation:
            self.run_pipeline(path)
        self.assertEqual(annotation.call_count, 2)

    def test_background_radius_rebuilds_tests_and_bh_but_not_annotation(self):
        path = self.small()
        self.run_pipeline(path)
        self.change(path, lambda c: c["analysis"].update(local_radius_bins=1))
        with patch.object(kernels, "calculate_poisson_peaks", wraps=kernels.calculate_poisson_peaks) as calculate, patch.object(
                stats, "correct_bh", wraps=stats.correct_bh) as bh, patch.object(
                legacy, "get_peak_region_annotation", side_effect=AssertionError("peak positions unchanged")):
            self.run_pipeline(path)
        self.assertEqual(calculate.call_count, 4)
        self.assertEqual(bh.call_count, 1)

    def test_worker_dpi_and_formats_do_not_invalidate_statistics(self):
        path = self.small()
        old, _ = self.run_pipeline(path)
        def change(config):
            config["execution"]["max_workers"] = 1
            config["outputs"].update(dpi=300, formats=["png"])
        self.change(path, change)
        with patch.object(kernels, "calculate_poisson_peaks", side_effect=AssertionError("no tests")), patch.object(stats, "correct_bh", side_effect=AssertionError("no BH")):
            new, _ = self.run_pipeline(path)
        self.assertEqual(old.state["stages"]["S07"]["signature"], new.state["stages"]["S07"]["signature"])

    def test_empty_nuclear_selection_and_no_significant_peaks(self):
        path = self.small(sequences={"chrM": "ATATAT"}, motifs=["(AT)3"])
        (path.parent / "input/bands.tsv").write_text("chr1\t0\t1\tp1\tacen\n")
        _, events = self.run_pipeline(path)
        self.assertTrue(self.index(path)["no_tests"])
        self.assertTrue(any(e["action"] == "NO_TESTS" for e in events))
        for family in ("summary", "peaks", "significant"):
            self.assertTrue(stats.read_table(self.location(path, family)).empty)
        path = self.small(sequences={"chr1": "NNNNNNNNNNNN"}, motifs=["(AT)3"])
        self.run_pipeline(path)
        self.assertTrue(stats.read_table(self.location(path, "significant")).empty)

    def test_interrupt_resume_chromosome_and_global_bh(self):
        for stop_name in ("tests-chr2", "bh", "significant"):
            with self.subTest(stop_name=stop_name):
                path = self.small()
                original = Context.unit
                def stop(context, name, *args, **kwargs):
                    if context.stage.id == "S07" and name == stop_name:
                        raise KeyboardInterrupt
                    return original(context, name, *args, **kwargs)
                with patch.object(Context, "unit", stop):
                    _, events = self.run_pipeline(path, code=130)
                self.assertFalse((path.parent / "output/d3u_statistics.json").exists())
                final = next(e for e in events if e["stage_id"] == "S07" and e["action"] == "D3U_END")
                self.assertEqual(final["batch_status"], "interrupted")
                with patch.object(kernels, "calculate_poisson_peaks", wraps=kernels.calculate_poisson_peaks) as calculate:
                    self.run_pipeline(path)
                self.assertEqual(calculate.call_count, 2 if stop_name == "tests-chr2" else 0)

    def test_failure_retains_chromosome_checkpoint_and_final_progress(self):
        path = self.small()
        with patch.object(stats, "correct_bh", side_effect=StageError("Synthetic BH failure")):
            _, events = self.run_pipeline(path, code=1)
        final = next(e for e in events if e["stage_id"] == "S07" and e["action"] == "D3U_END")
        self.assertEqual(final["batch_status"], "failed")
        with patch.object(kernels, "calculate_poisson_peaks", side_effect=AssertionError("no tests")):
            self.run_pipeline(path)

    def test_interrupt_inside_bh_and_during_file_write_publishes_no_partial_result(self):
        for inside_bh in (True, False):
            with self.subTest(inside_bh=inside_bh):
                path = self.small()
                original = stats.save_table
                def stop_write(folder, filename, frame):
                    if filename.startswith("Significant_Peaks"):
                        (folder / filename).write_text("partial")
                        raise KeyboardInterrupt
                    return original(folder, filename, frame)
                interrupted = (patch.object(stats, "correct_bh", side_effect=KeyboardInterrupt) if inside_bh
                               else patch.object(stats, "save_table", side_effect=stop_write))
                with interrupted:
                    self.run_pipeline(path, code=130)
                self.assertFalse((path.parent / "output/d3u_statistics.json").exists())
                with patch.object(kernels, "calculate_poisson_peaks", side_effect=AssertionError("no repeated tests")):
                    self.run_pipeline(path)
                self.assertEqual(list(stats.read_table(self.location(path, "peaks")).columns), kernels.PEAK_COLUMNS)

    def test_missing_corrupt_final_files_rebuild_without_tests(self):
        for shared in (False, True):
            with self.subTest(shared=shared):
                path = create_demo(self.workspace)[1] if shared else self.small()
                self.run_pipeline(path)
                expected = self.tables(path)
                self.location(path, "peaks").write_text("corrupt")
                self.location(path, "significant").unlink()
                with patch.object(kernels, "calculate_poisson_peaks", side_effect=AssertionError("no tests")), patch.object(stats, "correct_bh", side_effect=AssertionError("no BH")):
                    self.run_pipeline(path)
                self.assertEqual(self.tables(path), expected)

    def test_disabled_statistics_remove_only_index(self):
        path = self.small()
        self.run_pipeline(path)
        self.change(path, lambda c: c["outputs"].update(statistics=False))
        runner, _ = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S07"]["state"], "disabled")
        self.assertFalse((path.parent / "output/d3u_statistics.json").exists())
        self.assertTrue(list((path.parent / "output/pipeline/S07").rglob("Pair_Summary.csv")))


class StatisticsConsoleTests(unittest.TestCase):
    def test_chromosomes_above_pairs_and_bh_has_no_invented_percentage(self):
        from recombination.cli.d3u_progress import D3UConsole
        event = {"stage_id": "S07", "d3u_batch": {"phase": "chromosomes", "done": 1, "total": 2,
                 "current": "chr2", "sub_done": 1, "sub_total": 6, "detail": "Poisson"}}
        with redirect_stdout(io.StringIO()) as output:
            D3UConsole().render(event)
        self.assertIn("Analyzed D3U chromosomes", output.getvalue().splitlines()[0])
        self.assertIn("Completed Poisson pairs", output.getvalue().splitlines()[1])
        event["d3u_batch"].update(phase="statistics_final", current="Global Poisson BH correction", task_status="running")
        with redirect_stdout(io.StringIO()) as output:
            D3UConsole().render(event)
        self.assertNotIn("%", output.getvalue())
        event["d3u_batch"].update(phase="chromosomes", total=0)
        with redirect_stdout(io.StringIO()) as output:
            D3UConsole().render(event)
        self.assertIn("No analyzable chromosomes", output.getvalue())
        self.assertNotIn("%", output.getvalue())
