"""Synthetic-data regression tests for CENP-B plots; requires matplotlib."""

import contextlib
import csv
import io
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from recombination.analysis import cenp_b_analysis as analysis
from recombination.analysis import cenp_b_plots as plots
def make_fixture(root):
    result = root / "results"
    details = result / "Genome_Details"
    details.mkdir(parents=True)
    with (details / "CENP_B_chromosome_summary.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Chromosome_Name", "Chromosome_Length", "Total_Sites",
                         "Centromere_Start_Locus", "Centromere_End_Locus",
                         "First_Site_Start_Locus", "Last_Site_End_Locus", "All_Sites_Within_Centromere"])
        writer.writerows([("chr01", 250, 6, 101, 150, 1, 250, "no"),
                          ("chrM", 20, 0, "", "", "", "", "not_annotated")])
    with (details / "CENP_B_sites.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Chromosome_Name", "Start_Locus", "End_Locus"])
        writer.writerows(("chr1", start, start + 16) for start in [1, 100, 101, 200, 201, 234])
    (details / "Human_Cytobands.tsv").write_text(
        "chr1\t0\t100\tp12\tgneg\nchr1\t100\t125\tp11\tacen\n"
        "chr1\t125\t150\tq11\tacen\nchr1\t150\t250\tq12\tgpos50\n",
        encoding="utf-8")
    return result, details


def make_nuclear_plot_data():
    chromosomes, bands, histograms = {}, {}, {}
    stains = ["gneg", "gpos25", "gpos50", "gpos75", "gpos100", "gvar", "stalk"]
    for index, name in enumerate(plots.NUCLEAR_CHROMOSOMES):
        length = 120_000_000 - index * 2_000_000
        start = int(length * 0.4) // 1_000_000 * 1_000_000
        end = start + 8_000_000
        edges = list(range(0, length + 1, 1_000_000))
        counts = [(position + index) % 4 for position in range(len(edges) - 1)]
        peak = start // 1_000_000
        counts[peak:peak + 5] = [20, 90, 180, 90, 20]
        chromosomes[name] = plots.Chromosome(name, length, sum(counts), (start + 1, end))
        boundaries = sorted({0, length, start, (start + end) // 2, end,
                             *range(0, length, 5_000_000)})
        bands[name] = [plots.Cytoband(left, right, "band%d" % j,
                                      "acen" if start <= left < end else stains[j % len(stains)])
                       for j, (left, right) in enumerate(zip(boundaries, boundaries[1:]))]
        histograms[name] = plots.Histogram(edges, counts, counts.copy())
    chromosomes["chrM"] = plots.Chromosome("chrM", 20, 0, None)
    bands["chrM"] = []
    histograms["chrM"] = plots.Histogram([0, 20], [0], [0])
    return chromosomes, bands, histograms


class PlotTests(unittest.TestCase):
    def test_combined_layout_uses_24_panels_and_one_shared_legend(self):
        chromosomes, bands, histograms = make_nuclear_plot_data()
        figure = plots.create_combined_chromosome_figure(chromosomes, bands, histograms, dpi=30)
        try:
            self.assertEqual(len(figure.axes), 48)
            self.assertEqual(len(figure.legends), 1)
            self.assertEqual([axis.get_title(loc="left") for axis in figure.axes[::2]],
                             list(plots.NUCLEAR_CHROMOSOMES))
            self.assertEqual([text.get_text() for text in figure.legends[0].get_texts()],
                             list(plots.CYTOBAND_COLORS) + ["acen start", "acen end"])
            for index, name in enumerate(plots.NUCLEAR_CHROMOSOMES):
                ideogram, histogram = figure.axes[index * 2:index * 2 + 2]
                self.assertEqual(ideogram.get_xlim(), histogram.get_xlim())
                self.assertEqual([bar.get_height() for bar in histogram.patches[:-1]],
                                 histograms[name].density_per_mb)
                self.assertIsNone(ideogram.get_legend())
                start, end = chromosomes[name].centromere
                self.assertIsNone(histogram.get_legend())
                information = next(text for text in histogram.texts if text.get_gid() == "chromosome_summary")
                self.assertEqual(information.get_text(),
                                 "Number of sites: %s\nChromosome length: %.3f Mb\nCentromere start locus: %.3f Mb\nCentromere end locus: %.3f Mb" %
                                 (format(chromosomes[name].total_sites, ","), chromosomes[name].length / 1_000_000,
                                  (start - 1) / 1_000_000, end / 1_000_000))
                self.assertEqual(information.get_color(), "black")
                self.assertGreaterEqual(information.get_fontsize(), 15)
                self.assertEqual(histogram.get_title(loc="left"), "")
                self.assertGreaterEqual(histogram.get_xticklabels()[0].get_fontsize(), 17)
            self.assertLess(figure.axes[0].get_position().x0, figure.axes[2].get_position().x0)
            self.assertAlmostEqual(figure.axes[0].get_position().y0, figure.axes[2].get_position().y0)
            self.assertGreater(figure.axes[0].get_position().y0, figure.axes[4].get_position().y0)
        finally:
            figure.clear()

    def test_combined_save_runs_after_all_singles_and_failure_preserves_them(self):
        chromosomes, bands, histograms = make_nuclear_plot_data()
        for fail_columns in (None, 2, 3):
            with self.subTest(fail_columns=fail_columns), tempfile.TemporaryDirectory() as directory:
                result, _ = make_fixture(Path(directory))
                output = result / "CENP_B_Plots"
                single = mock.Mock()
                single.savefig.side_effect = lambda path, **kwargs: Path(path).write_bytes(b"single PNG")

                def combined(*args, columns=2):
                    self.assertEqual(len(list(output.glob("chr*_CENP_B_distribution.png"))), 25)
                    if columns == 3:
                        self.assertTrue((output / plots.COMBINED_FILENAME).is_file())
                    if columns == fail_columns:
                        raise RuntimeError("combined rendering failed")
                    figure = mock.Mock()
                    figure.savefig.side_effect = lambda path, **kwargs: Path(path).write_bytes(b"combined PNG")
                    return figure

                with mock.patch.object(plots, "read_chromosomes", return_value=chromosomes), \
                        mock.patch.object(plots, "read_cytobands", return_value=bands), \
                        mock.patch.object(plots, "read_histograms", return_value=histograms), \
                        mock.patch.object(plots, "create_chromosome_figure", return_value=single), \
                        mock.patch.object(plots, "create_combined_chromosome_figure", side_effect=combined), \
                        contextlib.redirect_stdout(io.StringIO()):
                    if fail_columns is not None:
                        with self.assertRaisesRegex(RuntimeError, "combined rendering failed"):
                            plots.plot_chromosome_histograms(result)
                    else:
                        paths = plots.plot_chromosome_histograms(result)
                        self.assertEqual(len(paths), 27)
                        self.assertEqual(paths[-2].name, plots.COMBINED_FILENAME)
                        self.assertEqual(paths[-1].name, plots.THREE_COLUMN_FILENAME)
                        self.assertEqual(paths[-1].read_bytes(), b"combined PNG")
                self.assertEqual(len(list(output.glob("chr*_CENP_B_distribution.png"))), 25)
                self.assertFalse(list(result.glob(".cenp_b_combined_*")))

    def test_three_column_overview_preserves_two_column_data_and_styling(self):
        data = make_nuclear_plot_data()
        original = plots.create_combined_chromosome_figure(*data, dpi=30)
        alternative = plots.create_combined_chromosome_figure(*data, dpi=30, columns=3)
        try:
            self.assertEqual(len(alternative.axes), 48)
            self.assertEqual(len(alternative.legends), 1)
            self.assertLess(alternative.get_figheight(), original.get_figheight())
            for old, new in zip(original.axes, alternative.axes):
                self.assertEqual(old.get_title(loc="left"), new.get_title(loc="left"))
                self.assertEqual(old.get_xlim(), new.get_xlim())
                self.assertEqual([patch.get_facecolor() for patch in old.patches],
                                 [patch.get_facecolor() for patch in new.patches])
                self.assertEqual([(text.get_text(), text.get_color()) for text in old.texts],
                                 [(text.get_text(), text.get_color()) for text in new.texts])
                for old_text, new_text in zip(old.texts, new.texts):
                    if old_text.get_gid() == "chromosome_summary":
                        self.assertEqual(old_text.get_fontsize(), 15)
                        self.assertEqual(new_text.get_fontsize(), 13)
                    else:
                        self.assertEqual(old_text.get_fontsize(), new_text.get_fontsize())
                self.assertEqual([label.get_fontsize() for label in old.get_xticklabels()],
                                 [label.get_fontsize() for label in new.get_xticklabels()])
            positions = [axis.get_position() for axis in alternative.axes[::2]]
            for index in range(24):
                self.assertAlmostEqual(positions[index].y0, positions[(index // 3) * 3].y0)
                if index % 3:
                    self.assertGreater(positions[index].x0, positions[index - 1].x0)
            self.assertGreater(positions[0].y0, positions[3].y0)
            self.assertLess(positions[0].width, original.axes[0].get_position().width)
        finally:
            original.clear()
            alternative.clear()

    def test_histogram_boundaries_empty_bins_and_short_final_bin(self):
        with tempfile.TemporaryDirectory() as directory:
            _, details = make_fixture(Path(directory))
            chromosomes = plots.read_chromosomes(details / "CENP_B_chromosome_summary.csv")
            histograms = plots.read_histograms(details / "CENP_B_sites.csv", chromosomes, 100)
            histogram = histograms["chr01"]
            self.assertEqual(histogram.edges, [0, 100, 200, 250])
            self.assertEqual(histogram.counts, [2, 2, 2])
            self.assertEqual(histogram.density_per_mb, [20_000, 20_000, 40_000])
            self.assertEqual(histograms["chrM"].counts, [0])
            self.assertEqual(histograms["chrM"].density_per_mb, [0])
            smaller_bins = plots.read_histograms(details / "CENP_B_sites.csv", chromosomes, 25)
            self.assertEqual(smaller_bins["chr01"].counts, [1, 0, 0, 1, 1, 0, 0, 1, 1, 1])
            self.assertEqual(sum(smaller_bins["chr01"].counts), 6)

    def test_cytobands_and_boundary_lines_align_with_histogram(self):
        from matplotlib.colors import to_rgba

        with tempfile.TemporaryDirectory() as directory:
            _, details = make_fixture(Path(directory))
            chromosomes = plots.read_chromosomes(details / "CENP_B_chromosome_summary.csv")
            bands = plots.read_cytobands(details / "Human_Cytobands.tsv", chromosomes)
            histograms = plots.read_histograms(details / "CENP_B_sites.csv", chromosomes, 100)
            figure = plots.create_chromosome_figure(chromosomes["chr01"], bands["chr01"],
                                                    histograms["chr01"], 100)
            try:
                figure.canvas.draw()
                ideogram, histogram = figure.axes
                self.assertEqual(ideogram.get_xlim(), histogram.get_xlim())
                self.assertEqual(histogram.get_xlim(), (0, 250 / 1_000_000))
                self.assertEqual([bar.get_height() for bar in histogram.patches[:3]],
                                 [20_000, 20_000, 40_000])
                self.assertEqual([line.get_xdata()[0] for line in histogram.lines],
                                 [100 / 1_000_000, 150 / 1_000_000])
                self.assertEqual(ideogram.patches[1].get_facecolor(), to_rgba(plots.CYTOBAND_COLORS["acen"]))
                self.assertEqual(ideogram.patches[2].get_facecolor(), to_rgba(plots.CYTOBAND_COLORS["acen"]))
                self.assertEqual(bands["chrM"], [])
            finally:
                figure.clear()

    def test_headless_pngs_and_empty_mitochondrial_chromosome(self):
        from PIL import Image

        with tempfile.TemporaryDirectory() as directory:
            result, _ = make_fixture(Path(directory))
            with contextlib.redirect_stdout(io.StringIO()) as log:
                paths = plots.plot_chromosome_histograms(result, bin_size=100, dpi=100)
            self.assertEqual([path.name for path in paths],
                             ["chr01_CENP_B_distribution.png", "chrM_CENP_B_distribution.png"])
            self.assertTrue(all(path.parent == result / "CENP_B_Plots" for path in paths))
            for path in paths:
                with Image.open(path) as image:
                    self.assertEqual(image.size, (1350, 550))
                    self.assertEqual(image.format, "PNG")
                    image.verify()
            self.assertIn("Written 2 chromosome plots:", log.getvalue())
            self.assertFalse(list(result.glob(".cenp_b_plots_*")))

    def test_inconsistent_tables_do_not_replace_existing_plots(self):
        with tempfile.TemporaryDirectory() as directory:
            result, details = make_fixture(Path(directory))
            output = result / "CENP_B_Plots"
            output.mkdir()
            previous = output / "chr01_CENP_B_distribution.png"
            previous.write_bytes(b"existing plot")
            with (details / "CENP_B_sites.csv").open("a", newline="") as handle:
                csv.writer(handle).writerow(("chr1", 10, 26))
            with contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(ValueError, "Site count differs"):
                    plots.plot_chromosome_histograms(result, bin_size=100)
            self.assertEqual(previous.read_bytes(), b"existing plot")

    def test_centromere_coordinate_mismatch_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            _, details = make_fixture(Path(directory))
            chromosomes = plots.read_chromosomes(details / "CENP_B_chromosome_summary.csv")
            chromosomes["chr01"] = plots.Chromosome("chr01", 250, 6, (100, 150))
            with self.assertRaisesRegex(ValueError, "acen boundaries differ"):
                plots.read_cytobands(details / "Human_Cytobands.tsv", chromosomes)

    def test_analysis_redraws_changed_bins_without_searching_or_rewriting_csvs(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            result, details = make_fixture(root)
            csv_paths = [details / "CENP_B_sites.csv", details / "CENP_B_chromosome_summary.csv"]
            before = [(path.read_bytes(), path.stat().st_mtime_ns) for path in csv_paths]
            with mock.patch.object(analysis, "RUN_SITE_ANALYSIS", False), \
                    mock.patch.object(analysis, "read_sizes") as sizes, \
                    mock.patch.object(analysis, "read_centromeres") as centromeres, \
                    mock.patch.object(analysis, "discover_chromosomes") as discover, \
                    mock.patch.object(analysis, "run_scans") as scan, \
                    mock.patch.object(analysis, "write_outputs") as write, \
                    mock.patch.object(analysis, "plot_chromosome_histograms",
                                      wraps=plots.plot_chromosome_histograms) as draw:
                for bin_size in (100, 50):
                    with self.subTest(bin_size=bin_size), contextlib.redirect_stdout(io.StringIO()) as log:
                        self.assertEqual(analysis.main(["--result-dir", str(result), "--genome-dir",
                                                        str(root / "nonexistent_genome"),
                                                        "--plot-bin-size", str(bin_size)]), 0)
                    self.assertIn("Mode: plots only", log.getvalue())
                    self.assertIn("Chromosome overview", log.getvalue())
                    self.assertIn("active search workers: 0", log.getvalue())
                    self.assertEqual(draw.call_args.args[2], bin_size)
                for unused in (sizes, centromeres, discover, scan, write):
                    unused.assert_not_called()
                self.assertEqual(draw.call_count, 2)
            self.assertEqual([(path.read_bytes(), path.stat().st_mtime_ns) for path in csv_paths], before)
            self.assertEqual(len(list((result / "CENP_B_Plots").glob("*.png"))), 2)
            self.assertFalse((details / ".cenp_b_analysis.lock").exists())

    def test_analysis_calls_plotting_and_reports_plot_failure_after_csv_save(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            result, details = make_fixture(root)
            genome = root / "genome"
            genome.mkdir()
            motif = "ATTCGTTGGAACCGGGA"
            (genome / "chr1.fa").write_text(">chr1\n" + motif + "N" * 216 + motif + "\n")
            (genome / "chrM.fa").write_text(">chrM\n" + "N" * 20 + "\n")
            (details / "Human_Genome_Chromosomes_length.csv").write_text(
                "Chromosome,Size\nchr01,250\nchrM,20\n")
            args = ["--genome-dir", str(genome), "--result-dir", str(result), "--workers", "1",
                    "--no-progress", "--no-plot", "--plot-bin-size", "100"]
            with mock.patch.object(analysis, "RUN_SITE_ANALYSIS", True), \
                    contextlib.redirect_stdout(io.StringIO()) as log:
                self.assertEqual(analysis.main(args), 0)
            self.assertIn("Written 2 chromosome plots:", log.getvalue())
            self.assertEqual(len(list((result / "CENP_B_Plots").glob("*.png"))), 2)
            with mock.patch.object(analysis, "RUN_SITE_ANALYSIS", True), \
                    mock.patch.object(analysis, "plot_chromosome_histograms", side_effect=ValueError("test failure")), \
                    contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()) as error:
                self.assertEqual(analysis.main(args), 1)
            self.assertIn("CSV outputs were saved, but chromosome plotting failed", error.getvalue())
            self.assertTrue((details / "CENP_B_sites.csv").is_file())
            self.assertTrue((details / "CENP_B_chromosome_summary.csv").is_file())
            self.assertFalse((details / ".cenp_b_analysis.lock").exists())


if __name__ == "__main__":
    unittest.main()
