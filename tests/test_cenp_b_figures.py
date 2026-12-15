"""S10 acceptance: tiny sequences, low-DPI real rendering; no real genome work."""

import csv
import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from PIL import Image

from recombination.analysis import cenp_b_figures as figures, cenp_b_plots as plots, cenp_b_render as render
from recombination.analysis import cenp_b_pipeline as candidates, cenp_b_analysis as scan
from recombination.config import run_config as rc
from recombination.core.pipeline_runner import Runner, Context, atomic_json
from tests.pipeline_scope import stages_through_s10 as reference_stages_for
from recombination.core.artifact_refs import resolve_location
from recombination.reference.reference_demo import create_demo
from tests import test_cenp_b_pipeline as fixtures
from tests.test_cenp_b_analysis import HIT, REVERSE_HIT


class FigureTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name).resolve()

    def small(self, sequences=None, assembly="hs1", width=20, dpi=24, formats=None):
        helper = fixtures.CENPBPipelineTests()
        helper.workspace = self.workspace
        path = helper.small(sequences=sequences, assembly=assembly)
        config = rc.load_config(path)
        config["analysis"]["bin_size_bp"] = width
        config["outputs"].update(dpi=dpi, formats=formats or ["png", "jpg"])
        atomic_json(path, config)
        return path

    def run_pipeline(self, path, on_event=None, code=3):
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
        return json.loads((path.parent / "output/cenp_b_figures.json").read_text())

    def pictures(self, path):
        return {resolve_location(r["location"], path.parent).name:
                resolve_location(r["location"], path.parent).read_bytes() for r in self.index(path)["figures"]}

    def context(self, runner, path):
        return Context(runner, next(s for s in reference_stages_for(rc.load_config(path), path.parent) if s.id == "S10"), "oracle")

    def change(self, path, mutate):
        config = rc.load_config(path)
        mutate(config)
        atomic_json(path, config)

    def test_numeric_old_parity_boundaries_last_width_and_visual_pixels(self):
        path = self.small({"chr1": HIT + "NNN" + HIT + "N" + REVERSE_HIT, "chrM": "N" * 19})
        runner, events = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S10"]["state"], "completed")
        self.assertEqual(runner.state["stages"]["S11"]["state"], "blocked")
        context, config = self.context(runner, path), rc.load_config(path)
        chromosomes, bands, tables, assembly = figures.plan(context, config)
        old = plots.read_histograms(tables["sites"], chromosomes, 20)
        unit = next(a for a in runner.state["stages"]["S10"]["artifacts"] if runner.artifact_name(a) == "histograms.json")
        stored = json.loads(runner.resolve_artifact(unit).read_text())
        for name, h in old.items():
            self.assertEqual(stored[name], {"edges": h.edges, "counts": h.counts, "density_per_mb": h.density_per_mb})
        self.assertEqual(old["chr01"].counts, [1, 2, 0])
        self.assertEqual(old["chr01"].edges, [0, 20, 40, 55])
        self.assertEqual(old["chrM"].counts, [0])
        figure = plots.create_chromosome_figure(chromosomes["chr01"], bands["chr01"], old["chr01"], 20, 24)
        oracle = self.workspace / "old.png"
        try:
            figure.savefig(oracle, format="png", dpi=24)
        finally:
            figure.clear()
        actual = next(r for r in self.index(path)["figures"] if r["chromosome"] == "chr01" and r["format"] == "png")
        with Image.open(oracle) as a, Image.open(resolve_location(actual["location"], path.parent)) as b:
            self.assertEqual(a.size, b.size)
            self.assertEqual(a.tobytes(), b.tobytes())
        self.assertTrue(self.index(path)["panels_skipped"])
        self.assertTrue(any(e["action"] == "PANELS_SKIPPED" for e in events))
        self.assertNotIn(str(path.parent), json.dumps(self.index(path)))

    def test_full_selection_preserves_both_panels_natural_order_and_chrM(self):
        sequences = {name: HIT for name in reversed(["chr%d" % n for n in range(1, 23)] + ["chrX", "chrY", "chrM"])}
        path = self.small(sequences, dpi=12, formats=["png"])
        runner, _ = self.run_pipeline(path)
        index = self.index(path)
        self.assertEqual(len(index["figures"]), 27)
        self.assertEqual([r["chromosome"] for r in index["figures"][:25]], list(plots.NUCLEAR_CHROMOSOMES) + ["chrM"])
        self.assertEqual([r["columns"] for r in index["figures"][-2:]], [2, 3])
        for item in index["figures"][-2:]:
            with Image.open(resolve_location(item["location"], path.parent)) as image:
                self.assertEqual(image.size, render.dimensions(12, item["columns"]))
        chromosomes, bands, tables, _ = figures.plan(self.context(runner, path), rc.load_config(path))
        h = plots.read_histograms(tables["sites"], chromosomes, 20)
        for columns in (2, 3):
            f = plots.create_combined_chromosome_figure(chromosomes, bands, h, 20, 12, columns)
            try:
                texts = [t for ax in f.axes for t in ax.texts if t.get_gid() == "chromosome_summary"]
                self.assertEqual(len(texts), 24)
                self.assertEqual({t.get_fontsize() for t in texts}, {13 if columns == 3 else 15})
                self.assertNotIn("chrM", [ax.get_title(loc="left") for ax in f.axes])
            finally:
                f.clear()
        # A panel is drawn from saved bins, independently of other image units.
        panel = next(r for r in index["figures"] if r["columns"] == 2)
        resolve_location(panel["location"], path.parent).write_bytes(b"damaged")
        with patch.object(scan, "scan_chromosome", side_effect=AssertionError("no scan")), \
             patch.object(plots, "read_histograms", side_effect=AssertionError("no recount")), \
             patch.object(render, "render_image", wraps=render.render_image) as draw:
            self.run_pipeline(path)
        self.assertEqual([c.kwargs["columns"] for c in draw.call_args_list], [2])

    def test_assembly_titles_validation_and_default_DPI_settings(self):
        for assembly, label in (("GRCh38", "GRCh38 / hg38"), ("synthetic-private", "synthetic-private")):
            path = self.small({"chr1": HIT}, assembly=assembly, dpi=31, formats=["jpg"])
            original, titles = plots.create_chromosome_figure, []
            def observed(*args, **kwargs):
                f = original(*args, **kwargs)
                titles.append(f._suptitle.get_text())
                return f
            with patch.object(plots, "create_chromosome_figure", observed):
                runner, _ = self.run_pipeline(path)
            self.assertIn(label, titles[0])
            index = self.index(path)
            self.assertEqual((index["dpi"], index["formats"]), (31, ["jpg"]))
            with Image.open(resolve_location(index["figures"][0]["location"], path.parent)) as image:
                self.assertEqual(image.format, "JPEG")
                self.assertEqual(image.size, render.dimensions(31))
            config = rc.load_config(path)
            self.assertNotIn("cenp_b_dpi", config["outputs"])

    def test_dpi_formats_and_bin_changes_never_rescan_S09(self):
        path = self.small({"chr1": HIT + "NNN" + HIT}, formats=["png"])
        self.run_pipeline(path)
        original_read = plots.read_histograms
        self.change(path, lambda c: c["outputs"].update(formats=["jpg"]))
        with patch.object(scan, "scan_chromosome", side_effect=AssertionError("no scan")), \
             patch.object(plots, "read_histograms", side_effect=AssertionError("no recount")), \
             patch.object(render, "render_image", side_effect=AssertionError("reuse master")):
            self.run_pipeline(path)
        self.assertEqual({r["format"] for r in self.index(path)["figures"]}, {"jpg"})
        self.change(path, lambda c: c["outputs"].update(dpi=30))
        with patch.object(scan, "scan_chromosome", side_effect=AssertionError("no scan")), \
             patch.object(plots, "read_histograms", side_effect=AssertionError("no recount")), \
             patch.object(render, "render_image", wraps=render.render_image) as draw:
            self.run_pipeline(path)
        self.assertEqual(draw.call_count, 1)
        self.change(path, lambda c: c["analysis"].update(bin_size_bp=10))
        with patch.object(scan, "scan_chromosome", side_effect=AssertionError("no scan")), \
             patch.object(plots, "read_histograms", wraps=original_read) as count:
            self.run_pipeline(path)
        self.assertEqual(count.call_count, 1)

    def test_targeted_missing_image_repair_and_partial_save_recovery(self):
        path = self.small({"chr1": HIT, "chr2": HIT}, formats=["png"])
        original = Context.unit
        def stop(context, name, *args, **kwargs):
            if context.stage.id == "S10" and name == "figure-chr02":
                raise KeyboardInterrupt
            return original(context, name, *args, **kwargs)
        with patch.object(Context, "unit", stop):
            self.run_pipeline(path, code=130)
        self.assertFalse((path.parent / "output/cenp_b_figures.json").exists())
        with patch.object(scan, "scan_chromosome", side_effect=AssertionError("no scan")), \
             patch.object(render, "render_image", wraps=render.render_image) as draw:
            self.run_pipeline(path)
        self.assertEqual([c.kwargs["chromosome"] for c in draw.call_args_list], ["chr02"])
        item = self.index(path)["figures"][0]
        resolve_location(item["location"], path.parent).write_bytes(b"damaged")
        def fail(*args, **kwargs):
            args[6].write_bytes(b"partial image")
            raise RuntimeError("synthetic save failure")
        with patch.object(render, "render_image", side_effect=fail):
            runner, _ = self.run_pipeline(path, code=1)
        self.assertEqual(runner.state["stages"]["S10"]["state"], "failed")
        with patch.object(render, "render_image", wraps=render.render_image) as draw:
            self.run_pipeline(path)
        self.assertEqual([c.kwargs["chromosome"] for c in draw.call_args_list], ["chr01"])

    def test_shared_histograms_images_and_private_outputs_identical(self):
        def demo(cache="default_only"):
            _, path = create_demo(self.workspace)
            config = rc.load_config(path)
            config["outputs"].update(dpi=24, d3u_tables=False, statistics=False, circos=False)
            config["cache"]["mode"] = cache
            atomic_json(path, config)
            return path
        with patch.object(figures, "DEFAULT_DPI", 24):
            first = demo()
            runner, _ = self.run_pipeline(first)
            self.assertEqual(runner.state["stages"]["S10"]["storage"], "cache")
            expected = self.pictures(first)
            second = demo()
            with patch.object(plots, "read_histograms", side_effect=AssertionError("reuse")), \
                 patch.object(render, "render_image", side_effect=AssertionError("reuse")):
                self.run_pipeline(first)
                self.run_pipeline(second)
            self.assertEqual(self.pictures(second), expected)
            private = demo("off")
            self.run_pipeline(private)
            self.assertEqual(self.pictures(private), expected)
        self.assertFalse(figures.share_images(rc.load_config(first), first.parent))

    def test_histogram_validation_rejects_bad_counts_and_density(self):
        c = {"chr01": plots.Chromosome("chr01", 27, 3, (1, 27))}
        path = self.workspace / "histograms.json"
        data = {"chr01": {"edges": [0, 20, 27], "counts": [1, 2], "density_per_mb": [50000., 2 * 1_000_000 / 7]}}
        atomic_json(path, data)
        self.assertTrue(figures.valid_histograms(path, c, 20))
        data["chr01"]["counts"] = [0, 3]
        atomic_json(path, data)
        self.assertFalse(figures.valid_histograms(path, c, 20))

    def test_progress_order_and_no_invented_render_percentage(self):
        from recombination.cli.d3u_progress import D3UConsole
        path = self.small({"chrM": "N" * 20}, formats=["png"])
        (path.parent / "input/bands.tsv").write_text("chrM\t0\t20\tq1\tgneg\n")
        _, events = self.run_pipeline(path)
        event = next(e for e in events if e["stage_id"] == "S10" and e.get("reason") == "Rendering and saving CENP-B image")
        with redirect_stdout(io.StringIO()) as output:
            D3UConsole().render(event)
        lines = output.getvalue().splitlines()
        self.assertIn("Completed CENP-B image tasks", lines[0])
        self.assertIn("Rendering and saving", lines[1])
        self.assertNotIn("%", lines[1])
        final = next(e for e in events if e["stage_id"] == "S10" and e["action"] == "D3U_END")
        self.assertEqual(final["d3u_batch"]["done"], final["d3u_batch"]["total"])

    def test_large_expected_raster_limit_is_scoped_and_dimensions_checked(self):
        previous = Image.MAX_IMAGE_PIXELS
        with render.raster_limit((15600, 24000)):
            self.assertGreaterEqual(Image.MAX_IMAGE_PIXELS, 374400000)
        self.assertEqual(Image.MAX_IMAGE_PIXELS, previous)
        path = self.workspace / "wrong.png"
        with Image.new("RGB", (5, 5)) as image:
            image.save(path, dpi=(24, 24))
        self.assertFalse(render.valid_image(path, "PNG", 24, (10, 10)))
        self.assertEqual(Image.MAX_IMAGE_PIXELS, previous)

    def test_histogram_assembly_mismatch_is_rejected(self):
        path = self.small({"chr1": HIT})
        runner, _ = self.run_pipeline(path)
        chromosomes, _, tables, _ = figures.plan(self.context(runner, path), rc.load_config(path))
        mismatch = self.workspace / "mismatch.csv"
        mismatch.write_text(tables["sites"].read_text().replace(",hs1,", ",hg38,"))
        with self.assertRaisesRegex(ValueError, "assemblies differ"):
            plots.read_histograms(mismatch, chromosomes, 20, assembly="hs1")

    def test_failed_save_clears_figure_and_disabled_branch_keeps_files(self):
        path = self.small({"chr1": HIT}, formats=["png"])
        runner, _ = self.run_pipeline(path)
        chromosomes, bands, tables, assembly = figures.plan(self.context(runner, path), rc.load_config(path))
        hist = plots.read_histograms(tables["sites"], chromosomes, 20)
        from matplotlib.figure import Figure
        original, made = plots.create_chromosome_figure, []
        def capture(*args, **kwargs):
            figure = original(*args, **kwargs)
            made.append(figure)
            return figure
        with patch.object(plots, "create_chromosome_figure", capture), \
             patch.object(Figure, "savefig", side_effect=RuntimeError("synthetic save failure")):
            with self.assertRaises(RuntimeError):
                render.render_image(chromosomes, bands, hist, 20, 24, assembly,
                                    self.workspace / "failed.png", chromosome="chr01")
        self.assertEqual(made[0].axes, [])
        image = resolve_location(self.index(path)["figures"][0]["location"], path.parent)
        self.change(path, lambda c: (c["optional_analyses"].update(cenp_b=False), c["outputs"].update(d3u_tables=True)))
        with patch.object(render, "render_image", side_effect=AssertionError("disabled")), \
             patch.object(scan, "scan_chromosome", side_effect=AssertionError("disabled")):
            runner, _ = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S10"]["state"], "disabled")
        self.assertFalse((path.parent / "output/cenp_b_figures.json").exists())
        self.assertTrue(image.is_file())


if __name__ == "__main__":
    unittest.main()
