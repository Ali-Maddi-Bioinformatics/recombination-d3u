"""S08 small-fixture rendering, numeric alignment, cache and recovery checks."""

import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from PIL import Image

from recombination.analysis import d3u_circos as plots, circos_render as render, d3u_bins as bins, d3u_pipeline as d3u
from recombination.core.pipeline_runner import Runner, Context, StageError, atomic_json
from tests.pipeline_scope import stages_through_s08 as reference_stages_for
from recombination.core.artifact_refs import resolve_location
from recombination.config import run_config as rc
from recombination.reference.reference_demo import create_demo
from tests import test_d3u_bins as fixtures


class RenderingTests(unittest.TestCase):
    def test_exact_s06_heights_edges_final_width_and_zero_bins(self):
        frame = bins.base_table([{"chromosome": "chr1", "length": 27}], 10)
        frame["D3U_Count"] = [1, 0, 2]
        frame["D3U_Density_Per_Mb"] = frame["D3U_Count"] * (1_000_000 / frame["Bin_Length"])
        x, width, density = render.plot_points(frame, "chr1", 27)
        np.testing.assert_array_equal(x, [0, 10, 20])
        np.testing.assert_array_equal(width, [10, 10, 7])
        np.testing.assert_array_equal(x + width, frame["Bin_End"])
        np.testing.assert_array_equal(density, frame["D3U_Density_Per_Mb"])
        self.assertEqual(density[1], 0)
        with self.assertRaises(ValueError):
            render.plot_points(frame, "chr1", 26)

    def test_cytoband_names_normalized_without_coordinate_changes(self):
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
            folder = Path(temporary)
            source = folder / "bands.tsv"
            text = "chr1\t0\t10\tp1\tacen\nchrX\t0\t5\tp1\tgneg\nchrM\t0\t2\tp1\tgneg\n"
            source.write_text(text)
            with render.matching_cytobands(source, {"chr01": 10, "chrX": 5}, folder) as display:
                self.assertEqual(display.read_text(), text.replace("chr1\t", "chr01\t").split("chrM")[0])
            self.assertFalse(display.exists())
            self.assertEqual(source.read_text(), text)

    def test_actual_renderer_legacy_style_bounds_and_cleanup(self):
        from pycirclize.track import Track
        from pycirclize import Circos
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
            folder = Path(temporary)
            source = folder / "bands.tsv"
            source.write_text("chr1\t0\t10\tp1\tgneg\nchr1\t10\t15\tp2\tacen\nchr1\t15\t27\tq1\tgpos50\n")
            frame = bins.base_table([{"chromosome": "chr1", "length": 27}], 10)
            frame["D3U_Density_Per_Mb"] = [1., 0., 3.]
            target = folder / "tiny.png"
            original = Track.bar
            captured = []
            def capture(track, x, height, **kwargs):
                captured.append((x, height, kwargs))
                return original(track, x, height, **kwargs)
            plt = render.plotting()
            previous = plt.get_fignums()
            with patch.object(Track, "bar", capture), patch.object(plt, "show", side_effect=AssertionError("headless")):
                render.render_individual(frame, {"chr01": 27}, source, "(AT)3-(TA)3", target, 72)
            self.assertEqual(plt.get_fignums(), previous)
            self.assertTrue(render.valid_image(target, "PNG", 72))
            self.assertEqual(captured[0][2]["color"], "red")
            self.assertEqual(captured[0][2]["vmax"], 5.)
            self.assertEqual(captured[0][2]["align"], "edge")
            np.testing.assert_array_equal(captured[0][2]["width"], [10, 10, 7])
            def fail_plot(circos, **kwargs):
                plt.figure()
                raise StageError("Synthetic render failure")
            with patch.object(Circos, "plotfig", fail_plot), self.assertRaises(StageError):
                render.render_individual(frame, {"chr01": 27}, source, "(AT)3-(TA)3", target, 72)
            self.assertEqual(plt.get_fignums(), previous)

    def test_title_and_cache_policy_defaults(self):
        config, _ = rc.new_template("workspace")
        self.assertEqual(plots.title(config), "Homo sapiens (T2T-CHM13v2.0 / hs1) - D3U Density")
        config["reference"]["assembly"] = "hg38"
        self.assertIn("GRCh38 / hg38", plots.title(config))
        self.assertNotIn("hs1", plots.title(config))
        with patch.object(bins, "shared_policy", return_value={"profile": "test"}), patch(
                "recombination.reference.cache_policy.standard_asset", return_value={"profile": "test"}):
            self.assertTrue(plots.share_images(config, Path("workspace")))
            config["outputs"]["dpi"] = 72
            self.assertFalse(plots.share_images(config, Path("workspace")))

    def test_image_key_tracks_dpi_and_renderer_but_not_formats_or_statistics(self):
        config, _ = rc.new_template("workspace")
        with patch.object(plots, "identity", return_value="source-hash"):
            recipe = lambda: plots.image_recipe(None, config, "(AT)3-(TA)3", Path("bins.csv"), {"chr01": 27}, Path("bands.tsv"))
            before = recipe()
            config["analysis"].update(alpha=.01, local_radius_bins=1)
            config["outputs"]["formats"] = ["png"]
            self.assertEqual(recipe(), before)
            config["outputs"]["dpi"] = 72
            self.assertNotEqual(recipe(), before)
            environment = render.environment()
            environment["freetype"] = "different-font-renderer"
            normal = recipe()
            with patch.object(render, "environment", return_value=environment):
                self.assertNotEqual(recipe(), normal)

    def test_subset_panel_has_six_cells_with_unused_cells_empty(self):
        from matplotlib.figure import Figure
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as temporary:
            folder = Path(temporary)
            source = folder / "sample.png"
            Image.new("RGB", (40, 40), "red").save(source, dpi=(72, 72))
            original, captured = Figure.savefig, []
            def capture(figure, *args, **kwargs):
                captured.append(([bool(ax.images) for ax in figure.axes[:6]], figure._suptitle.get_text(), figure.axes[6].lines[0].get_color()))
                return original(figure, *args, **kwargs)
            with patch.object(Figure, "savefig", capture):
                render.render_panel([source], "Subset title", folder / "panel.png", 72)
            self.assertEqual(captured, [([True, False, False, False, False, False], "Subset title", "red")])


class CircosTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(dir=Path(__file__).parent)
        self.addCleanup(temporary.cleanup)
        self.workspace = Path(temporary.name).resolve()

    def small(self, **kwargs):
        helper = fixtures.BinTests()
        helper.workspace = self.workspace
        path = helper.small(**kwargs)
        self.change(path, lambda c: c["outputs"].update(dpi=72))
        return path

    def demo(self):
        _, path = create_demo(self.workspace)
        self.change(path, lambda c: c["outputs"].update(dpi=72))
        return path

    def change(self, path, callback):
        config = rc.load_config(path)
        callback(config)
        atomic_json(path, config)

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
        return json.loads((path.parent / "output/circos_figures.json").read_text())

    def pictures(self, path):
        return {(item["family"], item["signal"], item["format"]): resolve_location(item["location"], path.parent)
                for item in self.index(path)["figures"]}

    def test_six_individuals_panel_formats_dpi_and_natural_selection(self):
        path = self.demo()
        runner, events = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S08"]["state"], "completed")
        figures = self.pictures(path)
        self.assertEqual(len(figures), 14)
        for (_, _, format), image in figures.items():
            self.assertTrue(render.valid_image(image, "PNG" if format == "png" else "JPEG", 72))
        with Image.open(figures[("panel", None, "png")]) as panel:
            self.assertEqual(panel.size, (int(8.27 * 72), int(11.69 * 72)))
        self.assertNotIn("chrM", self.index(path)["chromosomes"])
        final = next(e for e in events if e["stage_id"] == "S08" and e["action"] == "D3U_END")
        self.assertEqual(final["batch_status"], "completed")
        self.assertEqual(final["d3u_batch"]["done"], final["d3u_batch"]["total"])

    def test_subset_and_jpg_only_internal_png_not_exported(self):
        path = self.small(motifs=["(AT)3"])
        self.change(path, lambda c: c["outputs"].update(formats=["jpg"]))
        self.run_pipeline(path)
        figures = self.pictures(path)
        self.assertEqual(len(figures), 2)
        self.assertTrue(all(key[2] == "jpg" for key in figures))
        self.assertTrue(list((path.parent / "output/pipeline/S08").rglob("*.png")))
        expected = ["(AT)3-(TA)3"]
        self.assertEqual(self.index(path)["signals"], expected)
        audits = list((path.parent / "output/pipeline/S08").rglob("panel.json"))
        self.assertEqual(json.loads(audits[0].read_text())["layout"], [3, 2])

    def test_shared_private_parity_and_cross_run_reuse(self):
        # Exercise normal shared policy at low image resolution in a temporary
        # workspace; production's default-DPI requirement is tested separately.
        with patch.object(plots, "DEFAULT_DPI", 72):
            first = self.demo()
            self.run_pipeline(first)
            expected = {key: p.read_bytes() for key, p in self.pictures(first).items()}
            second = self.demo()
            with patch.object(render, "render_individual", side_effect=AssertionError("reuse")), patch.object(
                    render, "render_panel", side_effect=AssertionError("reuse panel")):
                runner, _ = self.run_pipeline(second)
                self.run_pipeline(first)
            self.assertEqual(runner.state["stages"]["S08"]["storage"], "cache")
            self.assertEqual({key: p.read_bytes() for key, p in self.pictures(second).items()}, expected)
            third = self.demo()
            self.change(third, lambda c: c["cache"].update(mode="off"))
            self.run_pipeline(third)
            self.assertEqual({key: p.read_bytes() for key, p in self.pictures(third).items()}, expected)

    def test_format_only_change_reuses_masters_and_does_not_repeat_science(self):
        path = self.small(motifs=["(AT)3"])
        self.change(path, lambda c: c["outputs"].update(formats=["png"]))
        self.run_pipeline(path)
        self.change(path, lambda c: c["outputs"].update(formats=["png", "jpg"]))
        with patch.object(render, "render_individual", side_effect=AssertionError("reuse master")), patch.object(
                render, "render_panel", side_effect=AssertionError("reuse panel")), patch.object(
                bins, "count_pair", side_effect=AssertionError("no counts")), patch.object(
                d3u, "scan_sequence", side_effect=AssertionError("no scan")):
            self.run_pipeline(path)
        self.assertEqual(len(self.pictures(path)), 4)

    def test_dpi_only_rebuilds_figures_and_s07_settings_do_not(self):
        path = self.small(motifs=["(AT)3"])
        self.run_pipeline(path)
        self.change(path, lambda c: c["analysis"].update(alpha=.01, local_radius_bins=1))
        with patch.object(render, "render_individual", side_effect=AssertionError("no render for statistics")), patch.object(
                render, "render_panel", side_effect=AssertionError("no panel for statistics")):
            self.run_pipeline(path)
        self.change(path, lambda c: c["outputs"].update(dpi=90))
        with patch.object(bins, "count_pair", side_effect=AssertionError("no counts")), patch.object(
                render, "render_individual", wraps=render.render_individual) as renderer:
            self.run_pipeline(path)
        self.assertEqual(renderer.call_count, 1)
        self.assertTrue(all(render.valid_image(p, "PNG" if key[2] == "png" else "JPEG", 90)
                            for key, p in self.pictures(path).items()))

    def test_panel_repair_and_corrupt_individual_target_only_required_work(self):
        path = self.small()
        self.run_pipeline(path)
        self.pictures(path)[("panel", None, "png")].unlink()
        with patch.object(render, "render_individual", side_effect=AssertionError("no individual redraw")), patch.object(
                render, "render_panel", wraps=render.render_panel) as panel:
            self.run_pipeline(path)
        self.assertEqual(panel.call_count, 1)
        target = next(p for key, p in self.pictures(path).items() if key[0] == "individual" and key[2] == "png")
        target.write_bytes(b"corrupt")
        with patch.object(render, "render_individual", wraps=render.render_individual) as renderer:
            self.run_pipeline(path)
        self.assertEqual(renderer.call_count, 1)

    def test_interruption_after_individual_and_during_panel_preserves_images(self):
        for panel_stop in (False, True):
            with self.subTest(panel_stop=panel_stop):
                path = self.small()
                original = Context.unit
                seen = []
                def stop(context, name, *args, **kwargs):
                    if context.stage.id == "S08" and name.startswith("figure-"):
                        seen.append(name)
                        if len(seen) == 2 and not panel_stop:
                            raise KeyboardInterrupt
                    return original(context, name, *args, **kwargs)
                interrupted = (patch.object(render, "render_panel", side_effect=KeyboardInterrupt) if panel_stop
                               else patch.object(Context, "unit", stop))
                with interrupted:
                    _, events = self.run_pipeline(path, code=130)
                self.assertFalse((path.parent / "output/circos_figures.json").exists())
                final = next(e for e in events if e["stage_id"] == "S08" and e["action"] == "D3U_END")
                self.assertEqual(final["batch_status"], "interrupted")
                with patch.object(render, "render_individual", wraps=render.render_individual) as renderer:
                    self.run_pipeline(path)
                self.assertEqual(renderer.call_count, 0 if panel_stop else 1)

    def test_zero_density_and_no_nuclear_chromosomes(self):
        path = self.small(sequences={"chr1": "NNNNNNNNNNN"}, motifs=["(AT)3"])
        self.run_pipeline(path)
        self.assertEqual(len(self.pictures(path)), 4)
        audit = next((path.parent / "output/pipeline/S08").rglob("figure.json"))
        self.assertEqual(json.loads(audit.read_text())["vmax"], 2.)
        path = self.small(sequences={"chrM": "ATATAT"}, motifs=["(AT)3"])
        (path.parent / "input/bands.tsv").write_text("chr1\t0\t1\tp1\tacen\n")
        with patch.object(render, "render_individual", side_effect=AssertionError("no nuclear plots")):
            runner, events = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S08"]["state"], "completed")
        self.assertTrue(self.index(path)["no_figures"])
        self.assertEqual(self.index(path)["figures"], [])
        self.assertTrue(any(e["action"] == "NO_FIGURES" for e in events))

    def test_partial_individual_write_is_not_published_and_resume_reuses_previous(self):
        path = self.small()
        original, calls = render.render_individual, []
        def partial(frame, sectors, bands, signal, destination, dpi, progress=None):
            calls.append(signal)
            if len(calls) == 2:
                destination.write_bytes(b"partial png")
                raise KeyboardInterrupt
            return original(frame, sectors, bands, signal, destination, dpi, progress)
        with patch.object(render, "render_individual", side_effect=partial):
            self.run_pipeline(path, code=130)
        self.assertFalse((path.parent / "output/circos_figures.json").exists())
        self.assertEqual(len(list((path.parent / "output/pipeline/S08").glob("*/units/figure-*/complete.json"))), 1)
        with patch.object(render, "render_individual", wraps=original) as renderer:
            self.run_pipeline(path)
        self.assertEqual(renderer.call_count, 1)

    def test_no_dependency_on_statistics_and_disable_removes_only_index(self):
        path = self.small(motifs=["(AT)3"])
        self.change(path, lambda c: c["outputs"].update(statistics=False))
        runner, _ = self.run_pipeline(path)
        self.assertEqual(runner.state["stages"]["S07"]["state"], "disabled")
        self.assertEqual(runner.state["stages"]["S08"]["state"], "completed")
        self.change(path, lambda c: c["outputs"].update(circos=False))
        self.run_pipeline(path)
        self.assertFalse((path.parent / "output/circos_figures.json").exists())
        self.assertTrue(list((path.parent / "output/pipeline/S08").rglob("*.png")))


class ConsoleTests(unittest.TestCase):
    def test_figure_progress_above_details_and_panel_has_no_invented_percentage(self):
        from recombination.cli.d3u_progress import D3UConsole
        event = {"stage_id": "S08", "d3u_batch": {"phase": "figures", "done": 1, "total": 6,
                 "current": "(AT)3-(TA)3", "sub_done": 1, "sub_total": 24,
                 "activity": "sectors", "detail": "Prepared Circos sectors"}}
        with redirect_stdout(io.StringIO()) as output:
            D3UConsole().render(event)
        self.assertIn("Completed Circos figures", output.getvalue().splitlines()[0])
        self.assertIn("Prepared sectors", output.getvalue().splitlines()[1])
        event["d3u_batch"].update(phase="figure_panel", task_status="running")
        with redirect_stdout(io.StringIO()) as output:
            D3UConsole().render(event)
        self.assertNotIn("%", output.getvalue())

    def test_completed_sectors_become_activity_text_below_overall_bar(self):
        from recombination.cli.d3u_progress import D3UConsole
        event = {"stage_id": "S08", "d3u_batch": {"phase": "figures", "done": 3, "total": 6,
                 "current": "(CG)3-(GC)3", "sub_done": 24, "sub_total": 24,
                 "activity": "rendering", "detail": "Rendering and saving Circos image"}}
        with redirect_stdout(io.StringIO()) as output:
            D3UConsole().render(event)
        rows = output.getvalue().splitlines()
        self.assertIn("Completed Circos figures", rows[0])
        self.assertIn("3 / 6", rows[0])
        self.assertIn("Rendering and saving", rows[1])
        self.assertNotIn("%", rows[1])
        self.assertNotIn("24 / 24", rows[1])

    def test_rendering_transition_refreshes_immediately_without_snapshot_flood(self):
        from recombination.cli.d3u_progress import D3UConsole
        event = {"stage_id": "S08", "action": "PROGRESS", "d3u_batch": {
                 "phase": "figures", "activity": "rendering"}}
        console = D3UConsole()
        console.previous = {"d3u_batch": {"phase": "figures", "activity": "sectors"}}
        console.last = 10
        with patch("recombination.cli.d3u_progress.time.monotonic", return_value=10.01), patch.object(console, "render") as draw:
            self.assertTrue(console.show(event))
            draw.assert_called_once()
            console.show(event)
            self.assertEqual(draw.call_count, 1)

    def test_observer_switches_to_rendering_when_last_sector_is_prepared(self):
        from recombination.core.circos_progress import CircosProgress
        progress = CircosProgress.__new__(CircosProgress)
        progress.kind, progress.counts, progress.phase = "figure-test", {}, "figures"
        progress.map_total, progress.sub_done = 24, 0
        progress.activity, progress.detail = "checking", ""
        progress.snapshot = lambda: {"activity": progress.activity, "detail": progress.detail}
        progress.observe("PROGRESS", "Prepared Circos sectors", {"completed": 12})
        self.assertEqual(progress.activity, "sectors")
        progress.observe("PROGRESS", "Prepared Circos sectors", {"completed": 24})
        self.assertEqual(progress.activity, "rendering")
        self.assertIn("Rendering and saving", progress.detail)
        progress.observe("PROGRESS", "Checking file integrity: image.png", {})
        self.assertEqual(progress.activity, "validating")
