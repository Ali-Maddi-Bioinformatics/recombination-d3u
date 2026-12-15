"""Headless Circos rendering with the preserved legacy visual settings."""

import hashlib
import math
from contextlib import contextmanager
from pathlib import Path

import numpy as np

STYLE_KEYS = ("font.family", "font.serif", "font.sans-serif", "font.style", "font.weight", "font.size",
              "mathtext.fontset", "mathtext.default", "text.usetex", "text.antialiased",
              "patch.antialiased", "path.simplify", "path.simplify_threshold", "agg.path.chunksize")


def plotting():
    import matplotlib
    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt
    return plt


def default_style():
    import matplotlib
    return {key: matplotlib.rcParamsDefault[key] for key in STYLE_KEYS if key in matplotlib.rcParamsDefault}


def environment():
    import matplotlib
    import PIL
    import pycirclize
    import pandas as pd
    from matplotlib import ft2font
    from matplotlib import font_manager
    from pycirclize import config
    fonts = []
    with matplotlib.rc_context(rc=default_style()):
        for family in ("sans-serif", "serif", "monospace"):
            path = Path(font_manager.findfont(font_manager.FontProperties(family=[family])))
            fonts.append({"family": family, "name": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
    return {"matplotlib": matplotlib.__version__, "pycirclize": pycirclize.__version__,
            "pillow": PIL.__version__, "numpy": np.__version__, "pandas": pd.__version__,
            "freetype": ft2font.__freetype_version__, "backend": "Agg",
            "fonts": fonts, "rc": default_style(), "cytoband_colors": dict(config.CYTOBAND_COLORMAP)}


@contextmanager
def render_scope():
    plt = plotting()
    # Isolate output from previously modified pyplot styles and interactive state.
    defaults = {key: value for key, value in __import__("matplotlib").rcParamsDefault.items()
                if key not in ("backend", "interactive")}
    with plt.rc_context(rc=defaults):
        with plt.ioff():
            previous = set(plt.get_fignums())
            try:
                yield plt
            finally:
                # Also cover plotfig() raising before it returns the new figure.
                for number in set(plt.get_fignums()) - previous:
                    plt.close(number)


def plot_points(frame, chromosome, length):
    """Display-only conversion of inclusive S06 bounds to zero-based edges."""
    from recombination.legacy.statistics_analysis import standardize_chromosome_name
    selected = frame[frame["Chromosome_Name"] == standardize_chromosome_name(chromosome)].sort_values("Bin_Index")
    start = selected["Bin_Start"].to_numpy(dtype=float) - 1
    width = selected["Bin_Length"].to_numpy(dtype=float)
    end = selected["Bin_End"].to_numpy(dtype=float)
    density = selected["D3U_Density_Per_Mb"].to_numpy(dtype=float)
    if (len(selected) == 0 or np.any(start < 0) or np.any(end > length)
            or not np.array_equal(start + width, end) or np.any(width <= 0)
            or not np.isfinite(density).all() or np.any(density < 0)):
        raise ValueError("Circos bin bounds or density disagree with prepared chromosome data.")
    return start, width, density


def chromosome_label(name):
    # Preserve the old labels, including numeric Chr1 vs special chrX/chrY.
    import re
    match = re.fullmatch(r"chr0*([0-9]+)", name)
    return "Chr%d" % int(match.group(1)) if match else name


@contextmanager
def matching_cytobands(source, sectors, directory):
    """Normalize only display names; UCSC coordinate/stain values stay unchanged."""
    import csv
    import tempfile
    from recombination.legacy.statistics_analysis import standardize_chromosome_name
    path = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", newline="", encoding="utf-8", suffix=".tsv", dir=directory, delete=False) as target:
            path = Path(target.name)
            writer = csv.writer(target, delimiter="\t", lineterminator="\n")
            with Path(source).open(newline="", encoding="utf-8-sig") as handle:
                for row in csv.reader(handle, delimiter="\t"):
                    if not row:
                        continue
                    name = standardize_chromosome_name(row[0])
                    if name in sectors:
                        writer.writerow([name] + row[1:])
        yield path
    finally:
        if path is not None:
            path.unlink(missing_ok=True)


def render_individual(frame, sectors, cytobands, signal, destination, dpi, progress=None):
    from pycirclize import Circos
    vmax = float(frame["D3U_Density_Per_Mb"].max()) + 2
    figure = None
    with render_scope() as plt:
        try:
            circos = Circos(sectors, space=2)
            circos.text(signal + "\nD3U Density", deg=360, r=0, size=15)
            with matching_cytobands(cytobands, sectors, Path(destination).parent) as display_bands:
                circos.add_cytoband_tracks((97, 100), display_bands, track_name="cytoband")
            for number, sector in enumerate(circos.sectors, 1):
                sector.axis(lw=.8, ec="none", fc="none")
                sector.text(chromosome_label(sector.name), r=120, size=10)
                sector.get_track("cytoband").xticks_by_interval(40_000_000, label_size=8,
                    label_orientation="vertical", label_formatter=lambda value: "%0.f Mb" % (value / 1_000_000))
                track = sector.add_track((64, 94), r_pad_ratio=.05)
                track.axis(lw=.6)
                x, width, y = plot_points(frame, sector.name, sectors[sector.name])
                track.bar(x, y, vmax=vmax, width=width, align="edge", color="red")
                # Colony grouping/density calculation remains in legacy/circos_plot.py.
                # track1 = sector.add_track((74, 94), r_pad_ratio=.05)
                # track1.bar(colony_x, colony_y, vmax=colony_vmax + 2, width=bin_size, color="green")
                # track3.bar(colony_x, colony_y, width=bin_size, color="green")
                # track4.bar(x, log2_enrichment, width=bin_size, color="green")
                if progress:
                    progress("Prepared Circos sectors", number, len(sectors), "chromosomes")
            if progress:
                progress("Rendering and saving Circos image", force=True)
            figure = circos.plotfig(dpi=dpi)
            figure.savefig(destination, dpi=dpi, bbox_inches="tight", pad_inches=.05, facecolor="white")
        finally:
            if figure is not None:
                plt.close(figure)


def render_panel(images, title, destination, dpi, progress=None):
    from PIL import Image
    figure = None
    with render_scope() as plt:
        try:
            figure, axes = plt.subplots(3, 2, figsize=(8.27, 11.69), dpi=dpi)
            axes = axes.ravel()
            for ax in axes:
                ax.axis("off")
            for number, (ax, path) in enumerate(zip(axes, images), 1):
                with Image.open(path) as source:
                    image = source.convert("RGB")
                try:
                    # Bound retained panel images to their display resolution.
                    image.thumbnail((math.ceil(8.27 * dpi / 2), math.ceil(11.69 * dpi / 3)), Image.Resampling.LANCZOS)
                    ax.imshow(np.asarray(image))
                finally:
                    image.close()
                if progress:
                    progress("Placed Circos panel images", number, len(images), "figures")
            figure.suptitle(title, fontsize=13, y=.99)
            figure.subplots_adjust(left=.01, right=.99, top=.95, bottom=.08, wspace=.02, hspace=.08)
            legend = figure.add_axes([.18, .018, .64, .045])
            legend.set_xticks([])
            legend.set_yticks([])
            legend.set_xlim(0, 1)
            legend.set_ylim(0, 1)
            for spine in legend.spines.values():
                spine.set_visible(True)
                spine.set_edgecolor("0.45")
                spine.set_linewidth(.6)
            legend.plot([.08, .23], [.5, .5], color="red", linewidth=3., solid_capstyle="round", transform=legend.transAxes)
            legend.text(.27, .5, "D3U Density", transform=legend.transAxes, va="center", ha="left", fontsize=9)
            # legend.plot([.55, .70], [.5, .5], color="green", linewidth=3.)
            # legend.text(.74, .5, "Colony Density")
            if progress:
                progress("Rendering and saving six-cell Circos panel", force=True)
            figure.savefig(destination, dpi=dpi, facecolor="white")
        finally:
            if figure is not None:
                plt.close(figure)


def export_jpg(source, destination, dpi):
    from PIL import Image
    with Image.open(source) as handle:
        image = handle.convert("RGB")
    try:
        image.save(destination, format="JPEG", quality=100, subsampling=0, dpi=(dpi, dpi))
    finally:
        image.close()


def valid_image(path, format, dpi):
    from PIL import Image
    try:
        with Image.open(path) as image:
            if image.format != format or min(image.size) <= 0:
                return False
            resolution = image.info.get("dpi", (0, 0))
            if any(abs(value - dpi) > .05 for value in resolution):
                return False
            image.load()
        return True
    except (OSError, ValueError, SyntaxError):
        return False
