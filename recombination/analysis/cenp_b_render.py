"""Headless S10 drawing through the original CENP-B figure functions."""

import gc
import hashlib
from contextlib import contextmanager
from pathlib import Path

from recombination.analysis import cenp_b_plots as plots


def environment():
    import matplotlib
    import PIL
    from matplotlib import font_manager, ft2font
    fonts = []
    with matplotlib.rc_context(rc=matplotlib.rcParamsDefault):
        for family in ("sans-serif", "serif", "monospace"):
            path = Path(font_manager.findfont(font_manager.FontProperties(family=[family])))
            fonts.append({"family": family, "name": path.name,
                          "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
    return {"matplotlib": matplotlib.__version__, "pillow": PIL.__version__,
            "freetype": ft2font.__freetype_version__, "fonts": fonts, "style": "matplotlib-defaults"}


def dimensions(dpi, columns=None):
    width, height = (13.5, 5.5) if columns is None else (26, 40 if columns == 2 else 28)
    return int(width * dpi), int(height * dpi)


@contextmanager
def raster_limit(size):
    """Permit only the expected generated raster size, restoring Pillow policy.

    The approved 26x40-inch panel exceeds Pillow's default pixel limit at 600
    DPI. All S10 decoding is confined to validated generated checkpoint images.
    Never disable the limit globally or for arbitrary external images.
    """
    from PIL import Image
    previous = Image.MAX_IMAGE_PIXELS
    try:
        if previous is not None:
            Image.MAX_IMAGE_PIXELS = max(previous, size[0] * size[1])
        yield
    finally:
        Image.MAX_IMAGE_PIXELS = previous


def valid_image(path, format, dpi, size):
    from PIL import Image
    try:
        with raster_limit(size), Image.open(path) as image:
            if image.format != format or image.size != size:
                return False
            if any(abs(v - dpi) > .05 for v in image.info.get("dpi", (0, 0))):
                return False
            image.load()
        return True
    except (OSError, ValueError, SyntaxError, Image.DecompressionBombError):
        return False


def export_jpg(source, destination, dpi, size):
    from PIL import Image
    with raster_limit(size), Image.open(source) as handle:
        if handle.size != size:
            raise ValueError("CENP-B PNG dimensions disagree with the requested figure")
        image = handle.convert("RGB")
    try:
        image.save(destination, format="JPEG", quality=100, subsampling=0, dpi=(dpi, dpi))
    finally:
        image.close()


def render_image(chromosomes, bands, histograms, bin_size, dpi, assembly, destination,
                 *, chromosome=None, columns=None, progress=None):
    import matplotlib
    defaults = {k: v for k, v in matplotlib.rcParamsDefault.items() if k not in {"backend", "interactive"}}
    figure = None
    try:
        with matplotlib.rc_context(rc=defaults):
            if progress:
                progress("Preparing CENP-B figure", force=True)
            if chromosome is not None:
                figure = plots.create_chromosome_figure(chromosomes[chromosome], bands[chromosome],
                    histograms[chromosome], bin_size, dpi, assembly=assembly)
            else:
                figure = plots.create_combined_chromosome_figure(chromosomes, bands, histograms,
                    bin_size, dpi, columns=columns, assembly=assembly)
            if progress:
                progress("Rendering and saving CENP-B image", force=True)
            figure.savefig(destination, format="png", dpi=dpi)
    finally:
        if figure is not None:
            figure.clear()
        del figure
        gc.collect()
