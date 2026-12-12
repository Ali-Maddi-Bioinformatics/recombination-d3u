"""Plot CENP-B site density and aligned chromosome cytobands from saved CSVs.

Normally called by recombination/analysis/cenp_b_analysis.py. To redraw without scanning FASTA:
    python -m recombination.analysis.cenp_b_plots --result-dir <Results_Set_directory>

Dependencies: matplotlib (the same plotting dependency used by Circos).
PNG files are written to CENP_B_Plots beside Circos_Plots. No GUI/display or
network access is needed. One site is assigned to a bin by its Start_Locus;
strands are combined exactly as present in CENP_B_sites.csv. Empty bins are
retained. Density is sites / actual bin length * 1,000,000, including the
last, possibly shorter bin. Default bin size: 1,000,000 bp.
After the individual PNGs, two- and three-column combined PNGs are added if
all 24 nuclear chromosomes are present. chrM is excluded from both overviews.

CSV coordinates are 1-based inclusive. Plot positions measure distance from
the chromosome start: bins and UCSC cytobands use 0-based half-open intervals,
so CSV start positions are shifted by -1 before binning. The red acen region
and both boundary lines use those same continuous plot coordinates.
"""

import argparse
import csv
import os
import tempfile
from dataclasses import dataclass
from pathlib import Path


DEFAULT_BIN_SIZE = 1_000_000
from recombination.core.project_paths import PROJECT_ROOT

DEFAULT_RESULTS = (PROJECT_ROOT / "input" / "Dataset_31" /
                   "Results" / "Results_Set_2026_11_01_23_42_29")
CYTOBAND_COLORS = {
    "gneg": "#ffffff", "gpos25": "#c8c8c8", "gpos50": "#969696",
    "gpos75": "#646464", "gpos100": "#202020", "gvar": "#e3e3e3",
    "stalk": "#9ecfd4", "acen": "#d73027",
}
NUCLEAR_CHROMOSOMES = tuple("chr%02d" % index for index in range(1, 23)) + ("chrX", "chrY")
COMBINED_FILENAME = "CENP_B_all_nuclear_chromosomes.png"
THREE_COLUMN_FILENAME = "CENP_B_all_nuclear_chromosomes_3_columns.png"


@dataclass(frozen=True)
class Chromosome:
    name: str
    length: int
    total_sites: int
    centromere: object  # None or a 1-based inclusive (start, end) pair.


@dataclass(frozen=True)
class Cytoband:
    start: int  # 0-based, inclusive.
    end: int    # 0-based, exclusive.
    name: str
    stain: str


@dataclass
class Histogram:
    edges: list
    counts: list
    density_per_mb: list


def _chromosome_name(name):
    suffix = name.strip()
    if suffix.lower().startswith("chr"):
        suffix = suffix[3:]
    if suffix.isdigit() and 1 <= int(suffix) <= 22:
        return "chr%02d" % int(suffix)
    if suffix.upper() in {"X", "Y", "M", "MT"}:
        return "chr" + ("M" if suffix.upper() == "MT" else suffix.upper())
    raise ValueError("Unrecognized chromosome name: %r" % name)


def _chromosome_key(name):
    suffix = name[3:]
    return int(suffix) if suffix.isdigit() else {"X": 23, "Y": 24, "M": 25}[suffix]


def check_plotting_dependencies():
    try:
        from matplotlib.backends.backend_agg import FigureCanvasAgg  # noqa: F401
    except ImportError as error:
        raise RuntimeError("Plotting requires matplotlib in the Python environment running this script. "
                           "Install matplotlib, or run the analysis with --no-figures.") from error


def read_chromosomes(path, assembly="hs1"):
    result = {}
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        required = {"Chromosome_Name", "Chromosome_Length", "Total_Sites",
                    "Centromere_Start_Locus", "Centromere_End_Locus"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("Missing required columns in CENP-B chromosome summary")
        for row in reader:
            name = _chromosome_name(row["Chromosome_Name"])
            length, count = int(row["Chromosome_Length"]), int(row["Total_Sites"])
            if name in result or length <= 0 or count < 0:
                raise ValueError("Invalid or duplicate chromosome summary: %s" % name)
            if row.get("Assembly", "hs1") != assembly:
                raise ValueError("Assembly differs from the selected reference in chromosome summary: %s" % name)
            if row.get("Coordinate_System", "1-based inclusive") != "1-based inclusive":
                raise ValueError("Expected 1-based inclusive summary coordinates")
            start, end = row["Centromere_Start_Locus"].strip(), row["Centromere_End_Locus"].strip()
            if bool(start) != bool(end):
                raise ValueError("Incomplete centromere bounds for %s" % name)
            centromere = (int(start), int(end)) if start else None
            if centromere is not None and not 1 <= centromere[0] <= centromere[1] <= length:
                raise ValueError("Centromere outside chromosome: %s" % name)
            result[name] = Chromosome(name, length, count, centromere)
    if not result:
        raise ValueError("Empty CENP-B chromosome summary")
    return result


def read_cytobands(path, chromosomes):
    result = {name: [] for name in chromosomes}
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        for line_number, row in enumerate(csv.reader(handle, delimiter="\t"), 1):
            if not row or not row[0].strip() or row[0].startswith("#"):
                continue
            if row[0].lower() in {"chrom", "chromosome", "chromosome_name"}:
                continue
            if len(row) != 5:
                raise ValueError("Expected five cytoband columns at line %d" % line_number)
            name = _chromosome_name(row[0])
            if name not in chromosomes:
                continue  # A subset analysis still uses the complete cytoband file.
            start, end, stain = int(row[1]), int(row[2]), row[4].strip().lower()
            if not 0 <= start < end <= chromosomes[name].length or stain not in CYTOBAND_COLORS:
                raise ValueError("Invalid cytoband coordinates/stain at line %d" % line_number)
            result[name].append(Cytoband(start, end, row[3], stain))
    for name, chromosome in chromosomes.items():
        bands = sorted(result[name], key=lambda band: band.start)
        result[name] = bands
        if not bands:
            if name == "chrM" and chromosome.centromere is None:
                continue
            raise ValueError("Missing cytobands for %s" % name)
        previous_end = 0
        for band in bands:
            if band.start != previous_end:
                raise ValueError("Gap or overlap between cytobands on %s" % name)
            previous_end = band.end
        if previous_end != chromosome.length:
            raise ValueError("Cytobands and chromosome length differ for %s" % name)
        acen = [band for band in bands if band.stain == "acen"]
        for left, right in zip(acen, acen[1:]):
            if left.end != right.start:
                raise ValueError("Disjoint acen annotations on %s" % name)
        bounds = (acen[0].start + 1, acen[-1].end) if acen else None
        if bounds != chromosome.centromere:
            raise ValueError("Summary and cytoband acen boundaries differ for %s" % name)
    return result


def read_histograms(path, chromosomes, bin_size=DEFAULT_BIN_SIZE, *, progress=None, assembly=None):
    """Stream the occurrence CSV once; retain only per-bin counts in memory."""
    if not isinstance(bin_size, int) or bin_size < 1:
        raise ValueError("Histogram bin size must be a positive integer in bp")
    histograms = {}
    for name, chromosome in chromosomes.items():
        edges = list(range(0, chromosome.length, bin_size)) + [chromosome.length]
        histograms[name] = Histogram(edges, [0] * (len(edges) - 1), [])
    total, completed = sum(c.total_sites for c in chromosomes.values()), 0
    if progress:
        progress("Counted CENP-B sites", 0, total, "sites", True)
    with Path(path).open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if not {"Chromosome_Name", "Start_Locus", "End_Locus"}.issubset(reader.fieldnames or []):
            raise ValueError("Missing required columns in CENP-B sites CSV")
        for row in reader:
            if assembly is not None and row.get("Assembly") != assembly:
                raise ValueError("Sites and summary assemblies differ")
            name = _chromosome_name(row["Chromosome_Name"])
            if name not in chromosomes:
                raise ValueError("Sites CSV contains a chromosome absent from summary: %s" % name)
            start, end = int(row["Start_Locus"]), int(row["End_Locus"])
            if not 1 <= start <= end <= chromosomes[name].length or end - start + 1 != 17:
                raise ValueError("Invalid 17 bp motif coordinates on %s" % name)
            if row.get("Coordinate_System", "1-based inclusive") != "1-based inclusive":
                raise ValueError("Expected 1-based inclusive site coordinates")
            histograms[name].counts[(start - 1) // bin_size] += 1
            completed += 1
            if progress and completed % 4096 == 0:
                progress("Counted CENP-B sites", completed, total, "sites")
    for name, histogram in histograms.items():
        if sum(histogram.counts) != chromosomes[name].total_sites:
            raise ValueError("Site count differs between occurrence CSV and summary for %s" % name)
        histogram.density_per_mb = [count * 1_000_000 / (right - left)
                                    for count, left, right in zip(histogram.counts, histogram.edges,
                                                                  histogram.edges[1:])]
    if progress:
        progress("Counted CENP-B sites", completed, total, "sites", True)
    return histograms


def _chromosome_outline_path(chromosome):
    """A display-only contour; genomic X positions remain unchanged."""
    from matplotlib.path import Path as DrawingPath

    length = chromosome.length / 1_000_000
    radius = length * 0.012
    bottom, middle, top = 0.25, 0.5, 0.75
    neck_bottom, neck_top = 0.36, 0.64
    kappa = 0.5522847498  # Cubic approximation to a quarter ellipse.
    vertices, codes = [(radius, top)], [DrawingPath.MOVETO]

    def line(x, y):
        vertices.append((x, y))
        codes.append(DrawingPath.LINETO)

    def curve(*points):
        vertices.extend(points)
        codes.extend([DrawingPath.CURVE4] * 3)

    waist = None
    if chromosome.centromere is not None:
        start, end = chromosome.centromere
        left = max(radius, (start - 1) / 1_000_000)
        right = min(length - radius, end / 1_000_000)
        if left < right:
            waist = left, (left + right) / 2, right, (right - left) / 4
    if waist is not None:
        left, center, right, shoulder = waist
        line(left, top)
        curve((left + shoulder, top), (center - shoulder, neck_top), (center, neck_top))
        curve((center + shoulder, neck_top), (right - shoulder, top), (right, top))
    line(length - radius, top)
    curve((length - radius + kappa * radius, top),
          (length, middle + kappa * (top - middle)), (length, middle))
    curve((length, middle - kappa * (middle - bottom)),
          (length - radius + kappa * radius, bottom), (length - radius, bottom))
    if waist is not None:
        line(right, bottom)
        curve((right - shoulder, bottom), (center + shoulder, neck_bottom), (center, neck_bottom))
        curve((center - shoulder, neck_bottom), (left + shoulder, bottom), (left, bottom))
    line(radius, bottom)
    curve((radius - kappa * radius, bottom),
          (0, middle - kappa * (middle - bottom)), (0, middle))
    curve((0, middle + kappa * (top - middle)),
          (radius - kappa * radius, top), (radius, top))
    vertices.append((radius, top))
    codes.append(DrawingPath.CLOSEPOLY)
    return DrawingPath(vertices, codes)


def assembly_label(assembly):
    return {"hs1": "T2T / hs1", "hg38": "GRCh38 / hg38"}.get(assembly, assembly)


def create_chromosome_figure(chromosome, bands, histogram, bin_size=DEFAULT_BIN_SIZE, dpi=200,
                              *, assembly="hs1"):
    """Return a headless Matplotlib figure with two aligned genomic tracks."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    figure = Figure(figsize=(13.5, 5.5), dpi=dpi, constrained_layout=True, facecolor="white")
    FigureCanvasAgg(figure)
    grid = figure.add_gridspec(2, 1, height_ratios=(0.8, 4), hspace=0.06)
    ideogram = figure.add_subplot(grid[0])
    distribution = figure.add_subplot(grid[1], sharex=ideogram)
    figure.suptitle("CENP-B motif distribution | %s | %s" % (chromosome.name, assembly_label(assembly)),
                   fontsize=16, fontweight="bold", color="#22354a")
    _draw_chromosome_panel(ideogram, distribution, chromosome, bands, histogram, bin_size)
    return figure


def _draw_chromosome_panel(ideogram, distribution, chromosome, bands, histogram, bin_size, combined=False,
                            information_fontsize=15):
    """Use identical data, colors and geometry for individual and combined plots."""
    from matplotlib.patches import Patch, PathPatch, Rectangle
    from matplotlib.ticker import MaxNLocator, ScalarFormatter

    if combined:
        ideogram.set_title(chromosome.name, loc="left", fontsize=18, fontweight="bold", pad=5)
    else:
        ideogram.set_title("Chromosome cytobands", loc="left", fontsize=9, color="#526174", pad=10)
    outline = PathPatch(_chromosome_outline_path(chromosome), transform=ideogram.transData,
                        facecolor="none", edgecolor="#27384a", linewidth=0.8)
    if bands:
        for band in bands:
            patch = Rectangle((band.start / 1_000_000, 0.25), (band.end - band.start) / 1_000_000,
                              0.5, facecolor=CYTOBAND_COLORS[band.stain], edgecolor="#707070",
                              linewidth=0.25, hatch="///" if band.stain == "gvar" else None)
            ideogram.add_patch(patch)
            patch.set_clip_path(outline)
    else:
        patch = Rectangle((0, 0.25), chromosome.length / 1_000_000, 0.5,
                          facecolor="#eeeeee", edgecolor="#707070", linewidth=0.5)
        ideogram.add_patch(patch)
        patch.set_clip_path(outline)
        ideogram.text(0.5, 0.5, "Cytobands unavailable", transform=ideogram.transAxes,
                      ha="center", va="center", fontsize=9, color="#526174")
    ideogram.add_patch(outline)
    legend = [Patch(facecolor=CYTOBAND_COLORS[key], edgecolor="#707070", label=label)
              for key, label in [("gneg", "gneg"), ("gpos75", "gpos (gray levels)"), ("acen", "acen")]]
    if any(band.stain == "stalk" for band in bands):
        legend.append(Patch(facecolor=CYTOBAND_COLORS["stalk"], label="stalk"))
    if any(band.stain == "gvar" for band in bands):
        legend.append(Patch(facecolor=CYTOBAND_COLORS["gvar"], hatch="///", label="gvar"))
    if bands and not combined:
        ideogram.legend(handles=legend, loc="lower right", bbox_to_anchor=(1, 1.02),
                        ncol=len(legend), frameon=False, fontsize=8)
    ideogram.set_ylim(0, 1)
    ideogram.set_yticks([])
    ideogram.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
    for spine in ideogram.spines.values():
        spine.set_visible(False)

    left_edges = [edge / 1_000_000 for edge in histogram.edges[:-1]]
    widths = [(right - left) / 1_000_000 for left, right in zip(histogram.edges, histogram.edges[1:])]
    distribution.bar(left_edges, histogram.density_per_mb, width=widths, align="edge",
                     color="#356d9b", edgecolor="none", linewidth=0, zorder=2)
    distribution.set_xlim(0, chromosome.length / 1_000_000)
    distribution.set_ylim(bottom=0)
    if not combined:
        distribution.set_xlabel("Position from chromosome start (Mb)", fontsize=11)
        distribution.set_ylabel("CENP-B motif sites / Mb", fontsize=11)
        distribution.set_title("%s sites | bin size: %s bp | chromosome length: %.3f Mb" %
                           (format(chromosome.total_sites, ","), format(bin_size, ","),
                            chromosome.length / 1_000_000), loc="left", fontsize=9, pad=10,
                           color="#526174")
    else:
        distribution.tick_params(axis="both", labelsize=17)
    distribution.xaxis.set_major_locator(MaxNLocator(nbins=5 if combined else 10, min_n_ticks=3))
    distribution.yaxis.set_major_locator(MaxNLocator(nbins=4 if combined else 6))
    formatter = ScalarFormatter(useOffset=False)
    formatter.set_scientific(False)
    distribution.yaxis.set_major_formatter(formatter)
    distribution.grid(axis="y", color="#e0e6ec", linewidth=0.7, zorder=0)
    distribution.spines["top"].set_visible(False)
    distribution.spines["right"].set_visible(False)
    if chromosome.centromere is not None:
        start, end = chromosome.centromere
        left, right = (start - 1) / 1_000_000, end / 1_000_000
        distribution.axvspan(left, right, color=CYTOBAND_COLORS["acen"], alpha=0.07, zorder=1)
        distribution.axvline(left, color="#d73027", linestyle="--", linewidth=1.3,
                             label="acen start: %.3f Mb" % left, zorder=3)
        distribution.axvline(right, color="#8e181c", linestyle=":", linewidth=1.5,
                             label="acen end: %.3f Mb" % right, zorder=3)
        if not combined:
            distribution.legend(loc="upper right", fontsize=9, framealpha=0.95)
    elif not combined:
        distribution.text(0.99, 0.97, "No acen annotation", transform=distribution.transAxes,
                           ha="right", va="top", fontsize=9, color="#526174")
    if combined:
        acen_start = "%.3f Mb" % left if chromosome.centromere is not None else "unavailable"
        acen_end = "%.3f Mb" % right if chromosome.centromere is not None else "unavailable"
        information = "Number of sites: %s\nChromosome length: %.3f Mb\nCentromere start locus: %s\nCentromere end locus: %s" % (
            format(chromosome.total_sites, ","), chromosome.length / 1_000_000, acen_start, acen_end)
        distribution.text(0.99, 0.97, information, transform=distribution.transAxes,
                           ha="right", va="top", multialignment="left", fontsize=information_fontsize,
                           color="black", linespacing=1.2, gid="chromosome_summary",
                           bbox=dict(boxstyle="round,pad=0.4", facecolor="white",
                                     edgecolor="#cccccc", alpha=0.95))
    if chromosome.total_sites == 0:
        distribution.set_ylim(0, 1)
        distribution.text(0.5, 0.45, "No motif sites detected", transform=distribution.transAxes,
                           ha="center", fontsize=12, color="#526174")


def create_combined_chromosome_figure(chromosomes, bands, histograms, bin_size=DEFAULT_BIN_SIZE, dpi=200,
                                      columns=2, *, assembly="hs1"):
    """Row-major nuclear chromosomes, with unchanged styling in either layout."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    if not set(NUCLEAR_CHROMOSOMES).issubset(chromosomes):
        raise ValueError("All 24 nuclear chromosomes are required for the combined figure")
    if columns not in (2, 3):
        raise ValueError("Combined figures support two or three columns")
    rows = len(NUCLEAR_CHROMOSOMES) // columns
    figure = Figure(figsize=(26, 40 if columns == 2 else 28), dpi=dpi, facecolor="white")
    FigureCanvasAgg(figure)
    figure.suptitle("CENP-B motif distribution | 24 nuclear chromosomes | %s\n"
                   "Bin size: %s bp" % (assembly_label(assembly), format(bin_size, ",")), fontsize=26, fontweight="bold",
                   color="#22354a", y=0.992)
    grid = figure.add_gridspec(rows, columns, left=0.065, right=0.985, bottom=0.07,
                               top=0.96 if columns == 2 else 0.945,
                               hspace=0.45, wspace=0.18)
    for index, name in enumerate(NUCLEAR_CHROMOSOMES):
        panel = grid[index // columns, index % columns].subgridspec(2, 1, height_ratios=(0.7, 3), hspace=0.20)
        ideogram = figure.add_subplot(panel[0])
        distribution = figure.add_subplot(panel[1], sharex=ideogram)
        _draw_chromosome_panel(ideogram, distribution, chromosomes[name], bands[name],
                               histograms[name], bin_size, combined=True,
                               information_fontsize=13 if columns == 3 else 15)
    figure.supxlabel("Position from chromosome start (Mb)", fontsize=24, y=0.045)
    figure.supylabel("CENP-B motif sites / Mb", fontsize=24, x=0.008)
    handles = [Patch(facecolor=color, edgecolor="#707070", label=stain,
                     hatch="///" if stain == "gvar" else None)
               for stain, color in CYTOBAND_COLORS.items()]
    handles.extend([Line2D([], [], color="#d73027", linestyle="--", label="acen start"),
                    Line2D([], [], color="#8e181c", linestyle=":", label="acen end")])
    figure.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.006),
                   ncol=5, frameon=False, fontsize=16)
    return figure


def plot_chromosome_histograms(result_dir, cytobands_path=None, bin_size=DEFAULT_BIN_SIZE, dpi=200):
    """Render one PNG per summary chromosome, without reading genome FASTA."""
    check_plotting_dependencies()
    if not isinstance(bin_size, int) or bin_size < 1 or dpi < 1:
        raise ValueError("Bin size and DPI must be positive integers")
    result_dir = Path(result_dir).resolve()
    details = result_dir / "Genome_Details"
    chromosomes = read_chromosomes(details / "CENP_B_chromosome_summary.csv")
    bands = read_cytobands(cytobands_path or details / "Human_Cytobands.tsv", chromosomes)
    print("Building CENP-B histograms from saved CSVs (bin size: %s bp)..." % format(bin_size, ","), flush=True)
    histograms = read_histograms(details / "CENP_B_sites.csv", chromosomes, bin_size)
    output_dir = result_dir / "CENP_B_Plots"
    paths = []
    # Stage all figures before replacing existing PNGs; close every figure.
    with tempfile.TemporaryDirectory(prefix=".cenp_b_plots_", dir=result_dir) as temporary_dir:
        for index, name in enumerate(sorted(chromosomes, key=_chromosome_key), 1):
            figure = create_chromosome_figure(chromosomes[name], bands[name], histograms[name], bin_size, dpi)
            filename = "%s_CENP_B_distribution.png" % name
            try:
                figure.savefig(Path(temporary_dir) / filename, format="png", dpi=dpi)
            finally:
                figure.clear()
            paths.append(output_dir / filename)
            print("Plot %d/%d: %s (%s sites)" %
                  (index, len(chromosomes), name, format(chromosomes[name].total_sites, ",")), flush=True)
        output_dir.mkdir(parents=True, exist_ok=True)
        for path in paths:
            os.replace(Path(temporary_dir) / path.name, path)
    print("Written %d chromosome plots: %s" % (len(paths), output_dir), flush=True)
    # Individual PNGs are committed first, so a combined-figure failure cannot lose them.
    if set(NUCLEAR_CHROMOSOMES).issubset(chromosomes):
        for columns, filename in ((2, COMBINED_FILENAME), (3, THREE_COLUMN_FILENAME)):
            print("Building %d-column combined figure for all 24 nuclear chromosomes..." % columns, flush=True)
            with tempfile.TemporaryDirectory(prefix=".cenp_b_combined_", dir=result_dir) as temporary_dir:
                figure = create_combined_chromosome_figure(chromosomes, bands, histograms, bin_size, dpi,
                                                           columns=columns)
                try:
                    staged = Path(temporary_dir) / filename
                    figure.savefig(staged, format="png", dpi=dpi)
                finally:
                    figure.clear()
                combined_path = output_dir / filename
                os.replace(staged, combined_path)
            paths.append(combined_path)
            print("Written combined figure: %s" % combined_path, flush=True)
    else:
        print("Combined figure skipped: all 24 nuclear chromosomes are required.", flush=True)
    return paths


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--result-dir", type=Path, default=DEFAULT_RESULTS)
    parser.add_argument("--cytobands", type=Path, help="Override Human_Cytobands.tsv.")
    parser.add_argument("--bin-size", type=int, default=DEFAULT_BIN_SIZE, help="Histogram window size in bp (default: 1000000).")
    parser.add_argument("--dpi", type=int, default=200)
    args = parser.parse_args(argv)
    if args.bin_size < 1 or args.dpi < 1:
        parser.error("--bin-size and --dpi must be positive integers")
    try:
        plot_chromosome_histograms(args.result_dir, args.cytobands, args.bin_size, args.dpi)
    except (OSError, ValueError, csv.Error, RuntimeError) as error:
        parser.exit(1, "ERROR: %s\n" % error)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
