"""S10: legacy CENP-B histograms and sequential checkpointed figures."""

import hashlib
import inspect
from dataclasses import asdict
from pathlib import Path

from recombination.analysis import cenp_b_plots as plots, cenp_b_render as render, cenp_b_pipeline as candidates
from recombination.analysis.d3u_pipeline import identity
from recombination.analysis.d3u_statistics import checkpoint
from recombination.core.artifact_refs import resolve_location, location_for
from recombination.core.pipeline_runner import StageError, atomic_json, read_json, digest
from recombination.reference.reference_preparation import parent_manifest, json_unit, manifest
from recombination.reference.reference_sources import canonical_assembly

CONTRACT = "cenp-b-start-locus-histogram-figures-v1"
DEFAULT_DPI = 600
HISTOGRAM_METHOD = hashlib.sha256((inspect.getsource(plots.read_histograms) +
                                 inspect.getsource(plots._chromosome_name)).encode()).hexdigest()


def method_id():
    return {"contract": CONTRACT,
            "adapter": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "renderer": hashlib.sha256(Path(render.__file__).read_bytes()).hexdigest(),
            "plots": hashlib.sha256(Path(plots.__file__).read_bytes()).hexdigest(),
            "environment": render.environment()}


def settings(config):
    return {**method_id(), "assembly": canonical_assembly(config["reference"]["assembly"]),
            "bin_size": config["analysis"]["bin_size_bp"], "dpi": config["outputs"]["dpi"],
            "formats": config["outputs"]["formats"]}


def share_histograms(config, root):
    return candidates.shared_policy(config, root) is not None and config["analysis"]["bin_size_bp"] == 1_000_000


def share_images(config, root):
    return share_histograms(config, root) and config["outputs"]["dpi"] == DEFAULT_DPI


def shared_policy(config, root):
    if share_images(config, root) and set(config["outputs"]["formats"]) == {"png", "jpg"}:
        return {**candidates.shared_policy(config, root), **settings(config)}
    return None


def plan(context, config):
    data = parent_manifest(context, "S09", "cenp_b_analysis.json")
    assembly = canonical_assembly(config["reference"]["assembly"])
    if data.get("assembly") != assembly or data.get("coordinate_system") != "1-based inclusive":
        raise StageError("S10 S09 assembly or coordinate system disagrees with the run.")
    tables = {r["family"]: resolve_location(r["location"], context.runner.root, context.runner.cache) for r in data["tables"]}
    if set(tables) != {"sites", "summary"} or len(data["tables"]) != 2:
        raise StageError("S10 requires the two validated S09 tables.")
    artifacts = context.runner.state["stages"]["S03"]["artifacts"]
    matches = [a for a in artifacts if context.runner.artifact_name(a) == "cytobands.tsv"]
    if len(matches) != 1:
        raise StageError("S10 prepared cytobands are missing or ambiguous.")
    bands_path = context.runner.resolve_artifact(matches[0])
    try:
        chromosomes = plots.read_chromosomes(tables["summary"], assembly=assembly)
        bands = plots.read_cytobands(bands_path, chromosomes)
    except ValueError as error:
        raise StageError("S10 annotation validation failed: " + str(error)) from None
    chromosomes = dict(sorted(chromosomes.items(), key=lambda item: plots._chromosome_key(item[0])))
    if list(chromosomes) != data["chromosomes"] or sum(c.total_sites for c in chromosomes.values()) != data["total_sites"]:
        raise StageError("S10 summary disagrees with the S09 index.")
    return chromosomes, bands, tables, assembly


def histogram_recipe(context, config, tables, assembly):
    # Image settings, styles and library versions must not enter bin identities.
    return {"role": "cenp-b-histograms", "contract": CONTRACT, "assembly": assembly,
            "sources": {k: identity(context, v) for k, v in tables.items()},
            "bin_size": config["analysis"]["bin_size_bp"], "method": HISTOGRAM_METHOD}


def image_tasks(chromosomes):
    tasks = [{"name": "figure-" + name, "chromosome": name, "columns": None,
              "filename": name + "_CENP_B_distribution.png", "family": "individual"} for name in chromosomes]
    if set(plots.NUCLEAR_CHROMOSOMES).issubset(chromosomes):
        tasks += [{"name": "panel-" + str(columns), "chromosome": None, "columns": columns,
                   "filename": filename, "family": "panel"} for columns, filename in
                  ((2, plots.COMBINED_FILENAME), (3, plots.THREE_COLUMN_FILENAME))]
    return tasks


def valid_histograms(path, chromosomes, width):
    try:
        data = read_json(path)
        if set(data) != set(chromosomes):
            return False
        for name, c in chromosomes.items():
            h = data[name]
            edges = list(range(0, c.length, width)) + [c.length]
            counts = h["counts"]
            if (h["edges"] != edges or len(counts) != len(edges) - 1
                    or any(type(n) is not int or n < 0 for n in counts) or sum(counts) != c.total_sites
                    or h["density_per_mb"] != [n * 1_000_000 / (b - a) for n, a, b in zip(counts, edges, edges[1:])]):
                return False
        return True
    except (OSError, ValueError, KeyError, TypeError):
        return False


def build_figures(context, config):
    chromosomes, bands, tables, assembly = plan(context, config)
    width, dpi, formats = config["analysis"]["bin_size_bp"], config["outputs"]["dpi"], config["outputs"]["formats"]
    def produce_histograms(folder):
        histograms = plots.read_histograms(tables["sites"], chromosomes, width,
                                          progress=context.progress, assembly=assembly)
        atomic_json(folder / "histograms.json", {name: asdict(h) for name, h in histograms.items()})
        return ["histograms.json"]
    histogram_path = checkpoint(context, "histograms", histogram_recipe(context, config, tables, assembly), produce_histograms,
        lambda paths: len(paths) == 1 and valid_histograms(paths[0], chromosomes, width),
        share_histograms(config, context.runner.root))[0]
    histograms = {name: plots.Histogram(**h) for name, h in read_json(histogram_path).items()}
    tasks, exports = image_tasks(chromosomes), []
    if not any(t["family"] == "panel" for t in tasks):
        context.runner.event("S10", "running", "PANELS_SKIPPED", "Combined figures require all 24 nuclear chromosomes; individual figures remain requested.")
    environment = method_id()
    for task in tasks:
        selected = [task["chromosome"]] if task["chromosome"] else list(plots.NUCLEAR_CHROMOSOMES)
        recipe = {"role": "cenp-b-image", "task": task["name"], "assembly": assembly,
                  "chromosomes": [asdict(chromosomes[n]) for n in selected],
                  "histograms": {n: asdict(histograms[n]) for n in selected},
                  "bands": {n: [asdict(b) for b in bands[n]] for n in selected},
                  "bin_size": width, "dpi": dpi, **environment}
        size = render.dimensions(dpi, task["columns"])
        def produce(folder):
            render.render_image(chromosomes, bands, histograms, width, dpi, assembly, folder / task["filename"],
                chromosome=task["chromosome"], columns=task["columns"], progress=context.progress)
            return [task["filename"]]
        master = checkpoint(context, task["name"], recipe, produce,
            lambda paths: len(paths) == 1 and render.valid_image(paths[0], "PNG", dpi, size),
            share_images(config, context.runner.root))[0]
        for format in formats:
            target = master
            if format == "jpg":
                filename = master.stem + ".jpg"
                def produce_jpg(folder):
                    context.progress("Exporting CENP-B JPEG", force=True)
                    render.export_jpg(master, folder / filename, dpi, size)
                    return [filename]
                target = checkpoint(context, "export-" + task["name"],
                    {"role": "cenp-b-jpg", "source": identity(context, master), "dpi": dpi, **environment}, produce_jpg,
                    lambda paths: len(paths) == 1 and render.valid_image(paths[0], "JPEG", dpi, size),
                    share_images(config, context.runner.root))[0]
            exports.append({"family": task["family"], "chromosome": task["chromosome"], "columns": task["columns"],
                            "format": format, "location": location_for(target, context.runner.root, context.runner.cache)})
    json_unit(context, "cenp-b-figure-index", "cenp_b_figures.json", {"contract": CONTRACT, "assembly": assembly,
        "bin_size_bp": width, "dpi": dpi, "formats": formats, "chromosomes": list(chromosomes),
        "panels_skipped": not any(t["family"] == "panel" for t in tasks), "figures": exports})


def finish_figures(context, config, receipt):
    atomic_json(context.runner.path("cenp_b_figures.json"), manifest(context, receipt, "cenp_b_figures.json"))


def hide_disabled_figures(context, config, receipt):
    target = context.runner.path("cenp_b_figures.json")
    if not config["optional_analyses"]["cenp_b"] and target.is_file() and read_json(target).get("contract") == CONTRACT:
        target.unlink()
