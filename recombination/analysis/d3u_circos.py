"""S08: checkpointed raw-density figures consuming S06 without recounting."""

import hashlib
from pathlib import Path

from recombination.analysis import d3u_bins as bins, circos_render as render
from recombination.analysis.d3u_pipeline import identity
from recombination.core.artifact_refs import location_for, resolve_location
from recombination.core.pipeline_runner import Context, StageError, atomic_json, digest, read_json
from recombination.reference.reference_preparation import parent_manifest, manifest, json_unit
from recombination.reference.reference_io import read_lengths
from recombination.reference.reference_sources import canonical_assembly
from recombination.legacy.statistics_analysis import safe_filename, chromosome_sort_key, standardize_chromosome_name

CONTRACT = "circos-s06-raw-density-v1"
DEFAULT_DPI = 600


def method_id():
    return {"contract": CONTRACT, "implementation": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "renderer": hashlib.sha256(Path(render.__file__).read_bytes()).hexdigest(), "environment": render.environment()}


def settings(config):
    return {**method_id(), "dpi": config["outputs"]["dpi"], "formats": config["outputs"]["formats"],
            "species": config["reference"]["species"], "assembly": config["reference"]["assembly"]}


def share_images(config, root):
    from recombination.reference.cache_policy import standard_asset
    return (bins.shared_policy(config, root) is not None and config["outputs"]["dpi"] == DEFAULT_DPI
            and standard_asset(config, root, "cytobands") is not None)


def shared_policy(config, root):
    if share_images(config, root) and set(config["outputs"]["formats"]) == {"png", "jpg"}:
        return {**bins.shared_policy(config, root), **settings(config)}
    return None


def plan(context, config):
    index = parent_manifest(context, "S06", "d3u_bins.json")
    artifacts = context.runner.state["stages"]["S03"]["artifacts"]
    def prepared(name):
        matches = [a for a in artifacts if context.runner.artifact_name(a) == name]
        if len(matches) != 1:
            raise StageError("S08 prepared reference artifact is missing or ambiguous.")
        return context.runner.resolve_artifact(matches[0])
    lengths = read_lengths(prepared("chromosome_lengths.csv"), config["reference"]["species"])
    names = sorted(index["chromosomes"], key=chromosome_sort_key)
    if any(name == "chrM" or name not in lengths for name in names):
        raise StageError("S08 chromosome selection disagrees with prepared lengths.")
    sectors = {standardize_chromosome_name(name): lengths[name] for name in names}
    pairs = {item["signal"]: resolve_location(item["location"], context.runner.root, context.runner.cache)
             for item in index["tables"] if item["family"] == "pair"}
    if sorted(pairs) != index["signals"] or len(pairs) > 6:
        raise StageError("S08 paired tables disagree with the S06 signal contract.")
    return sectors, pairs, prepared("cytobands.tsv")


def image_recipe(context, config, signal, source, sectors, bands):
    return {"role": "circos-individual", "signal": signal, "source": identity(context, source),
            "sectors": list(sectors.items()), "cytobands": identity(context, bands),
            "dpi": config["outputs"]["dpi"], **method_id()}


def checkpoint(context, name, recipe, producer, validator, share):
    child = Context(context.runner, context.stage, digest(recipe))
    paths = child.unit(name, producer, validator, shared=recipe if share else False)
    context.artifacts.extend(child.artifacts)
    context.units.update(child.units)
    return paths


def title(config):
    assembly = canonical_assembly(config["reference"]["assembly"])
    label = {"hs1": "T2T-CHM13v2.0 / hs1", "hg38": "GRCh38 / hg38"}.get(assembly, assembly)
    return "%s (%s) - D3U Density" % (config["reference"]["species"], label)


def build_figures(context, config):
    sectors, pairs, bands = plan(context, config)
    dpi, formats = config["outputs"]["dpi"], config["outputs"]["formats"]
    share = share_images(config, context.runner.root)
    masters, exports = [], []

    def register(family, signal, master):
        for format in formats:
            target = master
            if format == "jpg":
                filename = master.stem + ".jpg"
                recipe = {"role": "circos-jpg", "source": identity(context, master), "dpi": dpi, **method_id()}
                def produce(folder):
                    render.export_jpg(master, folder / filename, dpi)
                    return [filename]
                target = checkpoint(context, "export-" + digest([family, signal, format])[:16], recipe, produce,
                                    lambda paths: len(paths) == 1 and render.valid_image(paths[0], "JPEG", dpi), share)[0]
            exports.append({"family": family, "signal": signal, "format": format,
                            "location": location_for(target, context.runner.root, context.runner.cache)})

    if not sectors:
        context.runner.event(context.stage.id, "running", "NO_FIGURES", "No nuclear chromosomes; no Circos figures produced.")
    else:
        for signal, source in pairs.items():
            filename = "genome_density_" + safe_filename(signal) + ".png"
            recipe = image_recipe(context, config, signal, source, sectors, bands)
            def produce(folder):
                frame = bins.read_bins(source)
                for chromosome, length in sectors.items():
                    render.plot_points(frame, chromosome, length)
                render.render_individual(frame, sectors, bands, signal, folder / filename, dpi, context.progress)
                audit = {"signal": signal, "rows": len(frame), "vmax": float(frame["D3U_Density_Per_Mb"].max()) + 2,
                         "chromosomes": list(sectors), "coordinate_convention": "zero-based edges from S06 inclusive bins",
                         "density_source": "S06 D3U_Density_Per_Mb", "dpi": dpi}
                atomic_json(folder / "figure.json", audit)
                return [filename, "figure.json"]
            def validate(paths):
                if len(paths) != 2 or paths[1].name != "figure.json" or not render.valid_image(paths[0], "PNG", dpi):
                    return False
                data = read_json(paths[1])
                return (data.get("signal") == signal and data.get("dpi") == dpi
                        and data.get("chromosomes") == list(sectors) and data.get("rows", 0) > 0)
            master = checkpoint(context, "figure-" + digest(signal)[:16], recipe, produce, validate, share)[0]
            masters.append(master)
            register("individual", signal, master)

        recipe = {"role": "circos-panel", "images": [identity(context, path) for path in masters],
                  "title": title(config), "dpi": dpi, "layout": [3, 2], **method_id()}
        def produce_panel(folder):
            filename = "genome_density_total.png"
            render.render_panel(masters, title(config), folder / filename, dpi, context.progress)
            atomic_json(folder / "panel.json", {"layout": [3, 2], "signals": list(pairs), "dpi": dpi, "title": title(config)})
            return [filename, "panel.json"]
        def validate_panel(paths):
            return (len(paths) == 2 and render.valid_image(paths[0], "PNG", dpi)
                    and read_json(paths[1]) == {"layout": [3, 2], "signals": list(pairs), "dpi": dpi, "title": title(config)})
        panel = checkpoint(context, "panel", recipe, produce_panel, validate_panel, share)[0]
        register("panel", None, panel)

    json_unit(context, "circos-index", "circos_figures.json", {"contract": CONTRACT, "dpi": dpi, "formats": formats,
              "no_figures": not sectors, "signals": list(pairs), "chromosomes": list(sectors), "figures": exports})


def finish_figures(context, config, receipt):
    atomic_json(context.runner.path("circos_figures.json"), manifest(context, receipt, "circos_figures.json"))


def hide_disabled_figures(context, config, receipt):
    target = context.runner.path("circos_figures.json")
    if not config["outputs"]["circos"] and target.is_file() and read_json(target).get("contract") == CONTRACT:
        target.unlink()
