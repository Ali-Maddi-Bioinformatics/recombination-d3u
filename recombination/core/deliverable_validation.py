"""S11 selection and validation of registered producer outputs, never discovery."""

import csv
from pathlib import Path

from recombination.core.pipeline_runner import StageError, digest
from recombination.core.path_utils import contained_path
from recombination.core.shared_cache import validate_reference
from recombination.reference.reference_preparation import parent_manifest
from recombination.reference.reference_sources import canonical_assembly


def index(context, stage, filename, contract):
    state = context.runner.state["stages"].get(stage, {})
    if state.get("state") != "completed":
        raise StageError("S11 requires a completed producer: " + stage)
    data = parent_manifest(context, stage, filename)
    if data.get("contract") != contract:
        raise StageError("S11 unsupported output contract in " + stage)
    return data


def registered(context, stage, value, family):
    runner = context.runner
    try:
        if isinstance(value, dict):
            validate_reference(value)
            if value["member"] == ".":
                raise ValueError()
        else:
            contained_path(value, runner.root)
        allowed = [stage] + (["S04"] if stage == "S05" and family == "occurrences" else [])
        for source in allowed:
            for item in runner.state["stages"][source]["artifacts"]:
                # Match recorded identifiers before resolving/checking a file.
                # Resolving every unrelated cached member makes selection O(n²)
                # in filesystem verification work for large D3U export sets.
                if isinstance(value, dict):
                    if any(item.get(k) != value.get(k) for k in ("storage", "artifact_id", "member")):
                        continue
                elif item.get("path") != value:
                    continue
                # Selection is metadata-only. The mandatory integrity pass below
                # verifies every selected file, including on whole-stage reuse.
                return item
    except (OSError, ValueError, KeyError, TypeError):
        pass
    raise StageError("S11 invalid or unregistered output reference in " + stage + ": " + family)


def integrity(context, entry):
    """Use the existing metadata/hash cache policy, never trust a validation note alone."""
    runner = context.runner
    label = entry["producer_stage"] + "/" + entry["name"]
    try:
        value = entry["location"]
        if isinstance(value, dict):
            validate_reference(value)
            bundle = runner.cache.lookup(value["artifact_id"])
            if bundle is None:
                raise ValueError()
            item = next((f for f in bundle["files"] if f["name"] == value["member"]), None)
            if item is None or any(item[k] != entry[k] for k in ("size", "sha256")):
                raise ValueError()
            path = runner.cache.path("artifacts/%s/data/%s" % (value["artifact_id"], value["member"]))
        else:
            path = contained_path(value, runner.root)
        if not path.is_file() or path.is_symlink() or path.stat().st_size != entry["size"]:
            raise ValueError()
        if not isinstance(value, dict) and runner.checksum(path) != entry["sha256"]:
            raise ValueError()
        return path
    except (OSError, ValueError, KeyError, TypeError):
        raise StageError("S11 file integrity/reference check failed: " + label) from None


def select(context, config):
    from recombination.analysis import d3u_pipeline as d3u, d3u_statistics as stats, d3u_circos as circos
    from recombination.analysis import cenp_b_pipeline as cenp, cenp_b_figures as figures
    entries, notes, seen = [], [], set()

    def add(stage, analysis, records):
        for record in records:
            family = record["family"]
            artifact = registered(context, stage, record["location"], family)
            name = Path(artifact.get("member", artifact.get("path", ""))).name
            format = record.get("format", Path(name).suffix.lstrip(".").lower())
            if format not in {"csv", "txt", "png", "jpg"}:
                raise StageError("S11 unsupported deliverable format in " + stage)
            entry = {"analysis": analysis, "producer_stage": stage, "family": family, "format": format,
                     "name": name, "location": ({k: artifact[k] for k in ("storage", "artifact_id", "member")}
                         if artifact.get("storage") == "cache" else artifact["path"]),
                     "size": artifact["size"], "sha256": artifact["sha256"]}
            entry.update({k: record[k] for k in ("chromosome", "signal", "columns") if k in record})
            identity = {k: entry[k] for k in entry if k not in {"name", "location", "size", "sha256"}}
            entry["id"] = digest(identity)[:24]
            if entry["id"] in seen:
                raise StageError("S11 duplicate deliverable in " + stage)
            seen.add(entry["id"])
            entries.append(entry)

    if config["outputs"]["d3u_tables"]:
        data = index(context, "S05", "d3u_maps.json", d3u.CONTRACT)
        individual, pairs = d3u.groups(config["motifs"])
        names = [r["chromosome"] for r in parent_manifest(context, "S02", "sequences.json")["chromosomes"]]
        expected = {(family, name, signal) for family, signals in (("individual", individual), ("paired", pairs))
                    for name in names for signal in signals}
        expected |= {("integrated", None, signal) for signal in individual + pairs}
        expected |= {("occurrences", name, None) for name in names}
        actual = {(r["family"], r.get("chromosome"), r.get("signal")) for r in data["tables"]}
        if actual != expected or len(data["tables"]) != len(expected) or data["motifs"] != config["motifs"]:
            raise StageError("S11 D3U table selection disagrees with S05.")
        add("S05", "D3U", data["tables"])
    if config["outputs"]["statistics"]:
        data = index(context, "S07", "d3u_statistics.json", stats.CONTRACT)
        if {r["family"] for r in data["tables"]} != {"summary", "peaks", "significant", "report"} or len(data["tables"]) != 4:
            raise StageError("S11 statistics table selection disagrees with S07.")
        if data["alpha"] != config["analysis"]["alpha"]:
            raise StageError("S11 significance threshold disagrees with S07.")
        add("S07", "D3U", data["tables"])
        if data["no_tests"]:
            notes.append("No analyzable D3U chromosomes; statistical tables contain no tests.")
    if config["outputs"]["circos"]:
        data = index(context, "S08", "circos_figures.json", circos.CONTRACT)
        expected = ({("individual", signal, f) for signal in data["signals"] for f in config["outputs"]["formats"]}
                    | {("panel", None, f) for f in config["outputs"]["formats"]}) if not data["no_figures"] else set()
        actual = {(r["family"], r.get("signal"), r["format"]) for r in data["figures"]}
        if actual != expected or len(data["figures"]) != len(expected):
            raise StageError("S11 Circos selection disagrees with requested formats.")
        if data["dpi"] != config["outputs"]["dpi"] or data["formats"] != config["outputs"]["formats"]:
            raise StageError("S11 Circos image settings disagree with S08.")
        add("S08", "D3U", data["figures"])
        if data["no_figures"]:
            notes.append("No nuclear chromosomes for Circos; no Circos figures were requested from the renderer.")
    if config["optional_analyses"]["cenp_b"]:
        data = index(context, "S09", "cenp_b_analysis.json", cenp.CONTRACT)
        if {r["family"] for r in data["tables"]} != {"sites", "summary"} or len(data["tables"]) != 2:
            raise StageError("S11 CENP-B tables disagree with S09.")
        assembly = canonical_assembly(config["reference"]["assembly"])
        if data["assembly"] != assembly or data["coordinate_system"] != "1-based inclusive":
            raise StageError("S11 CENP-B reference/coordinates disagree with S09.")
        add("S09", "CENP-B", data["tables"])
        images = index(context, "S10", "cenp_b_figures.json", figures.CONTRACT)
        tasks = figures.image_tasks(dict.fromkeys(data["chromosomes"]))
        expected = {(t["family"], t["chromosome"], t["columns"], f) for t in tasks for f in config["outputs"]["formats"]}
        actual = {(r["family"], r["chromosome"], r["columns"], r["format"]) for r in images["figures"]}
        if (actual != expected or len(images["figures"]) != len(expected)
                or images["assembly"] != assembly or images["chromosomes"] != data["chromosomes"]
                or images["formats"] != config["outputs"]["formats"] or images["dpi"] != config["outputs"]["dpi"]
                or images["bin_size_bp"] != config["analysis"]["bin_size_bp"]):
            raise StageError("S11 CENP-B figure selection/settings disagree with S09/S10.")
        add("S10", "CENP-B", images["figures"])
        if images["panels_skipped"]:
            notes.append("CENP-B overview panels were skipped: all 24 nuclear chromosomes are required.")
    return entries, notes


def validate_format(context, config, entry, path):
    """Apply producer schemas/validators without counting bins, testing or drawing."""
    from recombination.analysis import d3u_pipeline as d3u, d3u_statistics as stats, poisson_kernels as kernels
    from recombination.analysis import cenp_b_analysis as cenp, cenp_b_plots as plots
    stage, family, format = entry["producer_stage"], entry["family"], entry["format"]
    if format in {"png", "jpg"}:
        if stage == "S10":
            from recombination.analysis import cenp_b_render as render
            valid = render.valid_image(path, "PNG" if format == "png" else "JPEG", config["outputs"]["dpi"],
                                       render.dimensions(config["outputs"]["dpi"], entry.get("columns")))
        else:
            from recombination.analysis.circos_render import valid_image
            valid = valid_image(path, "PNG" if format == "png" else "JPEG", config["outputs"]["dpi"])
        if not valid:
            raise StageError("S11 image format/DPI/dimensions check failed: " + entry["name"])
        return {"empty": False}
    if format == "txt":
        if stage != "S07" or family != "report" or not path.read_text(encoding="utf-8").startswith("D3U Poisson statistics\n"):
            raise StageError("S11 method-report format check failed: " + entry["name"])
        return {"empty": False}
    columns = (d3u.COLUMNS if stage == "S05" else
               kernels.SUMMARY_COLUMNS if stage == "S07" and family == "summary" else
               kernels.PEAK_COLUMNS if stage == "S07" else
               cenp.SITE_FIELDS if family == "sites" else cenp.SUMMARY_FIELDS)
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        header, first = next(reader, None), next(reader, None)
    if header != columns or any("colony" in c.casefold() or "empirical" in c.casefold() for c in header):
        raise StageError("S11 table schema check failed: " + entry["name"])
    valid = True
    if stage == "S05":
        valid = d3u.integrated_valid(path, config["motifs"]) if family == "integrated" else d3u.valid_table(
            path, config["motifs"], entry.get("chromosome"))
    elif stage == "S07":
        valid = stats.valid_table(path, columns)
    elif family == "summary":
        plots.read_chromosomes(path, assembly=canonical_assembly(config["reference"]["assembly"]))
    else:
        names = set(parent_manifest(context, "S09", "cenp_b_analysis.json")["chromosomes"])
        with path.open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle):
                if (row["Chromosome_Name"] not in names or row["Coordinate_System"] != "1-based inclusive"
                        or row["Assembly"] != canonical_assembly(config["reference"]["assembly"])
                        or int(row["Start_Locus"]) < 1 or int(row["End_Locus"]) - int(row["Start_Locus"]) != 16):
                    valid = False
                    break
    if not valid:
        raise StageError("S11 table content validation failed: " + entry["name"])
    return {"empty": first is None}
