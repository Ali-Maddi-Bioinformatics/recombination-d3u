"""S09 adapter: unchanged overlapping CENP-B scan, durable chromosome units.

No plotting, network acquisition or D3U calculations happen in this stage.
The legacy standalone entry point remains available independently.
"""

import csv
import hashlib
import itertools
import shutil
from pathlib import Path

from recombination.analysis import cenp_b_analysis as scan
from recombination.analysis.d3u_pipeline import identity
from recombination.analysis.d3u_statistics import checkpoint
from recombination.core.artifact_refs import location_for, resolve_location
from recombination.core.pipeline_runner import StageError, atomic_json, read_json
from recombination.reference.reference_preparation import parent_manifest, manifest, json_unit
from recombination.reference.reference_sources import canonical_assembly, is_human

CONTRACT = "cenp-b-overlapping-inclusive-v1"
CHUNK_BYTES = 4 * 1024 * 1024
SITE_FILE = "CENP_B_sites.csv"
SUMMARY_FILE = "CENP_B_chromosome_summary.csv"


def settings(config):
    return {"contract": CONTRACT, "motif": scan.MOTIF, "strand": "both",
            "assembly": canonical_assembly(config["reference"]["assembly"]),
            "species": config["reference"]["species"],
            "scanner": hashlib.sha256(Path(scan.__file__).read_bytes()).hexdigest(),
            "adapter": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}


def shared_policy(config, root):
    from recombination.reference.cache_policy import stage_policy
    # Same standard-reference/selection policy as reference preparation; D3U
    # motifs, bins, alpha, figure options and worker count do not affect CENP-B.
    selected = stage_policy("S03", config, root)
    return {**selected, **settings(config)} if selected is not None else None


def plan(context, config):
    if not is_human(config["reference"]["species"]):
        raise StageError("S09 currently supports human chromosome identifiers only.")
    artifacts = context.runner.state["stages"]["S03"]["artifacts"]
    def prepared(name):
        matches = [a for a in artifacts if context.runner.artifact_name(a) == name]
        if len(matches) != 1:
            raise StageError("S09 reference annotation is missing or ambiguous: " + name)
        return context.runner.resolve_artifact(matches[0])
    bands, sizes_path = prepared("cytobands.tsv"), prepared("chromosome_lengths.csv")
    try:
        sizes = scan.read_sizes(sizes_path)
        centromeres = scan.read_centromeres(bands, sizes)
    except ValueError as error:
        # Parser diagnostics name a line/chromosome; never leak a disk path.
        reason = str(error).replace(str(sizes_path), "chromosome_lengths.csv").replace(str(bands), "cytobands.tsv")
        raise StageError("S09 cytoband/length validation failed: " + reason) from None
    records = parent_manifest(context, "S02", "sequences.json")["chromosomes"]
    result = []
    for record in sorted(records, key=lambda r: scan.chromosome_key(scan.chromosome_name(r["chromosome"]))):
        name = scan.chromosome_name(record["chromosome"])
        if sizes.get(name) != record["length"]:
            raise StageError("S09 prepared sequence and annotation lengths disagree: " + name)
        result.append({**record, "scan_name": name, "centromere": centromeres.get(name)})
    return result


def recipe_for(context, config, record):
    source = resolve_location(record["path"], context.runner.root, context.runner.cache)
    return {"role": "cenp-b-chromosome", "chromosome": record["scan_name"],
            "source": identity(context, source), "length": record["length"],
            "centromere": record["centromere"], **settings(config)}


def valid_chromosome(paths, record, assembly):
    """Stream validation; retain bounded memory even with many motif matches."""
    try:
        sites, summary_path = paths
        summary = read_json(summary_path)
        if set(summary) != set(scan.SUMMARY_FIELDS):
            return False
        name, length, center = record["scan_name"], record["length"], record["centromere"]
        count = forward = inside = boundary = 0
        first = previous = None
        with sites.open(encoding="utf-8", newline="") as handle:
            for values in csv.reader(handle):
                if len(values) != len(scan.SITE_FIELDS):
                    return False
                row = dict(zip(scan.SITE_FIELDS, values))
                start, end = int(row["Start_Locus"]), int(row["End_Locus"])
                seq, strand = row["Sequence"], row["Strand"]
                oriented = seq if strand == "+" else seq.translate(scan.COMPLEMENT)[::-1]
                relation = scan.centromere_relation(start, end, center)
                if (row["Chromosome_Name"] != name or not 1 <= start <= end <= length or end - start != 16
                        or strand not in {"+", "-"} or len(seq) != 17
                        or any(base not in "ACGT" for base in seq)
                        or any(a != "X" and a != b for a, b in zip(scan.MOTIF, oriented))
                        or row["Motif_Oriented_Sequence"] != oriented
                        or row["Centromere_Relation"] != relation
                        or row["Assembly"] != assembly or row["Coordinate_System"] != scan.COORDINATES
                        or row["Link_to_Location"] != scan.location_link(name, start, end, assembly)):
                    return False
                if previous is None:
                    if row["Distance_from_previous"] != "":
                        return False
                    first = (start, end)
                else:
                    gap = start - previous[1] - 1
                    if start < previous[0] or row["Distance_from_previous"] != str(gap) or previous[2] != str(gap):
                        return False
                previous = start, end, row["Distance_to_next"]
                count += 1
                forward += strand == "+"
                inside += relation == "inside"
                boundary += relation == "overlaps_boundary"
        if previous is not None and previous[2] != "":
            return False
        first_start, first_end = first if first else ("", "")
        last_start, last_end = previous[:2] if previous else ("", "")
        c_start, c_end = center if center is not None else ("", "")
        expected = dict(zip(scan.SUMMARY_FIELDS, [name, length, count, forward, count - forward,
            first_start, first_end, last_start, last_end, c_start, c_end,
            first_start - c_start if count and center is not None else "",
            c_end - last_end if count and center is not None else "",
            inside if center is not None else "", count - inside if center is not None else "",
            boundary if center is not None else "",
            "not_annotated" if center is None else "no_sites" if not count else "yes" if inside == count else "no",
            scan.location_link(name, first_start, first_end, assembly) if count else "",
            scan.location_link(name, last_start, last_end, assembly) if count else "", assembly, scan.COORDINATES]))
        return summary == expected
    except (OSError, ValueError, TypeError, KeyError):
        return False


def chromosome_unit(context, config, record, recipe):
    assembly = settings(config)["assembly"]
    source = resolve_location(record["path"], context.runner.root, context.runner.cache)
    def produce(folder):
        name = record["scan_name"]
        context.progress("Scanning CENP-B " + name, 0, record["length"], "bases", True)
        def progress(_, processed, count):
            context.progress("Scanning CENP-B " + name, processed, record["length"], "bases")
        summary = scan.scan_chromosome(name, source, record["length"], record["centromere"],
            CHUNK_BYTES, "both", folder / (name + ".csv"), assembly=assembly, progress=progress)
        context.progress("Scanning CENP-B " + name, record["length"], record["length"], "bases", True)
        atomic_json(folder / "summary.json", summary)
        return [name + ".csv", "summary.json"]
    return checkpoint(context, "scan-" + record["chromosome"], recipe, produce,
        lambda paths: valid_chromosome(paths, record, assembly), context.shared_recipe is not None)


def build_candidates(context, config):
    records = plan(context, config)
    recipes = [recipe_for(context, config, r) for r in records]
    units = [chromosome_unit(context, config, r, recipe) for r, recipe in zip(records, recipes)]
    summaries = [read_json(paths[1]) for paths in units]
    merged_recipe = {"role": "cenp-b-final-tables", "chromosomes": recipes, **settings(config)}
    def produce(folder):
        with (folder / SITE_FILE).open("w", encoding="utf-8", newline="") as target:
            csv.writer(target).writerow(scan.SITE_FIELDS)
            for number, (fragment, _) in enumerate(units, 1):
                with fragment.open(encoding="utf-8", newline="") as source:
                    shutil.copyfileobj(source, target, length=1024 * 1024)
                context.progress("Assembled CENP-B tables", number, len(units), "chromosomes", True)
        with (folder / SUMMARY_FILE).open("w", encoding="utf-8", newline="") as target:
            writer = csv.DictWriter(target, fieldnames=scan.SUMMARY_FIELDS)
            writer.writeheader()
            writer.writerows(summaries)
        return [SITE_FILE, SUMMARY_FILE]
    def validate(paths):
        try:
            if len(paths) != 2:
                return False
            with paths[0].open(encoding="utf-8", newline="") as handle:
                reader = csv.reader(handle)
                if next(reader, None) != scan.SITE_FIELDS:
                    return False
                for fragment, _ in units:
                    with fragment.open(encoding="utf-8", newline="") as source:
                        for row in csv.reader(source):
                            if next(reader, None) != row:
                                return False
                if next(reader, None) is not None:
                    return False
            with paths[1].open(encoding="utf-8", newline="") as handle:
                reader = csv.reader(handle)
                expected = ([str(row[key]) for key in scan.SUMMARY_FIELDS] for row in summaries)
                return (next(reader, None) == scan.SUMMARY_FIELDS and
                        all(a == b for a, b in itertools.zip_longest(reader, expected)))
        except (OSError, ValueError, IndexError):
            return False
    paths = checkpoint(context, "tables", merged_recipe, produce, validate, context.shared_recipe is not None)
    json_unit(context, "cenp-b-index", "cenp_b_analysis.json", {"contract": CONTRACT,
        "assembly": settings(config)["assembly"], "coordinate_system": scan.COORDINATES,
        "motif": scan.MOTIF, "strand": "both", "chromosomes": [r["scan_name"] for r in records],
        "total_sites": sum(row["Total_Sites"] for row in summaries),
        "tables": [{"family": kind, "location": location_for(path, context.runner.root, context.runner.cache)}
                   for kind, path in zip(("sites", "summary"), paths)]})


def finish_candidates(context, config, receipt):
    atomic_json(context.runner.path("cenp_b_analysis.json"), manifest(context, receipt, "cenp_b_analysis.json"))


def hide_disabled_candidates(context, config, receipt):
    target = context.runner.path("cenp_b_analysis.json")
    if not config["optional_analyses"]["cenp_b"] and target.is_file() and read_json(target).get("contract") == CONTRACT:
        target.unlink()
