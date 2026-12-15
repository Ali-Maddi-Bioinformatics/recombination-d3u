"""M4 adapters preserving the legacy D3U extraction and table conventions.

Legacy end()+1 coordinates are intentional. Colony code is preserved in
legacy/colonies.py; migrated colony fields/calls below are commented, not deleted.
"""

import csv
import re
import time
from contextlib import nullcontext

from recombination.core.pipeline_runner import Context, StageError, atomic_json, digest, read_json
from recombination.core.artifact_refs import location_for, resolve_location
from recombination.config.run_config import validate_motifs
from recombination.reference.reference_io import fasta_parts
from recombination.reference.reference_preparation import parent_manifest, json_unit
from recombination.reference.reference_sources import canonical_assembly, is_human
# from recombination.legacy.colonies import calculate_colonies

CONTRACT = "legacy-d3u-v1-no-colony"
COLUMNS = ["Core", "Repeat", "STR", "Sequence", "Start_Locus", "End_Locus",
           "Chromosome_Name", "Link_to_Location"]
# COLUMNS += ["Distance_from_previous", "Distance_to_next",
#             "Colony_Index", "Colony_Member_Count", "Colony_Type"]


def settings(config):
    # Motif order affects legacy row construction; retain it in the identity.
    return {"motifs": validate_motifs(config["motifs"]), "contract": CONTRACT,
            "link_assembly": link_assembly(config), "browser_links": "ucsc-inclusive-match-v2",
            "implementation": method_fingerprint_for_adapter()}


def link_assembly(config):
    reference = config["reference"]
    assembly = canonical_assembly(reference["assembly"])
    return assembly if is_human(reference["species"]) and assembly in {"hs1", "hg38"} else ""


def browser_prefix(chromosome, assembly):
    assembly = canonical_assembly(assembly)
    if assembly not in {"hs1", "hg38"}:
        return ""
    name = chromosome.split("_")[0]
    suffix = name[3:]
    name = "chr" + (str(int(suffix)) if suffix.isdigit() else suffix)
    return "https://genome.ucsc.edu/cgi-bin/hgTracks?db=%s&position=%s:" % (assembly, name)


def method_fingerprint_for_adapter():
    import hashlib
    from pathlib import Path
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def standard_name(name):
    """Keep utilities.standard_name's chr1 -> chr01 behavior exactly."""
    match = re.match(r"(.*?)(\d+)", name)
    if match and len(match.group(2)) < 2:
        return match.group(1) + "0" + match.group(2)
    return name


def pattern_matches(sequence, core, chromosome, motif, progress, activity_scope):
    reason = "Scanning %s for %s (legacy non-overlapping search)" % (chromosome, motif)
    with activity_scope() if activity_scope else nullcontext():
        if progress:
            progress(reason, 0, None, "matches", True)
        last, count = time.monotonic(), 0
        for match in re.finditer(core * 3, sequence, re.IGNORECASE):
            yield match
            count += 1
            if progress and time.monotonic() - last >= 2:
                progress(reason, count, None, "matches")
                last = time.monotonic()
        if progress:
            progress(reason, count, None, "matches", True)


def scan_sequence(sequence, chromosome, motifs, progress=None, activity_scope=None, *, assembly="hs1"):
    """One chromosome, same per-pattern regex and pandas sort as colonies.py."""
    import pandas as pd
    rows = []
    prefix = browser_prefix(chromosome, assembly)
    for motif in validate_motifs(motifs):
        core, repeat = motif[1:3], 3
        for match in pattern_matches(sequence, core, chromosome, motif, progress, activity_scope):
            rows.append({
                "Core": match.group(0)[:len(core)], "Repeat": repeat, "STR": motif,
                "Sequence": match.group(0), "Start_Locus": match.start() + 1,
                "End_Locus": match.end() + 1,
                "Chromosome_Name": standard_name(chromosome.split("_")[0]),
                "Link_to_Location":
                    # UCSC position is 1-based inclusive; the legacy table End stays end()+1.
                    ("%s%d-%d" % (prefix, match.start() + 1, match.end())) if prefix else "",
                # "Distance_from_previous": "",
                # "Distance_to_next": "",
                # "Colony_Index": "",
                # "Colony_Member_Count": 0,
                # "Colony_Type": "",
            })
    frame = pd.DataFrame(rows, columns=COLUMNS)
    frame.sort_values(by="Start_Locus", ascending=True, inplace=True)
    return frame


def valid_table(path, motifs, chromosome=None, length=None):
    """Validate complete ordered legacy rows, not just a CSV header."""
    try:
        previous = -1
        with path.open(newline="", encoding="utf-8") as source:
            reader = csv.DictReader(source)
            if reader.fieldnames != COLUMNS:
                return False
            for row in reader:
                start, end = int(row["Start_Locus"]), int(row["End_Locus"])
                motif, sequence = row["STR"], row["Sequence"]
                if (motif not in motifs or int(row["Repeat"]) != 3 or len(sequence) != 6
                        or sequence.upper() != motif[1:3] * 3 or row["Core"] != sequence[:2]
                        or start < 1 or end - start != 6 or start < previous
                        or (length is not None and end > length + 1)
                        or (chromosome is not None and row["Chromosome_Name"] != standard_name(chromosome))):
                    return False
                previous = start
        return True
    except (OSError, ValueError, TypeError, KeyError):
        return False


def identity(context, path):
    if context.runner.cache.root in path.parents:
        return context.runner.artifact(path)["sha256"]
    return context.runner.checksum(path)


def checkpoint(context, name, recipe, producer, validator):
    """Content-keyed private units also survive unrelated chromosome changes."""
    child = Context(context.runner, context.stage, digest(recipe))
    paths = child.unit(name, producer, validator,
                       shared=recipe if context.shared_recipe is not None else False)
    context.artifacts.extend(child.artifacts)
    context.units.update(child.units)
    return paths


def extract(context, config):
    motifs = validate_motifs(config["motifs"])
    records = parent_manifest(context, "S02", "sequences.json")["chromosomes"]
    index = []
    context.progress("Extracted D3U chromosomes", 0, len(records), "chromosomes", True)
    for number, record in enumerate(records, 1):
        name = record["chromosome"]
        path = resolve_location(record["path"], context.runner.root, context.runner.cache)
        recipe = {"role": "d3u-chromosome", "source": identity(context, path),
                  "chromosome": name, **settings(config)}

        def produce(folder):
            with context.runner.progress_lifecycle.scope():
                sequence = read_sequence(context, path, record)
            frame = scan_sequence(sequence, name, motifs, context.progress,
                                  activity_scope=context.runner.progress_lifecycle.scope, assembly=link_assembly(config))
            context.progress("Writing and validating D3U occurrences for " + name, force=True)
            filename = name + ".csv"
            frame.to_csv(folder / filename, index=False)
            return [filename]

        paths = checkpoint(context, "extract-" + name, recipe, produce,
                           lambda paths: valid_table(paths[0], motifs, name, record["length"]))
        index.append({"chromosome": name, "length": record["length"],
                      "table": location_for(paths[0], context.runner.root, context.runner.cache)})
        context.progress("Extracted D3U chromosomes", number, len(records), "chromosomes", True)
    json_unit(context, "occurrence-index", "occurrences.json",
              {"contract": CONTRACT, "motifs": motifs, "chromosomes": index})


def read_sequence(context, path, record):
    chunks, length, headers = [], 0, 0
    with path.open("rb") as source:
        for kind, value in fasta_parts(source):
            if kind == "header":
                headers += 1
            else:
                chunks.append(value.decode("ascii"))
                length += len(value)
                context.progress("Reading prepared chromosome " + record["chromosome"],
                                 length, record["length"], "bases")
    if headers != 1 or length != record["length"]:
        raise StageError("Prepared chromosome content disagrees with its sequence index.")
    return "".join(chunks)


def groups(motifs):
    individuals = sorted(motifs)
    pairs = sorted({"-".join(sorted((motif, "(" + motif[1:3][::-1] + ")3")))
                    for motif in individuals})
    return individuals, pairs


def chromosome_maps(frame, motifs, chromosome_name=""):
    """Legacy filtering, orientation concatenation and repeated coordinate sorts."""
    import pandas as pd
    individuals, pairs = groups(motifs)
    result = {}
    for motif in individuals:
        filtered = frame[frame["STR"].str.upper() == motif].copy()
        filtered.sort_values(by="Start_Locus", ascending=True, inplace=True)
        # calculate_colonies(filtered, motif, chromosome_name)
        result[motif] = filtered
    for pair in pairs:
        first, second = pair.split("-")
        merged = pd.concat([result.get(first, pd.DataFrame(columns=COLUMNS)),
                            result.get(second, pd.DataFrame(columns=COLUMNS))], ignore_index=True)
        merged.sort_values(by="Start_Locus", ascending=True, inplace=True)
        # calculate_colonies(merged, pair, chromosome_name)
        result[pair] = merged
    return result


def build_maps(context, config):
    import pandas as pd
    data = parent_manifest(context, "S04", "occurrences.json")
    motifs = data["motifs"]
    individuals, pairs = groups(motifs)
    integrated = {key: [] for key in individuals + pairs}
    tables, summaries = [], []
    records = data["chromosomes"]
    for number, record in enumerate(records, 1):
        name, label = record["chromosome"], standard_name(record["chromosome"])
        source = resolve_location(record["table"], context.runner.root, context.runner.cache)
        recipe = {"role": "d3u-maps", "source": identity(context, source),
                  "chromosome": name, **settings(config)}

        def produce(folder):
            context.progress("Building and validating individual/paired maps for " + name, force=True)
            frame = pd.read_csv(source)
            maps = chromosome_maps(frame, motifs, label)
            names, counts = [], {}
            for key, table in maps.items():
                filename = (label + "_D3Us_" + key + ".csv" if key in individuals
                            else "Human_" + label + "_D3Us_" + key + "_Map_Result.csv")
                table.to_csv(folder / filename, index=False)
                counts[key] = len(table)
                names.append(filename)
            atomic_json(folder / "maps.json", {"counts": counts})
            return names + ["maps.json"]

        paths = checkpoint(context, "maps-" + name, recipe, produce,
                           lambda paths: all(valid_table(path, motifs, name, record["length"])
                                             for path in paths if path.suffix == ".csv")
                           and len(paths) == len(individuals) + len(pairs) + 1)
        counts = read_json(next(path for path in paths if path.name == "maps.json"))["counts"]
        for key in integrated:
            filename = (label + "_D3Us_" + key + ".csv" if key in individuals
                        else "Human_" + label + "_D3Us_" + key + "_Map_Result.csv")
            path = next(path for path in paths if path.name == filename)
            location = location_for(path, context.runner.root, context.runner.cache)
            integrated[key].append(location)
            tables.append({"family": "individual" if key in individuals else "paired",
                           "chromosome": name, "signal": key, "location": location})
            summaries.append({"Chromosome_Name": label, "Signal": key, "Count": counts[key]})
        context.progress("Built chromosome D3U maps", number, len(records), "chromosomes", True)
    for number, (key, locations) in enumerate(integrated.items(), 1):
        sources = [resolve_location(value, context.runner.root, context.runner.cache) for value in locations]
        recipe = {"role": "d3u-integrated", "sources": [identity(context, path) for path in sources],
                  "signal": key, **settings(config)}

        def produce(folder):
            context.progress("Writing and validating integrated D3U map " + key, force=True)
            filename = "Human_Integrated_D3Us_" + key + "_Map_Result.csv"
            with (folder / filename).open("w", newline="", encoding="utf-8") as target:
                writer = csv.writer(target, lineterminator="\n")
                writer.writerow(COLUMNS)
                for source in sources:
                    with source.open(newline="", encoding="utf-8") as handle:
                        reader = csv.reader(handle)
                        next(reader)
                        writer.writerows(reader)
            return [filename]

        paths = checkpoint(context, "integrated-" + digest(key)[:16], recipe, produce,
                           lambda paths: integrated_valid(paths[0], motifs))
        tables.append({"family": "integrated", "signal": key,
                       "location": location_for(paths[0], context.runner.root, context.runner.cache)})
        context.progress("Built integrated D3U maps", number, len(integrated), "tables", True)
    for record in records:
        tables.append({"family": "occurrences", "chromosome": record["chromosome"], "location": record["table"]})
    json_unit(context, "d3u-map-index", "d3u_maps.json",
              {"contract": CONTRACT, "motifs": motifs, "tables": tables, "counts": summaries})


def integrated_valid(path, motifs):
    # Integrated rows retain chromosome order; coordinate order restarts per chr.
    try:
        with path.open(newline="", encoding="utf-8") as source:
            reader = csv.DictReader(source)
            if reader.fieldnames != COLUMNS:
                return False
            return all(row["STR"] in motifs and int(row["End_Locus"]) - int(row["Start_Locus"]) == 6
                       for row in reader)
    except (OSError, ValueError, TypeError, KeyError):
        return False


def finish_maps(context, config, receipt):
    from recombination.reference.reference_preparation import manifest
    target = context.runner.path("d3u_tables.json")
    if config["outputs"]["d3u_tables"]:
        atomic_json(target, manifest(context, receipt, "d3u_maps.json"))
        context.progress("D3U table index: " + config["paths"]["output_dir"] + "/d3u_tables.json", force=True)
    else:
        hide_unrequested_exports(context, config, receipt)


def hide_unrequested_exports(context, config, receipt):
    """S00 also removes this export when all D3U branches are disabled."""
    target = context.runner.path("d3u_tables.json")
    if not config["outputs"]["d3u_tables"] and target.is_file() and read_json(target).get("contract") == CONTRACT:
        target.unlink()  # Remove only this adapter's own export index.
