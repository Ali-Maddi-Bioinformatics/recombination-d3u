"""M3 adapters: acquisition, chromosome FASTA preparation and reference checks."""

import copy
import csv
import gzip
import hashlib
import json
import os
import shutil
import uuid
import zipfile
from pathlib import Path
from urllib.parse import urlsplit

from recombination.core.path_utils import contained_path, to_relative
from recombination.core.pipeline_runner import Blocked, StageError, atomic_json, digest, read_json
from recombination.reference.reference_io import (download, canonical_name, sequence_files, sequence_streams,
                          fasta_parts, fasta_header_valid, read_lengths, read_cytobands, BLOCK, hs1_local_source)
from recombination.reference.reference_sources import identify_reference, canonical_assembly, is_human, ASSEMBLIES
from recombination.config.run_config import record_prepared_reference, load_config
from recombination.core.artifact_refs import resolve_location, location_for
from recombination.core.shared_cache import reference as cache_reference
from recombination.core.chromosome_progress import ChromosomeProgress
from recombination.reference.cache_policy import source_recipe, profile, method_fingerprint, DEMO_FASTA, DEMO_BANDS


def original_asset(config, asset):
    """Follow only the history chain leading to the *current* selected artifact."""
    value = copy.deepcopy(config["reference"][asset])
    for record in reversed(config["reference"].get("history", [])):
        if record["asset"] == asset and record["current"] == value:
            value = copy.deepcopy(record["previous"])
    if isinstance(value, str):
        value = {"kind": "local", "location": value}
    if value is None:
        value = {"kind": "calculate" if asset == "chromosome_sizes" else "deferred", "location": None}
    return value


def acquisition_settings(config):
    return {"species": config["reference"]["species"], "assembly": config["reference"]["assembly"],
            "verification": config["reference"].get("verification", {}),
            **{asset: original_asset(config, asset) for asset in ("source", "chromosome_sizes", "cytobands")}}


def genome_settings(config):
    settings = acquisition_settings(config)
    return {key: value for key, value in settings.items() if key not in ("chromosome_sizes", "cytobands")}


def local_inputs(config, root, assets=("source", "chromosome_sizes", "cytobands")):
    result = []
    for asset in assets:
        value = original_asset(config, asset)
        if value["kind"] in ("url", "calculate", "deferred"):
            continue
        if cache_reference(value["location"]):
            from recombination.core.shared_cache import SharedCache
            cache = SharedCache(Path(root).parent)
            path = cache.resolve(value["location"])
            files = sequence_files(path, path.parent) if asset == "source" else [path]
            result.extend(cache.for_path(p) for p in files)
            continue
        path = contained_path(value["location"], root)
        if not path.exists():
            raise Blocked("A selected local reference is missing; supply it inside this run and rerun.")
        files = sequence_files(path, root) if asset == "source" else [path]
        if asset == "source":
            folder = path if path.is_dir() else path.parent
            files += [contained_path(to_relative(report, root), root) for report in folder.glob("*assembly_report.txt")
                      if report.is_file()]
        result.extend(to_relative(p, root) for p in files)
    # Stable deduplication also supports structured cache references.
    return list({digest(value): value for value in result}.values())


def manifest(context, receipt, name):
    matches = [a for a in receipt["artifacts"] if context.runner.artifact_name(a) == name]
    if len(matches) != 1:
        raise StageError("Reference stage manifest is missing or ambiguous.")
    return read_json(context.runner.resolve_artifact(matches[0]))


def parent_manifest(context, stage, name):
    record = context.runner.state["stages"][stage]
    return manifest(context, {"artifacts": record["artifacts"]}, name)


def json_unit(context, unit, filename, data):
    def produce(folder):
        atomic_json(folder / filename, data)
        return [filename]
    context.unit(unit, produce, lambda paths: read_json(paths[0]) == data)


def check_identity(config, source, root, context):
    detected = identify_reference(source, root / "input.json")
    for field in ("species", "assembly"):
        selected = config["reference"][field]
        reported = detected.get(field)
        if not reported:
            continue
        normalize = canonical_assembly if field == "assembly" else lambda value: value.strip().casefold()
        if normalize(selected) != normalize(reported):
            review = config["reference"].get("verification", {}).get(field, {})
            if not (review.get("status") == "user_override" and
                    normalize(review.get("selected", "")) == normalize(selected) and
                    normalize(review.get("reported", "")) == normalize(reported)):
                raise Blocked("Reference %s disagrees with available metadata; review this identity mismatch before continuing." % field)
            context.progress("Using the explicitly reviewed reference identity override", force=True)
    if not detected:
        context.progress("Reference identity is not independently verified; sequence/annotation compatibility will be checked", force=True)


def acquire(context, config):
    root = context.runner.root
    source = original_asset(config, "source")
    check_identity(config, source, root, context)
    result = acquire_assets(context, config, ("source",))
    json_unit(context, "acquisition-index", "acquisition.json", result)


def acquire_assets(context, config, assets):
    root = context.runner.root
    result = {}
    for asset in assets:
        value = original_asset(config, asset)
        if value["kind"] in ("calculate", "deferred"):
            result[asset] = value
            continue
        if value["kind"] != "url":
            path = resolve_location(value["location"], root, context.runner.cache)
            if asset == "source":
                for sequence in sequence_files(path, path.parent if cache_reference(value["location"]) else root):
                    if not fasta_header_valid(sequence):
                        raise StageError("A selected genome file does not have a supported FASTA header.")
            elif asset == "chromosome_sizes":
                read_lengths(path, config["reference"]["species"])
            else:
                read_cytobands(path, config["reference"]["species"], config["reference"]["assembly"],
                              review=config["reference"].get("verification", {}).get("assembly"))
            shared_recipe = source_recipe(context, config, asset)
            if shared_recipe:
                def copy_source(folder, path=path, asset=asset):
                    name = "genome.fa.gz" if asset == "source" else asset + ".txt"
                    if asset == "source" and profile(config, root)["assembly"] == "synthetic-M3":
                        (folder / name).write_bytes(gzip.compress(DEMO_FASTA, mtime=0))
                    elif asset == "cytobands" and profile(config, root)["assembly"] == "synthetic-M3":
                        (folder / name).write_bytes(DEMO_BANDS)
                    else:
                        shutil.copyfile(path, folder / name)
                    return [name]
                paths = context.unit("acquire-" + asset.replace("_", "-"), copy_source,
                                     lambda files: files[0].is_file(), shared=shared_recipe)
                result[asset] = {"kind": "fasta" if asset == "source" else "local",
                                 "location": location_for(paths[0], root, context.runner.cache), "origin": value}
            else:
                result[asset] = value
            continue
        url = value["location"]
        key = digest({"url": url})
        partial = contained_path("input/genome/.downloads/%s.part" % key, root)
        expected_md5 = None
        if asset == "source" and hs1_local_source(url) is None and any(url == known["genome"] for known in ASSEMBLIES.values()):
            checksum_url = url.rsplit("/", 1)[0] + "/md5sum.txt"

            def checksum_producer(folder):
                target = (context.runner.cache.path("work/transfers/%s.md5.part" % key) if source_recipe(context, config, asset)
                          else contained_path("input/genome/.downloads/%s.md5.part" % key, root))
                download(checksum_url, target, lambda *args: context.progress("Obtaining provider checksum", force=True),
                         max_bytes=1024 * 1024)
                os.replace(target, folder / "provider_md5sum.txt")
                return ["provider_md5sum.txt"]

            def checksum_validator(paths):
                return bool(provider_md5(paths[0], url))

            checksum_paths = context.unit("provider-checksum", checksum_producer, checksum_validator,
                shared=({"role": "provider-checksum", "source": source_recipe(context, config, asset)}
                        if source_recipe(context, config, asset) else False))
            expected_md5 = provider_md5(checksum_paths[0], url)
        shared_recipe = source_recipe(context, config, asset, checksum=expected_md5)
        if shared_recipe:
            partial = context.runner.cache.path("work/transfers/%s.part" % key)

        def produce(folder, url=url, asset=asset, partial=partial, expected_md5=expected_md5):
            download(url, partial, lambda reason, done=None, total=None, unit="", force=False:
                     context.progress(asset + ": " + reason, done, total, unit, force),
                     max_bytes=None if asset == "source" else 64 * BLOCK)
            if expected_md5 is not None:
                checksum = hashlib.md5()
                done, size = 0, partial.stat().st_size
                with partial.open("rb") as handle:
                    for block in iter(lambda: handle.read(4 * BLOCK), b""):
                        checksum.update(block)
                        done += len(block)
                        context.progress("Comparing downloaded genome with provider MD5", done, size, "bytes")
                if checksum.hexdigest() != expected_md5:
                    # A complete but corrupt file cannot be fixed by appending bytes.
                    partial.unlink()
                    raise StageError("Downloaded genome disagrees with the provider checksum; rerun for a fresh download.")
            with partial.open("rb") as probe:
                magic = probe.read(4)
            suffix = ".zip" if magic.startswith(b"PK") else ".gz" if magic.startswith(b"\x1f\x8b") else ""
            name = ("genome.fa" if asset == "source" else asset + ".txt") + suffix
            os.replace(partial, folder / name)
            return [name]

        def validate(paths, asset=asset):
            if asset == "source":
                return fasta_header_valid(paths[0])
            if asset == "chromosome_sizes":
                return bool(read_lengths(paths[0], config["reference"]["species"]))
            return bool(read_cytobands(paths[0], config["reference"]["species"], config["reference"]["assembly"],
                                      review=config["reference"].get("verification", {}).get("assembly")))

        files = context.unit("acquire-" + asset.replace("_", "-"), produce, validate, shared=shared_recipe)
        result[asset] = {"kind": "fasta" if asset == "source" else "local",
                         "location": location_for(files[0], root, context.runner.cache), "origin": value}
    return result


def provider_md5(path, url):
    import re
    name = urlsplit(url).path.rsplit("/", 1)[-1]
    for line in path.read_text(encoding="ascii").splitlines():
        columns = line.split()
        if len(columns) == 2 and columns[1].lstrip("*").removeprefix("./") == name and re.fullmatch(r"[0-9a-fA-F]{32}", columns[0]):
            return columns[0].lower()
    return None


def linked_copy(context, source, destination):
    with context.runner.progress_lifecycle.scope():
        return _linked_copy(context, source, destination)


def _linked_copy(context, source, destination):
    """Run-local views of newly generated files, with no second genome-sized copy."""
    root = context.runner.root
    destination = contained_path(to_relative(destination, root), root)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and context.runner.checksum(source) == context.runner.checksum(destination):
        return
    temporary = destination.with_name(".publish-" + uuid.uuid4().hex)
    copying, size = False, source.stat().st_size
    try:
        try:
            if root not in source.parents:
                raise OSError("Shared data requires a private copy before editing.")
            os.link(source, temporary)
        except OSError:
            copying = True
            with source.open("rb") as original, temporary.open("xb") as target:
                done, size = 0, source.stat().st_size
                while True:
                    block = original.read(4 * BLOCK)
                    if not block:
                        break
                    target.write(block)
                    done += len(block)
                    context.progress("Publishing prepared reference", done, size, "bytes")
                target.flush()
                os.fsync(target.fileno())
        os.replace(temporary, destination)
    except BaseException:
        if copying and temporary.exists():
            context.progress("Publishing prepared reference", temporary.stat().st_size, size, "bytes", True)
        raise
    finally:
        if temporary.exists():
            temporary.unlink()


def finish_acquisition(context, config, receipt):
    assets = manifest(context, receipt, "acquisition.json")
    for asset, value in assets.items():
        if "origin" not in value:
            continue
        source = resolve_location(value["location"], context.runner.root, context.runner.cache)
        if cache_reference(value["location"]):
            current = load_config(context.runner.config_path)["reference"][asset]
            target = {"kind": value["kind"], "location": value["location"]}
            if current == original_asset(config, asset) or current == target:
                record_prepared_reference(context.runner.config_path, asset, value["location"], kind=value["kind"],
                                          validator=lambda path: path.is_file())
            continue
        name = "%s-%s%s" % (asset, context.signature[:16], "".join(source.suffixes))
        destination = contained_path("input/genome/" + name, context.runner.root)
        linked_copy(context, source, destination)
        relative = to_relative(destination, context.runner.root)
        atomic_json(destination.with_name(destination.name + ".source.json"), {
            "origin": value["origin"], "sha256": context.runner.checksum(source),
            "source": value["location"], "identity_status": "provider_metadata_or_manual_review"})
        current = load_config(context.runner.config_path)["reference"][asset]
        target = {"kind": value["kind"], "location": relative}
        # A later preparation already pointing to S02/S03 must not be rewound.
        if current == original_asset(config, asset) or current == target:
            record_prepared_reference(context.runner.config_path, asset, relative, kind=value["kind"],
                                      validator=lambda path: path.is_file() and path.stat().st_size == source.stat().st_size)


def prepare_sequences(context, config):
    selected_profile = profile(config, context.runner.root)
    recipes = {}
    if selected_profile:
        acquired = parent_manifest(context, "S01", "acquisition.json")["source"]
        source = resolve_location(acquired["location"], context.runner.root, context.runner.cache)
        identity = context.runner.artifact(source)["sha256"]
        method = method_fingerprint(context.stage)
        recipes = {canonical_name(name, config["reference"]["species"]):
                   {"role": "chromosome", "profile": selected_profile["id"],
                    "source_sha256": identity, "chromosome": canonical_name(name, config["reference"]["species"]),
                    "method": method} for name in config["chromosomes"]}
    candidates = sum(context.runner.cache.candidate(recipe) for recipe in recipes.values())
    batch = ChromosomeProgress(context, len(config["chromosomes"]), candidates)
    with batch.reporting():
        _prepare_sequences(context, config, batch, recipes)


def _prepare_sequences(context, config, batch, recipes):
    acquired = parent_manifest(context, "S01", "acquisition.json")["source"]
    source = resolve_location(acquired["location"], context.runner.root, context.runner.cache)
    species = config["reference"]["species"]
    selected = [canonical_name(name, species) for name in config["chromosomes"]]
    selected_set, seen, result = set(selected), set(), {}
    files = sequence_files(source, source.parent if cache_reference(acquired["location"]) else context.runner.root)
    for file_number, path in enumerate(files, 1):
        context.progress("Reading genome file %d of %d" % (file_number, len(files)), force=True)
        try:
            with sequence_streams(path) as streams:
                for opener, _ in streams:
                    with opener() as handle:
                        parts = iter(fasta_parts(handle))
                        pending = next(parts, None)
                        while pending is not None:
                            kind, raw_name = pending
                            if kind != "header":
                                raise StageError("Invalid FASTA record boundary.")
                            name = canonical_name(raw_name, species)
                            if name in seen:
                                raise StageError("Duplicate FASTA sequence identifier or chromosome alias was found.")
                            seen.add(name)
                            pending = None
                            length = 0
                            consumed = False

                            def consume(target=None):
                                nonlocal pending, length, consumed
                                consumed = True
                                for kind, value in parts:
                                    if kind == "header":
                                        pending = (kind, value)
                                        break
                                    length += len(value)
                                    if target is not None:
                                        target.write(value + b"\n")
                                    context.progress("Validating sequence " + name, length, None, "bases")
                                if not length:
                                    raise StageError("An empty FASTA sequence was found.")

                            if name not in selected_set:
                                consume()
                                continue

                            batch.start_item(name)

                            def produce(folder):
                                with (folder / (name + ".fa")).open("wb") as target:
                                    target.write((">" + name + "\n").encode("ascii"))
                                    consume(target)
                                atomic_json(folder / "sequence.json", {"chromosome": name, "length": length,
                                                                          "original_identifier": raw_name,
                                                                          "soft_masking": "preserved"})
                                return [name + ".fa", "sequence.json"]

                            def validate(paths):
                                metadata = next((p for p in paths if p.name == "sequence.json"), None)
                                fasta = next((p for p in paths if p.name.endswith(".fa")), None)
                                return (metadata is not None and fasta is not None and
                                        read_json(metadata)["chromosome"] == name and
                                        read_json(metadata)["length"] > 0 and fasta_header_valid(fasta))

                            recipe = recipes.get(name, False)
                            paths = context.unit("sequence-" + digest(name)[:24], produce, validate, shared=recipe)
                            if not consumed:
                                consume()  # Advance compressed streams past a checkpoint already completed.
                            metadata = read_json(next(p for p in paths if p.name == "sequence.json"))
                            if metadata["length"] != length:
                                raise StageError("Checkpoint length disagrees with the source sequence.")
                            fasta = next(p for p in paths if p.name.endswith(".fa"))
                            result[name] = {**metadata, "path": location_for(fasta, context.runner.root, context.runner.cache)}
                            batch.item_done()
        except (gzip.BadGzipFile, EOFError, zipfile.BadZipFile, UnicodeError):
            raise StageError("Genome archive is corrupt or truncated; replace the affected input and rerun.") from None
    missing = selected_set - set(result)
    if missing:
        raise Blocked("Requested chromosomes are absent from FASTA: " + ", ".join(sorted(missing)))
    json_unit(context, "sequence-index", "sequences.json", {"chromosomes": [result[name] for name in selected],
              "records_seen": len(seen), "unselected_records": len(seen) - len(selected)})


def finish_sequences(context, config, receipt):
    data = manifest(context, receipt, "sequences.json")
    if context.shared_recipe is not None and data["chromosomes"] and all(cache_reference(record["path"]) for record in data["chromosomes"]):
        recipe = {"role": "chromosome-directory", "members": data["chromosomes"]}
        location = context.runner.cache.collection(recipe, {
            record["chromosome"] + ".fa": resolve_location(record["path"], context.runner.root, context.runner.cache)
            for record in data["chromosomes"]})
        record_prepared_reference(context.runner.config_path, "source", location, kind="chromosome_directory",
                                  validator=lambda path: path.is_dir())
        return
    folder = contained_path("input/genome/chromosomes-" + context.signature[:16], context.runner.root)
    folder.mkdir(parents=True, exist_ok=True)
    for record in data["chromosomes"]:
        linked_copy(context, resolve_location(record["path"], context.runner.root, context.runner.cache), folder / (record["chromosome"] + ".fa"))
    atomic_json(folder / ".prepared.json", {"stage_signature": context.signature, "chromosomes": data["chromosomes"]})
    expected_names = {record["chromosome"] + ".fa" for record in data["chromosomes"]}
    if {p.name for p in folder.iterdir() if p.name.endswith(".fa")} != expected_names:
        raise StageError("Prepared chromosome folder contains unexpected FASTA files.")
    record_prepared_reference(context.runner.config_path, "source", folder, kind="chromosome_directory",
                              validator=lambda path: all((path / name).is_file() for name in expected_names))


def prepare_annotations(context, config):
    acquired = acquire_assets(context, config, ("chromosome_sizes", "cytobands"))
    sequences = parent_manifest(context, "S02", "sequences.json")["chromosomes"]
    species, assembly = config["reference"]["species"], config["reference"]["assembly"]
    if context.shared_recipe is not None:
        species, assembly = "Homo sapiens", canonical_assembly(assembly)
    observed = {record["chromosome"]: record["length"] for record in sequences}
    asset = acquired["chromosome_sizes"]
    supplied = (read_lengths(resolve_location(asset["location"], context.runner.root, context.runner.cache), species)
                if asset["kind"] not in ("calculate", "deferred") else dict(observed))
    for name, length in observed.items():
        if supplied.get(name) != length:
            raise StageError("Chromosome-length reference disagrees with the prepared FASTA for " + name + ".")
    asset = acquired["cytobands"]
    if asset["kind"] == "deferred":
        raise Blocked("Cytobands were deferred. Supply an assembly-compatible cytoband file or URL in input.json and rerun.")
    bands = read_cytobands(resolve_location(asset["location"], context.runner.root, context.runner.cache), species, assembly,
                          review=config["reference"].get("verification", {}).get("assembly"))
    selected = [row for row in bands if row[0] in observed]
    for name, start, end, _, _ in bands:
        if name in supplied and end > supplied[name]:
            raise StageError("Cytoband coordinates exceed the reference length for " + name + ".")
    for name in observed:
        if name != "chrM" and not any(row[0] == name for row in selected):
            raise StageError("Cytoband annotations are missing for selected chromosome " + name + ".")
    notes = []
    if "chrM" in observed and not any(row[0] == "chrM" for row in selected):
        notes.append("chrM has no cytoband/centromere annotation; no centromere is inferred for it.")
    no_acen = [name for name in observed if name != "chrM" and not any(r[0] == name and r[4] == "acen" for r in selected)]
    if no_acen:
        notes.append("No acen boundaries supplied for: " + ", ".join(no_acen) + "; centromere-related annotations remain unavailable.")
    for note in notes:
        context.progress(note, force=True)

    def produce(folder):
        with (folder / "chromosome_lengths.csv").open("w", encoding="utf-8", newline="") as target:
            writer = csv.writer(target)
            writer.writerow(["Chromosome", "Size"])
            writer.writerows(observed.items())
        with (folder / "cytobands.tsv").open("w", encoding="utf-8", newline="") as target:
            csv.writer(target, delimiter="\t", lineterminator="\n").writerows(selected)
        atomic_json(folder / "reference_report.json", {
            "species": species, "assembly": assembly, "chromosome_count": len(observed),
            "total_selected_bases": sum(observed.values()), "lengths_match": True,
            "coordinate_convention": "0-based half-open", "notes": notes,
            "identity_limit": "Provider/local metadata and length/coordinate compatibility; not proof of biological identity."})
        return ["chromosome_lengths.csv", "cytobands.tsv", "reference_report.json"]

    def validate(paths):
        lengths = next(p for p in paths if p.name == "chromosome_lengths.csv")
        cytobands = next(p for p in paths if p.name == "cytobands.tsv")
        return read_lengths(lengths, species) == observed and read_cytobands(cytobands, species, assembly, allow_empty=not selected) == selected

    context.unit("reference-annotations", produce, validate)
    context.progress("Reference compatibility checks complete", len(observed), len(observed), "chromosomes", True)


def finish_annotations(context, config, receipt):
    for asset, name in (("chromosome_sizes", "chromosome_lengths.csv"), ("cytobands", "cytobands.tsv")):
        paths = [context.runner.resolve_artifact(a) for a in receipt["artifacts"] if context.runner.artifact_name(a) == name]
        if len(paths) != 1:
            raise StageError("Prepared annotation artifact is missing or ambiguous.")
        validator = ((lambda path: bool(read_lengths(path, config["reference"]["species"]))) if asset == "chromosome_sizes"
                     else (lambda path: isinstance(read_cytobands(path, config["reference"]["species"], config["reference"]["assembly"],
                                         allow_empty=all(canonical_name(c, config["reference"]["species"]) == "chrM" for c in config["chromosomes"])), list)))
        record_prepared_reference(context.runner.config_path, asset,
                                  location_for(paths[0], context.runner.root, context.runner.cache), validator=validator)
