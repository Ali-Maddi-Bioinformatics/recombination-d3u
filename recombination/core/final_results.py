"""S11 run-local delivery index and English guide; no scientific recomputation."""

import copy
import hashlib
import json
import os
import platform
import tempfile
from importlib.metadata import version, PackageNotFoundError
from pathlib import Path

from recombination.core.pipeline_runner import Context, StageError, atomic_json, read_json, digest
from recombination.core import deliverable_validation as validation
from recombination.core.artifact_refs import display_location
from recombination.core.path_utils import to_relative
from recombination.config.run_config import execution_settings, PARALLEL_STAGES
from recombination.reference.reference_sources import canonical_assembly

CONTRACT = "requested-deliverables-v1"


def method_id():
    return {"contract": CONTRACT,
            "implementation": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "validation": hashlib.sha256(Path(validation.__file__).read_bytes()).hexdigest()}


def settings(config):
    return {**method_id(), "configuration": copy.deepcopy(config)}


def runtime_settings(runner, config):
    from recombination.core.cpu_resources import cpu_capacity
    execution = execution_settings(config, runner.execution_overrides)
    return {"execution": execution,
            "effective_stage_limits": {stage: min(execution["max_workers"], execution["stage_workers"].get(stage, execution["max_workers"]))
                                       for stage in PARALLEL_STAGES},
            "overrides": {k: v for k, v in runner.execution_overrides.items() if v is not None},
            "available_logical_cpus": cpu_capacity(), "verify_inputs": runner.verify_inputs,
            "software": software()}


def software():
    result = {"python": platform.python_version()}
    for package in ("pandas", "numpy", "scipy", "matplotlib", "pycirclize", "Pillow"):
        try:
            result[package] = version(package)
        except PackageNotFoundError:
            result[package] = "Not installed"
    return result


def checkpoint(context, name, recipe, producer, validator):
    child = Context(context.runner, context.stage, digest(recipe))
    paths = child.unit(name, producer, validator, shared=False)
    context.artifacts.extend(child.artifacts)
    context.units.update(child.units)
    return paths


def atomic_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, prefix=".pending-", delete=False) as target:
            temporary = Path(target.name)
            target.write(text)
            target.flush()
            os.fsync(target.fileno())
        os.replace(temporary, path)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()


def provenance(context, config):
    runner = context.runner
    return {"configuration": copy.deepcopy(config), "runtime": runtime_settings(runner, config),
            "software": software(),
            "methods": {stage.id: {"version": stage.version,
                                   "signature": runner.state["stages"].get(stage.id, {}).get("signature")}
                        for stage in runner.stages if stage.id != "S11"
                        and runner.state["stages"].get(stage.id, {}).get("state") == "completed"}}


def report_text(data):
    config, runtime = data["provenance"]["configuration"], data["provenance"]["runtime"]
    ref = config["reference"]
    lines = ["ANALYSIS RESULTS", "=" * 72,
             "Validity: require matching completed S11 state and a valid common completion receipt.",
             "Publication signature: " + data["publication"]["signature"],
             "Completion receipt: " + data["publication"]["completion_receipt"],
             "Run ID: " + config["run"]["id"], "Title: " + (config["run"]["title"] or "Not set"),
             "Species: " + ref["species"], "Assembly: " + canonical_assembly(ref["assembly"]),
             "Input file: input.json", "Output folder: " + config["paths"]["output_dir"], "", "REFERENCE PROVENANCE"]
    for asset in ("source", "chromosome_sizes", "cytobands"):
        lines.append(asset + ": " + json.dumps(ref[asset], sort_keys=True))
    lines += ["Recorded reference history: " + json.dumps(ref.get("history", []), sort_keys=True),
              "Recorded identity review: " + json.dumps(ref.get("verification", {}), sort_keys=True),
              "Identity information is reported as recorded; unavailable metadata is not inferred.",
              "", "SCIENTIFIC SETTINGS", "Chromosomes: " + ", ".join(config["chromosomes"]),
              "D3U patterns: " + ", ".join(config["motifs"])]
    lines += [key + ": " + str(value) for key, value in config["analysis"].items()]
    lines += ["", "EXECUTION AND IMAGES", "Effective execution settings: " + json.dumps(runtime["execution"], sort_keys=True),
              "Effective per-stage worker ceilings: " + json.dumps(runtime["effective_stage_limits"], sort_keys=True),
              "Run-only overrides: " + json.dumps(runtime["overrides"], sort_keys=True),
              "Available logical CPUs: " + str(runtime["available_logical_cpus"]),
              "Actual concurrency may be lower than the ceiling for small task sets.",
              "Figure DPI: " + str(config["outputs"]["dpi"]),
              "Figure formats: " + ", ".join(config["outputs"]["formats"]),
              "Software versions: " + json.dumps(data["provenance"]["software"], sort_keys=True),
              "", "RESULT FILES", "Structured index: results.json"]
    for entry in data["files"]:
        attributes = "; ".join(k + "=" + str(entry[k]) for k in ("chromosome", "signal", "columns") if entry.get(k) is not None)
        lines.append("%s | %s | %s | %s%s\n  %s\n  Size: %d bytes; SHA-256: %s%s" %
                     (entry["producer_stage"], entry["analysis"], entry["family"], entry["format"],
                      (" | " + attributes) if attributes else "", display_location(entry["location"]),
                      entry["size"], entry["sha256"], " | Header-only table" if entry["empty"] else ""))
    lines += ["", "VALID EMPTY / SKIPPED RESULTS"] + (data["notes"] or ["None recorded."])
    lines += ["", "COORDINATES AND INTERPRETATION"]
    if any(entry["analysis"] == "D3U" for entry in data["files"]):
        lines += ["D3U occurrence tables preserve legacy Start=match.start()+1 and End=match.end()+1.",
                  "D3U genomic-bin intervals are 1-based inclusive; consult each producer's method report."]
    if config["outputs"]["statistics"]:
        lines += ["BH correction covers the family of D3U Poisson tests; significance uses q <= alpha.",
                  "One peak is selected per pair/chromosome before testing; interpret these scores with that selection in mind."]
    if config["optional_analyses"]["cenp_b"]:
        lines += ["CENP-B sites are 1-based inclusive: End-Start+1=17.",
                  "CENP-B histogram bins use Start_Locus and actual bin widths; acen input uses UCSC [start,end).",
                  "CENP-B sequence matches and acen overlap alone do not demonstrate protein binding."]
    lines += ["", "INTEGRITY AND REUSE",
              "Validation follows the existing registered-file integrity policy; metadata-screened shared reuse is permitted.",
              "Recorded SHA-256 values do not imply every large shared file was rehashed on this launch.",
              "The --verify-inputs option requests strict verification. Current stage/reuse status is in state.json and logs/events.jsonl.",
              "This index depends on this workspace; shared payloads are referenced without copies."]
    return "\n".join(lines) + "\n"


def build_results(context, config):
    entries, notes = validation.select(context, config)
    validated = []
    context.progress("Validated requested deliverables", 0, len(entries), "files", True)
    for number, entry in enumerate(entries, 1):
        path = validation.integrity(context, entry)
        recipe = {"role": "final-output-check", "entry": entry, "contract": CONTRACT,
                  "validator": method_id()["validation"]}
        def produce(folder):
            try:
                result = validation.validate_format(context, config, entry, path)
            except StageError:
                raise
            except (OSError, ValueError, KeyError, TypeError):
                raise StageError("S11 schema/format validation failed: " + entry["name"]) from None
            atomic_json(folder / "validation.json", {"recipe": recipe, **result})
            return ["validation.json"]
        def valid(paths):
            if len(paths) != 1:
                return False
            result = read_json(paths[0])
            return result.get("recipe") == recipe and type(result.get("empty")) is bool
        paths = checkpoint(context, "validate-" + entry["id"], recipe, produce, valid)
        validated.append({**entry, "empty": read_json(paths[0])["empty"]})
        context.progress("Validated requested deliverables", number, len(entries), "files", True)
    if any(e["producer_stage"] == "S07" and e["family"] == "significant" and e["empty"] for e in validated):
        notes.append("No significant Poisson peaks at the requested threshold; the header-only table is valid.")
    data = {"contract": CONTRACT, "run_id": config["run"]["id"], "status": "validated_deliverables",
            "files": validated, "notes": notes, "provenance": provenance(context, config),
            "publication": {"stage": "S11", "signature": context.signature,
                            "completion_receipt": to_relative(context.base / "complete.json", context.runner.root),
                            "requires_completed_state": True}}
    def produce_index(folder):
        atomic_json(folder / "selection.json", data)
        return ["selection.json"]
    checkpoint(context, "selection", {"role": "final-selection", "data": data}, produce_index,
               lambda paths: len(paths) == 1 and read_json(paths[0]) == data)
    text = report_text(data)
    def produce_report(folder):
        context.progress("Preparing final results guide", force=True)
        atomic_text(folder / "guide.txt", text)
        return ["guide.txt"]
    checkpoint(context, "report", {"role": "final-guide", "text": text}, produce_report,
               lambda paths: len(paths) == 1 and paths[0].read_text(encoding="utf-8") == text)
    def produce_bundle(folder):
        context.progress("Preparing common final-deliverable publication", force=True)
        atomic_json(folder / "results.json", data)
        atomic_text(folder / "README_Results.txt", text)
        return ["results.json", "README_Results.txt"]
    checkpoint(context, "publication", {"role": "final-publication", "data": data, "text": text}, produce_bundle,
               lambda paths: len(paths) == 2 and read_json(paths[0]) == data and paths[1].read_text(encoding="utf-8") == text)


def finish_results(context, config, receipt):
    runner = context.runner
    artifacts = {runner.artifact_name(a): a for a in receipt["artifacts"]}
    if not {"results.json", "README_Results.txt"}.issubset(artifacts):
        raise StageError("S11 common completion receipt is missing final documents.")
    data = read_json(runner.resolve_artifact(artifacts["results.json"]))
    entries, _ = validation.select(context, config)
    if [{k: v for k, v in e.items() if k != "empty"} for e in data["files"]] != entries:
        raise StageError("S11 final selection disagrees with current registered outputs.")
    # Also run on full-stage reuse; a cached S11 receipt cannot hide changed
    # scientific outputs between the upstream check and final publication.
    for entry in entries:
        validation.integrity(context, entry)
    text = runner.resolve_artifact(artifacts["README_Results.txt"]).read_text(encoding="utf-8")
    if data["publication"]["signature"] != context.signature or text != report_text(data):
        raise StageError("S11 report and index do not share the expected publication identity.")
    for filename, publish in (("results.json", lambda p: atomic_json(p, data)),
                              ("README_Results.txt", lambda p: atomic_text(p, text))):
        context.progress("Publishing " + filename, force=True)
        try:
            publish(runner.path(filename))
        except OSError:
            raise StageError("S11 could not publish " + filename + "; retry the same run.") from None
    manifest_path = runner.path("run_manifest.json")
    manifest = read_json(manifest_path)
    manifest["provenance"] = data["provenance"]
    manifest["results"] = {"index": to_relative(runner.path("results.json"), runner.root),
                           "guide": to_relative(runner.path("README_Results.txt"), runner.root),
                           **data["publication"]}
    atomic_json(manifest_path, manifest)
    runner.event("S11", "running", "FINAL_OUTPUTS_READY", "Validated result index and guide published; completion requires the S11 receipt and completed state.",
                 deliverable_count=len(entries))
