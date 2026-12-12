"""Versioned run inputs for the CLI and future form clients (standard library only).

This module validates configuration and prerequisite availability. It does not
download references, scan sequences, or execute scientific analysis.
"""

import copy
import json
import math
import os
import re
import tempfile
import uuid
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import urlsplit

from recombination.reference.reference_sources import HUMAN, ASSEMBLIES, canonical_assembly, is_human
from recombination.core.path_utils import require_relative, to_relative, display_path, filesystem_error, contained_path
from recombination.core.shared_cache import reference as cache_reference, validate_reference
from recombination.core.artifact_refs import resolve_location, location_for, display_location
from recombination.core.cpu_resources import default_workers


SCHEMA_VERSION = 4
RUN_ID_PATTERN = re.compile(r"run_\d{8}T\d{9}Z_[0-9a-f]{12}\Z")
MOTIFS = ["(%s)3" % core for core in
          ("AC", "CA", "AG", "GA", "AT", "TA", "CG", "GC", "CT", "TC", "GT", "TG")]
CHROMOSOMES = ["chr%d" % number for number in range(1, 23)] + ["chrX", "chrY", "chrM"]
PARALLEL_STAGES = {"S04": "D3U occurrence extraction", "S05": "D3U maps and summaries",
                   "S09": "CENP-B candidate search", "S11": "Final output validation"}


class ConfigError(ValueError):
    """An invalid input field or unsafe run location."""


def _fail(field, message):
    raise ConfigError("%s: %s" % (field, message))


def _object(value, field, keys, optional=()):
    if not isinstance(value, dict):
        _fail(field, "expected an object")
    unknown = set(value) - set(keys) - set(optional)
    missing = set(keys) - set(value)
    if unknown:
        _fail(field, "unknown field(s): " + ", ".join(sorted(unknown)))
    if missing:
        _fail(field, "missing field(s): " + ", ".join(sorted(missing)))


def _text(value, field):
    if not isinstance(value, str) or not value.strip():
        _fail(field, "provide a non-empty string")
    return value.strip()


def _integer(value, field, minimum=1):
    if type(value) is not int or value < minimum:
        _fail(field, "expected an integer >= %d" % minimum)


def validate_motifs(values):
    """Return a canonical, non-empty subset of the twelve supported D3Us."""
    if not isinstance(values, list) or not values:
        _fail("motifs", "provide a non-empty list of default D3U patterns")
    normalized = [_text(value, "motifs[%d]" % index).upper() for index, value in enumerate(values)]
    if any(value not in MOTIFS for value in normalized):
        _fail("motifs", "choose only from the 12 default D3U patterns: " + ", ".join(MOTIFS))
    if len(set(normalized)) != len(normalized):
        _fail("motifs", "duplicate patterns are not allowed (case is ignored)")
    return normalized


def resolve_path(value, config_path):
    """Resolve a run-relative path without permitting parent or link escapes."""
    return contained_path(value, Path(config_path).resolve().parent)


def execution_settings(config, overrides=None):
    """Scheduling only: deliberately excluded from scientific stage settings."""
    value = copy.deepcopy(config["execution"] if "execution" in config else {"max_workers": default_workers()})
    _object(value, "execution", ["max_workers"], optional=("stage_workers",))
    _integer(value["max_workers"], "execution.max_workers")
    stages = value.setdefault("stage_workers", {})
    _object(stages, "execution.stage_workers", [], optional=PARALLEL_STAGES)
    for stage, count in stages.items():
        _integer(count, "execution.stage_workers." + stage)
    if overrides:
        if overrides.get("max_workers") is not None:
            value["max_workers"] = overrides["max_workers"]
        for stage in PARALLEL_STAGES:
            if overrides.get(stage) is not None:
                stages[stage] = overrides[stage]
        return execution_settings({"execution": value})
    return value


def run_root(config_path):
    path = Path(config_path)
    if path.name != "input.json":
        _fail("input", "use input.json in the selected run folder")
    return path.resolve().parent


def _output_path(config, config_path):
    root = run_root(config_path)
    value = config["paths"]["output_dir"]
    if Path(value).is_absolute():
        value = to_relative(value, root)
    return resolve_path(value, config_path)


def _local_path(value, field, config_path):
    value = _text(value, field)
    if "://" in value:
        _fail(field, "expected a local path, not a URL")
    try:
        return resolve_path(require_relative(value), config_path)
    except (OSError, ValueError, RuntimeError) as error:
        _fail(field, filesystem_error(error) if isinstance(error, OSError) else str(error))


def _contains(parent, child):
    return parent == child or parent in child.parents


def new_template(workspace, config_path=None, now=None):
    """Return approved human defaults and their proposed file path; no writes."""
    now = now or datetime.now(timezone.utc)
    stamp = now.astimezone(timezone.utc).strftime("%Y%m%dT%H%M%S%f")[:-3] + "Z"
    run_id = "run_%s_%s" % (stamp, uuid.uuid4().hex[:12])
    workspace = Path(workspace).resolve()
    if config_path is not None:
        _fail("input", "new runs choose their own input.json location; use the run ID to resume")
    root = contained_path(run_id, workspace)
    path = root / "input.json"
    return {
        "schema_version": SCHEMA_VERSION,
        "cache": {"mode": "default_only", "profile": "human-defaults-v1"},
        "execution": {"max_workers": default_workers(), "stage_workers": {}},
        "run": {"id": run_id, "title": "", "created_at": now.isoformat()},
        "paths": {"input_dir": "input", "output_dir": "output"},
        "reference": {"species": HUMAN, "assembly": "hs1",
                      "source": {"kind": "url", "location": ASSEMBLIES["hs1"]["genome"]},
                      "chromosome_sizes": {"kind": "url", "location": ASSEMBLIES["hs1"]["chromosome_sizes"]},
                      "cytobands": {"kind": "url", "location": ASSEMBLIES["hs1"]["cytobands"]},
                      "verification": {}, "history": []},
        "chromosomes": list(CHROMOSOMES),
        "motifs": list(MOTIFS),
        "analysis": {"bin_size_bp": 1_000_000, "local_radius_bins": 15,
                     "telomere_radius_bp": 1_000_000,
                     "pericentromere_radius_bp": 2_500_000, "alpha": 0.05},
        "outputs": {"d3u_tables": True, "statistics": True, "circos": True,
                    "formats": ["png", "jpg"], "dpi": 600},
        "optional_analyses": {"cenp_b": True},
    }, path


def load_config(path):
    try:
        # Reject duplicate fields rather than silently accepting the last value.
        def unique_object(pairs):
            result = {}
            for key, value in pairs:
                if key in result:
                    raise ConfigError("input: duplicate field %r" % key)
                result[key] = value
            return result

        with Path(path).open(encoding="utf-8-sig") as handle:
            return json.load(handle, object_pairs_hook=unique_object)
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        reason = filesystem_error(error) if isinstance(error, OSError) else type(error).__name__
        raise ConfigError("input: cannot read input.json in the selected run: %s" % reason) from error


def save_new_config(config, path):
    """Create a new UTF-8 input file exclusively; never overwrite existing input."""
    path = Path(path).resolve()
    if path.exists():
        raise FileExistsError("Input file already exists; choose an existing run to resume")
    validate_config(config, path)
    payload = json.dumps(config, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    path.parent.mkdir(parents=True, exist_ok=True)
    resolve_path(config["paths"]["input_dir"], path).mkdir(parents=True, exist_ok=True)
    resolve_path("input/genome", path).mkdir(parents=True, exist_ok=True)
    # Exclusive creation also guards races between two setup clients.
    with path.open("x", encoding="utf-8", newline="\n") as handle:
        handle.write(payload)
    return path


def validate_config(config, config_path):
    """Return a resolved copy; invalid settings raise ConfigError, not prompts.

    This provisional contract is intentionally strict about unknown fields to catch
    misspellings. Field revisions will be reviewed before schema stabilization.
    """
    _object(config, "input", ["schema_version", "run", "paths", "reference",
                              "chromosomes", "motifs", "analysis", "outputs",
                              "optional_analyses"], optional=("cache", "execution"))
    execution_settings(config)
    if type(config["schema_version"]) is not int or config["schema_version"] not in (3, SCHEMA_VERSION):
        _fail("schema_version", "supported input versions are 3 and 4; older layouts require explicit migration")
    if "cache" in config:
        _object(config["cache"], "cache", ["mode", "profile"])
        if config["cache"]["mode"] not in ("default_only", "off") or config["cache"]["profile"] != "human-defaults-v1":
            _fail("cache", "choose default_only or off with profile human-defaults-v1")
    run = config["run"]
    _object(run, "run", ["id", "title", "created_at"])
    if not RUN_ID_PATTERN.fullmatch(_text(run["id"], "run.id")):
        _fail("run.id", "use the identity generated by setup")
    root = run_root(config_path)
    if root.name != run["id"]:
        _fail("run.id", "must match the selected run folder")
    if not isinstance(run["title"], str):
        _fail("run.title", "expected a string (may be empty)")
    timestamp = _text(run["created_at"], "run.created_at")
    try:
        created = datetime.fromisoformat(timestamp)
    except ValueError:
        _fail("run.created_at", "expected an ISO 8601 timestamp with timezone")
    if created.utcoffset() is None:
        _fail("run.created_at", "include a timezone")

    _object(config["paths"], "paths", ["input_dir", "output_dir"])
    resolved = copy.deepcopy(config)
    for key in ("input_dir", "output_dir"):
        resolved["paths"][key] = str(_local_path(config["paths"][key], "paths." + key, config_path))
    input_dir = Path(resolved["paths"]["input_dir"])
    output_dir = Path(resolved["paths"]["output_dir"])
    if input_dir != root / "input":
        _fail("paths.input_dir", "must be input inside this run folder")
    if _contains(input_dir, output_dir) or _contains(output_dir, input_dir):
        _fail("paths.output_dir", "input and output directories must be separate, without nesting")

    reference = config["reference"]
    _object(reference, "reference", ["species", "assembly", "source", "chromosome_sizes", "cytobands"],
            optional=("verification", "history"))
    _validate_evidence(reference, config_path)
    for field in ("species", "assembly"):
        _text(reference[field], "reference." + field)
    source = reference["source"]
    _object(source, "reference.source", ["kind", "location"])
    kind = source["kind"]
    if kind not in ("fasta", "chromosome_directory", "url"):
        _fail("reference.source.kind", "choose fasta, chromosome_directory, or url")
    location = source["location"]
    if cache_reference(location):
        validate_reference(location)
        if config["schema_version"] < 4 or kind == "url":
            _fail("reference.source", "shared data requires input version 4 and a local source kind")
    elif kind == "url":
        validate_url(location, "reference.source.location")
    else:
        local = _local_path(location, "reference.source.location", config_path)
        resolved["reference"]["source"]["location"] = str(local)
        if ((_contains(output_dir, local) and not _is_prepared(reference, "source", source, config_path)) or
                (kind == "chromosome_directory" and _contains(local, output_dir))):
            _fail("paths.output_dir", "must be separate from reference source data")
    for key in ("chromosome_sizes", "cytobands"):
        asset = reference[key]
        if isinstance(asset, dict):
            _object(asset, "reference." + key, ["kind", "location"])
            allowed = ("url", "local", "calculate") if key == "chromosome_sizes" else ("url", "local", "deferred")
            if asset["kind"] not in allowed:
                _fail("reference." + key + ".kind", "choose " + ", ".join(allowed))
            if asset["kind"] in ("calculate", "deferred"):
                if asset["location"] is not None:
                    _fail("reference." + key + ".location", "must be null when preparation is deferred")
                continue
            if asset["kind"] == "url":
                validate_url(asset["location"], "reference." + key + ".location")
                continue
            asset = asset["location"]
        if asset is not None:
            if cache_reference(asset):
                validate_reference(asset)
                if config["schema_version"] < 4:
                    _fail("reference." + key, "shared data requires input version 4")
                continue
            local = _local_path(asset, "reference." + key, config_path)
            if _contains(output_dir, local) and not _is_prepared(reference, key, reference[key], config_path):
                _fail("reference." + key, "source annotations cannot be inside the run output")
            resolved["reference"][key] = ({"kind": "local", "location": str(local)}
                                         if isinstance(reference[key], dict) else str(local))

    for key in ("chromosomes", "motifs"):
        values = config[key]
        if not isinstance(values, list) or not values:
            _fail(key, "provide a non-empty list")
        for index, value in enumerate(values):
            _text(value, "%s[%d]" % (key, index))
        if len(set(values)) != len(values):
            _fail(key, "duplicate entries are not allowed")
    normalized = []
    for value in config["chromosomes"]:
        if is_human(reference["species"]) and not re.fullmatch(r"chr(?:0?[1-9]|1\d|2[0-2]|X|Y|M)", value):
            _fail("chromosomes", "use chr1..chr22, chrX, chrY, chrM (chr01..chr09 accepted)")
        normalized.append("chr%d" % int(value[3:]) if value.startswith("chr") and value[3:].isdigit() else value)
    if len(set(normalized)) != len(normalized):
        _fail("chromosomes", "duplicate chromosome aliases")
    resolved["motifs"] = validate_motifs(config["motifs"])

    analysis = config["analysis"]
    _object(analysis, "analysis", ["bin_size_bp", "local_radius_bins", "telomere_radius_bp",
                                   "pericentromere_radius_bp", "alpha"])
    for key in ("bin_size_bp", "local_radius_bins"):
        _integer(analysis[key], "analysis." + key)
    for key in ("telomere_radius_bp", "pericentromere_radius_bp"):
        _integer(analysis[key], "analysis." + key, 0)
    alpha = analysis["alpha"]
    if type(alpha) not in (int, float) or not math.isfinite(alpha) or not 0 < alpha < 1:
        _fail("analysis.alpha", "expected a finite number between 0 and 1 (exclusive)")

    outputs = config["outputs"]
    _object(outputs, "outputs", ["d3u_tables", "statistics", "circos", "formats", "dpi"])
    for key in ("d3u_tables", "statistics", "circos"):
        if type(outputs[key]) is not bool:
            _fail("outputs." + key, "expected true or false")
    formats = outputs["formats"]
    if (not isinstance(formats, list) or not formats or
            any(value not in ("png", "jpg") for value in formats) or len(set(formats)) != len(formats)):
        _fail("outputs.formats", "provide unique formats from png, jpg")
    _integer(outputs["dpi"], "outputs.dpi")
    _object(config["optional_analyses"], "optional_analyses", ["cenp_b"])
    if type(config["optional_analyses"]["cenp_b"]) is not bool:
        _fail("optional_analyses.cenp_b", "expected true or false")
    if not any(outputs[key] for key in ("d3u_tables", "statistics", "circos")) and not config["optional_analyses"]["cenp_b"]:
        _fail("outputs", "enable at least one output or optional analysis")
    check_output_location(resolved, config_path)
    return resolved


def check_output_location(config, config_path):
    """M1 never adopts an existing unowned output directory, even an empty one."""
    # validate_config may pass an already resolved internal representation.
    output = _output_path(config, config_path)
    if not output.exists():
        return
    marker = output / ".run_identity.json"
    if not output.is_dir() or not marker.is_file():
        _fail("paths.output_dir", "existing output is unowned; select a new output directory")
    identity = load_config(marker)
    expected = {"run_id": config["run"]["id"],
                "input_file": "input.json"}
    if identity != expected:
        _fail("paths.output_dir", "belongs to another run or input file")


def reserve_output(config, config_path):
    """Reserve a new output directory, or verify its existing owner; no analysis."""
    check_output_location(config, config_path)
    output = _output_path(config, config_path)
    if output.exists():
        return
    output.parent.mkdir(parents=True, exist_ok=True)
    # mkdir is exclusive: concurrent setup must never adopt an existing folder.
    try:
        output.mkdir()
    except FileExistsError:
        check_output_location(config, config_path)
        return
    identity = {"run_id": config["run"]["id"],
                "input_file": "input.json"}
    marker = output / ".run_identity.json"
    # An interrupted marker write stays blocked rather than being adopted.
    with marker.open("x", encoding="utf-8") as handle:
        json.dump(identity, handle, indent=2)
        handle.write("\n")


def prerequisite_issues(config, config_path=None):
    """Cheap availability checks only, without reading genome sequence content."""
    issues = []
    for field in ("species", "assembly"):
        record = config["reference"].get("verification", {}).get(field, {})
        if record and record["selected"] != config["reference"][field]:
            issues.append("reference.%s: selection changed since identity review; review metadata again" % field)
    if config_path is not None:
        from recombination.reference.reference_sources import identify_reference
        detected = identify_reference(config["reference"]["source"], config_path)
        for field in ("species", "assembly"):
            reported = detected.get(field)
            selected = config["reference"][field]
            if not reported:
                continue
            same = (canonical_assembly(selected) == canonical_assembly(reported) if field == "assembly"
                    else selected.casefold() == reported.casefold())
            record = config["reference"].get("verification", {}).get(field, {})
            override = (record.get("status") == "user_override" and record.get("selected") == selected
                        and record.get("reported") == reported and record.get("evidence") == detected.get("evidence"))
            if not same and not override:
                issues.append("reference.%s: source reports %s; identity review is required" % (field, reported))
    source = config["reference"]["source"]
    if source["kind"] == "url":
        issues.append("reference.source: download/preparation is pending; no network request is made by validation")
    else:
        try:
            if cache_reference(source["location"]) and config_path is None:
                raise ValueError("An input file location is required to resolve shared data.")
            path = resolve_location(source["location"], Path(config_path).resolve().parent) if cache_reference(source["location"]) else Path(source["location"])
        except ValueError:
            path = None
            issues.append("reference.source: shared data is missing or invalid; rerun to repair")
        if path is None:
            pass
        elif not path.exists():
            issues.append("reference.source.location: missing %s" % display_path(path, Path(config_path).resolve().parent if config_path else None))
        elif source["kind"] == "chromosome_directory" and not path.is_dir():
            issues.append("reference.source.location: expected a directory: %s" % display_path(path, Path(config_path).resolve().parent if config_path else None))
        elif source["kind"] == "fasta" and not path.is_file():
            issues.append("reference.source.location: expected a file: %s" % display_path(path, Path(config_path).resolve().parent if config_path else None))
        elif path.is_dir() and (path / ".genome-copy-incomplete").exists():
            issues.append("reference.source.location: selected genome copy is incomplete")
        elif path.is_dir() and not any(child.is_file() for child in path.iterdir()):
            issues.append("reference.source.location: directory has no files")
    for key in ("chromosome_sizes", "cytobands"):
        value = config["reference"][key]
        if isinstance(value, dict):
            if value["kind"] != "local":
                issues.append("reference.%s: %s source awaits reference preparation" % (key, value["kind"]))
                continue
            value = value["location"]
        if value is None:
            issues.append("reference.%s: not supplied; preparation is pending (M3)" % key)
        elif cache_reference(value):
            try:
                if config_path is None or not resolve_location(value, Path(config_path).resolve().parent).is_file():
                    issues.append("reference.%s: shared annotation is unavailable" % key)
            except ValueError:
                issues.append("reference.%s: shared annotation requires repair" % key)
        elif not Path(value).is_file():
            issues.append("reference.%s: missing file %s" % (key, display_path(value, Path(config_path).resolve().parent if config_path else None)))
    return issues


def validation_notes(config):
    """Non-blocking identity-validation limitations, shown after data collection."""
    if not is_human(config["reference"]["species"]):
        return ["Automatic species/assembly validation is limited to human references in this version. "
                "Verify the selected nonhuman genome and annotation identities manually."]
    records = config["reference"].get("verification", {})
    if any(records.get(field, {}).get("status", "not_verified") == "not_verified" for field in ("species", "assembly")):
        return ["Reference identity could not be verified from the available metadata. "
                "Verify the selected genome and annotation identities manually."]
    return []


def validate_url(value, field):
    value = _text(value, field)
    try:
        parts = urlsplit(value)
        host = parts.hostname
        parts.port
    except ValueError:
        _fail(field, "invalid URL")
    if parts.scheme not in ("https", "http") or not host or parts.username or parts.password:
        _fail(field, "provide an HTTP(S) URL without embedded credentials")
    return value


def _validate_evidence(reference, config_path):
    records = reference.get("verification", {})
    if not isinstance(records, dict) or set(records) - {"species", "assembly"}:
        _fail("reference.verification", "expected species/assembly review records")
    for key, record in records.items():
        _object(record, "reference.verification." + key, ["status", "selected", "reported", "evidence"])
        if record["status"] not in ("matched", "user_override", "not_verified"):
            _fail("reference.verification." + key, "unknown review status")
        _text(record["selected"], "reference.verification." + key + ".selected")
        if record["status"] != "not_verified":
            _text(record["reported"], "reference.verification." + key + ".reported")
            _text(record["evidence"], "reference.verification." + key + ".evidence")
    history = reference.get("history", [])
    if not isinstance(history, list):
        _fail("reference.history", "expected an array")
    for record in history:
        _object(record, "reference.history", ["asset", "previous", "current", "validated_at"])
        if record["asset"] not in ("source", "chromosome_sizes", "cytobands"):
            _fail("reference.history.asset", "unknown reference asset")
        _text(record["validated_at"], "reference.history.validated_at")
        for key in ("previous", "current"):
            value = record[key]
            if isinstance(value, dict):
                location = value.get("location")
                if location is not None and value.get("kind") != "url":
                    if cache_reference(location):
                        validate_reference(location)
                    else:
                        _local_path(location, "reference.history." + key, config_path)
            elif isinstance(value, str):
                _local_path(value, "reference.history." + key, config_path)


def _is_prepared(reference, asset, value, config_path):
    for entry in reversed(reference.get("history", [])):
        if entry["asset"] == asset:
            current = entry["current"]
            if not isinstance(current, dict) or not isinstance(value, dict):
                return False
            return (current.get("kind") == value.get("kind") and
                    resolve_path(current.get("location", ""), config_path) ==
                    resolve_path(to_relative(value.get("location", ""), run_root(config_path))
                                 if Path(value.get("location", "")).is_absolute() else value.get("location", ""), config_path))
    return False


def record_prepared_reference(config_path, asset, location, *, kind="local", validator):
    """Future preparation hook: validate an artifact, then atomically update input.

    The caller must supply its stage-specific content validator. A failed or
    interrupted validator leaves input unchanged. The original source is kept
    in history. This API performs no acquisition or scientific processing.
    """
    if asset not in ("source", "chromosome_sizes", "cytobands"):
        raise ConfigError("reference: unknown prepared asset")
    allowed = ("fasta", "chromosome_directory") if asset == "source" else ("local",)
    if kind not in allowed:
        raise ConfigError("reference: invalid prepared asset kind")
    path = Path(config_path).resolve()
    # Stage implementations may work with absolute internal paths; persist only
    # their relative equivalent. User-facing paths still go through _local_path.
    if cache_reference(location):
        validate_reference(location)
        local = resolve_location(location, path.parent)
    else:
        location = to_relative(location, path.parent) if Path(location).is_absolute() else require_relative(location)
        local = _local_path(location, "reference." + asset, path)
    if not (local.is_dir() if kind == "chromosome_directory" else local.is_file()):
        raise ConfigError("reference: prepared artifact does not exist or has the wrong type")
    lock = path.with_name(path.name + ".update.lock")
    # OS locking releases automatically after termination, including during updates.
    # Local import avoids a module initialization cycle with the stage runner.
    from recombination.core.pipeline_runner import run_lock
    manager = run_lock(lock)
    manager.__enter__()
    temporary = None
    try:
        original_bytes = path.read_bytes()
        config = load_config(path)
        validate_config(config, path)
        if validator(local) is not True:
            raise ConfigError("reference: prepared artifact did not pass its stage content validator")
        previous = copy.deepcopy(config["reference"][asset])
        current = {"kind": kind, "location": location}
        if previous == current:
            return config
        config["schema_version"] = SCHEMA_VERSION
        config["reference"].setdefault("history", []).append({
            "asset": asset, "previous": previous, "current": current,
            "validated_at": datetime.now(timezone.utc).isoformat()})
        config["reference"][asset] = current
        validate_config(config, path)
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                         prefix=".input-", suffix=".tmp", delete=False) as handle:
            temporary = Path(handle.name)
            json.dump(config, handle, ensure_ascii=False, indent=2, allow_nan=False)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        if path.read_bytes() != original_bytes:
            raise ConfigError("input: changed during reference preparation; update not applied")
        os.replace(temporary, path)
        temporary = None
        return config
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
        manager.__exit__(None, None, None)
