"""Durable, run-confined stage execution. No scientific handlers are wired here."""

import hashlib
import json
import os
import re
import tempfile
import uuid
from contextlib import contextmanager, nullcontext
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

from recombination.core.path_utils import contained_path, to_relative
from recombination.config.run_config import load_config, validate_config, reserve_output, ConfigError
from recombination.core.progress_lifecycle import ProgressLifecycle

VERSION = 1
STATES = {"pending", "blocked", "running", "completed", "failed", "interrupted", "stale", "disabled"}


def now():
    return datetime.now(timezone.utc).isoformat()


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode()).hexdigest()


def file_digest(path, progress=None):
    result = hashlib.sha256()
    done = 0
    with path.open("rb") as source:
        for block in iter(lambda: source.read(4 * 1024 * 1024), b""):
            result.update(block)
            done += len(block)
            if progress is not None:
                progress(done)
    return result.hexdigest()


def atomic_json(path, value):
    """Publish one complete JSON document on the destination filesystem."""
    path.parent.mkdir(parents=True, exist_ok=True)
    name = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                         prefix=".pending-", delete=False) as target:
            name = Path(target.name)
            json.dump(value, target, indent=2, allow_nan=False)
            target.write("\n")
            target.flush()
            os.fsync(target.fileno())
        os.replace(name, path)
    finally:
        if name is not None and name.exists():
            name.unlink()


def read_json(path):
    with path.open(encoding="utf-8") as source:
        return json.load(source)


@contextmanager
def run_lock(path):
    """OS-released lock: a terminated process never leaves a stale writer lock."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a+b") as lock:
        if path.stat().st_size == 0:
            lock.write(b"\0")
            lock.flush()
        lock.seek(0)
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(lock.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            raise ConfigError("This run is already being executed by another process; retry after it stops.") from None
        try:
            yield
        finally:
            lock.seek(0)
            if os.name == "nt":
                msvcrt.locking(lock.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(lock.fileno(), fcntl.LOCK_UN)


class Blocked(Exception):
    """A stage needs an explicit prerequisite or a future implementation."""


class StageError(ValueError):
    """An adapter error with a deliberately public, path-free explanation."""


@dataclass(frozen=True)
class Stage:
    id: str
    title: str
    dependencies: tuple = ()
    version: str = "1"
    settings: object = lambda config: {}
    enabled: object = lambda config: True
    inputs: object = lambda config: ()
    handler: object = None
    unavailable: str = "The handler for this stage has not been integrated yet."
    finalize: object = None
    shared: object = None
    content_units: bool = False
    reporting: object = None
    executor: object = None
    runtime_settings: object = None


def ordered(stages):
    items = list(stages)
    by_id = {stage.id: stage for stage in items}
    if len(by_id) != len(items) or any(not re.fullmatch(r"[A-Za-z0-9_-]+", key) for key in by_id):
        raise ValueError("Stage identifiers must be unique safe names.")
    result, visiting, done = [], set(), set()

    def visit(key):
        if key not in by_id:
            raise ValueError("Unknown stage dependency.")
        if key in visiting:
            raise ValueError("Stage dependencies contain a cycle.")
        if key in done:
            return
        visiting.add(key)
        for parent in by_id[key].dependencies:
            visit(parent)
        visiting.remove(key)
        done.add(key)
        result.append(by_id[key])
    for key in by_id:
        visit(key)
    return result


class Context:
    """Stage adapters publish validated units; completed units survive interruption.

    Producer receives a temporary directory, returns its relative file names.
    Validator must return True. Handlers must use unit() for every deliverable.
    """

    def __init__(self, runner, stage, signature):
        self.runner, self.stage, self.signature = runner, stage, signature
        self.base = runner.path("pipeline/%s/%s" % (stage.id, signature))
        self.artifacts = []
        self.units = set()
        self.shared_recipe = runner.shared_recipes.get(stage.id)

    def progress(self, reason, completed=None, total=None, unit="", force=False):
        self.runner.progress(self.stage.id, reason, completed, total, unit, force)

    def unit(self, name, producer, validator, *, shared=None):
        prepared = self.runner.prepared_units.pop((self.stage.id, self.signature, name), None)
        if prepared is not None:
            if name in self.units:
                raise StageError("Checkpoint names must be unique within a stage.")
            self.units.add(name)
            paths, artifacts = prepared
            self.artifacts.extend(artifacts)
            return paths
        reporter = getattr(self.runner, "d3u_progress", None)
        reporting = reporter.unit(self, name) if reporter is not None and reporter.stage == self.stage.id else nullcontext()
        with reporting:
            with self.runner.progress_lifecycle.scope():
                return self._unit(name, producer, validator, shared=shared)

    def _unit(self, name, producer, validator, *, shared=None):
        if not re.fullmatch(r"[A-Za-z0-9_-]+", name) or name in self.units:
            raise StageError("Checkpoint names must be safe and unique within a stage.")
        self.units.add(name)
        recipe = shared if shared is not None else ({"role": "unit", "stage": self.shared_recipe, "unit": name}
                                                   if self.shared_recipe is not None else None)
        if recipe:
            paths = self.runner.cache.unit(recipe, producer, validator)
            self.artifacts.extend(self.runner.artifact(path) for path in paths)
            return paths
        relative = "pipeline/%s/%s/units/%s" % (self.stage.id, self.signature, name)
        receipt = self.runner.path(relative + "/complete.json")
        previous = self.runner.receipt(receipt, self.signature)
        if previous is not None:
            # A unit validator may check format-specific invariants in addition to hashes.
            if validator([contained_path(a["path"], self.runner.root) for a in previous["artifacts"]]) is not True:
                previous = None
        if previous is not None:
            self.artifacts.extend(previous["artifacts"])
            self.runner.event(self.stage.id, "running", "UNIT_SKIP", "Validated checkpoint reused.", unit=name)
            return [contained_path(a["path"], self.runner.root) for a in previous["artifacts"]]
        self.runner.event(self.stage.id, "running", "UNIT_START", "Preparing checkpoint.", unit=name)
        base = self.runner.path(relative)
        base.mkdir(parents=True, exist_ok=True)
        # A fresh generation avoids overwriting files covered by any old receipt.
        generation = "data-" + uuid.uuid4().hex
        with tempfile.TemporaryDirectory(prefix=".working-", dir=base) as temporary:
            staging = Path(temporary)
            names = list(producer(staging))
            if not names or len(set(names)) != len(names):
                raise StageError("A checkpoint must return distinct output files.")
            paths = [contained_path(name, staging) for name in names]
            if any(not p.is_file() or p.is_symlink() for p in paths):
                raise StageError("Checkpoint outputs must be regular files.")
            if validator(paths) is not True:
                raise StageError("Checkpoint output validation failed; no completion receipt was written.")
            # Flush before publishing, then write the receipt last.
            for path in paths:
                with path.open("r+b") as source:
                    os.fsync(source.fileno())
            destination = self.runner.path(relative + "/" + generation)
            os.replace(staging, destination)
            artifacts = [self.runner.artifact(destination / p.relative_to(staging)) for p in paths]
            atomic_json(receipt, {"version": VERSION, "signature": self.signature,
                                  "artifacts": artifacts, "finished_at": now()})
        self.artifacts.extend(artifacts)
        self.runner.event(self.stage.id, "running", "UNIT_DONE", "Checkpoint saved.", unit=name)
        return [contained_path(a["path"], self.runner.root) for a in artifacts]


class Runner:
    def __init__(self, config_path, stages, on_event=None, verify_inputs=False, execution_overrides=None):
        self.config_path = Path(config_path).resolve()
        self.root = self.config_path.parent
        self.stage_source = stages
        self.stages = [] if callable(stages) else ordered(stages)
        self.on_event = on_event or (lambda event: None)
        self.verify_inputs = verify_inputs
        self.execution_overrides = execution_overrides or {}
        self.prepared_units = {}
        self.hashes = {}
        self.progress_lifecycle = ProgressLifecycle(self.event)
        self.active_stage = None
        self.shared_recipes = {}
        self.stored = load_config(self.config_path)
        validate_config(self.stored, self.config_path)
        from recombination.config.run_config import execution_settings
        execution_settings(self.stored, self.execution_overrides)
        self.output_relative = self.stored["paths"]["output_dir"]
        from recombination.core.shared_cache import SharedCache
        self.cache = SharedCache(self.root.parent, checksum=self.checksum, strict=verify_inputs,
                                 event=lambda action, reason: self.event(self.active_stage, "running", action, reason))
        self.state = {"version": VERSION, "run_id": self.stored["run"]["id"],
                      "stages": {}, "input_identities": {}}

    def path(self, relative):
        # Recheck confinement whenever touching durable pipeline metadata.
        output = contained_path(self.output_relative, self.root)
        return contained_path(relative, output)

    def save(self):
        self.state["updated_at"] = now()
        atomic_json(self.path("state.json"), self.state)

    def progress(self, stage, reason, completed=None, total=None, unit="", force=False):
        self.progress_lifecycle.update(stage, reason, completed, total, unit, force)

    def checksum(self, path):
        with self.progress_lifecycle.scope():
            return self._checksum(path)

    def _checksum(self, path):
        stat = path.stat()
        key = (str(path), stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
        if key not in self.hashes:
            reason = "Checking file integrity: " + path.name
            progress = (lambda done: self.progress(self.active_stage, reason, done, stat.st_size, "bytes")) if stat.st_size >= 8 * 1048576 else None
            self.hashes[key] = file_digest(path, progress)
            after = path.stat()
            if (after.st_size, after.st_mtime_ns, after.st_ctime_ns) != key[1:]:
                del self.hashes[key]
                raise StageError("A file changed during integrity checking; retry when it is stable.")
        return self.hashes[key]

    def finalize(self, stage, context, receipt):
        with self.progress_lifecycle.scope():
            return self._finalize(stage, context, receipt)

    def _finalize(self, stage, context, receipt):
        if stage.finalize is not None:
            stage.finalize(context, self.stored, receipt)
            latest = load_config(self.config_path)
            validate_config(latest, self.config_path)
            if any(latest[key] != self.stored[key] for key in latest if key != "reference"):
                raise StageError("Run settings changed during execution; restart to reassess the pipeline.")
            self.stored = latest

    def event(self, stage, state, action, reason, **extra):
        if action != "PROGRESS":
            self.progress_lifecycle.flush()
        batch = getattr(self, "chromosome_progress", None)
        if batch is not None and batch.context.stage.id == stage:
            extra["chromosome_batch"] = batch.observe(action, reason, extra)
        work = getattr(self, "d3u_progress", None)
        if work is not None and work.stage == stage:
            extra["d3u_batch"] = work.observe(action, reason, extra)
        event = {"time": now(), "run_id": self.state["run_id"], "stage_id": stage,
                 "state": state, "action": action, "reason": reason, **extra}
        path = self.path("logs/events.jsonl")
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("a", encoding="utf-8") as target:
            target.write(json.dumps(event, allow_nan=False) + "\n")
            target.flush()
            os.fsync(target.fileno())
        self.on_event(event)

    def transition(self, stage, state, action, reason, **extra):
        if state in ("completed", "failed", "interrupted", "blocked", "disabled"):
            self.progress_lifecycle.finish(state, stage=stage)
        previous = self.state["stages"].get(stage, {})
        self.state["stages"][stage] = {**previous, "state": state, "reason": reason,
                                         "updated_at": now(), **extra}
        self.save()
        self.event(stage, state, action, reason, **extra)

    def artifact(self, path):
        if self.root not in path.parents:
            ref = self.cache.for_path(path)
            registered = next(item for item in self.cache.lookup(ref["artifact_id"])["files"]
                              if item["name"] == ref["member"])
            result = {**ref, "size": registered["size"], "sha256": registered["sha256"]}
        else:
            relative = to_relative(path, self.root)
            # All generated artifacts belong to this runner's output namespace.
            contained_path(to_relative(path, self.path("pipeline")), self.path("pipeline"))
            result = {"path": relative, "size": path.stat().st_size, "sha256": self.checksum(path)}
        reporter = getattr(self, "d3u_progress", None)
        if reporter is not None:
            reporter.registered(path)
        return result

    def resolve_artifact(self, item):
        from recombination.core.shared_cache import reference
        if reference(item):
            value = {k: item[k] for k in ("storage", "artifact_id", "member")}
            path = self.cache.resolve(value)
            registered = next((f for f in self.cache.lookup(value["artifact_id"])["files"] if f["name"] == value["member"]), None)
            if registered is None or any(item.get(key, registered[key]) != registered[key] for key in ("sha256", "size")):
                raise StageError("Shared receipt disagrees with its registered content identity.")
            return path
        return contained_path(item["path"], self.root)

    @staticmethod
    def artifact_name(item):
        return Path(item.get("member", item.get("path", ""))).name

    def receipt(self, path, signature, *, content_units=False):
        try:
            value = read_json(path)
            if (value["version"] != VERSION or value["signature"] != signature
                    or not isinstance(value["artifacts"], list) or not value["artifacts"]):
                return None
            seen = set()
            for artifact in value["artifacts"]:
                target = self.resolve_artifact(artifact)
                # Content-keyed units may live in sibling signatures of this
                # same stage, never another stage or an input directory.
                if artifact.get("storage") != "cache":
                    boundary = path.parent.parent if content_units else path.parent
                    contained_path(to_relative(target, boundary), boundary)
                if target in seen or target.is_symlink() or not target.is_file():
                    return None
                seen.add(target)
                if target.stat().st_size != artifact["size"] or (artifact.get("storage") != "cache" and self.checksum(target) != artifact["sha256"]):
                    return None
            return value
        except (OSError, ValueError, KeyError, TypeError):
            return None

    def input_identity(self, relative):
        from recombination.core.shared_cache import reference
        if reference(relative):
            path = self.cache.resolve(relative)
            if not path.is_file():
                raise StageError("A declared shared input must name a registered file.")
            item = next(f for f in self.cache.lookup(relative["artifact_id"])["files"] if f["name"] == relative["member"])
            return {**relative, "sha256": item["sha256"]}
        path = contained_path(relative, self.root)
        relative = to_relative(path, self.root)
        try:
            stat = path.stat()
        except FileNotFoundError:
            raise Blocked("A required local input is missing.") from None
        if not path.is_file():
            raise Blocked("A required local input is not a regular file.")
        screening = {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns,
                     "ctime_ns": stat.st_ctime_ns}
        old = self.state["input_identities"].get(relative, {})
        if not self.verify_inputs and old.get("metadata") == screening and "sha256" in old:
            sha = old["sha256"]
        else:
            sha = self.checksum(path)
            after = path.stat()
            if (after.st_size, after.st_mtime_ns, after.st_ctime_ns) != tuple(screening.values()):
                raise Blocked("A local input changed during identity checking; retry when it is stable.")
        self.state["input_identities"][relative] = {"metadata": screening, "sha256": sha}
        return {"path": relative, "sha256": sha}

    def load_state(self):
        path = self.path("state.json")
        if not path.exists():
            return
        try:
            value = read_json(path)
            if value.get("version") != VERSION:
                raise ConfigError("Execution state version is incompatible; migration is required.")
            if (value.get("run_id") != self.state["run_id"] or not isinstance(value.get("stages"), dict)
                    or not isinstance(value.get("input_identities"), dict)):
                raise ValueError("Invalid state.")
            for key, record in value["stages"].items():
                if not isinstance(record, dict) or record.get("state") not in STATES:
                    raise ValueError("Invalid stage state.")
            for record in value["input_identities"].values():
                if (not isinstance(record, dict) or not isinstance(record.get("metadata"), dict)
                        or not isinstance(record.get("sha256"), str)
                        or not re.fullmatch(r"[0-9a-f]{64}", record["sha256"])):
                    raise ValueError("Invalid cached input identity.")
            self.state = value
        except (json.JSONDecodeError, UnicodeError, ValueError, TypeError, AttributeError) as error:
            if isinstance(error, ConfigError):
                raise
            os.replace(path, self.path("state.corrupt-%s.json" % uuid.uuid4().hex))
            self.event(None, "pending", "RECOVER", "Invalid state preserved; checking completion receipts.")

    def repair_event_tail(self):
        """Keep JSONL parseable after termination in the middle of an append."""
        path = self.path("logs/events.jsonl")
        if not path.exists() or path.stat().st_size == 0:
            return
        with path.open("r+b") as log:
            log.seek(-1, os.SEEK_END)
            if log.read(1) == b"\n":
                return
            end = log.tell()
            position, tail = end, b""
            while position:
                start = max(0, position - 8192)
                log.seek(start)
                chunk = log.read(position - start)
                newline = chunk.rfind(b"\n")
                if newline >= 0:
                    tail = chunk[newline + 1:] + tail
                    position = start + newline + 1
                    break
                tail = chunk + tail
                position = start
            backup = self.path("logs/events.partial-%s.bin" % uuid.uuid4().hex)
            with backup.open("xb") as target:
                target.write(tail)
                target.flush()
                os.fsync(target.fileno())
            log.seek(position)
            log.truncate()
            log.flush()
            os.fsync(log.fileno())

    def run(self):
        with run_lock(contained_path(".pipeline.lock", self.root)):
            # Configuration may have changed while waiting for the lock.
            latest = load_config(self.config_path)
            validate_config(latest, self.config_path)
            if latest["paths"]["output_dir"] != self.output_relative:
                raise ConfigError("Output selection changed; restart this command.")
            self.stored = latest
            self.shared_recipes.clear()
            self.hashes.clear()
            self.prepared_units.clear()
            self.cache.verified.clear()
            self.progress_lifecycle.reset()
            if callable(self.stage_source):
                self.stages = ordered(self.stage_source(latest))
            reserve_output(self.stored, self.config_path)
            self.repair_event_tail()
            self.load_state()
            previous_records = self.state["stages"]
            self.state["stages"] = {s.id: {"state": "pending", "reason": "Not yet checked on this launch."}
                                      for s in self.stages}
            self.save()
            manifest = {"version": VERSION, "run_id": self.state["run_id"], "input_file": "input.json",
                        "integrity": "sha256 outputs; metadata-screened input hashes" if not self.verify_inputs
                        else "sha256 outputs and inputs",
                        "stages": [{"id": s.id, "title": s.title, "dependencies": list(s.dependencies),
                                    "method_version": s.version} for s in self.stages]}
            from recombination.config.run_config import execution_settings
            manifest["execution"] = execution_settings(self.stored, self.execution_overrides)
            atomic_json(self.path("run_manifest.json"), manifest)
            reused = []
            self.event(None, "pending", "PLAN", "Checking %d stages from the beginning." % len(self.stages))
            for stage in self.stages:
                self.active_stage = stage.id
                previous = previous_records.get(stage.id, {})
                if previous.get("state") == "running":
                    self.transition(stage.id, "interrupted", "RECOVER", "Previous writer stopped before completion.")
                if not stage.enabled(self.stored):
                    self.transition(stage.id, "disabled", "DISABLED", "Not requested for this run.")
                    continue
                parents = {key: self.state["stages"][key] for key in stage.dependencies}
                blocked = [key for key, value in parents.items() if value["state"] != "completed"]
                if blocked:
                    self.transition(stage.id, "blocked", "BLOCKED", "Waiting for: " + ", ".join(blocked))
                    continue
                try:
                    shared_settings = stage.shared(self.stored) if stage.shared else None
                    if shared_settings is not None and stage.handler is not None:
                        from recombination.reference.cache_policy import method_fingerprint
                        self.shared_recipes[stage.id] = {"role": "stage", "stage": stage.id,
                            "method": method_fingerprint(stage), "settings": shared_settings,
                            "parents": {key: sorted([self.artifact_name(a), a["sha256"], a["size"]] for a in value["artifacts"])
                                        for key, value in parents.items() if key != "S00"}}
                        with self.cache.lock(self.cache.key(self.shared_recipes[stage.id])):
                            if self.run_shared_stage(stage, reused):
                                continue
                    inputs = [self.input_identity(value) for value in stage.inputs(self.stored)]
                    identity = {"engine": VERSION, "method": stage.version,
                                "settings": stage.settings(self.stored), "inputs": inputs,
                                "parents": {key: value["completion_id"] for key, value in parents.items()}}
                    # Opt-in execution metadata (final reports only). Do not alter
                    # the scientific identities of existing stages.
                    if stage.runtime_settings is not None:
                        identity["runtime"] = stage.runtime_settings(self, self.stored)
                    signature = digest(identity)
                    receipt_path = self.path("pipeline/%s/%s/complete.json" % (stage.id, signature))
                    receipt = self.receipt(receipt_path, signature, content_units=stage.content_units)
                    if receipt is not None and isinstance(receipt.get("completion_id"), str):
                        self.finalize(stage, Context(self, stage, signature), receipt)
                        self.transition(stage.id, "completed", "SKIP", "Validated outputs reused.",
                                        signature=signature, completion_id=receipt["completion_id"],
                                        artifacts=receipt["artifacts"], receipt=to_relative(receipt_path, self.root))
                        reused.append(stage.id)
                        continue
                    if previous.get("state") == "completed" or receipt_path.exists():
                        self.transition(stage.id, "stale", "INVALIDATE", "Settings, dependencies or output integrity changed.")
                    if stage.handler is None:
                        raise Blocked(stage.unavailable)
                    self.transition(stage.id, "running", "START", stage.title, signature=signature)
                    context = Context(self, stage, signature)
                    self.execute_handler(stage, context)
                    if not context.artifacts:
                        raise StageError("Stage did not publish validated checkpoint outputs.")
                    receipt = {"version": VERSION, "signature": signature, "artifacts": context.artifacts,
                               "identity": identity, "stage_id": stage.id, "units": sorted(context.units),
                               "completion_id": uuid.uuid4().hex, "finished_at": now()}
                    atomic_json(receipt_path, receipt)
                    self.finalize(stage, context, receipt)
                    self.transition(stage.id, "completed", "DONE", "Validated outputs saved.",
                                    signature=signature, completion_id=receipt["completion_id"],
                                    artifacts=context.artifacts, receipt=to_relative(receipt_path, self.root))
                except Blocked as error:
                    self.transition(stage.id, "blocked", "BLOCKED", str(error))
                except KeyboardInterrupt:
                    self.transition(stage.id, "interrupted", "INTERRUPTED", "Stopped; completed checkpoints are retained.")
                    return self.finish(reused, interrupted=True)
                except ModuleNotFoundError as error:
                    # Module identifiers are useful diagnostics; exception text
                    # and paths can contain host locations or sensitive data.
                    name = error.name
                    safe = (isinstance(name, str) and len(name) <= 200 and
                            re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*(?:\.[A-Za-z_][A-Za-z0-9_]*)*", name))
                    if safe and name.split(".", 1)[0] == "recombination":
                        reason = "Missing project module '%s'. Deploy the complete current project files." % name
                    elif safe:
                        reason = ("Missing Python module '%s'. Check/install requirements-server.txt dependencies "
                                  "in the Python environment used for this run.") % name
                    else:
                        reason = "A required Python module is missing. Check requirements-server.txt and deployed project files."
                    self.transition(stage.id, "failed", "FAILED", reason)
                except StageError as error:
                    self.transition(stage.id, "failed", "FAILED", str(error))
                except Exception as error:
                    # Third-party exceptions often include absolute paths or secrets.
                    self.transition(stage.id, "failed", "FAILED", "Stage failed (%s); check its inputs and implementation." % type(error).__name__)
            return self.finish(reused)

    def execute_handler(self, stage, context):
        # Reporting is deliberately excluded from scientific recipe identity.
        with self.progress_lifecycle.scope():
            with stage.reporting(context, self.stored) if stage.reporting else nullcontext():
                if stage.executor is not None:
                    stage.executor(context, self.stored, stage.handler)
                else:
                    stage.handler(context, self.stored)

    def run_shared_stage(self, stage, reused):
        """Called under a stage lock; all published units must be shared references."""
        recipe = self.shared_recipes[stage.id]
        key = self.cache.key(recipe)
        record_path = self.cache.path("artifacts/%s/stage.json" % key)
        receipt = None
        try:
            candidate = read_json(record_path)
            if candidate["recipe"] == recipe and candidate["version"] == VERSION:
                if isinstance(candidate["artifacts"], list) and candidate["artifacts"] and all(
                        isinstance(a, dict) and a.get("storage") == "cache" and self.resolve_artifact(a).is_file()
                        for a in candidate["artifacts"]):
                    receipt = candidate
        except (OSError, ValueError, KeyError, TypeError):
            pass
        context = Context(self, stage, key)
        if receipt is not None:
            self.event(stage.id, "running", "CACHE_HIT", "Completed shared stage reused; no computation needed.")
            self.finalize(stage, context, receipt)
            self.transition(stage.id, "completed", "SKIP", "Validated shared-cache outputs reused.",
                            signature=key, completion_id=digest(receipt["artifacts"]), artifacts=receipt["artifacts"], storage="cache")
            reused.append(stage.id)
            return True
        self.event(stage.id, "running", "CACHE_MISS", "No valid shared stage; preparing default data once.")
        self.transition(stage.id, "running", "START", stage.title, signature=key)
        self.execute_handler(stage, context)
        if not context.artifacts or any(a.get("storage") != "cache" for a in context.artifacts):
            raise StageError("A shared stage attempted to publish run-specific outputs.")
        receipt = {"version": VERSION, "recipe": recipe, "artifacts": context.artifacts}
        atomic_json(record_path, receipt)
        self.finalize(stage, context, receipt)
        self.transition(stage.id, "completed", "DONE", "Default results saved in the shared cache.",
                        signature=key, completion_id=digest(context.artifacts), artifacts=context.artifacts, storage="cache")
        return True

    def finish(self, reused, interrupted=False):
        counts = {state: sum(item["state"] == state for item in self.state["stages"].values()) for state in sorted(STATES)}
        code = 130 if interrupted else 1 if counts["failed"] else 3 if counts["blocked"] else 0
        self.state["summary"] = {**counts, "reused": len(reused), "exit_code": code}
        atomic_json(self.path("artifacts.json"), {"version": 1, "run_id": self.state["run_id"],
                    "stages": {key: value.get("artifacts", []) for key, value in self.state["stages"].items()
                               if value["state"] == "completed"}})
        self.save()
        self.event(None, "interrupted" if interrupted else "completed" if code == 0 else "blocked" if code == 3 else "failed",
                   "SUMMARY", "Traversal finished.", counts=self.state["summary"])
        return code
