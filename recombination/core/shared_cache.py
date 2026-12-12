"""Workspace-scoped immutable artifact bundles backed by SHA-256 objects.

No run paths are accepted here. Cache references contain a recipe ID and a
validated member name; partial work never counts as a published artifact.
"""

import json
import os
import re
import shutil
import time
import uuid
from contextlib import contextmanager
from pathlib import Path

from recombination.core.path_utils import contained_path, require_relative

CACHE_VERSION = 1
HEX = re.compile(r"[0-9a-f]{64}\Z")


class CacheError(ValueError):
    """Public cache error without host paths."""


def reference(value):
    return isinstance(value, dict) and value.get("storage") == "cache"


def validate_reference(value):
    if (not reference(value) or set(value) != {"storage", "artifact_id", "member"}
            or not isinstance(value["artifact_id"], str) or not HEX.fullmatch(value["artifact_id"])):
        raise CacheError("Invalid shared-cache reference.")
    if not isinstance(value["member"], str):
        raise CacheError("Cache member must be a relative name.")
    require_relative(value["member"])
    return value


class SharedCache:
    def __init__(self, workspace, *, checksum=None, event=None, strict=False):
        self.workspace = Path(workspace).resolve()
        self.root = self.workspace / "cache"
        self.checksum = checksum
        self.event = event or (lambda action, reason: None)
        self.strict = strict
        self.verified = {}
        # Refuse even a within-workspace redirect into another run.
        if contained_path("cache", self.workspace) != self.root:
            raise CacheError("The shared cache cannot be a redirected filesystem location.")

    def path(self, name):
        name = require_relative(name)
        lexical = self.root / name
        target = contained_path(name, self.root)
        if target != lexical:
            raise CacheError("Filesystem redirects are not permitted in the shared cache.")
        return target

    @staticmethod
    def key(recipe):
        from recombination.core.pipeline_runner import digest
        return digest({"cache_version": CACHE_VERSION, "recipe": recipe})

    def hash(self, path):
        from recombination.core.pipeline_runner import file_digest
        return self.checksum(path) if self.checksum else file_digest(path)

    @contextmanager
    def lock(self, key):
        from recombination.core.pipeline_runner import run_lock
        from recombination.config.run_config import ConfigError
        if not HEX.fullmatch(key):
            raise CacheError("Invalid cache lock identifier.")
        stamp = -10
        while True:
            manager = run_lock(self.path("locks/%s.lock" % key))
            try:
                manager.__enter__()
                break
            except ConfigError:
                if time.monotonic() - stamp >= 2:
                    self.event("CACHE_WAIT", "Another run is preparing this shared artifact.")
                    stamp = time.monotonic()
                time.sleep(0.1)
        try:
            yield
        finally:
            manager.__exit__(None, None, None)

    def _checked_file(self, path, item):
        if not path.is_file() or path.is_symlink() or path.stat().st_size != item["size"]:
            return False
        stat = path.stat()
        metadata = [stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns]
        memo = (str(path), tuple(metadata), item["sha256"])
        if memo in self.verified:
            return True
        screen = self.path("catalog/verified/%s.json" % self.key({"path": path.relative_to(self.root).as_posix()}))
        try:
            saved = json.loads(screen.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            saved = {}
        if self.strict or saved != {"metadata": metadata, "sha256": item["sha256"]}:
            if self.hash(path) != item["sha256"]:
                return False
            self._save_screen(screen, {"metadata": metadata, "sha256": item["sha256"]})
        self.verified[memo] = True
        return True

    def _remember(self, path, item):
        stat = path.stat()
        metadata = [stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns]
        screen = self.path("catalog/verified/%s.json" % self.key({"path": path.relative_to(self.root).as_posix()}))
        self._save_screen(screen, {"metadata": metadata, "sha256": item["sha256"]})
        self.verified[(str(path), tuple(metadata), item["sha256"])] = True

    @staticmethod
    def _save_screen(path, value):
        from recombination.core.pipeline_runner import atomic_json
        try:
            atomic_json(path, value)
        except PermissionError as error:
            # Windows readers can briefly deny replacement of the same hint
            # while other workers link/verify identical immutable file bytes.
            # This record is only an optimization: the caller has already
            # verified the checksum (or published known validated bytes).
            # Leave any old hint in place; a future miss rehashes the file.
            if os.name != "nt" or getattr(error, "winerror", None) not in (5, 32, 33):
                raise

    def candidate(self, recipe):
        """Cheap preflight hint only; unit() still fully validates before reuse."""
        key = self.key(recipe)
        try:
            data = json.loads(self.path("artifacts/%s/manifest.json" % key).read_text(encoding="utf-8"))
            return (data["artifact_id"] == key and data["version"] == CACHE_VERSION
                    and self.key(data["recipe"]) == key and bool(data["files"])
                    and all(self.path("artifacts/%s/data/%s" % (key, require_relative(item["name"]))).is_file()
                            for item in data["files"]))
        except (OSError, ValueError, TypeError, KeyError):
            return False

    def lookup(self, key):
        if not isinstance(key, str) or not HEX.fullmatch(key):
            raise CacheError("Invalid cache artifact identifier.")
        try:
            path = self.path("artifacts/%s/manifest.json" % key)
            data = json.loads(path.read_text(encoding="utf-8"))
            if (data["version"] != CACHE_VERSION or data["artifact_id"] != key
                    or self.key(data["recipe"]) != key or data["type"] != "bundle"
                    or not isinstance(data["files"], list) or not data["files"]):
                return None
            names = set()
            for item in data["files"]:
                name = require_relative(item["name"])
                if name == "." or name in names or not HEX.fullmatch(item["sha256"]):
                    return None
                names.add(name)
                view = self.path("artifacts/%s/data/%s" % (key, name))
                blob = self.path("objects/%s/%s" % (item["sha256"][:2], item["sha256"]))
                if not self._checked_file(blob, item):
                    return None
                if not view.is_file() or (not os.path.samefile(blob, view) and not self._checked_file(view, item)):
                    return None
            actual = {p.relative_to(path.parent / "data").as_posix() for p in (path.parent / "data").rglob("*") if p.is_file()}
            if actual != names:
                return None
            return data
        except (OSError, ValueError, TypeError, KeyError):
            return None

    def resolve(self, value):
        validate_reference(value)
        manifest = self.lookup(value["artifact_id"])
        if manifest is None:
            raise CacheError("Shared artifact is missing or invalid; rerun the pipeline to rebuild it.")
        member = require_relative(value["member"])
        if member != "." and member not in {f["name"] for f in manifest["files"]}:
            raise CacheError("Cache reference names an unregistered member.")
        return self.path("artifacts/%s/data/%s" % (value["artifact_id"], member))

    def for_path(self, path):
        try:
            parts = Path(path).relative_to(self.root / "artifacts").parts
            if len(parts) < 2 or parts[1] != "data":
                raise ValueError()
            value = {"storage": "cache", "artifact_id": parts[0], "member": Path(*parts[2:]).as_posix()}
            if self.resolve(value) != Path(path):
                raise ValueError()
            return value
        except (ValueError, IndexError):
            raise CacheError("Only registered shared artifacts may be referenced outside a run.") from None

    def _quarantine(self, path):
        if path.exists():
            destination = self.path("quarantine/" + path.name + "-" + uuid.uuid4().hex)
            destination.parent.mkdir(parents=True, exist_ok=True)
            os.replace(path, destination)
            self.event("CACHE_INVALID", "Invalid shared data retained in quarantine; rebuilding.")

    def _publish(self, recipe, files):
        """Caller holds the bundle lock; blobs have their own process locks."""
        from recombination.core.pipeline_runner import atomic_json
        key = self.key(recipe)
        target = self.path("artifacts/" + key)
        self._quarantine(target)
        working = self.path("work/" + key + "/publish-" + uuid.uuid4().hex)
        working.mkdir(parents=True)
        records = []
        for name, source in files.items():
            name = require_relative(name)
            if name == "." or not source.is_file() or source.is_symlink():
                raise CacheError("Shared outputs must be named regular files.")
            if self.path("artifacts") in source.parents:
                source_ref = self.for_path(source)
                source_data = self.lookup(source_ref["artifact_id"])
                sha = next(f["sha256"] for f in source_data["files"] if f["name"] == source_ref["member"])
            else:
                sha = self.hash(source)
            item = {"name": name, "sha256": sha, "size": source.stat().st_size}
            blob = self.path("objects/%s/%s" % (sha[:2], sha))
            with self.lock(self.key({"blob": sha})):
                if not self._checked_file(blob, item):
                    blob.parent.mkdir(parents=True, exist_ok=True)
                    self._quarantine(blob)
                    # Source can be a private staging file or an immutable cache view.
                    temp = blob.with_name(".object-" + uuid.uuid4().hex)
                    relative_source = source.relative_to(self.root) if self.root in source.parents else None
                    moving = relative_source is not None and relative_source.parts[0] == "work"
                    if moving:
                        os.replace(source, temp)
                    else:
                        shutil.copyfile(source, temp)
                    with temp.open("r+b") as stream:
                        os.fsync(stream.fileno())
                    if not moving and self.hash(temp) != sha:
                        raise CacheError("Shared output changed during publication.")
                    os.replace(temp, blob)
                    self._remember(blob, item)
            view = contained_path(name, working / "data")
            view.parent.mkdir(parents=True, exist_ok=True)
            try:
                os.link(blob, view)
            except OSError:
                shutil.copyfile(blob, view)
            # Linking changes ctime on POSIX. Record the known, unchanged bytes
            # after link creation rather than rehashing a genome for that change.
            self._remember(blob, item)
            if os.path.samefile(blob, view):
                self._remember(view, item)
            records.append(item)
        data = {"version": CACHE_VERSION, "type": "bundle", "artifact_id": key,
                "recipe": recipe, "files": records}
        atomic_json(working / "manifest.json", data)
        target.parent.mkdir(parents=True, exist_ok=True)
        os.replace(working, target)
        if self.lookup(key) is None:
            raise CacheError("Published shared artifact failed integrity verification.")
        if recipe.get("role") == "reference-source":
            atomic_json(self.path("catalog/profiles/%s/%s.json" % (self.key({"profile": recipe["profile"]}), recipe["asset"])),
                        {"version": CACHE_VERSION, "profile": recipe["profile"], "source": recipe["source"],
                         "artifact_id": key})
        return data

    def preview(self, profile, source):
        """Cheap setup hint only; full integrity is checked by the runner."""
        try:
            path = self.path("catalog/profiles/%s/source.json" % self.key({"profile": profile}))
            data = json.loads(path.read_text(encoding="utf-8"))
            if data["version"] != CACHE_VERSION or data["profile"] != profile or data["source"] != source:
                return False
            key = data["artifact_id"]
            if not isinstance(key, str) or not HEX.fullmatch(key):
                return False
            manifest = json.loads(self.path("artifacts/%s/manifest.json" % key).read_text(encoding="utf-8"))
            return self.key(manifest["recipe"]) == key and bool(manifest["files"])
        except (OSError, ValueError, KeyError, TypeError):
            return False

    def unit(self, recipe, producer, validator):
        from recombination.core.pipeline_runner import StageError
        key = self.key(recipe)
        with self.lock(key):
            data = self.lookup(key)
            if data is not None:
                paths = [self.path("artifacts/%s/data/%s" % (key, f["name"])) for f in data["files"]]
                if validator(paths) is True:
                    self.event("CACHE_HIT", "Validated shared artifact reused.")
                    return paths
            self.event("CACHE_MISS", "Preparing an artifact for the shared cache.")
            working = self.path("work/" + key + "/producer-" + uuid.uuid4().hex)
            working.mkdir(parents=True)
            names = list(producer(working))
            if not names or len(set(names)) != len(names):
                raise StageError("Shared unit must return distinct output files.")
            files = {require_relative(name): contained_path(name, working) for name in names}
            if validator(list(files.values())) is not True:
                raise StageError("Shared output validation failed; nothing was published.")
            data = self._publish(recipe, files)
            # Only our verified, UUID-named staging directory is removed.
            if working.parent == self.path("work/" + key) and working.name.startswith("producer-"):
                shutil.rmtree(working)
            self.event("CACHE_SAVE", "Validated artifact published to the shared cache.")
            return [self.path("artifacts/%s/data/%s" % (key, f["name"])) for f in data["files"]]

    def collection(self, recipe, files):
        key = self.key(recipe)
        with self.lock(key):
            if self.lookup(key) is None:
                self._publish(recipe, files)
        return {"storage": "cache", "artifact_id": key, "member": "."}

    def status(self):
        objects = self.path("objects")
        blobs = [p for p in objects.glob("*/*") if p.is_file() and HEX.fullmatch(p.name)] if objects.exists() else []
        manifests = list(self.path("artifacts").glob("*/manifest.json"))
        return {"objects": len(blobs), "object_bytes": sum(p.stat().st_size for p in blobs),
                "bundles": len(manifests), "automatic_cleanup": False}
