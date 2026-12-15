"""Discover reusable genome candidates and stage explicit cross-run copies.

Only small headers/metadata are inspected; sequence identity is not verified.
No archive extraction, genome scanning, or network requests are performed.
"""

import gzip
import os
import tempfile
import uuid
import zipfile
from pathlib import Path

from recombination.core.path_utils import contained_path, require_relative, to_relative


def _safe(path, root):
    # Do not advertise filesystem aliases or links as independent cached inputs.
    try:
        if any(ord(char) < 32 for char in path.name) or path.is_symlink() or path.resolve() != path.absolute():
            return False
        contained_path(to_relative(path, root), root)
        return True
    except (OSError, ValueError, RuntimeError):
        return False


def _format(path):
    name = path.name.lower()
    if name.endswith(".zip"):
        if not zipfile.is_zipfile(path):
            return None
        with zipfile.ZipFile(path) as archive:
            members = archive.infolist()
            for member in members:
                require_relative(member.filename)
            if any(not member.is_dir() and member.filename.lower().endswith((".fa", ".fna", ".fasta", ".txt")) for member in members):
                return "ZIP genome archive (preparation required)"
        return None
    if name.endswith(".gz"):
        with gzip.open(path, "rb") as handle:
            header = handle.read(256)
        return "Gzip-compressed FASTA" if header.lstrip(b"\xef\xbb\xbf \r\n\t").startswith(b">") else None
    if path.suffix.lower() not in (".fa", ".fasta", ".fna", ".txt"):
        return None
    with path.open("rb") as handle:
        header = handle.read(256)
    return "FASTA file" if header.lstrip(b"\xef\xbb\xbf \r\n\t").startswith(b">") else None


def _in_run(root):
    candidates = []
    try:
        folder = contained_path("input/genome", root)
        if not folder.is_dir():
            return []
        for path in sorted(folder.iterdir(), key=lambda entry: entry.name.casefold()):
            try:
                if not _safe(path, root):
                    continue
                if path.is_file():
                    kind = _format(path)
                    files = [path] if kind else []
                    source_kind = "fasta"
                elif path.is_dir():
                    if (path / ".genome-copy-incomplete").exists():
                        continue
                    files = []
                    for child in sorted(path.iterdir()):
                        try:
                            if child.is_file() and _safe(child, root) and _format(child) not in (None, "ZIP genome archive (preparation required)"):
                                files.append(child)
                        except (OSError, ValueError, EOFError, zipfile.BadZipFile):
                            continue
                    kind = "Candidate chromosome folder (%d FASTA files)" % len(files) if files else None
                    source_kind = "chromosome_directory"
                else:
                    continue
                if files:
                    snapshots = [(file.stat().st_size, file.stat().st_mtime_ns) for file in files]
                    candidates.append({"path": path, "root": root, "relative": to_relative(path, root),
                        "kind": source_kind, "description": kind, "files": files,
                        "snapshots": snapshots, "size": sum(size for size, _ in snapshots)})
            except (OSError, ValueError, EOFError, zipfile.BadZipFile):
                continue
    except (OSError, ValueError):
        pass
    return candidates


def discover_genomes(config_path):
    from recombination.config.run_config import RUN_ID_PATTERN
    root = Path(config_path).resolve().parent
    current = _in_run(root)
    previous = []
    workspace = root.parent
    if workspace.is_dir():
        for other in sorted(workspace.iterdir(), key=lambda entry: entry.name, reverse=True):
            try:
                if other == root or not RUN_ID_PATTERN.fullmatch(other.name) or not other.is_dir() or not _safe(other, workspace):
                    continue
                previous.extend(_in_run(other))
            except (OSError, ValueError):
                continue
    return current, previous


def plan_reuse(candidate, config_path):
    """Return the future run-local source and an optional deferred copy plan."""
    root = Path(config_path).resolve().parent
    if candidate["root"] == root:
        return {"kind": candidate["kind"], "location": candidate["relative"]}, None
    name = require_relative(candidate["path"].name)
    relative = "input/genome/" + name
    destination = contained_path(relative, root)
    if destination.exists() or destination.with_name(destination.name + ".source.json").exists():
        relative = "input/genome/%s-%s" % (uuid.uuid4().hex[:8], name)
    return {"kind": candidate["kind"], "location": relative}, {"candidate": candidate, "destination": relative}


def materialize_reuse(plan, config_path, progress=print):
    """Copy only the selected source after save confirmation; never overwrite.

    The saved input points to the destination even if a copy is interrupted.
    Temporary data is discarded, and the missing local prerequisite is reported.
    """
    from recombination.config.run_config import ConfigError, load_config
    root = Path(config_path).resolve().parent
    candidate = plan["candidate"]
    target = contained_path(plan["destination"], root)
    config = load_config(config_path)
    if config["reference"]["source"] != {"kind": candidate["kind"], "location": plan["destination"]}:
        raise ConfigError("genome reuse: saved source changed; copy not started")
    if target.exists() or target.with_name(target.name + ".source.json").exists():
        raise ConfigError("genome reuse: destination already exists; no files were overwritten")
    origin = candidate["root"]
    # The origin must be a canonical sibling run, never an arbitrary external path.
    if origin.parent != root.parent or not _safe(origin, root.parent):
        raise ConfigError("genome reuse: source run is no longer available")
    files = candidate["files"]
    snapshots = []
    for source, expected in zip(files, candidate["snapshots"]):
        if not _safe(source, origin):
            raise ConfigError("genome reuse: source changed or left its run")
        stat = source.stat()
        if (stat.st_size, stat.st_mtime_ns) != expected:
            raise ConfigError("genome reuse: source changed after it was listed; select it again")
        snapshots.append((source, stat.st_size, stat.st_mtime_ns))
    target.parent.mkdir(parents=True, exist_ok=True)
    total = sum(size for _, size, _ in snapshots)
    progress("Copying selected genome into %s (%d bytes); original data is unchanged." % (plan["destination"], total))
    with tempfile.TemporaryDirectory(prefix=".genome-copy-", dir=target.parent) as temp:
        staged = Path(temp) / "data"
        directory = candidate["kind"] == "chromosome_directory"
        if directory:
            staged.mkdir()
        copied = 0
        next_report = 64 * 1024 * 1024
        for index, (source, size, modified) in enumerate(snapshots, 1):
            destination = staged / source.name if directory else staged
            with source.open("rb") as incoming, destination.open("xb") as outgoing:
                while True:
                    block = incoming.read(4 * 1024 * 1024)
                    if not block:
                        break
                    outgoing.write(block)
                    copied += len(block)
                    if copied >= next_report:
                        progress("Genome copy progress: %d / %d bytes" % (copied, total))
                        next_report = copied + 64 * 1024 * 1024
            stat = source.stat()
            if stat.st_size != size or stat.st_mtime_ns != modified or destination.stat().st_size != size:
                raise ConfigError("genome reuse: source changed while copying; temporary copy discarded")
            progress("Genome copy: %d / %d files complete" % (index, len(snapshots)))
        if target.exists():
            raise ConfigError("genome reuse: destination appeared during copy; no overwrite performed")
        # Exclusive destination claim; another setup cannot be overwritten.
        if directory:
            target.mkdir()
            marker = target / ".genome-copy-incomplete"
            marker.write_text("Copy is incomplete; do not use as a genome source.\n", encoding="utf-8")
            for child in staged.iterdir():
                child.rename(target / child.name)
            _write_provenance(target / ".genome-source.json", candidate)
            marker.unlink()
        else:
            # Hard-linking a completed temporary file publishes atomically without
            # replacing an existing target. Both paths are on this run's filesystem.
            os.link(staged, target)
            _write_provenance(target.with_name(target.name + ".source.json"), candidate)
    progress("Genome copy complete: " + plan["destination"])


def _write_provenance(path, candidate):
    import json
    with path.open("x", encoding="utf-8") as handle:
        json.dump({"origin_run_id": candidate["root"].name, "origin_source": candidate["relative"],
                   "identity_status": "not_verified", "copy_size_bytes": candidate["size"]}, handle, indent=2)
        handle.write("\n")
