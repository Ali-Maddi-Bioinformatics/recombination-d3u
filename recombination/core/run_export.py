"""Portable selected-result archives. No scientific stages are executed here."""

import copy
import hashlib
import os
import re
import shutil
import subprocess
import uuid
from datetime import datetime, timezone
from pathlib import Path

from recombination.config.run_config import execution_settings
from recombination.core.cpu_resources import cpu_capacity
from recombination.core.path_utils import contained_path, require_relative
from recombination.core.pipeline_runner import Runner, Context, StageError, atomic_json, read_json, file_digest, digest
from recombination.core.final_results import CONTRACT, atomic_text
from recombination.core import deliverable_validation as validation

# Keep old unfinished staging trees separate from the direct-file layout.
EXPORT_CONTRACT = "portable-results-v2"
GROUPS = (("S05", "D3U tables"), ("S07", "D3U statistics"), ("S08", "Circos figures"),
          ("S09", "CENP-B tables"), ("S10", "CENP-B figures"))


def archive_root(root):
    lexical = root / "archive"
    if contained_path("archive", root) != lexical:
        raise StageError("The archive directory cannot redirect through filesystem links.")
    return lexical


def package_path(entry):
    stage, family = entry["producer_stage"], entry["family"]
    if stage == "S05":
        if family not in {"occurrences", "individual", "paired", "integrated"}:
            raise StageError("Unsupported D3U export family.")
        folder = "d3u/" + family
    elif stage == "S07":
        folder = "d3u/statistics"
    elif stage == "S08":
        folder = "circos/" + ("panel" if family == "panel" else "individual")
    elif stage == "S09":
        folder = "cenp_b/tables"
    elif stage == "S10":
        folder = "cenp_b/" + ("individual" if family == "individual" else "panels")
    else:
        raise StageError("Unsupported export producer.")
    name = require_relative(entry["name"])
    if "/" in name or name in {".", ""}:
        raise StageError("Invalid export filename.")
    identity = entry["id"]
    if not re.fullmatch(r"[0-9a-f]{24}", identity):
        raise StageError("Invalid result identity.")
    return folder + "/" + name


def validate_package_paths(entries):
    """Reject selected destination collisions before creating or copying files."""
    seen = set()
    for entry in entries:
        path = package_path(entry)
        key = path.casefold()
        if key in seen:
            raise StageError("Export filename collision: " + path +
                             ". Choose only one of the conflicting result files.")
        seen.add(key)


def open_catalog(config_path):
    """Check S11 state, current configuration, common receipt and exact catalog."""
    from recombination.core.pipeline_stages import reference_stages_for
    runner = Runner(config_path, [])
    runner.state = read_json(runner.path("state.json"))
    data = read_json(runner.path("results.json"))
    record = runner.state.get("stages", {}).get("S11", {})
    publication = data.get("publication", {})
    signature = publication.get("signature")
    if (data.get("contract") != CONTRACT or data.get("status") != "validated_deliverables"
            or data.get("run_id") != runner.stored["run"]["id"]
            or runner.state.get("run_id") != data["run_id"]
            or record.get("state") != "completed" or not signature or record.get("signature") != signature
            or publication.get("stage") != "S11"
            or data.get("provenance", {}).get("configuration") != runner.stored):
        raise StageError("Export requires current completed S11 results; run the pipeline first.")
    receipt_path = runner.path("pipeline/S11/%s/complete.json" % signature)
    if publication.get("completion_receipt") != receipt_path.relative_to(runner.root).as_posix():
        raise StageError("Export publication receipt does not match S11.")
    receipt = runner.receipt(receipt_path, signature, content_units=True)
    if receipt is None or not {"results.json", "README_Results.txt"}.issubset(
            {runner.artifact_name(a) for a in receipt["artifacts"]}):
        raise StageError("Export requires a valid common S11 completion receipt.")
    index = next((a for a in receipt["artifacts"] if runner.artifact_name(a) == "results.json"), None)
    if index is None or read_json(runner.resolve_artifact(index)) != data:
        raise StageError("Export catalog disagrees with the completed publication.")
    stage = next(s for s in reference_stages_for(runner.stored, runner.root) if s.id == "S11")
    context = Context(runner, stage, signature)
    entries, _ = validation.select(context, runner.stored)
    if entries != [{k: v for k, v in e.items() if k != "empty"} for e in data["files"]]:
        raise StageError("Export catalog disagrees with current registered results.")
    for entry in data["files"]:
        package_path(entry)
    return context, data


def find_7zip():
    candidates = [shutil.which(name) for name in ("7zz", "7z", "7za")]
    if os.name == "nt":
        candidates += [str(Path(os.environ.get(key, "C:/Program Files")) / "7-Zip/7z.exe")
                       for key in ("ProgramFiles", "ProgramFiles(x86)")]
    for candidate in candidates:
        if candidate and Path(candidate).is_file():
            try:
                result = subprocess.run([candidate, "i"], capture_output=True, timeout=15)
                lines = result.stdout.decode("utf-8", errors="replace").splitlines()
                version = next((line.strip() for line in lines if "7-Zip" in line), "7-Zip CLI")
                if result.returncode == 0:
                    return candidate, version
            except (OSError, subprocess.SubprocessError):
                pass
    raise StageError("7-Zip CLI is required. Install 7-Zip and make 7zz or 7z available, then retry export.")


def compression_settings(config, workers=None):
    if workers is not None and (type(workers) is not int or workers < 1):
        raise StageError("Export workers must be a positive whole number.")
    return {"format": "7z", "method": "LZMA2", "level": 9, "dictionary_mib": 64,
            "solid_block_mib": 1024,
            "threads": min(cpu_capacity(), workers if workers is not None else execution_settings(config)["max_workers"])}


class SevenZip:
    def __init__(self, executable, version):
        self.executable, self.version = executable, version

    def run(self, args, cwd, phase, emit):
        """Consume CR/backspace progress without exposing source paths/tool diagnostics."""
        process = subprocess.Popen([self.executable, *args], cwd=cwd, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT)
        done, token = 0, ""
        emit(phase=phase, done=0, total=100, detail="7-Zip", status="running")
        try:
            while True:
                char = process.stdout.read(1)
                if not char:
                    break
                char = char.decode("ascii", errors="ignore")
                token = (token + char)[-256:]
                if char == "%":
                    match = re.search(r"(\d{1,3})%$", token)
                    if match:
                        current = min(100, int(match[1]))
                        if current > done:
                            done = current
                            emit(phase=phase, done=done, total=100, detail="7-Zip", status="running")
                if char in "\r\n\b":
                    token = ""
            code = process.wait()
            if code != 0:
                raise StageError("7-Zip %s failed (exit %d); temporary files are retained for retry." % (phase, code))
            emit(phase=phase, done=100, total=100, detail="7-Zip", status="completed")
        except BaseException as error:
            if process.poll() is None:
                process.terminate()
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    process.kill()
                    process.wait()
            emit(phase=phase, done=done, total=100, detail="7-Zip",
                 status="interrupted" if isinstance(error, KeyboardInterrupt) else "failed")
            raise
        finally:
            process.stdout.close()

    def compress(self, staging, run_id, archive, options, emit):
        self.run(["a", "-t7z", "-m0=LZMA2", "-mx=9", "-md=64m", "-ms=1g",
                  "-mmt=%d" % options["threads"], "-bsp1", "-bso1", "-bse1", "-bb0",
                  str(archive), "--", run_id], staging, "Compressing", emit)

    def test(self, archive, emit):
        self.run(["t", "-bsp1", "-bso1", "-bse1", "-bb0", str(archive)], archive.parent, "Testing archive", emit)


class ExportJob:
    """One independent durable selection and staging tree under a run's archive."""
    def __init__(self, context, catalog, folder):
        self.context, self.catalog = context, catalog
        self.root = context.runner.root
        self.folder = contained_path(folder.relative_to(self.root).as_posix(), self.root)
        if self.folder != folder:
            raise StageError("Export directories cannot redirect through filesystem links.")
        self.state_path = self.path("export_state.json")

    def path(self, relative):
        lexical = self.folder / require_relative(relative)
        resolved = contained_path(relative, self.folder)
        if resolved != lexical:
            raise StageError("Export paths cannot redirect through filesystem links.")
        return resolved

    @classmethod
    def create(cls, context, catalog, selected, options):
        ids = {e["id"] for e in catalog["files"]}
        if not selected or len(selected) != len(set(selected)) or not set(selected) <= ids:
            raise StageError("Select at least one valid result file before creating an export.")
        validate_package_paths([e for e in catalog["files"] if e["id"] in selected])
        export_id = "export_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ_") + uuid.uuid4().hex[:12]
        folder = archive_root(context.runner.root) / export_id
        output = context.runner.path(".")
        if output == folder or output in folder.parents or folder in output.parents:
            raise StageError("The archive location overlaps the configured pipeline output; choose a separate output location.")
        job = cls(context, catalog, folder)
        folder.mkdir(parents=True, exist_ok=False)
        job.save({"contract": EXPORT_CONTRACT, "export_id": export_id, "run_id": catalog["run_id"],
                  "catalog": digest(catalog), "selected": selected, "compression": options, "status": "pending"})
        return job

    def save(self, data):
        atomic_json(self.state_path, data)

    @classmethod
    def pending(cls, context, catalog):
        archive = archive_root(context.runner.root)
        if not archive.is_dir():
            return []
        jobs = []
        for folder in sorted(archive.iterdir()):
            if not re.fullmatch(r"export_[A-Za-z0-9_]+", folder.name):
                continue
            job = cls(context, catalog, folder)
            try:
                data = read_json(job.state_path)
                if data.get("contract") == EXPORT_CONTRACT and data.get("catalog") == digest(catalog) and data.get("status") != "completed":
                    jobs.append(job)
            except (OSError, ValueError):
                continue
        return jobs

    def execute(self, tool, emit=None, options=None):
        callback = emit or (lambda **event: None)
        last = {}
        def emit(**event):
            last.clear()
            last.update(event)
            callback(**event)
        state = read_json(self.state_path)
        if (state.get("catalog") != digest(self.catalog) or state.get("contract") != EXPORT_CONTRACT
                or state.get("export_id") != self.folder.name or state.get("run_id") != self.catalog["run_id"]):
            raise StageError("The export belongs to a different results publication; create a new export.")
        if state.get("status") == "completed":
            raise StageError("This export is already completed; create a new export instead.")
        by_id = {e["id"]: e for e in self.catalog["files"]}
        selected = state["selected"]
        if not selected or len(selected) != len(set(selected)) or not set(selected) <= set(by_id):
            raise StageError("Invalid saved export selection; create a new export.")
        entries = [by_id[key] for key in selected]
        validate_package_paths(entries)
        if options is not None:
            state["compression"] = options
        self.save(state)
        try:
            return self._execute(state, entries, tool, emit)
        except BaseException as error:
            state["status"] = "interrupted" if isinstance(error, KeyboardInterrupt) else "failed"
            self.save(state)
            if last and last.get("status") == "running":
                emit(**{**last, "status": state["status"]})
            raise

    def _execute(self, state, entries, tool, emit):
        paths = {}
        for number, entry in enumerate(entries, 1):
            emit(phase="Checking sources", done=number - 1, total=len(entries), detail=entry["name"], status="running")
            paths[entry["id"]] = validation.integrity(self.context, entry)
        emit(phase="Checking sources", done=len(entries), total=len(entries), detail="Sources valid", status="completed")
        total, copied = sum(e["size"] for e in entries), 0
        package = self.path("staging/" + self.catalog["run_id"])
        needed, reusable = 0, set()
        for number, entry in enumerate(entries):
            target = contained_path(package_path(entry), package)
            emit(phase="Checking saved copies", done=number, total=len(entries), detail=entry["name"], status="running")
            if self.valid_copy(target, entry):
                reusable.add(entry["id"])
            else:
                needed += entry["size"]
        emit(phase="Checking saved copies", done=len(entries), total=len(entries), detail="Copy plan ready", status="completed")
        self.path("results.pending.7z").unlink(missing_ok=True)
        # A conservative allowance for an incompressible archive and metadata.
        if shutil.disk_usage(self.folder).free < needed + total + 16 * 1048576:
            raise StageError("Insufficient free space for staging and archive; free space and retry this export.")
        state["status"] = "copying"
        self.save(state)
        for entry in entries:
            target = contained_path(package_path(entry), package)
            if entry["id"] in reusable:
                copied += entry["size"]
                emit(phase="Copying", done=copied, total=total, detail=entry["name"],
                     file_done=entry["size"], file_total=entry["size"], status="running")
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            partial = contained_path((target.relative_to(package).as_posix() + ".partial"), package)
            hasher, done = hashlib.sha256(), 0
            try:
                with paths[entry["id"]].open("rb") as source, partial.open("wb") as destination:
                    emit(phase="Copying", done=copied, total=total, detail=entry["name"],
                         file_done=0, file_total=entry["size"], status="running")
                    while True:
                        block = source.read(4 * 1048576)
                        if not block:
                            break
                        destination.write(block)
                        hasher.update(block)
                        done += len(block)
                        emit(phase="Copying", done=copied + done, total=total, detail=entry["name"],
                             file_done=done, file_total=entry["size"], status="running")
                    destination.flush()
                    os.fsync(destination.fileno())
                if done != entry["size"] or hasher.hexdigest() != entry["sha256"]:
                    raise StageError("Source content changed or failed SHA-256 verification: " + entry["name"])
                os.replace(partial, target)
            except BaseException as error:
                emit(phase="Copying", done=copied + done, total=total, detail=entry["name"],
                     file_done=done, file_total=entry["size"],
                     status="interrupted" if isinstance(error, KeyboardInterrupt) else "failed")
                raise
            copied += done
        emit(phase="Copying", done=total, total=total, detail="Selected files copied", status="completed")
        manifest_files = [{**{k: copy.deepcopy(v) for k, v in entry.items() if k != "location"},
                           "path": package_path(entry)} for entry in entries]
        config = self.catalog["provenance"]["configuration"]
        metadata = {"contract": EXPORT_CONTRACT, "run_id": self.catalog["run_id"], "export_id": state["export_id"],
                    "files": manifest_files, "settings": {"reference": {k: config["reference"][k] for k in ("species", "assembly")},
                        **{k: copy.deepcopy(config[k]) for k in ("chromosomes", "motifs", "analysis", "outputs", "optional_analyses")}},
                    "compression": {**state["compression"], "tool_version": tool.version}}
        atomic_json(contained_path("export_manifest.json", package), metadata)
        guide = ["PORTABLE SELECTED RESULTS", "Run: " + self.catalog["run_id"], "Export: " + state["export_id"],
                 "Paths below are relative to this guide. Contents are unchanged scientific result files.",
                 "export_manifest.json records each selected file's size and SHA-256.", "", "SELECTED FILES"]
        guide += ["%s | %d bytes | SHA-256: %s" % (e["path"], e["size"], e["sha256"]) for e in manifest_files]
        if any(e["producer_stage"] == "S07" for e in entries):
            guide += ["", "BH correction covers the family of D3U Poisson tests."]
        atomic_text(contained_path("README_Export.txt", package), "\n".join(guide) + "\n")
        expected = {e["path"] for e in manifest_files} | {"export_manifest.json", "README_Export.txt"}
        actual = set()
        for path in package.rglob("*"):
            if path.is_symlink():
                raise StageError("Unexpected filesystem link in export staging; create a new export.")
            if path.is_file():
                actual.add(path.relative_to(package).as_posix())
        if actual != expected:
            raise StageError("Unexpected files in export staging; create a new export.")
        pending, final = self.path("results.pending.7z"), self.path("results.7z")
        # Always rebuild a previously unfinished compression/publication attempt.
        for path in (pending, final, self.path("results.7z.sha256")):
            path.unlink(missing_ok=True)
        state["status"] = "compressing"
        self.save(state)
        tool.compress(self.path("staging"), self.catalog["run_id"], pending, state["compression"], emit)
        state["status"] = "testing"
        self.save(state)
        tool.test(pending, emit)
        size = pending.stat().st_size
        if not size:
            raise StageError("7-Zip produced an empty archive.")
        checksum = file_digest(pending, lambda done: emit(phase="Hashing archive", done=done, total=size,
                                                         detail="results.7z", status="running"))
        emit(phase="Hashing archive", done=size, total=size, detail="results.7z", status="completed")
        os.replace(pending, final)
        atomic_text(self.path("results.7z.sha256"), checksum + "  results.7z\n")
        state.update(status="completed", archive_size=size, archive_sha256=checksum)
        self.save(state)
        # Delete only this job's verified, confined staging tree after publication.
        try:
            shutil.rmtree(self.path("staging"))
        except OSError:
            # A cleanup failure must not invalidate an already verified publication.
            emit(phase="Cleanup", done=0, total=1,
                 detail="Archive is valid; temporary staging could not be removed.", status="warning")
        emit(phase="Export ready", done=1, total=1, detail="archive/%s/results.7z" % state["export_id"], status="completed")
        return {"path": final.relative_to(self.root).as_posix(), "size": size, "sha256": checksum}

    @staticmethod
    def valid_copy(path, entry):
        return (path.is_file() and not path.is_symlink() and path.stat().st_size == entry["size"]
                and file_digest(path) == entry["sha256"])
