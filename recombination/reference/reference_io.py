"""Streaming reference I/O: bounded-memory FASTA, resumable HTTP and annotations."""

import csv
import gzip
import io
import json
import os
import re
import shutil
import socket
import zipfile
from contextlib import contextmanager
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import HTTPRedirectHandler, Request, build_opener

from recombination.core.path_utils import contained_path
from recombination.core.pipeline_runner import Blocked, StageError, atomic_json, read_json
from recombination.reference.reference_sources import canonical_assembly, is_human, ASSEMBLIES
from recombination.config.run_config import validate_url

BLOCK = 1024 * 1024
BASES = set(b"ACGTRYSWKMBDHVNacgtryswkmbdhvn")
SUFFIXES = (".fa", ".fasta", ".fna", ".fas", ".fa.gz", ".fasta.gz", ".fna.gz", ".zip")

# TEMPORARY hs1 transfer source. Restore the URL line after manual acceptance.
HS1_TRANSFER_SOURCE = ASSEMBLIES["hs1"]["genome"]
# HS1_TRANSFER_SOURCE = r"G:\genome.fa.gz"
# HS1_TRANSFER_SOURCE = "reference-test-data/hs1.fa.gz"

def hs1_local_source(url):
    if url == ASSEMBLIES["hs1"]["genome"] and HS1_TRANSFER_SOURCE != url:
        return Path(HS1_TRANSFER_SOURCE)
    return None


class SafeRedirect(HTTPRedirectHandler):
    def redirect_request(self, request, response, code, message, headers, newurl):
        validate_url(newurl, "download redirect")
        return super().redirect_request(request, response, code, message, headers, newurl)


def download(url, partial, progress, max_bytes=None):
    """Report the final persisted byte count even when a write/transfer stops."""
    latest = {}

    def observe(reason, done=None, total=None, unit="", force=False):
        latest.update(reason=reason, done=done, total=total, unit=unit)
        progress(reason, done, total, unit, force)

    try:
        return _download(url, partial, observe, max_bytes=max_bytes)
    except BaseException:
        if latest and latest["reason"] == "Downloading reference":
            try:
                # The inner function has already closed/flushed its file handle.
                done = partial.stat().st_size
            except OSError:
                done = latest["done"]
            progress(latest["reason"], done, latest["total"], latest["unit"], True)
        raise


def _download(url, partial, progress, max_bytes=None):
    """Resume only with a server validator and a correctly ranged response.

    Partial bytes and HTTP validators are durable outside temporary unit outputs.
    A server ignoring Range safely restarts the file; source changes never append.
    """
    validate_url(url, "reference URL")
    local = hs1_local_source(url)
    if local is not None:
        # Temporary local transfer; reset workspace between test sources.
        partial.parent.mkdir(parents=True, exist_ok=True)
        size, done = local.stat().st_size, 0
        progress("Downloading reference", done, size, "bytes", True)
        with local.open("rb") as source, partial.open("wb") as target:
            for block in iter(lambda: source.read(BLOCK), b""):
                target.write(block)
                done += len(block)
                progress("Downloading reference", done, size, "bytes")
        progress("Download complete", done, size, "bytes", True)
        return partial
    partial.parent.mkdir(parents=True, exist_ok=True)
    metadata = partial.with_suffix(".http.json")
    previous = {}
    try:
        previous = read_json(metadata)
    except (OSError, ValueError):
        pass
    validator = previous.get("validator") if isinstance(previous, dict) and previous.get("url") == url else None
    offset = partial.stat().st_size if partial.exists() and validator else 0
    headers = {"User-Agent": "Recombination-reference-preparation/1", "Accept-Encoding": "identity"}
    if offset:
        headers.update({"Range": "bytes=%d-" % offset, "If-Range": validator})
    progress("Connecting to reference server", offset, None, "bytes", True)
    try:
        try:
            response = build_opener(SafeRedirect()).open(Request(url, headers=headers), timeout=30)
        except HTTPError as error:
            if error.code == 416 and offset:
                # The remote object may have changed size; start a fresh request.
                offset = 0
                error.close()
                response = build_opener(SafeRedirect()).open(Request(url, headers={
                    "User-Agent": headers["User-Agent"], "Accept-Encoding": "identity"}), timeout=30)
            else:
                raise
        with response:
            validate_url(response.geturl(), "download redirect")
            status = response.status
            if status not in (200, 206):
                raise StageError("Reference server returned an unexpected HTTP status.")
            if response.headers.get("Content-Encoding", "identity").lower() != "identity":
                raise StageError("Unexpected HTTP content encoding; provide a direct file download.")
            total = None
            if status == 206:
                match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", response.headers.get("Content-Range", ""))
                if not match or int(match[1]) != offset or int(match[2]) + 1 != int(match[3]):
                    raise StageError("Reference server returned an inconsistent byte range; partial bytes were retained.")
                total = int(match[3])
                current_validator = response.headers.get("ETag") or response.headers.get("Last-Modified")
                if offset and current_validator != validator:
                    raise StageError("Remote reference changed during resume; retry with a new source selection.")
            else:
                offset = 0
                length = response.headers.get("Content-Length")
                total = int(length) if length and length.isdigit() else None
            etag = response.headers.get("ETag", "")
            token = etag if etag and not etag.startswith("W/") else response.headers.get("Last-Modified")
            atomic_json(metadata, {"url": url, "validator": token, "total": total})
            if max_bytes is not None and total is not None and total > max_bytes:
                raise StageError("Reference metadata exceeds its supported download size.")
            if total is not None and total - offset + 64 * BLOCK > shutil.disk_usage(partial.parent).free:
                raise Blocked("Insufficient free space for this reference download.")
            progress("Downloading reference", offset, total, "bytes", True)
            with partial.open("ab" if offset else "wb") as target:
                done = offset
                while True:
                    chunk = response.read(BLOCK)
                    if not chunk:
                        break
                    target.write(chunk)
                    done += len(chunk)
                    if max_bytes is not None and done > max_bytes:
                        raise StageError("Reference metadata exceeds its supported download size.")
                    progress("Downloading reference", done, total, "bytes")
                target.flush()
                os.fsync(target.fileno())
            if total is not None and done != total:
                raise StageError("Download ended early; partial bytes were retained. Rerun to continue.")
            if not done:
                raise StageError("The downloaded reference file is empty.")
            progress("Download complete", done, total, "bytes", True)
    except HTTPError as error:
        error.close()
        raise StageError("Reference download failed (HTTP %d). Check the source URL and rerun." % error.code) from None
    except (URLError, socket.timeout, TimeoutError, ConnectionError, OSError):
        raise StageError("Reference transfer failed; partial bytes were retained. Check the connection and rerun.") from None
    return partial


def canonical_name(value, species):
    value = value.strip()
    if not value or len(value) > 200 or not re.fullmatch(r"[A-Za-z0-9_.-]+", value):
        raise StageError("Invalid FASTA/chromosome identifier; use letters, numbers, underscores, dots or hyphens.")
    if is_human(species):
        core = re.sub(r"^chr", "", value, flags=re.I)
        if core.isdigit() and 1 <= int(core) <= 22:
            return "chr%d" % int(core)
        if core.upper() in ("X", "Y", "M", "MT"):
            return "chr" + ("M" if core.upper() in ("M", "MT") else core.upper())
    return value


def sequence_files(path, root):
    if path.is_file():
        return [path]
    if not path.is_dir():
        raise Blocked("Genome input is missing; supply the configured run-relative file or folder.")
    if (path / ".genome-copy-incomplete").exists():
        raise Blocked("The selected genome copy is incomplete; complete or replace it first.")
    files = [contained_path(p.relative_to(root).as_posix(), root) for p in sorted(path.iterdir())
             if p.is_file() and p.name.lower().endswith(SUFFIXES)]
    if not files:
        raise Blocked("The chromosome folder contains no supported FASTA, gzip or ZIP files.")
    return files


@contextmanager
def sequence_streams(path):
    """ZIP members are streamed, never extracted; escaping names/links are rejected."""
    with path.open("rb") as probe:
        magic = probe.read(4)
    if magic.startswith(b"PK"):
        with zipfile.ZipFile(path) as archive:
            infos = archive.infolist()
            names = set()
            for item in infos:
                contained_path(item.filename, path.parent)
                if ((item.external_attr >> 16) & 0o170000) == 0o120000:
                    raise StageError("ZIP links are not supported.")
                if item.filename in names:
                    raise StageError("ZIP contains duplicate member names.")
                names.add(item.filename)
            members = [item for item in infos if not item.is_dir() and
                       item.filename.lower().endswith((".fa", ".fasta", ".fna", ".fas"))]
            if not members:
                raise StageError("ZIP contains no supported FASTA members.")
            yield [(lambda item=item: archive.open(item), item.file_size) for item in members]
    else:
        opener = (lambda: gzip.open(path, "rb")) if magic.startswith(b"\x1f\x8b") else (lambda: path.open("rb"))
        yield [(opener, None)]


def fasta_parts(handle):
    """Yield header and base chunks; even an unwrapped chromosome stays bounded."""
    line_start = True
    seen_header = False
    while True:
        chunk = handle.readline(BLOCK)
        if not chunk:
            break
        start = line_start
        line_start = chunk.endswith(b"\n")
        if start and chunk.startswith(b">"):
            if not line_start and len(chunk) == BLOCK:
                raise StageError("FASTA header exceeds the supported size.")
            try:
                identifier = chunk[1:].strip().split()[0].decode("ascii")
            except (IndexError, UnicodeError):
                raise StageError("FASTA header must contain a nonempty ASCII sequence identifier.") from None
            seen_header = True
            yield "header", identifier
        else:
            bases = chunk.rstrip(b"\r\n")
            if not bases:
                continue
            if not seen_header:
                raise StageError("FASTA sequence data appeared before the first header.")
            if not set(bases) <= BASES:
                raise StageError("FASTA contains unsupported symbols; expected DNA IUPAC bases, with N for unknown bases.")
            yield "bases", bases
    if not seen_header:
        raise StageError("Input is not a nonempty FASTA file.")


def fasta_header_valid(path):
    try:
        with sequence_streams(path) as streams:
            opener, _ = streams[0]
            with opener() as handle:
                return next(fasta_parts(handle))[0] == "header"
    except (OSError, ValueError, EOFError, StopIteration, zipfile.BadZipFile):
        return False


def annotation_text(path):
    if path.stat().st_size > 64 * BLOCK:
        raise StageError("Annotation input exceeds the supported 64 MiB limit.")
    with path.open("rb") as source:
        compressed = source.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    with opener(path, "rb") as source:
        data = source.read(64 * BLOCK + 1)
    if len(data) > 64 * BLOCK:
        raise StageError("Decompressed annotation exceeds the supported 64 MiB limit.")
    try:
        return data.decode("utf-8-sig")
    except UnicodeError:
        raise StageError("Reference annotations must be UTF-8 text.") from None


def read_lengths(path, species):
    text = annotation_text(path)
    lines = [line for line in text.splitlines() if line.strip() and not line.startswith("#")]
    if not lines:
        raise StageError("Chromosome-length file is empty.")
    rows = list(csv.reader(lines)) if "," in lines[0] else [line.split() for line in lines]
    if rows[0] == ["Chromosome", "Size"]:
        rows.pop(0)
    result = {}
    for row in rows:
        if len(row) != 2 or not re.fullmatch(r"[0-9]+", row[1].strip()):
            raise StageError("Chromosome lengths require Chromosome,Size CSV or two-column chromosome-size text.")
        name, size = canonical_name(row[0], species), int(row[1])
        if size <= 0 or name in result:
            raise StageError("Chromosome lengths contain duplicate names or nonpositive lengths.")
        result[name] = size
    if not result:
        raise StageError("Chromosome-length file contains no data.")
    return result


def read_cytobands(path, species, assembly, *, allow_empty=False, review=None):
    text = annotation_text(path)
    if text.lstrip().startswith("{"):
        try:
            data = json.loads(text)
            if data.get("genome") and canonical_assembly(data["genome"]) != canonical_assembly(assembly):
                if not (review and review.get("status") == "user_override" and
                        canonical_assembly(review.get("selected", "")) == canonical_assembly(assembly) and
                        canonical_assembly(review.get("reported", "")) == canonical_assembly(data["genome"])):
                    raise StageError("Cytoband response reports a different genome assembly; identity review is required.")
            if data.get("maxItemsLimit") or data.get("maxItemsOutput"):
                raise StageError("Cytoband API response is truncated; provide a complete annotation file.")
            track = data["cytoBandIdeo"]
            rows = track if isinstance(track, list) else [row for records in track.values() for row in records]
            if "itemsReturned" in data and data["itemsReturned"] != len(rows):
                raise StageError("Cytoband API row count does not match the returned records.")
            rows = [[r["chrom"], r["chromStart"], r["chromEnd"], r["name"], r["gieStain"]] for r in rows]
        except (ValueError, KeyError, TypeError, AttributeError) as error:
            if isinstance(error, StageError):
                raise
            raise StageError("Invalid UCSC cytoband JSON response.") from None
    else:
        rows = [line.split("\t") for line in text.splitlines() if line.strip() and not line.startswith("#")]
    result = []
    for row in rows:
        if len(row) != 5:
            raise StageError("Cytobands require five tab-separated columns.")
        name = canonical_name(str(row[0]), species)
        try:
            if not re.fullmatch(r"[0-9]+", str(row[1])) or not re.fullmatch(r"[0-9]+", str(row[2])):
                raise ValueError()
            start, end = int(row[1]), int(row[2])
        except (ValueError, TypeError):
            raise StageError("Cytoband coordinates must be nonnegative whole numbers.") from None
        if start < 0 or end <= start or not row[3] or not re.fullmatch(r"(?:gneg|gvar|stalk|acen|gpos(?:25|50|75|100))", str(row[4])):
            raise StageError("Cytoband interval or stain is invalid; UCSC 0-based half-open coordinates are required.")
        result.append((name, start, end, str(row[3]), str(row[4])))
    if not result and not allow_empty:
        raise StageError("Cytoband annotation contains no records.")
    previous = {}
    for name, start, end, _, _ in sorted(result):
        if start < previous.get(name, 0):
            raise StageError("Cytoband intervals overlap or are duplicated.")
        previous[name] = end
    return sorted(result)
