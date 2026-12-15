# Workspace shared cache

Implemented from the owner-approved design on 2026-12-09. See
[README](../README.md) for commands, [project structure](PROJECT_STRUCTURE.md)
for source locations, and [development plan](DEVELOPMENT_PLAN.md) for pending
scientific milestones. The implementation uses only the Python standard library.

## Policy

Decisions are made for each artifact, not for the entire run. The curated human
profiles are `human-defaults-v1:hs1` and `human-defaults-v1:hg38`. Eligibility
requires human identity, the corresponding catalogue genome URL, and no explicit
identity override. Custom genome inputs stay local. Standard annotation downloads
can be shared independently; normalized S03 results additionally require the
standard annotation choices and chromosome selection. A verified synthetic demo
profile is isolated from human data and uses exact, embedded fixture content.

S01-S10 support whole-stage cache hits. S04/S05 require all twelve motifs in
default order and the default chromosome selection. D3U unit keys include
content hashes, the ordered motif list and the legacy extraction contract/code.
Custom D3U configurations use content-keyed private checkpoints. CSVs are
referenced by the run's `output/d3u_tables.json` export index, avoiding full copies
from the shared store. Turning export off retains internal validated tables.
S06 adds `output/d3u_bins.json` with the same reference convention. Standard
profiles, default motifs/chromosomes, standard length sources and 1-Mb bins are
eligible. Custom bin widths use private chromosome checkpoints. Unit identities
include selected paired-map content, chromosome length, bin width and the legacy
statistics contract. They exclude worker limits, plotting and S07 settings.
S06 does not change S01-S05 method fingerprints or their cache eligibility.
S07 adds `output/d3u_statistics.json`. Numeric tests, chromosome annotations,
global Poisson BH, annotated peaks, significance filtering and the method report
are separate units. Eligibility is per artifact: default tests/BH can remain
shared when alpha or annotation settings are custom, while custom filtered or
annotated outputs remain private. Numeric keys include S06 content, background
radius, method and numeric backend; annotation keys use peak bounds, chromosome
length, relevant cytobands and radii. BH is global, not per chromosome. Alpha
does not enter test/BH keys. These adapters do not alter S01-S06 fingerprints.
S08 adds `output/circos_figures.json`. Individual lossless PNG masters, requested
JPEG derivatives and the six-cell panel are separate units. Default eligible
reference/bin/cytoband profiles at 600 DPI can share artifacts; custom resolutions
remain private. Formats do not enter master identities. Panel recipes use source
image hashes, configuration-derived title and layout. Library/FreeType versions,
font hashes and default style are included. S07 settings do not affect raw-density
image identity. The public index lists only requested formats; internal PNG
masters may remain registered even when exporting JPG only.

S09 adds `output/cenp_b_analysis.json`, referencing the two CENP-B CSVs rather
than copying shared data into each run. Its default eligibility follows S03's
standard human reference, annotations and chromosome selection (plus the
isolated exact demo profile). D3U motifs, statistics, image options and workers
do not enter S09 identity. Each chromosome has an atomic sites-fragment/summary
unit keyed by prepared sequence content/length, chromosome, acen bounds,
assembly/species and scanner method. Custom/off results stay private. Final
sites and summary CSVs form one validated bundle; the public index is written
only after complete-stage validation. Interrupted chromosomes restart; completed
valid units survive interruption and changes to worker limits.

S10 adds `output/cenp_b_figures.json`. Histogram checkpoints depend on S09 table
content, assembly, bin size and histogram method, excluding DPI/formats/style.
Their shared eligibility follows S09 standard references at the default 1-Mb
width. Image units additionally require the default 600 DPI for sharing; custom
DPI still reuses eligible shared histograms. Individual/panel PNG keys include
the selected histogram values, chromosome summaries, cytobands, assembly, DPI,
renderer/style/library/font identity. Overviews are redrawn from histogram data,
not assembled from rasters; repairing one image does not require redrawing
another. JPG derivatives depend on validated master content. Format-only changes
reuse masters; DPI changes do not recount or rescan. Custom/off artifacts remain
private under the same policy. Final-index publication follows all validation.

S11 is run-local: validation notes, requested-file selection, the English guide
and their common publication bundle use private content-keyed checkpoints.
`output/results.json` references existing local/shared deliverables and records
their registered sizes/hashes; no CSV or raster payloads are duplicated. Before
reusing format-validation notes, S11 checks file integrity under the same policy.
Whole-stage reuse also checks selected references before final publication.
Changing run-only workers or report settings invalidates S11, not scientific
stage identities. A common receipt plus completed S11 state determines current
success; partially published or old public documents alone are not sufficient.

S11 independent file checks and its final integrity guard can run in bounded
spawn workers using the configured global/S11 ceiling. Per-file validation recipes
are unchanged by scheduling, so existing complete notes remain reusable. Children
write only their independent private unit receipts and cache screening hints under
existing rules; the parent owns run state, ordering, logs and final publication.
The integrity guard remains active on whole-S11 reuse. No scientific validators,
hash policy, cache payloads or scientific-stage identities change for this feature.

Windows screening-record writes are best effort only for sharing/access-denied
errors 5/32/33. Concurrent readers/writers of the same optional verified-metadata
hint can otherwise cause `os.replace` to fail. The checksum has already been
verified or known validated bytes published before saving this hint. Losing the
hint causes a later reader to rehash; it never bypasses content verification.
Other errors and all authoritative object/manifest/checkpoint writes remain fatal.
Private M4 stage receipts can reference content-keyed checkpoint generations
within their own stage directory. Cross-stage and input-directory references
remain rejected; other stages retain their narrower signature-directory boundary.
M4 console reporting is an execution observer, not part of scientific recipe
identity. Existing completed and partial caches remain reusable after display
changes. Cache preflight checks candidate metadata before the work bars; actual
reuse still validates content. Each chromosome is published immediately, then
a final aggregate pass verifies registered checkpoint groups under the same
metadata/hash policy. Shared bundle validation is performed once per group;
duplicate full CSV hashing is not introduced for display purposes.

S04/S05/S09/S11 worker limits are execution-only configuration; changing them does not
invalidate scientific results. Spawn workers commit independent chromosome units
under the same existing cache/blob locks or private completion receipts. They do
not write the run state or event log. The parent verifies durable unit metadata,
then binds artifacts in original chromosome order. Only small metadata crosses
process boundaries. Completed units remain reusable across worker-count changes,
interruption and worker failure. Complete shared-stage hits do not spawn workers.
Default reference chromosome units can also be
reused when a run requests a custom chromosome subset; the subset's aggregate
and prepared directory remain private. A private copy is used for files exposed
inside that run, so editing them cannot alter shared cached data. Changing plot
DPI, motif selection or unrelated analysis settings does not invalidate reference
preparation. Future statistics/plot adapters must explicitly declare relevant
defaults, inputs, software dependencies and method versions before enabling
sharing; no unimplemented scientific stage is treated as completed.

## Layout and identity

```text
workspace/
  cache/
    objects/<sha256-prefix>/<sha256>       # Unique file bytes
    artifacts/<recipe-id>/manifest.json   # Completed file bundle
    artifacts/<recipe-id>/data/           # Named, cache-managed file views
    artifacts/<stage-id-hash>/stage.json  # Completed shared stage
    catalog/profiles/                     # Source hints for the setup form
    catalog/verified/                     # Integrity screening records
    work/                                # Unpublished and resumable work
    locks/                               # OS-released per-recipe/object locks
    quarantine/                          # Invalid data retained for diagnosis
  <run-id>/
    input.json
    input/                               # Private/custom inputs
    output/state.json                    # Run-specific state
    output/artifacts.json                # References used by completed stages
    output/logs/                         # Run-specific events
```

File bytes are addressed by SHA-256. Artifact recipes identify the source
profile/version, relevant parameters, method/code identity and upstream content
identity. Shared keys exclude run IDs, output locations, parent completion UUIDs
and timestamps. Stage code identity conservatively includes the adapter module
and reference parser; code changes may require recomputation even if they do not
change scientific results. Raw download recipes remain separate, permitting
reuse of a verified source without repeating its HTTP transfer.

Recognized UCSC genome downloads retain the existing provider MD5 check. The
provider checksum snapshot is pinned by the source/profile recipe; ordinary runs
do not silently refresh a published reference. New source/profile releases need
new identity. Cached scientific manifests contain cache references rather than
producer-run paths or private logs. Directory collections describe registered
files and can expose a cache-managed chromosome directory without making one
genome-sized directory for every run.

Cache-internal named views use hard links to objects when available. They stay
inside the cache and are application-managed immutable data. Files copied into
a private run never use writable hard links to shared data. Where hard links are
unavailable, internal views use copies, so physical space savings are smaller.

## Configuration and paths

New templates use schema 4 and contain:

```json
"cache": {
  "mode": "default_only",
  "profile": "human-defaults-v1"
}
```

`off` forces run-local generation. A URL may then be downloaded again. Schema 3
local inputs remain readable. Successful cache-backed reference updates upgrade
the input to version 4, retain its original source/history and keep the run ID
and paths. Existing legacy datasets are not moved or deleted. Existing old-format
outputs are not automatically imported into the cache; a valid new shared result
is built on the first miss. Large-data migration/import is separate work.

A local `location` remains a run-relative string. A shared location is:

```json
{
  "storage": "cache",
  "artifact_id": "<64-character-hex-recipe-id>",
  "member": "genome.fa.gz"
}
```

Member `.` names a registered directory bundle. The cache resolver constructs
the path inside the selected workspace. Absolute paths, parent traversal,
unregistered members and redirected cache locations are rejected. The ordinary
run path resolver remains confined to the run. Moving a run **with its referenced
workspace cache** preserves bindings. Moving only a cache-backed run does not
make its shared input self-contained; keep the cache or regenerate the required
standard assets. A portable export command is not implemented.

## Publication, resume and integrity

Default cache misses build in cache work directories. A unit is validated before
its file objects and bundle manifest are atomically published; only the completed
manifest is eligible for reuse. Completed units survive interruption. Shared HTTP
partials live under cache work and can be resumed by another run using the
existing ETag/Last-Modified and range checks. New processes wait on the same
per-artifact OS lock, report `CACHE_WAIT`, and recheck after acquiring the lock.
Writers acquire stage, unit and object locks in that order. Ctrl+C cancels waits;
OS locks release when a process exits. No network-wide/NFS locking guarantee is
claimed: this implementation targets the local workspace filesystem.

Content hashes are calculated when publishing. Normal reuse screens immutable
objects by size, modification/change time and registered content identity. A
changed file is rehashed; unchanged metadata can reuse a prior hash verification.
This is not protection against an administrator deliberately preserving file
metadata. `run <run-id> --verify-inputs` also forces full shared-content checking
for that invocation. Long checks report progress. Cache views must match the
registered object, and copied views are checked separately. Invalid artifacts
are not reused; affected entries are retained in quarantine while rebuilding.

Stage finalization runs after both new publication and a shared-stage hit. This
repairs interruption between completing an artifact and updating input.json.
Each run retains its own completed/blocked/failed/interrupted state and provenance;
`CACHE_HIT` does not replace the stage state. A hit completes the stage and emits
`SKIP`. Cache misses, publication and waiting have explicit console/events actions.
Download progress also includes a compact ASCII bar alongside the existing byte
counts, percentage, rate and ETA. Resumed transfers start the bar at their actual
offset; unknown totals are labelled without inventing a percentage. The display
works in a terminal and in periodic redirected output, without new dependencies.
Activity scopes retain measurements even inside the two-second display throttle.
Their final update is forced before proceeding: `COMPLETED` reaches the known
total, while `FAILED`, `BLOCKED` and `INTERRUPTED` keep actual progress and clear
the ETA. A stopped download reports the bytes persisted in its partial file.
Completed transfers are closed independently from later checksum/publication
work, so a later validation failure does not relabel a completed transfer.
Forced process termination or power loss cannot redraw an old terminal; normal
restart recovery still checks saved artifacts and partial-file offsets.

## Inspection, retention and acceptance

### D3U browser-link correction

The Ensembl-to-UCSC D3U link correction does not require deleting the workspace
or cached reference genome. S04/S05 identities include the adapter fingerprint
and selected browser assembly. Re-running the same Run automatically creates
corrected D3U table artifacts, while valid S01-S03 reference assets remain
reusable. Downstream stage identities can change because CSV hashes change;
scientific counts, coordinates, statistical values and figure data are not
changed by the URL repair. Content-identical downstream units can still be
reused. The old cached objects remain retained under the normal no-eviction
policy, so corrected tables may require additional disk space. Old archives are
not edited; make a fresh Export from the completed corrected Run.

### Inspect and test reuse

```bash
python main.py cache status
python main.py init --demo
python main.py run <first-demo-run-id>
python main.py init --demo
python main.py run <second-demo-run-id>
python main.py run <second-demo-run-id> --verify-inputs
```

S02 groups chromosome progress in the console: one metadata-only cache preflight,
aggregate integrity and preparation bars, and a final cache summary. Preflight
candidates still undergo normal integrity and format validation before reuse.
Individual checkpoint publications remain durable immediately; only reporting is
batched. Failure and interruption retain actual counts instead of showing 100%.
Per-chromosome cache events remain available in the run's `events.jsonl`.

The second independent demo run reuses S01-S05; S00 validates its own input.
The same run's next launch can reuse all six. `cache status` is read-only and
counts object payload bytes and completed bundles. This count excludes work,
quarantine, metadata and fallback copies. No automatic cleanup or eviction is
implemented. Deleting a run does not delete shared objects.

Tests use small deterministic genomes, an isolated loopback HTTP test endpoint and real
child processes. They exercise cross-run reuse/no repeated parsing, curated-source
single download and MD5 validation, cross-run HTTP resume, private-output isolation,
cache-off behavior, corruption/recovery, path confinement, deduplication, concurrent
single-writer publication, interrupted publication, schema compatibility and
workspace relocation. No full human genome download or scientific scan is part
of this cache implementation acceptance.
