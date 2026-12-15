# Portable result export

Run the command from the project root after S11 has completed successfully:

```bash
python main.py export <run-id>
```

`<run-id>` is the identifier printed by init, not a literal folder to create.
For a non-default workspace, retain the global workspace option:

```bash
python main.py --workspace test_workspace export <run-id>
```

The operation checks the current input configuration, completed S11 state,
common completion receipt and registered result catalog. Missing or stale
publication requires running the normal pipeline first. Export itself never
executes scientific stages, downloads genomes or redraws figures. It uses the
existing run OS lock to avoid concurrent pipeline/export writers. Pipeline
state, checkpoints, inputs and scientific output bytes remain unchanged.

## Prerequisite and compression

Install the 7-Zip command-line tool on the machine performing export. A `7zz`,
`7z` or `7za` executable must be on PATH; the standard Windows 7-Zip installation
directory is also checked. The program checks availability before the dialogue
and reports an actionable error if absent; it does not install software.

An actual `.7z` archive uses LZMA2, compression level 9, a 64 MiB dictionary and
solid blocks limited to 1 GiB. One 7-Zip process uses internal threads capped by
`execution.max_workers` in input.json and available logical CPUs. Override only
this export's ceiling with:

```bash
python main.py export <run-id> --workers 2
```

This does not change input.json or stage_workers. There is no automatic RAM
cap. Dictionary size is not total RAM consumption; lower the thread limit if
needed and measure consumption on your machine. Compression can take time and
does not guarantee a substantial reduction for PNG/JPG. Tool version and actual
compression settings are recorded in the portable manifest. A resumed export
uses the current configured ceiling or the explicit export override.

## Selection dialogue

Enter accepts the displayed Default; Ctrl+C cancels. All result files and their
formats come from the current S11 results.json, never an unrestricted scan of
the workspace.

1. Choose all available result files, choose by group (default), or cancel.
   All bypasses the five group questions and proceeds to review.
2. The groups are D3U tables, D3U statistics, Circos figures, CENP-B tables and
   CENP-B figures. Each offers all, none (default), or selection within the group.
   Empty groups are explicitly identified and require no question.
3. D3U tables subdivide into occurrences, individual motifs, paired motifs and
   integrated maps. Circos subdivides into individual/panel images; CENP-B
   figures into individual/2-column/3-column images. Leaf lists show index,
   filename, format, size and distinguishing result attributes.
4. Enter indices, ranges such as `1,3-5`, or exact unambiguous filenames separated
   by commas. An empty leaf selection means none. Invalid inputs are rejected
   completely and reprompted; ambiguous names require a numeric index. PNG and
   JPG can be chosen independently.
5. Review the selected files, count and uncompressed bytes. Create archive,
   change selections (default), or cancel. Editing a group preserves other
   groups. An empty result selection cannot create an archive. Only Create
   archive allocates a new export directory and starts copying.

Valid empty tables and valid zero-site images are selectable. Genomes,
annotations, checkpoints, histogram intermediates and unlisted image masters
are excluded, including when choosing all.

## Files and portability

Each new export has a unique ID and never replaces an existing export:

```text
workspace/<run-id>/archive/<export-id>/
  results.7z
  results.7z.sha256
  export_state.json
```

During work, the same directory also holds `staging/` and an unfinished
`results.pending.7z`. These are internal recovery files, not download targets.

Inside the archive:

```text
<run-id>/
  export_manifest.json
  README_Export.txt
  d3u/{occurrences,individual,paired,integrated,statistics}/
  circos/{individual,panel}/
  cenp_b/{tables,individual,panels}/
```

Only populated directories exist. Files sit directly beside one another inside
their category; no result-identity or hash-named subfolders are created. For
example, circos/panel contains genome_density_total.png and
genome_density_total.jpg when both are selected. Original scientific filenames
and byte contents are preserved. Selected destination names are checked before
creating or copying files, including case-insensitive collisions for portable
extraction. A collision stops the export with an explicit error instead of
overwriting or silently renaming a file. All member paths are relative to the
extracted run folder; result IDs remain in export_manifest.json.

This direct-file layout uses portable-results-v2. Existing completed archives
are unchanged. Unfinished exports from the older hash-folder layout are retained
but not offered for resume by this version; create a new export for the new
layout. No pipeline rerun is needed for this layout change.

The generated manifest contains only selected files, their original result
identifiers, package-relative paths, sizes, SHA-256 values, run/export IDs,
relevant scientific settings and compression details. It contains no physical
cache paths. The generated guide describes only this selection. The original
workspace-dependent results.json and README_Results.txt are not copied as the
portable catalog. The two generated metadata files are always included.

## Progress, interruption and recovery

Export validates selected source references, checks existing staging copies and
checks free space. Space planning conservatively allows missing staging bytes
plus an incompressible archive and metadata; available space can still change
during work. Staging copies are ordinary independent copies, not hardlinks.

Total copied-byte progress is displayed above the current file's byte progress.
Copied bytes are SHA-256 checked against the S11 record before the file is
committed to staging. Compression displays 7-Zip's own percentages. Unknown
activities are not assigned invented percentages. Non-interactive output uses
throttled snapshots rather than terminal cursor movement.

After compression, `7z t` checks the archive and SHA-256 is calculated. The final
filename, checksum sidecar and successful export state are published only after
those checks. Completed staging is then removed. If cleanup is refused by the
filesystem, the valid archive remains completed and a cleanup warning appears.

After Ctrl+C or failure, rerun the same export command. Matching unfinished
exports are offered by ID, alongside new export/cancel choices. Valid copied
files are reused after size/hash verification; partial or damaged copies are
recreated. Compression/testing/checksum work restarts safely from staging.
An export with a different results publication is not offered for resume.
Unexpected staged files or filesystem redirects are rejected rather than
silently included. Export state is separate from scientific checkpoint state.

Exit status is 0 for successful export or explicit menu cancellation, 1 for an
export/tool/filesystem failure, 2 for invalid CLI/configuration, and 130 for
Ctrl+C. No success is announced for an untested archive.

## Download and verify

Transfer results.7z and results.7z.sha256 with your normal SSH/SCP client. Export
does not connect to a client machine or initiate network transfers. Verify the
downloaded archive against the sidecar before extracting. For example, from the
download directory on a system with sha256sum and 7-Zip:

```bash
sha256sum -c results.7z.sha256
7z t results.7z
7z x results.7z
```

Use `7zz` instead if that is your installed executable name. On PowerShell,
`Get-FileHash results.7z -Algorithm SHA256` prints the hash for comparison with
the sidecar. Inside the extracted run folder, export_manifest.json records the
individual payload hashes for further comparison.

## Small-fixture verification

```bash
python -m unittest tests.test_run_export -v
```

Most tests use tiny private/shared results and an explicit archive test double
to check selection, byte parity, confinement, progress, failure and recovery.
They do not establish real 7z interoperability. A separate real 7-Zip test
compresses, tests, extracts and compares tiny payload hashes when the executable
is installed; otherwise it is explicitly skipped. No real-genome test or machine
RAM/throughput benchmark is implied by these checks.
