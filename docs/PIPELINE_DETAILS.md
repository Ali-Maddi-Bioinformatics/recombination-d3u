# Pipeline execution and implementation details

This reference contains the detailed configuration, checkpoint, cache, worker,
console and stage notes moved from the main README. For the scientific method
and the current hs1 analysis, start with the [README](../README.md).
The unified pipeline implements S00-S11; setup alone does not run analysis.
Legacy colony and empirical analyses are documented separately in
[Legacy analysis](LEGACY_ANALYSIS.md).

## Execution reference

### Run configuration setup

`main.py` creates and validates isolated runs using the Python standard
library for configuration setup. Use the `run` subcommand to execute the pipeline.
New runs use this layout, without project-level input/output folders:

```text
workspace/
  <run-id>/
    input.json
    input/
      genome/
    output/
      .run_identity.json
```

Console questions and sections have separate divider lines and extra spacing.
Errors appear in a distinct `[ERROR]` block followed by an explicit instruction
to answer the same question again; warnings use `[WARNING]`. These markers
remain readable without color. Auto color is enabled for detected ANSI-capable
terminals; redirected output, `TERM=dumb`, and `NO_COLOR` disable auto color.
Windows console virtual-terminal support is enabled when available. IDE
consoles differ: force color only if the console supports ANSI, or disable it
if escape codes are displayed. Explicit CLI color options override auto mode.

```bash
python main.py init --interactive --color auto
python main.py init --interactive --color always
python main.py init --interactive --color never
```

Errors are red, warnings yellow, headings/default labels cyan, and successful
validation/save messages green. No additional terminal library is required.
Input is bright green while typing in a real ANSI terminal and resets color
on completion, Ctrl+C or EOF. Responses are not reprinted after entry. Values
in the final review retain green styling. IDE consoles may render their own
input editor; redirected/non-terminal input is not decorated with live input
escapes.

```bash
# Create a new template with approved human defaults.
python main.py init

# Complete the numeric input form.
python main.py init --interactive

# Read-only validation by the ID printed after setup.
python main.py validate <run-id>

# Reload an existing run and reserve/verify its output folder.
python main.py --run <run-id>

# Optional execution workspace inside the project.
python main.py init --workspace workspace/testing
python main.py --workspace workspace/testing validate <run-id>
```

No arguments in a terminal offers template or guided setup. Each new run
receives a stable UTC millisecond timestamp and unique suffix. Declining save
creates no run files; setup never overwrites an existing input. The output
ownership marker is not a scientific completion marker. Missing references
are reported separately from invalid settings. `validate` is read-only.

All local configuration values and examples are relative to the selected run
folder, which contains `input.json`. Defaults are `input` and `output`; genome
examples are `input/hs1.fa.gz` and `input/chromosomes`. Annotation examples are
`input/Human_Genome_Chromosomes_length.csv` and `input/Human_Cytobands.tsv`.
Custom output paths such as `output/figures` stay inside the same run.

Parent-directory segments, absolute paths, drive-qualified paths, UNC paths,
and home shortcuts are rejected. Resolved symlink/junction destinations must
also remain inside the selected run. Invalid local paths in the form produce
an explanation and repeat the question. Paths are not silently rewritten to
another location. Source files supplied manually must already be placed inside
that run; URLs remain complete HTTP(S) addresses. Setup itself does not copy
external user paths or download genome data. Explicit earlier-run reuse is
described below. On restart, select the existing run ID.

Question 04 inspects `input/genome` and offers numbered choices for detected
FASTA files, gzip-compressed FASTA, ZIP archives containing sequence-file names,
and candidate chromosome folders with immediate FASTA files. Invalid/unreadable
items and filesystem aliases are not offered. Inspection reads only small
headers or archive metadata; it does not validate assembly identity, complete
chromosome coverage, checksums, or ZIP extraction safety. The reference-preparation
stages perform the content checks described below. If no usable inputs are detected, the form
states that explicitly and shows relative-path and URL examples such as
`input/genome/hs1.fa.gz` and `input/genome/chromosomes`.

Earlier canonical run folders in the same workspace are also searched under
their `input/genome` folder. Options show the origin run ID, its relative source,
format and size. Selecting one schedules an independent copy into this run's
`input/genome`, never a reference escaping into another run. Copying begins only
after the final Save confirmation; cancellation creates no run/copy. It reads
4 MiB blocks, reports progress, preserves original files, and never overwrites
a destination. A source change after listing or during copying is rejected.
Only detected FASTA files are imported from chromosome folders. Source-run
provenance is recorded beside the copy; scientific identity remains unverified.
This operation consumes disk space for the new copy. An interrupted copy keeps
the saved configuration and reports that fact; partial folder copies carry an
incomplete marker and are not offered for reuse. Downloading and extraction
are performed by S01-S03 during `run`. A new empty run continues to default to
its suggested UCSC URL; existing candidates can be selected explicitly.

Console paths are run-relative (`input.json`, `input`, `output`), without
revealing project or disk ancestry. The `--workspace` option is
project-relative and cannot escape the project. `--config` can still select
an existing input.json inside the configured workspace, but a new run's
configuration location is generated automatically. Run/configuration links
cannot redirect selection to another folder. Scientific APIs below are legacy
implementation references; their former two-path main.py dispatch is disabled
so it cannot bypass run selection. Existing legacy datasets are untouched.

Guided setup contains 21 questions in seven sections, with numbered options,
explicit `Default:` labels and conditional custom-value questions. Numeric
examples match defaults, including 600 DPI. New configurations select human,
hs1, its UCSC genome and annotation sources, all 25 human chromosomes, all 12
D3U motifs, and CENP-B enabled. Other species can be recorded with a manual
assembly/chromosome list. The human-only automatic identity-validation
limitation is a non-blocking note after all fields have been entered, before
save, or at the end of standalone validation. It does not itself constitute a
missing prerequisite or assert that scientific analysis of another species is
supported or unsupported. Setup alone performs no scientific analysis.

Custom D3U lists must be non-empty subsets of the twelve default patterns.
Other patterns, empty entries, and duplicates are rejected immediately at
question 08 and the custom-list question repeats. Case is ignored and valid
entries are normalized to uppercase. The same restriction applies when reading
an edited input.json file.

Source identity may be identified from recognised UCSC/NCBI resource URLs or
one adjacent assembly report inside the run (up to 1 MB). A filename alone is
not evidence of species/assembly. Mismatches offer explicit numeric choices
and record overrides. Unknown identities remain unverified. Setup makes no
network requests or sequence scans; S01-S03 check resource availability and
sequence/annotation compatibility during `run`. Local metadata links cannot escape
the run. The review shows chosen values and paths before saving.

New configurations use schema version 4. Version 3 local-input configurations
remain readable; cache-backed updates use version 4:

| Field | Meaning |
|---|---|
| `schema_version` | Integer `4` for new runs; version `3` remains readable |
| `cache` | `mode`: `default_only` (default) or `off`; versioned profile `human-defaults-v1` |
| `run` | Generated `id` matching the run folder, optional `title`, ISO `created_at` |
| `paths` | `input_dir` is `input`; `output_dir` defaults to `output`, separate from input |
| `reference.source` | `{kind, location}`: `fasta`, `chromosome_directory`, or `url`; prepared location can be a structured cache reference |
| `reference.chromosome_sizes` | `{kind, location}`: `url`, `local`, or `calculate` (null location) |
| `reference.cytobands` | `{kind, location}`: `url`, `local`, or `deferred` (null location) |
| `reference.verification` | Species/assembly records with `status`, `selected`, `reported`, `evidence` |
| `reference.history` | Successful preparation records with `asset`, `previous`, `current`, `validated_at` |
| `chromosomes`, `motifs` | Selected chromosome names and D3U expressions |
| `analysis` | Bin size, local background, annotation radii and alpha |
| `outputs` | Requested D3U exports, statistics, Circos, formats and DPI |
| `optional_analyses` | Boolean `cenp_b`, enabled by default |

Unknown fields, duplicate JSON keys, invalid numbers and escaping paths are
rejected. Moving a local run preserves its internal relative paths; a shared-cache
run also needs its referenced workspace cache. Old source data and results are not silently
moved, migrated or regenerated. The Git ignore rule excludes `workspace/`.

Reference-preparation stages call
`recombination.config.run_config.record_prepared_reference(input_file, asset, local_path, kind=..., validator=...)`.
The artifact must be inside this run or a registered workspace cache bundle and
pass the required stage content validator before an atomic input update. Downloaded genomes become local
`fasta` sources; split genomes become `chromosome_directory`. Prepared lengths
and cytobands become local sources too. Updates preserve run identity and
original-source history. Failure leaves input unchanged; identical updates do
not duplicate history. The runner supplies execution/checkpoint infrastructure;
S01-S03 adapters call this hook after validating acquired/prepared artifacts. The hook
does not perform downloads or analysis.

Exit statuses: `0` for successful setup/validation with available paths, `2`
for invalid input/setup, `3` for valid settings with pending prerequisites,
`130` for interrupted interactive setup.

```bash
python -m unittest tests.test_genome_inputs tests.test_console_ui tests.test_run_config tests.test_setup_form tests.test_run_workspace -v
```

### Durable pipeline traversal

```bash
python main.py run <run-id>
python main.py run <run-id> --verify-inputs
python main.py --workspace workspace/testing run <run-id>
```

Run the same command after stopping. Traversal starts with S00 every time;
valid completed work is reported as `SKIP` and retains its `completed` state.
The IDE entry point is still `main.py`; set its arguments to `run <run-id>`
to test the runner. No arguments continue to open the setup menu.

S00 validates the entire saved configuration and publishes a small validation
receipt. S01-S03 implement reference preparation. S04-S05 implement chromosome
D3U extraction and maps (see below). S06 builds legacy-compatible
D3U bin counts. S07 computes legacy-compatible Poisson statistics and regional
annotations. Missing prerequisites block dependent stages; unrequested branches
are disabled. S08 renders Circos figures; S09 scans CENP-B candidates.
S10 renders CENP-B figures from saved S09 tables, and S11 publishes the final
result catalog and guide.

Execution metadata lives inside this run's chosen output folder:

| Relative path (default output folder) | Contents |
|---|---|
| `output/state.json` | Latest stage states, input hash cache and traversal summary |
| `output/run_manifest.json` | Stage graph, method versions and integrity policy |
| `output/logs/events.jsonl` | Timestamped structured actions with run/stage IDs and reasons |
| `output/pipeline/<stage-id>/<signature>/complete.json` | Validated stage completion receipt |
| `output/pipeline/<stage-id>/<signature>/units/<unit>/` | Validated unit receipts and generated files |
| `.pipeline.lock` | Run-wide OS writer lock; released automatically when the process exits |

Stage states are `pending`, `blocked`, `running`, `completed`, `failed`,
`interrupted`, `stale`, and `disabled`. `reused` is a summary count, rather than
a separate stage state. Ctrl+C retains settings and valid completed units;
unvisited stages remain pending. A stage failure blocks its consumers while
independent work can continue. Console output shows each stage/action and a
final count; detailed events are recorded in the run log.

Private reuse requires matching relevant settings, method version, upstream completion
identity and verified output bytes. Private generated outputs are SHA-256 checked on
every reuse, including same-size corruption; shared outputs use the integrity
policy in the cache section below. Local inputs declared by
adapters are initially hashed in 4 MiB blocks. Later launches reuse their hash
only when size, modification time and change time are unchanged. This metadata
screen is a performance policy, not proof against deliberately preserved file
metadata: `--verify-inputs` forces full input hashing. S00 itself has no large
external inputs.

Changing a stage's settings/method or repairing its output changes its completion
identity and invalidates consumers. Other branches remain reusable. Stage
adapters explicitly select relevant settings, checkpoint units and validators.

Outputs are produced in temporary directories, validated, flushed, published
as separate generations, and covered by an atomically replaced receipt only
after publication. A receipt is required for reuse. Partial generations are
retained for diagnosis and never silently accepted; automatic cleanup is not
implemented. JSON state is also replaced atomically. Malformed state is kept
as `output/state.corrupt-<id>.json` and reconstructed from checked receipts;
incompatible state versions require explicit migration. An incomplete final
event line is preserved separately before repairing the event log. OS writer
locking prevents two pipeline executions of the same run, including when a
different output path is selected. Avoid editing inputs during execution.

Runner exit statuses: `0` all requested stages completed/reused, `1` stage
failure, `2` invalid configuration or execution precondition (including a busy
run), `3` pending prerequisites or unimplemented handlers, `130` interruption.
With S11 integrated, a valid requested run completes S00-S11 and returns `0`.
Subsequent invocations reuse valid scientific artifacts and final checkpoints.
Exit `3` still indicates a missing prerequisite; it does not itself mean failure.
S09 requires valid nuclear acen annotations.

The S00-S11 implementation, including S11 multiprocessing, is complete and
owner-approved. The owner reports testing the current pipeline on real data with
apparently correct results and no observed issue. This manual normal-path report
is separate from automated fixture tests and the deferred comparison with
archived hs1 outputs. No measured real-data speedup or peak RAM is claimed.
Existing setup/validation flags keep
their earlier behavior; `--run` does not launch the stage runner.

```bash
python -m unittest tests.test_pipeline_runner tests.test_genome_inputs tests.test_console_ui tests.test_run_config tests.test_setup_form tests.test_run_workspace -v
```

### Portable result export

For a completed Run, create a selected, self-contained result archive:

```bash
python main.py export <run-id>
python main.py export <run-id> --workers 2
```

7-Zip CLI (`7zz` or `7z`; `7za` is also recognized) must be installed. The
command checks it before asking for selections. Choose all available results
or select groups/subgroups/files, review the list, then explicitly create the
archive. It reads the current valid S11 catalog and resolves shared-cache files
automatically, without rerunning analysis or changing scientific outputs.

The final files are `workspace/<run-id>/archive/<export-id>/results.7z` and
`results.7z.sha256`. Each archive contains selected unchanged results and a
portable manifest/guide. No genome, reference or pipeline checkpoint is included.
Rerun the same export command to resume an interrupted export; valid staging
copies are reused, while interrupted compression restarts. Completed exports
are never overwritten. Download the archive/checksum separately using your
preferred SSH/SCP client. See [Export usage and recovery](EXPORT.md) for
selection details, resource settings and checks after downloading.

### Reference preparation (S01-S03)

Start with a tiny synthetic fixture, not a human-genome download:

```bash
python main.py init --demo
python main.py run <demo-run-id>
python main.py run <demo-run-id>
```

Use the ID printed by the first command. The demo has three deliberately tiny
sequences (`chr1`, `chr2`, `chrM`), a synthetic assembly label and synthetic
cytobands. It is not biological reference data. First execution prepares the
reference; second execution reports S00-S03 `SKIP`. For IDE use, run `main.py`
with arguments `init --demo`, then `run <demo-run-id>`.

For a real saved run, the same `run <run-id>` command performs:

1. **S01 — genome acquisition:** use the original local FASTA/folder or download
   the configured HTTP(S) source. Known UCSC hs1/hg38 genome URLs require the
   provider's `md5sum.txt` match before publication. Downloaded files are also
   SHA-256 covered by pipeline receipts and made available in `input/genome`.
2. **S02 — sequence preparation:** stream plain FASTA, gzip or FASTA ZIP members;
   validate DNA IUPAC symbols and nonempty records; normalize human names such
   as `1`, `chr01`, `MT` to `chr1`, `chrM`; reject duplicate identifiers/aliases
   and missing requested chromosomes. Preserve sequence case (soft masking).
   Unselected records are validated but not exported. Unsafe ZIP paths, links
   and duplicate member names are rejected; archives are never blindly extracted.
3. **S03 — annotations:** acquire annotation URLs or read local files; accept
   `Chromosome,Size` CSV and two-column UCSC sizes, or calculate selected lengths
   from FASTA. Verify every selected length. Convert gzip/TSV or UCSC cytoband
   JSON to five-column TSV, checking assembly metadata, coordinates, overlap,
   bounds and selected nuclear chromosome coverage. Coordinates stay 0-based,
   half-open. chrM needs no invented cytobands/centromere. Missing `acen` is
   reported as unavailable centromere boundaries. Deferred cytobands explicitly
   block S03 until a compatible source is supplied.

Private prepared chromosome files are available under
`input/genome/chromosomes-<signature>/`. Private receipts and generated annotation CSV,
TSV and `reference_report.json` remain under `output/pipeline/`. Standard default
reference data now live in the workspace shared cache, described below. Run-local views
use hard links to newly generated pipeline files where supported, avoiding
duplicate genome-sized storage; a streamed-copy fallback works without hard
links. Original user-supplied sequence files are not linked for writing or edited.
Treat generated reference views as pipeline-managed: editing one may affect
its linked generated artifact, which the next integrity check invalidates.

After acquisition, a genome URL becomes a local FASTA source. After sequence
preparation, it becomes a `chromosome_directory`. Prepared lengths/cytobands
become local paths. Every update is atomic, keeps the run ID/paths, and retains
the original selection in `reference.history`. Fingerprints follow that history
chain, so these internal updates do not cause repeated downloads. A later
explicit source change is honored. Annotation-only changes preserve S01/S02.
Finalization is retried even when an interrupted stage already has a valid
completion receipt, repairing the gap between artifact publication and input
updates. OS-released update locking also permits restart after abrupt exit.

Interrupted downloads retain partial bytes under `input/genome/.downloads`.
Resume requires ETag/Last-Modified and matching HTTP byte ranges. If the remote endpoint
ignores Range or the validator changed, download restarts rather than appending
incompatible bytes. Without a trustworthy validator, restart is intentional.
Known provider-checksum mismatches discard corrupt completed transfer bytes.
Rerun the same command after resolving connection or source errors. Completed
chromosome checkpoints survive interruption; a gzip/ZIP stream may still need
to be reread to reach them, without rewriting validated chromosome outputs.

Console progress uses an updating line on a terminal and periodic lines when
redirected. Downloads show a compact ASCII progress bar, bytes, total/percentage when known, transfer rate
and estimated remaining time; sequence processing shows bases and completed
selected chromosomes. Long integrity checks also report activity. Progress is
throttled, and unknown totals show `[total unknown]` without an invented percentage.
Each activity flushes its last measurement before the next operation. Successful
activities finish at 100% when the total is known; successful download EOF also
establishes a previously unknown size. Failure, blocked work and Ctrl+C retain
the last count and print `FAILED`, `BLOCKED` or `INTERRUPTED`, with no misleading
ETA. Long integrity checks and publication work use the same finalization rules.
Structured progress events contain the same measurements for future clients.
During S02, chromosome cache candidates are checked together before preparation.
The console shows aggregate integrity and prepared-chromosome bars, followed by
one cache reuse/miss/save summary. ANSI-capable terminals update two rows in place;
other consoles and redirected output receive periodic snapshots. Detailed events
remain in `events.jsonl`. Each chromosome is still published independently so an
interruption preserves completed checkpoints. Candidates are hints, not verified hits.

Compatibility checks and checksums establish computational consistency; local
FASTA headers alone do not prove species/assembly identity. Provider/adjacent
metadata are used conservatively, with explicit mismatch review/overrides.
No fallback to another genome assembly is performed. The downstream stages
use the saved scientific settings; the preserved legacy colony code is unchanged.

### D3U extraction and tables (S04-S05)

`python main.py run <run-id>` now processes S04 and S05 after reference preparation.
S04 depends on prepared sequences (S02), so annotation-only changes do not rescan
DNA. Each worker reads one chromosome into memory and uses the legacy independent,
case-insensitive, non-overlapping regex search for each selected motif. Motifs
within a chromosome remain sequential; chromosomes can run in parallel as described
below. Chunked matching is not implemented. Each chromosome has a durable,
content-keyed checkpoint; unfinished chromosomes restart while valid completed
chromosomes are reused. Unknown scan progress reports match counts/activity,
not an invented scanned-base percentage. Reading and completed-unit totals are measured.

S04/S05 now use grouped console reporting. A chromosome cache/checkpoint preflight
is printed before the work bars; candidates still require validation before reuse.
S04 updates two fixed terminal rows: completed chromosomes and completed selected
patterns for the current chromosome (12 for the default selection). Reading,
current-pattern match counts and checkpoint publication update these rows instead
of printing a new line per operation. S05 similarly shows completed chromosomes
and registered validated maps (18 per default chromosome). Its integrated-table
phase has its own aggregate counter. After processing, a separate integrity bar
checks the published checkpoint groups, including integrated outputs in S05.
It uses the existing metadata/hash verification policy, not an unconditional
second full read of every cached CSV.

Each chromosome is still validated and saved immediately; final batch verification
does not defer publication. Failure or interruption preserves finished units and
shows actual partial counters. ANSI terminals redraw in place; other consoles
receive throttled snapshots. Warnings and cache corruption remain visible, while
the detailed original events remain in `events.jsonl`. Reporting lives outside
the scientific adapter and is excluded from recipe identity, so these display
changes preserve existing whole-stage cache keys and partial checkpoints.

The legacy `start()+1`, `end()+1` coordinates, lowercase Core/Sequence values,
`chr1` -> `chr01` table labels and pandas coordinate sorts are
intentionally preserved. End_Locus is **not** a conventional inclusive endpoint.
Current D3U browser links use UCSC with the selected human assembly (`db=hs1`
or `db=hg38`) and UCSC chromosome spelling (`chr1`, not `chr01`). The displayed
region is Start_Locus through End_Locus minus one (1-based inclusive), matching
the exact six-base D3U. The table retains its legacy End_Locus; link repair does
not alter coordinates, counts, statistics or figure data. Unknown assemblies or
nonhuman references have blank links rather than a misleading human link.
The preserved pre-pipeline legacy implementation remains a regression oracle;
its old hard-coded Ensembl links are not used by the unified D3U pipeline.
The eight retained columns are Core, Repeat, STR, Sequence, Start_Locus, End_Locus,
Chromosome_Name and Link_to_Location. Migrated distance/colony column definitions,
assignments and colony calls are commented in `analysis/d3u_pipeline.py`; their
full original implementation stays in `legacy/colonies.py` for historical reference.
The unified D3U path does not execute colony analysis or produce colony tables.

After updating code for the browser-link correction, rerun
`python main.py run <run-id>` without deleting the workspace. Existing valid
downloaded/prepared references are reused. Scientific method fingerprints and
the explicit link-assembly setting invalidate old D3U checkpoints automatically;
dependent stages may rebuild or reuse content-identical units. Corrected CSV
bytes/hashes and provenance change, but scientific values should not. Existing
archives remain snapshots; create a new Export after the run completes.

S05 builds per-chromosome individual and orientation-paired maps, integrated maps
and raw count summaries. A selected single orientation does not trigger a scan
for its absent partner. Empty selected maps have the same header and zero counts.
Integrated maps concatenate chromosomes in the configured selection order.

When table export is enabled, `output/d3u_tables.json` lists all four table
families, signal/chromosome identities, counts and their actual locations.
Local locations are run-relative; cache locations are typed references (see
[shared cache](SHARED_CACHE.md)). Files keep familiar legacy map basenames
inside their checkpoint bundles. The index avoids copying large cached CSVs into
each run. It is recreated on reuse and omitted when export is disabled; internal
tables remain available to downstream statistics/plot adapters. `output/artifacts.json`
also records the validated S04/S05 artifacts.

Shared S04/S05 results require the supported default reference profile, default
chromosome selection and the twelve motifs in default order. Custom configurations
remain run-local. Plot, binning, statistical and export-display changes do not
invalidate extraction. Damaged derived maps are rebuilt from S04 without a FASTA
rescan. S07 applies BH correction to D3U Poisson tests only.

```bash
python -m unittest tests.test_d3u_pipeline tests.test_d3u_progress tests.test_parallel_execution -v
```

Automated S04/S05 acceptance uses tiny fixtures, including an actual legacy-process oracle;
the owner separately reported successful real-data pipeline testing. Archived-result
parity remains deferred. Multiprocessing leaves the existing
hs1 network/local transfer toggle unchanged; it uses the owner's current source choice.

### D3U genomic bins (S06)

S06 consumes validated S05 paired chromosome maps and S03 prepared chromosome
lengths; it never rescans genome FASTA. It retains the old statistics formulas:
one-based inclusive bin bounds, zero-based bin indices, all bins including zero
counts, and a final bin truncated to the chromosome length. A D3U is assigned
once using `(Start_Locus + End_Locus) // 2`, followed by
`(midpoint - 1) // bin_size`. Stored S04 coordinates remain unchanged. Density is
`D3U_Count * 1000000 / Bin_Length`. chrM remains extracted in S04/S05 but is
excluded from S06, preserving the old statistics default. A chrM-only run writes
empty, header-bearing bin tables. Selected orientation pairs use only the motifs
actually extracted; missing partners are not scanned or added.

The ten bin columns are `D3U_Pair`, `Chromosome_Name`, `Chromosome_Size`,
`Bin_Index`, `Bin_Start`, `Bin_End`, `Bin_Length`, `Bin_Center`, `D3U_Count`, and
`D3U_Density_Per_Mb`. Colony calculations/columns in the adapter remain commented;
the complete original implementation stays in `recombination/legacy/`.

`output/d3u_bins.json` indexes chromosome tables, per-pair integrated tables and
the combined table through run-relative or typed shared-cache references.
Familiar `Complete_1Mb_Bin_Counts_*.csv` and
`All_Pairs_Complete_1Mb_Bin_Counts.csv` basenames are retained even for custom
bin sizes: the index's `bin_size_bp` and row bounds specify the actual width.
Integrated rows use pair-major, chromosome-sorted order, matching the old
statistics workflow. This index is available when statistics or Circos is
requested, independently of the D3U occurrence-export switch.

S06 runs sequentially with one validated checkpoint per chromosome, followed by
integrated-table checkpoints and grouped integrity verification. The console
shows overall chromosome completion above the current chromosome's pair count.
Completed checkpoints survive interruption; incomplete chromosomes restart.
Eligible standard profiles with default motifs/chromosomes, standard lengths
and 1-Mb bins share results; other configurations retain private checkpoints.
Changing only worker counts, significance/background settings, or figure settings
does not invalidate bins. Changing bin width rebuilds bins without rescanning
FASTA. Missing integrated tables are reconstructed from chromosome checkpoints.

No statistical tests or BH correction run in S06; S07 performs them. S08 now
uses S06 values to resolve the legacy Circos boundary/final-bin discrepancies.
Full archived hs1 equivalence is deferred until the owner's
relocated results become available. S06 validation currently uses tiny fixtures.

```bash
python -m unittest tests.test_d3u_bins -v
```

### Poisson statistics and regional annotations (S07)

S07 reads validated S06 bin tables and S03 prepared cytobands. It does not
rescan FASTA or recount occurrences. For each selected pair and nuclear
chromosome it selects the highest-density bin, breaking ties by count and then
the earliest bin index. The local background uses up to the configured number
of bins on each side (default 15), excluding the peak itself. The local rate is
total background count divided by total background bases; lambda is that rate
times the peak-bin length. Poisson reports `P(X >= observed)` using the existing
SciPy survival-function path or the preserved legacy fallback. Numeric backend
identity is part of checkpoint keys.

The legacy no-neighbor behavior is intentional: lambda is zero, a positive
observed count produces p=0, and a zero count produces p=1. Fold ratios retain
the old +1 pseudocounts. The peak is selected as a chromosome maximum before
testing; reproducing these legacy scores does not establish post-selection
inferential validity. Empirical and colony calls/fields/corrections are commented
in the new adapter; the original legacy implementation remains unchanged.

BH is applied once to all D3U Poisson peak tests, excluding colony tests. Both
`Poisson_Local_Q_Global_BH` and `Poisson_Local_Q_By_Signal_BH` are retained and
coincide because `Signal_Type` is always `D3U`. The significant table uses
`Poisson_Local_Q_Global_BH <= alpha`, default .05. Removing colony tests may
change global q-values versus old mixed D3U/colony outputs; it does not change
the underlying D3U Poisson tests. Pair summaries preserve the old unweighted
means/medians over all bins, including zeros.

Regional annotation uses the original acen interval, one-based inclusive
conversion, edge distances and class priority: centromeric, p_terminal,
q_terminal, p_pericentromeric, q_pericentromeric, internal. Default terminal and
pericentromeric radii are 1 Mb and 2.5 Mb. Without acen, centromere-dependent
values remain unavailable, the arm is unknown, and the old terminal/internal
classification is retained. Annotation distances are unrelated to the disabled
inter-occurrence distance columns.

`output/d3u_statistics.json` indexes `Pair_Summary.csv`,
`Per_Chromosome_Peak_Statistics.csv`,
`Significant_Peaks_Poisson_FDR_<alpha>.csv`, and
`README_Statistics_Analysis.txt` through relative or typed cache references.
No duplicate S06 bin exports are made. A chrM-only run writes header-bearing
empty statistics and a no-tests message. No significant peaks means a header-only
significant table. Missing values in CSVs are blank, preserving legacy output.

Execution is sequential. Numeric tests and annotations have independent
chromosome checkpoints; global BH, the annotated table, alpha filtering and
the report have separate atomic checkpoints. A stop during BH or publication
does not discard completed chromosome tests. Changing only cytobands/radii
rebuilds affected annotations and downstream tables, not tests/BH. Changing
alpha only rebuilds filtering/report/index. Worker limits, DPI and figure
formats do not invalidate statistics. Default eligible artifacts share the
workspace cache; custom settings stay private where they affect the calculation.
Thus a custom alpha can reuse default shared tests/BH without sharing its custom
filtered table. Progress shows chromosomes above Poisson pairs, followed by
explicit final tasks and integrity checks; BH has no invented percentage.

```bash
python -m unittest tests.test_d3u_statistics -v
```

Acceptance uses tiny fixtures, old-function comparisons, cache/private parity,
interruption/repair and targeted invalidation tests. Full archived hs1 parity
remains deferred until the owner's relocated old outputs are available.

### Circos density figures (S08)

If S08 reports a missing Python module, use the same Python environment that
runs the pipeline to check/install the pinned packages in
`requirements.txt` (including matplotlib, pycirclize and Pillow).
The runner reports safe module identifiers without exposing host paths. Missing
`recombination.*` modules indicate an incomplete project installation rather than
a third-party package to install. Fix the environment or project installation and rerun the
same run; do not clear validated upstream checkpoints or the workspace cache.

S08 consumes validated S06 paired bin tables and S03 prepared lengths/cytobands.
It does not rescan DNA, recount events or modify statistics. Raw red-track
heights are S06 `D3U_Density_Per_Mb`. Inclusive bin bounds are converted only for
display to `[Bin_Start - 1, Bin_End)`; bar widths are actual `Bin_Length`, including
the final short bin. Zero bins remain present. chrM is excluded. Thus boundary
events and short-final-bin bars can differ from legacy Circos images while
matching the already approved statistical table.

Legacy appearance is retained: red raw-density track at radii 64-94, cytobands at
97-100, two-degree sector spacing, chromosome labels and 40-Mb ticks. Each pair
uses its own genome-wide `max(density) + 2` scale; bar heights across different
pair panels do not imply a common numeric scale. Chromosomes use natural order.
Display-only chromosome normalization prevents `chr1`/`chr01` mismatches from
hiding cytobands. Colony computations/calls and inactive colony/enrichment tracks
remain preserved/commented; the old legacy module is unchanged. No significance
overlay or new statistical track is added.

One individual figure per selected pair and a portrait A4 3x2 panel are written.
With fewer than six pairs, unused panel cells stay blank. Nuclear chromosomes
with zero counts still produce valid zero-density figures. No nuclear chromosomes
produce no figures and an explicit empty index/message. The panel title uses
the configured species/assembly. The configured PNG/JPG formats and DPI apply;
defaults remain both formats at 600 DPI. Rendering uses Agg without `plt.show()`.

`output/circos_figures.json` lists the requested individual and panel exports
through relative or typed cache references. Stable basenames are
`genome_density_<safe-pair>.png`/`.jpg` and `genome_density_total.png`/`.jpg`.
An internal lossless PNG master supports panel assembly and JPEG conversion;
PNG is not listed as a public deliverable when only JPG was requested. No
genome-sized data copies are introduced. Panel assembly limits retained image
resolution to panel display needs, and figures/images are closed promptly.

Execution is sequential with individual-master, JPEG-export and panel checkpoints.
Missing panels reuse completed individuals; interrupted work retains completed
image units. Default eligible reference/bin/cytoband profiles at 600 DPI can share
images, including default masters when export formats are customized. Custom
resolution/data remain private. Recipes include source hashes, renderer code,
Matplotlib/pycirclize/Pillow/NumPy/pandas/FreeType versions and font/style identity.
Changing formats can reuse lossless masters; changing DPI only rebuilds images.
S07 alpha/background settings do not invalidate raw-density figures. S04-S07
scientific modules and cache policy fingerprints are unchanged.

Progress reports completed individual figures above current sector/render activity,
then panel/export activity and grouped integrity verification. A sector counter
does not claim pixel rendering is complete; the image count advances only after
the master is validated and published. Percentages are not invented for panel
rendering. Tiny-fixture tests cover numeric alignment, actual rendering, formats,
cache/private parity, interruption, repair and scoped invalidation. Numeric-stage
regressions explicitly stop before S08 to avoid unnecessary publication-resolution
rendering; S08 and CLI acceptance exercise the actual renderer at low DPI.

```bash
python -m unittest tests.test_d3u_circos tests.test_cache_screen_race -v
```

Synthetic individual/panel previews for visual inspection are under
`output/S08_Plot_Preview/`; these are illustrative counts, not biological results.
The owner separately reported successful manual real-data visual acceptance;
the exact DPI/format matrix and archived-image comparison are not inferred.

### CENP-B candidate analysis (S09)

When `optional_analyses.cenp_b` is true, S09 consumes the prepared S02 sequences
and S03 annotations independently of D3U. It searches both strands for exact,
overlapping matches of `XTTCGXXXXAXXCGGGX`, where X is A/C/G/T. Soft masking is
ignored. Files are streamed in 4-MiB blocks with a 16-base overlap; worker memory
does not require loading an entire chromosome. No hard RAM limit is imposed.
The standalone script and its plot-only switch remain available; that switch
does not disable a requested pipeline scan.

The public index is `workspace/<run-id>/output/cenp_b_analysis.json` (or the
configured output folder). Its `tables` entries resolve the actual local/cache
locations of `CENP_B_sites.csv` (12 unchanged columns) and
`CENP_B_chromosome_summary.csv` (21 unchanged columns). Do not assume a copied
CSV exists directly under output: the index avoids duplicating shared files.
Both final CSVs are committed together after all selected chromosomes validate.

Coordinates are 1-based inclusive: `End_Locus - Start_Locus + 1 == 17`.
Reference sequence, motif-oriented sequence, both-strand ordering and negative
overlap gaps follow the original scanner. chrM is included when selected; its
centromeric comparisons remain blank/`not_annotated`. Nuclear chromosomes require
acen annotation compatible with their length. Touching/overlapping acen rows
are merged; disjoint acen rows are rejected rather than filling gaps. UCSC
`[start,end)` becomes `[start+1,end]`. The outside count includes boundary
overlaps, which also have a separate count. No colony, Empirical, Poisson or BH
columns are added. Motif matches and acen overlap alone do not prove binding.

Assembly labels follow the saved canonical assembly. hs1 and hg38 links use the
corresponding UCSC database; unknown assemblies retain their label and have
blank browser links. This corrects the standalone scanner's former hard-coded
hs1 output without changing matching or coordinate calculations.

Each validated chromosome is a durable checkpoint. On interruption, rerun
`python main.py run <run-id>`: completed valid chromosomes are reused and
unfinished chromosomes restart. A missing/corrupt unit is rebuilt. Worker count,
bin size, significance settings and image options do not invalidate S09 scans;
sequence, relevant acen bounds, assembly or method changes do. Overall completed
chromosomes appear above per-worker scanned-base progress; final assembly and
integrity checks have explicit activity displays. `--s09-workers 1` is sequential.
S09 produces tables only; S10 consumes them for plotting.

### CENP-B chromosome figures (S10)

S10 reads S09 occurrence/summary tables and S03 cytobands, without reading FASTA
or rescanning motifs. It preserves the original start-based histogram method:
`(Start_Locus - 1) // analysis.bin_size_bp`, both strands as listed, zero bins,
and `count * 1000000 / actual_bin_length`, including the final shorter bin.
Histogram totals must agree with the S09 summary. Cytobands must be contiguous,
non-overlapping, span the chromosome and have acen bounds agreeing with S09.

Each selected chromosome, including chrM, has an individual figure. The original
two-column (12 rows) and three-column (8 rows) overviews are produced only when
all 24 nuclear chromosomes are present; chrM is excluded from overviews. Subsets
produce individuals and an explicit overview-skip message. Zero-site chromosomes
still have a plot. Original blue histograms, cytoband colors, acen boundaries,
dimensions, axes and fonts are retained. The assembly in S09 determines titles;
hg38/custom references are not labeled T2T/hs1.

All S10 images use `outputs.dpi` and `outputs.formats` in input.json, just like
the other requested figures. There is no separate CENP-B DPI field. PNG masters
support requested PNG/JPG exports; JPG-only exports keep their internal PNGs
without listing them as deliverables. The standalone plot CLI retains its old
200-DPI default; pipeline rendering follows the saved run setting (default 600).

The index `workspace/<run-id>/output/cenp_b_figures.json` (or the configured
output folder) lists requested images through local/cache references. Individual
names are `chr01_CENP_B_distribution.png` etc.; overview names are
`CENP_B_all_nuclear_chromosomes.png` and
`CENP_B_all_nuclear_chromosomes_3_columns.png`, with JPG equivalents when requested.

Histogram data has a checkpoint independent of DPI/formats. Each individual,
overview and JPEG derivative has its own checkpoint. Changing DPI redraws images
without recounting; changing formats reuses PNG masters. Damaged units are
rebuilt without repeating S09. Rendering is sequential because overview rasters
can be large: at 600 DPI the two-column panel is 15600 x 24000 pixels. Generated
image decoding uses a scoped pixel limit derived from the expected dimensions,
then restores Pillow's normal policy. No global limit is disabled.

The console shows measured counting progress, then overall completed image tasks
above current preparation/render/save activity, followed by integrity checks.
Image tasks count internal PNG masters and requested JPEG derivatives. Unknown
drawing/save durations have activity text instead of invented percentages.
Rerun the same `python main.py run <run-id>` after a stop; validated units remain
reusable. The final index is published after all requested images validate.

### Final result index and guide (S11)

A successful run produces these run-local documents under the configured output
folder (default `workspace/<run-id>/output/`):

- `results.json`: requested deliverables with analysis/family, producer stage,
  chromosome/signal/layout where applicable, format, relative/cache location,
  file size and recorded SHA-256. Large payloads remain in their original store.
- `README_Results.txt`: English guide to run identity, reference provenance,
  scientific settings, effective worker overrides, image settings, output files,
  valid empty/skipped cases, coordinates and interpretation.
- `run_manifest.json`: existing execution plan/settings, extended with provenance,
  software/method identity and the final-document references.
- `state.json`, `artifacts.json` and `logs/events.jsonl`: authoritative stage state,
  registered artifacts and current-launch events/reuse information.

Only requested S05 tables, S07 statistics/method report, S08 images and S09/S10
CENP-B tables/images are listed. Internal histogram/checkpoint files and internal
PNG masters for JPG-only exports are not listed. Colony/Empirical results and
additional undefined L1/L2 filters are not included. Scientific table contents,
filenames and calculation methods are preserved.

S11 selects from registered producer manifests, checks requested output coverage,
containment and integrity, and uses the existing table/image schemas. Format
checks have content-keyed private checkpoints. Integrity/reference checks still
run before reuse, including on whole-S11 reuse; a validation note cannot bypass
file-change detection. Shared files follow the existing metadata/hash policy;
recorded hashes do not imply that all large cached files were rehashed. Use
`--verify-inputs` for strict verification. Valid empty statistical tables, zero
counts and intentionally skipped subset panels are accepted and explained.

S11's runtime identity includes effective worker overrides, integrity mode and
software versions; report changes do not enter scientific-stage identities.
Changing only worker ceilings refreshes the final report without scientific
recomputation or modifying input.json. D3U and CENP-B coordinate conventions are
documented separately; BH is described as correction of the D3U Poisson family.

S11 file validation and the final integrity guard use bounded spawn workers,
inheriting `execution.max_workers` from input.json. Optional
`execution.stage_workers.S11` or run-only `--s11-workers` supplies a lower
stage ceiling; concurrency is also bounded by available CPUs and file count.
`--s11-workers 1` keeps validation in the parent process. The guard remains
parallel even when the complete S11 report checkpoint is reused. Report/index
generation and final publication stay sequential. Each file retains its existing
validation-note identity across worker-count changes, and completed notes survive
worker failure or interruption. Only metadata crosses process boundaries.
The parent maintains stable result ordering, checkpoint accounting and a single
console display, with overall files above per-worker activity. Byte percentages
appear only for measured hashing; schema checks show activity without invented
percentages. Actual speedup depends on file size, disk throughput and cache reuse;
worker startup can dominate tiny files.

Index/guide are prepared in checkpoints and validated as one publication bundle.
The S11 completion receipt covers both. Public copies are atomically replaced
one file at a time; the filesystem does not offer a two-file atomic replacement.
Success requires matching completed S11 state and a valid common receipt, not
merely the presence of results.json. After a failed/interrupted newer launch,
old documents may remain but do not establish current-launch success. Retry the
same run: valid units are reused and damaged scientific files are repaired by
their producers during traversal. A successful full run exits `0`; failure is
`1`, invalid setup/precondition `2`, missing prerequisite `3`, interruption `130`.

The index is workspace-dependent. Moving it alone does not move shared results;
use `python main.py export <run-id>` to create a portable archive (see [Export](EXPORT.md)).

### Configurable workers (S04/S05/S09/S11)

S04, the per-chromosome part of S05, S09 and per-file S11 checks default to available logical CPUs minus
one, with a minimum of one worker; S03 remains
sequential. The stage graph still runs in order. Workers do not create nested
worker pools. S05 integrated tables remain sequential and preserve configured
chromosome order regardless of completion order. There is no RAM limit or RAM
admission control; the owner chooses concurrency for the host's available memory.

New inputs save the detected default in the optional execution block. Older
inputs without it use the current system's detected default. Explicit saved
values remain unchanged when moving between machines. For example:

```json
"execution": {
  "max_workers": 2,
  "stage_workers": {}
}
```

For example, set `max_workers` to 4 and `stage_workers` to `{"S04": 4, "S05": 2}`
for different stage limits. `1` selects the original in-process sequential path.
Actual concurrency is capped by the global ceiling, stage limit, available logical
CPUs/CPU affinity and number of selected chromosomes/files. Only S04/S05/S09/S11 overrides are
currently accepted. Scheduling settings do not enter scientific cache signatures.

During `init --interactive` (or the initial guided menu), the execution section
appears after the run title. It asks for the global maximum (default: available
logical CPUs minus one, minimum 1), then
whether to set separate stage limits (default: No). Choosing Yes asks for every
currently parallel stage: S04, S05, S09 and S11. Each stage defaults to the global maximum
unless a saved initial override was supplied; the form rejects values above the
global ceiling. Enter accepts the displayed default, and 1 selects sequential
execution. The review shows these settings before saving them in `input.json`.

Plain `init` creates a template without questions. Initial CLI options persist
worker settings in that template; with `--interactive`, they seed the form's
editable defaults. They also work with the tiny `--demo` fixture:

```bash
python main.py init --interactive
python main.py init --workers 4 --s04-workers 4 --s05-workers 2 --s09-workers 2 --s11-workers 4
python main.py init --demo --workers 1
```

Run-only CLI overrides leave `input.json` unchanged:

```bash
python main.py run <run-id> --workers 1
python main.py run <run-id> --workers 4 --s04-workers 4 --s05-workers 2 --s09-workers 2 --s11-workers 4
```

The saved execution block applies again on launches without these flags. Runtime
options are recorded in `output/run_manifest.json`; `WORKER_PLAN` and worker PID
fields in `events.jsonl` support host-side memory monitoring. Completed whole-stage
cache hits bypass worker startup entirely.

Workers read files themselves and return only small artifact metadata, not DNA
strings or DataFrames. Each commits its own validated chromosome checkpoint using
the existing private receipts or shared-cache locks. Only the parent writes the
run state, event log, final ordered indexes and console. The parent checks the
published receipts before accepting a result. The original handler then binds
these already validated units in configured order without repeating extraction
or CSV format validation. Scientific kernels, coordinates and unit keys are unchanged.

During parallel work, one overall bar appears above fixed two-line blocks for
each worker: chromosome/status, then motif or registered-map progress with current
activity. Compact terminals show only the number of blocks that fit; all workers
remain recorded in the event log. Redirected output is throttled. CPU limits and
the initial worker count are displayed before the bars.

Ctrl+C stops new dispatches, requests cooperative cancellation and collects
already completed results. After a bounded grace period, remaining workers are
terminated and joined. Published checkpoints survive interruption or a worker
failure; unfinished/unpublished work may restart. Resume uses the same `run`
command. Tiny jobs may be slower with multiple workers because spawning and
coordination have overhead; full-genome performance is not established by tests.

```bash
python -m unittest tests.test_reference_preparation tests.test_pipeline_runner tests.test_genome_inputs tests.test_console_ui tests.test_run_config tests.test_setup_form tests.test_run_workspace -v
```

The unit suite uses small local fixtures and a loopback HTTP test endpoint. Full-genome
acceptance is a separate, explicitly authorized operation, after those tests.
Provider formats: [UCSC hs1 downloads](https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/)
and [UCSC API documentation](https://genome.ucsc.edu/goldenPath/help/api.html).

### Shared default-reference cache

Standard hs1/hg38 reference artifacts can be reused by independent runs from
`workspace/cache`, without a new genome-sized copy in each run. Cache identity
uses the source/profile, relevant parameters, method/code and upstream content;
run IDs/timestamps/output locations do not enter shared keys. S01-S10 have
integrated cache contracts, and S11 keeps its report/check checkpoints run-local.
Custom genomes/results remain private, and changing
only figure DPI preserves shared reference reuse.

The default `cache.mode` is `default_only`; `off` requests private generation.
Shared locations are stored as registered artifact IDs and member names in
input.json/history and output/artifacts.json. User paths still reject absolute
locations and parent traversal. The setup form reports whether a matching
standard source is registered; actual integrity is checked during `run`.

```bash
python main.py cache status
python main.py init --demo
python main.py run <first-demo-run-id>
python main.py init --demo
python main.py run <second-demo-run-id>
```

The second demo run reports S01-S03 shared-cache hits. The demo profile is
synthetic and separate from human reference profiles. Valid demo runs now traverse
S00-S11 and exit 0. Normal cache reuse uses metadata-screened
content hashes; `--verify-inputs` forces full content checks. Partial transfers
can resume across runs, and concurrent runs wait for a single producer. No
automatic cache deletion, legacy-data migration or full-genome acceptance run
is performed. See [shared-cache design and behavior](SHARED_CACHE.md) for
storage, configuration, integrity policy and portability limitations.

## Repository contents

Source code is grouped in the `recombination` package, synthetic tests in
`tests`, standalone maintenance tools in `tools`, and development documents in
`docs`. Root `main.py` remains the IDE/CLI entry point. Existing workspace and
historical data folders retain their locations. See the [complete directory
guide](PROJECT_STRUCTURE.md) for the hierarchy, import rules and command
migration.

| File | Purpose | Interface |
|---|---|---|
| `main.py` | Thin run configuration/pipeline entry point and compatibility export for the former driver. | Setup, validation, and resumable traversal of confined runs |
| `recombination/__main__.py` | Package entry point with the same CLI. | `python -m recombination --help` |
| `recombination/core/project_paths.py` | Stable project data root, independent of cwd or module location. | Shared internal constant |
| `recombination/core/shared_cache.py` | Shared content objects, completed artifact bundles, integrity checks and per-artifact locks. | Workspace cache store |
| `recombination/core/artifact_refs.py` | Controlled resolution of run-local and shared-cache references. | Keeps user paths confined |
| `recombination/reference/cache_policy.py` | Versioned standard-reference eligibility and artifact/method identities. | Per-stage/per-artifact policy |
| `recombination/config/run_config.py` | Provisional versioned input contract, stable run identity, path resolution, ownership checks, and prerequisite availability. | Standard-library API for CLI or form clients |
| `recombination/cli/config_cli.py` | Template creation, guided setup, and configuration validation through the console. | Dispatched by `main.py` |
| `recombination/core/pipeline_runner.py` | Dependency traversal, durable state, checked artifacts, unit checkpoints, exclusive writer lock and structured events. | Standard-library stage adapter API |
| `recombination/core/progress_lifecycle.py` | Keeps the latest progress measurement and finalizes each activity before subsequent work. | Successful, failed, blocked and interrupted progress |
| `recombination/analysis/d3u_pipeline.py` | Legacy-compatible D3U extraction, checkpointed maps and export index; colony calls remain commented. | S04-S05 |
| `recombination/analysis/d3u_workers.py` | Spawn-safe chromosome jobs using the unchanged D3U kernels and atomic checkpoints. | S04/S05 workers |
| `recombination/core/worker_pool.py` | Bounded worker slots, parent-only event display, cooperative stop and process cleanup. | Shared execution infrastructure |
| `recombination/core/pipeline_stages.py` | S00-S11 graph, scientific adapters and final-deliverable validation/publication. | `python main.py run <run-id>` |
| `recombination/reference/reference_preparation.py` | S01-S03 acquisition, chromosome preparation, annotation compatibility and durable configuration updates. | Stage adapters |
| `recombination/reference/reference_io.py` | Resumable HTTP, streaming FASTA/gzip/ZIP and reference annotation parsers. | Standard-library helpers |
| `recombination/reference/reference_demo.py` | Tiny labelled synthetic input for owner acceptance, with no network requests. | `python main.py init --demo` |
| `tests/test_reference_preparation.py` | Synthetic sequences, local HTTP interruptions/resume, validation, invalidation and configuration recovery. | No full-genome downloads |
| `tests/test_pipeline_runner.py` | Synthetic recovery, integrity, dependency and concurrency tests. | `python -m unittest tests.test_pipeline_runner -v` |
| `recombination/cli/setup_form.py` | Approved numeric input form with conditional questions and identity mismatch review. | Called by configuration setup |
| `recombination/reference/reference_sources.py` | Human reference suggestions and conservative identification from provider URLs or adjacent assembly reports. | Standard-library library module |
| `recombination/core/path_utils.py` | Relative public paths, internal path conversion, and filesystem error formatting without absolute filenames. | Shared path helpers |
| `tests/test_run_config.py` | Synthetic tests of run configuration and CLI behavior. | `python -m unittest tests.test_run_config -v` |
| `recombination/legacy/colonies.py` | Reads chromosome sequences, detects configured repeats, calculates inter-repeat distances, assigns colony identifiers, and writes motif-specific and integrated tables. | Import and call `process()` |
| `recombination/legacy/driver.py` | Former fixed-result-set Circos/statistical workflow, retained for later integration. | `legacy_main()`; not dispatched by the CLI |
| `recombination/legacy/circos_plot.py` | Calculates 1 Mb D3U density and creates per-signal and six-panel Circos plots. | Imported by the legacy driver |
| `recombination/analysis/cenp_b_analysis.py` | Independent CENP-B candidate scanner and saved-result redraw interface. | `python -m recombination.analysis.cenp_b_analysis --help` |
| `recombination/analysis/cenp_b_plots.py` | CENP-B chromosome/ideogram plots from saved tables. | `python -m recombination.analysis.cenp_b_plots --help` |
| `recombination/legacy/statistics_analysis.py` | Builds complete bins, identifies chromosome-level density peaks, performs local Poisson and empirical tests, applies Benjamini-Hochberg correction, and annotates peaks. | Import and call `analyze()` |
| `recombination/legacy/utilities.py` | FASTA-like sequence parsing, repeat-pattern parsing, and chromosome-name normalization. | Library module |
| `tools/column_eliminator.py` | Streaming utility that removes selected columns from a large CSV and verifies the result against the original. | `argparse` CLI |

Synthetic CENP-B tests are included in `tests/test_cenp_b_analysis.py` and `tests/test_cenp_b_plots.py`. No package metadata, dependency lockfile, or citation metadata file is currently included. Licensing and original-author attribution are provided in [LICENSE](../LICENSE) and [NOTICE](../NOTICE).

Run the complete synthetic suite from the repository root:

```bash
python -m unittest discover -s tests -t . -v
```

## Large-CSV column-removal utility

`tools/column_eliminator.py` accepts a headered CSV and one or more **1-based** column numbers:

```text
python -m tools.column_eliminator <csv_file> <column_numbers...> [--encoding utf-8-sig] [--overwrite]
```

Column numbers may be space-separated, comma-separated, or mixed. The utility:

1. streams the input once to read its header and count rows;
2. streams it again to a temporary output while removing selected columns;
3. streams the original and temporary files together to verify the header, row count, row order, remaining column order, and every remaining value;
4. renames the verified temporary file to `<original_stem>_final.csv`.

It rejects headerless or empty CSVs, malformed row widths, invalid columns, removal of every column, and overwrite of an existing final file unless `--overwrite` is supplied. Unlike the genome analysis, this utility does not load the full table into memory.
