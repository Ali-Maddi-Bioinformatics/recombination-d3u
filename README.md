# Genome-wide D3U Colony, Density, and Peak Analysis

## Quick start

Run the commands below locally from the repository root, with the project
dependencies already installed.

Choose either of the following routes. Each `init` prints a unique **Run ID**.
Replace the placeholder in the following `run` command with that exact ID;
do not type the angle brackets. `init` saves settings; `run` starts processing.

### 1. Tiny offline demo

Use this route for the quickest first output, without any genome download or
interactive questions:

```bash
python main.py init --demo
python main.py run <demo-run-id>
```

The demo creates tiny synthetic chr1, chr2 and chrM sequences with local test
annotations. Other analysis/output settings retain their defaults. It runs the
pipeline through S11 and produces D3U tables, Poisson statistics, Circos figures
and CENP-B outputs. Empty tables or zero-site plots are valid for these tiny
sequences; CENP-B overview panels requiring all 24 nuclear chromosomes are
skipped. These are synthetic test results, not biological findings.

### 2. Full hs1 analysis with all defaults

Create the default human configuration and run it without editing input.json
or answering setup questions:

```bash
python main.py init
python main.py run <hs1-run-id>
```

The default configuration selects Homo sapiens / hs1 (T2T-CHM13v2.0), UCSC
genome and annotation URLs, all 25 human chromosomes, all 12 D3U patterns,
1 Mb bins, D3U tables/statistics, Circos figures and CENP-B analysis. Figures
use PNG and JPG at 600 DPI. The global worker ceiling defaults to the available
logical CPU count minus one, with a minimum of one; no automatic RAM cap is
applied. Individual analyses retain their documented chromosome exclusions.

On the first run, the pipeline downloads the full genome and annotations,
prepares references and executes all requested stages. This full-genome route
can take substantial time and disk space; use the offline demo for a short
installation check. Valid existing shared-cache assets are reused automatically.
The console reports download, preparation and analysis progress.

For **either route**, the saved configuration, final result catalog and guide are:

```text
workspace/<run-id>/input.json
workspace/<run-id>/output/results.json
workspace/<run-id>/output/README_Results.txt
```

Open README_Results.txt for the output guide and results.json for the selected
file locations. Scientific payloads may live in the shared cache. To collect
them into one portable archive, see [Export usage](docs/EXPORT.md), which
requires the separate 7-Zip CLI.

To resume after stopping, or to check reuse, execute the **same** `run` command
again with the same Run ID. Keep the workspace; valid checkpoints and cache
artifacts are reused. Creating another `init` makes a separate Run.

## Overview

This repository contains Python source code for detecting short dinucleotide repeat structures in human chromosome sequences, grouping nearby repeat occurrences into **colonies**, generating chromosome-wide density plots, and testing local density peaks for statistical enrichment.

The associated research proposes that minimal repeat structures may mark or participate in recurrent unequal crossover and recombination. The software itself detects sequence patterns and enriched repeat-rich regions; it does **not** directly observe meiotic crossover events or experimentally establish a molecular recombination mechanism.

## Scientific background

A **D2U** is two consecutive copies of a dinucleotide motif, such as `ATAT`, `CGCG`, or `GTGT`. A **D3U** is three consecutive copies, such as `ATATAT`, `CGCGCG`, or `GTGTGT`. D3Us provide short, precisely localizable genomic signals for investigating the distribution and clustering of minimal repeats.

The proposed model interprets some D3Us and longer related structures as possible products or markers of recurrent unequal recombination involving shorter repeat units. In this interpretation, a **colony** is a local cluster of nearby D3Us, and colony size is the number of D3U members rather than only the physical span of the interval.

In the published GRCh38.p14 analysis, approximately four million AT/TA D3Us and approximately 100,000 CG/GC D3Us were reported. Most occurred in colonies, with marked differences between AT/TA-rich and CG/GC-rich genomic distributions. These observations provide biological context; they are not hard-coded validation targets, and not every published comparative or annotation analysis is implemented here.

## Repeat signal families

The retained legacy batch workflow analyzes six orientation-paired D3U signals:

| Signal family | Constituent D3Us |
|---|---|
| `(AC)3-(CA)3` | `ACACAC` and `CACACA` |
| `(AG)3-(GA)3` | `AGAGAG` and `GAGAGA` |
| `(AT)3-(TA)3` | `ATATAT` and `TATATA` |
| `(CG)3-(GC)3` | `CGCGCG` and `GCGCGC` |
| `(CT)3-(TC)3` | `CTCTCT` and `TCTCTC` |
| `(GT)3-(TG)3` | `GTGTGT` and `TGTGTG` |

Individual orientations are extracted separately. `recombination/legacy/colonies.py` then creates both individual-motif datasets and merged orientation-pair datasets.

## Repository contents

Source code is grouped in the `recombination` package, synthetic tests in
`tests`, standalone maintenance tools in `tools`, and development documents in
`docs`. Root `main.py` remains the IDE/CLI entry point. Existing workspace and
historical data folders retain their locations. See the [complete directory
guide](docs/PROJECT_STRUCTURE.md) for the hierarchy, import rules and command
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
| `tests/test_run_config.py` | Synthetic tests of M1 configuration and CLI behavior. | `python -m unittest tests.test_run_config -v` |
| `recombination/legacy/colonies.py` | Reads chromosome sequences, detects configured repeats, calculates inter-repeat distances, assigns colony identifiers, and writes motif-specific and integrated tables. | Import and call `process()` |
| `recombination/legacy/driver.py` | Former fixed-result-set Circos/statistical workflow, retained for later integration. | `legacy_main()`; not dispatched by the CLI |
| `recombination/legacy/circos_plot.py` | Calculates 1 Mb D3U density and creates per-signal and six-panel Circos plots. | Imported by the legacy driver |
| `recombination/analysis/cenp_b_analysis.py` | Independent CENP-B candidate scanner and saved-result redraw interface. | `python -m recombination.analysis.cenp_b_analysis --help` |
| `recombination/analysis/cenp_b_plots.py` | CENP-B chromosome/ideogram plots from saved tables. | `python -m recombination.analysis.cenp_b_plots --help` |
| `recombination/legacy/statistics_analysis.py` | Builds complete bins, identifies chromosome-level density peaks, performs local Poisson and empirical tests, applies Benjamini-Hochberg correction, and annotates peaks. | Import and call `analyze()` |
| `recombination/legacy/utilities.py` | FASTA-like sequence parsing, repeat-pattern parsing, and chromosome-name normalization. | Library module |
| `tools/column_eliminator.py` | Streaming utility that removes selected columns from a large CSV and verifies the result against the original. | `argparse` CLI |

Synthetic CENP-B tests are included in `tests/test_cenp_b_analysis.py` and `tests/test_cenp_b_plots.py`. No package metadata, dependency lockfile, citation metadata file, or license file is currently included.

Run the complete synthetic suite from the repository root:

```bash
python -m unittest discover -s tests -t . -v
```

## Analysis workflows

### 1. Repeat extraction and colony construction

```text
Chromosome FASTA-like files + repeat-pattern file
    -> recombination.legacy.utilities.read_chromosomes / read_patterns
    -> colonies.process
    -> per-chromosome STR maps
    -> individual and orientation-paired colony assignments
    -> chromosome summaries, integrated D3U maps, and a pickle data structure
```

`colonies.process()`:

1. loads every regular file directly inside the genome folder and concatenates sequence lines under each `>` header;
2. expands expressions such as `(AT)3` to `ATATAT`;
3. searches each chromosome sequence case-insensitively with `re.finditer`;
4. writes one occurrence table per parsed chromosome record;
5. separates occurrences by individual motif;
6. merges each motif with its reversed orientation, for example `(AT)3-(TA)3`;
7. sorts occurrences by coordinate and starts a new colony when `Distance_to_next > 500`;
8. writes per-chromosome, integrated, and colony-count tables.

The extractor holds chromosome sequences, occurrence lists, and pandas DataFrames in memory. It is not a streaming genome scanner.

### 2. Circos density visualization

```text
Integrated orientation-pair D3U maps + chromosome sizes + cytobands
    -> 1 Mb D3U counts and densities
    -> one 600 dpi PNG/JPG Circos plot per signal family
    -> one 3 x 2 A4 composite panel
```

The active Circos track shows raw D3U density per 1 Mb. Colony-density and enrichment tracks exist in the source but are commented out. If `Human_Cytobands.tsv` is absent, the current script raises an error; the former automatic hg38 fallback is commented out.

### 3. Binned peak and significance analysis

```text
Integrated orientation-pair D3U maps + chromosome sizes + optional cytobands
    -> complete non-overlapping genomic bins, including zero-count bins
    -> D3U and colony densities
    -> highest-density bin per chromosome, pair, and signal type
    -> local Poisson and empirical one-sided tests
    -> global and signal-stratified Benjamini-Hochberg q-values
    -> chromosome summaries, peak tables, and significant-Poisson subset
```

The configuration passed by `recombination/legacy/driver.py` is:

| Parameter | Value |
|---|---:|
| Bin size | 1,000,000 bp |
| Bins | Non-overlapping; final bin truncated to chromosome length |
| Local background | Up to 15 bins on each side, excluding the peak |
| Minimum colony membership for colony-density analysis | 3 D3Us |
| Terminal-region radius | 1,000,000 bp |
| Pericentromeric radius | 2,500,000 bp |
| Significance threshold | `Poisson_Local_Q_Global_BH <= 0.05` |
| Mitochondrial chromosome | Excluded by default |

The defaults inside `recombination.legacy.statistics_analysis.analyze()` differ from the legacy driver call: the function defaults are 5 local background bins and a 5,000,000 bp pericentromeric radius.

## Requirements

The exact Python version is not declared. A current Python 3 environment and the following packages are required by repository imports:

- `pandas`
- `numpy`
- `tqdm`
- `matplotlib`
- `pycirclize`
- `Pillow`
- `scipy` (optional; used for the Poisson survival function when available)

The repository provides pinned server package versions in `requirements-server.txt`:

```bash
python -m venv .venv
python -m pip install -r requirements-server.txt
```

Activate the environment using the command appropriate for the operating system.
Record the Python version and platform when comparing results; package pins
alone do not guarantee identical rendering across platforms.

## Input data

### Chromosome sequence folder

`colonies.process()` expects a directory whose immediate regular files contain FASTA-like records:

```text
>chr1
NNNNACACACNNNN...
```

Parser assumptions:

- blank lines are ignored;
- sequence lines are concatenated in memory;
- no filename-extension filter is applied, so every regular file in the folder is parsed;
- each usable sequence must follow a non-empty `>` header;
- downstream extraction assumes a chromosome identifier containing `chr` and derives the name from text before the first underscore;
- Ensembl links and plotting conventions are human-genome-specific.

The published study used the human **GRCh38.p14** reference genome. Reference sequence files are not tracked in this repository.

### Repeat-pattern file

The pattern file is plain text with one repeat expression per line and no header:

```text
(AT)3
(TA)3
(CG)3
(GC)3
```

The parser accepts `(<core>)<integer repeat count>`, converts it to uppercase, and expands the core in memory. Blank lines are not accepted as patterns.

### Genome details required for post-processing

Every analyzed result set must contain `Genome_Details/Human_Genome_Chromosomes_length.csv` with at least:

| Column | Meaning |
|---|---|
| `Chromosome` | Chromosome identifier |
| `Size` | Chromosome length in base pairs |

`Genome_Details/Human_Cytobands.tsv` is optional for statistical analysis but required for centromere-aware annotation and current Circos plotting. It is a five-column tab-separated cytoband table in chromosome/start/end/band/stain order. Header rows are tolerated by the statistical loader because non-numeric coordinate rows are discarded. Supply cytobands compatible with the selected assembly.

For each requested signal family, plotting and statistics expect:

```text
Colonies_members/Human_Integrated_D3Us_<signal-family>_Map_Result.csv
```

The statistical loader requires `Chromosome_Name`, `Start_Locus`, `End_Locus`, `Core`, `Colony_Index`, `Colony_Member_Count`, and `Colony_Type`.

## Coordinate and matching conventions

These implementation details are important when comparing generated coordinates with external annotations:

- `Start_Locus` is written as `match.start() + 1`.
- `End_Locus` is written as `match.end() + 1`, although Python's `match.end()` is already the zero-based exclusive boundary. The stored end is therefore one nucleotide beyond the conventional 1-based inclusive endpoint.
- Generated Ensembl URLs use the same start and end expressions.
- Statistical bins use 1-based inclusive `Bin_Start` and `Bin_End`.
- Statistical bin assignment uses `(midpoint - 1) // bin_size`.
- Circos bin assignment uses `midpoint // bin_size`; an event exactly on a 1 Mb boundary can therefore be assigned differently by the plotting and statistical modules.

The extractor calls `re.finditer` once per expanded motif. Python regex matches are non-overlapping within a scan of the same motif. Separate scans of different orientations can recover offset matches belonging to different motif patterns, but the current implementation is not a strict nucleotide-by-nucleotide overlapping scanner for repeated matches of the same pattern.

## Colony definition in the code

After sorting a motif or orientation-pair dataset by `Start_Locus`, the code calculates:

```text
Distance_to_next = next Start_Locus - current End_Locus
```

A new colony begins only when `Distance_to_next > 500`; distances of 500 bp or less remain in the same colony. All occurrences, including singletons and two-member groups, receive a colony identifier. Plotting and statistical colony-density analyses subsequently retain colonies with at least three D3Us.

This implementation should be distinguished from prose descriptions of the published criterion as "less than 500 bp," particularly because the stored `End_Locus` convention also changes the calculated gap by one base.

## Running the analysis

### Run configuration setup (M1)

`main.py` creates and validates isolated runs using the Python standard
library. It does not yet execute the scientific pipeline. New runs use this
layout, without project-level input/output folders:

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

# Optional deployment workspace inside the project.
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
are still future preparation stages. A new empty run continues to default to
its suggested UCSC URL; existing candidates can be selected explicitly.

Console paths are run-relative (`input.json`, `input`, `output`), without
revealing project or disk ancestry. The deployment `--workspace` option is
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
supported or unsupported. This milestone still performs no scientific analysis.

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

Future preparation stages can call
`recombination.config.run_config.record_prepared_reference(input_file, asset, local_path, kind=..., validator=...)`.
The artifact must be inside this run or a registered workspace cache bundle and
pass the required stage content validator before an atomic input update. Downloaded genomes become local
`fasta` sources; split genomes become `chromosome_directory`. Prepared lengths
and cytobands become local sources too. Updates preserve run identity and
original-source history. Failure leaves input unchanged; identical updates do
not duplicate history. M2 supplies the execution/checkpoint infrastructure;
M3 adapters call this hook after validating acquired/prepared artifacts. The hook
does not perform downloads or analysis.

Exit statuses: `0` for successful setup/validation with available paths, `2`
for invalid input/setup, `3` for valid settings with pending prerequisites,
`130` for interrupted interactive setup.

```bash
python -m unittest tests.test_genome_inputs tests.test_console_ui tests.test_run_config tests.test_setup_form tests.test_run_workspace -v
```

### Durable pipeline traversal (M2)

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
receipt. M3 implements S01-S03 reference preparation. M4 implements chromosome
D3U extraction and maps in S04-S05 (see below). S06 builds legacy-compatible
D3U bin counts. S07 computes legacy-compatible Poisson statistics and regional
annotations. Later scientific stages remain
explicitly `blocked`, and unrequested branches are `disabled`. Reference stages
themselves do not execute scientific searches; the run command now proceeds to
the requested D3U stages. S08 renders Circos figures; S09 scans CENP-B candidates.
S10 renders CENP-B figures from the saved S09 tables.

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
final count; events also support a future web client.

Private reuse requires matching relevant settings, method version, upstream completion
identity and verified output bytes. Private generated outputs are SHA-256 checked on
every reuse, including same-size corruption; shared outputs use the integrity
policy in the cache section below. Local inputs declared by future
adapters are initially hashed in 4 MiB blocks. Later launches reuse their hash
only when size, modification time and change time are unchanged. This metadata
screen is a performance policy, not proof against deliberately preserved file
metadata: `--verify-inputs` forces full input hashing. Large generated scientific
artifacts will still be fully read on reuse; their cost must be reviewed when
those adapters are integrated. Current S00 has no large external inputs.

Changing a stage's settings/method or repairing its output changes its completion
identity and invalidates consumers. Other branches remain reusable. Stage
adapters explicitly select relevant settings and checkpoint units; expensive
scientific units and validators are agreed in their own milestones.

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
preferred SSH/SCP client. See [Export usage and recovery](docs/EXPORT.md) for
selection details, resource settings and checks after downloading.

### Reference preparation (M3)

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
Resume requires ETag/Last-Modified and matching HTTP byte ranges. If the server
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
No fallback to another genome assembly is performed. Downstream scientific
choices remain for later milestones; the preserved legacy colony code is unchanged.

### D3U extraction and tables (M4)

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
full original implementation stays in `legacy/colonies.py` for the M5 discussion.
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
[shared cache](docs/SHARED_CACHE.md)). Files keep familiar legacy map basenames
inside their checkpoint bundles. The index avoids copying large cached CSVs into
each run. It is recreated on reuse and omitted when export is disabled; internal
tables remain available to future statistics/plot adapters. `output/artifacts.json`
also records the validated S04/S05 artifacts.

Shared M4 results require the supported default reference profile, default
chromosome selection and the twelve motifs in default order. Custom configurations
remain run-local. Plot, binning, statistical and export-display changes do not
invalidate extraction. Damaged derived maps are rebuilt from S04 without a FASTA
rescan. New BH statistics excluding colony tests belong to M6, not this milestone.

```bash
python -m unittest tests.test_d3u_pipeline tests.test_d3u_progress tests.test_parallel_execution -v
```

Automated M4 acceptance uses tiny fixtures, including an actual legacy-process oracle;
the owner separately reported successful real-data pipeline testing. Archived-result
parity remains deferred. Multiprocessing leaves the existing
hs1 network/local transfer toggle unchanged; it uses the owner's current source choice.

### D3U genomic bins (S06)

S06 consumes validated S05 paired chromosome maps and S03 prepared chromosome
lengths; it never rescans genome FASTA. It retains the old statistics formulas:
one-based inclusive bin bounds, zero-based bin indices, all bins including zero
counts, and a final bin truncated to the chromosome length. A D3U is assigned
once using `(Start_Locus + End_Locus) // 2`, followed by
`(midpoint - 1) // bin_size`. Stored M4 coordinates remain unchanged. Density is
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
`requirements-server.txt` (including matplotlib, pycirclize and Pillow).
The runner reports safe module identifiers without exposing host paths. Missing
`recombination.*` modules indicate incomplete project deployment rather than
a third-party package to install. Fix the environment/deployment and rerun the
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
a portable copied export bundle is separate future functionality.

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

The unit suite uses small local fixtures and a loopback HTTP server. Full-genome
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
is performed. See [shared-cache design and behavior](docs/SHARED_CACHE.md) for
storage, configuration, integrity policy and portability limitations.

### Retained legacy post-processing implementation

`recombination.legacy.driver.legacy_main()` (also exported as
`main.legacy_main()`) retains the former fixed-result Circos/statistical
workflow as a historical API. It uses `Results_Set_2026_11_01_23_42_29`;
extraction remains commented out. It is not dispatched by the public CLI.
The remaining scientific API/output descriptions document the existing
engines. The integrated S00-S11 pipeline and its current run layout are documented above.

### Repeat extraction API

For standalone legacy extraction, the callable interface is:

```python
from recombination.legacy.colonies import process

pickle_path = process(
    genome_folder_address="path/to/chromosome_folder",
    primary_patterns_file_address="path/to/patterns.txt",
)
print(pickle_path)
```

`process()` creates a timestamped `Results_Set_YYYY_MM_DD_HH_MM_SS` directory. It creates `Genome_Details` but does not populate the mandatory chromosome-size CSV. Before plotting or statistical analysis, provide that file and ensure that the selected result-set name is used consistently by the caller and `recombination/legacy/circos_plot.py`.

### Statistical-analysis API

The analysis can be called independently after integrated maps and genome details exist:

```python
from recombination.legacy.statistics_analysis import analyze

outputs = analyze(
    genome_folder_address="path/to/chromosome_folder",
    result_set_name="Results_Set_YYYY_MM_DD_HH_MM_SS",
    bin_size=1_000_000,
    local_radius_bins=15,
    min_colony_members=3,
    telomere_radius_bp=1_000_000,
    pericentromere_radius_bp=2_500_000,
    alpha=0.05,
)
print(outputs)
```

If `result_set_name=None`, `analyze()` selects the most recently modified `Results_Set_*` directory. This automatic selection is not used by the retained legacy driver.

### Large-CSV column-removal utility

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

## Output structure

`colonies.process()` creates:

```text
<genome-folder>/Results/Results_Set_<timestamp>/
|-- STRs_Map/
|-- Colonies/
|-- Colonies_members/
|-- Data_Structures/
|-- Genome_Details/
|-- Circos_Plots/          # created later by recombination/legacy/circos_plot.py
`-- Statistics_Analysis/  # created later by recombination/legacy/statistics_analysis.py
```

### Extraction and colony outputs

| Output | Description |
|---|---|
| `STRs_Map/<parsed-record-name>.csv` | All detected configured motifs for one chromosome record |
| `Colonies_members/<chromosome>_D3Us_<motif>.csv` | Individual-orientation D3Us with colony assignments |
| `Colonies_members/Human_<chromosome>_D3Us_<pair>_Map_Result.csv` | Per-chromosome merged orientation pair |
| `Colonies_members/Human_Integrated_D3Us_<signal>_Map_Result.csv` | Genome-wide integrated individual or paired signal |
| `Colonies/Human_<signal>_Colonies_Map_Result.csv` | Counts of `C(n)` colony sizes by chromosome |
| `Data_Structures/total_colonies_data_results.pkl` | Pickled nested Python result structure |

Occurrence tables include `Core`, `Repeat`, `STR`, `Sequence`, `Start_Locus`, `End_Locus`, `Chromosome_Name`, `Link_to_Location`, `Distance_from_previous`, `Distance_to_next`, `Colony_Index`, `Colony_Member_Count`, and `Colony_Type`.

### Circos outputs

For each of the six signal families, `recombination/legacy/circos_plot.py` writes timestamped 600 dpi PNG and JPG files:

```text
Circos_Plots/genome_density_<timestamp>_<safe-signal-name>.png
Circos_Plots/genome_density_<timestamp>_<safe-signal-name>.jpg
Circos_Plots/genome_density_<timestamp>_total.png
Circos_Plots/genome_density_<timestamp>_total.jpg
```

The script also calls `plt.show()` for each figure, so a graphical Matplotlib backend may be required unless the code is adapted for headless execution.

### Statistical outputs

| Output | Description |
|---|---|
| `All_Pairs_Complete_1Mb_Bin_Counts.csv` | Complete bin table for all pairs, including zero-count bins |
| `Per_Pair_Bin_Tables/Complete_1Mb_Bin_Counts_<safe-pair>.csv` | The same bin-level data separated by signal family |
| `Pair_Summary.csv` | Total counts, mean/median densities, and genome-wide maximum bins for each pair |
| `Per_Chromosome_Peak_Statistics.csv` | Highest-density D3U and colony bin for every pair and chromosome, with enrichment, significance, and regional annotation |
| `Significant_Peaks_Poisson_FDR_0_05.csv` | Rows whose global Poisson BH q-value is at most 0.05 |
| `README_Statistics_Analysis.txt` | Run parameters and a short description of statistical outputs |

## Important statistical columns

| Column | Interpretation |
|---|---|
| `D3U_Count`, `Colony_Count` | Number of D3Us or qualifying colonies assigned to a bin |
| `D3U_Density_Per_Mb`, `Colony_Density_Per_Mb` | Count normalized by actual bin length, including the truncated terminal bin |
| `Observed_Count` | Count in the highest-density bin for one chromosome, pair, and signal type |
| `Expected_Count_Local_Lambda` | Poisson expectation estimated from total count and sequence length in neighboring background bins |
| `Poisson_Local_One_Sided_P` | Model-based upper-tail probability `P(X >= observed)` under the local Poisson expectation |
| `Empirical_Local_One_Sided_P` | `(1 + number of background-bin densities >= peak density) / (1 + number of background bins)` |
| `Poisson_Local_Q_Global_BH` | Poisson p-value corrected across all peak records |
| `Empirical_Local_Q_Global_BH` | Empirical p-value corrected across all peak records |
| `Poisson_Local_Q_By_Signal_BH` | Poisson correction performed separately for `D3U` and `Colony` records |
| `Empirical_Local_Q_By_Signal_BH` | Empirical correction performed separately for `D3U` and `Colony` records |
| `Fold_Over_Expected_Count_Plus1` | `(observed + 1) / (expected + 1)` |
| `Region_Class` | Mutually exclusive peak category: centromeric, terminal, pericentromeric, or internal |
| `Distance_To_Centromere_Bp` | Zero for overlap; otherwise shortest edge-to-edge distance to the combined `acen` interval |
| `Nearest_Chromosomal_Landmark` | Closest of p telomere, q telomere, and centromere when centromere data are available |

## Statistical interpretation

For each signal family and chromosome, the code selects one highest-density D3U bin and one highest-density colony bin. Ties are resolved by count and then by the earliest bin index. The local background consists of available flanking bins within the configured radius; the peak itself is excluded, and chromosome ends therefore have fewer background bins.

The Poisson and empirical tests answer related but different questions:

- the Poisson p-value evaluates the peak count under an explicit local count model;
- the empirical p-value ranks the observed density against neighboring-bin densities; it is not a permutation or genome-wide resampling test;
- BH q-values address multiple comparisons, so a raw p-value below 0.05 is not necessarily FDR-significant.

With the legacy driver's radius of 15, an internal peak has at most 30 background bins. The smallest possible empirical p-value is therefore `1/31` before correction. The significant-peaks CSV is filtered only by `Poisson_Local_Q_Global_BH <= alpha`; empirical significance is reported separately and does not control inclusion in that file.

If the expected local Poisson rate is zero and the observed count is positive, the implementation returns `0.0`. Very small values may also underflow numerically. A displayed zero should not be interpreted as a mathematically proven probability of exactly zero.

Peak significance and genomic location are separate properties. `Region_Class` describes the position of the selected highest-density bin; it does not determine whether that peak is statistically significant.

## Reproducing the paper analyses

This repository documents important computational stages but is not currently a turnkey reproduction package. A defensible reproduction requires:

1. the GRCh38.p14 chromosome sequences used by the study;
2. the exact repeat-pattern file;
3. sufficient memory and disk space for genome-wide in-memory extraction and large CSV outputs;
4. `Human_Genome_Chromosomes_length.csv` and, for regional annotation, compatible cytobands;
5. a consistent result-set name across extraction, Circos plotting, and statistical analysis;
6. a recorded Python/package environment;
7. explicit validation of the matching and coordinate conventions described above against the published extraction protocol.

The current source does not implement every analysis described in the papers, including all gene/intergenic annotations, transposable-element comparisons, cross-species conservation analyses, or direct reconstruction of primary and secondary recombinant structures. The binned peak/FDR workflow in `recombination/legacy/statistics_analysis.py` should be treated as the analysis implemented in this code version, not automatically as the source of every published result.

## Computational considerations

- Genome sequences and extracted occurrence tables are held in memory by `recombination/legacy/colonies.py`; memory use grows with genome size and repeat abundance.
- Genome-wide intermediate CSVs can be hundreds of megabytes or larger.
- Extraction performs one regex scan per configured motif per chromosome sequence.
- Plotting and statistics load integrated CSVs with pandas.
- `tools/column_eliminator.py` is the exception: it processes and verifies CSV rows as streams.
- Runtime and storage requirements depend on reference size, motif frequency, and the number of generated result tables; no benchmark or minimum hardware specification is included.

## Limitations and interpretation

- Repeat-rich or statistically enriched regions are candidate or putative recombination-associated regions, not direct observations of crossover.
- Primary and secondary recombinants are concepts in the proposed biological model and are not experimentally reconstructed by these scripts.
- The active extraction behavior is non-overlapping within each same-motif regex scan.
- The stored end-coordinate convention differs from standard 1-based inclusive coordinates.
- Colony membership in the code uses `Distance_to_next <= 500`, while published descriptions may state a separation of less than 500 bp.
- The retained legacy driver depends on a hard-coded historical result-set name and precomputed intermediate data; the current CLI uses run configuration and registered artifacts.
- Optional SciPy availability changes which numerical implementation is used for Poisson upper tails.
- Small-data tests cover integrated D3U/CENP-B processing, statistics, figures, caching, recovery and final delivery. Server dependencies are pinned in requirements-server.txt; archived real-data result parity remains a separate acceptance task.

## Data availability

The Git configuration excludes `workspace/` and historical `input/` and `output/` folders. Reference genomes, local result sets, large integrated CSV files, figures, and supplementary or processed datasets are therefore not part of the tracked source tree. Obtain GRCh38.p14 from an authoritative reference-genome provider and obtain publication-associated supplementary data through the articles or their data-availability statements.

Do not assume that a local `input/` directory is distributed with a clone of this repository.

## Related publications

1. Ohadi M, Tajeddin N, Bayat H, Annear DJ, Maddi AMA, et al. **Minimal repeats are ubiquitous sites of crossover and recombination across the human genome.** *BMC Genomics*. 2025;26:550. [https://doi.org/10.1186/s12864-025-11734-3](https://doi.org/10.1186/s12864-025-11734-3)

2. Ohadi M, Arabfard M, Khamse S, Alizadeh S, Vafadar S, Bayat H, et al. **Novel crossover and recombination hotspots massively spread across primate genomes.** *Biology Direct*. 2024;19:70. [https://doi.org/10.1186/s13062-024-00508-8](https://doi.org/10.1186/s13062-024-00508-8)

The 2024 study provides the preceding trinucleotide-repeat framework; the 2025 study extends the investigation to simpler D2U/D3U repeat structures and finer-scale repeat-rich regions.

## Citation

If this source contributes to a publication, report, or derived dataset, cite the 2025 BMC Genomics article above. Also cite the 2024 Biology Direct article when discussing the preceding colony/hotspot framework.

## License

No `LICENSE` file is present. Unless the copyright holders provide an explicit license, the source should not be assumed to grant permission for redistribution or reuse beyond applicable law. Contact the authors or repository owner for licensing terms.

## Development documentation

The source hierarchy and updated module commands are documented in the
[project structure guide](docs/PROJECT_STRUCTURE.md). Proposed development
milestones and branch strategy are in the [development plan](docs/DEVELOPMENT_PLAN.md).
