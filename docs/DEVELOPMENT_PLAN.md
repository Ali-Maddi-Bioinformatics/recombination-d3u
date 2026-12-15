# Development Plan

For current functionality, inputs, outputs, and usage, see [README.md](../README.md).
For source locations, package imports and executable commands, see
[PROJECT_STRUCTURE.md](PROJECT_STRUCTURE.md).

## Current release status: integrated pipeline accepted (2026-12-12)

### D3U browser-link repair (2026-12-15)

The owner reported that D3U Link_to_Location values still used the legacy
hard-coded Ensembl endpoint, which does not identify hs1. Correct the unified
S04 scanner and spawn-worker path to use UCSC hgTracks with db=hs1/hg38 from
the selected human assembly. Normalize browser chr01 to chr1, retain existing
table labels and all legacy Start_Locus/End_Locus column values. Browser URLs
use start()+1 through end(), i.e. Start_Locus through End_Locus minus one,
because UCSC position notation is 1-based inclusive. The initial repair copied
the legacy end()+1 into the URL; the owner's coordinate review identified and
corrected this extra-base display error. Version the link policy accordingly.
Leave unknown or
nonhuman reference links blank instead of inventing a human assembly. CENP-B
already uses assembly-aware UCSC links and remains unchanged. Preserve the
archival legacy scanner as the old scientific regression oracle; only its
obsolete link cells are excluded from equality checks.

Include browser assembly/policy in D3U recipes. The changed adapter fingerprint
invalidates old S04/S05 artifacts, and ordinary dependency traversal handles
downstream rebuild/reuse without cache deletion. Valid downloaded and prepared
reference assets remain reusable. Do not edit cached payloads in place, delete
owner workspace data, download references or run real-genome searches for this
repair. Use tiny old/new comparisons to check every D3U column except the
intentionally changed link, identical downstream numeric tables/image bytes,
assembly-specific spawn output and automatic recovery from old shared units.
Changed CSV hashes and report/provenance identities are expected transport
effects, not scientific changes. Existing exports remain unchanged snapshots.
The owner subsequently approved the UCSC link repair, inclusive-end correction,
tests and related documentation, and authorized committing these changes.

Small-fixture verification: five new link tests and nine existing D3U tests
pass. The old/new comparison checks every delivered D3U column except the
intentionally changed URL, and byte-identical Poisson/BH tables, Circos PNG/JPG
and CENP-B tables/images. Shared-unit migration reuses S01-S03 without invoking
download, and spawn workers honor hg38 rather than the scanner's hs1 default.
The additional parallel/bin suite ran 27 tests: 26 passed and one existing
sequential-to-parallel resume test hit a filesystem PermissionError. That test
passed when rerun alone; the transient filesystem cause is not established.
No real reference was downloaded, no owner Run was executed, and no workspace
or cached source data was deleted. Full-genome acceptance remains user-run.
After the inclusive-end URL correction, all 14 link/D3U tests passed again,
including first-base and chromosome-end matches, unchanged legacy table bounds,
old/new downstream byte parity, shared-cache migration and assembly-aware spawn.

All S00-S11 handlers and the current M1-M9 implementation are complete. The owner
reported running the current pipeline on real data, with apparently correct
results and no observed problem, and requested closure of documentation status.
This is owner-reported normal-path acceptance, including S11; it does not
establish archived-result parity, exhaustive fault-case acceptance, a particular
assembly/DPI/format matrix, or measured throughput/RAM. Automated small-fixture
evidence remains distinct from this manual report.

Current implementation commits include 87cad1d (S11) and ab6e1ea (parallel S11).
Continue on pro_feature_app_develop; no branch split is planned. Historical
milestone entries below retain evidence and status at their original dates.
Their earlier pending/future wording is not the current release status.

Remaining work is separate from pipeline implementation: compare against the
relocated archived hs1 baseline when available; define L1/L2 filters only if
needed; consider independent per-family DPI; and
reintroduce preserved colony/Empirical work for a later article. The owner has
approved the portable Export contract below and authorized implementation.
This feature remains separate from scientific-stage acceptance.

## Portable Export approved contract (2026-12-12)

Implementation is authorized on pro_feature_app_develop, with tiny/synthetic
tests only. Do not commit implementation without separate owner approval.

- Command: `python main.py export <run-id>`, independent of pipeline execution.
  Require current completed S11 state, matching common receipt and results.json;
  never rerun science, download references or render figures during export.
- Select only registered S11 result files, whether run-private or shared-cache:
  D3U tables (occurrences/individual/paired/integrated), D3U statistics,
  Circos individual/panel images, CENP-B tables, CENP-B individual/2-/3-column
  figures. Valid empty results are selectable. Exclude reference genomes,
  annotations, checkpoints, histogram intermediates and unlisted image masters.
- First numeric menu: all/group/cancel, default group. All bypasses group
  questions and proceeds to review. Each group/subgroup offers all/none/custom,
  default none. Leaf lists show index, filename, format and uncompressed size;
  accept comma-separated indices/ranges or exact unambiguous filenames.
  Reject invalid/ambiguous selections atomically and reprompt immediately.
- Review lists selected files/count/uncompressed bytes plus the two automatic
  metadata files. Create/change/cancel, default change. Preserve untouched
  groups when editing; no empty-result selection archive. No export folder or
  payload copying before Create archive confirmation. Ctrl+C cancels safely.
- Each creation has an independent unique export ID, never overwriting earlier
  exports: workspace/<run-id>/archive/<export-id>/results.7z and
  results.7z.sha256. Show only relative paths. No automatic SSH/SCP transfer.
- Interior root is <run-id>/, containing only populated d3u/{occurrences,
  individual,paired,integrated,statistics}, circos/{individual,panel},
  cenp_b/{tables,individual,panels}, and two generated documents. Preserve
  scientific names/bytes. The approved direct-file layout follow-up below
  supersedes the original use of identity subdirectories.
  export_manifest.json records only selected files, portable relative paths,
  run/export IDs, original result IDs, sizes, SHA-256, relevant scientific
  settings and actual compression tool version/options. README_Export.txt
  describes that selection; do not copy workspace-dependent results.json or
  README_Results.txt as a portable catalog.
- Use 7-Zip CLI, true 7z/LZMA2, level 9, dictionary 64 MiB, solid blocks at most
  1 GiB. One encoder process, internal threads capped by execution.max_workers
  and CPU availability; export --workers N is transient. No automatic RAM cap;
  dictionary size is not total RAM. Detect tool availability before the menu.
  Do not promise minimal size or substantial compression of PNG/JPG.
- Check selected source validity and free disk space. Stage independent copies
  with total-byte progress above current-file progress. Hash copied bytes;
  source/cache files remain unchanged. Persist selection and export status.
- Display encoder-reported percentages only. Test the completed archive with
  7-Zip, then compute its SHA-256; publish the final filename/checksum and
  announce success only after all checks succeed. Update terminal progress on
  success, failure and interruption.
- Retry offers matching unfinished exports or a new export. Reuse valid copied
  files; restart partial file copies and interrupted compression. Keep staging
  after failure/interruption, remove it only after successful publication.
  Export state is independent of scientific checkpoints. OS lock prevents
  concurrent export/pipeline writers for the same run.
- Acceptance: small catalog/selection tests, missing/stale S11 refusal,
  private/cache sources, exact byte/hash parity, hierarchical edits/cancel,
  tool absence, options/thread limits, disk failure, interruption/retry,
  corrupt staging repair, archive-test failure, relative paths and collision
  isolation. Real 7-Zip integration is conditional on CLI availability and
  must be distinguished from test-double coverage. No real-genome workload.

Export implementation evidence (small fixtures only): the dedicated suite
currently has 20 tests: 19 pass and the real 7-Zip round-trip test is explicitly
skipped because this development environment has no 7-Zip CLI. Passing coverage
includes numeric/name selection, editing/cancel, private and shared-cache byte
parity, stale S11 refusal, independent export IDs, copy interruption/reuse,
damaged-copy repair, source mutation, disk shortage, archive-test failure,
unselected staging refusal, terminal progress, CLI dispatch/recovery and thread
options. No real 7z interoperability, real-data export, peak RAM or throughput
acceptance is claimed. The owner subsequently approved these changes and
authorized committing the Export implementation, tests and documentation.
This approval does not establish a successful manual real-7z export test.

## Export direct-file layout follow-up (2026-12-13)

The owner approved removing hash-named per-result subdirectories from exported
packages. All selected files now sit directly in their category directories,
including PNG/JPG siblings in circos/panel and CSV siblings in d3u/individual.
Preserve original scientific filenames/bytes, source/cache layout, result IDs
in the manifest, and existing copying/checksum/compression/recovery behavior.
Check selected destination paths for exact and case-insensitive collisions
before allocating a new export or resuming copies; report conflicts without
overwriting or silently renaming files. Update the manifest/guide paths to match.
Use portable-results-v2 to isolate old unfinished staging trees. Existing
completed archives and older incomplete exports remain untouched; only current
layout exports are offered for resume. Create a fresh export to obtain the new
layout; scientific stages need not rerun. Validate on small fixtures only.
The owner subsequently approved this layout correction and authorized committing
the implementation, tests and related documentation.

Direct-file layout verification: 22 dedicated Export tests run; 21 pass and the
real 7-Zip round-trip test is skipped because the CLI is unavailable locally.
Small-fixture coverage includes exact direct paths across all five groups,
PNG/JPG panel siblings, exact/case-insensitive destination conflicts, unchanged
older staging, current-layout interruption/recovery and cached/private byte
parity. No real-data export or scientific recalculation was performed.

## S11 parallel file-validation follow-up (implemented and owner-approved)

The owner requested that final-stage file checks use the worker count already
configured in input.json. Independent S11 validation and the final integrity
guard now use the existing bounded spawn pool. The stage inherits max_workers;
optional stage_workers.S11, init/run --s11-workers and the interactive stage-limit
questions follow the existing worker configuration policy. Effective concurrency
is capped by the global ceiling, available CPUs and file count. A limit of one
uses the original in-process path. No new RAM cap is introduced.

Keep file-check recipes and scientific-stage identities unchanged. Each worker
checks one file and commits only its private validation note. The parent verifies
the receipt, preserves the producer's output ordering, and alone writes logs/run
state and console rows. Final report generation/publication remain sequential.
Completed checks survive interruption/failure; the parallel final integrity
guard also runs on whole-S11 reuse. Measured hashing can show byte progress;
schema checks remain activity text. Validate only small synthetic data, retain
the same branch and do not commit this follow-up without owner approval.

Validation evidence: 50 small-data checks passed, covering all file types in
serial/parallel order, saved and transient worker ceilings, CLI/interactive setup,
per-file receipt preservation across worker changes, worker failure/interruption,
whole-stage reuse with a parallel final guard, missing-file rejection during that
guard, and existing S11/runner regressions. Real-genome throughput and peak RAM
were not benchmarked. Startup/disk contention can dominate small or cached files;
no linear speedup is claimed. The owner subsequently approved and committed the
changes, then reported apparently successful real-data execution. Quantified
real-data performance acceptance remains separate; no benchmark was supplied.

## S11 implementation status (implemented, committed and owner normal-path accepted)

The approved S11 contract was recorded first in independent roadmap commit
ea3433b. Implementation then added registered deliverable selection, producer
schema/image checks, content-keyed private validation notes, results.json,
README_Results.txt, provenance extension and a common publication checkpoint.
Scientific adapters and their calculation/cache method identities are unchanged.
The runner's optional runtime_settings hook is used only by S11; existing stages
retain their previous identity shape. Effective transient worker settings,
integrity mode and software versions can refresh reports without recomputation.

Final publication checks selected file identities even on whole-S11 reuse.
The two public files are individually atomic, with a common receipt and completed
S11 state required for current-launch validity. Existing public documents can
survive an interrupted newer launch but cannot establish its success. Final
success now exits 0; disabled/empty/no-panel cases follow the approved contract.
Reports use English, relative/cache locations and the agreed D3U Poisson BH
wording. A portable copied bundle and independent per-family DPI remain future
work. The owner subsequently approved these changes and explicitly authorized
their commit, and later reported apparently successful manual real-data testing.
Archived hs1 comparison remains separate and has not been performed.

Small-data validation passed: twelve dedicated S11 tests plus 35 runner,
worker-form and actual CLI regressions (47 targeted checks). Coverage includes
each requested analysis branch and mixed outputs, empty/no-figure cases, schema
and path rejection, effective overrides without input edits, output toggles,
interruption during validation/report/publication, failed public-copy recovery,
changes detected even on whole-S11 reuse, same-run reuse and new-run provenance
over shared scientific payloads without duplicate CSVs. Selection matches
registered identifiers before any integrity lookup, avoiding repeated validation
of unrelated bundle members; selected bundles still use the existing complete
cache-integrity policy. Older scientific-milestone tests explicitly retain a
pending S11 boundary, while S11 and CLI acceptance exercise exit 0. No real-data
scan, download or owner acceptance test was performed by the agent.

## S11 / M9 approved final-deliverable contract (2026-12-12)

The owner completed the item-by-item review and approved this contract. Record
and commit this roadmap contract first, then implement S11 on the current branch.
Only small-data automated tests are authorized. Do not commit implementation
before the owner's manual test and subsequent approval.

- Select only requested deliverables: S05 occurrence/individual/paired/integrated
  D3U tables; S07 pair summary, peaks, significant Poisson peaks and method report;
  requested S08 individuals/panel; S09 sites/summary and requested S10 individuals
  and eligible overviews. Preserve scientific contents, columns and filenames.
- Exclude internal checkpoints, histogram data and unrequested internal PNG
  masters. Exclude colony/Empirical deliverables; do not apply additional L1/L2
  filters until the owner defines and approves those rules. Keep valid old data.
- Publish results.json containing analysis/family, producer stage, relevant
  chromosome/signal/layout, format, run-relative/cache location, size and recorded
  SHA-256. Keep cached payloads shared; no large-file duplication. This index
  depends on its workspace; a portable copied bundle is separate future work.
- Build the index from validated stage manifests, not directory discovery.
  Require requested producers to be completed. Verify registered references,
  containment, integrity and the approved table/image schemas using existing
  producer validators and integrity policy. Do not rerun scientific calculations.
  Accept valid zero/empty results and intentionally skipped subset panels.
- README_Results.txt is an English guide to run identity, input provenance,
  scientific settings, effective worker overrides, image DPI/formats, results,
  valid empty/skipped cases, coordinate conventions and interpretation limits.
  Its BH explanation says only that correction covers the D3U Poisson testing
  family; do not mention colonies, Empirical or the article in that explanation.
  Do not invent unknown metadata or imply CENP-B sequence matches prove binding.
- results.json is the structured deliverable index; README_Results.txt is the
  human guide; extend existing run_manifest.json for execution/provenance.
  state.json/events keep current status/reuse counts. Record effective run-only
  worker overrides without modifying input.json. Public filesystem paths stay
  relative or typed cache references; remote source URLs retain their meaning.
- Traverse from the start on every launch; reuse valid prior scientific work.
  S11 checkpoints validation and report generation. A reusable check cannot hide
  file changes/corruption. Output selection/report/worker changes invalidate only
  dependent S11 work; repaired upstream artifacts invalidate affected entries.
- Prepare and validate the index/report before atomic per-file publication.
  Use a common completion receipt for the set. Mere presence of old public files
  does not establish success for the current launch: authoritative S11 state and
  its validated completion receipt are required. No partial current result is
  announced as complete. Leave scientific repair to the producing stage on retry.
- Success requires all requested stages and S11: exit 0. Failure is 1, missing
  prerequisite 3, interruption 130 (existing config/precondition exit 2 stays).
  Show measurable validation progress and activity for report/publication work;
  terminal failure/interruption updates must retain the last measured position.
- Small-data acceptance: selection combinations, exact schemas/formats and
  forbidden fields, missing/corrupt/escaping refs, valid empty/no-panel cases,
  accurate provenance/effective overrides/BH wording/relative paths, shared/private
  references without copies, interruption at validation/report/publication,
  checkpoint recovery, selective invalidation and successful end-to-end exit 0.
  Owner real-data acceptance and archived hs1 parity remain separate gates.

## S10 owner acceptance and next milestone (2026-12-12)

The owner approved all S10 code, tests and documentation for commit and reported
manual testing on real data whose results appeared correct. This is owner-reported
normal-path acceptance, separate from the 78 targeted automated checks below.
No particular assembly, DPI, output format, panel selection, cache/recovery
scenario or archived-baseline comparison is inferred from this report. The agent
did not repeat real-data processing; this acceptance update changes documents only.

M8 (S09 and S10) is now owner-approved. The next milestone is S11/M9: agree the
final-deliverable contract, validate requested output tables/images and their
references, prepare publication exports and provenance, and report final run
status. Preserve the approved scientific methods; exclude colony and Empirical
results from this article. Review S11 details before implementing it.

Final end-to-end acceptance and comparison with relocated archived hs1 results
remain to be addressed when the baseline is available. Independent DPI values
per figure family remain future input-configuration work, without new fields in
this version. Colony/Empirical reintroduction belongs to later work for the next
article; continue on the current branch without a branch split.

## S10 approved contract and implementation (2026-12-12)

The owner approved implementation after the final review. Continue on the same
branch, test only small fixtures and do not commit without separate approval.
This approval supersedes the earlier S10 review gate recorded below.

- Consume the validated S09 sites/summary and S03 cytobands. Never reopen FASTA
  or rescan CENP-B for drawing, image repair or changing figure settings.
- Preserve the current histogram method: (Start_Locus-1)//bin_size, both strands
  as listed in S09, zero bins, actual final-bin width, sites/Mb density and exact
  per-chromosome count reconciliation. Use analysis.bin_size_bp.
- Preserve individual plots for every selected chromosome including chrM.
  Produce the original 12x2 and 8x3 overview layouts only when all 24 nuclear
  chromosomes are present; exclude chrM from both. Explain subset-panel skips.
- Preserve current colors, cytobands/acen lines, axes, figure dimensions,
  geometry, fonts, information boxes (three-column 13, two-column 15), natural
  ordering and empty-site behavior. Render panels with the original drawing
  functions rather than stitching individual rasters.
- Correct fixed hs1 validation/titles using the canonical S09 assembly. Validate
  coordinate/assembly consistency and retain existing strict cytoband checks.
- Use outputs.dpi and outputs.formats from input.json for all S10 figures.
  Do not add independent CENP-B DPI in this version. PNG masters support the
  requested PNG/JPG exports; internal PNGs need not appear in JPG-only exports.
- Cache/checkpoint histogram data independently of DPI/formats. Checkpoint each
  individual, each overview and each JPG derivative independently. Changing DPI
  rebuilds images, not histograms/scans; changing formats reuses PNG masters.
  Follow current standard-default shared/private policy and content identities.
- Render sequentially to bound simultaneous figure memory. Display overall
  completed image tasks above current preparation/render/save activity; do not
  invent percentages inside drawing or saving. Retain validated units after
  interruption/failure; publish the final index after successful validation.
- Small-data acceptance covers old numeric/visual parity, boundaries/short/zero
  bins, chrM/subsets, assembly, formats/DPI, cache, targeted repair, interrupted
  recovery and isolation from S09 scientific identities. Real-data acceptance
  remains a separate owner step. S11 stays pending.

Future input-configuration work: consider independent DPI values per figure
family (e.g. Circos versus CENP-B individuals/overviews) if needed. This is a
documented future option only; no new input fields or wizard questions now.

S10 implementation evidence: eleven dedicated small-fixture tests plus existing
CENP-B scanner/plot/S09, runner, worker-form, CLI and Circos-progress regressions
passed (78 targeted checks in two successful batches). Tests include numeric
histogram parity and an exact pixel comparison with the old individual renderer,
both 24-chromosome overview layouts at low DPI, preserved 13/15 information fonts,
PNG/JPG dimensions/DPI, wrong-assembly rejection, private/shared equivalence,
DPI/format/bin invalidation, damaged individual/panel repair, interrupted and
failed-save recovery, cleanup and disabled-index handling. S09 scientific modules
are unchanged. Numeric tests explicitly stop before S10; dedicated S10/CLI tests
execute the actual renderer at low DPI.

At 600 DPI the existing two-column layout is 15600x24000 pixels, exceeding
Pillow's default pixel threshold. S10 scopes decoding to expected generated-image
dimensions and restores the original limit; it does not globally disable image
limits. This policy was tested without allocating full-size overview rasters.
Shared-image eligibility was exercised at low DPI using a test-only default-DPI
patch; production eligibility still requires the configured default 600 DPI.
No real genome scan/download or full-resolution real-data rendering was run.
Normal execution now completes S00-S10 and stops at pending S11 with exit 3.
The owner subsequently approved S10 and reported a successful manual real-data
test, and explicitly authorized its implementation commit (see the acceptance
entry above). Exact full-resolution parameters are not inferred from that report.

## S09 owner acceptance and remaining stages (2026-12-12)

The owner approved all S09 implementation, tests and documentation for commit
and reported a manual run on real data whose results appeared correct. This is
owner-reported normal-path acceptance; no particular assembly, site count,
cache/recovery scenario or archived-baseline comparison is inferred from this
report. The agent did not repeat the real-data scan. Prior small-fixture test
evidence remains applicable; this acceptance update changes documentation only.

The next step is to review and agree S10: integrate the existing CENP-B plotting
code with saved S09 tables and S03 annotations, preserve the existing scientific
and visual conventions, and add independent image checkpoints/cache/progress.
Do not implement it until its details have been agreed. S11/M9 then validates
requested deliverables, publication exports and provenance, with colony and
Empirical results excluded from this article. The final comparison against
archived hs1 results remains deferred until the owner makes them available.
Colony/Empirical reintroduction is later work, not required for this article;
the same-branch policy remains in effect.

## Dependency diagnostic follow-up (2026-12-12; owner approved for commit)

The owner reported S08 failing with a generic ModuleNotFoundError in the execution environment.
The missing module cannot be identified from that old message alone. The runner
now reports a validated module identifier without exception text or host paths,
and distinguishes missing project modules from missing third-party dependencies.
README troubleshooting points to the same runtime environment and the pinned
requirements. Twenty-three synthetic runner tests passed, including missing
dependency/internal-module cases and unsafe-name redaction. No access to the execution environment,
package installation or real-genome processing was performed by the agent.
The owner subsequently installed the missing dependency in the execution environment and
reported that the error was resolved; the module name was not supplied.

## S08 implementation status (owner approved for commit)

Implemented `analysis/d3u_circos.py`, `analysis/circos_render.py` and
`core/circos_progress.py`. The stage consumes S06 paired bins and S03 prepared
reference artifacts, with display-only name/coordinate normalization. Density
values are not recomputed. Red tracks, original radii/fonts/spacing/ticks and
per-pair maximum+2 scales are retained. Individual figures and the A4 3x2 panel
use requested formats/DPI and configuration-derived assembly titles. Fewer pairs
leave blank cells; zero counts render normally, and no nuclear input produces
an empty `output/circos_figures.json` plus a no-figure message.

Lossless individual masters, JPEG derivatives and the panel have separate content
checkpoints and per-artifact shared eligibility. Panel repair reuses individuals;
format changes reuse masters, and DPI changes only rebuild figures. Relevant
library/FreeType versions, font hashes and default styles enter image identity.
Headless rendering closes images/figures, including exceptions before plotfig
returns. The console reports individual completion above sector/render activity,
then panel/export and grouped integrity tasks. S04-S07 scientific modules and
legacy source remain unchanged. The default pipeline now completes S00-S08;
optional CENP-B and final export integration remain pending.

Seventeen dedicated small-fixture checks cover actual low-DPI rendering, exact
S06 heights/edges/final widths, names/cytobands, legacy visual parameters, six
individual figures and a panel, subset blank cells, requested formats/DPI,
zero/empty inputs, shared/private parity, interruption/partial writes, repairs,
renderer cleanup and targeted invalidation. Synthetic two-chromosome individual
and six-panel previews were generated at 100 DPI under
`output/S08_Plot_Preview/` and visually inspected. These are illustrative counts,
not genome-derived results. The owner subsequently reported successful manual
S08 acceptance: individual figures and the six-cell panel matched expectations
after installing the missing dependency. No particular test DPI or
archived-results comparison is inferred from this report.
Numeric-stage regression helpers explicitly disable S08 rendering; S08 and CLI
tests use the actual renderer at low resolution, avoiding unnecessary 600-DPI
image generation in unrelated unit tests.

The 101-test numeric/infrastructure regression run passed. Focused actual CLI,
reference preparation and multiprocessing integration checks also passed after
the screening-hint fix described below.

Default-worker demo acceptance exposed a repeatable Windows sharing violation
when parallel S05 writers updated the same optional cache-screening hint. A
limited `SharedCache._save_screen` change treats Windows errors 5/32/33 on that
hint as best effort, after actual hash verification/known validated publication.
Losing the hint forces a later rehash; authoritative writes and other errors
still fail. Two focused tests prove hash checks are retained, corruption is
rejected and unrelated errors propagate. The demo and parallel shared-publication
tests then passed. This is an infrastructure fix, not a scientific/cache-key
change. No real genome processing or new branch was performed by the agent.
The owner approved all S08 code, infrastructure fixes, diagnostics, tests and
documentation for commit on 2026-12-12. Full archived hs1 parity remains deferred.

## Approved S08 contract (implementation authorized; commit requires owner approval)

Render the selected S06 paired bin tables using S03 prepared lengths/cytobands;
do not recount occurrences or change S04-S07 calculations. Use S06 counts and
raw density directly, including zero bins. Correct the old Circos boundary and
final-bin discrepancies: plot [Bin_Start-1, Bin_End) with actual Bin_Length,
without modifying stored coordinates or statistics. Exclude chrM as before.

Preserve the old red raw-density track, cytobands, fonts, radii, 2-degree sector
spacing, 40-Mb ticks and per-pair global ymax=max(density)+2. Retain one individual
image per selected pair and the portrait A4 3x2 panel; for fewer than six pairs,
leave unused cells blank. Keep default pair order and natural chromosome order.
Derive the assembly/species title from configuration instead of hard-coding hs1.
Use requested PNG/JPG formats and DPI (default 600). Do not enable significance,
colony, logarithmic or enrichment tracks. Comment migrated colony calculations
and plotting calls and preserve the original legacy source.

Run sequentially/headlessly, without plt.show(). Validate/save each individual
image before proceeding; build the panel from completed individual artifacts.
Close figures promptly. Keep an internal lossless PNG master for panel assembly
and requested format exports; do not expose an unrequested format as a public
deliverable. Cache/checkpoint each master, requested derivative and panel
independently, with stable filenames. Eligible default artifacts can be shared;
custom settings remain private where relevant. Include relevant renderer,
library/font/style identity. Changing formats/DPI/style cannot invalidate S04-S07;
changing S07 alpha/background settings cannot invalidate raw-density images.
Repair a missing panel without redrawing completed individual figures.

Show completed figures above current rendering activity, then panel/export and
integrity tasks; percentages only for measurable work. Finalize success/failure/
interruption accurately and retain completed image checkpoints. Nuclear input
with zero counts still yields a zero-density figure; no nuclear chromosomes
yield an explicit no-figure message and empty figure index, not fabricated plots.

Validate on small fixtures only: plotted heights equal S06, exact bar bounds and
short-final widths, cytoband/name alignment, selected pairs, empty/zero data,
PNG/JPG/DPI, renderer cleanup, cache/private parity, interruption/resume,
targeted invalidation and panel-only repair. Inspect generated tiny individual
and six-cell panel images visually. Full real-data/manual figure acceptance
remains separate. No commit, new branch or real-genome processing is authorized.
The owner reported successful manual S07 acceptance before this phase.

## S07 implementation status (owner approved for commit)

Implemented separate Poisson kernels, a statistics adapter and grouped reporting
in `recombination/analysis/poisson_kernels.py`, `d3u_statistics.py` and
`recombination/core/statistics_progress.py`. The kernels preserve the legacy
peak/background/Poisson/summary equations and comment migrated Empirical and
colony operations. Original legacy modules, S04-S06 scientific adapters, reference
I/O and existing cache-policy code remain unchanged. Prepared S03 cytobands use
the old inclusive conversion and annotation helper; S07 is sequential.

Numeric and annotation chromosome receipts are independent. Numeric recipes
exclude annotation settings/alpha; annotation recipes depend on selected peak
bounds, length and chromosome-specific cytobands. Global Poisson BH, assembled
peaks, filtering and the method report have separate receipts. Per-artifact
default eligibility allows a custom alpha or annotation to reuse default shared
tests/BH, while custom outputs stay private. Numeric backend/version is recorded.
CSV reads use round-trip precision, and small old-function comparisons include
exact numerical values, sorting and the final peak CSV bytes. Both Poisson q
columns are retained; there are no active Colony/Empirical records or columns.

`output/d3u_statistics.json` references the four agreed deliverables. Empty
nuclear selection produces headers and an explicit no-tests message. The console
shows chromosomes above Poisson pairs, named final tasks without an invented BH
percentage, and final grouped integrity verification. The default pipeline now
completes S00-S07 and stops at pending S08 with exit 3; S11 integration is also
still pending. Full archived hs1 comparison remains deferred.

Validation uses tiny synthetic references only. Focused acceptance covers old
numeric/annotation/summary parity, Poisson known values/fallback identity, BH
ties/order/NaNs and D3U-only family effects, empty output, shared/private parity,
alpha/annotation/background invalidation, disabled exports, corrupt/missing final
outputs, chromosome resume and interruption inside BH or an incomplete CSV write.
The initial cytoband-invalidation test edited a regenerable S03 output; it was
corrected to edit its original local input and then passed. No real-genome scan,
download, new branch, Circos modification or commit was performed.

## Approved S07 contract (implementation authorized; commit requires owner approval)

Preserve the old statistics formulas and stored coordinates. Consume S06 bins
and S03 annotations without rescanning FASTA or rebuilding counts. Select one
highest-density peak per D3U pair/chromosome, then highest count and earliest
bin for ties. Exclude chrM. Use configured flanking bins (default 15 each side),
excluding the peak, and estimate local rate from total background count/bases.
Retain the old Poisson upper tail, pseudocount fold ratios and chromosome/local
summaries. No-neighbor behavior remains lambda=0, p=0 for positive counts and
p=1 for zero counts. Do not silently substitute missing p-values for this case.
Preserve source for Colony and Empirical operations by commenting their migrated
calls, fields, corrections and report text; neither executes in the S07 path.

Run BH once over all D3U Poisson tests after chromosome checkpoints finish.
Keep both global and by-signal Poisson q columns; they coincide with only D3U.
Exclude colony tests before correction and report resulting q/significance
differences. Filter on global Poisson q <= alpha (default .05). Preserve old
annotation coordinates, acen bounds, edge distances, class priority and missing
acen behavior; default terminal/pericentromeric radii are 1 Mb/2.5 Mb.

Retain Pair_Summary.csv, Per_Chromosome_Peak_Statistics.csv,
Significant_Peaks_Poisson_FDR_<alpha>.csv and README_Statistics_Analysis.txt.
Keep Signal_Type=D3U, original sorting, zero bins and unweighted density means.
No analyzable chromosomes produce header-bearing empty tables and an explicit
no-tests message; no significant peaks produce a header-only significant table.
State the maximum-selection limitation in the method report; reproducing the
legacy calculation does not establish post-selection inferential validity.

Run sequentially. Separate per-chromosome numeric and annotation checkpoints;
perform final BH, merged output and alpha filtering as separate atomic units.
Annotation-only changes must not repeat tests/BH, alpha-only changes only rebuild
filter/report/index, and DPI/worker changes must not invalidate statistics.
Retain completed units on interruption, including interruption during final BH
or publication. Shared eligibility is per artifact for default configurations;
custom settings remain private where relevant. Include numeric backend/method
identity. Cache/no-cache results must agree, with no unnecessary CSV copies.
Show chromosomes above per-chromosome pair progress, then explicit final tasks;
do not invent a BH percentage. Finalize progress on success/failure/interruption.

Test small fixtures only: old-function parity, ties, zeros, short bins, no
neighbors, Poisson tails, BH order/ties/NaNs and D3U-only family, annotation,
empty output, caching, targeted invalidation/repair and interruptions. Full
archived hs1 comparison remains deferred. No S08 changes or commits authorized.
The owner also reported successful manual S06 acceptance; no new real-data
execution is performed as part of this implementation.

## S06 implementation status (2026-12-11; owner approved for commit)

Implemented a separate `recombination/analysis/d3u_bins.py` adapter and S06
reporting observer. S06 depends on S05 and S03, consumes validated pair maps and
prepared lengths, excludes chrM, and publishes chromosome, integrated-pair and
combined bin tables indexed by `output/d3u_bins.json`. The adapter retains the
legacy bin/count/density formulas and uses the original complete-bin helper;
colony-only operations and columns remain commented. Checkpoint CSV reads use
round-trip floating-point parsing to retain exact density values during table
integration. Legacy source files and Circos have not been edited.

S06 is sequential and content-checkpointed by chromosome, with separate
integrated checkpoints. Default reference/motif/chromosome/length profiles and
1-Mb bins are eligible for shared reuse; custom bin sizes remain private.
S06 eligibility lives outside the existing cache-policy module so S01-S05
scientific adapter/policy fingerprints remain unchanged. Figure/statistical and
worker-only settings do not enter bin identity. Changed bin widths rebuild S06
without DNA extraction; missing integrated outputs use chromosome checkpoints.
The grouped console uses overall chromosome progress, per-chromosome pair
progress, integrated-table progress and final integrity verification. Success,
failure and interruption finalize the display with actual completion counters.

The default pipeline now completes S00-S06 and stops at pending S07 with exit 3.
S07 tests/BH, S08 Circos changes and real-genome processing are not part of this
implementation. Validation uses tiny local references and existing loopback HTTP
fixtures only. Dedicated checks cover exact legacy count/density parity and
ordered integrated CSV bytes, zero/boundary/short-final bins, empty/chrM-only
input, cache/private parity, interruption/resume, corruption/missing-table repair,
settings invalidation, disabled exports, failure counters and exact floating-point
checkpoint transport. Existing M4 regression tests passed. Final full hs1
comparison remains deferred. The owner approved the S06 code, tests and
documentation for commit after reviewing the implementation report.

## Approved S06 contract (2026-12-11; implementation authorized, commit gated)

Preserve legacy D3U calculations with minimal changes. Corrections are permitted
only for identified, documented errors or consequences of excluding colony work;
report numerical effects. S06 uses the existing statistics binning convention:
one-based inclusive bin bounds, zero-based bin indices, all bins including zero
counts, a truncated final bin, and density normalized by actual bin length.
Keep the legacy stored occurrence coordinates and calculate the midpoint as
`(Start_Locus + End_Locus) // 2`, then `(midpoint - 1) // bin_size`.
Exclude chrM from bins/statistics as before, while retaining its S04/S05 outputs.
Use the selected orientation-pair maps from S05 without inventing absent motifs.
Retain the ten D3U bin columns; comment preserved colony calculations/columns
rather than deleting them. No statistical tests or BH correction belong to S06.

Consume S05 tables and S03 prepared chromosome lengths; do not rescan FASTA.
Use chromosome checkpoints, eligible default shared cache and custom private
results, with grouped overall chromosome and per-chromosome signal progress.
Execution worker counts and S07/plot settings must not change scientific bin
identity. S06 starts sequentially; S04/S05 multiprocessing remains unchanged.
Test only small fixtures: exact legacy-statistics comparisons excluding colony
outputs, boundary events, zero/empty bins, short final bins, chromosome policy,
cache reuse/repair, interruption and targeted invalidation.

Statistics are the binning reference. The Circos boundary convention and final-bin
density normalization will be aligned with S06 in S08, not during this work.
Do not silently rewrite statistics to reproduce the old Circos discrepancies.
S07 excludes Colony tests before BH and reports changed global q-values or
significant D3U records. The full archived hs1 comparison remains deferred until
the owner's relocated old outputs are available at final acceptance.

The owner authorized committing pre-existing changes, with restoration of the
UCSC hs1 source in a separate commit, followed by a separate commit for this
agreement. Implementation changes require fresh owner approval before commit.
No new branch, real-genome processing, or Circos changes are authorized here.

## M5 preservation agreement and owner manual acceptance (2026-12-11)

The owner approved the M5 inventory and preservation policy. Continue on
`pro_feature_app_develop`; creation of separate D3U/colony branches is cancelled.
This supersedes all earlier branch-split proposals in this document. Preserve
colony code, including migrated definitions, imports, assignments and calls,
by commenting rather than deleting it. Reintroduction for a later manuscript
will take place on the same development line, with compatibility validation.

Preserved source inventory: `recombination/legacy/colonies.py` contains colony
assignment and legacy exports; `statistics_analysis.py` and `circos_plot.py`
in that package still have active colony dependencies; `driver.py` preserves
the old entry path. S04/S05 in `recombination/analysis/d3u_pipeline.py` already
comment colony/distance fields and calls. The old statistics loader requires
colony columns; binning, summaries and peak generation include colony results.
Circos still computes colony data despite its colony drawing tracks being
commented. These dependencies must be commented when integrating S06-S08;
preserve the existing D3U mathematics and coordinates. Exclude Colony records
before BH correction and report any changed D3U global q-values/significance.
CENP-B remains a separate analysis, without a colony-computation dependency.

Local historical evidence includes colony CSVs and a pickle under
`input/Dataset_000/Results/`, colony-count tables and `Results_2.zip` under
`input/Dataset_2/`, and count tables with `Results_1.zip` under
`input/OldResult_Dataset_2_v1/`. Presence is an inventory, not proof that these
are the complete hs1 comparison baseline. The owner has moved the previous
hs1 results outside `input`; they are currently unavailable. Full new-versus-old
hs1 scientific comparison is explicitly deferred to final acceptance when
those results become available. Do not regenerate or move them now. Ignored
scientific data require preservation independently of Git source history.

Owner-reported real-data test: started with a completely cleared workspace,
downloaded the full human hs1 genome through the real network source (not the
temporary local transfer), completed the available pipeline and populated the
cache. Repeating the same run, running a newly initialized run, and repeating
that new run reused cached data without repeated downloads or calculations.
Cache size stayed unchanged after the first population; execution became faster
and console progress matched expectations. This is accepted owner-observed
normal-path network/preparation and same-run/cross-run cache evidence; it was
not independently rerun by the agent. "Completed" here means the implemented
S00-S05 boundary, not the unimplemented S06-S11 deliverables. Manual interruption
recovery and numerical equivalence with archived hs1 results are not established
by this scenario; synthetic recovery/legacy-oracle evidence remains separate.

M5 preservation/branch policy is agreed. The subsequent S06 agreement above
authorizes implementation but retains a separate owner gate before its commit.
No branch operation is authorized.

## Worker settings in initial setup (2026-12-11)

The owner requested worker selection during initial and interactive setup.
The guided form now asks for the global maximum after the run title, followed
by a numeric No/Yes choice for separate stage ceilings. Yes requests S04 and
S05 limits in stage order; all counts must be positive integers, and guided
stage limits cannot exceed the global maximum. The global default is available
logical CPUs minus one, with a minimum of one worker. Separate limits default
to off. CPU affinity is respected where supported. New inputs persist the
detected count; explicit saved counts remain unchanged. Inputs without an
execution block use the detected default. The review includes the settings, which are
saved in the existing `execution` block. The form now has eight sections.

Noninteractive `init` and `init --demo` accept `--workers`, `--s04-workers`, and
`--s05-workers` as persisted initial settings. With `init --interactive`, these
flags seed editable defaults. Existing `run` flags remain transient overrides.
This changes setup only; scientific calculations, cache signatures, progress
reporting, and checkpoint behavior remain unchanged. Validation uses small
synthetic setup fixtures without downloading or processing a human genome.

## Configurable S04/S05 multiprocessing (2026-12-11)

Owner approved optional chromosome-level multiprocessing for both S04 and S05,
default two workers, S03 sequential, no RAM ceiling. This supersedes M4's original
sequential-only scheduling and the earlier proposed six-GB budget. Each worker
performs all work for one chromosome without nested workers. The operator
will measure memory and tune worker counts; no real-data benchmark is authorized.

Implemented optional `execution.max_workers` (default 2) and S04/S05 stage limits,
plus transient `run --workers`, `--s04-workers`, `--s05-workers` flags. A limit of
1 uses the original in-process path. Scheduling is excluded from scientific keys.
The unchanged scientific adapter remains the ordering/manifest authority.
Bounded spawn workers use existing chromosome transactions and cache locks;
only the parent writes run state, logs and UI. Results transfer as small metadata,
are checked against durable receipts, and are rebound in configured order without
repeating scientific computation or CSV semantic validation. Completed whole-stage
cache hits bypass the pool. Partial units preserve the existing keys.

Worker progress uses fixed slots under one main chromosome bar, with one status
line and one motif/map detail bar per visible slot. Excess slots are summarized
on small terminals; events retain all slots and PIDs. Stages remain sequential;
S05 integrated maps and final verification remain sequential. Cancellation stops
dispatch, drains committed results, requests cooperative stop and then joins or
terminates remaining children after a bounded grace period. Worker failure leaves
completed checkpoints available for repair/retry.

Status: implemented; focused small-data acceptance passed. No commit. No machine-level,
real-genome speed or real-genome memory benchmark has been performed.

Tests use real spawn processes and tiny references. Covered serial/parallel CSV
byte equality, deliberately out-of-order completion with original output order,
per-stage limits and transient CLI flags, shared publication and cross-run reuse,
unchanged scientific keys when changing worker counts, S04 and S05 interruption/
resume, repair without re-extraction, worker exceptions, abrupt process exit,
child-process cleanup, invalid options and fixed/compact worker display.
Fourteen dedicated tests cover this execution contract. A final separate case
also confirmed that a partial shared checkpoint produced sequentially is reused
without re-scanning that chromosome when resuming with parallel workers.
An initial focused regression ran 85 tests successfully. A later extended run
exposed a Windows path-form race: ntpath.realpath can retain the internal extended
prefix only on a concurrently-created target and trigger a false confinement
failure. Windows workers now consistently use the extended form internally;
public paths remain relative and path_utils confinement checks are unchanged.
After that fix, the worker matrix plus repeated S04/S05 interruption cases passed
(13 test executions). Another 25-test focused run passed, including abrupt worker
exit/recovery, invalid CLI values, display, configuration and package entry points.
Legacy M4 tests explicitly select one worker so their parent-process mocks remain
meaningful; separate spawn tests establish parallel equivalence. The extended
75-test run was not repeated wholesale after this targeted fix (one existing
Windows link-privilege test was skipped in that run).
Existing owner edits to the reference transfer source and requirements file are
outside this implementation and are preserved.

## M4 grouped progress refinement (2026-12-10)

Owner requested the S02-style low-noise display for S04/S05: cache preflight
first, two work bars, then a separate aggregate integrity phase. Implemented an
execution reporting observer outside `analysis/d3u_pipeline.py`; scientific
handlers, settings, versions, recipes and the temporary local hs1 source remain
unchanged. No existing completed/partial cache is intentionally invalidated.
The main S04 counter measures completed chromosomes; the secondary counter
measures completed requested motifs, never an inferred regex-scan percentage.
S05's secondary counter measures validated/registered maps; integrated tables
have their own aggregate phase. Final integrity checks checkpoint groups under
the existing hash/metadata policy, validating each shared bundle once per group.
Per-chromosome validation and publication remain immediate so interruption does
not lose previously completed work. Detailed events are retained; only console
rendering is consolidated. No real-genome scan or commit is authorized here.

Validation: 13 dedicated small-data tests cover preflight ordering, per-pattern/
registered-map counters, final verification after durable publication, unchanged
preexisting shared-stage signatures, old partial private/shared checkpoints,
S04/S05 interruption/resume, failed private/shared final verification with retry,
throttled plain output, ANSI two-row replacement, 80-column status visibility
and non-hidden cache warnings. All passed across focused runs. Existing M4,
runner, console and S02 reporting regression (51 tests), progress lifecycle and
package layout (15 tests), and the real CLI fixture (one test) also passed.
Final shared missing-map/occurrence repair was exercised again successfully.
No real reference or owner run/cache was accessed. Changes remain uncommitted.

## M4 approved contract and implementation (2026-12-10)

The owner approved implementation of S04/S05 after reviewing each decision.
Only small synthetic acceptance is authorized; no real-genome scan, commit,
branch split or restoration of the temporary local hs1 transfer is authorized.
The local transfer override remains active. M3 manual testing was reported as
successful by the owner; live network acceptance remains a later exercise.

- Preserve legacy per-pattern `re.finditer(..., re.IGNORECASE)` semantics:
  non-overlapping within a pattern, independent orientation scans, six-base
  matches including matches inside longer repeats. Preserve pattern order.
- Preserve legacy coordinates exactly: start()+1 and end()+1. Do not repair
  endpoints, browser URLs, sequence case, Core values or chromosome labels.
- Retain columns Core, Repeat, STR, Sequence, Start_Locus, End_Locus,
  Chromosome_Name, Link_to_Location and legacy sorting behavior.
- Comment, never delete, migrated definitions/assignments/output-list entries
  for Distance_from_previous, Distance_to_next, Colony_Index,
  Colony_Member_Count and Colony_Type, and dependent colony calls. The old
  standalone implementation remains preserved until the agreed M5 separation.
- Retain four table families: all occurrences per chromosome, individual and
  paired maps per chromosome, integrated individual and paired maps. Use only
  requested patterns; never add a missing orientation automatically.
- Process chromosomes sequentially. Publish each validated chromosome as a
  checkpoint; restart only unfinished work. S05 consumes S04 checkpoints and
  must not rescan FASTA when a derived table needs repair.
- Cache eligible default artifacts and keep custom results run-local. Cache
  identity includes sequence content, motifs and extraction contract/version.
  Plot/statistical settings must not invalidate extraction. Cached and fresh
  scientific tables must match.
- Report chromosome/pattern activity and table progress; percentages only when
  measured. Preserve terminal success/failure/interruption finalization.
- Accept using small legacy-oracle comparisons of complete ordered rows after
  excluding the five colony/distance columns, plus empty/subset/case/overlap,
  interruption, corruption, cache/off/cross-run and unrelated-setting checks.
- Later statistics must exclude Colony tests from the BH testing family.
  Changed D3U q-values/significant results must be reported for owner review.
  This approved scientific exception belongs to M6, not extraction in M4.

Status: S04/S05 implemented; focused small-data acceptance passed. Owner review
and comparison with previously saved real-genome results remain pending. No commit.

Implementation: sequential per-chromosome pandas/regex extraction; content-keyed
private/shared checkpoints; individual/paired/integrated maps and count index;
export binding in `output/d3u_tables.json` without copying cache payloads. S04
depends on S02, so annotation-only changes do not rescan DNA. Disabling CSV export
removes only the adapter-owned public index while preserving internal artifacts,
including when all D3U branches are disabled. The default CLI now completes
S00-S05 and stops at the unimplemented S06/M6 boundary with exit 3. CENP-B and
final export stages also remain pending.

Acceptance evidence:
- Nine M4 tests cover actual legacy `colonies.process()` output comparisons
  across all four table families, complete ordered rows, legacy endpoints/case/
  URLs/labels, empty/subset inputs, cache-off/default cross-run equivalence,
  interrupt/resume, changed single chromosome, private/shared missing-map repair,
  missing cached occurrence repair, export toggles and progress task boundaries.
  The new unified path is checked with colony calculation patched to fail if called.
- Final focused regression: 45 tests passed (M4's first eight cases, runner,
  console and the three previously failing regression cases). The ninth M4
  shared-repair test then passed separately. Configuration/setup/workspace/input/
  package-layout regression: 66 tests ran, 65 passed and one Windows link-privilege
  case skipped. `git diff --check` passed.
- An earlier broad 111-test run exposed private content-checkpoint receipt
  confinement and an outdated HTTP-checksum fixture; both were fixed and retested.
  One Windows PermissionError during cache publication was not reproducible in
  three subsequent focused executions of the affected cache relocation test.
  The broad 111-test command was not repeated after the focused fixes.
- No owner workspace/cache, local hs1 file, real reference download or real-genome
  scientific scan was used. Tests create and clean their own tiny temporary data.

## Progress finalization refinement (2026-12-10)

Activity measurements are now retained before display throttling. Scoped progress
forces final success at the known total and records failed/blocked/interrupted
work at its last measured count, clearing stale ETA. Final task status is separate
from parent stage state in structured events. Download failure reporting checks
persisted partial-file bytes, unknown transfer size becomes known at successful
EOF, and checksum/copy/integrity activities have independent boundaries. Private
multi-file copies close each file's bar before starting the next. Terminal and
redirected output preserve final markers. Abrupt OS termination cannot redraw
the old terminal; normal artifact/partial-file recovery still applies. These
changes do not resume the owner's real-genome acceptance run.

## Shared cache implementation (2026-12-09)

The owner approved per-artifact default eligibility, publishing successful
default misses into a workspace cache and run-to-cache references by identity.
Implemented SHA-256 object storage, immutable artifact bundles, completed shared
stage records, per-artifact process locks/wait reporting, resumable shared HTTP
partials, integrity screening/full verification, quarantine and read-only cache
status. Input schema 4 adds versioned cache policy and typed references; local
schema 3 remains readable. S01-S03 share curated hs1/hg38 defaults. The tiny demo
has a separate exact-content profile. Private/custom inputs and outputs remain
inside their run, and private copies cannot write through to shared objects.
Run state/logs and artifact bindings remain local. See [SHARED_CACHE.md](SHARED_CACHE.md)
for contracts, keys, retention, integrity limitations and commands.

The foundation exposes explicit stage/unit caching for future analysis adapters;
At that acceptance point M4 onward still required implementation; the approved
M4 work is recorded at the top of this document.
Unknown stage IDs are not automatically eligible. No legacy-data migration,
automatic eviction or full human-genome execution is performed in this phase.
The original full-genome acceptance gate remains pending. Validation uses tiny
synthetic runs, curated-source HTTP fixtures and real child processes.

Final acceptance: 167 tests executed, 166 passed and one skipped for Windows
filesystem-link creation privileges. Two separate synthetic runs through the
real main.py CLI completed S00-S03; the second reused all three shared reference
stages. Run-specific S00 validation was still performed. No full human-genome
download or scientific scan was run. Changes are not implicitly committed.

## Repository organization (2026-12-08)

At the owner's request, source files are grouped under `recombination/` by
responsibility: `cli`, `config`, `core`, `reference`, `analysis`, and `legacy`.
Synthetic tests are in `tests/`, the CSV utility in `tools/`, and development
documents in `docs/`. Root `main.py` and its CLI arguments are retained;
`python -m recombination` is an alternative entry point. Source imports,
mock/subprocess module targets, standalone commands and documentation paths
use the new package hierarchy. A shared project-root constant preserves data
locations when source files move. Existing run/artifact paths, stage versions,
scientific algorithms, legacy data and the agreed branch are preserved.
This organization does not implement M4 or perform the D3U/colony branch split.

Validation: the relocated 139-test synthetic suite passed (138 successful, one
Windows filesystem-link privilege skip). Four additional layout checks passed,
including stable data roots, module/script entry points, execution from another
working directory and standard-library-only base CLI startup. Updated input
configuration tests also passed. All 18 relocated application/scientific modules
retain the same logic after excluding imports, documentation and data-root
anchor changes. The existing synthetic M3 run reused S00-S03 and retained its
input.json bytes. The saved local IDE scanner configuration now uses module
mode; standalone module commands and Markdown links were checked. No real
genome download/scan or legacy-data migration was performed.

## Unified pipeline roadmap (design draft, 2026-12-06)

This document records the redesign and milestone status. Except for M1-M3 as
described below, it does not describe implemented behavior. Before
each milestone, agree its inputs, behavior, validation, and completion criteria
with the project owner; implement that milestone only after approval. Update
this roadmap as decisions are approved and work is completed.

The immediate manuscript requires D3U analysis without colony code or colony
results in its final release. Preserve the existing colony implementation and
existing scientific outputs for later research. Shared pipeline work comes
first; colony functionality is disabled through preserved commented code on
the same development branch, as agreed in M5. CENP-B is a separate analysis whose inclusion in the manuscript
pipeline must be decided, rather than automatically required.

### Current implementation versus target behavior

- The legacy entry point runs plotting and statistics against the fixed
  `Results_Set_2026_11_01_23_42_29`; extraction is commented out. M1 adds
  independent configuration setup/validation commands without running analysis.
- Outputs currently live inside the input dataset. The target separates
  run inputs from generated outputs and removes hard-coded result paths.
- Sequence extraction, colony assignment, and downstream CSV schemas are
  coupled. D3U extraction and its consumers must become independent of colony
  fields before the manuscript branch removes colony functionality.
- Shared development continues on `pro_feature_app_develop`, as confirmed by
  the owner. The M5 decision cancels the proposed D3U/colony branch split. References to "main" below mean the eventual
  integration branch. This plan does not authorize branch creation, checkout,
  or merge; those operations require agreement at the relevant milestone.

### M2 implementation review (2026-12-08)

Implemented a standard-library runner with S00-S11 dependency traversal,
per-run OS writer locking, atomic state/receipt publication, structured event
logging, SHA-256 output verification, configuration/method/dependency signatures,
and validated per-unit checkpoints. Input identity uses a documented metadata
screening cache, with `--verify-inputs` for forced hashing. Completion receipts
record the relevant settings, input identities, upstream completion IDs, method
version, checkpoint coverage and artifact hashes using run-relative paths.

The new `run <run-id>` command persists execution state separately from input.
At the M2 acceptance point, only S00 had an implemented adapter; M3 below
adds S01-S03. Later consumers are blocked and unrequested branches disabled. No legacy
scientific stage is invoked. `validate` and the earlier `--run` flag retain
their setup-only behavior. Scientific stage adapters, download retry and
per-chromosome scientific validators remain work for their later milestones.

Synthetic checks cover output reuse; bin/plot/motif and method invalidation;
independent-branch preservation; missing and same-size corrupt outputs;
checkpoint continuation after interruption; stale running-state and malformed
state recovery; incomplete event-tail repair; publication/validation failures;
missing inputs; unsafe receipt paths; incompatible versions; and real
cross-process lock exclusion. The combined M1/M2 suite has 92 tests: 91 passed
and one filesystem-link privilege test skipped on Windows. No real-genome
analysis was performed. No commit is implied by implementation approval.

M2 was accepted and committed as `7745d16`. Existing scientific results remain
untouched.

### M3 implementation and acceptance (2026-12-08)

Owner authorized implementation with dynamic progress, small synthetic tests
first, and the original genome download only as the final acceptance step of
this phase. No D3U, CENP-B or colony scan is authorized by this reference test.

Implemented S01 genome acquisition, S02 streaming chromosome preparation and
S03 annotation acquisition/normalization and compatibility checks. A Python
standard-library implementation replaces the need to launch the external Java
decomposition utility in this pipeline; the legacy utility is not modified.
Per-chromosome checkpoints, durable partial HTTP transfers with validator/range
checks, provider MD5 for recognised UCSC genome URLs, SHA-256 receipts, and
atomic original-source-preserving `input.json` updates are integrated with M2.
Stage finalization repairs interrupted input updates on reuse. Input-update
locking now releases with the OS process rather than leaving an exclusive
creation lock after a crash. Changing only annotations preserves genome stages.

Progress includes bytes/known totals, rate and ETA for transfers, sequence bases,
selected chromosome counts and long integrity checks. Terminal output updates
in place; redirected logs receive throttled lines and structured measurements.
`init --demo` creates a reproducible tiny synthetic run requiring no network.

The small-fixture suite covers local/gzip/ZIP/folder inputs, bounded-memory
unwrapped FASTA, aliases, duplicates, empty/invalid/truncated records, missing
chromosomes, size mismatch, cytoband overlap/bounds/coverage, mitochondrial-only
selection, original-source history, changed selections, independent annotation
invalidation, corruption repair, interruption recovery before input updates,
HTTP resume/restart/error paths, changed adjacent metadata, and provider checksum
mismatch. A persisted demo run was executed twice: S00-S03 completed, then all
four were reused with no network. Live UCSC metadata also passed parsing and
bounds checks: 25 chromosome lengths, 862 cytoband intervals, no out-of-bounds
intervals; chrM appropriately has no cytobands. These are reference-format
checks, not a full-genome acceptance result.

Final combined local suite: 120 tests, 119 passed and one skipped because
Windows did not grant filesystem-link creation privileges. `git diff --check`
passed. The demo remains in the ignored workspace for owner acceptance.

After the synthetic checks passed, the authorized final full hs1 download was
requested through the execution permission gate. That request was rejected by
the user before the command started. No full genome was downloaded and the
original run's configuration/state was not changed. Full-reference transfer,
provider-checksum comparison, large FASTA preparation and actual network
interruption/resume remain unverified. M3 implementation is ready for review,
but its full-data acceptance step is pending renewed execution permission.

### Same-branch preservation of colony work (supersedes the branch-split proposal)

Continue development on `pro_feature_app_develop`. Do not create separate D3U
and colony branches. Preserve the legacy source and comment colony-specific
imports, fields, calculations, statistics and drawing calls in the integrated
D3U path, rather than deleting them. Retain the eight-column D3U contract and
keep historical colony outputs separate from current manuscript deliverables.
Future colony reintroduction will use this development line and must be checked
against the then-current shared interfaces; uncommenting alone is not evidence
of compatibility. See the M5 agreement above for the source/data inventory.

Git preserves source history, not ignored scientific datasets. `workspace/`
and historical `input/` and `output/` folders are excluded from Git. Preserve
scientific artifacts with their input identity, parameters, coordinate
conventions and producing revision. The owner has relocated the old hs1 results;
new-versus-old comparison is deferred to final acceptance. No data migration,
regeneration, branch operation or merge is authorized by this preservation plan.

### One persisted input contract for local execution

M1 format: UTF-8 `input.json`, rather than an unstructured `input.txt`.
JSON gives interactive setup and batch execution the same typed, versioned contract
without an extra parser dependency. M1 behavior was approved; the field layout
is provisional and explicitly remains open for critique after implementation.

- With an existing input file, load and validate it before executing stages.
- If it is absent in an interactive terminal, offer either template creation
  or guided questions. Template creation writes the approved defaults,
  reserves output ownership, and stops before analysis. Guided setup also writes
  the file first; execution then reloads and validates that persisted file.
- Other local interfaces can produce the same file and invoke the same non-interactive
  runner. Analysis functions must not call `input()` or depend on a terminal.
  A non-interactive invocation with missing data reports actionable errors
  instead of waiting for answers.
- Record schema version, run identity, input/output locations, species and
  assembly, source files or acquisition choices, chromosome selection, motif
  definitions, scientific parameters, optional analyses, and requested outputs.
  Define path resolution relative to the configuration file and distinguish
  local paths from URLs. Validate required fields and incompatible choices.

Run layout (M1); future stage artifact subfolders remain illustrative:

```text
workspace/
  <run-id>/
    input.json
    input/
      genome/
    output/
      .run_identity.json
      run_manifest.json         # future effective configuration and provenance
      state.json                # future stage/checkpoint records
      logs/
      prepared_inputs/
      genome_details/
      d3u/
      plots/
      statistics/
      publication/
```

Use "output" as a directory containing multiple artifacts, not one
`output.txt`. Generate a UTC timestamp with
milliseconds and a collision-resistant suffix once during setup, and persist
the run ID and relative input/output paths in the input file. Resuming must
reuse them; it must not create another timestamped run automatically. A new
run is an explicit action. Do not copy multi-gigabyte references unnecessarily:
use files already inside this run and record their identity. Acquisition/import
of external datasets must be an explicit future preparation operation. Final
directory names and collision handling are implemented by M1 as documented in
README. M2 adds execution state and checkpoint artifact subdirectories; scientific
artifact contracts are defined in subsequent milestones.

### Complete stage inventory and dependencies

Every launch traverses the ordered stage definitions from the beginning to
assess prerequisites and validity. Traversal does not mean repeating completed
calculations. Stages that are disabled or unnecessary for supplied inputs are
reported explicitly.

| Stage | Work | Prerequisites / resulting artifacts |
|---|---|---|
| S00 | Load, complete, persist, and validate configuration; establish run paths | Valid persisted input and stable run identity |
| S01 | Acquire or locate genome FASTA and assembly-specific reference annotations | Local reference sources and recorded provenance; manual acquisition may wait for user-supplied files |
| S02 | Decompress when required; inspect FASTA records, select chromosomes, normalize names, and validate sequences | Prepared chromosome inputs; incorporate or replace GenomeDecompositor behavior after review |
| S03 | Prepare chromosome lengths and cytobands; verify assembly, naming, and coordinate compatibility | Genome details shared by consumers; no fallback to another assembly |
| S04 | Parse motifs and extract D3U occurrences | Per-chromosome occurrence tables independent of colony fields |
| S05 | Produce individual and paired D3U maps and summaries | Integrated D3U tables; no requirement to calculate colonies |
| S06 | Construct complete bins and D3U counts/densities | Versioned bin tables using one agreed coordinate convention |
| S07 | Select peaks, compute local tests and FDR, and annotate regions | D3U statistical tables; no colony tests in manuscript release |
| S08 | Render D3U Circos plots and composite panels | Valid D3U/bin and reference data; changes to display settings do not rescan FASTA |
| S09 | Optionally scan CENP-B and summarize its relation to acen | Separate occurrence and summary tables, dependent on reference inputs rather than D3U extraction |
| S10 | Optionally render CENP-B plots | Saved S09 tables and compatible cytobands; redraw without rescanning |
| S11 | Validate final deliverables, prepare publication exports, and report run status | Explicit export schema and provenance; exclude colony artifacts from manuscript deliverables |
| C01 (future colony feature on the same development line) | Assign colonies to individual and paired D3U occurrences | Shared D3U contract plus approved colony definition |
| C02 (future colony feature on the same development line) | Produce colony summaries, bins, tests, and plots | Colony artifacts in a dedicated output namespace and explicitly defined testing families |

S07 and S08 are separate consumers of prepared data; plotting failure must not
invalidate successful statistical results. S09/S10 are an independent optional
branch. Historical manual filtering of peak tables, including local L1/L2
files, needs an explicit rule before it can become a reproducible export step.

### Restart, validation, and invalidation contract

Proposed stage states are `pending`, `blocked`, `running`, `completed`,
`failed`, `interrupted`, `stale`, and `disabled`. A reused completed stage is
reported as `SKIP: validated outputs reused`; it remains completed. File
existence alone never establishes completion.

For each stage, record its relevant configuration, upstream artifact identity,
method/schema version, checkpoint coverage, validated outputs, and timestamps.
Keep the requested input configuration separate from execution state. Detect
changed or missing inputs/outputs, incomplete writes, changed parameters, and
incompatible schemas. Define integrity checks for large files so validation
does not silently reread entire genomes on every launch; metadata can be a
screening check, but scientific reuse needs an explicit content-identity policy.

On inconsistency, invalidate that stage and its dependent descendants. Earlier
valid stages and independent branches remain reusable. For example, changing
plot styling invalidates plots; changing bin size invalidates affected bin,
statistical, and plot stages; changing motif extraction semantics invalidates
D3U extraction and its descendants. It does not invalidate CENP-B scanning.

Write temporary outputs and validate before promoting them to completed
artifacts; persist state safely and prevent concurrent writers to one run.
Recover interrupted stages by checking their artifacts rather than trusting an
old `running` flag. Agree checkpoint granularity before implementing expensive
stages: preferably chromosome/motif units for extraction and signal/figure
units downstream, so completed work within an interrupted stage can be reused.
Do not silently treat incompatible legacy CSVs or pickle files as new-format
outputs. Legacy import requires a reviewed compatibility check.

### Console progress and future UI events

Emit structured stage events that console renderers and other local tools can
both consume. Include run ID, stage ID, state, action, reason for reuse or
recalculation, and relevant paths. Show a short startup plan and final summary
of completed, reused, failed, blocked, and disabled work. Identify the failing
step and what is needed to continue.

Use progress bars for measurable work such as downloads, sequence scanning,
chromosome processing, and large table writes. For long work without a reliable
total, print periodic activity updates instead of an invented percentage.
Throttle updates, avoid per-occurrence logging, and expose useful elapsed time,
counts, and worker limits. A skipped stage should explain why it was skipped.

### Implementation milestones and approval gates

M1-M9 implementation is complete. M1/M2 and S01-S11 have the approvals and
small-data evidence recorded above, with owner-reported normal-path real-data
acceptance of the integrated pipeline. M5 preservation and same-branch policy
remain agreed. Full archived hs1 comparison is still deferred; the current
acceptance report does not establish that scientific comparison.
The later owner decision requires colony code to be
commented and preserved, superseding removal wording in the original draft.
Each milestone is reviewed and approved separately; commits and branch
operations are not implied by implementation approval.

M1 provides a standard-library configuration API, template and guided setup,
stable run locations, output ownership checks, and read-only validation. It
does not launch scientific stages. Legacy scientific code remains available
for later integration, but its old two-path CLI dispatch is disabled. Field names and grouping are provisional at the
owner's request. Validation uses small temporary fixtures; no real-genome scan
is authorized or performed for this milestone. See README for the implemented
commands, field contract, and exit statuses. M2 adds durable execution state
and recovery; the M1 ownership marker does not represent stage completion.

M1 form approved on 2026-12-08: 21 questions in seven sections, numeric options
with custom-value subquestions, explicit defaults, and a readable final review.
Default species is human, assembly hs1, matching provider sources are suggested,
and CENP-B defaults to enabled. Custom numeric examples use default values.
Nonhuman identity may be recorded but requires manual assembly/chromosomes.
The human-only automatic identity-validation limitation is shown after all
fields are collected as a non-blocking final note, not as an early warning or
scientific-execution restriction. The form does not discover other
species' assemblies. Genome type is inferred from location or confirmed when
ambiguous. Recognised source identity and adjacent reports support mismatch
review; sequence content validation is still M3 work. No live metadata fetch
or reference download is performed during setup.

Genome reuse refinement: question 04 lists candidates from input/genome in the
current run and earlier canonical runs in the same workspace, with explicit
empty-state text. Existing current-run files are selected directly. Earlier-run
inputs are copied in bounded-memory blocks only after final Save, preserving
run confinement and original data. Cancellation performs no copy. Candidates
are preliminary header/format discoveries, not assembly-validated scientific
artifacts. Future download and chromosome-preparation stages should write to
input/genome (or its chromosome subfolder) so reuse can be offered. Add durable
copy retry/checkpoints in the execution runner; this UI change does not add
network downloading, ZIP extraction or genome analysis.

Schema v3 stores annotation source choices, explicit identity reviews/overrides,
and preparation history inside each workspace run. Previous layouts require
explicit migration; they are never silently moved. The preparation
update hook validates a local artifact via a required stage callback before
atomically updating input.json, preserves original sources in history, and
keeps run identity/paths stable. M3 adapters must call it after successful download,
splitting, or annotation preparation, then use local artifacts on later runs.
Completed checkpoints still require validity checks; a local path alone is not
proof of completion. Review remote annotation availability and full assembly
compatibility in M3, and apply the same explicit mismatch policy to evidence
discovered there. Retain all owner-approved wording and removed sentences.

Run-confinement requirement supersedes the earlier split input/output layout.
All run-local inputs, examples, configuration, console output, metadata evidence
and ownership/history records are relative to workspace/<run-id>, containing
input.json, input/ and output/. No parent segments are accepted or displayed.
Reject absolute, UNC, drive-qualified and home paths, and resolve filesystem
links to check containment. Prompt for an alternative rather than rewriting
an escaping path. CLI selection uses run IDs; configuration selection cannot
leave the execution workspace or redirect to another run through a link.
Absolute resolution is internal only; HTTP(S) URLs are unchanged. Execution logs,
artifact generation and interface events must preserve this rule. Keep
historical data intact and require explicit migration/import for older layouts.

Console readability refinement: after committing the completed M1/workspace
work as df80aba, add larger question/section spacing and distinct error/retry
blocks. ANSI color is optional (`--color auto|always|never`); plain redirected
output and unsupported terminals retain all textual boundaries and status
labels. This presentation-only change does not alter scientific parameters,
run identity, stored fields, or confinement rules.

Follow-up console refinement: all genome-source branches and custom-value
subquestions use the same heading/separator renderer. Review values are bright
green when ANSI is enabled; real terminal input inherits
green while typing, with reset on completion/interruption. IDE input editors
may ignore live styling. Per owner feedback, do not reprint an Answer line
after user input; retain live input styling and the final review only. Defer
unknown-identity limitations to final review and avoid repeating them after
the interactive save; standalone validation still reports its final notes.

| Milestone | Scope to agree before implementation | Completion evidence |
|---|---|---|
| M1 | Input schema/format, template and wizard behavior, stable run layout, configuration/path validation | Both setup routes produce the same validated file; reload preserves run paths; incomplete templates cannot start analysis |
| M2 (implemented and accepted) | Shared runner, dependency graph, states, event reporting, integrity policy, safe writes, interrupted-run recovery | Synthetic DAGs demonstrate reuse, missing/corrupt output detection, targeted invalidation, checkpoint recovery and OS writer locking; integrated normal-path acceptance reported by owner |
| M3 (implemented; owner normal-path acceptance reported) | Reference acquisition and FASTA preparation (S01-S03), Python replacement, manual-input handling | Owner reports full hs1 network acquisition from a clean workspace and same-run/cross-run reuse; synthetic recovery evidence remains separate |
| M4 (implemented; owner normal-path acceptance reported; final scientific comparison deferred) | Integrate legacy-compatible D3U S04-S05; preserve coordinates/counts and comment migrated colony code | Small-data legacy-oracle/recovery checks plus owner-reported full hs1 S00-S05 and cache reuse; old hs1 results are relocated and currently unavailable |
| M5 (preservation policy agreed) | Preserve source/data evidence on the current branch; no branch split; comment colony dependencies during downstream integration | Source/data inventory reviewed; old hs1 baseline relocated by owner; final scientific comparison deferred |
| M6 (S06 and S07 implemented and owner-approved) | Shared binning and Poisson-only D3U statistics (S06-S07); preserve approved legacy rules; comment colony/Empirical work | Small legacy-oracle, boundary, peak/annotation/BH, cache, invalidation and recovery checks; full archived hs1 comparison deferred |
| M7 (S08 implemented and owner-approved) | D3U visualization using S06 values, legacy appearance, individual images and six-cell panel | Small numeric/render/cache/recovery tests, synthetic visual review and owner-reported successful manual individual/panel acceptance; archived hs1 parity deferred |
| M8 (S09/S10 implemented and owner-approved; manual real-data acceptance reported) | Integrate the approved independent CENP-B scan and saved-table plotting | Small-data scientific/visual parity, image recovery, DPI/format isolation and cache checks; owner reports successful manual real-data testing of S09 and S10; archived hs1 comparison remains deferred |
| M9 (S11 implemented, committed and owner normal-path accepted) | Final deliverable validation/index/guide and provenance, followed by user-run acceptance | Small-data recovery/selection/report checks and owner-reported successful real-data execution; scientific contents retained without large-file duplication; archived hs1 comparison remains deferred |
| M10 (later) | Reintegrate preserved colony feature against the accepted shared D3U interfaces | Explicit additive feature commits, compatibility checks, and separate colony deliverables before merge |

Resolve scientific choices at their relevant milestone rather than changing
them implicitly during infrastructure refactoring. Existing results are
preserved, and any required scientific recomputation is discussed explicitly.

### S09 approved implementation contract (2026-12-12)

The owner approved implementation after completing the item-by-item review.
Continue on pro_feature_app_develop; do not create a feature split or commit
implementation without separate approval. Validate only on small synthetic data.

- Reuse the existing 17-base XTTCGXXXXAXXCGGGX scanner: X is A/C/G/T,
  both strands, exact overlapping matches, case-insensitive, streaming 4 MiB
  blocks with 16-base overlap. Preserve reference and motif-oriented sequences.
- Preserve 1-based inclusive sites (End-Start+1=17), intervening-base gaps
  including negative overlaps, natural chromosome/site ordering, and the old
  CENP-B chromosome selection: chrM remains when selected (unlike D3U statistics).
- Extract centromeric annotation from same-assembly acen intervals. UCSC
  [start,end) becomes [start+1,end]; merge touching/overlapping intervals,
  reject disjoint acen rather than filling gaps. Current conversion is correct.
  Retain nuclear acen/length validation and existing missing-acen chrM behavior.
- Preserve inside/outside/overlaps_boundary/not_annotated, signed margins,
  blank non-applicable fields and no_sites. Outside means Total-Inside and
  includes boundary overlaps; the separate boundary count is not additive.
  Annotation-defined acen and sequence matches do not establish protein binding.
- Preserve CENP_B_sites.csv (12 columns) and CENP_B_chromosome_summary.csv
  (21 columns), including their CENP-B gaps. No colony, Empirical, Poisson or BH.
  Correct the old hard-coded hs1 labels/links: use the selected canonical
  assembly; hs1/hg38 browser links use the matching database, unknown assembly
  links stay blank. Do not silently mislabel custom references.
- S09 consumes S02 sequences and S03 annotations independently of D3U.
  optional_analyses.cenp_b enables it. S10 alone will render figures; the old
  standalone RUN_SITE_ANALYSIS switch does not control pipeline execution.
- Use existing parent-owned spawn scheduling and configurable global/S09
  ceilings (CPU-minus-one global default). Workers do not print or edit run
  state. Display overall completed chromosomes above scanned bases per worker;
  only measurable totals receive percentages. Final validation is explicit.
- Commit each chromosome unit only after scan and validation. Interrupted
  chromosomes restart; completed valid chromosomes are reused. Unit identities
  cover sequence content/length, chromosome, acen bounds, motif/strands,
  assembly/species and method. Workers/figure settings are execution-only.
- Use the existing default-reference shared-cache policy; custom/off results
  remain private. Cache presence must not alter scientific content. Publish
  both final CSVs in one validated checkpoint, then publish the output index.
- Acceptance: tiny independent/basewise and old-scanner oracles, chunk/strand/
  coordinate/acen boundaries, empty and chrM results, correct assembly links,
  sequential/parallel and shared/private equivalence, same/new-run reuse,
  interruption, damaged checkpoint repair, selective invalidation and disabled
  behavior. No real-genome scan/download is authorized by this milestone.

S09 implementation evidence (small fixtures only): ten dedicated integration
tests cover the original scanner and independent basewise oracle, exact table
parity, assembly links, empty/mitochondrial cases, serial/parallel results,
private/shared reuse, corrupt-unit repair, sequential and parallel interruption,
selective annotation invalidation, disabled export and console hierarchy. The
existing standalone scanner, saved-CSV plotting and worker-setup tests pass.
The public index is output/cenp_b_analysis.json. The normal implementation
boundary is now S10 (exit 3); this is not evidence that S10 is implemented.
The owner subsequently approved S09 and reported a successful manual real-data
test (see the acceptance entry above). Final archived-hs1 comparison remains
pending; it has not been established by the reported normal-path test.
