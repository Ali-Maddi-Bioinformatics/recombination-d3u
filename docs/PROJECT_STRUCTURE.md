# Project structure

All paths below are relative to the repository root. See [README](../README.md)
for usage and scientific behavior, and [development plan](DEVELOPMENT_PLAN.md)
for milestone status and future work.

The current S00-S11 pipeline is implemented and owner-approved, with reported
normal-path real-data acceptance. Source layout documentation describes the
current application; archived-result comparison and portable-export acceptance
remain separate from that scientific-pipeline acceptance.

```text
main.py                         # Simple CLI entry point; kept for IDE use
README.md                       # Application and scientific documentation
recombination/                  # Importable application package
  __main__.py                   # Alternative: python -m recombination
  cli/                          # Console adapter, setup questions and rendering
    config_cli.py
    export_cli.py               # Numeric result selection and compact Export progress
    setup_form.py
    console_ui.py
    chromosome_progress.py      # Compact two-row chromosome batch rendering
    d3u_progress.py             # Fixed-row S04/S05 rendering and phase boundaries
  config/                       # Versioned input.json contract and atomic updates
    run_config.py
  core/                         # Execution and shared filesystem helpers
    project_paths.py            # Stable project root, independent of cwd
    path_utils.py
    pipeline_runner.py
    pipeline_stages.py
    final_results.py            # S11 index, English guide, provenance and common publication
    run_export.py               # Portable selected-result 7z archives, staging and recovery
    deliverable_validation.py   # Registered-output selection, schemas and integrity
    result_progress.py          # Grouped S11 validation and report activity
    result_execution.py         # Bounded per-file S11 workers and final integrity guard
    progress_lifecycle.py        # Final activity updates, failure and cancellation
    chromosome_progress.py      # Aggregate reporting around durable checkpoints
    d3u_progress.py             # M4 preflight, progress counters and final verification
    circos_progress.py          # S08 figure/panel progress and integrity lifecycle
    cenp_b_progress.py          # S09 chromosome/base and final integrity progress
    cenp_b_plot_progress.py     # S10 counting, sequential image tasks and integrity
    cenp_b_execution.py         # S09 spawn scheduling and durable result binding
    d3u_execution.py            # Per-stage worker planning and ordered result binding
    worker_pool.py             # Bounded spawn workers and cancellation cleanup
    shared_cache.py              # Workspace objects, bundles and writer locks
    artifact_refs.py             # Controlled local/cache reference resolver
  reference/                    # Genome/reference acquisition and preparation
    reference_sources.py
    genome_inputs.py
    reference_io.py
    reference_preparation.py
    reference_demo.py
    cache_policy.py              # Versioned eligibility and source identities
  analysis/                     # D3U/CENP-B adapters and standalone analysis tools
    d3u_pipeline.py              # S04/S05 legacy-compatible D3U adapters
    d3u_bins.py                  # S06 legacy-statistics binning and checkpoint index
    d3u_statistics.py            # S07 independent tests, annotation, BH and filtering
    poisson_kernels.py           # Preserved Poisson kernels; Empirical/colony code commented
    d3u_circos.py                # S08 independent figure/export/panel checkpoints
    cenp_b_pipeline.py           # S09 CENP-B chromosome checkpoints and table index
    cenp_b_figures.py            # S10 independent histogram/image/export checkpoints
    cenp_b_render.py             # Headless original CENP-B layouts and safe raster decoding
    circos_render.py             # Headless legacy-style rendering using S06 values
    d3u_workers.py               # Isolated chromosome jobs, no nested workers
    cenp_b_analysis.py
    cenp_b_plots.py
  legacy/                       # Preserved pre-pipeline analysis implementation
    driver.py
    colonies.py
    circos_plot.py
    statistics_analysis.py
    utilities.py
tools/                          # Independent maintenance utilities
  column_eliminator.py
tests/                          # Synthetic regression and layout checks
docs/                           # Architecture, development plan and design notes
workspace/                      # Ignored run data; existing locations retained
  cache/                        # Shared default-reference objects and manifests
  <run-id>/
    input.json
    input/
    output/
input/                          # Ignored historical datasets, retained in place
output/                         # Ignored historical outputs, retained in place
```

Package directories contain small `__init__.py` files and do not eagerly load
scientific dependencies. Python bytecode, local environments, IDE settings,
workspace data and historical data are ignored by Git.

## Responsibilities and imports

- `cli` owns user interaction and display. Core/reference/scientific functions
  do not need a console to be imported.
- `config` owns the persisted input contract. Execution status remains in the
  run's output folder, separate from `input.json`.
- `core` owns stage traversal, receipts, locks, relative-path handling and the
  stable repository root.
- `reference` owns S01-S03 and their input discovery, provider metadata, streaming
  I/O, content checks and small demonstration inputs.
- `analysis` contains integrated D3U and S09 CENP-B adapters and the standalone CENP-B
  scanner and plotter. S09/S10 are integrated; S11 validates and indexes final
  deliverables without changing scientific calculations.
- `legacy` preserves the old colony-dependent extraction, statistics and Circos
  workflow, including the former driver. This is organization only; colony
  algorithms, saved results and branch strategy are preserved.
- `tools` contains utilities that can run independently from a pipeline run.
- `tests` holds synthetic tests; fixtures use temporary folders and local HTTP.

Use full package imports, for example:

```python
from recombination.config.run_config import load_config
from recombination.core.pipeline_runner import Runner
from recombination.legacy.colonies import process
```

Do not add module folders to `sys.path` or rely on the current working
directory to locate data. `recombination/core/project_paths.py` anchors the
deployment workspace and historical defaults to the project root. User input
paths remain confined to the selected run as before. No existing data/run
folder or persisted artifact path is changed by this source reorganization.

## Execution after reorganization

Run application commands from the repository root:

```bash
python main.py init --demo
python main.py run <run-id>
python -m recombination validate <run-id>
```

In an IDE, continue selecting root `main.py` with the same arguments. For a
standalone analysis, use the module mode shown below, with the project root
as the working directory. Running a nested package source file directly is
not the supported command.

```bash
python -m recombination.analysis.cenp_b_analysis --help
python -m recombination.analysis.cenp_b_plots --help
python -m tools.column_eliminator --help
python -m unittest discover -s tests -t . -v
python -m unittest tests.test_reference_preparation -v
```

Old root-level module imports and analysis/tool filenames are replaced by the
package names above. No compatibility copies of moved files remain at the
root. `main.legacy_main()` remains a compatibility export of
`recombination.legacy.driver.legacy_main()`; it is not selected by the public
CLI and imports scientific dependencies only when explicitly called.

Run reuse depends on method/settings/input/output identity rather than Python
source-directory names. Stage method versions and artifact formats are not
changed by this reorganization. Existing valid run receipts remain reusable.

Shared caching was added subsequently; see [SHARED_CACHE.md](SHARED_CACHE.md).
S01-S03 may now reference immutable cache bundles instead of generating private
copies. Schema 4 supports those references and still reads local schema 3 runs.
The cache resolver is separate from the run-local path resolver. Existing data
are not moved by the cache implementation; cache cleanup/portable export remain
separate work. `tests/test_shared_cache.py` covers cross-run/cache acceptance.
