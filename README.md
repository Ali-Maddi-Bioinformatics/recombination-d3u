# Genome-wide D3U Density and Peak Analysis

This repository provides a configurable local Python command-line workflow for mapping dinucleotide
three-repeat units (D3Us), constructing chromosome-wide density profiles,
identifying highest-density peaks (HDPs), assessing local enrichment and mapping
candidate CENP-B boxes in the human reference genome.

The current manuscript analyzes T2T-CHM13v2.0/hs1. The software detects sequence
patterns and repeat enrichment; the proposed role of minimal repeats in unequal
recombination and centromeric sequence propagation is a biological interpretation
of in silico findings. These analyses do not directly observe crossover events,
experimentally establish a recombination mechanism or demonstrate protein binding.

## Installation

Run commands from the repository root in a Python environment with the project
dependencies installed. Pinned package versions are provided in
[requirements.txt](requirements.txt).

```bash
python -m venv .venv
```

Activate `.venv` using the command appropriate for your operating system, then:

```bash
python -m pip install -r requirements.txt
```

Record the Python version, package versions and platform for reproducibility.
An exact Python version is not declared by the project. Portable export also
requires the separate 7-Zip command-line tool.

## Quick start

Each `init` command creates a separate run and prints a unique Run ID. Replace
the placeholder in subsequent commands with that ID; omit the angle brackets.
`init` saves configuration, while `run` executes the requested pipeline.

### Tiny offline demo

```bash
python main.py init --demo
python main.py run <demo-run-id>
```

The demo uses tiny synthetic chr1, chr2 and chrM sequences with local annotations
and requires no genome download. It exercises the pipeline through S11. Empty
tables and zero-site plots are valid; CENP-B overview panels requiring all 24
nuclear chromosomes are skipped. These outputs are not biological findings.

### Full hs1 analysis

```bash
python main.py init
python main.py run <hs1-run-id>
```

The default configuration selects Homo sapiens / hs1, UCSC genome and annotation
sources, all 25 human chromosomes, all 12 D3U patterns, 1-Mb bins, D3U tables,
Poisson statistics, Circos figures and CENP-B analysis. D3U density, HDP and Circos
analyses exclude chrM and use the 24 nuclear chromosomes. Figure defaults are
PNG and JPG at 600 DPI.

The first full run downloads and prepares the reference and can require
substantial time, disk space and memory. Valid existing cache assets are reused.
The default global worker ceiling is the available logical CPU count minus one,
with a minimum of one; there is no automatic RAM cap. Limit concurrency when
needed:

```bash
python main.py run <hs1-run-id> --workers 2
```

For guided configuration, use `python main.py init --interactive`. To validate
a saved configuration without running analysis, use
`python main.py validate <run-id>`. Local input paths are relative to the run
folder and must remain inside it; custom references require compatible lengths
and cytobands. See [pipeline details](docs/PIPELINE_DETAILS.md) for configuration,
input preparation, worker settings and recovery.

To resume after stopping, repeat the same `run` command with the same Run ID.
Keep the workspace so valid checkpoints and cache artifacts can be reused.

## Scientific method

### D3U definition and extraction

A D2U contains two consecutive copies of a dinucleotide motif, such as `GTGT`.
A D3U contains three copies, such as `GTGTGT`. The twelve exact D3U patterns are
combined into six phase-related pairs:

| Pair | Constituent sequences |
|---|---|
| AC/CA | `ACACAC`, `CACACA` |
| AG/GA | `AGAGAG`, `GAGAGA` |
| AT/TA | `ATATAT`, `TATATA` |
| CG/GC | `CGCGCG`, `GCGCGC` |
| CT/TC | `CTCTCT`, `TCTCTC` |
| GT/TG | `GTGTGT`, `TGTGTG` |

Each pattern is searched independently and case-insensitively. Matches are
non-overlapping within a single pattern scan; matches from different patterns
may overlap. Counts represent the matches returned by this algorithm, including
occurrences within longer repeat structures. The unified pipeline does not
calculate colony membership or produce colony statistics.

### Density profiles and HDPs

Each nuclear chromosome is divided into consecutive non-overlapping 1-Mb bins,
including a shorter final bin when needed. Every D3U is assigned by the integer
midpoint of its recorded interval. Zero-count bins are retained. Density is
`count * 1,000,000 / actual bin length`, expressed as D3Us per Mb.

For each chromosome and motif pair, the bin with the highest density is the HDP.
Ties are resolved by the highest count and then the earliest bin index. HDPs
are selected from unsmoothed profiles. With all six pairs and 24 nuclear
chromosomes, this produces 144 D3U HDPs.

### Local enrichment and multiple testing

The local background contains up to 15 bins on each side of the HDP, excluding
the HDP itself and retaining zero-count bins. Chromosome ends truncate the
background. The local rate is the total background count divided by the total
background length; the expected HDP count is this rate multiplied by the HDP
bin length.

The one-sided Poisson score is `P(X >= observed count)` under that expectation.
Benjamini-Hochberg (BH) correction is applied jointly to all selected D3U HDP
tests: 144 tests in the full manuscript configuration. The significant-peak
table retains `Poisson_Local_Q_Global_BH <= 0.05` by default. Colony tests and
empirical tests are excluded. Both retained Poisson q-value columns coincide
because the current signal type is D3U only.

The HDP is selected as a chromosome maximum before testing. These model-based
local enrichment scores do not establish post-selection inferential validity.
If the expected count is zero and the observed count is positive, the preserved
implementation returns p = 0; very small probabilities can also underflow.
Displayed zeros should not be read as proof of a probability of exactly zero.

### Chromosomal regions

Centromeric intervals are obtained from assembly-compatible UCSC `acen`
cytobands, converting their zero-based half-open coordinates to one-based
inclusive coordinates. The D3U annotation helper uses the span from the minimum
start to the maximum end of the chromosome's `acen` bands. The mutually
exclusive classification order is:

1. Centromeric: the peak bin overlaps the centromeric interval.
2. p-terminal or q-terminal: its edge is within 1 Mb of a chromosome end.
3. p-pericentromeric or q-pericentromeric: its edge is within 2.5 Mb of the
   corresponding centromeric boundary.
4. Internal: none of the preceding conditions applies.

Region labels describe peak location independently of statistical significance.

### CENP-B candidate sites

The scanner searches both strands for overlapping matches to the 17-bp motif
`NTTCGNNNNANNCGGGN`, where N denotes A, C, G or T. The source represents the
same motif as `XTTCGXXXXAXXCGGGX`, with X denoting A/C/G/T. Soft masking is
ignored; ambiguous reference bases do not form matches.

CENP-B histograms use start-coordinate bin assignment and density per actual
bin length. The 24 nuclear chromosomes are used for overview panels; chrM may
have an individual output when selected, without centromeric annotation.
Sequence matches are candidate recognition sites, not experimentally verified
CENP-B binding sites.

### Coordinate conventions

D3U occurrence tables preserve `Start_Locus = match.start() + 1` and
`End_Locus = match.end() + 1`. The stored end is one base beyond a conventional
one-based inclusive endpoint. D3U bin assignment uses
`midpoint = (Start_Locus + End_Locus) // 2`, then
`bin_index = (midpoint - 1) // bin_size`. Current browser links display the exact
six-base interval, ending at `End_Locus - 1`.

CENP-B tables use conventional one-based inclusive coordinates, so
`End_Locus - Start_Locus + 1 == 17`. These coordinate conventions differ and
should be checked before combining occurrence tables with external annotations.
Current Circos figures use the same D3U bin values as the statistical analysis,
including the shortened final bin.

## Results and export

The main run documents are:

```text
workspace/<run-id>/input.json
workspace/<run-id>/output/results.json
workspace/<run-id>/output/README_Results.txt
```

`input.json` records the selected configuration. After successful S11 completion,
`README_Results.txt` explains the run and its outputs, and `results.json` lists
the requested deliverables and their locations. Large scientific files may
reside in the shared cache rather than directly in the run's output folder.

| Output family | Contents |
|---|---|
| D3U occurrences | Individual and paired motif maps and raw count summaries |
| Genomic bins | Complete D3U counts and densities, including zero-count bins |
| Statistics | `Pair_Summary.csv`, `Per_Chromosome_Peak_Statistics.csv`, `Significant_Peaks_Poisson_FDR_<alpha>.csv` and a methods report |
| Circos | Per-pair density figures and a composite panel |
| CENP-B | Candidate-site and chromosome-summary tables, individual figures and available overview panels |

`Pair_Summary.csv` reports mean and median densities over all genomic bins,
including zeros. These are distinct from medians over chromosome-level HDPs
reported in the manuscript. Use the peak-statistics table for HDP summaries.
Fold-enrichment output columns retain the documented +1 pseudocounts, for example
`(observed + 1) / (expected + 1)`.

To collect selected completed-run results into a portable archive:

```bash
python main.py export <run-id>
```

This requires 7-Zip and does not rerun the analysis. It creates a selected-result
archive and checksum under `workspace/<run-id>/archive/<export-id>/`. See
[Export usage and recovery](docs/EXPORT.md) for selection and portability details.

## Reproducibility and interpretation

For the current manuscript, use the T2T-CHM13v2.0/hs1 reference and compatible
UCSC cytobands. The earlier GRCh38.p14 study is background literature, not the
reference for reproducing this manuscript's counts. Preserve the run
configuration, reference provenance, software environment and output manifests.
Custom chromosome, motif, binning or statistical settings can change results.

Synthetic regression tests cover the integrated scientific stages, figures,
caching, recovery and delivery. A comparison with archived real-data results
is a separate validation task; fixture tests alone do not verify every numerical
result in the manuscript. Sequence illustrations, combinatory D2U/D3U
interpretations and the proposed biological mechanism are not automatically
reconstructed or experimentally tested by this pipeline.

Genome sequences, local results and large figures are not distributed with the
tracked source: `workspace/` and historical `input/` and `output/` folders are
ignored by Git. Obtain reference data through the configured sources and study
supplementary data through the corresponding publication's availability statement.

## Documentation and development

- [Pipeline details](docs/PIPELINE_DETAILS.md): configuration, stage contracts,
  checkpoints, workers, console behavior, validation and maintenance commands.
- [Legacy analysis](docs/LEGACY_ANALYSIS.md): historical colony/empirical methods,
  standalone APIs, GRCh38.p14 context and old output schemas.
- [Project structure](docs/PROJECT_STRUCTURE.md): package layout and responsibilities.
- [Shared cache](docs/SHARED_CACHE.md): reuse, integrity and storage behavior.
- [Export](docs/EXPORT.md): portable result archives and recovery.
- [Development plan](docs/DEVELOPMENT_PLAN.md): development milestones and history.

Run the synthetic suite from the repository root when validating code changes:

```bash
python -m unittest discover -s tests -t . -v
```

## Related publications

1. Ohadi M, Tajeddin N, Bayat H, Annear DJ, Maddi AMA, et al. **Minimal repeats are ubiquitous sites of crossover and recombination across the human genome.** *BMC Genomics*. 2025;26:550. [Article](https://doi.org/10.1186/s12864-025-11734-3).
2. Ohadi M, Arabfard M, Khamse S, Alizadeh S, Vafadar S, Bayat H, et al. **Novel crossover and recombination hotspots massively spread across primate genomes.** *Biology Direct*. 2024;19:70. [Article](https://doi.org/10.1186/s13062-024-00508-8).

The 2024 study provides the preceding trinucleotide-repeat framework; the 2025
study investigates D2U/D3U structures. Cite the 2025 article when using this
source, and the 2024 article when discussing the preceding framework. These
publications provide background for the current hs1 manuscript.

## License

Copyright (c) 2026 **Ali Maddi**, original software author.

The original project code and accompanying documentation are licensed under
[Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0)](https://creativecommons.org/licenses/by-nc/4.0/).
Noncommercial use, modification and redistribution are permitted under its terms.
When sharing original or modified material, retain attribution to Ali Maddi,
the supplied copyright, source and license notices, and identify modifications.
Commercial use is not licensed; contact the copyright holder for separate permission.

See [LICENSE](LICENSE) for the full legal text and [NOTICE](NOTICE) for attribution.
Third-party dependencies, reference genomes and externally sourced data retain
their own terms. This is a copyright license and does not grant patent or
trademark rights. Creative Commons [recommends software-specific licenses for code](https://creativecommons.org/faq/#can-i-apply-a-creative-commons-license-to-software);
CC BY-NC 4.0 is used here to express the project's chosen noncommercial terms.
