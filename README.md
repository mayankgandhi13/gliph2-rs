# gliph2-rs

[![ci](https://github.com/mayankgandhi13/gliph2-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/mayankgandhi13/gliph2-rs/actions/workflows/ci.yml)

> **Status: released.** `gliph2-rs` 0.1.0 is on [crates.io](https://crates.io/crates/gliph2-rs) (`cargo install gliph2-rs`), and the `gliph2rs` Python package is on [PyPI](https://pypi.org/project/gliph2rs/). The engine reproduces turboGliph's GLIPH2 convergence groups exactly on real data (see [Validation](#validation)), scales to a pooled 151M-row cohort, and is usable from the command line, [R](bindings/r/) and [Python](bindings/python/). The R package (`gliph2rs`, via `extendr`) passes `R CMD check --as-cran` and installs from GitHub; it has not been submitted to Bioconductor yet. All five of GLIPH2's cluster scores are available; the four simulation-based ones (opt-in via `--scores`) are computed from a seeded per-group RNG, so unlike turboGliph and immGLIPH they are reproducible between runs and across thread counts — see [HLA restriction](#hla-restriction).

A fast, deterministic Rust reimplementation of the GLIPH2 core engine for clustering T-cell receptors (TCRs) by predicted shared antigen specificity, with bindings for R and Python.

## Why

GLIPH2 groups TCR CDR3 sequences that likely recognize the same antigen. The original is a single-threaded binary with two practical problems:

- **Speed:** pairwise comparisons scale as O(n²), so large repertoires (100K+ sequences) can take days.
- **Reproducibility:** motif enrichment results have been reported to vary between runs.

Faster alternatives such as clusTCR and GIANA exist in Python, but there is no Rust implementation yet.

**Goal:** reproducible, GLIPH2-equivalent clusters with a large speedup at scale.

## How GLIPH2 works

1. **Input:** CDR3β amino-acid sequences, with V/J genes and donor/HLA metadata
2. **Local similarity:** extract 2–4 aa motifs from the CDR3 interior and group sequences sharing motifs that are enriched vs. a reference repertoire
3. **Global similarity:** group same-length CDR3s whose interiors differ by at most one amino acid
4. **Motif enrichment:** Fisher's exact test, input vs. reference
5. **Cluster assembly:** merge sequences connected by local or global edges
6. **HLA scoring:** test clusters for shared HLA alleles among donors

## What moves to Rust

| Step | Rust approach |
|---|---|
| Local clustering | Bucket sequences by length, then compare pairs within each bucket in parallel (`rayon`) |
| Motif extraction | Parallel k-mer extraction per sequence |
| Enrichment testing | Reference k-mer frequency table built **once**, then deterministic Fisher's exact tests per motif |
| Cluster assembly | Union-find with a fixed edge order, giving **reproducible** clusters |

**Stays in R/Python:** input parsing and QC, V/J annotation, HLA enrichment statistics, and interactive visualization (the core exports GraphML / Cytoscape JSON for the viewer of your choice).

## Design

- **CDR3 sequences:** `Vec<u8>` amino-acid bytes, grouped in a `HashMap<usize, Vec<SequenceId>>` keyed by length. Length bucketing alone removes most of the pairwise work.
- **Reference k-mer table:** `HashMap<Kmer, u32>`, built once and reused
- **Cluster assembly:** union-find (parent array with path compression), single-threaded, which is fast and deterministic

### Planned crate structure

```
gliph2-rs/
├── Cargo.toml
├── src/
│   ├── lib.rs               # public API
│   ├── local_cluster.rs     # length-bucketed Hamming clustering
│   ├── motif.rs             # k-mer extraction + reference table
│   ├── enrichment.rs        # deterministic Fisher's exact test
│   ├── cluster_assembly.rs  # union-find merge
│   ├── convergence.rs       # GLIPH2 convergence groups (turboGliph-compatible)
│   ├── io.rs                # parallel CDR3 input parsing
│   ├── synthetic.rs         # deterministic synthetic repertoires
│   └── main.rs              # `gliph2-rs` CLI
├── hpc/                     # Slurm jobs, data setup, validation vs. turboGliph
├── bindings/
│   ├── r/                   # extendr wrapper (the `gliph2rs` R package)
│   └── python/              # PyO3 wrapper (the `gliph2rs` Python package)
└── benches/
    └── vs_gliph2.rs
```

### R binding

[`bindings/r`](bindings/r/) is an R package (`gliph2rs`, via `extendr`) that slots into existing GLIPH2 / turboGliph workflows:

```r
remotes::install_github("mayankgandhi13/gliph2-rs", subdir = "bindings/r")

res <- gliph2rs::gliph2(my_tcrs, refdb_beta = ref_CD48)
head(res$cluster_properties)
```

It returns the same groups as `turboGliph::gliph2()`, with `cluster_properties`, `selected_motifs` and `cluster_list` elements, plus the donor-association and HLA columns. Running both packages in one R session on Explorer, every group matched on 2,000–50,000 CDR3 subsets under both parameter sets — 6,295 of 6,295, none found by only one package — at 6–11× the speed ([`hpc/validate_r_binding.sbatch`](hpc/validate_r_binding.sbatch), [results](hpc/results/rbinding-11119035.jsonl)). The R path is slower than the CLI (about 3.5 s vs 1 s) because the 1.19M-sequence reference crosses from R into Rust on every call.

See [its README](bindings/r/README.md).

### Python binding

[`bindings/python`](bindings/python/) is a Python package (`gliph2rs`, via `PyO3`), built for the pandas-centric tooling around clusTCR and GIANA:

```bash
pip install gliph2rs
```

(Or from a local checkout: `pip install ./bindings/python`.)

```python
import gliph2rs, pandas as pd

res = gliph2rs.gliph2(cdr3, reference)
pd.DataFrame(res["groups"])
```

Columns and options mirror the R package, including `case`/`control` association and `hla=` restriction scoring. It reproduces the CLI exactly (457 of 457 groups on 4,000 synthetic CDR3s, identical Fisher scores). See [its README](bindings/python/README.md).

## Usage

Install the CLI from crates.io with `cargo install gliph2-rs`, or add the core
library to a Rust project with `cargo add gliph2-rs`. To build from a checkout
instead:

```bash
cargo build --release

# GLIPH2 convergence groups, matching turboGliph::gliph2()
./target/release/gliph2-rs gliph2 --input tcrs.tsv --reference ref_CD48_v2.0.tsv --paper-params --out results
# -> results_groups.tsv (type, tag, sizes, fisher.score, members) and a JSON timing line

# Merged clusters (connected components of Hamming-1 and motif edges)
./target/release/gliph2-rs cluster --input tcrs.tsv --reference ref_CD48_v2.0.tsv --fdr --out results
# -> results_clusters.tsv, results_motifs.tsv
```

Input is a GLIPH2-style TSV (`CDR3b  TRBV  TRBJ  CDR3a  subject:condition  count`), a table with VDJtools or AIRR column names, or one CDR3 per line. `--paper-params` uses the values from GLIPH2's distributed parameter files (motif p ≤ 0.001, fold ≥ 10, CDR3 length ≥ 8, all substitutions allowed); without it, turboGliph's code defaults apply. `--gapped` / `--discontinuous` add motifs with one wildcard position, `--fdr` thresholds Benjamini–Hochberg q-values instead of raw p-values, `--hla donors.tsv` scores each group for HLA restriction, `--scores` adds GLIPH2's four simulation cluster scores and their product (seeded via `--seed`, resample count via `--sim-depth`), and `--graph` also writes the groups as a network — `PREFIX_graph.graphml` (yEd, Gephi, Cytoscape) and `PREFIX_graph.cyjs` (Cytoscape.js) — a bipartite group-to-CDR3 graph whose group nodes carry the tag, type, size, Fisher score, q-value and cluster scores for mapping onto node colour and size.

GLIPH2 reports every global group without a significance filter, which on a pooled cohort means tens of millions of groups. The `gliph2` command adds a q-value (`fdr.q`, Benjamini–Hochberg within each group type) and a donor count (`n_subjects`) to every group, and three opt-in filters: `--max-global-p P`, `--max-global-q Q` and `--min-subjects N` (groups spanning at least N donors). All are off by default, so the output still matches turboGliph.

The global-group p-value compares the sample against the reference, so it only has power when the sample is smaller than the reference (a single donor, say). On the pooled Emerson cohort, 73.6M CDR3s against a 1.19M reference, no global group can reach significance and `--max-global-q 0.05` keeps none; `--min-subjects 3` keeps 43.6M of 72.0M. Cohort-scale filtering needs a test against donor labels instead (see Roadmap).

**Local clustering without O(n²):** within each length bucket, each position is masked in turn and the bucket is sorted by the masked sequence. Two distinct sequences differ at exactly one position iff they collide under exactly one mask, so every Hamming-1 pair is found exactly once in O(n·L·log n).

> Naming: the `gliph2` command follows the GLIPH2 paper (*local* = motif groups, *global* = Hamming groups). The older `cluster` command calls Hamming edges *local*.

### Running on an HPC cluster (Slurm)

```bash
sbatch hpc/bench_scaling.sbatch    # synthetic size + thread scaling, reproducibility hashes
sbatch hpc/setup_data.sbatch       # download Emerson 2017 cohort + GLIPH2 references, install turboGliph + immGLIPH
hpc/prep_hip.sh DATA_DIR           # pool the 786 repertoires into one GLIPH2-format table
sbatch hpc/validate.sbatch         # gliph2-rs vs. turboGliph on 2K–100K subsets
sbatch hpc/benchmark_three_way.sbatch  # measured runtime: gliph2-rs (±scores) vs. turboGliph vs. immGLIPH
sbatch hpc/run_full_cohort.sbatch  # gliph2-rs on the full 151M-row cohort
```

`benchmark_three_way.sbatch` writes `hpc/out/bench3-<jobid>.jsonl`; turn it into
the measured runtime chart with `python3 hpc/plot_benchmark.py
hpc/out/bench3-<jobid>.jsonl docs/runtime_vs_immgliph.png`, which replaces the
modeled figure below.

## Validation

The original GLIPH2 binary was unavailable (its download server is offline), so the reference implementation is [turboGliph](https://github.com/HetzDra/turboGliph)'s `gliph2()`. Both tools ran on identical subsets of the Emerson et al. 2017 cohort (786 TCRβ repertoires), against the GLIPH2 v2.0 CD4+CD8 reference (1.19M CDR3s), on 32 cores of Northeastern's Explorer cluster. Every convergence group was matched by tag and compared member by member.

| Input CDR3s | Groups identical (paper settings) | Groups identical (turboGliph defaults) | gliph2-rs | turboGliph |
|---|---|---|---|---|
| 2,000 | 17 / 17 | 13 / 13 | 0.99 s | 18.3 s |
| 10,000 | 210 / 210 | 109 / 109 | 0.78 s | 23.8 s |
| 50,000 | 4,226 / 4,226 | 1,720 / 1,720 | 0.99 s | 46.3 s |
| 100,000 | 14,869 / 14,869 | 6,164 / 6,164 | 1.03 s | 89.7 s |

Times are for the paper settings; gliph2-rs times include reading the input and reference, turboGliph times cover only its `gliph2()` call. Raw results: [`hpc/results/`](hpc/results/).

**Full cohort:** all 151,020,646 rows (74.2M unique CDR3s) in 4.4 minutes on 64 cores, with about 25 GB peak memory per `/usr/bin/time` (71 GB per Slurm accounting): 190 enriched motifs, 194 local groups and 72.0M global groups.

**Reproducibility:** repeated runs produce byte-identical output at any thread count.

### CMV association on the full cohort

`gliph2 --case CMV+ --control CMV-` tests every convergence group for enrichment in CMV-seropositive donors (one-sided Fisher at the donor level, Benjamini–Hochberg over groups seen in at least 10 labelled donors). On the pooled Emerson cohort (340 CMV+, 421 CMV− donors; [`hpc/cmv_association.sbatch`](hpc/cmv_association.sbatch)):

- 12.1M groups tested, **57 CMV-associated at q ≤ 0.05**, forming 18 independent CDR3 families. With CMV labels shuffled among donors, **0** groups pass.
- The strongest families are carried almost only by CMV+ donors, e.g. `SIGPLEHNE` in 42 CMV+ and 0 CMV− donors (p = 4.5×10⁻¹⁶).
- **7 of 18 families are HLA-restricted** (q ≤ 0.05, 626 HLA-typed donors). The one family VDJdb links to a CMV epitope, `SLIGVSSYNE` (pp65 TPRVTGGGAM, presented by HLA-B*07:02), is carried by HLA-B*07 donors 83% of the time against 21% overall (q = 9×10⁻¹³). Others are restricted by HLA-A*01, A*24 and B*08, alleles that present well-known CMV epitopes.
- VDJdb alone cannot confirm specificity: associated groups are equally enriched for CMV and other-virus entries (22.5× vs 22.6×, size-matched), and VDJdb covers few CMV epitopes.

Results: [`hpc/results/cmv-10881270_*`](hpc/results/).

### HLA restriction

`--hla donors.tsv` scores every group for HLA restriction: each allele among a group's typed carriers gets a one-sided hypergeometric test against the typed cohort, and the best allele is reported with a q-value (Bonferroni over the alleles tried in the group, then Benjamini–Hochberg across groups). Antigen-specific public TCRs are usually restricted by one allele, so this separates real specificity groups from CDR3s that are merely easy to generate.

Of GLIPH2's five cluster scores this is the only one computed without simulation. The other four (network size, CDR3 length, V gene, clonal expansion) compare a cluster against repeated random draws; turboGliph and immGLIPH never seed that RNG, so their values differ between runs. `gliph2-rs` computes the same four, opt-in via `--scores`, from a per-group RNG seeded from `--seed`, so the full five-score vector is byte-identical between runs and across thread counts — the only GLIPH2 implementation for which this holds. (Network size is a deterministic table lookup; the V-gene null uses the sample's own V-gene usage, since the GLIPH2 reference is CDR3-only.) Numeric agreement with turboGliph's run-averaged scores is on the roadmap.

On the full cohort (626 HLA-typed donors) the engine scores 58.0M groups in the same 4.7-minute run, of which 2,923 are restricted at q ≤ 0.05. The scores are unchanged when the CMV labels are permuted, as they must be — HLA scoring never reads those labels.

Of the 57 CMV-associated groups, 19 are also HLA-restricted. The strongest, the `SIGPLEHNE` family, is carried by 42 CMV+ and 0 CMV− donors and every typed carrier is HLA-A\*01 (q = 7×10⁻¹⁵). This agrees with [`hpc/family_hla.py`](hpc/family_hla.py), an independent implementation that reaches the same allele from merged families (44 of 46 carriers, 0.957) rather than single groups.

Not yet cross-validated numerically: the four simulation scores against turboGliph's run-averaged values (turboGliph's are unseeded, so the comparison is against its mean over many runs rather than a single run).

## Comparison to other GLIPH packages

Several implementations of the GLIPH / GLIPH2 method exist. The original GLIPH
(Glanville et al. 2017) is a Perl script; the original GLIPH2 (Huang et al. 2020)
is a closed binary whose download server is offline and is reachable only through
its web tool. The two maintained open reimplementations are both **pure R**:
[turboGliph](https://github.com/HetzDra/turboGliph) (Hetzel et al.) and
[immGLIPH](https://github.com/BorchLab/immGLIPH) (Borcherding, a Bioconductor
package that integrates with the scRepertoire single-cell ecosystem).

`gliph2-rs` is the only implementation with a compiled (Rust) core, and the only
one that exposes a single engine through a CLI, R (extendr) and Python (PyO3)
that are tested to return identical groups.

| | turboGliph | immGLIPH | **gliph2-rs** |
|---|---|---|---|
| Core | Pure R | Pure R | **Rust** core + R/Python bindings |
| Methods | GLIPH1, GLIPH2, combined | GLIPH1, GLIPH2, custom | GLIPH2 convergence groups |
| Cluster scores | all 5 (simulation-based) | all 5 (simulation-based, `sim_depth`) | 1 (HLA; deterministic) — the 4 simulation scores are omitted because they are not reproducible |
| Reproducibility | RNG unseeded → scores vary | RNG-based scores vary | **byte-identical at any thread count** |
| Validation | — | ARI vs. *published* vectors (0.985 / 0.863) | **exact, group-for-group vs. turboGliph** |
| Single-cell integration | no | **scRepertoire / Seurat / SCE** | no |
| Network visualization | **visNetwork** (in-R, interactive) | **visNetwork** (in-R, interactive) | GraphML + Cytoscape JSON export (`--graph`) |
| Max demonstrated scale | study-scale | study-scale | **151M rows / 74M unique CDR3** |

immGLIPH and turboGliph are the stronger choice when you want GLIPH1 as well as
GLIPH2, the complete five-score vector, interactive in-R network plots, or a
drop-in single-cell workflow. `gliph2-rs` is the stronger choice when you need
exact reproducibility and cohort-scale throughput; for visualization it exports
standard GraphML and Cytoscape JSON (`--graph`) that any network viewer opens,
rather than rendering plots inside R.

### Runtime vs. input size

`gliph2-rs` is nearly flat at a ~1 s floor from 2K to 100K CDR3s (dominated by
loading the 1.19M-sequence reference, not by clustering) and climbs
near-linearly to the full 151M-row cohort in 4.4 minutes on 64 cores. The pure-R
tools grow across the whole range — parsing, pairwise comparison and, for the
cluster scores, a per-cluster simulation loop (`sim_depth`, default 500) all
scale with input size — and an in-memory R pipeline runs into a memory ceiling
well before cohort scale.

![Runtime vs. input size](docs/runtime_vs_immgliph.png)

> **Illustrative model, not yet a measured benchmark of immGLIPH.** `gliph2-rs`
> points are measured (hollow markers are interpolated between measured points);
> immGLIPH publishes no timings, so its curve is modeled from turboGliph's
> measured pure-R scaling (the shared GLIPH2 reference implementation) and is
> drawn only where an in-memory R pipeline is feasible. A real three-way
> benchmark harness ([`hpc/benchmark_three_way.sbatch`](hpc/benchmark_three_way.sbatch)
> + [`hpc/plot_benchmark.py`](hpc/plot_benchmark.py)) replaces this figure with
> measured numbers once run on the cluster. Part of the gap is scope:
> the benchmark runs `gliph2-rs` without the four simulation cluster scores (they
> are opt-in via `--scores`), whereas turboGliph always computes them. Plot
> source: [`docs/runtime_vs_immgliph.py`](docs/runtime_vs_immgliph.py).

## Roadmap

- [x] Input parsing + length bucketing
- [x] Local similarity clustering
- [x] Union-find cluster assembly
- [x] Motif extraction + reference frequency table
- [x] Deterministic enrichment testing
- [x] Synthetic scaling benchmark (Slurm, `hpc/bench_scaling.sbatch`)
- [x] Parallel, column-wise input parsing for 10⁸-row cohorts
- [x] Gapped motifs and optional FDR control
- [x] GLIPH2 convergence groups, validated against turboGliph on real data
- [x] Full-cohort run (Emerson 2017, 151M rows)
- [x] Per-group q-values, donor counts and opt-in global-group filters
- [x] Donor-label association (CMV+ vs CMV−), with permutation, VDJdb and HLA checks
- [x] HLA restriction scoring (deterministic)
- [x] The four simulation cluster scores (network size, CDR3 length, V gene, clonal expansion), seeded so the full five-score vector is reproducible across runs and thread counts (`--scores`)
- [ ] Numeric cross-validation of the four simulation scores against turboGliph's run-averaged values
- [x] Measured three-way runtime benchmark harness (gliph2-rs vs. turboGliph vs. immGLIPH), replacing the modeled figure once run on the cluster
- [x] Network export for visualization: GraphML and Cytoscape JSON, with group scores as node data (`--graph`)
- [x] R binding (extendr), matching turboGliph group for group
- [x] Python binding (PyO3), matching the CLI group for group
- [x] Continuous integration: tests, clippy and formatting on Linux, macOS and Windows;
      `R CMD check --as-cran` on four R configurations; Python 3.9 and 3.13; a check that
      the CLI, R and Python interfaces return identical groups; and a PyPI wheel matrix
- [ ] Write-up of results

## Acknowledgements

Based on the GLIPH2 method:

> Huang H, Wang C, Rubelt F, Scriba TJ, Davis MM (2020). *Analyzing the Mycobacterium tuberculosis immune response by T-cell receptor clustering with GLIPH2 and genome-wide antigen screening.* Nature Biotechnology.

This is an independent reimplementation and is not affiliated with the original authors.

## Author

**Mayank Gandhi**, MS Bioinformatics, Northeastern University
[LinkedIn](https://www.linkedin.com/in/mayankgandhi0713) · [GitHub](https://github.com/mayankgandhi13)
