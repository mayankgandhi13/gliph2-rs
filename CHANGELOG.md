# Changelog

All notable changes to this project are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project aims
to follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

Nothing has been released yet; this section lists what is on `main` and will
make up the first tagged release.

### Added

- GLIPH2's four simulation cluster scores — network size, CDR3 length, V gene
  and clonal expansion — plus their product (`total.score`), opt-in via
  `--scores`. Every resample is drawn from a per-group RNG seeded from `--seed`
  (default 42, depth `--sim-depth`), so the full five-score vector is
  byte-identical between runs and across thread counts, unlike turboGliph and
  immGLIPH. `--gliph-version 1` switches to GLIPH1's comparison and total.
- Network export for visualization via `--graph`: writes `PREFIX_graph.graphml`
  (yEd, Gephi, Cytoscape) and `PREFIX_graph.cyjs` (Cytoscape.js), a bipartite
  group-to-CDR3 graph whose group nodes carry tag, type, cluster size, Fisher
  score, q-value and the cluster scores as node data.
- A measured three-way runtime benchmark harness (gliph2-rs vs. turboGliph vs.
  immGLIPH) under `hpc/`, to replace the modeled runtime figure with cluster
  measurements.
- Release automation: pushing a `vX.Y.Z` tag publishes the crate to crates.io
  (`release-crate.yml`) and the wheels to PyPI via Trusted Publishing
  (`wheels.yml`). See `RELEASING.md`.
- `keywords` and `categories` in `Cargo.toml` for crates.io discoverability.

### Notes

- The four simulation scores are not yet numerically cross-validated against
  turboGliph's run-averaged values; the V-gene null uses the sample's own
  V-gene usage because the GLIPH2 reference is CDR3-only.
