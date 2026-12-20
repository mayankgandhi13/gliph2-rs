# gliph2rs 0.99.0

* Initial Bioconductor submission.
* `gliph2()` computes GLIPH2 convergence groups (local motif and global
  Hamming-1 groups) for TCR CDR3-beta repertoires, with group membership
  matching 'turboGliph' exactly.
* The engine is a bundled, vendored Rust core that runs in parallel and scales
  to pooled cohorts of 100 million sequences, with no network access needed to
  build.
* Optional donor-condition association testing (for example by cytomegalovirus
  serostatus) and HLA-restriction scoring.
