# Runs immGLIPH::runGLIPH (method = "gliph2") and writes its convergence groups
# in the same layout as `gliph2-rs gliph2` (type, tag, cluster_size, members),
# plus a one-line JSON timing summary. Companion to run_turbogliph.R, for the
# three-way benchmark (benchmark_three_way.sbatch).
#
# Usage: Rscript hpc/run_immgliph.R INPUT.tsv REFERENCE.tsv OUT.tsv N_CORES PARAMS SIM_DEPTH
#   PARAMS    = "default" (immGLIPH gliph2 preset) or "paper" (GLIPH2 parameter
#               files: length >= 8, all substitutions allowed)
#   SIM_DEPTH = resampling depth for the cluster scores (default 1000)

suppressPackageStartupMessages(library(immGLIPH))
# immGLIPH parallelises with BiocParallel; keep stringdist / OpenMP single-
# threaded in each worker so the node is not oversubscribed.
options(sd_num_thread = 1)
Sys.setenv(OMP_NUM_THREADS = "1")

args <- commandArgs(trailingOnly = TRUE)
input <- read.delim(args[1], colClasses = "character")
reference <- read.delim(args[2], colClasses = "character")[, c("CDR3b", "TRBV")]
n_cores <- as.integer(args[4])
sim_depth <- if (length(args) >= 6) as.integer(args[6]) else 1000L

# Match the GLIPH2 paper parameters where runGLIPH exposes them; otherwise fall
# back to the gliph2 preset. immGLIPH's thresholds are passed when accepted.
paper <- identical(args[5], "paper")
common <- list(
  cdr3_sequences = input[, c("CDR3b", "TRBV")],
  method = "gliph2",
  refdb_beta = reference,
  sim_depth = sim_depth,
  n_cores = n_cores,
  all_aa_interchangeable = paper
)
if (paper) {
  common$min_seq_length <- 8
}

t0 <- Sys.time()
res <- do.call(runGLIPH, common)
elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

cp <- res$cluster_properties
# Column names vary a little between versions; find them defensively.
col <- function(df, candidates, default = NA) {
  hit <- intersect(candidates, colnames(df))
  if (length(hit)) df[[hit[1]]] else rep(default, nrow(df))
}
members <- col(cp, c("members", "Members"))
sorted_members <- vapply(strsplit(as.character(members), " "),
                         function(m) paste(sort(unique(m)), collapse = " "), "")
out <- data.frame(
  type = col(cp, c("type", "Type"), "NA"),
  tag = col(cp, c("tag", "Tag", "cluster_tag")),
  cluster_size = col(cp, c("cluster_size", "Size"), NA),
  members = sorted_members
)
write.table(out, args[3], sep = "\t", quote = FALSE, row.names = FALSE)

cat(sprintf('{"tool":"immGLIPH","params":"%s","sim_depth":%d,"input":%d,"groups":%d,"t_total":%.2f}\n',
            args[5], sim_depth, nrow(input), nrow(out), elapsed))
