#!/bin/bash
#SBATCH --job-name=gliph2rs-bench3
#SBATCH --partition=short
#SBATCH --nodes=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=24:00:00
#SBATCH --output=hpc/out/%x-%j.log

# Measured three-way runtime benchmark: `gliph2-rs gliph2` (plain and with the
# simulation scores), turboGliph::gliph2 and immGLIPH::runGLIPH, on identical
# subsets of the HIP / Emerson 2017 cohort against the GLIPH2 v2.0 CD4+CD8
# reference. Produces the real numbers behind docs/runtime_vs_immgliph.png,
# which is otherwise a model. Requires setup_data.sbatch (which now also
# installs immGLIPH) and prep_hip.sh. Submit from the repo root:
#   sbatch hpc/benchmark_three_way.sbatch                 # sizes 2000 10000 50000 100000
#   SIZES="2000 10000" SIM_DEPTH=1000 sbatch hpc/benchmark_three_way.sbatch
# Results: hpc/out/bench3-<jobid>.jsonl  ->  Rscript-free plot:
#   python3 hpc/plot_benchmark.py hpc/out/bench3-<jobid>.jsonl docs/runtime_vs_immgliph.png

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-.}"
# shellcheck source=hpc/rust_env.sh
. hpc/rust_env.sh
export PATH="/scratch/$USER/envs/gliph-r/bin:$PATH"
cargo build --release --locked
BIN="$CARGO_TARGET_DIR/release/gliph2-rs"

DATA=/scratch/$USER/gliph2-rs-data
REF="$DATA/reference/human_v2.0_CD48.tsv"
WORK=/scratch/$USER/gliph2-rs-work/$SLURM_JOB_ID
RESULTS="hpc/out/bench3-${SLURM_JOB_ID}.jsonl"
mkdir -p "$WORK" hpc/out
CPUS=${SLURM_CPUS_PER_TASK:-32}
PARAMS=${PARAMS:-paper}
SIM_DEPTH=${SIM_DEPTH:-1000}

# Identical input for every tool: unique CDR3s (first TRBV seen) from the first
# 40 subjects, shuffled with a fixed seed. Same recipe as validate.sbatch.
POOL="$WORK/pool_unique.tsv"
python3 - "$DATA/hip_pooled.tsv" "$POOL" <<'EOF'
import random, sys
seen, rows, subjects = set(), [], []
with open(sys.argv[1]) as f:
    next(f)
    for line in f:
        cdr3, v, _, _, subj, _ = line.rstrip("\n").split("\t")
        if not subjects or subjects[-1] != subj:
            subjects.append(subj)
            if len(subjects) > 40:
                break
        if cdr3 not in seen:
            seen.add(cdr3)
            rows.append((cdr3, v))
random.Random(20260930).shuffle(rows)
with open(sys.argv[2], "w") as out:
    out.write("CDR3b\tTRBV\n")
    out.writelines(f"{c}\t{v}\n" for c, v in rows)
print(f"pool: {len(rows)} unique CDR3s from {min(len(subjects), 40)} subjects", file=sys.stderr)
EOF

flag=""; [ "$PARAMS" = paper ] && flag="--paper-params"

for n in ${SIZES:-2000 10000 50000 100000}; do
  IN="$WORK/in_$n.tsv"
  head -n $((n + 1)) "$POOL" > "$IN"

  # gliph2-rs, clustering only (no cluster scores).
  rs=$("$BIN" gliph2 --input "$IN" --reference "$REF" --out "$WORK/rs_${n}" --threads "$CPUS" $flag)
  echo "{\"tool\":\"gliph2-rs\",\"scores\":false,\"params\":\"$PARAMS\",\"n\":$n,\"run\":$rs}" | tee -a "$RESULTS"

  # gliph2-rs, with the four seeded simulation scores (fair vs. the R tools,
  # which always score). Same sim depth as the others.
  rss=$("$BIN" gliph2 --input "$IN" --reference "$REF" --out "$WORK/rss_${n}" --threads "$CPUS" $flag \
        --scores --seed 42 --sim-depth "$SIM_DEPTH")
  echo "{\"tool\":\"gliph2-rs+scores\",\"scores\":true,\"params\":\"$PARAMS\",\"n\":$n,\"run\":$rss}" | tee -a "$RESULTS"

  # turboGliph.
  tg=$(timeout "${TG_TIMEOUT:-20h}" Rscript hpc/run_turbogliph.R "$IN" "$REF" "$WORK/tg_${n}.tsv" "$CPUS" "$PARAMS" \
       | while IFS= read -r l; do echo "[$(date +%T)] turboGliph: $l" >&2; echo "$l"; done | tail -1) \
       || tg='{"error":"turboGliph failed or timed out"}'
  echo "{\"tool\":\"turboGliph\",\"params\":\"$PARAMS\",\"n\":$n,\"run\":$tg}" | tee -a "$RESULTS"

  # immGLIPH.
  ig=$(timeout "${IG_TIMEOUT:-20h}" Rscript hpc/run_immgliph.R "$IN" "$REF" "$WORK/ig_${n}.tsv" "$CPUS" "$PARAMS" "$SIM_DEPTH" \
       | while IFS= read -r l; do echo "[$(date +%T)] immGLIPH: $l" >&2; echo "$l"; done | tail -1) \
       || ig='{"error":"immGLIPH failed or timed out"}'
  echo "{\"tool\":\"immGLIPH\",\"params\":\"$PARAMS\",\"n\":$n,\"run\":$ig}" | tee -a "$RESULTS"
done

echo "wrote $RESULTS" >&2
