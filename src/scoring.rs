//! Simulation-based GLIPH2 cluster scores, made reproducible.
//!
//! GLIPH2 rates each convergence group on up to five properties. One, HLA
//! restriction, is computed analytically and lives in [`crate::convergence`].
//! The other four — network size, CDR3-length enrichment, V-gene enrichment
//! and clonal-expansion enrichment — are non-parametric: a group's statistic
//! is compared against `sim_depth` random resamples. turboGliph and immGLIPH
//! compute these too, but with an unseeded RNG, so their values drift between
//! runs. Here every resample is drawn from a per-group stream seeded from
//! `(seed, group_index)`, so the scores are byte-identical between runs and
//! independent of the thread count, while converging to the same tail
//! probability turboGliph estimates in expectation.
//!
//! The algorithms match turboGliph's `cluster_scoring()`:
//!   * **network.size** — a lookup into the GLIPH "original" probability table
//!     (constant across sample sizes), indexed by the group's unique-CDR3
//!     count (capped at 100). Deterministic; no resampling.
//!   * **cdr3.length** — the product of the per-length frequencies among the
//!     group's unique CDR3s, compared against resamples drawn from the
//!     reference CDR3-length distribution.
//!   * **vgene** — the product of the per-V-gene frequencies among the group's
//!     rows, compared against resamples drawn from a V-gene distribution. The
//!     GLIPH2 reference is CDR3-only, so the sample's own V-gene usage is the
//!     default null (turboGliph uses a naive-reference table); the question
//!     becomes whether the group concentrates V genes beyond the repertoire.
//!   * **clonal.expansion** — the group's mean clone count, compared against
//!     the mean of equal-sized resamples drawn without replacement from all
//!     sample counts.
//!
//! The total score is the product of the available scores (GLIPH1 multiplies
//! by an extra 0.064). HLA restriction is reported separately as a q-value.

use crate::convergence::ConvergenceGroup;
use crate::io::{Repertoire, NA};
use rayon::prelude::*;

/// GLIPH "original" cluster-size probabilities, indexed by cluster size 1..=100
/// (constant across sample sizes). Extracted from turboGliph's
/// `ref_cluster_sizes` data. Smaller probability ⇒ a larger, rarer cluster.
#[rustfmt::skip]
const ORIG_SIZE_PROB: [f64; 100] = [
    0.954981, 0.029106, 0.006191, 0.002347, 0.001456, 0.001213, 0.000862, 0.000830, 0.000476, 0.000314,
    0.000241, 0.000154, 0.000077, 0.000074, 0.000095, 0.000086, 0.000095, 0.000086, 0.000111, 0.000081,
    0.000096, 0.000075, 0.000085, 0.000084, 0.000052, 0.000038, 0.000026, 0.000040, 0.000040, 0.000030,
    0.000024, 0.000029, 0.000037, 0.000034, 0.000030, 0.000033, 0.000030, 0.000033, 0.000040, 0.000029,
    0.000030, 0.000032, 0.000027, 0.000011, 0.000014, 0.000015, 0.000015, 0.000017, 0.000022, 0.000014,
    0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010,
    0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010,
    0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010,
    0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010,
    0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010, 0.000010,
];

/// Parameters for cluster scoring.
#[derive(Debug, Clone, Copy)]
pub struct ScoreParams {
    /// Seed for the per-group RNG streams. Any value gives reproducible output.
    pub seed: u64,
    /// Number of random resamples per simulated score.
    pub sim_depth: usize,
    /// 1 for GLIPH, 2 for GLIPH2. Changes the resample comparison (`>=` vs `>`)
    /// and the total-score constant, matching turboGliph.
    pub gliph_version: u8,
}

impl Default for ScoreParams {
    fn default() -> Self {
        ScoreParams { seed: 42, sim_depth: 1000, gliph_version: 2 }
    }
}

/// A SplitMix64 stream: tiny, fast and fully deterministic, so no RNG
/// dependency is needed and results never depend on scheduling.
struct SplitMix64(u64);

impl SplitMix64 {
    #[inline]
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in [0, 1).
    #[inline]
    fn next_f64(&mut self) -> f64 {
        // 53 random bits over 2^53.
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
    /// Uniform integer in [0, n). Lemire's method without the rejection step,
    /// whose bias is negligible for our n and keeps draws deterministic.
    #[inline]
    fn below(&mut self, n: usize) -> usize {
        ((self.next_u64() as u128 * n as u128) >> 64) as usize
    }
}

/// Rounds to three decimals, as turboGliph does before comparing scores.
#[inline]
fn r3(x: f64) -> f64 {
    (x * 1000.0).round() / 1000.0
}

/// A categorical distribution as a cumulative table for weighted sampling.
struct Categorical {
    cum: Vec<f64>,
}

impl Categorical {
    /// Builds from category weights (need not be normalised). Empty or
    /// all-zero weights yield `None`.
    fn new(weights: &[f64]) -> Option<Self> {
        let total: f64 = weights.iter().sum();
        if total <= 0.0 {
            return None;
        }
        let mut cum = Vec::with_capacity(weights.len());
        let mut acc = 0.0;
        for &w in weights {
            acc += w / total;
            cum.push(acc);
        }
        *cum.last_mut().unwrap() = 1.0;
        Some(Categorical { cum })
    }
    fn len(&self) -> usize {
        self.cum.len()
    }
    #[inline]
    fn draw(&self, rng: &mut SplitMix64) -> usize {
        let u = rng.next_f64();
        let i = self.cum.partition_point(|&c| c < u);
        i.min(self.cum.len() - 1)
    }
}

/// The "concentration" statistic turboGliph uses for the length and V-gene
/// scores: the product over distinct drawn categories of (count / n). A draw
/// landing on few categories (large counts) scores near 1; a spread-out draw
/// scores near 0. `tally`/`touched` are scratch buffers reused across draws.
#[inline]
fn concentration(
    dist: &Categorical,
    n: usize,
    rng: &mut SplitMix64,
    tally: &mut [u32],
    touched: &mut Vec<usize>,
) -> f64 {
    touched.clear();
    for _ in 0..n {
        let c = dist.draw(rng);
        if tally[c] == 0 {
            touched.push(c);
        }
        tally[c] += 1;
    }
    let inv = 1.0 / n as f64;
    let mut logsum = 0.0;
    for &c in touched.iter() {
        logsum += (tally[c] as f64 * inv).ln();
        tally[c] = 0; // reset for the next draw
    }
    r3(logsum.exp())
}

/// Precomputed, sample-wide inputs shared by every group.
struct Context {
    /// Reference CDR3-length distribution (category = a distinct length).
    length_dist: Option<Categorical>,
    /// Map a CDR3 length to its category index in `length_dist`.
    length_index: std::collections::HashMap<usize, usize>,
    /// Sample V-gene distribution (category = a V-gene id), or `None`.
    vgene_dist: Option<Categorical>,
    /// Map a V-gene id to its category index in `vgene_dist`.
    vgene_index: std::collections::HashMap<u32, usize>,
    /// Every sample row's clone count, for the clonal-expansion null.
    all_counts: Vec<f64>,
    /// Whether clonal expansion is scored (some count exceeds 1).
    clonal: bool,
    params: ScoreParams,
}

fn build_context(rep: &Repertoire, reference: &[Vec<u8>], params: ScoreParams) -> Context {
    // Reference CDR3-length distribution.
    let mut len_counts: std::collections::HashMap<usize, u64> = std::collections::HashMap::new();
    for s in reference {
        *len_counts.entry(s.len()).or_insert(0) += 1;
    }
    let mut lengths: Vec<usize> = len_counts.keys().copied().collect();
    lengths.sort_unstable();
    let length_index: std::collections::HashMap<usize, usize> =
        lengths.iter().enumerate().map(|(i, &l)| (l, i)).collect();
    let len_weights: Vec<f64> = lengths.iter().map(|l| len_counts[l] as f64).collect();
    let length_dist = Categorical::new(&len_weights);

    // Sample V-gene distribution over all rows with a known V gene.
    let mut vg_counts: std::collections::HashMap<u32, u64> = std::collections::HashMap::new();
    let mut all_counts = Vec::new();
    let mut max_count = 0u32;
    for row in &rep.rows {
        all_counts.push(row.count as f64);
        max_count = max_count.max(row.count);
        if row.v_gene != NA {
            *vg_counts.entry(row.v_gene).or_insert(0) += 1;
        }
    }
    let mut vgenes: Vec<u32> = vg_counts.keys().copied().collect();
    vgenes.sort_unstable();
    let vgene_index: std::collections::HashMap<u32, usize> = vgenes.iter().enumerate().map(|(i, &v)| (v, i)).collect();
    let vg_weights: Vec<f64> = vgenes.iter().map(|v| vg_counts[v] as f64).collect();
    let vgene_dist = Categorical::new(&vg_weights);

    Context { length_dist, length_index, vgene_dist, vgene_index, all_counts, clonal: max_count > 1, params }
}

/// Fills in the four simulation scores and the total for every group.
pub fn score_groups(rep: &Repertoire, reference: &[Vec<u8>], groups: &mut [ConvergenceGroup], params: ScoreParams) {
    let ctx = build_context(rep, reference, params);
    groups.par_iter_mut().enumerate().for_each(|(idx, g)| {
        // One independent, deterministic stream per group.
        let mut rng = SplitMix64(params.seed ^ (idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15).wrapping_add(1));
        score_one(rep, &ctx, g, &mut rng);
    });
}

fn score_one(rep: &Repertoire, ctx: &Context, g: &mut ConvergenceGroup, rng: &mut SplitMix64) {
    let sim = ctx.params.sim_depth;
    let gliph1 = ctx.params.gliph_version == 1;
    let min_score = 1.0 / sim as f64;

    // Unique CDR3s (nodes) and all rows behind them.
    let ori = g.members.len().max(1); // unique CDR3 count
    let num: usize = g.members.iter().map(|&m| rep.rows_of(m).len()).sum::<usize>().max(1);

    // --- network size: deterministic lookup ---
    g.network_size = ORIG_SIZE_PROB[ori.min(100) - 1];

    // --- CDR3-length enrichment ---
    g.cdr3_length = ctx.length_dist.as_ref().map_or(f64::NAN, |dist| {
        let mut tally = vec![0u32; dist.len()];
        // Observed: distinct lengths among the group's unique CDR3s.
        let mut touched = Vec::new();
        for &m in &g.members {
            let l = rep.sequences[m as usize].len();
            if let Some(&cat) = ctx.length_index.get(&l) {
                if tally[cat] == 0 {
                    touched.push(cat);
                }
                tally[cat] += 1;
            }
        }
        let sample_score = observed_concentration_from(&tally, &touched, ori);
        for &c in &touched {
            tally[c] = 0;
        }
        tail_fraction(dist, ori, sample_score, sim, gliph1, min_score, rng, &mut tally, &mut touched)
    });

    // --- V-gene enrichment ---
    g.vgene = ctx.vgene_dist.as_ref().map_or(f64::NAN, |dist| {
        let mut tally = vec![0u32; dist.len()];
        let mut touched = Vec::new();
        let mut counted = 0usize;
        for &m in &g.members {
            for row in rep.rows_of(m) {
                if let Some(&cat) = ctx.vgene_index.get(&row.v_gene) {
                    if tally[cat] == 0 {
                        touched.push(cat);
                    }
                    tally[cat] += 1;
                    counted += 1;
                }
            }
        }
        if counted == 0 {
            return f64::NAN;
        }
        let sample_score = observed_concentration_from(&tally, &touched, counted);
        for &c in &touched {
            tally[c] = 0;
        }
        tail_fraction(dist, counted, sample_score, sim, gliph1, min_score, rng, &mut tally, &mut touched)
    });

    // --- clonal expansion ---
    g.clonal_expansion = if ctx.clonal {
        let sum: f64 = g.members.iter().flat_map(|&m| rep.rows_of(m)).map(|r| r.count as f64).sum();
        let sample_score = sum / num as f64;
        g.clonal_expansion_value(sample_score, num, ctx, rng, min_score)
    } else {
        f64::NAN
    };

    // --- total ---
    let mut total = g.network_size;
    for s in [g.cdr3_length, g.vgene, g.clonal_expansion] {
        if s.is_finite() {
            total *= s;
        }
    }
    if gliph1 {
        total *= 0.064;
    }
    g.total = total;
}

/// Observed concentration directly from a filled tally (counts for `touched`).
fn observed_concentration_from(tally: &[u32], touched: &[usize], n: usize) -> f64 {
    let inv = 1.0 / n as f64;
    let mut logsum = 0.0;
    for &c in touched {
        logsum += (tally[c] as f64 * inv).ln();
    }
    r3(logsum.exp())
}

/// Fraction of `sim` resamples that reach the observed concentration.
#[allow(clippy::too_many_arguments)]
fn tail_fraction(
    dist: &Categorical,
    n: usize,
    sample_score: f64,
    sim: usize,
    gliph1: bool,
    min_score: f64,
    rng: &mut SplitMix64,
    tally: &mut [u32],
    touched: &mut Vec<usize>,
) -> f64 {
    let mut hits = 0usize;
    for _ in 0..sim {
        let s = concentration(dist, n, rng, tally, touched);
        let hit = if gliph1 { s >= sample_score } else { s > sample_score };
        hits += hit as usize;
    }
    let score = hits as f64 / sim as f64;
    if score == 0.0 {
        min_score
    } else {
        r3(score)
    }
}

impl ConvergenceGroup {
    /// Clonal-expansion score: mean clone count vs. the mean of equal-sized
    /// draws, without replacement, from all sample counts.
    fn clonal_expansion_value(
        &self,
        sample_score: f64,
        n: usize,
        ctx: &Context,
        rng: &mut SplitMix64,
        min_score: f64,
    ) -> f64 {
        let counts = &ctx.all_counts;
        let c = counts.len();
        if c == 0 || n > c {
            return f64::NAN;
        }
        // Partial Fisher–Yates over a reusable index array, undone after each
        // draw so the next resample starts from the full pool.
        let mut idx: Vec<usize> = (0..c).collect();
        let mut swaps: Vec<(usize, usize)> = Vec::with_capacity(n);
        let mut hits = 0usize;
        for _ in 0..ctx.params.sim_depth {
            swaps.clear();
            let mut sum = 0.0;
            for i in 0..n {
                let j = i + rng.below(c - i);
                idx.swap(i, j);
                swaps.push((i, j));
                sum += counts[idx[i]];
            }
            if sum / n as f64 >= sample_score {
                hits += 1;
            }
            for &(i, j) in swaps.iter().rev() {
                idx.swap(i, j);
            }
        }
        let score = hits as f64 / ctx.params.sim_depth as f64;
        if score == 0.0 {
            min_score
        } else {
            r3(score)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::convergence::{gliph2, Gliph2Params};
    use crate::io::Repertoire;

    #[test]
    fn splitmix_is_deterministic() {
        let mut a = SplitMix64(42);
        let mut b = SplitMix64(42);
        for _ in 0..1000 {
            assert_eq!(a.next_u64(), b.next_u64());
        }
    }

    #[test]
    fn categorical_respects_weights() {
        // Heavily skewed: category 0 should dominate draws.
        let dist = Categorical::new(&[0.9, 0.1]).unwrap();
        let mut rng = SplitMix64(7);
        let mut zeros = 0;
        for _ in 0..10_000 {
            if dist.draw(&mut rng) == 0 {
                zeros += 1;
            }
        }
        assert!((8500..9500).contains(&zeros), "got {zeros}");
    }

    #[test]
    fn network_size_table_endpoints() {
        // Index 0 is a single-CDR3 group; the tail is the floor probability.
        assert!((ORIG_SIZE_PROB[0] - 0.954981).abs() < 1e-9);
        assert!((ORIG_SIZE_PROB[99] - 0.000010).abs() < 1e-9);
        assert_eq!(ORIG_SIZE_PROB.len(), 100);
    }

    #[test]
    fn scores_are_reproducible_and_bounded() {
        let seqs: Vec<String> = (0..200)
            .map(|i| format!("CASS{}{}EQYF", (b'A' + (i % 20) as u8) as char, (b'A' + (i / 20) as u8) as char))
            .collect();
        let rep = Repertoire::from_sequences(seqs.iter().map(|s| s.as_bytes()));
        let reference = rep.sequences.clone();
        let p = Gliph2Params {
            scores: Some(ScoreParams { seed: 123, sim_depth: 200, gliph_version: 2 }),
            ..Default::default()
        };

        let a = gliph2(&rep, &reference, &p);
        let b = gliph2(&rep, &reference, &p);
        assert_eq!(a.groups.len(), b.groups.len());
        for (x, y) in a.groups.iter().zip(&b.groups) {
            assert_eq!(x.network_size.to_bits(), y.network_size.to_bits(), "network reproducible");
            assert_eq!(x.cdr3_length.to_bits(), y.cdr3_length.to_bits(), "length reproducible");
            assert_eq!(x.total.to_bits(), y.total.to_bits(), "total reproducible");
            // Scores are probabilities in (0, 1].
            for s in [x.network_size, x.cdr3_length] {
                assert!(s > 0.0 && s <= 1.0 + 1e-9, "score in range: {s}");
            }
        }
    }
}
