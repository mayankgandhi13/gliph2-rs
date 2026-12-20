//! gliph2-rs: a fast, deterministic reimplementation of the GLIPH2 core.
//!
//! Pipeline: [`local_cluster`] (Hamming ≤ 1 within length buckets) →
//! [`motif_enrich`] (k-mer enrichment vs. a reference, Fisher's exact test) →
//! [`assemble_clusters`] (union-find over both edge sets).
//!
//! Naming note: the GLIPH2 paper calls Hamming-distance grouping "global" and
//! motif grouping "local". This crate follows the README's naming instead:
//! *local* = Hamming edges, *motif* = enriched k-mer edges.

pub mod cluster_assembly;
pub mod convergence;
pub mod enrichment;
pub mod graph;
pub mod io;
pub mod local_cluster;
pub mod motif;
pub mod scoring;
pub mod synthetic;

use std::io::Write;
use std::time::{Duration, Instant};

pub use cluster_assembly::{assemble_clusters, AssemblyParams, Cluster, UnionFind};
pub use convergence::{gliph2, ConvergenceGroup, Gliph2Params, Gliph2Result};
pub use enrichment::{benjamini_hochberg, fisher_greater, motif_enrich, EnrichmentParams, MotifResult};
pub use io::{read_repertoire, read_sequences, Repertoire, Row, SequenceId, TcrRecord};
pub use local_cluster::{local_cluster, LocalEdge, LocalParams};
pub use motif::{Kmer, MotifParams, MotifTable};
pub use scoring::{score_groups, ScoreParams};

#[derive(Debug, Clone, Default)]
pub struct Params {
    pub local: LocalParams,
    pub motif: MotifParams,
    pub enrichment: EnrichmentParams,
    pub assembly: AssemblyParams,
    /// Skip motif enrichment entirely (local edges only).
    pub skip_motifs: bool,
}

#[derive(Debug, Clone, Default)]
pub struct Timings {
    pub local: Duration,
    pub reference_table: Duration,
    pub enrichment: Duration,
    pub assembly: Duration,
}

#[derive(Debug, Clone)]
pub struct GliphResult {
    pub local_edges: Vec<LocalEdge>,
    pub motifs: Vec<MotifResult>,
    pub clusters: Vec<Cluster>,
    pub timings: Timings,
}

/// Runs the full pipeline on deduplicated `sequences`.
pub fn run(sequences: &[Vec<u8>], reference: Option<&[Vec<u8>]>, params: &Params) -> GliphResult {
    let mut t = Timings::default();

    let now = Instant::now();
    let local_edges = local_cluster(sequences, &params.local);
    t.local = now.elapsed();

    let motifs = match reference {
        Some(r) if !params.skip_motifs => {
            let now = Instant::now();
            let table = MotifTable::build(r, &params.motif);
            t.reference_table = now.elapsed();
            let now = Instant::now();
            let m = motif_enrich(sequences, &table, &params.motif, &params.enrichment);
            t.enrichment = now.elapsed();
            m
        }
        _ => Vec::new(),
    };

    let now = Instant::now();
    let clusters = assemble_clusters(sequences.len(), &local_edges, &motifs, &params.assembly);
    t.assembly = now.elapsed();

    GliphResult { local_edges, motifs, clusters, timings: t }
}

/// Writes one row per (cluster, input row of a member sequence).
pub fn write_clusters(w: &mut impl Write, rep: &Repertoire, clusters: &[Cluster]) -> std::io::Result<()> {
    writeln!(w, "cluster_id\tcluster_size\tn_local_edges\tmotifs\tCDR3b\tTRBV\tTRBJ\tsubject\tcount")?;
    let name = |pool: &io::StringPool, id: u32| pool.get(id).unwrap_or("NA").to_owned();
    for c in clusters {
        let motifs = if c.motifs.is_empty() {
            "-".to_string()
        } else {
            c.motifs.iter().map(|m| m.to_string()).collect::<Vec<_>>().join(",")
        };
        let head = format!("{}\t{}\t{}\t{}", c.id, c.members.len(), c.n_local_edges, motifs);
        for &id in &c.members {
            let seq = std::str::from_utf8(&rep.sequences[id as usize]).unwrap();
            let rows = rep.rows_of(id);
            if rows.is_empty() {
                writeln!(w, "{head}\t{seq}\tNA\tNA\tNA\t1")?;
            }
            for r in rows {
                writeln!(
                    w,
                    "{head}\t{seq}\t{}\t{}\t{}\t{}",
                    name(&rep.v_genes, r.v_gene),
                    name(&rep.j_genes, r.j_gene),
                    name(&rep.subjects, r.subject),
                    r.count
                )?;
            }
        }
    }
    Ok(())
}

pub fn write_motifs(w: &mut impl Write, motifs: &[MotifResult]) -> std::io::Result<()> {
    writeln!(w, "motif\tk\tinput_count\treference_count\tfold\tp_value\tq_value")?;
    for m in motifs {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:e}\t{:e}",
            m.motif,
            m.motif.residues(),
            m.input_count,
            m.reference_count,
            m.fold,
            m.p_value,
            m.q_value
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pipeline_is_reproducible_across_thread_counts() {
        let input = synthetic::repertoire(5_000, 7);
        let rep = Repertoire::from_sequences(&input);
        let reference = synthetic::reference(20_000, 11);
        let params = Params::default();
        let fingerprint = |threads: usize| {
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
            pool.install(|| {
                let r = run(&rep.sequences, Some(&reference), &params);
                let clusters: Vec<_> = r.clusters.iter().map(|c| c.members.clone()).collect();
                let motifs: Vec<_> = r.motifs.iter().map(|m| (m.motif, m.p_value.to_bits())).collect();
                (r.local_edges, motifs, clusters)
            })
        };
        let a = fingerprint(1);
        assert!(!a.0.is_empty() && !a.1.is_empty() && !a.2.is_empty());
        assert_eq!(a, fingerprint(4));
        assert_eq!(a, fingerprint(4));
    }
}
