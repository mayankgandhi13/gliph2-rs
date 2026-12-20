//! Network export of convergence groups, for visualization in Cytoscape,
//! Gephi, igraph or any GraphML/Cytoscape-JSON reader.
//!
//! turboGliph and immGLIPH ship interactive `visNetwork` plots; `gliph2-rs`
//! stays headless and instead writes the graph, so the user draws it in the
//! tool they already use. The graph is bipartite: one node per convergence
//! group and one node per member CDR3, with an edge from each group to the
//! CDR3s it contains. A CDR3 shared by several groups appears once and links to
//! each, which is exactly how shared-specificity structure shows up visually.
//! Group nodes carry the group's statistics (fisher score, q-value and, when
//! computed, the five cluster scores) as attributes, so nodes can be sized or
//! coloured by significance.

use crate::convergence::Gliph2Result;
use crate::io::Repertoire;
use std::io::{self, Write};

/// Escapes a string for XML text / attribute values.
fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(c),
        }
    }
    out
}

/// Escapes a string for a JSON string literal.
fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            _ => out.push(c),
        }
    }
    out
}

/// A group's attributes, shared by both writers.
struct GroupAttrs {
    id: String,
    tag: String,
    kind: &'static str,
    cluster_size: u32,
    fisher: f64,
    q: f64,
    scores: Option<[f64; 5]>, // network, length, vgene, clonal, total
}

fn group_attrs(res: &Gliph2Result, rep: &Repertoire) -> Vec<GroupAttrs> {
    res.groups
        .iter()
        .enumerate()
        .map(|(i, g)| GroupAttrs {
            id: format!("grp{i}"),
            tag: g.tag(rep),
            kind: g.kind.as_str(),
            cluster_size: g.cluster_size,
            fisher: g.fisher_score,
            q: g.q_value,
            scores: res.scored.then_some([g.network_size, g.cdr3_length, g.vgene, g.clonal_expansion, g.total]),
        })
        .collect()
}

/// Collects the unique member CDR3 strings and a per-group list of their ids.
fn member_strings(res: &Gliph2Result, rep: &Repertoire) -> (Vec<String>, Vec<Vec<usize>>) {
    let mut index: std::collections::HashMap<Vec<u8>, usize> = std::collections::HashMap::new();
    let mut cdr3s: Vec<String> = Vec::new();
    let mut per_group: Vec<Vec<usize>> = Vec::with_capacity(res.groups.len());
    for g in &res.groups {
        let mut ids = Vec::with_capacity(g.members.len());
        for &m in &g.members {
            let seq = &rep.sequences[m as usize];
            let id = *index.entry(seq.clone()).or_insert_with(|| {
                cdr3s.push(String::from_utf8_lossy(seq).into_owned());
                cdr3s.len() - 1
            });
            ids.push(id);
        }
        per_group.push(ids);
    }
    (cdr3s, per_group)
}

/// Writes the bipartite group↔CDR3 graph as GraphML.
pub fn write_graphml(w: &mut impl Write, rep: &Repertoire, res: &Gliph2Result) -> io::Result<()> {
    let groups = group_attrs(res, rep);
    let (cdr3s, per_group) = member_strings(res, rep);

    writeln!(w, r#"<?xml version="1.0" encoding="UTF-8"?>"#)?;
    writeln!(w, r#"<graphml xmlns="http://graphml.graphdrawing.org/xmlns">"#)?;
    // Attribute declarations.
    let keys = [
        ("kind", "node", "string"),
        ("tag", "node", "string"),
        ("type", "node", "string"),
        ("cluster_size", "node", "long"),
        ("fisher_score", "node", "double"),
        ("fdr_q", "node", "double"),
        ("network_size_score", "node", "double"),
        ("cdr3_length_score", "node", "double"),
        ("vgene_score", "node", "double"),
        ("clonal_expansion_score", "node", "double"),
        ("total_score", "node", "double"),
    ];
    for (name, dom, ty) in keys {
        writeln!(w, r#"  <key id="{name}" for="{dom}" attr.name="{name}" attr.type="{ty}"/>"#)?;
    }
    writeln!(w, r#"  <graph edgedefault="undirected">"#)?;

    // CDR3 nodes.
    for (i, s) in cdr3s.iter().enumerate() {
        writeln!(w, r#"    <node id="c{i}">"#)?;
        writeln!(w, r#"      <data key="kind">cdr3</data>"#)?;
        writeln!(w, r#"      <data key="tag">{}</data>"#, xml_escape(s))?;
        writeln!(w, "    </node>")?;
    }
    // Group nodes.
    for g in &groups {
        writeln!(w, r#"    <node id="{}">"#, g.id)?;
        writeln!(w, r#"      <data key="kind">group</data>"#)?;
        writeln!(w, r#"      <data key="tag">{}</data>"#, xml_escape(&g.tag))?;
        writeln!(w, r#"      <data key="type">{}</data>"#, g.kind)?;
        writeln!(w, r#"      <data key="cluster_size">{}</data>"#, g.cluster_size)?;
        if g.fisher.is_finite() {
            writeln!(w, r#"      <data key="fisher_score">{}</data>"#, g.fisher)?;
        }
        if g.q.is_finite() {
            writeln!(w, r#"      <data key="fdr_q">{}</data>"#, g.q)?;
        }
        if let Some(s) = g.scores {
            let names =
                ["network_size_score", "cdr3_length_score", "vgene_score", "clonal_expansion_score", "total_score"];
            for (name, v) in names.iter().zip(s) {
                if v.is_finite() {
                    writeln!(w, r#"      <data key="{name}">{v}</data>"#)?;
                }
            }
        }
        writeln!(w, "    </node>")?;
    }
    // Membership edges.
    let mut e = 0usize;
    for (g, ids) in groups.iter().zip(&per_group) {
        for &cid in ids {
            writeln!(w, r#"    <edge id="e{e}" source="{}" target="c{cid}"/>"#, g.id)?;
            e += 1;
        }
    }
    writeln!(w, "  </graph>")?;
    writeln!(w, "</graphml>")?;
    Ok(())
}

/// Writes the same graph as Cytoscape.js JSON (`elements.nodes` / `.edges`).
pub fn write_cytoscape_json(w: &mut impl Write, rep: &Repertoire, res: &Gliph2Result) -> io::Result<()> {
    let groups = group_attrs(res, rep);
    let (cdr3s, per_group) = member_strings(res, rep);

    writeln!(w, "{{\"elements\":{{\"nodes\":[")?;
    let mut first = true;
    for (i, s) in cdr3s.iter().enumerate() {
        sep(w, &mut first)?;
        write!(w, "{{\"data\":{{\"id\":\"c{i}\",\"kind\":\"cdr3\",\"label\":\"{}\"}}}}", json_escape(s))?;
    }
    for g in &groups {
        sep(w, &mut first)?;
        write!(
            w,
            "{{\"data\":{{\"id\":\"{}\",\"kind\":\"group\",\"label\":\"{}\",\"type\":\"{}\",\"cluster_size\":{}",
            g.id,
            json_escape(&g.tag),
            g.kind,
            g.cluster_size,
        )?;
        if g.fisher.is_finite() {
            write!(w, ",\"fisher_score\":{}", g.fisher)?;
        }
        if g.q.is_finite() {
            write!(w, ",\"fdr_q\":{}", g.q)?;
        }
        if let Some(s) = g.scores {
            let names =
                ["network_size_score", "cdr3_length_score", "vgene_score", "clonal_expansion_score", "total_score"];
            for (name, v) in names.iter().zip(s) {
                if v.is_finite() {
                    write!(w, ",\"{name}\":{v}")?;
                }
            }
        }
        write!(w, "}}}}")?;
    }
    writeln!(w, "\n],\"edges\":[")?;
    first = true;
    let mut e = 0usize;
    for (g, ids) in groups.iter().zip(&per_group) {
        for &cid in ids {
            sep(w, &mut first)?;
            write!(w, "{{\"data\":{{\"id\":\"e{e}\",\"source\":\"{}\",\"target\":\"c{cid}\"}}}}", g.id)?;
            e += 1;
        }
    }
    writeln!(w, "\n]}}}}")?;
    Ok(())
}

/// Writes a comma before every element after the first.
fn sep(w: &mut impl Write, first: &mut bool) -> io::Result<()> {
    if *first {
        *first = false;
    } else {
        write!(w, ",")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::convergence::{gliph2, Gliph2Params};
    use crate::io::Repertoire;

    fn scored_result() -> (Repertoire, Gliph2Result) {
        let seqs: Vec<String> = (0..60)
            .map(|i| format!("CASS{}{}EQYF", (b'A' + (i % 20) as u8) as char, (b'A' + (i / 20) as u8) as char))
            .collect();
        let rep = Repertoire::from_sequences(seqs.iter().map(|s| s.as_bytes()));
        let reference = rep.sequences.clone();
        let res = gliph2(&rep, &reference, &Gliph2Params::default());
        (rep, res)
    }

    #[test]
    fn graphml_is_well_formed_and_counts_match() {
        let (rep, res) = scored_result();
        let mut out = Vec::new();
        write_graphml(&mut out, &rep, &res).unwrap();
        let s = String::from_utf8(out).unwrap();
        assert!(s.starts_with("<?xml"));
        assert!(s.contains("<graphml"));
        assert!(s.trim_end().ends_with("</graphml>"));
        // One edge per (group, member) pair.
        let edges: usize = res.groups.iter().map(|g| g.members.len()).sum();
        assert_eq!(s.matches("<edge ").count(), edges);
        // Every group yields a node.
        for i in 0..res.groups.len() {
            assert!(s.contains(&format!("\"grp{i}\"")));
        }
    }

    #[test]
    fn cytoscape_json_parses_as_text_and_balances() {
        let (rep, res) = scored_result();
        let mut out = Vec::new();
        write_cytoscape_json(&mut out, &rep, &res).unwrap();
        let s = String::from_utf8(out).unwrap();
        assert!(s.contains("\"elements\""));
        assert!(s.contains("\"nodes\""));
        assert!(s.contains("\"edges\""));
        // Braces balance.
        let open = s.matches('{').count();
        let close = s.matches('}').count();
        assert_eq!(open, close, "unbalanced braces");
        // No trailing comma before a closing bracket.
        assert!(!s.contains(",\n]"));
    }

    #[test]
    fn escaping_handles_specials() {
        assert_eq!(xml_escape("a&b<c>\"d'"), "a&amp;b&lt;c&gt;&quot;d&apos;");
        assert_eq!(json_escape("a\"b\\c"), "a\\\"b\\\\c");
    }
}
