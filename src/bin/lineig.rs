//! lineig: Amendment 11 E3 (exploratory), Ig genes of the carcinoma lines with the highest Ig constant RNA.
//! usage: lineig <model_list.csv.gz> <rnaseq_tpm.csv> <ProCan Protein_matrix_averaged.tsv> <CCLE Table_S2.xlsx> <out_dir>
use anyhow::{Context, Result};
use calamine::{open_workbook_auto, Data, Reader};
use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, Read, Write};

const IGC: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGKC", "IGLC1", "IGLC2",
    "IGLC3", "IGLC7",
];
const TOP: usize = 10;

/// Ig gene family: constant, joining, variable, IGLL or other Ig locus gene
fn family(g: &str) -> Option<&'static str> {
    if !(g.starts_with("IGH") || g.starts_with("IGK") || g.starts_with("IGL")) {
        return None;
    }
    if IGC.contains(&g) || g == "IGHD" || g == "IGHE" {
        Some("constant")
    } else if g.starts_with("IGLL") {
        Some("IGLL")
    } else if g[3..].starts_with('V') {
        Some("variable")
    } else if g[3..].starts_with('J') {
        Some("joining")
    } else {
        None
    }
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (mlist, rna_path, procan, tmt, odir) = (&a[1], &a[2], &a[3], &a[4], &a[5]);
    std::fs::create_dir_all(odir)?;
    let mut s = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(mlist)?).read_to_string(&mut s)?;
    let mut recs = cigg::csv_records(&s).into_iter();
    let head = recs.next().context("model list")?;
    let col = |n: &str| head.iter().position(|x| x == n).unwrap();
    let c_type = col("model_type");
    let (c_id, c_name, c_ct, c_ccle) = (
        col("model_id"),
        col("model_name"),
        col("cancer_type"),
        col("CCLE_ID"),
    );
    let mut carc: HashMap<String, (String, String)> = HashMap::new();
    let mut ccle: HashMap<String, String> = HashMap::new();
    for x in recs {
        if x.len() <= c_ccle {
            continue;
        }
        // the passports also hold organoids
        if x[c_type] != "Cell Line" {
            continue;
        }
        if x[c_ct].contains("Carcinoma") {
            carc.insert(x[c_id].clone(), (x[c_name].clone(), x[c_ct].clone()));
        }
        if !x[c_ccle].is_empty() {
            ccle.insert(x[c_ccle].clone(), x[c_id].clone());
        }
    }
    // RNA: all Ig-locus genes of carcinoma lines (duplicate model columns averaged)
    let mut rna: HashMap<String, BTreeMap<String, f64>> = HashMap::new();
    {
        let f = std::io::BufReader::with_capacity(1 << 22, std::fs::File::open(rna_path)?);
        let mut it = f.lines();
        let ids: Vec<String> = cigg::csv_records(&it.next().context("rna header")??).remove(0);
        for _ in 0..3 {
            it.next();
        }
        let keep: Vec<usize> = (2..ids.len())
            .filter(|&k| carc.contains_key(&ids[k]))
            .collect();
        for l in it {
            let l = l?;
            let x: Vec<&str> = l.split(',').collect();
            let g = x[1].trim_matches('"');
            if family(g).is_none() {
                continue;
            }
            let mut acc: HashMap<&str, (f64, f64)> = HashMap::new();
            for &k in &keep {
                if let Ok(v) = x[k].trim_matches('"').parse::<f64>() {
                    let e = acc.entry(ids[k].as_str()).or_default();
                    e.0 += v;
                    e.1 += 1.0;
                }
            }
            for (m, (v, n)) in acc {
                rna.entry(m.to_string())
                    .or_default()
                    .insert(g.to_string(), v / n);
            }
        }
    }
    let igc = |m: &BTreeMap<String, f64>| IGC.iter().filter_map(|g| m.get(*g)).sum::<f64>();
    let mut ord: Vec<(&String, f64)> = rna.iter().map(|(k, m)| (k, igc(m))).collect();
    ord.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap().then(a.0.cmp(b.0)));
    let top: Vec<String> = ord.iter().take(TOP).map(|x| x.0.clone()).collect();
    // proteins of the top lines: ProCan (rows = models) and CCLE TMT (columns = lines)
    let mut prot: HashMap<String, Vec<String>> = HashMap::new();
    {
        let f = std::io::BufReader::with_capacity(1 << 22, std::fs::File::open(procan)?);
        let mut it = f.lines();
        it.next();
        let sym: Vec<String> = it
            .next()
            .context("procan")??
            .split('\t')
            .map(String::from)
            .collect();
        it.next();
        for l in it {
            let l = l?;
            let x: Vec<&str> = l.split('\t').collect();
            if !top.contains(&x[1].to_string()) {
                continue;
            }
            prot.entry(x[1].to_string()).or_default();
            for k in 2..x.len().min(sym.len()) {
                if family(&sym[k]).is_some() {
                    if let Ok(v) = x[k].parse::<f64>() {
                        if v.is_finite() {
                            prot.entry(x[1].to_string())
                                .or_default()
                                .push(format!("ProCan {} {v:.2}", sym[k]));
                        }
                    }
                }
            }
        }
    }
    {
        let mut wb = open_workbook_auto(tmt)?;
        let name = wb
            .sheet_names()
            .iter()
            .find(|n| n.to_lowercase().contains("normalized"))
            .cloned()
            .context("sheet")?;
        let r = wb.worksheet_range(&name)?;
        let mut rows = r.rows();
        let head: Vec<String> = rows
            .next()
            .context("tmt header")?
            .iter()
            .map(|c| c.to_string())
            .collect();
        let gcol = head
            .iter()
            .position(|h| h == "Gene_Symbol")
            .context("Gene_Symbol")?;
        let cols: Vec<(usize, String)> = head
            .iter()
            .enumerate()
            .filter_map(|(i, h)| {
                ccle.get(&h[..h.find("_TenPx")?])
                    .filter(|m| top.contains(m))
                    .map(|m| (i, m.clone()))
            })
            .collect();
        for row in rows {
            let g = row[gcol].to_string();
            if family(&g).is_none() {
                continue;
            }
            for (i, m) in &cols {
                if let Data::Float(v) = &row[*i] {
                    prot.entry(m.clone())
                        .or_default()
                        .push(format!("TMT {g} {v:.2}"));
                }
            }
        }
        for (_, m) in &cols {
            prot.entry(m.clone()).or_default();
        }
    }
    let mut sm = std::fs::File::create(format!("{odir}/line_ig_genes.txt"))?;
    writeln!(
        sm,
        "carcinoma lines with RNA-seq {}; the {TOP} with the highest Ig constant TPM:",
        rna.len()
    )?;
    for m in &top {
        let g = &rna[m];
        let (nm, ct) = &carc[m];
        let mut fam: BTreeMap<&str, f64> = BTreeMap::new();
        for (k, v) in g {
            *fam.entry(family(k).unwrap()).or_default() += v;
        }
        let mut genes: Vec<(&String, &f64)> = g.iter().filter(|x| *x.1 >= 1.0).collect();
        genes.sort_by(|a, b| b.1.partial_cmp(a.1).unwrap());
        let gl: Vec<String> = genes
            .iter()
            .take(12)
            .map(|(k, v)| format!("{k} {v:.1}"))
            .collect();
        let fl: Vec<String> = fam.iter().map(|(k, v)| format!("{k} {v:.1}")).collect();
        writeln!(sm, "== {nm} ({m}, {ct}) Ig constant {:.1} TPM", igc(g))?;
        writeln!(sm, "families (TPM): {}", fl.join(", "))?;
        writeln!(sm, "genes >= 1 TPM: {}", gl.join(", "))?;
        match prot.get(m) {
            Some(p) if !p.is_empty() => writeln!(sm, "protein (log2): {}", p.join(", "))?,
            Some(_) => writeln!(sm, "protein: measured, no Ig-locus protein quantified")?,
            None => writeln!(sm, "protein: line not in either proteomics set")?,
        }
    }
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/line_ig_genes.txt"))?
    );
    Ok(())
}
