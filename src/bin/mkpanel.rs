//! mkpanel: exon table and region list for the SCLC cSRA region queries, from an Ensembl GTF.
//! Panel: IG_C and IG_V genes plus fixed plasma, lineage and tumour marker genes (no housekeeping genes).
//! usage: mkpanel <Homo_sapiens.GRCh38.110.gtf.gz> <panel_exons.tsv> <regions.txt>
//! Regions are gene spans padded by 2 kb and merged when closer than 50 kb.
use anyhow::Result;
use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufRead, Write};

const FIXED: &[&str] = &[
    "JCHAIN", "MZB1", "DERL3", "TNFRSF17", "XBP1", "PRDM1", "CD79A", "MS4A1", "PTPRC", "CD3E",
    "CD3D", "NKG7", "LYZ", "CD68", "CD14", "C1QA", "COL1A1", "DCN", "LUM", "PECAM1", "VWF",
    "CLDN5", "EPCAM", "KRT8", "KRT18", "KRT19", "SFTPC", "AGER", "SCGB1A1", "ASCL1", "INSM1",
    "CHGA", "SYP", "NEUROD1", "POU2F3", "YAP1", "TOP2A", "MKI67", "HBB", "HBA1", "TPSAB1", "PIGR",
];

fn attr<'a>(a: &'a str, key: &str) -> Option<&'a str> {
    let i = a.find(&format!("{key} \""))? + key.len() + 2;
    let j = a[i..].find('"')? + i;
    Some(&a[i..j])
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let gz = flate2::read::GzDecoder::new(std::fs::File::open(&a[1])?);
    let chroms: BTreeSet<String> = (1..=22)
        .map(|i| i.to_string())
        .chain(["X".into(), "Y".into()])
        .collect();
    let mut ex: BTreeMap<String, BTreeSet<(String, u64, u64)>> = BTreeMap::new();
    for l in std::io::BufReader::new(gz).lines() {
        let l = l?;
        if l.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = l.split('\t').collect();
        if f.len() < 9 || f[2] != "exon" || !chroms.contains(f[0]) {
            continue;
        }
        let (Some(g), Some(bt)) = (attr(f[8], "gene_name"), attr(f[8], "gene_biotype")) else {
            continue;
        };
        if FIXED.contains(&g) || bt == "IG_C_gene" || bt == "IG_V_gene" {
            ex.entry(g.to_string()).or_default().insert((
                format!("chr{}", f[0]),
                f[3].parse()?,
                f[4].parse()?,
            ));
        }
    }
    let mut w = std::io::BufWriter::new(std::fs::File::create(&a[2])?);
    let mut spans: BTreeMap<String, Vec<(u64, u64)>> = BTreeMap::new();
    for (g, v) in &ex {
        for (c, s, e) in v {
            writeln!(w, "{g}\t{c}\t{s}\t{e}")?;
        }
        let c = v.iter().next().unwrap().0.clone();
        let s = v
            .iter()
            .map(|x| x.1)
            .min()
            .unwrap()
            .saturating_sub(2000)
            .max(1);
        let e = v.iter().map(|x| x.2).max().unwrap() + 2000;
        spans.entry(c).or_default().push((s, e));
    }
    let mut r = std::io::BufWriter::new(std::fs::File::create(&a[3])?);
    let (mut nreg, mut bp) = (0, 0);
    for (c, mut v) in spans {
        v.sort();
        let (mut cs, mut ce) = v[0];
        for &(s, e) in &v[1..] {
            if s <= ce + 50_000 {
                ce = ce.max(e);
            } else {
                writeln!(r, "{c}:{cs}-{ce}")?;
                nreg += 1;
                bp += ce - cs;
                (cs, ce) = (s, e);
            }
        }
        writeln!(r, "{c}:{cs}-{ce}")?;
        nreg += 1;
        bp += ce - cs;
    }
    eprintln!("{} genes, {nreg} regions, {} kb", ex.len(), bp / 1000);
    Ok(())
}
