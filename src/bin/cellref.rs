//! cellref: Amendment 8, genome-wide reference for the RNA-protein correlation of Ig constant genes in
//! carcinoma lines (RNA and protein measured in separate experiments on the same lines).
//! usage: cellref <model_list.csv.gz> <rnaseq_tpm.csv> <ProCan Protein_matrix_averaged.tsv> <CCLE Table_S2.xlsx> <out_dir>
use anyhow::{Context, Result};
use calamine::{open_workbook_auto, Data, Reader};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Read, Write};

const IGC: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGKC", "IGLC1", "IGLC2",
    "IGLC3", "IGLC7",
];
const NAMED: &[&str] = &[
    "VIM", "CDH1", "EPCAM", "KRT7", "KRT20", "CEACAM5", "LCN2", "S100P", "AGR2", "TFF1",
];
const IG: &str = "Ig constant (sum)";

fn csv_split(l: &str) -> Vec<String> {
    let (mut out, mut cur, mut q) = (vec![], String::new(), false);
    for ch in l.chars() {
        match ch {
            '"' => q = !q,
            ',' if !q => out.push(std::mem::take(&mut cur)),
            _ => cur.push(ch),
        }
    }
    out.push(cur);
    out
}
fn ranks(v: &[f64]) -> Vec<f64> {
    let mut ix: Vec<usize> = (0..v.len()).collect();
    ix.sort_by(|&a, &b| v[a].partial_cmp(&v[b]).unwrap());
    let mut r = vec![0.0; v.len()];
    let mut i = 0;
    while i < ix.len() {
        let mut j = i;
        while j + 1 < ix.len() && v[ix[j + 1]] == v[ix[i]] {
            j += 1;
        }
        for k in i..=j {
            r[ix[k]] = (i + j) as f64 / 2.0;
        }
        i = j + 1;
    }
    r
}
fn pearson(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for i in 0..a.len() {
        sab += (a[i] - ma) * (b[i] - mb);
        saa += (a[i] - ma).powi(2);
        sbb += (b[i] - mb).powi(2);
    }
    sab / (saa * sbb).sqrt()
}
fn sd(v: &[f64]) -> f64 {
    let n = v.len() as f64;
    let m = v.iter().sum::<f64>() / n;
    (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1.0)).sqrt()
}
fn quantile(v: &[f64], q: f64) -> f64 {
    let mut s: Vec<f64> = v.iter().copied().filter(|x| x.is_finite()).collect();
    s.sort_by(|a, b| a.partial_cmp(b).unwrap());
    if s.is_empty() {
        return f64::NAN;
    }
    s[((s.len() - 1) as f64 * q).round() as usize]
}

/// gene -> model -> log2 protein
type Prot = HashMap<String, HashMap<String, f64>>;

fn add_ig(p: &mut Prot) {
    let mut ig: HashMap<String, f64> = HashMap::new();
    for g in IGC {
        if let Some(m) = p.get(*g) {
            for (k, v) in m {
                *ig.entry(k.clone()).or_default() += 2f64.powf(*v);
            }
        }
    }
    p.insert(
        IG.into(),
        ig.into_iter().map(|(k, v)| (k, v.log2())).collect(),
    );
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (mlist, rna_path, procan, tmt, odir) = (&a[1], &a[2], &a[3], &a[4], &a[5]);
    std::fs::create_dir_all(odir)?;
    let mut s = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(mlist)?).read_to_string(&mut s)?;
    let recs = cigg::csv_records(&s);
    let mut lines = recs.into_iter();
    let head = lines.next().unwrap();
    let col = |n: &str| head.iter().position(|x| x == n).unwrap();
    let (c_id, c_ct, c_ccle) = (col("model_id"), col("cancer_type"), col("CCLE_ID"));
    let mut carc: HashSet<String> = HashSet::new();
    let mut ccle: HashMap<String, String> = HashMap::new();
    for x in lines {
        if x.len() <= c_ccle {
            continue;
        }
        if x[c_ct].contains("Carcinoma") {
            carc.insert(x[c_id].clone());
        }
        if !x[c_ccle].is_empty() {
            ccle.insert(x[c_ccle].clone(), x[c_id].clone());
        }
    }
    // RNA of carcinoma lines, all genes; duplicate model columns averaged
    let mut rna: HashMap<String, HashMap<String, f64>> = HashMap::new();
    {
        let f = std::io::BufReader::with_capacity(1 << 22, std::fs::File::open(rna_path)?);
        let mut it = f.lines();
        let ids: Vec<String> = csv_split(&it.next().unwrap()?);
        for _ in 0..3 {
            it.next();
        }
        let keep: Vec<usize> = (2..ids.len()).filter(|&k| carc.contains(&ids[k])).collect();
        let mut ig: HashMap<String, (f64, f64)> = HashMap::new();
        for l in it {
            let x = csv_split(&l?);
            let mut acc: HashMap<String, (f64, f64)> = HashMap::new();
            for &k in &keep {
                if let Ok(v) = x[k].parse::<f64>() {
                    let e = acc.entry(ids[k].clone()).or_default();
                    e.0 += v;
                    e.1 += 1.0;
                }
            }
            if IGC.contains(&x[1].as_str()) {
                for (m, (v, n)) in &acc {
                    let e = ig.entry(m.clone()).or_default();
                    e.0 += v / n;
                    e.1 = 1.0;
                }
            }
            rna.insert(
                x[1].clone(),
                acc.into_iter().map(|(m, (v, n))| (m, v / n)).collect(),
            );
        }
        rna.insert(
            IG.into(),
            ig.into_iter().map(|(m, (v, _))| (m, v)).collect(),
        );
    }
    // ProCan
    let mut procan_p: Prot = HashMap::new();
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
            if !carc.contains(x[1]) {
                continue;
            }
            for k in 2..x.len().min(sym.len()) {
                if let Ok(v) = x[k].parse::<f64>() {
                    if v.is_finite() {
                        procan_p
                            .entry(sym[k].clone())
                            .or_default()
                            .insert(x[1].to_string(), v);
                    }
                }
            }
        }
    }
    add_ig(&mut procan_p);
    // CCLE TMT
    let mut tmt_p: Prot = HashMap::new();
    {
        let mut wb = open_workbook_auto(tmt)?;
        let name = wb
            .sheet_names()
            .iter()
            .find(|n| n.to_lowercase().contains("normalized"))
            .cloned()
            .unwrap();
        let r = wb.worksheet_range(&name)?;
        let mut rows = r.rows();
        let head: Vec<String> = rows.next().unwrap().iter().map(|c| c.to_string()).collect();
        let gcol = head.iter().position(|h| h == "Gene_Symbol").unwrap();
        let cols: Vec<(usize, String)> = head
            .iter()
            .enumerate()
            .filter_map(|(i, h)| {
                let k = h.find("_TenPx")?;
                ccle.get(&h[..k])
                    .filter(|m| carc.contains(*m))
                    .map(|m| (i, m.clone()))
            })
            .collect();
        for row in rows {
            let g = row[gcol].to_string();
            for (i, m) in &cols {
                let v = match &row[*i] {
                    Data::Float(f) => *f,
                    Data::Int(n) => *n as f64,
                    _ => f64::NAN,
                };
                if v.is_finite() {
                    let e = tmt_p.entry(g.clone()).or_default();
                    let cur = e.entry(m.clone()).or_insert(v);
                    if v > *cur {
                        *cur = v;
                    }
                }
            }
        }
    }
    add_ig(&mut tmt_p);
    let mut sm = std::fs::File::create(format!("{odir}/rna_protein_reference.txt"))?;
    let mut wg = std::fs::File::create(format!("{odir}/rna_protein_genes.tsv"))?;
    writeln!(wg, "set\tgene\tlines\trho\trna_sd")?;
    for (set, p) in [("ProCan", &procan_p), ("CCLE_TMT", &tmt_p)] {
        let mut res: Vec<(String, usize, f64, f64)> = Vec::new();
        for (g, pm) in p {
            let Some(rm) = rna.get(g) else { continue };
            let pairs: Vec<(f64, f64)> = pm
                .iter()
                .filter_map(|(m, v)| rm.get(m).map(|r| (*v, (r + 0.01).log2())))
                .collect();
            if pairs.len() < 100 && g != IG {
                continue;
            }
            let x: Vec<f64> = pairs.iter().map(|x| x.0).collect();
            let y: Vec<f64> = pairs.iter().map(|x| x.1).collect();
            let s = sd(&y);
            let rho = if s > 0.0 && sd(&x) > 0.0 {
                pearson(&ranks(&x), &ranks(&y))
            } else {
                f64::NAN
            };
            writeln!(wg, "{set}\t{g}\t{}\t{rho:.4}\t{s:.3}", pairs.len())?;
            res.push((g.clone(), pairs.len(), rho, s));
        }
        let ig = res.iter().find(|x| x.0 == IG).cloned().context("Ig row")?;
        let all: Vec<f64> = res.iter().filter(|x| x.0 != IG).map(|x| x.2).collect();
        let matched: Vec<f64> = res
            .iter()
            .filter(|x| x.0 != IG && x.3 >= 0.75 * ig.3 && x.3 <= 1.33 * ig.3)
            .map(|x| x.2)
            .collect();
        let below = |v: &[f64]| {
            v.iter().filter(|&&r| r.is_finite() && r < ig.2).count() as f64
                / v.iter().filter(|r| r.is_finite()).count().max(1) as f64
        };
        writeln!(
            sm,
            "{set}: Ig constant rho {:.3} over {} carcinoma lines, RNA SD {:.2}",
            ig.2, ig.1, ig.3
        )?;
        writeln!(
            sm,
            "{set}: all genes n {}\tmedian rho {:.3}\t5th pct {:.3}\tIg percentile {:.1}",
            all.len(),
            quantile(&all, 0.5),
            quantile(&all, 0.05),
            100.0 * below(&all)
        )?;
        writeln!(sm, "{set}: RNA-SD-matched genes n {}\tmedian rho {:.3}\t5th pct {:.3}\tIg percentile {:.1}", matched.len(), quantile(&matched, 0.5), quantile(&matched, 0.05), 100.0 * below(&matched))?;
        let named: Vec<String> = NAMED
            .iter()
            .filter_map(|g| {
                res.iter()
                    .find(|x| x.0 == *g)
                    .map(|x| format!("{g} {:.2} (n {})", x.2, x.1))
            })
            .collect();
        writeln!(sm, "{set}: named reference {}", named.join(", "))?;
        let v = if ig.2 < quantile(&matched, 0.05) {
            "NOT TRACKING"
        } else if ig.2 > quantile(&matched, 0.5) {
            "TRACKING"
        } else {
            "INTERMEDIATE"
        };
        writeln!(sm, "VERDICT {set} {v}")?;
    }
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/rna_protein_reference.txt"))?
    );
    Ok(())
}
