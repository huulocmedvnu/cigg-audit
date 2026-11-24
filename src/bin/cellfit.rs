//! cellfit: Amendment 7, Ig constant RNA and protein in cancer cell lines (no plasma cells in culture).
//! usage: cellfit <model_list.csv.gz> <rnaseq_tpm.csv> <ProCan Protein_matrix_averaged.tsv> <CCLE Table_S2.xlsx> <out_dir>
use anyhow::{Context, Result};
use calamine::{open_workbook_auto, Data, Reader};
use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, Read, Write};

const IGC: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGKC", "IGLC1", "IGLC2",
    "IGLC3", "IGLC7",
];
const SERUM: &[&str] = &["ALB", "AHSG", "APOA1"];

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
enum Grp {
    Myeloma,
    BLymphoma,
    Carcinoma,
    Other,
}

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
fn median(mut v: Vec<f64>) -> f64 {
    v.retain(|x| x.is_finite());
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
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
/// Spearman rho and two-sided P (t approximation)
fn spearman(pairs: &[(f64, f64)]) -> (f64, f64, usize) {
    let p: Vec<(f64, f64)> = pairs
        .iter()
        .copied()
        .filter(|(a, b)| a.is_finite() && b.is_finite())
        .collect();
    let n = p.len();
    if n < 5 {
        return (f64::NAN, f64::NAN, n);
    }
    let a = ranks(&p.iter().map(|x| x.0).collect::<Vec<_>>());
    let b = ranks(&p.iter().map(|x| x.1).collect::<Vec<_>>());
    let (ma, mb) = (
        a.iter().sum::<f64>() / n as f64,
        b.iter().sum::<f64>() / n as f64,
    );
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for i in 0..n {
        sab += (a[i] - ma) * (b[i] - mb);
        saa += (a[i] - ma).powi(2);
        sbb += (b[i] - mb).powi(2);
    }
    let r = sab / (saa * sbb).sqrt();
    let t = r * ((n as f64 - 2.0) / (1.0 - r * r).max(1e-12)).sqrt();
    (r, student_p(t.abs(), n as f64 - 2.0), n)
}
/// two-sided P of Student t via the regularised incomplete beta function
fn student_p(t: f64, df: f64) -> f64 {
    let x = df / (df + t * t);
    inc_beta(df / 2.0, 0.5, x)
}
fn ln_gamma(x: f64) -> f64 {
    let c = [
        76.18009172947146,
        -86.50532032941677,
        24.01409824083091,
        -1.231739572450155,
        0.1208650973866179e-2,
        -0.5395239384953e-5,
    ];
    let mut y = x;
    let tmp = x + 5.5 - (x + 0.5) * (x + 5.5).ln();
    let mut ser = 1.000000000190015;
    for ci in c {
        y += 1.0;
        ser += ci / y;
    }
    -tmp + (2.5066282746310005 * ser / x).ln()
}
fn inc_beta(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    let cf = |a: f64, b: f64, x: f64| {
        let (qab, qap, qam) = (a + b, a + 1.0, a - 1.0);
        let (mut c, mut d) = (1.0, 1.0 - qab * x / qap);
        d = 1.0 / if d.abs() < 1e-30 { 1e-30 } else { d };
        let mut h = d;
        for m in 1..300 {
            let m = m as f64;
            let m2 = 2.0 * m;
            let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
            d = 1.0 + aa * d;
            d = 1.0 / if d.abs() < 1e-30 { 1e-30 } else { d };
            c = 1.0 + aa / c;
            c = if c.abs() < 1e-30 { 1e-30 } else { c };
            h *= d * c;
            let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
            d = 1.0 + aa * d;
            d = 1.0 / if d.abs() < 1e-30 { 1e-30 } else { d };
            c = 1.0 + aa / c;
            c = if c.abs() < 1e-30 { 1e-30 } else { c };
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-12 {
                break;
            }
        }
        h
    };
    if x < (a + 1.0) / (a + b + 2.0) {
        bt * cf(a, b, x) / a
    } else {
        1.0 - bt * cf(b, a, 1.0 - x) / b
    }
}

struct Model {
    grp: Grp,
    hepatic: bool,
    ctype: String,
}
/// protein table: model_id -> gene -> log2 intensity (quantified only)
type Prot = HashMap<String, HashMap<String, f64>>;

fn group_of(ct: &str) -> Grp {
    if ct == "Plasma Cell Myeloma" {
        Grp::Myeloma
    } else if ct == "B-Cell Non-Hodgkin's Lymphoma" || ct == "Burkitt's Lymphoma" {
        Grp::BLymphoma
    } else if ct.contains("Carcinoma") {
        Grp::Carcinoma
    } else {
        Grp::Other
    }
}

fn read_procan(path: &str) -> Result<Prot> {
    let f = std::io::BufReader::with_capacity(1 << 22, std::fs::File::open(path)?);
    let mut lines = f.lines();
    let _uni = lines.next().context("procan")??;
    let sym: Vec<String> = lines
        .next()
        .context("procan")??
        .split('\t')
        .map(String::from)
        .collect();
    let _hdr = lines.next();
    let mut out: Prot = HashMap::new();
    for l in lines {
        let l = l?;
        let x: Vec<&str> = l.split('\t').collect();
        let m = out.entry(x[1].to_string()).or_default();
        for k in 2..x.len().min(sym.len()) {
            if let Ok(v) = x[k].parse::<f64>() {
                if v.is_finite() {
                    m.insert(sym[k].clone(), v);
                }
            }
        }
    }
    Ok(out)
}

fn read_ccle_tmt(path: &str, ccle_to_model: &HashMap<String, String>) -> Result<Prot> {
    let mut wb = open_workbook_auto(path)?;
    let name = wb
        .sheet_names()
        .iter()
        .find(|n| n.to_lowercase().contains("normalized"))
        .cloned()
        .unwrap_or_else(|| wb.sheet_names()[1].clone());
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
        .context("Gene_Symbol column")?;
    // sample columns: CCLE name followed by _TenPx<nn>
    let cols: Vec<(usize, String)> = head
        .iter()
        .enumerate()
        .filter_map(|(i, h)| {
            let k = h.find("_TenPx")?;
            ccle_to_model.get(&h[..k]).map(|m| (i, m.clone()))
        })
        .collect();
    eprintln!(
        "CCLE TMT sheet '{name}': {} sample columns mapped of {}",
        cols.len(),
        head.iter().filter(|h| h.contains("_TenPx")).count()
    );
    let mut out: Prot = HashMap::new();
    for row in rows {
        let g = row[gcol].to_string();
        if !(IGC.contains(&g.as_str()) || SERUM.contains(&g.as_str())) {
            continue;
        }
        for (i, m) in &cols {
            let v = match &row[*i] {
                Data::Float(f) => *f,
                Data::Int(n) => *n as f64,
                _ => f64::NAN,
            };
            if v.is_finite() {
                let e = out.entry(m.clone()).or_default();
                // several protein groups per gene: keep the largest
                let cur = e.entry(g.clone()).or_insert(v);
                if v > *cur {
                    *cur = v;
                }
            }
        }
    }
    // lines with no Ig/serum value still count as measured
    for (_, m) in &cols {
        out.entry(m.clone()).or_default();
    }
    Ok(out)
}

/// Ig constant protein of a line: log2 of summed linear intensities of quantified Ig constant genes
fn ig_prot(p: &HashMap<String, f64>) -> f64 {
    let s: f64 = IGC
        .iter()
        .filter_map(|g| p.get(*g))
        .map(|v| 2f64.powf(*v))
        .sum();
    if s > 0.0 {
        s.log2()
    } else {
        f64::NAN
    }
}
fn serum(p: &HashMap<String, f64>) -> f64 {
    let v: Vec<f64> = SERUM.iter().filter_map(|g| p.get(*g)).copied().collect();
    if v.is_empty() {
        f64::NAN
    } else {
        v.iter().sum::<f64>() / v.len() as f64
    }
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
    let (c_id, c_ct, c_tis, c_ccle) = (
        col("model_id"),
        col("cancer_type"),
        col("tissue"),
        col("CCLE_ID"),
    );
    let mut models: HashMap<String, Model> = HashMap::new();
    let mut ccle: HashMap<String, String> = HashMap::new();
    for x in lines {
        if x.len() <= c_ccle {
            continue;
        }
        let ct = x[c_ct].clone();
        models.insert(
            x[c_id].clone(),
            Model {
                grp: group_of(&ct),
                hepatic: ct == "Hepatocellular Carcinoma" || x[c_tis] == "Liver",
                ctype: ct,
            },
        );
        if !x[c_ccle].is_empty() {
            ccle.insert(x[c_ccle].clone(), x[c_id].clone());
        }
    }
    // RNA TPM (wide: 4 header rows, then gene_id, symbol, values per model column); duplicate model columns averaged
    let mut rna: HashMap<String, f64> = HashMap::new();
    {
        let f = std::io::BufReader::with_capacity(1 << 22, std::fs::File::open(rna_path)?);
        let mut it = f.lines();
        let ids: Vec<String> = csv_split(&it.next().unwrap()?);
        for _ in 0..3 {
            it.next();
        }
        let mut acc: HashMap<usize, f64> = HashMap::new();
        for l in it {
            let l = l?;
            let x = csv_split(&l);
            if !IGC.contains(&x[1].as_str()) {
                continue;
            }
            for k in 2..x.len() {
                if let Ok(v) = x[k].parse::<f64>() {
                    *acc.entry(k).or_default() += v;
                }
            }
        }
        let mut per: HashMap<String, Vec<f64>> = HashMap::new();
        for (k, v) in acc {
            per.entry(ids[k].clone()).or_default().push(v);
        }
        for (m, v) in per {
            rna.insert(m, v.iter().sum::<f64>() / v.len() as f64);
        }
    }
    let mut sm = std::fs::File::create(format!("{odir}/cellline_summary.txt"))?;
    let mut wl = std::fs::File::create(format!("{odir}/cellline_lines.tsv"))?;
    writeln!(wl, "set\tmodel_id\tcancer_type\tgroup\tig_rna_tpm\tig_protein_log2\tig_genes_quantified\tserum_log2")?;
    // R1
    let by = |g: Grp| -> Vec<f64> {
        rna.iter()
            .filter(|(m, _)| models.get(*m).map(|x| x.grp == g).unwrap_or(false))
            .map(|(_, v)| *v)
            .collect()
    };
    let (rmy, rbl, rca) = (by(Grp::Myeloma), by(Grp::BLymphoma), by(Grp::Carcinoma));
    let ca10 = rca.iter().filter(|&&v| v >= 10.0).count() as f64 / rca.len().max(1) as f64;
    let (mmy, mca) = (median(rmy.clone()), median(rca.clone()));
    writeln!(sm, "R1 RNA Ig constant TPM: myeloma n {} median {:.0}; B lymphoma n {} median {:.0}; carcinoma n {} median {:.2}, fraction >= 10 TPM {:.3}, >= 100 TPM {:.3}",
        rmy.len(), mmy, rbl.len(), median(rbl), rca.len(), mca, ca10, rca.iter().filter(|&&v| v >= 100.0).count() as f64 / rca.len().max(1) as f64)?;
    let rna_ok = mca < 0.01 * mmy && ca10 < 0.1;
    // every line with RNA-seq (figure input, Amendment 11 E1)
    {
        let mut wr = std::fs::File::create(format!("{odir}/rna_lines.tsv"))?;
        writeln!(wr, "model_id\tcancer_type\tgroup\tig_rna_tpm")?;
        let mut v: Vec<(&String, &f64)> = rna.iter().collect();
        v.sort_by(|a, b| a.0.cmp(b.0));
        for (m, t) in v {
            if let Some(x) = models.get(m) {
                writeln!(wr, "{m}\t{}\t{:?}\t{t:.3}", x.ctype, x.grp)?;
            }
        }
    }
    let mut verdicts = vec![];
    for (set, prot) in [
        ("ProCan", read_procan(procan)?),
        ("CCLE_TMT", read_ccle_tmt(tmt, &ccle)?),
    ] {
        let mut per: BTreeMap<Grp, Vec<(f64, f64, f64, usize)>> = BTreeMap::new();
        for (m, p) in &prot {
            let Some(md) = models.get(m) else { continue };
            let ip = ig_prot(p);
            let nq = IGC.iter().filter(|g| p.contains_key(**g)).count();
            let rv = rna.get(m).copied().unwrap_or(f64::NAN);
            let se = if md.hepatic { f64::NAN } else { serum(p) };
            writeln!(
                wl,
                "{set}\t{m}\t{}\t{:?}\t{rv:.2}\t{ip:.3}\t{nq}\t{se:.3}",
                md.ctype, md.grp
            )?;
            per.entry(md.grp).or_default().push((ip, rv, se, nq));
        }
        for (g, v) in &per {
            let det = v.iter().filter(|x| x.0.is_finite()).count();
            writeln!(sm, "P1 {set} {g:?}\tlines {}\tIg constant protein detected {det} ({:.1}%)\tmedian log2 intensity (detected) {:.2}\tmedian genes quantified {:.0}",
                v.len(), 100.0 * det as f64 / v.len() as f64, median(v.iter().map(|x| x.0).collect()), median(v.iter().map(|x| x.3 as f64).collect()))?;
        }
        let ca = per.get(&Grp::Carcinoma).cloned().unwrap_or_default();
        let my = per.get(&Grp::Myeloma).cloned().unwrap_or_default();
        let gap =
            median(my.iter().map(|x| x.0).collect()) - median(ca.iter().map(|x| x.0).collect());
        let (r_rna, p_rna, n_rna) = spearman(
            &ca.iter()
                .map(|x| (x.0, (x.1 + 0.01).log2()))
                .collect::<Vec<_>>(),
        );
        let (r_se, p_se, n_se) = spearman(&ca.iter().map(|x| (x.0, x.2)).collect::<Vec<_>>());
        writeln!(
            sm,
            "P1 {set} myeloma - carcinoma median Ig protein (detected lines) {gap:.2} log2"
        )?;
        writeln!(sm, "P2 {set} carcinoma: Spearman Ig protein vs Ig RNA {r_rna:.3} (P {p_rna:.2e}, n {n_rna}); vs serum index {r_se:.3} (P {p_se:.2e}, n {n_se})")?;
        let prot_ok = gap >= 6.6 || !(r_rna >= 0.2);
        let v = if rna_ok && prot_ok {
            "NO INTRINSIC IG IN CARCINOMA LINES"
        } else if ca10 >= 0.3 && r_rna >= 0.3 && p_rna < 1e-3 {
            "INTRINSIC-SUPPORTED"
        } else {
            "INCONCLUSIVE"
        };
        writeln!(sm, "VERDICT {set} {v}")?;
        verdicts.push(v);
    }
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/cellline_summary.txt"))?
    );
    Ok(())
}
