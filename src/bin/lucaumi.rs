//! lucaumi: Amendment 11 E5 (exploratory), dispersion of UMIs per cell in malignant and T/NK cells of LuCA.
//! usage: lucaumi <igcell prefix> <out_dir>
use anyhow::Result;
use cigg::{classify, Class};
use std::collections::BTreeMap;
use std::io::{BufRead, Read, Write};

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

fn sd(v: &[f64]) -> f64 {
    let n = v.len() as f64;
    let m = v.iter().sum::<f64>() / n;
    (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1.0)).sqrt()
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (pre, odir) = (&a[1], &a[2]);
    std::fs::create_dir_all(odir)?;
    let np = std::fs::read_to_string(format!("{pre}.genes.txt"))?
        .lines()
        .count();
    let mut raw = Vec::new();
    std::fs::File::open(format!("{pre}.cells.bin"))?.read_to_end(&mut raw)?;
    let n: Vec<u32> = raw
        .chunks_exact(4 + 2 * np)
        .map(|r| u32::from_le_bytes(r[0..4].try_into().unwrap()))
        .collect();
    let gz = flate2::read::GzDecoder::new(std::fs::File::open(format!("{pre}.obs.tsv.gz"))?);
    let mut lines = std::io::BufReader::new(gz).lines();
    let head: Vec<String> = lines
        .next()
        .unwrap()?
        .split('\t')
        .map(String::from)
        .collect();
    let col = |s: &str| head.iter().position(|x| x == s);
    let (c_ct, c_samp, c_don, c_prim) = (
        col("cell_type").unwrap(),
        col("sample"),
        col("donor_id").unwrap(),
        col("is_primary_data"),
    );
    // sample -> (malignant log2 UMI, T/NK log2 UMI, plasma count)
    let mut samp: BTreeMap<String, (Vec<f64>, Vec<f64>, usize)> = BTreeMap::new();
    for (i, l) in lines.enumerate() {
        let l = l?;
        let x: Vec<&str> = l.split('\t').collect();
        if let Some(p) = c_prim {
            if !matches!(x[p], "true" | "True" | "1") {
                continue;
            }
        }
        if n[i] == 0 {
            continue;
        }
        let s = samp
            .entry(format!(
                "{}|{}",
                x[c_don],
                c_samp.map(|c| x[c]).unwrap_or("")
            ))
            .or_default();
        let u = (n[i] as f64).log2();
        if x[c_ct] == "malignant cell" {
            s.0.push(u);
        } else {
            match classify(x[c_ct]) {
                Class::Tnk => s.1.push(u),
                Class::Plasma => s.2 += 1,
                _ => {}
            }
        }
    }
    let mut w = std::fs::File::create(format!("{odir}/luca_umi_samples.tsv"))?;
    writeln!(
        w,
        "sample\tn_mal\tn_tnk\tsd_log2_umi_mal\tsd_log2_umi_tnk\tfrac_mal_below_tnk_median"
    )?;
    let (mut sm_, mut st, mut fb) = (vec![], vec![], vec![]);
    for (k, (m, t, pc)) in &samp {
        if m.len() < 50 || t.len() < 50 || *pc < 10 {
            continue;
        }
        let tm = median(t.clone());
        let f = m.iter().filter(|&&u| u < tm).count() as f64 / m.len() as f64;
        let (a, b) = (sd(m), sd(t));
        writeln!(w, "{k}\t{}\t{}\t{a:.3}\t{b:.3}\t{f:.3}", m.len(), t.len())?;
        sm_.push(a);
        st.push(b);
        fb.push(f);
    }
    let ratio: Vec<f64> = sm_.iter().zip(&st).map(|(a, b)| a / b).collect();
    let wider = ratio.iter().filter(|r| **r > 1.0).count();
    let mut s = std::fs::File::create(format!("{odir}/luca_umi_summary.txt"))?;
    writeln!(
        s,
        "samples {} (>= 50 malignant, >= 50 T/NK, >= 10 plasma cells)",
        sm_.len()
    )?;
    writeln!(s, "median SD of log2 UMI per cell: malignant {:.2}, T/NK {:.2}; median ratio {:.2}; malignant wider in {wider}/{}", median(sm_.clone()), median(st.clone()), median(ratio.clone()), ratio.len())?;
    writeln!(
        s,
        "median fraction of malignant cells below the T/NK median UMI {:.2}",
        median(fb)
    )?;
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/luca_umi_summary.txt"))?
    );
    Ok(())
}
