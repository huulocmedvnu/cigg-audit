//! igdoublet: Amendment 5 doublet tests in LuCA on igcell output.
//! usage: igdoublet <prefix> <out_dir>
use anyhow::Result;
use cigg::{classify, Class};
use std::collections::BTreeMap;
use std::io::{BufRead, Read, Write};

const IGC: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGKC", "IGLC1", "IGLC2",
    "IGLC3", "IGLC7",
];

#[derive(Default)]
struct Samp {
    mal: Vec<usize>,
    tnk: Vec<usize>,
    pc: Vec<usize>,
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

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (pre, odir) = (&a[1], &a[2]);
    std::fs::create_dir_all(odir)?;
    let genes: Vec<String> = std::fs::read_to_string(format!("{pre}.genes.txt"))?
        .lines()
        .map(String::from)
        .collect();
    let np = genes.len();
    let igk: Vec<usize> = IGC
        .iter()
        .map(|g| genes.iter().position(|x| x == g).unwrap())
        .collect();
    let mut raw = Vec::new();
    std::fs::File::open(format!("{pre}.cells.bin"))?.read_to_end(&mut raw)?;
    let rs = 4 + 2 * np;
    let (n, ig): (Vec<u32>, Vec<f64>) = raw
        .chunks_exact(rs)
        .map(|r| {
            let n = u32::from_le_bytes(r[0..4].try_into().unwrap());
            let ig: f64 = igk
                .iter()
                .map(|&k| u16::from_le_bytes([r[4 + 2 * k], r[5 + 2 * k]]) as f64)
                .sum();
            (n, ig)
        })
        .unzip();
    let gz = flate2::read::GzDecoder::new(std::fs::File::open(format!("{pre}.obs.tsv.gz"))?);
    let mut lines = std::io::BufReader::new(gz).lines();
    let head: Vec<String> = lines
        .next()
        .unwrap()?
        .split('\t')
        .map(String::from)
        .collect();
    let col = |s: &str| head.iter().position(|x| x == s);
    let (c_ct, c_samp, c_don, c_prim, c_dbl) = (
        col("cell_type").unwrap(),
        col("sample"),
        col("donor_id").unwrap(),
        col("is_primary_data"),
        col("doublet_status"),
    );
    let mut samp: BTreeMap<String, Samp> = BTreeMap::new();
    let mut dbl = vec![None; n.len()];
    let mut dbl_levels: BTreeMap<String, usize> = BTreeMap::new();
    for (i, l) in lines.enumerate() {
        let l = l?;
        let x: Vec<&str> = l.split('\t').collect();
        if let Some(p) = c_prim {
            if x[p] != "true" && x[p] != "True" && x[p] != "1" {
                continue;
            }
        }
        if let Some(c) = c_dbl {
            *dbl_levels.entry(x[c].to_string()).or_default() += 1;
            dbl[i] = Some(x[c].to_lowercase().contains("doublet"));
        }
        let s = samp
            .entry(format!(
                "{}|{}",
                x[c_don],
                c_samp.map(|c| x[c]).unwrap_or("")
            ))
            .or_default();
        if x[c_ct] == "malignant cell" {
            s.mal.push(i);
        } else {
            match classify(x[c_ct]) {
                Class::Tnk => s.tnk.push(i),
                Class::Plasma => s.pc.push(i),
                _ => {}
            }
        }
    }
    let high = |i: usize| n[i] > 0 && ig[i] * 1e6 / n[i] as f64 >= 1000.0;
    let mut sm = std::fs::File::create(format!("{odir}/doublet_summary.txt"))?;
    let mut wt = std::fs::File::create(format!("{odir}/doublet_samples.tsv"))?;
    writeln!(wt, "sample\tn_mal\tn_mal_high\tD1_mal\tD1_tnk\tD2\tpc_median_ig\thigh_median_ig\tdbl_high\tdbl_low")?;
    let (mut d1m, mut d1t, mut d2, mut dh, mut dl) = (vec![], vec![], vec![], vec![], vec![]);
    let d1 = |v: &[usize]| -> f64 {
        let h: Vec<f64> = v
            .iter()
            .filter(|&&i| high(i))
            .map(|&i| n[i] as f64)
            .collect();
        let lo: Vec<f64> = v
            .iter()
            .filter(|&&i| !high(i))
            .map(|&i| n[i] as f64)
            .collect();
        if h.len() < 5 || lo.len() < 5 {
            f64::NAN
        } else {
            (median(h) / median(lo)).log2()
        }
    };
    let rate = |v: &[usize], hi: bool| -> f64 {
        let f: Vec<bool> = v
            .iter()
            .filter(|&&i| high(i) == hi)
            .filter_map(|&i| dbl[i])
            .collect();
        if f.len() < 5 {
            f64::NAN
        } else {
            f.iter().filter(|&&x| x).count() as f64 / f.len() as f64
        }
    };
    let mut nev = 0;
    for (k, s) in &samp {
        if s.mal.len() < 50 || s.tnk.len() < 50 || s.pc.len() < 10 {
            continue;
        }
        nev += 1;
        let pcm = median(s.pc.iter().map(|&i| ig[i]).collect());
        let hm: Vec<usize> = s.mal.iter().copied().filter(|&i| high(i)).collect();
        let x2 = if hm.len() >= 5 {
            hm.iter().filter(|&&i| ig[i] >= 0.1 * pcm).count() as f64 / hm.len() as f64
        } else {
            f64::NAN
        };
        let (a1, b1) = (d1(&s.mal), d1(&s.tnk));
        let (rh, rl) = (rate(&s.mal, true), rate(&s.mal, false));
        writeln!(
            wt,
            "{k}\t{}\t{}\t{a1:.3}\t{b1:.3}\t{x2:.3}\t{pcm:.0}\t{:.0}\t{rh:.3}\t{rl:.3}",
            s.mal.len(),
            hm.len(),
            median(hm.iter().map(|&i| ig[i]).collect())
        )?;
        d1m.push(a1);
        d1t.push(b1);
        d2.push(x2);
        dh.push(rh);
        dl.push(rl);
    }
    let (m1, t1, m2) = (median(d1m.clone()), median(d1t.clone()), median(d2.clone()));
    let paired: Vec<f64> = d1m.iter().zip(&d1t).map(|(a, b)| a - b).collect();
    writeln!(
        sm,
        "evaluable samples {nev} (with >= 5 Ig-high malignant cells: {})",
        d2.iter().filter(|x| x.is_finite()).count()
    )?;
    writeln!(sm, "D1 median log2 UMI ratio Ig-high/Ig-low: malignant {m1:.2}, T/NK {t1:.2}, paired difference {:.2}", median(paired))?;
    writeln!(
        sm,
        "D2 median fraction of Ig-high malignant cells with Ig >= 10% of plasma median: {m2:.3}"
    )?;
    writeln!(sm, "doublet_status levels {:?}", dbl_levels)?;
    writeln!(sm, "exploratory: author doublet call rate Ig-high {:.3} vs Ig-low {:.3} malignant (sample medians)", median(dh), median(dl))?;
    let v = if m2 >= 0.5 && m1 >= 0.5 {
        "DOUBLET-DOMINANT"
    } else if m2 <= 0.1 && (m1 - t1).abs() <= 0.5 {
        "AMBIENT-CONSISTENT"
    } else {
        "MIXED"
    };
    writeln!(sm, "VERDICT {v}")?;
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/doublet_summary.txt"))?
    );
    Ok(())
}
