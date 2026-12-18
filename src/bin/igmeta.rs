//! igmeta: Amendment 3 analyses on igcell output (per-gene Ig-high definition, CD274, metastasis contrast).
//! usage: igmeta <prefix> <out_dir>
use anyhow::Result;
use cigg::{classify, Class};
use std::collections::BTreeMap;
use std::io::{BufRead, Read, Write};

const DEF4: &[&str] = &["IGHG4", "IGHG1", "IGHA1", "IGHG2"];
const IGC: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGKC", "IGLC1", "IGLC2",
    "IGLC3", "IGLC7",
];
const PM: &[&str] = &["JCHAIN", "MZB1", "DERL3", "TNFRSF17"];

struct Cell {
    n: u32,
    c: Vec<u32>,
}
#[derive(Default)]
struct Samp {
    group: String,
    stage: String,
    histo: String,
    assay: String,
    mal: Vec<usize>,
    tnk: Vec<usize>,
    pc: Vec<usize>,
    tot: u64,
}

/// binomial GLM (logit) on aggregated counts by IRLS; returns coefficients
fn logit_glm(x: &[Vec<f64>], y: &[f64], n: &[f64]) -> Vec<f64> {
    let p = x[0].len();
    let mut b = vec![0.0; p];
    for _ in 0..50 {
        let mut xtwx = vec![vec![0.0; p]; p];
        let mut xtwz = vec![0.0; p];
        for i in 0..x.len() {
            let eta: f64 = (0..p).map(|j| x[i][j] * b[j]).sum();
            let mu = 1.0 / (1.0 + (-eta).exp());
            let w = (n[i] * mu * (1.0 - mu)).max(1e-9);
            let z = eta + (y[i] - n[i] * mu) / w;
            for j in 0..p {
                xtwz[j] += x[i][j] * w * z;
                for k in 0..p {
                    xtwx[j][k] += x[i][j] * w * x[i][k];
                }
            }
        }
        // solve by Gaussian elimination with ridge 1e-8
        let mut m = xtwx.clone();
        let mut r = xtwz.clone();
        for j in 0..p {
            m[j][j] += 1e-8;
        }
        for c in 0..p {
            let piv = (c..p)
                .max_by(|&a, &bb| m[a][c].abs().partial_cmp(&m[bb][c].abs()).unwrap())
                .unwrap();
            m.swap(c, piv);
            r.swap(c, piv);
            for rr in 0..p {
                if rr != c {
                    let fct = m[rr][c] / m[c][c];
                    for k in c..p {
                        m[rr][k] -= fct * m[c][k];
                    }
                    r[rr] -= fct * r[c];
                }
            }
        }
        let nb: Vec<f64> = (0..p).map(|j| r[j] / m[j][j]).collect();
        let d: f64 = nb.iter().zip(&b).map(|(a, c)| (a - c).abs()).sum();
        b = nb;
        if d < 1e-9 {
            break;
        }
    }
    b
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (pre, odir) = (&a[1], &a[2]);
    std::fs::create_dir_all(odir)?;
    let genes: Vec<String> = std::fs::read_to_string(format!("{pre}.genes.txt"))?
        .lines()
        .map(String::from)
        .collect();
    let gi = |g: &str| genes.iter().position(|x| x == g).unwrap();
    let np = genes.len();
    let mut raw = Vec::new();
    std::fs::File::open(format!("{pre}.cells.bin"))?.read_to_end(&mut raw)?;
    let rs = 4 + 4 * np;
    let cells: Vec<Cell> = raw
        .chunks_exact(rs)
        .map(|r| Cell {
            n: u32::from_le_bytes(r[0..4].try_into().unwrap()),
            c: (0..np)
                .map(|k| u32::from_le_bytes(r[4 + 4 * k..8 + 4 * k].try_into().unwrap()))
                .collect(),
        })
        .collect();
    let gz = flate2::read::GzDecoder::new(std::fs::File::open(format!("{pre}.obs.tsv.gz"))?);
    let mut lines = std::io::BufReader::new(gz).lines();
    let head: Vec<String> = lines
        .next()
        .unwrap()?
        .split('\t')
        .map(String::from)
        .collect();
    let col = |n: &str| head.iter().position(|x| x == n);
    let (c_ct, c_samp, c_don, c_orig, c_tis, c_prim) = (
        col("cell_type").unwrap(),
        col("sample"),
        col("donor_id").unwrap(),
        col("origin"),
        col("tissue").unwrap(),
        col("is_primary_data"),
    );
    let c_stage = col("uicc_stage").or(col("tumor_stage"));
    let c_dis = col("disease").unwrap();
    let c_assay = col("assay").unwrap();
    eprintln!("obs columns: {:?}", head);
    let mut samp: BTreeMap<String, Samp> = BTreeMap::new();
    let mut origin_counts: BTreeMap<String, usize> = BTreeMap::new();
    for (i, l) in lines.enumerate() {
        let l = l?;
        let x: Vec<&str> = l.split('\t').collect();
        if let Some(p) = c_prim {
            if x[p] != "true" && x[p] != "True" && x[p] != "1" {
                continue;
            }
        }
        let key = format!("{}|{}", x[c_don], c_samp.map(|c| x[c]).unwrap_or(""));
        let orig = c_orig.map(|c| x[c]).unwrap_or("NA");
        let tis = x[c_tis];
        let s = samp.entry(key).or_default();
        if s.group.is_empty() {
            let g = if orig.contains("metastasis") {
                if tis.contains("lymph") {
                    "LN_metastasis"
                } else {
                    "other_metastasis"
                }
            } else if orig.contains("primary") {
                "primary"
            } else if orig.contains("normal") {
                "normal"
            } else {
                "other"
            };
            s.group = g.into();
            *origin_counts.entry(format!("{orig} | {tis}")).or_default() += 1;
            s.stage = c_stage.map(|c| x[c].to_string()).unwrap_or_default();
            s.histo = x[c_dis].to_string();
            s.assay = x[c_assay].to_string();
        }
        s.tot += cells[i].n as u64;
        let ct = x[c_ct];
        if ct == "malignant cell" {
            s.mal.push(i);
        } else {
            match classify(ct, x[c_dis]) {
                Class::Tnk => s.tnk.push(i),
                Class::Plasma => s.pc.push(i),
                _ => {}
            }
        }
    }
    let sumg = |c: &Cell, gs: &[&str]| -> f64 { gs.iter().map(|g| c.c[gi(g)] as f64).sum() };
    let mut sm = std::fs::File::create(format!("{odir}/meta_summary.txt"))?;
    writeln!(
        sm,
        "sample groups (origin | tissue -> samples): {:?}",
        origin_counts
    )?;
    let ev: Vec<&String> = samp
        .iter()
        .filter(|(_, s)| s.mal.len() >= 50 && s.tnk.len() >= 50 && s.pc.len() >= 10)
        .map(|(k, _)| k)
        .collect();
    writeln!(sm, "evaluable samples {}", ev.len())?;
    let amb =
        |s: &Samp| s.pc.iter().map(|&i| sumg(&cells[i], IGC)).sum::<f64>() / s.tot.max(1) as f64;
    // G1: definitions
    let defs: Vec<(String, Vec<&str>)> = std::iter::once(("DEF4".to_string(), DEF4.to_vec()))
        .chain(
            ["IGHG4", "IGHG1", "IGHA1", "IGHG2", "IGKC"]
                .iter()
                .map(|g| (g.to_string(), vec![*g])),
        )
        .collect();
    let mut wt = std::fs::File::create(format!("{odir}/meta_samples.tsv"))?;
    writeln!(wt, "def\tthr\tsample\tgroup\tstage\thisto\tn_mal\tA\tfrac_mal\tfrac_tnk\tR\tL\tcd274_mal_log2\tcd274_tnk_log2")?;
    for (dn, gs) in &defs {
        for thr in [300.0, 1000.0, 3000.0] {
            let high = |i: usize| {
                let c = &cells[i];
                c.n > 0
                    && gs
                        .iter()
                        .any(|g| c.c[gi(g)] as f64 * 1e6 / c.n as f64 >= thr)
            };
            let (mut xa, mut yf, mut rr, mut ll, mut cdm, mut cdt) =
                (vec![], vec![], vec![], vec![], vec![], vec![]);
            for k in &ev {
                let s = &samp[*k];
                let a_ = amb(s);
                let fm = s.mal.iter().filter(|&&i| high(i)).count() as f64 / s.mal.len() as f64;
                let ft = s.tnk.iter().filter(|&&i| high(i)).count() as f64 / s.tnk.len() as f64;
                let mut ns: Vec<u32> = s.mal.iter().chain(&s.tnk).map(|&i| cells[i].n).collect();
                ns.sort();
                let q = [ns[ns.len() / 4], ns[ns.len() / 2], ns[3 * ns.len() / 4]];
                let bin = |n: u32| q.iter().filter(|&&b| n > b).count();
                let (mut num, mut wsum) = (0.0, 0.0);
                // CD274 contrast within class and bin: log2(det in Ig-high / det in Ig-low)
                let cd = gi("CD274");
                let cdcon = |v: &Vec<usize>| -> f64 {
                    let (mut nn, mut ww) = (0.0, 0.0);
                    for b in 0..4 {
                        let h: Vec<_> = v
                            .iter()
                            .filter(|&&i| bin(cells[i].n) == b && high(i))
                            .collect();
                        let lo: Vec<_> = v
                            .iter()
                            .filter(|&&i| bin(cells[i].n) == b && !high(i))
                            .collect();
                        if h.len() < 10 || lo.len() < 10 {
                            continue;
                        }
                        let ph = (h.iter().filter(|&&&i| cells[i].c[cd] > 0).count() as f64 + 0.5)
                            / (h.len() as f64 + 1.0);
                        let pl = (lo.iter().filter(|&&&i| cells[i].c[cd] > 0).count() as f64 + 0.5)
                            / (lo.len() as f64 + 1.0);
                        let w = h.len().min(lo.len()) as f64;
                        nn += w * (ph / pl).log2();
                        ww += w;
                    }
                    if ww > 0.0 {
                        nn / ww
                    } else {
                        f64::NAN
                    }
                };
                for b in 0..4 {
                    let m: Vec<_> = s.mal.iter().filter(|&&i| bin(cells[i].n) == b).collect();
                    let t: Vec<_> = s.tnk.iter().filter(|&&i| bin(cells[i].n) == b).collect();
                    if m.len() < 10 || t.len() < 10 {
                        continue;
                    }
                    let pm = (m.iter().filter(|&&&i| high(i)).count() as f64 + 0.5)
                        / (m.len() as f64 + 1.0);
                    let pt = (t.iter().filter(|&&&i| high(i)).count() as f64 + 0.5)
                        / (t.len() as f64 + 1.0);
                    let w = m.len().min(t.len()) as f64;
                    num += w * (pm / pt).log2();
                    wsum += w;
                }
                let r = if wsum > 0.0 { num / wsum } else { f64::NAN };
                let hm: Vec<usize> = s.mal.iter().copied().filter(|&i| high(i)).collect();
                let q2 = cigg::marker_ratio;
                let pci: f64 = s.pc.iter().map(|&i| sumg(&cells[i], IGC)).sum();
                let pcp: f64 = s.pc.iter().map(|&i| sumg(&cells[i], PM)).sum();
                let l = if hm.len() >= 5 {
                    (q2(
                        hm.iter().map(|&i| sumg(&cells[i], IGC)).sum(),
                        hm.iter().map(|&i| sumg(&cells[i], PM)).sum(),
                    ) / q2(pci, pcp))
                    .log2()
                } else {
                    f64::NAN
                };
                let (c1, c2) = (cdcon(&s.mal), cdcon(&s.tnk));
                writeln!(wt, "{dn}\t{thr}\t{k}\t{}\t{}\t{}\t{}\t{:.3e}\t{:.4}\t{:.4}\t{:.3}\t{:.3}\t{:.3}\t{:.3}", s.group, s.stage, s.histo, s.mal.len(), a_, fm, ft, r, l, c1, c2)?;
                xa.push(a_);
                yf.push(fm);
                rr.push(r);
                ll.push(l);
                cdm.push(c1);
                cdt.push(c2);
            }
            let rho = cigg::spearman_rho(&xa, &yf);
            let nx = xa.len() as f64;
            let p = cigg::erfc((rho * ((nx - 2.0) / (1.0 - rho * rho)).sqrt()).abs() / 2f64.sqrt());
            let (mr, ml) = (cigg::median(rr), cigg::median(ll));
            let v = if rho > 0.5 && p < 0.001 && mr.abs() <= 1.0 && ml.abs() <= 1.0 {
                "AMBIENT-EXPLAINED"
            } else if mr > 2.0 && ml > 2.0 {
                "INTRINSIC"
            } else {
                "INCONCLUSIVE"
            };
            writeln!(sm, "G1 {dn} thr {thr}\tn {}\trho {rho:.3}\tmedian R {mr:.2}\tmedian L {ml:.2}\tmedian frac mal {:.3} T {:.3}\tCD274 Ig-high/low log2 mal {:.2} T/NK {:.2}\t{v}",
                ev.len(), cigg::median(yf.clone()), f64::NAN, cigg::median(cdm), cigg::median(cdt))?;
        }
    }
    // M1 metastasis model with DEF4 thr 1000
    let thr = 1000.0;
    let high = |i: usize| {
        let c = &cells[i];
        c.n > 0
            && DEF4
                .iter()
                .any(|g| c.c[gi(g)] as f64 * 1e6 / c.n as f64 >= thr)
    };
    let groups = ["LN_metastasis", "other_metastasis", "normal"];
    let mut xs1 = vec![];
    let mut xs2 = vec![];
    let (mut ys, mut ns) = (vec![], vec![]);
    let mut gsum: BTreeMap<String, (usize, f64, f64, f64)> = BTreeMap::new();
    for k in &ev {
        let s = &samp[*k];
        if s.group == "other" {
            continue;
        }
        let y = s.mal.iter().filter(|&&i| high(i)).count() as f64;
        let n = s.mal.len() as f64;
        let ft =
            (s.tnk.iter().filter(|&&i| high(i)).count() as f64 + 0.5) / (s.tnk.len() as f64 + 1.0);
        let d: Vec<f64> = groups
            .iter()
            .map(|g| (s.group == *g) as u8 as f64)
            .collect();
        let mut x1 = vec![1.0];
        x1.extend(&d);
        let mut x2 = x1.clone();
        x2.push(amb(s).max(1e-7).log10());
        x2.push((ft / (1.0 - ft)).ln());
        xs1.push(x1);
        xs2.push(x2);
        ys.push(y);
        ns.push(n);
        let e = gsum.entry(s.group.clone()).or_default();
        e.0 += 1;
        e.1 += y / n;
        e.2 += ft;
        e.3 += amb(s);
    }
    for (g, (c, fm, ft, a_)) in &gsum {
        writeln!(
            sm,
            "M1 group {g}\tsamples {c}\tmean frac mal {:.3}\tmean frac T/NK {:.3}\tmean A {:.2e}",
            fm / *c as f64,
            ft / *c as f64,
            a_ / *c as f64
        )?;
    }
    if xs1.len() > 10 {
        let b1 = logit_glm(&xs1, &ys, &ns);
        let b2 = logit_glm(&xs2, &ys, &ns);
        for (j, g) in groups.iter().enumerate() {
            let shrink = 1.0 - b2[j + 1].abs() / b1[j + 1].abs().max(1e-12);
            writeln!(
                sm,
                "M1 {g} vs primary: logOR unadjusted {:.3}, adjusted {:.3} (shrink {:.0}%)",
                b1[j + 1],
                b2[j + 1],
                100.0 * shrink
            )?;
        }
        writeln!(
            sm,
            "M1 covariates: log10 A {:.3}, logit T/NK Ig-high {:.3}",
            b2[4], b2[5]
        )?;
    }
    // M1 by platform: intervals from resampling whole samples within each group (exploratory)
    for (name, keep10x) in [("all platforms", false), ("10x only", true)] {
        let rows: Vec<(usize, f64, f64, f64, f64)> = ev
            .iter()
            .filter_map(|k| {
                let s = &samp[*k];
                let g = match s.group.as_str() {
                    "primary" => 0,
                    "LN_metastasis" => 1,
                    "other_metastasis" => 2,
                    "normal" => 3,
                    _ => return None,
                };
                if keep10x && !s.assay.starts_with("10x") {
                    return None;
                }
                let y = s.mal.iter().filter(|&&i| high(i)).count() as f64;
                let ft = (s.tnk.iter().filter(|&&i| high(i)).count() as f64 + 0.5)
                    / (s.tnk.len() as f64 + 1.0);
                Some((
                    g,
                    y,
                    s.mal.len() as f64,
                    amb(s).max(1e-7).log10(),
                    (ft / (1.0 - ft)).ln(),
                ))
            })
            .collect();
        let by: Vec<Vec<usize>> = (0..4)
            .map(|g| (0..rows.len()).filter(|&i| rows[i].0 == g).collect())
            .collect();
        let fit = |ix: &[usize]| -> (f64, f64) {
            let here: Vec<usize> = (1..4).filter(|&g| !by[g].is_empty()).collect();
            let design = |adj: bool| -> Vec<Vec<f64>> {
                ix.iter()
                    .map(|&i| {
                        let r = &rows[i];
                        let mut x = vec![1.0];
                        x.extend(here.iter().map(|&g| (r.0 == g) as u8 as f64));
                        if adj {
                            x.extend([r.3, r.4]);
                        }
                        x
                    })
                    .collect()
            };
            let y: Vec<f64> = ix.iter().map(|&i| rows[i].1).collect();
            let n: Vec<f64> = ix.iter().map(|&i| rows[i].2).collect();
            (
                logit_glm(&design(false), &y, &n)[1],
                logit_glm(&design(true), &y, &n)[1],
            )
        };
        if by[1].is_empty() {
            continue;
        }
        let all: Vec<usize> = (0..rows.len()).collect();
        let (u, a_) = fit(&all);
        let mut rng: u64 = 0x9E3779B97F4A7C15;
        let mut next = || {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            rng
        };
        let mut bs: Vec<(f64, f64)> = vec![];
        for _ in 0..2000 {
            let ix: Vec<usize> = by
                .iter()
                .flat_map(|v| {
                    (0..v.len())
                        .map(|_| v[(next() % v.len() as u64) as usize])
                        .collect::<Vec<_>>()
                })
                .collect();
            // no Ig-high cell in any drawn lymph node sample: the odds ratio is not defined
            if ix.iter().all(|&i| rows[i].0 != 1 || rows[i].1 == 0.0) {
                bs.push((f64::NEG_INFINITY, f64::NEG_INFINITY));
                continue;
            }
            bs.push(fit(&ix));
        }
        let ci = |v: Vec<f64>| {
            let mut v = v;
            v.sort_by(|a, b| a.total_cmp(b));
            (
                v[(0.025 * v.len() as f64) as usize],
                v[(0.975 * v.len() as f64) as usize],
            )
        };
        let (cu, ca) = (
            ci(bs.iter().map(|b| b.0).collect()),
            ci(bs.iter().map(|b| b.1).collect()),
        );
        let ln: Vec<String> = by[1]
            .iter()
            .map(|&i| format!("{}/{}", rows[i].1, rows[i].2))
            .collect();
        writeln!(
            sm,
            "M1 sensitivity {name}: samples {} (lymph node {}), Ig-high malignant cells per lymph node sample {:?}, logOR unadjusted {u:.3} [{:.2}, {:.2}], adjusted {a_:.3} [{:.2}, {:.2}], shrink {:.0}%",
            rows.len(), by[1].len(), ln, cu.0, cu.1, ca.0, ca.1, 100.0 * (1.0 - a_.abs() / u.abs())
        )?;
    }
    writeln!(
        sm,
        "lymph node samples: {:?}",
        ev.iter()
            .filter(|k| samp[**k].group == "LN_metastasis")
            .map(|k| format!("{k} {}", samp[*k].assay))
            .collect::<Vec<_>>()
    )?;
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/meta_summary.txt"))?
    );
    Ok(())
}
