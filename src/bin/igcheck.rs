//! igcheck: Amendment 5 atlas analyses on igx outputs.
//! P1 in-silico positive control (intrinsic Ig added to epithelial cells), N1 nucleus vs cell suspensions.
//! usage: igcheck <x_dir> <datasets.tsv> <out_dir>
use anyhow::Result;
use cigg::{classify, coarse_tissue, Agg, Class, IGC, PLASMA};
use std::collections::{BTreeMap, HashMap};
use std::io::Write;

const CLASSES: [Class; 5] = [Class::Epi, Class::Tnk, Class::Fib, Class::Endo, Class::Mye];
const MULT: [f64; 6] = [0.0, 0.3, 1.0, 3.0, 10.0, 30.0];

struct Sample {
    ds: String,
    tissue: String,
    nucleus: bool,
    cls: BTreeMap<Class, Agg>,
    tot: u64,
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
fn cosine(a: &[f64], b: &[f64]) -> f64 {
    let (mut ab, mut aa, mut bb) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        ab += x * y;
        aa += x * x;
        bb += y * y;
    }
    if aa == 0.0 || bb == 0.0 {
        f64::NAN
    } else {
        ab / (aa * bb).sqrt()
    }
}
/// OLS slope with group fixed effects (as in igamb); returns (b, se)
fn fe_slope(pts: &[(String, f64, f64)]) -> (f64, f64) {
    let mut g: HashMap<&str, (f64, f64, f64)> = HashMap::new();
    for (k, x, y) in pts {
        let e = g.entry(k.as_str()).or_default();
        e.0 += x;
        e.1 += y;
        e.2 += 1.0;
    }
    let dm: Vec<(f64, f64)> = pts
        .iter()
        .map(|(k, x, y)| {
            let e = g[k.as_str()];
            (x - e.0 / e.2, y - e.1 / e.2)
        })
        .collect();
    let sxy: f64 = dm.iter().map(|(x, y)| x * y).sum();
    let sxx: f64 = dm.iter().map(|(x, _)| x * x).sum();
    let b = sxy / sxx;
    let rss: f64 = dm.iter().map(|(x, y)| (y - b * x).powi(2)).sum();
    let df = pts.len() as f64 - g.len() as f64 - 1.0;
    (
        b,
        if df > 0.0 {
            (rss / df / sxx).sqrt()
        } else {
            f64::NAN
        },
    )
}
/// two-sided Mann-Whitney test, normal approximation with tie correction; returns (U / (n1 n2), P)
fn mann_whitney(a: &[f64], b: &[f64]) -> (f64, f64) {
    let mut v: Vec<(f64, usize)> = a
        .iter()
        .map(|&x| (x, 0))
        .chain(b.iter().map(|&x| (x, 1)))
        .collect();
    v.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
    let n = v.len();
    let mut r = vec![0.0; n];
    let mut tie = 0.0;
    let mut i = 0;
    while i < n {
        let mut j = i;
        while j + 1 < n && v[j + 1].0 == v[i].0 {
            j += 1;
        }
        let t = (j - i + 1) as f64;
        tie += t * t * t - t;
        for k in i..=j {
            r[k] = (i + j) as f64 / 2.0 + 1.0;
        }
        i = j + 1;
    }
    let (n1, n2) = (a.len() as f64, b.len() as f64);
    let r1: f64 = (0..n).filter(|&k| v[k].1 == 0).map(|k| r[k]).sum();
    let u = r1 - n1 * (n1 + 1.0) / 2.0;
    let nn = n1 + n2;
    let var = n1 * n2 / 12.0 * ((nn + 1.0) - tie / (nn * (nn - 1.0)));
    let z = (u - n1 * n2 / 2.0).abs() / var.sqrt();
    (u / (n1 * n2), erfc(z / std::f64::consts::SQRT_2))
}
fn erfc(x: f64) -> f64 {
    // Numerical Recipes erfcc, relative error < 1.2e-7
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.5 * z);
    let r = t
        * (-z * z - 1.26551223
            + t * (1.00002368
                + t * (0.37409196
                    + t * (0.09678418
                        + t * (-0.18628806
                            + t * (0.27886807
                                + t * (-1.13520398
                                    + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))))
            .exp();
    if x >= 0.0 {
        r
    } else {
        2.0 - r
    }
}

fn family(g: &str) -> usize {
    let b = g.as_bytes();
    if b.len() > 4 && b[3] == b'V' {
        if b[2] == b'H' {
            2
        } else {
            3
        }
    } else if g.starts_with("IGH") {
        0
    } else {
        1
    }
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (xdir, dsfile, odir) = (&a[1], &a[2], &a[3]);
    std::fs::create_dir_all(odir)?;
    let mut ids: Vec<String> = std::fs::read_to_string(dsfile)?
        .lines()
        .skip(1)
        .map(|l| l.split('\t').next().unwrap().to_string())
        .collect();
    ids.sort();
    let mut samples: Vec<Sample> = Vec::new();
    let mut nuc_datasets = 0usize;
    for id in &ids {
        let Ok(gtxt) = std::fs::read_to_string(format!("{xdir}/{id}.groups.tsv")) else {
            continue;
        };
        let mut gm: HashMap<u32, (String, Class, String, String, bool, Agg)> = HashMap::new();
        for l in gtxt.lines().skip(1) {
            let x: Vec<&str> = l.split('\t').collect();
            let agg = Agg {
                cells: x[7].parse()?,
                umi: x[8].parse()?,
                genes: HashMap::new(),
            };
            gm.insert(
                x[0].parse()?,
                (
                    x[4].to_string(),
                    classify(x[1]),
                    coarse_tissue(x[2]),
                    x[3].to_string(),
                    x[6].contains("nucle"),
                    agg,
                ),
            );
        }
        for l in std::fs::read_to_string(format!("{xdir}/{id}.pb.tsv"))?
            .lines()
            .skip(1)
        {
            let x: Vec<&str> = l.split('\t').collect();
            if let Some(m) = gm.get_mut(&x[0].parse()?) {
                m.5.genes.insert(x[1].into(), x[2].parse()?);
            }
        }
        let mut by: BTreeMap<String, (Sample, HashMap<(String, String), u64>, [u64; 2])> =
            BTreeMap::new();
        for (_, (donor, cl, tis, dis, nuc, agg)) in gm {
            let e = by.entry(donor).or_insert_with(|| {
                (
                    Sample {
                        ds: id.clone(),
                        tissue: String::new(),
                        nucleus: false,
                        cls: BTreeMap::new(),
                        tot: 0,
                    },
                    HashMap::new(),
                    [0, 0],
                )
            });
            *e.1.entry((tis, dis)).or_default() += agg.cells;
            e.2[nuc as usize] += agg.cells;
            e.0.tot += agg.umi;
            e.0.cls.entry(cl).or_default().add(&agg);
        }
        nuc_datasets += by.values().any(|v| v.2[1] > 0) as usize;
        for (_, (mut s, tc, nc)) in by {
            let best = tc.iter().max_by_key(|x| x.1).unwrap().0.clone();
            s.tissue = best.0;
            s.nucleus = nc[1] > nc[0];
            samples.push(s);
        }
    }
    let get = |s: &Sample, c: Class| s.cls.get(&c).cloned().unwrap_or_default();
    let q = |ig: f64, pm: f64| (ig + 0.5) / (pm + 0.5);
    let mut keys: Vec<String> = {
        let mut set = std::collections::BTreeSet::new();
        for s in &samples {
            for a in s.cls.values() {
                for g in a.genes.keys() {
                    let b = g.as_bytes();
                    if IGC.contains(&g.as_str())
                        || (b.len() > 4 && &b[..2] == b"IG" && b[3] == b'V')
                    {
                        set.insert(g.clone());
                    }
                }
            }
        }
        set.into_iter().collect()
    };
    keys.sort();
    let is_c: Vec<bool> = keys.iter().map(|k| IGC.contains(&k.as_str())).collect();
    let vec_of = |a: &Agg| -> Vec<f64> {
        keys.iter()
            .map(|g| a.genes.get(g).copied().unwrap_or(0) as f64)
            .collect()
    };
    let mut sm = std::fs::File::create(format!("{odir}/amendment5_atlas.txt"))?;

    // ---------- P1 positive control ----------
    let eval: Vec<usize> = (0..samples.len())
        .filter(|&i| {
            let (p, e) = (
                get(&samples[i], Class::Plasma),
                get(&samples[i], Class::Epi),
            );
            p.cells >= 20 && e.cells >= 50 && e.sum(IGC) >= 20
        })
        .collect();
    let epi_cpm: Vec<f64> = eval
        .iter()
        .map(|&i| {
            let e = get(&samples[i], Class::Epi);
            e.sum(IGC) as f64 * 1e6 / e.umi.max(1) as f64
        })
        .collect();
    let base_cpm = median(epi_cpm);
    // pooled plasma profiles: atlas and per dataset (constant + V genes, proportions)
    let norm = |v: &mut Vec<f64>| {
        let t: f64 = v.iter().sum();
        if t > 0.0 {
            v.iter_mut().for_each(|x| *x /= t);
        }
    };
    let mut atlas = vec![0.0; keys.len()];
    let mut per_ds: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    for s in &samples {
        let v = vec_of(&get(s, Class::Plasma));
        let d = per_ds
            .entry(s.ds.clone())
            .or_insert_with(|| vec![0.0; keys.len()]);
        for k in 0..keys.len() {
            atlas[k] += v[k];
            d[k] += v[k];
        }
    }
    let mut mono = vec![0.0; keys.len()];
    for f in 0..4 {
        let members: Vec<usize> = (0..keys.len()).filter(|&k| family(&keys[k]) == f).collect();
        if let Some(&top) = members
            .iter()
            .max_by(|&&x, &&y| atlas[x].partial_cmp(&atlas[y]).unwrap())
        {
            mono[top] = members.iter().map(|&k| atlas[k]).sum();
        }
    }
    norm(&mut mono);
    per_ds.values_mut().for_each(norm);
    let dsl: Vec<String> = per_ds.keys().cloned().collect();
    let foreign = |ds: &str| -> &Vec<f64> {
        let i = dsl.iter().position(|x| x == ds).unwrap();
        &per_ds[&dsl[(i + 1) % dsl.len()]]
    };
    let mono_top: Vec<&str> = (0..keys.len())
        .filter(|&k| mono[k] > 0.0)
        .map(|k| keys[k].as_str())
        .collect();
    writeln!(
        sm,
        "P1 positive control: evaluable samples {}, median epithelial Ig CPM {:.1}",
        eval.len(),
        base_cpm
    )?;
    writeln!(sm, "P1 monoclonal profile genes {:?}", mono_top)?;
    let mut wp = std::fs::File::create(format!("{odir}/p1_samples.tsv"))?;
    writeln!(wp, "profile\tm\tdataset\tL\trank_own\tn_compared")?;
    let mut p1_ok = true;
    for (pname, prof_is_mono) in [("monoclonal", true), ("foreign", false)] {
        for &m in &MULT {
            let c = m * base_cpm;
            let spiked = |s: &Sample, e: &Agg| -> Vec<f64> {
                let mut v = vec_of(e);
                let add = c * e.umi as f64 / 1e6;
                let p = if prof_is_mono { &mono } else { foreign(&s.ds) };
                for k in 0..keys.len() {
                    v[k] += add * p[k];
                }
                v
            };
            let (mut ls, mut own1, mut ncmp, mut chance) = (vec![], 0usize, 0usize, 0.0);
            for &i in &eval {
                let s = &samples[i];
                let (pc, ep) = (get(s, Class::Plasma), get(s, Class::Epi));
                let v = spiked(s, &ep);
                let ig: f64 = (0..keys.len()).filter(|&k| is_c[k]).map(|k| v[k]).sum();
                let l = (q(ig, ep.sum(PLASMA) as f64)
                    / q(pc.sum(IGC) as f64, pc.sum(PLASMA) as f64))
                .log2();
                ls.push(l);
                let sq: Vec<f64> = v.iter().map(|x| x.sqrt()).collect();
                let own = cosine(&sq, &pc.igvec(&keys));
                let others: Vec<f64> = eval
                    .iter()
                    .filter(|&&j| j != i && samples[j].ds == s.ds)
                    .map(|&j| cosine(&sq, &get(&samples[j], Class::Plasma).igvec(&keys)))
                    .filter(|x| x.is_finite())
                    .collect();
                let rank = 1 + others.iter().filter(|&&x| x >= own).count();
                writeln!(
                    wp,
                    "{pname}\t{m}\t{}\t{l:.3}\t{rank}\t{}",
                    s.ds,
                    others.len() + 1
                )?;
                if !others.is_empty() {
                    ncmp += 1;
                    chance += 1.0 / (others.len() + 1) as f64;
                    if rank == 1 {
                        own1 += 1;
                    }
                }
            }
            // load slope on Amendment 1 epithelial units
            let mut pts = Vec::new();
            for s in &samples {
                let (pc, ep) = (get(s, Class::Plasma), get(s, Class::Epi));
                if pc.cells < 20 || ep.cells < 20 || ep.umi == 0 {
                    continue;
                }
                let amb = pc.sum(IGC) as f64 / s.tot.max(1) as f64;
                if amb <= 0.0 {
                    continue;
                }
                let cpm = ep.sum(IGC) as f64 * 1e6 / ep.umi as f64 + c;
                pts.push((s.ds.clone(), amb.log10(), (cpm + 0.1).log10()));
            }
            let (b, se) = fe_slope(&pts);
            let ml = median(ls.clone());
            let fl1 = ls.iter().filter(|&&x| x > 1.0).count() as f64 / ls.len() as f64;
            writeln!(
                sm,
                "P1 {pname}\tm {m}\tCPM added {c:.0}\tmedian_L {ml:.2}\tfrac L>1 {:.2}\town_match {:.1}% (chance {:.1}%)\tslope {b:.2} [{:.2}, {:.2}]",
                fl1,
                100.0 * own1 as f64 / ncmp as f64,
                100.0 * chance / ncmp as f64,
                b - 1.96 * se,
                b + 1.96 * se
            )?;
            if m == 10.0 && !(ml > 2.0 && b < 0.5) {
                p1_ok = false;
            }
        }
    }
    writeln!(
        sm,
        "P1 VERDICT {}",
        if p1_ok { "POWERED" } else { "NOT POWERED" }
    )?;

    // ---------- N1 suspension type ----------
    let mut wn = std::fs::File::create(format!("{odir}/n1_sample_class.tsv"))?;
    writeln!(wn, "dataset\ttissue\tsuspension\tclass\tcells\tD")?;
    let mut d: BTreeMap<Class, Vec<(String, bool, f64)>> = BTreeMap::new();
    for s in &samples {
        let pc = get(s, Class::Plasma);
        if pc.cells < 20 || pc.sum(IGC) == 0 {
            continue;
        }
        let cpm_pc = pc.sum(IGC) as f64 * 1e6 / pc.umi as f64;
        for c in CLASSES {
            let x = get(s, c);
            if x.cells < 20 || x.umi == 0 {
                continue;
            }
            let cpm = (x.sum(IGC) as f64 + 0.5) * 1e6 / x.umi as f64;
            let dv = (cpm / cpm_pc).log2();
            writeln!(
                wn,
                "{}\t{}\t{}\t{c:?}\t{}\t{dv:.3}",
                s.ds,
                s.tissue,
                if s.nucleus { "nucleus" } else { "cell" },
                x.cells
            )?;
            d.entry(c)
                .or_default()
                .push((s.tissue.clone(), s.nucleus, dv));
        }
    }
    let mut pos = 0;
    let (mut epi_con, mut epi_p, mut epi_nn) = (f64::NAN, f64::NAN, 0);
    for (c, v) in &d {
        let nu: Vec<f64> = v.iter().filter(|x| x.1).map(|x| x.2).collect();
        let ce: Vec<f64> = v.iter().filter(|x| !x.1).map(|x| x.2).collect();
        if nu.len() < 3 || ce.len() < 3 {
            writeln!(
                sm,
                "N1 {c:?}\tnucleus {} cell {}\tnot testable",
                nu.len(),
                ce.len()
            )?;
            continue;
        }
        let con = median(nu.clone()) - median(ce.clone());
        let (auc, p) = mann_whitney(&nu, &ce);
        if con > 0.0 {
            pos += 1;
        }
        // tissues with both types (>= 3 samples each)
        let mut tis: BTreeMap<&str, (Vec<f64>, Vec<f64>)> = BTreeMap::new();
        for (t, n, x) in v {
            let e = tis.entry(t.as_str()).or_default();
            if *n {
                e.0.push(*x)
            } else {
                e.1.push(*x)
            }
        }
        let both: Vec<(&str, f64, usize, usize)> = tis
            .iter()
            .filter(|(_, (a, b))| a.len() >= 3 && b.len() >= 3)
            .map(|(t, (a, b))| (*t, median(a.clone()) - median(b.clone()), a.len(), b.len()))
            .collect();
        let (rn, rc): (Vec<f64>, Vec<f64>) = {
            let ts: Vec<&str> = both.iter().map(|x| x.0).collect();
            (
                v.iter()
                    .filter(|x| x.1 && ts.contains(&x.0.as_str()))
                    .map(|x| x.2)
                    .collect(),
                v.iter()
                    .filter(|x| !x.1 && ts.contains(&x.0.as_str()))
                    .map(|x| x.2)
                    .collect(),
            )
        };
        let (rcon, rp) = if rn.len() >= 3 && rc.len() >= 3 {
            (
                median(rn.clone()) - median(rc.clone()),
                mann_whitney(&rn, &rc).1,
            )
        } else {
            (f64::NAN, f64::NAN)
        };
        writeln!(
            sm,
            "N1 {c:?}\tnucleus {} cell {}\tmedian D nucleus {:.2} cell {:.2}\tcontrast {con:.2}\tAUC {auc:.2}\tP {p:.2e}\tmatched tissues {} contrast {rcon:.2} P {rp:.2e}\tper tissue {:?}",
            nu.len(),
            ce.len(),
            median(nu.clone()),
            median(ce.clone()),
            both.len(),
            both.iter().map(|x| format!("{} {:.2} ({}/{})", x.0, x.1, x.2, x.3)).collect::<Vec<_>>()
        )?;
        if *c == Class::Epi {
            (epi_con, epi_p, epi_nn) = (con, p, nu.len());
        }
    }
    let n1 = if epi_con > 1.0 && epi_p < 1e-3 && pos >= 3 {
        "AMBIENT-CONSISTENT"
    } else if (-0.5..=0.5).contains(&epi_con) && epi_nn >= 30 {
        "INTRINSIC-CONSISTENT"
    } else {
        "INCONCLUSIVE"
    };
    writeln!(sm, "N1 datasets with nucleus suspensions {nuc_datasets}")?;
    writeln!(
        sm,
        "N1 classes with positive contrast {pos}\nN1 VERDICT {n1}"
    )?;
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/amendment5_atlas.txt"))?
    );
    Ok(())
}
