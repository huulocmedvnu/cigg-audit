//! igluca: Amendment 2 tests on one extracted dataset (per-cell records from igx).
//! usage: igluca <x_prefix> <out_dir>   (x_prefix = x/<dataset_id>)
use anyhow::Result;
use cigg::{classify, Class};
use std::collections::{BTreeMap, HashMap};
use std::io::{Read, Write};

#[derive(Default)]
struct S {
    tissue: String,
    disease: String,
    // per class: list of (N, ig, plasma)
    mal: Vec<(u32, u32, u32)>,
    tnk: Vec<(u32, u32, u32)>,
    pc: Vec<(u32, u32, u32)>,
    total_umi: u64,
    pc_ig: u64,
}
fn spearman(x: &[f64], y: &[f64]) -> (f64, f64) {
    let rank = |v: &[f64]| {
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
    };
    let (a, b) = (rank(x), rank(y));
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for i in 0..a.len() {
        sab += (a[i] - ma) * (b[i] - mb);
        saa += (a[i] - ma).powi(2);
        sbb += (b[i] - mb).powi(2);
    }
    let r = sab / (saa * sbb).sqrt();
    // t approximation, two-sided normal tail on t for large n
    let t = r * ((n - 2.0) / (1.0 - r * r)).sqrt();
    let p = erfc(t.abs() / 2f64.sqrt());
    (r, p)
}
fn erfc(x: f64) -> f64 {
    let t = 1.0 / (1.0 + 0.5 * x);
    t * (-x * x - 1.26551223
        + t * (1.00002368
            + t * (0.37409196
                + t * (0.09678418
                    + t * (-0.18628806
                        + t * (0.27886807
                            + t * (-1.13520398
                                + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))))
        .exp()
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
    let (xp, odir) = (&a[1], &a[2]);
    std::fs::create_dir_all(odir)?;
    let mut gmeta: HashMap<u32, (Class, bool, String, String, String)> = HashMap::new();
    for l in std::fs::read_to_string(format!("{xp}.groups.tsv"))?
        .lines()
        .skip(1)
    {
        let x: Vec<&str> = l.split('\t').collect();
        let mal = x[1] == "malignant cell";
        gmeta.insert(
            x[0].parse()?,
            (classify(x[1]), mal, x[2].into(), x[3].into(), x[4].into()),
        );
    }
    let mut buf = Vec::new();
    std::fs::File::open(format!("{xp}.cells.bin"))?.read_to_end(&mut buf)?;
    let mut by: BTreeMap<String, S> = BTreeMap::new();
    for rec in buf.chunks_exact(20) {
        let u = |i: usize| u32::from_le_bytes(rec[i * 4..i * 4 + 4].try_into().unwrap());
        let (g, n, ig, pm) = (u(0), u(1), u(2), u(3));
        let Some((cl, mal, tis, dis, donor)) = gmeta.get(&g) else {
            continue;
        };
        let s = by.entry(donor.clone()).or_default();
        if s.tissue.is_empty() {
            s.tissue = tis.clone();
            s.disease = dis.clone();
        }
        s.total_umi += n as u64;
        if *mal {
            s.mal.push((n, ig, pm));
        } else {
            match cl {
                Class::Tnk => s.tnk.push((n, ig, pm)),
                Class::Plasma => {
                    s.pc.push((n, ig, pm));
                    s.pc_ig += ig as u64;
                }
                _ => {}
            }
        }
    }
    let mut w = std::fs::File::create(format!("{odir}/luca_samples.tsv"))?;
    writeln!(w, "sample\ttissue\tdisease\tn_mal\tn_tnk\tn_pc\tA\tthr\tfrac_mal\tfrac_tnk\tR_matched\tL_ighigh\tn_ighigh_mal")?;
    let mut sm = std::fs::File::create(format!("{odir}/luca_summary.txt"))?;
    for thr in [300.0, 1000.0, 3000.0] {
        let (mut xa, mut yf, mut rs, mut ls, mut yt) = (vec![], vec![], vec![], vec![], vec![]);
        let mut nev = 0;
        for (k, s) in &by {
            if s.mal.len() < 50 || s.tnk.len() < 50 || s.pc.len() < 10 {
                continue;
            }
            nev += 1;
            let amb = s.pc_ig as f64 / s.total_umi.max(1) as f64;
            let high = |c: &(u32, u32, u32)| c.0 > 0 && c.1 as f64 * 1e6 / c.0 as f64 >= thr;
            let fm = s.mal.iter().filter(|c| high(c)).count() as f64 / s.mal.len() as f64;
            let ft = s.tnk.iter().filter(|c| high(c)).count() as f64 / s.tnk.len() as f64;
            // matched UMI quartile bins pooled over both classes
            let mut ns: Vec<u32> = s.mal.iter().chain(s.tnk.iter()).map(|c| c.0).collect();
            ns.sort();
            let q = [ns[ns.len() / 4], ns[ns.len() / 2], ns[3 * ns.len() / 4]];
            let bin = |n: u32| q.iter().filter(|&&b| n > b).count();
            let (mut num, mut wsum) = (0.0, 0.0);
            for b in 0..4 {
                let m: Vec<_> = s.mal.iter().filter(|c| bin(c.0) == b).collect();
                let t: Vec<_> = s.tnk.iter().filter(|c| bin(c.0) == b).collect();
                if m.len() < 10 || t.len() < 10 {
                    continue;
                }
                let pm =
                    (m.iter().filter(|c| high(c)).count() as f64 + 0.5) / (m.len() as f64 + 1.0);
                let pt =
                    (t.iter().filter(|c| high(c)).count() as f64 + 0.5) / (t.len() as f64 + 1.0);
                let wgt = (m.len().min(t.len())) as f64;
                num += wgt * (pm / pt).log2();
                wsum += wgt;
            }
            let r = if wsum > 0.0 { num / wsum } else { f64::NAN };
            let hm: Vec<_> = s.mal.iter().filter(|c| high(c)).collect();
            let qq = |ig: f64, p: f64| (ig + 0.5) / (p + 0.5);
            let pc_ig: f64 = s.pc.iter().map(|c| c.1 as f64).sum();
            let pc_p: f64 = s.pc.iter().map(|c| c.2 as f64).sum();
            let l = if hm.len() >= 5 {
                (qq(
                    hm.iter().map(|c| c.1 as f64).sum(),
                    hm.iter().map(|c| c.2 as f64).sum(),
                ) / qq(pc_ig, pc_p))
                .log2()
            } else {
                f64::NAN
            };
            writeln!(
                w,
                "{k}\t{}\t{}\t{}\t{}\t{}\t{:.3e}\t{thr}\t{:.4}\t{:.4}\t{:.3}\t{:.3}\t{}",
                s.tissue,
                s.disease,
                s.mal.len(),
                s.tnk.len(),
                s.pc.len(),
                amb,
                fm,
                ft,
                r,
                l,
                hm.len()
            )?;
            xa.push(amb);
            yf.push(fm);
            yt.push(ft);
            rs.push(r);
            ls.push(l);
        }
        let (rho, p) = spearman(&xa, &yf);
        let (mr, ml) = (median(rs.clone()), median(ls.clone()));
        let verdict = if rho > 0.5 && p < 1e-3 && mr.abs() <= 1.0 && ml.abs() <= 1.0 {
            "AMBIENT-EXPLAINED"
        } else if mr > 2.0 && ml > 2.0 {
            "INTRINSIC"
        } else {
            "INCONCLUSIVE"
        };
        writeln!(sm, "thr {thr}\tsamples {nev}\trho(frac_mal,A) {rho:.3} P {p:.2e}\tmedian R {mr:.2}\tmedian L {ml:.2}\tmedian frac_mal {:.3}\tmedian frac_tnk {:.3}\tVERDICT {verdict}{}",
            median(yf.clone()), median(yt.clone()), if thr == 1000.0 { "  (primary)" } else { "" })?;
    }
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/luca_summary.txt"))?
    );
    Ok(())
}
