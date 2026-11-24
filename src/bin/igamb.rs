//! igamb: widened ambient tests (plan Amendment 1) for Ig transcripts in every non-B class.
//! usage: igamb <x_dir> <datasets.tsv> <out_dir>
use anyhow::Result;
use cigg::{classify, coarse_tissue, is_cancer, Agg, Class, IGC, PLASMA};
use std::collections::{BTreeMap, HashMap};
use std::io::Write;

const CLASSES: [Class; 5] = [Class::Epi, Class::Tnk, Class::Fib, Class::Endo, Class::Mye];

struct Sample {
    ds: String,
    tissue: String,
    cancer: bool,
    cls: BTreeMap<Class, Agg>,
}

fn median(mut v: Vec<f64>) -> f64 {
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
/// OLS slope of y on x with group fixed effects; returns (b, se, n, groups)
fn fe_slope(pts: &[(String, f64, f64)]) -> (f64, f64, usize, usize) {
    let mut g: HashMap<&str, (f64, f64, f64)> = HashMap::new();
    for (k, x, y) in pts {
        let e = g.entry(k.as_str()).or_default();
        e.0 += x;
        e.1 += y;
        e.2 += 1.0;
    }
    let (mut sxy, mut sxx) = (0.0, 0.0);
    let dm: Vec<(f64, f64)> = pts
        .iter()
        .map(|(k, x, y)| {
            let e = g[k.as_str()];
            (x - e.0 / e.2, y - e.1 / e.2)
        })
        .collect();
    for (x, y) in &dm {
        sxy += x * y;
        sxx += x * x;
    }
    let b = sxy / sxx;
    let rss: f64 = dm.iter().map(|(x, y)| (y - b * x).powi(2)).sum();
    let df = pts.len() as f64 - g.len() as f64 - 1.0;
    let se = if df > 0.0 {
        (rss / df / sxx).sqrt()
    } else {
        f64::NAN
    };
    (b, se, pts.len(), g.len())
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (xdir, dsfile, odir) = (&a[1], &a[2], &a[3]);
    std::fs::create_dir_all(odir)?;
    let mut samples: Vec<Sample> = Vec::new();
    let mut nds = 0;
    for l in std::fs::read_to_string(dsfile)?.lines().skip(1) {
        let id = l.split('\t').next().unwrap().to_string();
        let Ok(gtxt) = std::fs::read_to_string(format!("{xdir}/{id}.groups.tsv")) else {
            continue;
        };
        nds += 1;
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
                    x[1].to_lowercase().contains("malignant"),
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
        let mut by: BTreeMap<String, (Sample, HashMap<(String, String), u64>, bool)> =
            BTreeMap::new();
        for (_, (donor, cl, tis, dis, mal, agg)) in gm {
            let e = by.entry(donor).or_insert_with(|| {
                (
                    Sample {
                        ds: id.clone(),
                        tissue: String::new(),
                        cancer: false,
                        cls: BTreeMap::new(),
                    },
                    HashMap::new(),
                    false,
                )
            });
            *e.1.entry((tis, dis)).or_default() += agg.cells;
            e.2 |= mal;
            e.0.cls.entry(cl).or_default().add(&agg);
        }
        for (_, (mut s, tc, mal)) in by {
            let best = tc.iter().max_by_key(|x| x.1).unwrap().0.clone();
            s.tissue = best.0;
            s.cancer = is_cancer(&best.1) || mal;
            samples.push(s);
        }
    }
    let get = |s: &Sample, c: Class| s.cls.get(&c).cloned().unwrap_or_default();
    // plasma-marker set, overridable for the leave-one-out check of Amendment 11 (E6)
    let pm_env = std::env::var("CIGG_PLASMA_GENES").ok();
    let pm: Vec<&str> = pm_env
        .as_deref()
        .map(|v| v.split(',').collect())
        .unwrap_or_else(|| PLASMA.to_vec());
    let q = |a: &Agg| (a.sum(IGC) as f64 + 0.5) / (a.sum(&pm) as f64 + 0.5);
    let mut w = std::fs::File::create(format!("{odir}/sample_class.tsv"))?;
    writeln!(
        w,
        "dataset\ttissue\tcancer\tclass\tcells\tig_umi\tplasma_umi\tcpm\tA\tL\tpc_cells\tb_cells"
    )?;
    let mut per: BTreeMap<String, (Vec<f64>, Vec<(String, f64, f64)>)> = BTreeMap::new();
    let mut free: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    for s in &samples {
        let pc = get(s, Class::Plasma);
        let b = get(s, Class::B);
        let tot: u64 = s.cls.values().map(|x| x.umi).sum();
        let amb = pc.sum(IGC) as f64 / tot.max(1) as f64;
        for c in CLASSES {
            let x = get(s, c);
            if x.cells < 20 || x.umi == 0 {
                continue;
            }
            let cpm = x.sum(IGC) as f64 * 1e6 / x.umi as f64;
            if pc.cells == 0 && b.cells == 0 {
                free.entry(format!("{c:?}")).or_default().push(cpm);
            }
            if pc.cells < 20 {
                continue;
            }
            let l = (q(&x) / q(&pc)).log2();
            writeln!(
                w,
                "{}\t{}\t{}\t{:?}\t{}\t{}\t{}\t{:.2}\t{:.3e}\t{:.3}\t{}\t{}",
                s.ds,
                s.tissue,
                s.cancer,
                c,
                x.cells,
                x.sum(IGC),
                x.sum(&pm),
                cpm,
                amb,
                l,
                pc.cells,
                b.cells
            )?;
            let e = per.entry(format!("{c:?}")).or_default();
            e.0.push(l);
            if amb > 0.0 {
                e.1.push((s.ds.clone(), amb.log10(), (cpm + 0.1).log10()));
            }
        }
    }
    let mut sm = std::fs::File::create(format!("{odir}/summary_widened.txt"))?;
    writeln!(sm, "datasets {nds} samples {}", samples.len())?;
    let mut ok_all = true;
    let mut tested = 0;
    let mut signal = Vec::new();
    for (c, (ls, pts)) in &per {
        let ml = median(ls.clone());
        let (b, se, n, g) = fe_slope(pts);
        let (lo, hi) = (b - 1.96 * se, b + 1.96 * se);
        let frac_in = ls.iter().filter(|x| x.abs() <= 1.0).count() as f64 / ls.len().max(1) as f64;
        writeln!(
            sm,
            "{c}\tn {}\tmedian_L {:.2}\tfrac_|L|<=1 {:.2}\tslope {:.2} [{:.2}, {:.2}]\tn {n} datasets {g}",
            ls.len(), ml, frac_in, b, lo, hi
        )?;
        if ls.len() >= 30 {
            tested += 1;
            if !((-1.0..=1.0).contains(&ml) && (0.5..=1.5).contains(&b) && lo > 0.0) {
                ok_all = false;
            }
        }
        if ml > 2.0 {
            signal.push(c.clone());
        }
    }
    for (c, v) in &free {
        writeln!(
            sm,
            "plasma-free {c}\tn {}\tmedian CPM {:.1}",
            v.len(),
            median(v.clone())
        )?;
    }
    let verdict = if !signal.is_empty() {
        format!("CLASS-SPECIFIC SIGNAL {:?}", signal)
    } else if ok_all && tested > 0 {
        "AMBIENT-GENERAL".into()
    } else {
        "INCONCLUSIVE".into()
    };
    writeln!(sm, "classes tested {tested}\nVERDICT {verdict}")?;
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/summary_widened.txt"))?
    );
    Ok(())
}
