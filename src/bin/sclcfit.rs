//! sclcfit: Amendment 4 tests on the per-barcode panel tables of the SCLC libraries (samig outputs).
//! usage: sclcfit <out_dir_with_bc.tsv> <sclc_runs.tsv> <results_dir>
use anyhow::Result;
use std::collections::BTreeMap;
use std::io::Write;

const IGC: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGHE", "IGKC", "IGLC1",
    "IGLC2", "IGLC3", "IGLC4", "IGLC5", "IGLC6", "IGLC7",
];
const PM: &[&str] = &["JCHAIN", "MZB1", "DERL3", "TNFRSF17"];
const NOT_MARKER: &[&str] = &[
    "JCHAIN", "MZB1", "DERL3", "TNFRSF17", "XBP1", "PRDM1", "HBB", "HBA1",
];
const CLASSES: &[(&str, &[&str])] = &[
    ("tumour", &["INSM1", "CHGA", "SYP", "NEUROD1", "ASCL1"]),
    (
        "epithelial",
        &[
            "EPCAM", "KRT8", "KRT18", "KRT19", "SFTPC", "AGER", "SCGB1A1", "PIGR",
        ],
    ),
    ("tnk", &["CD3E", "CD3D", "NKG7"]),
    ("myeloid", &["LYZ", "CD68", "CD14", "C1QA"]),
    ("fibroblast", &["COL1A1", "DCN", "LUM"]),
    ("endothelial", &["PECAM1", "VWF", "CLDN5"]),
    ("b", &["CD79A", "MS4A1"]),
];

fn is_v(g: &str) -> bool {
    g.starts_with("IGHV") || g.starts_with("IGKV") || g.starts_with("IGLV")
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

#[derive(Default, Clone)]
struct Pool {
    cells: usize,
    ig: f64,
    pm: f64,
    marker: f64,
    vec: Vec<f64>, // Ig constant + V gene UMIs
}
impl Pool {
    fn add(&mut self, ig: f64, pm: f64, mk: f64, v: &[f64]) {
        self.cells += 1;
        self.ig += ig;
        self.pm += pm;
        self.marker += mk;
        if self.vec.is_empty() {
            self.vec = vec![0.0; v.len()];
        }
        for (a, b) in self.vec.iter_mut().zip(v) {
            *a += b;
        }
    }
    fn q(&self) -> f64 {
        (self.ig + 0.5) / (self.pm + 0.5)
    }
    fn sv(&self) -> Vec<f64> {
        self.vec.iter().map(|x| x.sqrt()).collect()
    }
}
struct Lib {
    run: String,
    sample: String,
    patient: String,
    pools: BTreeMap<String, Pool>,
    soup: Pool,
    tum_hi: Pool,
    // S5 per class: (marker UMIs, high?, lineage gene detected?)
    s5_tum: Vec<(f64, bool, bool)>,
    s5_t: Vec<(f64, bool, bool)>,
    // DERL3 and all four plasma-marker UMIs in tumour and plasma cells, tumour cells with DERL3 (exploratory)
    derl3: [f64; 5],
}

fn contrast(v: &[(f64, bool, bool)]) -> f64 {
    if v.len() < 40 {
        return f64::NAN;
    }
    let mut m: Vec<f64> = v.iter().map(|x| x.0).collect();
    m.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let q = [m[m.len() / 4], m[m.len() / 2], m[3 * m.len() / 4]];
    let bin = |x: f64| q.iter().filter(|&&b| x > b).count();
    let (mut num, mut w) = (0.0, 0.0);
    for b in 0..4 {
        let h: Vec<_> = v.iter().filter(|x| bin(x.0) == b && x.1).collect();
        let l: Vec<_> = v.iter().filter(|x| bin(x.0) == b && !x.1).collect();
        if h.len() < 5 || l.len() < 5 {
            continue;
        }
        let ph = (h.iter().filter(|x| x.2).count() as f64 + 0.5) / (h.len() as f64 + 1.0);
        let pl = (l.iter().filter(|x| x.2).count() as f64 + 0.5) / (l.len() as f64 + 1.0);
        let wt = h.len().min(l.len()) as f64;
        num += wt * (ph / pl).log2();
        w += wt;
    }
    if w > 0.0 {
        num / w
    } else {
        f64::NAN
    }
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (dir, runs, odir) = (&a[1], &a[2], &a[3]);
    std::fs::create_dir_all(odir)?;
    // plasma definition (plan Amendment 4: markers >= 5 and Ig constant >= 100; varied in Amendment 5 E)
    let env = |k: &str, d: f64| {
        std::env::var(k)
            .ok()
            .and_then(|x| x.parse().ok())
            .unwrap_or(d)
    };
    let (pc_pm, pc_ig) = (env("SCLC_PC_PM", 5.0), env("SCLC_PC_IG", 100.0));
    let mut libs: Vec<Lib> = Vec::new();
    for l in std::fs::read_to_string(runs)?.lines() {
        let x: Vec<&str> = l.split('\t').collect();
        if x.len() < 2 || !x[1].starts_with("sc_") {
            continue;
        }
        let path = format!("{dir}/{}_{}.bc.tsv", x[0], x[1]);
        let Ok(txt) = std::fs::read_to_string(&path) else {
            eprintln!("missing {path}");
            continue;
        };
        let mut it = txt.lines();
        let head: Vec<&str> = it.next().unwrap().split('\t').skip(1).collect();
        let idx = |gs: &[&str]| -> Vec<usize> {
            head.iter()
                .enumerate()
                .filter(|(_, g)| gs.contains(g))
                .map(|(i, _)| i)
                .collect()
        };
        let igc = idx(IGC);
        // plasma markers used for the plasma definition and L (Amendment 5 E varies this set)
        let pm_set: Vec<String> = std::env::var("SCLC_PM_GENES")
            .map(|v| v.split(',').map(String::from).collect())
            .unwrap_or_else(|_| PM.iter().map(|g| g.to_string()).collect());
        let pm_ref: Vec<&str> = pm_set.iter().map(|g| g.as_str()).collect();
        let pm = idx(&pm_ref);
        let vix: Vec<usize> = head
            .iter()
            .enumerate()
            .filter(|(_, g)| IGC.contains(g) || is_v(g))
            .map(|(i, _)| i)
            .collect();
        let mk: Vec<usize> = head
            .iter()
            .enumerate()
            .filter(|(_, g)| !IGC.contains(g) && !is_v(g) && !NOT_MARKER.contains(g))
            .map(|(i, _)| i)
            .collect();
        let cls: Vec<(&str, Vec<usize>)> = CLASSES.iter().map(|(n, gs)| (*n, idx(gs))).collect();
        let ascl1 = head.iter().position(|g| *g == "ASCL1").unwrap();
        let cd3e = head.iter().position(|g| *g == "CD3E").unwrap();
        let patient = x[1].split('_').nth(1).unwrap_or("").to_string();
        let mut lib = Lib {
            run: x[0].into(),
            sample: x[1].into(),
            patient,
            pools: BTreeMap::new(),
            soup: Pool::default(),
            tum_hi: Pool::default(),
            s5_tum: vec![],
            s5_t: vec![],
            derl3: [0.0; 5],
        };
        let d3 = head.iter().position(|g| *g == "DERL3");
        let pm4 = idx(PM);
        for row in it {
            let c: Vec<f64> = row
                .split('\t')
                .skip(1)
                .map(|v| v.parse().unwrap_or(0.0))
                .collect();
            let s = |ix: &[usize]| ix.iter().map(|&i| c[i]).sum::<f64>();
            let (ig, p, m) = (s(&igc), s(&pm), s(&mk));
            let v: Vec<f64> = vix.iter().map(|&i| c[i]).collect();
            let total: f64 = c.iter().sum();
            if (1.0..=5.0).contains(&total) {
                lib.soup.add(ig, p, m, &v);
                continue;
            }
            let (dv, p4) = (d3.map(|i| c[i]).unwrap_or(0.0), s(&pm4));
            if p >= pc_pm && ig >= pc_ig {
                lib.derl3[3] += dv;
                lib.derl3[4] += p4;
                lib.pools
                    .entry("plasma".into())
                    .or_default()
                    .add(ig, p, m, &v);
                continue;
            }
            if m < 10.0 {
                continue;
            }
            let (best, sc) = cls
                .iter()
                .map(|(n, ix)| (*n, s(ix)))
                .fold(("", 0.0), |b, x| if x.1 > b.1 { x } else { b });
            if sc < 3.0 {
                continue;
            }
            lib.pools.entry(best.into()).or_default().add(ig, p, m, &v);
            let hi = ig >= 20.0;
            if best == "tumour" {
                lib.derl3[0] += dv;
                lib.derl3[1] += p4;
                lib.derl3[2] += (dv >= 1.0) as u8 as f64;
                if hi {
                    lib.tum_hi.add(ig, p, m, &v);
                }
                lib.s5_tum.push((m, hi, c[ascl1] > 0.0));
            } else if best == "tnk" {
                lib.s5_t.push((m, hi, c[cd3e] > 0.0));
            }
        }
        libs.push(lib);
    }
    let get = |l: &Lib, k: &str| l.pools.get(k).cloned().unwrap_or_default();
    let mut wd = std::fs::File::create(format!("{odir}/sclc_derl3.tsv"))?;
    writeln!(wd, "run\tsample\ttumour_cells\ttumour_cells_with_DERL3\tDERL3_share_of_plasma_markers_tumour\tDERL3_share_of_plasma_markers_plasma")?;
    for l in &libs {
        let d = l.derl3;
        writeln!(
            wd,
            "{}\t{}\t{}\t{}\t{:.3}\t{:.3}",
            l.run,
            l.sample,
            get(l, "tumour").cells,
            d[2],
            d[0] / d[1],
            d[3] / d[4]
        )?;
    }
    let mut w = std::fs::File::create(format!("{odir}/sclc_libraries.tsv"))?;
    writeln!(w, "run\tsample\tpatient\tclass_cells\tplasma\ttumour\tigh_tumour\tL_tumour\tL_ighigh\tS2_rank\tS2_n\tS2_own\tS2_best_other\tS3_own\tS3_best_other\tS4_fib\tS4_endo\tS5_tumour_ASCL1\tS5_tnk_CD3E")?;
    let (mut own1, mut nlib) = (0, 0);
    let mut s5d = vec![];
    for l in &libs {
        let (pc, tu) = (get(l, "plasma"), get(l, "tumour"));
        let lt = (tu.q() / pc.q()).log2();
        let lh = if l.tum_hi.cells >= 5 {
            (l.tum_hi.q() / pc.q()).log2()
        } else {
            f64::NAN
        };
        let tv = tu.sv();
        let own = cosine(&tv, &pc.sv());
        let others: Vec<f64> = libs
            .iter()
            .filter(|o| o.patient != l.patient)
            .map(|o| cosine(&tv, &get(o, "plasma").sv()))
            .filter(|x| x.is_finite())
            .collect();
        let rank = 1 + others.iter().filter(|&&x| x >= own).count();
        let so = cosine(&tv, &l.soup.sv());
        let soth = libs
            .iter()
            .filter(|o| o.patient != l.patient)
            .map(|o| cosine(&tv, &o.soup.sv()))
            .fold(f64::NAN, f64::max);
        let rate = |p: &Pool| p.ig / p.marker.max(1.0);
        let (f, e) = (get(l, "fibroblast"), get(l, "endothelial"));
        let s4f = if f.cells >= 10 {
            rate(&f) / rate(&tu)
        } else {
            f64::NAN
        };
        let s4e = if e.cells >= 10 {
            rate(&e) / rate(&tu)
        } else {
            f64::NAN
        };
        let (c1, c2) = (contrast(&l.s5_tum), contrast(&l.s5_t));
        let counts: Vec<String> = l
            .pools
            .iter()
            .map(|(k, p)| format!("{k}:{}", p.cells))
            .collect();
        writeln!(w, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{}\t{}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{:.2}\t{:.2}\t{:.2}\t{:.2}",
            l.run, l.sample, l.patient, counts.join(","), pc.cells, tu.cells, l.tum_hi.cells, lt, lh, rank, others.len() + 1, own,
            others.iter().cloned().fold(f64::NAN, f64::max), so, soth, s4f, s4e, c1, c2)?;
        if pc.cells >= 10 && tu.cells >= 20 {
            nlib += 1;
            if rank == 1 {
                own1 += 1;
            }
            if c1.is_finite() && c2.is_finite() {
                s5d.push(c1 - c2);
            }
        }
    }
    // per patient L
    let mut sm = std::fs::File::create(format!("{odir}/sclc_summary.txt"))?;
    let mut pats: BTreeMap<String, (Pool, Pool, Pool)> = BTreeMap::new();
    for l in &libs {
        let e = pats.entry(l.patient.clone()).or_default();
        for (dst, src) in [
            (&mut e.0, get(l, "plasma")),
            (&mut e.1, get(l, "tumour")),
            (&mut e.2, l.tum_hi.clone()),
        ] {
            if src.cells > 0 {
                dst.cells += src.cells;
                dst.ig += src.ig;
                dst.pm += src.pm;
                dst.marker += src.marker;
            }
        }
    }
    let mut l_ok = 0;
    let mut l_int = 0;
    for (p, (pc, tu, hi)) in &pats {
        let lt = (tu.q() / pc.q()).log2();
        let lh = if hi.cells >= 5 {
            (hi.q() / pc.q()).log2()
        } else {
            f64::NAN
        };
        writeln!(sm, "patient {p}\tplasma {}\ttumour {}\tIg-high tumour {}\tL_tumour {lt:.2}\tL_ighigh {lh:.2}", pc.cells, tu.cells, hi.cells)?;
        if (-1.0..=1.0).contains(&lt) {
            l_ok += 1;
        }
        if lh > 2.0 {
            l_int += 1;
        }
    }
    let frac = own1 as f64 / nlib.max(1) as f64;
    s5d.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let s5m = if s5d.is_empty() {
        f64::NAN
    } else {
        s5d[s5d.len() / 2]
    };
    writeln!(
        sm,
        "S2 own-match {own1}/{nlib} ({:.0}%)\tS5 median (tumour ASCL1 - T/NK CD3E) log2 {s5m:.2}",
        100.0 * frac
    )?;
    let verdict = if l_ok >= 2 && frac >= 0.7 && !(s5m < -1.0) {
        "AMBIENT"
    } else if l_int >= 2 && frac <= 0.5 {
        "INTRINSIC"
    } else {
        "INCONCLUSIVE"
    };
    writeln!(
        sm,
        "patients with L_tumour in [-1,1]: {l_ok}; with L_ighigh > 2: {l_int}\nVERDICT {verdict}"
    )?;
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/sclc_summary.txt"))?
    );
    Ok(())
}
