//! citefit: Amendment 6 analyses of the hashtag-pooled CITE-seq lanes of GSE154826.
//! usage: citefit <cite_dir with sample_annots.csv and one folder per lane> <out_dir>
//! Each lane folder holds the Cell Ranger raw matrix as <...>_features.tsv, <...>_barcodes.tsv, <...>_matrix.mtx.
use anyhow::{bail, Context, Result};
use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, Write};

const IGC: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGHE", "IGKC", "IGLC1",
    "IGLC2", "IGLC3", "IGLC7",
];
const PM: &[&str] = &["JCHAIN", "MZB1", "DERL3", "TNFRSF17"];
const CLASSES: &[(&str, &[&str])] = &[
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
const TAGS: &[&str] = &["CD138", "CD38", "CD27", "IgG4", "PDL1"];

fn is_v(g: &str) -> bool {
    let b = g.as_bytes();
    b.len() > 4
        && &b[..2] == b"IG"
        && matches!(b[2], b'H' | b'K' | b'L')
        && b[3] == b'V'
        && b[4].is_ascii_digit()
}

#[derive(Default, Clone)]
struct Pool {
    cells: usize,
    umi: f64,
    ig: f64,
    pm: f64,
    vec: Vec<f64>,
}
impl Pool {
    fn add(&mut self, umi: f64, ig: f64, pm: f64, v: &[f64]) {
        self.cells += 1;
        self.umi += umi;
        self.ig += ig;
        self.pm += pm;
        if self.vec.is_empty() {
            self.vec = vec![0.0; v.len()];
        }
        self.vec.iter_mut().zip(v).for_each(|(a, b)| *a += b);
    }
    fn q(&self) -> f64 {
        cigg::marker_ratio(self.ig, self.pm)
    }
    fn cpm(&self) -> f64 {
        self.ig * 1e6 / self.umi.max(1.0)
    }
    fn sv(&self) -> Vec<f64> {
        self.vec.iter().map(|x| x.sqrt()).collect()
    }
}

/// Assignment rules. The defaults are the planned ones, the environment varies them in the sensitivity analyses.
struct Rules {
    hto_fold: f64,  // leading hashtag over the second
    class_min: f64, // marker UMIs of a class
    pc_share: f64,  // minimum Ig constant share of the UMIs of a plasma cell
}
impl Rules {
    fn get() -> Self {
        let e = |k: &str, d: f64| {
            std::env::var(k)
                .ok()
                .and_then(|x| x.parse().ok())
                .unwrap_or(d)
        };
        Rules {
            hto_fold: e("CITE_HTO_FOLD", 2.0),
            class_min: e("CITE_CLASS_MIN", 3.0),
            pc_share: e("CITE_PC_SHARE", 0.0),
        }
    }
}

struct Cell {
    sample: String,
    class: String,
    umi: f64,
    ig: f64,
    ighg4: f64,
    tags: Vec<f64>, // share of all antibody tags, order TAGS
}
struct Lane {
    id: String,
    patient: String,
    pools: BTreeMap<(String, String), Pool>, // (sample tissue, class)
    cells: Vec<Cell>,
    n_doublet: usize,
    n_unassigned: usize,
}

fn find(dir: &std::path::Path, suffix: &str) -> Result<std::path::PathBuf> {
    for e in std::fs::read_dir(dir)? {
        let p = e?.path();
        if p.to_string_lossy().ends_with(suffix) {
            return Ok(p);
        }
    }
    bail!("no *{suffix} in {}", dir.display())
}

fn read_lane(
    dir: &std::path::Path,
    id: &str,
    hto_sample: &HashMap<String, (String, String)>,
) -> Result<Lane> {
    let rules = Rules::get();
    let feats: Vec<(String, String)> = std::fs::read_to_string(find(dir, "features.tsv")?)?
        .lines()
        .map(|l| {
            let x: Vec<&str> = l.split('\t').collect();
            (x[1].to_string(), x[2].to_string())
        })
        .collect();
    let class_genes: Vec<&str> = CLASSES.iter().flat_map(|c| c.1.iter().copied()).collect();
    // panel index per feature
    let mut role = vec![0u8; feats.len()]; // 1 RNA panel, 2 antibody tag, 3 hashtag, 0 other RNA
    let mut pidx = vec![u32::MAX; feats.len()];
    let mut pname: Vec<String> = Vec::new();
    for (i, (n, t)) in feats.iter().enumerate() {
        if t == "Gene Expression" {
            if IGC.contains(&n.as_str())
                || is_v(n)
                || PM.contains(&n.as_str())
                || class_genes.contains(&n.as_str())
            {
                role[i] = 1;
            }
        } else if n.starts_with("HTO_") {
            role[i] = 3;
        } else {
            role[i] = 2;
        }
        if role[i] > 0 {
            pidx[i] = pname.len() as u32;
            pname.push(n.clone());
        }
    }
    let nb = std::fs::read_to_string(find(dir, "barcodes.tsv")?)?
        .lines()
        .count();
    let mut rna = vec![0u32; nb];
    let mut adt = vec![0u32; nb];
    let mut trip: Vec<(u32, u32, u32)> = Vec::new();
    let f = std::fs::File::open(find(dir, "matrix.mtx")?)?;
    let mut header = true;
    for l in std::io::BufReader::with_capacity(1 << 22, f).lines() {
        let l = l?;
        if l.starts_with('%') {
            continue;
        }
        if header {
            header = false;
            continue;
        }
        let mut it = l.split(' ');
        let r: usize = it.next().context("mtx")?.parse::<usize>()? - 1;
        let c: usize = it.next().context("mtx")?.parse::<usize>()? - 1;
        let v: u32 = it.next().context("mtx")?.trim().parse()?;
        match role[r] {
            0 => rna[c] += v,
            1 => {
                rna[c] += v;
                trip.push((c as u32, pidx[r], v));
            }
            2 => {
                adt[c] += v;
                trip.push((c as u32, pidx[r], v));
            }
            _ => trip.push((c as u32, pidx[r], v)),
        }
    }
    // dense panel rows for cells (>= 500 RNA UMIs)
    let mut row_of: HashMap<u32, usize> = HashMap::new();
    let cells_bc: Vec<u32> = (0..nb as u32).filter(|&b| rna[b as usize] >= 500).collect();
    for (k, &b) in cells_bc.iter().enumerate() {
        row_of.insert(b, k);
    }
    let np = pname.len();
    let mut m = vec![0f64; cells_bc.len() * np];
    for (b, p, v) in trip {
        if let Some(&k) = row_of.get(&b) {
            m[k * np + p as usize] += v as f64;
        }
    }
    let ix = |gs: &[&str]| -> Vec<usize> {
        (0..np)
            .filter(|&p| gs.contains(&pname[p].as_str()))
            .collect()
    };
    let igc = ix(IGC);
    let pm = ix(PM);
    let vix: Vec<usize> = (0..np)
        .filter(|&p| IGC.contains(&pname[p].as_str()) || is_v(&pname[p]))
        .collect();
    let cls: Vec<(&str, Vec<usize>)> = CLASSES.iter().map(|(n, gs)| (*n, ix(gs))).collect();
    let hto: Vec<usize> = (0..np).filter(|&p| pname[p].starts_with("HTO_")).collect();
    let tag: Vec<Option<usize>> = TAGS
        .iter()
        .map(|t| (0..np).find(|&p| pname[p] == *t))
        .collect();
    let g4 = (0..np).find(|&p| pname[p] == "IGHG4").unwrap();
    let mut lane = Lane {
        id: id.into(),
        patient: String::new(),
        pools: BTreeMap::new(),
        cells: vec![],
        n_doublet: 0,
        n_unassigned: 0,
    };
    for (k, &b) in cells_bc.iter().enumerate() {
        let r = &m[k * np..(k + 1) * np];
        let mut h: Vec<(f64, usize)> = hto.iter().map(|&p| (r[p], p)).collect();
        h.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap());
        if h.is_empty() || h[0].0 < 10.0 {
            lane.n_unassigned += 1;
            continue;
        }
        let Some((pat, tis)) = hto_sample.get(&pname[h[0].1]) else {
            lane.n_unassigned += 1;
            continue;
        };
        let same = h.len() > 1
            && hto_sample
                .get(&pname[h[1].1])
                .map(|x| x.1 == *tis)
                .unwrap_or(false);
        if !(h.len() < 2 || h[0].0 >= rules.hto_fold * h[1].0 || same) {
            lane.n_doublet += 1;
            continue;
        }
        if tis == "mouse" {
            continue;
        }
        if lane.patient.is_empty() {
            lane.patient = pat.clone();
        }
        let s = |ix: &[usize]| ix.iter().map(|&p| r[p]).sum::<f64>();
        let (ig, p) = (s(&igc), s(&pm));
        let v: Vec<f64> = vix.iter().map(|&p| r[p]).collect();
        let umi = rna[b as usize] as f64;
        let class = if p >= 5.0 && ig >= 100.0 && ig >= rules.pc_share * umi {
            "plasma".to_string()
        } else {
            let (best, sc) = cls
                .iter()
                .map(|(n, ix)| (*n, s(ix)))
                .fold(("", 0.0), |b, x| if x.1 > b.1 { x } else { b });
            if sc < rules.class_min {
                continue;
            }
            best.to_string()
        };
        lane.pools
            .entry((tis.clone(), class.clone()))
            .or_default()
            .add(umi, ig, p, &v);
        let at = adt[b as usize].max(1) as f64;
        lane.cells.push(Cell {
            sample: tis.clone(),
            class,
            umi,
            ig,
            ighg4: r[g4],
            tags: tag
                .iter()
                .map(|p| p.map(|p| r[p] / at).unwrap_or(f64::NAN))
                .collect(),
        });
    }
    Ok(lane)
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (dir, odir) = (std::path::Path::new(&a[1]), &a[2]);
    std::fs::create_dir_all(odir)?;
    // hashtag -> (patient, tissue) per lane, from the series sample annotation (quoted CSV)
    let mut ann: BTreeMap<String, HashMap<String, (String, String)>> = BTreeMap::new();
    let txt = std::fs::read_to_string(dir.join("sample_annots.csv"))?;
    let parse = |l: &str| -> Vec<String> {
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
    };
    for l in txt.lines().skip(1) {
        let x = parse(l);
        if x[4] == "NA" {
            continue;
        }
        let tis = x[5].to_lowercase();
        for h in x[4].split(',') {
            ann.entry(x[2].clone())
                .or_default()
                .insert(format!("HTO_{}", h.trim()), (x[1].clone(), tis.clone()));
        }
    }
    let mut lanes: Vec<Lane> = Vec::new();
    for (id, hs) in &ann {
        let d = dir.join(id);
        if !d.is_dir() {
            eprintln!("lane {id} missing");
            continue;
        }
        let l = read_lane(&d, id, hs)?;
        eprintln!(
            "lane {id}: patient {} cells {} cross-sample doublets {} unassigned {}",
            l.patient,
            l.cells.len(),
            l.n_doublet,
            l.n_unassigned
        );
        lanes.push(l);
    }
    let mut sm = std::fs::File::create(format!("{odir}/cite_summary.txt"))?;
    let mut wl = std::fs::File::create(format!("{odir}/cite_lanes.tsv"))?;
    writeln!(
        wl,
        "lane\tpatient\tsample\tclass\tcells\tig_cpm\tL_vs_lane_plasma"
    )?;
    let get = |l: &Lane, s: &str, c: &str| {
        l.pools
            .get(&(s.to_string(), c.to_string()))
            .cloned()
            .unwrap_or_default()
    };
    let lane_pc = |l: &Lane| -> Pool {
        let mut p = Pool::default();
        for ((s, c), x) in &l.pools {
            if c == "plasma" && s != "pbmc" {
                p.cells += x.cells;
                p.umi += x.umi;
                p.ig += x.ig;
                p.pm += x.pm;
                if p.vec.is_empty() {
                    p.vec = vec![0.0; x.vec.len()];
                }
                p.vec.iter_mut().zip(&x.vec).for_each(|(a, b)| *a += b);
            }
        }
        p
    };
    // C3: L per sample x class vs tissue plasma cells of the same lane
    let mut c3: BTreeMap<String, Vec<f64>> = BTreeMap::new();
    for l in &lanes {
        let pc = lane_pc(l);
        for ((s, c), x) in &l.pools {
            let lv = if pc.cells >= 10 && x.cells >= 20 {
                (x.q() / pc.q()).log2()
            } else {
                f64::NAN
            };
            writeln!(
                wl,
                "{}\t{}\t{s}\t{c}\t{}\t{:.1}\t{lv:.3}",
                l.id,
                l.patient,
                x.cells,
                x.cpm()
            )?;
            if (c == "epithelial" || c == "tnk") && lv.is_finite() {
                c3.entry(format!("{c} {s}")).or_default().push(lv);
            }
        }
    }
    writeln!(sm, "lanes {}", lanes.len())?;
    for (k, v) in &c3 {
        writeln!(
            sm,
            "C3 L {k}\tn {}\tmedian {:.2}\trange [{:.2}, {:.2}]",
            v.len(),
            cigg::median(v.clone()),
            v.iter().cloned().fold(f64::INFINITY, f64::min),
            v.iter().cloned().fold(f64::NEG_INFINITY, f64::max)
        )?;
    }
    // C1: lanes with a PBMC sample
    let blood: std::collections::BTreeSet<String> = lanes
        .iter()
        .filter(|l| get(l, "pbmc", "tnk").cells > 0)
        .map(|l| l.patient.clone())
        .collect();
    let mut n_all = 0usize;
    let (mut own1, mut n1, mut ratios) = (0, 0, vec![]);
    for l in &lanes {
        let pb = get(l, "pbmc", "tnk");
        if pb.cells < 20 {
            continue;
        }
        let tu = get(l, "tumor", "tnk");
        let pc = lane_pc(l);
        if pc.cells < 10 {
            continue;
        }
        let ratio = (pb.cpm().max(1e-3) / tu.cpm().max(1e-3)).log2();
        let own = cigg::cosine(&pb.sv(), &pc.sv());
        // planned comparator: every lane of the other patient with blood samples
        let others: Vec<f64> = lanes
            .iter()
            .filter(|o| o.patient != l.patient && blood.contains(&o.patient))
            .map(|o| cigg::cosine(&pb.sv(), &lane_pc(o).sv()))
            .filter(|x| x.is_finite())
            .collect();
        let rank = 1 + others.iter().filter(|&&x| x >= own).count();
        // exploratory: every lane of every other patient
        let all: Vec<f64> = lanes
            .iter()
            .filter(|o| o.patient != l.patient)
            .map(|o| cigg::cosine(&pb.sv(), &lane_pc(o).sv()))
            .filter(|x| x.is_finite())
            .collect();
        n_all += (1 + all.iter().filter(|&&x| x >= own).count() == 1) as usize;
        let tu_own = cigg::cosine(&tu.sv(), &pc.sv());
        let tu_oth = lanes
            .iter()
            .filter(|o| o.patient != l.patient)
            .map(|o| cigg::cosine(&tu.sv(), &lane_pc(o).sv()))
            .fold(f64::NAN, f64::max);
        writeln!(sm, "C1 lane {} patient {}\tPBMC T/NK {} cells, Ig CPM {:.0}; tumour T/NK {} cells, Ig CPM {:.0}; log2 ratio {ratio:.2}\tPBMC T/NK fingerprint own {own:.3} best other {:.3} rank {rank}/{}\ttumour T/NK own {tu_own:.3} best other {tu_oth:.3}\tPBMC plasma cells {}",
            l.id, l.patient, pb.cells, pb.cpm(), tu.cells, tu.cpm(), others.iter().cloned().fold(f64::NAN, f64::max), others.len() + 1, get(l, "pbmc", "plasma").cells)?;
        n1 += 1;
        if rank == 1 {
            own1 += 1;
        }
        ratios.push(ratio);
    }
    let mr = cigg::median(ratios);
    let frac = own1 as f64 / n1.max(1) as f64;
    let v1 = if n1 > 0 && frac >= 0.8 && mr.abs() <= 1.0 {
        "LANE-SHARED"
    } else if mr < -2.0 {
        "SAMPLE-SPECIFIC"
    } else {
        "INCONCLUSIVE"
    };
    writeln!(
        sm,
        "C1 lanes {n1}\town-match {own1} ({:.0}%)\tmedian log2 ratio {mr:.2}\tVERDICT {v1}",
        100.0 * frac
    )?;
    writeln!(
        sm,
        "C1 exploratory own-match against every lane of every other patient {n_all}/{n1}"
    )?;
    // C2: protein test for doublets, unit = lane x sample x class
    let mut c2: BTreeMap<(String, usize), Vec<f64>> = BTreeMap::new();
    let mut c4: BTreeMap<(String, usize), Vec<f64>> = BTreeMap::new();
    for l in &lanes {
        let pcs: Vec<&Cell> = l
            .cells
            .iter()
            .filter(|c| c.class == "plasma" && c.sample != "pbmc")
            .collect();
        if pcs.len() < 10 {
            continue;
        }
        let mean = |v: &[&Cell], t: usize| {
            v.iter().map(|c| c.tags[t]).sum::<f64>() / v.len().max(1) as f64
        };
        let samples: std::collections::BTreeSet<&String> =
            l.cells.iter().map(|c| &c.sample).collect();
        let by = |cl: &str| -> Vec<&Cell> {
            l.cells
                .iter()
                .filter(|c| c.class == cl && c.sample != "pbmc")
                .collect()
        };
        writeln!(sm, "C2 tag share lane {}	CD138 plasma {:.4} T/NK {:.4} epithelial {:.4}	CD38 plasma {:.4} T/NK {:.4} epithelial {:.4}",
            l.id, mean(&pcs, 0), mean(&by("tnk"), 0), mean(&by("epithelial"), 0), mean(&pcs, 1), mean(&by("tnk"), 1), mean(&by("epithelial"), 1))?;
        for s in samples {
            for cl in ["tnk", "epithelial"] {
                let v: Vec<&Cell> = l
                    .cells
                    .iter()
                    .filter(|c| &c.sample == s && c.class == cl)
                    .collect();
                let hi: Vec<&Cell> = v
                    .iter()
                    .copied()
                    .filter(|c| c.ig * 1e6 / c.umi >= 1000.0)
                    .collect();
                let lo: Vec<&Cell> = v
                    .iter()
                    .copied()
                    .filter(|c| c.ig * 1e6 / c.umi < 1000.0)
                    .collect();
                if hi.len() >= 5 && lo.len() >= 20 {
                    for t in 0..3 {
                        let (h, w, p) = (mean(&hi, t), mean(&lo, t), mean(&pcs, t));
                        if !(h.is_finite() && w.is_finite() && p.is_finite()) || p <= w {
                            continue;
                        }
                        c2.entry((cl.to_string(), t))
                            .or_default()
                            .push((h - w) / (p - w));
                    }
                }
                let g4h: Vec<&Cell> = v
                    .iter()
                    .copied()
                    .filter(|c| c.ighg4 * 1e6 / c.umi >= 1000.0)
                    .collect();
                let g4l: Vec<&Cell> = v
                    .iter()
                    .copied()
                    .filter(|c| c.ighg4 * 1e6 / c.umi < 1000.0)
                    .collect();
                if g4h.len() >= 5 && g4l.len() >= 20 {
                    for t in 3..5 {
                        if !mean(&g4h, t).is_finite() {
                            continue;
                        }
                        c4.entry((cl.to_string(), t))
                            .or_default()
                            .push(((mean(&g4h, t) + 1e-6) / (mean(&g4l, t) + 1e-6)).log2());
                    }
                }
            }
        }
    }
    let mut amb = true;
    for ((cl, t), v) in &c2 {
        let m = cigg::median(v.clone());
        writeln!(
            sm,
            "C2 {cl} {}\tunits {}\tmedian f {m:.3}",
            TAGS[*t],
            v.len()
        )?;
        if *t == 0 && m.abs() > 0.05 {
            amb = false;
        }
    }
    let m138: Vec<f64> = c2
        .iter()
        .filter(|((_, t), _)| *t == 0)
        .map(|(_, v)| cigg::median(v.clone()))
        .collect();
    let v2 = if m138.iter().any(|&m| m >= 0.3) {
        "DOUBLET"
    } else if amb && m138.len() == 2 {
        "AMBIENT-CONSISTENT"
    } else {
        "MIXED"
    };
    writeln!(sm, "C2 VERDICT {v2}")?;
    for ((cl, t), v) in &c4 {
        writeln!(
            sm,
            "C4 exploratory {cl} IGHG4-high vs low, log2 {} tag share\tunits {}\tmedian {:.2}",
            TAGS[*t],
            v.len(),
            cigg::median(v.clone())
        )?;
    }
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/cite_summary.txt"))?
    );
    Ok(())
}
