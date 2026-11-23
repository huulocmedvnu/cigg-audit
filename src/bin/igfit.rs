//! igfit: per-sample ambient tests for Ig transcripts in epithelial cells (docs/analysis_plan.md).
//! usage: igfit <x_dir> <datasets.tsv> <out_dir>
use anyhow::Result;
use std::collections::{BTreeMap, HashMap};
use std::io::Write;

const IGC: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGHE", "IGKC", "IGLC1", "IGLC2",
    "IGLC3", "IGLC7", "IGLL5",
];
const PLASMA: &[&str] = &["JCHAIN", "MZB1", "DERL3", "TNFRSF17"];

#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Debug)]
enum Class {
    Plasma,
    B,
    Epi,
    Tnk,
    Fib,
    Endo,
    Mye,
    Other,
}
fn classify(ct: &str) -> Class {
    let c = ct.to_lowercase();
    if c.contains("plasma") {
        return Class::Plasma;
    }
    if c.contains("b cell") || c.contains("b-cell") || c.contains("memory b") || c.contains("naive b") {
        return Class::B;
    }
    for k in [
        "epithelial", "keratinocyte", "hepatocyte", "enterocyte", "malignant", "alveolar", "basal cell", "club",
        "goblet", "ductal", "luminal", "tubule", "colonocyte", "cholangiocyte", "pneumocyte",
    ] {
        if c.contains(k) {
            return Class::Epi;
        }
    }
    for k in ["t cell", "t-cell", "natural killer", "nk cell", "thymocyte", "t-regulatory", "gamma-delta"] {
        if c.contains(k) {
            return Class::Tnk;
        }
    }
    if c.contains("fibroblast") || c.contains("stromal") || c.contains("myofibroblast") {
        return Class::Fib;
    }
    if c.contains("endothelial") {
        return Class::Endo;
    }
    for k in ["monocyte", "macrophage", "dendritic", "myeloid", "mast cell", "neutrophil"] {
        if c.contains(k) {
            return Class::Mye;
        }
    }
    Class::Other
}
fn coarse_tissue(t: &str) -> String {
    let t = t.to_lowercase();
    for (k, v) in [
        ("lung", "lung"), ("bronch", "lung"), ("alveol", "lung"), ("trachea", "lung"), ("nose", "airway"),
        ("nasal", "airway"), ("breast", "breast"), ("mammary", "breast"), ("colon", "intestine"),
        ("intestin", "intestine"), ("ileum", "intestine"), ("rectum", "intestine"), ("duoden", "intestine"),
        ("jejun", "intestine"), ("caecum", "intestine"), ("cecum", "intestine"), ("liver", "liver"),
        ("hepat", "liver"), ("kidney", "kidney"), ("renal", "kidney"), ("skin", "skin"), ("stomach", "stomach"),
        ("gastric", "stomach"), ("esophag", "esophagus"), ("pancrea", "pancreas"), ("prostate", "prostate"),
        ("ovary", "ovary"), ("uter", "uterus"), ("endometr", "uterus"), ("brain", "brain"), ("blood", "blood"),
        ("lymph", "lymph node"), ("bladder", "bladder"), ("thyroid", "thyroid"), ("salivary", "salivary"),
        ("tongue", "oral"), ("oral", "oral"), ("gingiva", "oral"), ("bone marrow", "marrow"), ("spleen", "spleen"),
    ] {
        if t.contains(k) {
            return v.into();
        }
    }
    t
}
fn is_cancer(d: &str) -> bool {
    let d = d.to_lowercase();
    ["cancer", "carcinoma", "adenocarcinoma", "tumor", "neoplasm", "melanoma", "sarcoma", "malignant", "glioma", "blastoma"]
        .iter()
        .any(|k| d.contains(k))
}

#[derive(Default, Clone)]
struct Agg {
    cells: u64,
    umi: u64,
    genes: HashMap<String, u64>,
}
impl Agg {
    fn add(&mut self, o: &Agg) {
        self.cells += o.cells;
        self.umi += o.umi;
        for (g, u) in &o.genes {
            *self.genes.entry(g.clone()).or_default() += u;
        }
    }
    fn sum(&self, set: &[&str]) -> u64 {
        set.iter().map(|g| self.genes.get(*g).copied().unwrap_or(0)).sum()
    }
    fn igvec(&self, keys: &[String]) -> Vec<f64> {
        keys.iter().map(|g| (self.genes.get(g).copied().unwrap_or(0) as f64).sqrt()).collect()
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
/// P(X >= x) for a sum of independent Bernoulli(p_i)
fn poisbin_upper(ps: &[f64], x: usize) -> f64 {
    let mut d = vec![0f64; ps.len() + 1];
    d[0] = 1.0;
    for (i, &p) in ps.iter().enumerate() {
        for k in (0..=i + 1).rev() {
            d[k] = d[k] * (1.0 - p) + if k > 0 { d[k - 1] * p } else { 0.0 };
        }
    }
    d[x..].iter().sum()
}

struct Sample {
    ds: String,
    donor: String,
    tissue: String,
    disease: String,
    cls: BTreeMap<Class, Agg>,
    malignant_cells: u64,
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (xdir, dsfile, odir) = (&a[1], &a[2], &a[3]);
    std::fs::create_dir_all(odir)?;
    let min_pc: u64 = std::env::var("IG_MIN_PC").ok().and_then(|x| x.parse().ok()).unwrap_or(20);
    let min_epi: u64 = std::env::var("IG_MIN_EPI").ok().and_then(|x| x.parse().ok()).unwrap_or(50);
    let min_ig: u64 = std::env::var("IG_MIN_IGUMI").ok().and_then(|x| x.parse().ok()).unwrap_or(20);
    let mut titles: HashMap<String, String> = HashMap::new();
    for l in std::fs::read_to_string(dsfile)?.lines().skip(1) {
        let x: Vec<&str> = l.split('\t').collect();
        titles.insert(x[0].into(), x.last().unwrap_or(&"").to_string());
    }
    let mut samples: Vec<Sample> = Vec::new();
    let mut ds_done = 0;
    let mut ids: Vec<&String> = titles.keys().collect();
    ids.sort();
    for id in ids {
        let gpath = format!("{xdir}/{id}.groups.tsv");
        let Ok(gtxt) = std::fs::read_to_string(&gpath) else { continue };
        ds_done += 1;
        let mut gmeta: HashMap<u32, (Class, String, String, String, bool, Agg)> = HashMap::new();
        for l in gtxt.lines().skip(1) {
            let x: Vec<&str> = l.split('\t').collect();
            let agg = Agg { cells: x[7].parse()?, umi: x[8].parse()?, genes: HashMap::new() };
            let mal = x[1].to_lowercase().contains("malignant");
            gmeta.insert(x[0].parse()?, (classify(x[1]), x[2].into(), x[3].into(), x[4].into(), mal, agg));
        }
        for l in std::fs::read_to_string(format!("{xdir}/{id}.pb.tsv"))?.lines().skip(1) {
            let x: Vec<&str> = l.split('\t').collect();
            if let Some(m) = gmeta.get_mut(&x[0].parse()?) {
                m.5.genes.insert(x[1].into(), x[2].parse()?);
            }
        }
        // sample = dataset x donor field (donor|extra); tissue/disease = most cells
        let mut by: BTreeMap<String, Sample> = BTreeMap::new();
        let mut tcount: HashMap<String, HashMap<(String, String), u64>> = HashMap::new();
        for (_, (cl, tis, dis, donor, mal, agg)) in gmeta {
            let s = by.entry(donor.clone()).or_insert_with(|| Sample {
                ds: id.clone(),
                donor: donor.clone(),
                tissue: String::new(),
                disease: String::new(),
                cls: BTreeMap::new(),
                malignant_cells: 0,
            });
            if mal {
                s.malignant_cells += agg.cells;
            }
            *tcount.entry(donor).or_default().entry((coarse_tissue(&tis), dis)).or_default() += agg.cells;
            s.cls.entry(cl).or_default().add(&agg);
        }
        for (d, s) in by.iter_mut() {
            let best = tcount[d].iter().max_by_key(|x| x.1).unwrap().0.clone();
            s.tissue = best.0;
            s.disease = best.1;
        }
        samples.extend(by.into_values());
    }
    // Ig gene keys present anywhere (constants + V genes)
    let mut keys: Vec<String> = Vec::new();
    {
        let mut set = std::collections::BTreeSet::new();
        for s in &samples {
            for a in s.cls.values() {
                for g in a.genes.keys() {
                    let b = g.as_bytes();
                    if IGC.contains(&g.as_str()) || (b.len() > 4 && &b[..2] == b"IG" && b[3] == b'V') {
                        set.insert(g.clone());
                    }
                }
            }
        }
        keys.extend(set);
    }
    let empty = Agg::default();
    let get = |s: &Sample, c: Class| -> Agg { s.cls.get(&c).cloned().unwrap_or_default() };
    let eval: Vec<usize> = (0..samples.len())
        .filter(|&i| {
            let s = &samples[i];
            let (p, e) = (get(s, Class::Plasma), get(s, Class::Epi));
            p.cells >= min_pc && e.cells >= min_epi && e.sum(IGC) >= min_ig
        })
        .collect();
    let _ = &empty;
    let mut w = std::fs::File::create(format!("{odir}/samples.tsv"))?;
    writeln!(w, "dataset\tdonor\ttissue\tdisease\tcancer\tmalignant_cells\tpc_cells\tepi_cells\tepi_ig_umi\tepi_plasma_umi\tpc_ig_umi\tpc_plasma_umi\tL\tcos_own\tcos_best_other\trank_own\tn_compared\tcpm_epi\tcpm_tnk\tcpm_fib\tcpm_endo\tcpm_mye\tcpm_pc")?;
    struct R {
        tissue: String,
        cancer: bool,
        l: f64,
        own1: bool,
        chance: f64,
        ds: String,
    }
    let mut res: Vec<R> = Vec::new();
    for &i in &eval {
        let s = &samples[i];
        let (pc, ep) = (get(s, Class::Plasma), get(s, Class::Epi));
        let q = |a: &Agg| (a.sum(IGC) as f64 + 0.5) / (a.sum(PLASMA) as f64 + 0.5);
        let l = (q(&ep) / q(&pc)).log2();
        let ev = ep.igvec(&keys);
        let own = cosine(&ev, &pc.igvec(&keys));
        let others: Vec<f64> = eval
            .iter()
            .filter(|&&j| j != i && samples[j].ds == s.ds)
            .map(|&j| cosine(&ev, &get(&samples[j], Class::Plasma).igvec(&keys)))
            .filter(|x| x.is_finite())
            .collect();
        let rank = 1 + others.iter().filter(|&&x| x >= own).count();
        let best_other = others.iter().cloned().fold(f64::NAN, f64::max);
        let cpm = |c: Class| {
            let a = get(s, c);
            if a.umi == 0 || a.cells < 20 {
                f64::NAN
            } else {
                a.sum(IGC) as f64 * 1e6 / a.umi as f64
            }
        };
        let cancer = is_cancer(&s.disease) || s.malignant_cells > 0;
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.4}\t{:.4}\t{}\t{}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{:.1}\t{:.1}",
            s.ds, s.donor, s.tissue, s.disease, cancer, s.malignant_cells, pc.cells, ep.cells, ep.sum(IGC),
            ep.sum(PLASMA), pc.sum(IGC), pc.sum(PLASMA), l, own, best_other, rank, others.len() + 1,
            cpm(Class::Epi), cpm(Class::Tnk), cpm(Class::Fib), cpm(Class::Endo), cpm(Class::Mye), cpm(Class::Plasma)
        )?;
        if !others.is_empty() {
            res.push(R {
                tissue: s.tissue.clone(),
                cancer,
                l,
                own1: rank == 1,
                chance: 1.0 / (others.len() + 1) as f64,
                ds: s.ds.clone(),
            });
        }
    }
    let median = |mut v: Vec<f64>| -> f64 {
        if v.is_empty() {
            return f64::NAN;
        }
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        v[v.len() / 2]
    };
    let mut sm = std::fs::File::create(format!("{odir}/summary.txt"))?;
    let report = |sm: &mut std::fs::File, name: &str, r: &[&R]| -> Result<(bool, f64, f64, f64)> {
        let n = r.len();
        let k = r.iter().filter(|x| x.own1).count();
        let ps: Vec<f64> = r.iter().map(|x| x.chance).collect();
        let p = if n > 0 { poisbin_upper(&ps, k) } else { f64::NAN };
        let ml = median(r.iter().map(|x| x.l).collect());
        let frac = k as f64 / n.max(1) as f64;
        let chance = ps.iter().sum::<f64>() / n.max(1) as f64;
        writeln!(sm, "{name}\tn {n}\town_match {k} ({:.1}%)\tchance {:.1}%\tP {:.2e}\tmedian_L {:.2}\tdatasets {}", 100.0 * frac, 100.0 * chance, p, ml,
            r.iter().map(|x| &x.ds).collect::<std::collections::BTreeSet<_>>().len())?;
        Ok((frac >= 0.7 && p < 1e-3 && (-1.0..=1.0).contains(&ml), frac, chance, ml))
    };
    writeln!(sm, "datasets read {ds_done}, samples {}, evaluable {}, with comparison {}", samples.len(), eval.len(), res.len())?;
    let all: Vec<&R> = res.iter().collect();
    report(&mut sm, "ALL", &all)?;
    let canc: Vec<&R> = res.iter().filter(|x| x.cancer).collect();
    let (canc_amb, canc_frac, canc_chance, canc_l) = report(&mut sm, "CANCER", &canc)?;
    report(&mut sm, "NONCANCER", &res.iter().filter(|x| !x.cancer).collect::<Vec<_>>())?;
    let mut tissues: BTreeMap<String, Vec<&R>> = BTreeMap::new();
    for r in &res {
        tissues.entry(r.tissue.clone()).or_default().push(r);
    }
    let mut amb_tissues = 0;
    for (t, v) in &tissues {
        if report(&mut sm, &format!("tissue:{t}"), v)?.0 {
            amb_tissues += 1;
        }
    }
    let (all_amb, ..) = report(&mut sm, "ALL(again)", &all)?;
    let verdict = if all_amb && amb_tissues >= 3 && canc_amb {
        "AMBIENT"
    } else if canc_l > 2.0 && canc_frac <= 2.0 * canc_chance {
        "INTRINSIC"
    } else {
        "INCONCLUSIVE"
    };
    writeln!(sm, "tissues meeting ambient rule {amb_tissues}\nVERDICT {verdict}")?;
    eprintln!("{}", std::fs::read_to_string(format!("{odir}/summary.txt"))?);
    Ok(())
}
