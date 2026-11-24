//! citesoup: Amendment 11 E4 (exploratory), ambient profile of empty droplets in the CITE-seq lanes of GSE154826
//! compared with plasma, epithelial and T/NK cells of the same lane.
//! usage: citesoup <cite_dir with one folder per lane> <out_dir>
use anyhow::{bail, Context, Result};
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::io::{BufRead, Write};

const IGC: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGHE", "IGKC", "IGLC1",
    "IGLC2", "IGLC3", "IGLC7",
];
const PM: &[&str] = &["JCHAIN", "MZB1", "DERL3", "TNFRSF17"];
const HB: &[&str] = &["HBB", "HBA1", "HBA2"];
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
const EMPTY: (f64, f64) = (10.0, 100.0);

fn is_v(g: &str) -> bool {
    let b = g.as_bytes();
    b.len() > 4
        && &b[..2] == b"IG"
        && matches!(b[2], b'H' | b'K' | b'L')
        && b[3] == b'V'
        && b[4].is_ascii_digit()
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

#[derive(Default, Clone)]
struct Pool {
    n: usize,
    umi: f64,
    ig: f64,
    pm: f64,
    hb: f64,
    rep: BTreeMap<String, f64>,
}
impl Pool {
    fn q(&self) -> f64 {
        (self.ig + 0.5) / (self.pm + 0.5)
    }
    fn cpm(&self, x: f64) -> f64 {
        x * 1e6 / self.umi.max(1.0)
    }
}

fn cosine(a: &BTreeMap<String, f64>, b: &BTreeMap<String, f64>) -> f64 {
    let (mut ab, mut aa, mut bb) = (0.0, 0.0, 0.0);
    for (k, x) in a {
        let x = x.sqrt();
        aa += x * x;
        ab += x * b.get(k).map(|y| y.sqrt()).unwrap_or(0.0);
    }
    for y in b.values() {
        bb += y;
    }
    if aa == 0.0 || bb == 0.0 {
        f64::NAN
    } else {
        ab / (aa * bb).sqrt()
    }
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

/// pools of one lane: soup (empty droplets), plasma, epithelial, tnk
fn lane(dir: &std::path::Path) -> Result<BTreeMap<&'static str, Pool>> {
    let feats: Vec<(String, bool)> = std::fs::read_to_string(find(dir, "features.tsv")?)?
        .lines()
        .map(|l| {
            let x: Vec<&str> = l.split('\t').collect();
            (x[1].to_string(), x[2] == "Gene Expression")
        })
        .collect();
    // panel feature index: Ig constant, V, plasma marker, haemoglobin or class marker
    let panel: Vec<bool> = feats
        .iter()
        .map(|(n, rna)| {
            *rna && (IGC.contains(&n.as_str())
                || is_v(n)
                || PM.contains(&n.as_str())
                || HB.contains(&n.as_str())
                || CLASSES.iter().any(|c| c.1.contains(&n.as_str())))
        })
        .collect();
    let nb = std::fs::read_to_string(find(dir, "barcodes.tsv")?)?
        .lines()
        .count();
    let mut rna = vec![0f64; nb];
    let mut trip: Vec<(u32, u32, f32)> = Vec::new();
    let mut header = true;
    for l in
        std::io::BufReader::with_capacity(1 << 22, std::fs::File::open(find(dir, "matrix.mtx")?)?)
            .lines()
    {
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
        let v: f64 = it.next().context("mtx")?.trim().parse()?;
        if feats[r].1 {
            rna[c] += v;
            if panel[r] {
                trip.push((c as u32, r as u32, v as f32));
            }
        }
    }
    // per-barcode panel rows for barcodes that are empty droplets or cells
    let keep = |b: usize| (rna[b] >= EMPTY.0 && rna[b] <= EMPTY.1) || rna[b] >= 500.0;
    let mut rows: BTreeMap<u32, Vec<(u32, f32)>> = BTreeMap::new();
    for (c, r, v) in trip {
        if keep(c as usize) {
            rows.entry(c).or_default().push((r, v));
        }
    }
    let mut pools: BTreeMap<&'static str, Pool> = BTreeMap::new();
    for b in 0..nb {
        if !keep(b) {
            continue;
        }
        let row = rows.get(&(b as u32)).map(|v| v.as_slice()).unwrap_or(&[]);
        let s = |gs: &[&str]| {
            row.iter()
                .filter(|(r, _)| gs.contains(&feats[*r as usize].0.as_str()))
                .map(|x| x.1 as f64)
                .sum::<f64>()
        };
        let (ig, pm) = (s(IGC), s(PM));
        let group: &'static str = if rna[b] <= EMPTY.1 {
            "soup"
        } else if pm >= 5.0 && ig >= 100.0 {
            "plasma"
        } else {
            let (best, sc) = CLASSES
                .iter()
                .map(|(n, gs)| (*n, s(gs)))
                .fold(("", 0.0), |b, x| if x.1 > b.1 { x } else { b });
            match (best, sc >= 3.0) {
                ("epithelial", true) => "epithelial",
                ("tnk", true) => "tnk",
                _ => continue,
            }
        };
        let p = pools.entry(group).or_default();
        p.n += 1;
        p.umi += rna[b];
        p.ig += ig;
        p.pm += pm;
        p.hb += s(HB);
        for (r, v) in row {
            let g = &feats[*r as usize].0;
            if IGC.contains(&g.as_str()) || is_v(g) {
                *p.rep.entry(g.clone()).or_default() += *v as f64;
            }
        }
    }
    Ok(pools)
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (cdir, odir) = (&a[1], &a[2]);
    std::fs::create_dir_all(odir)?;
    let mut dirs: Vec<std::path::PathBuf> = std::fs::read_dir(cdir)?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.is_dir())
        .collect();
    dirs.sort();
    let lanes: Vec<(String, BTreeMap<&str, Pool>)> = dirs
        .par_iter()
        .map(|d| {
            Ok((
                d.file_name().unwrap().to_string_lossy().to_string(),
                lane(d)?,
            ))
        })
        .collect::<Result<_>>()?;
    let mut w = std::fs::File::create(format!("{odir}/cite_soup_lanes.tsv"))?;
    writeln!(w, "lane\tempty_droplets\tsoup_umi\tsoup_ig_cpm\tL_soup_vs_plasma\tL_epi_vs_soup\tL_tnk_vs_soup\tcos_epi_own\tcos_epi_other_max\tcos_tnk_own\tcos_tnk_other_max\tlog2_rhoIg_rhoHb_epi\tlog2_rhoIg_rhoHb_tnk")?;
    let mut col: BTreeMap<&str, Vec<f64>> = BTreeMap::new();
    let (mut own_e, mut own_t, mut nl) = (0, 0, 0);
    for (id, p) in &lanes {
        let (Some(soup), Some(pc)) = (p.get("soup"), p.get("plasma")) else {
            continue;
        };
        if pc.n < 10 || soup.ig < 20.0 {
            continue;
        }
        nl += 1;
        let lq = |x: &Pool, y: &Pool| (x.q() / y.q()).log2();
        let others: Vec<&Pool> = lanes
            .iter()
            .filter(|(o, _)| o != id)
            .filter_map(|(_, q)| q.get("soup"))
            .filter(|s| s.ig >= 20.0)
            .collect();
        let mut vals = vec![lq(soup, pc)];
        let cell = |k: &str, own: &mut usize| {
            let Some(c) = p.get(k) else {
                return vec![f64::NAN; 4];
            };
            let co = cosine(&c.rep, &soup.rep);
            let cm = others
                .iter()
                .map(|s| cosine(&c.rep, &s.rep))
                .fold(f64::NAN, f64::max);
            if co > cm {
                *own += 1;
            }
            let rho = (c.cpm(c.ig) / soup.cpm(soup.ig)) / (c.cpm(c.hb) / soup.cpm(soup.hb));
            vec![lq(c, soup), co, cm, rho.log2()]
        };
        let e = cell("epithelial", &mut own_e);
        let t = cell("tnk", &mut own_t);
        vals.extend([e[0], t[0], e[1], e[2], t[1], t[2], e[3], t[3]]);
        for (k, v) in [
            "L_soup_vs_plasma",
            "L_epi_vs_soup",
            "L_tnk_vs_soup",
            "cos_epi_own",
            "cos_epi_other_max",
            "cos_tnk_own",
            "cos_tnk_other_max",
            "rho_epi",
            "rho_tnk",
        ]
        .iter()
        .zip(&vals)
        {
            col.entry(k).or_default().push(*v);
        }
        let f: Vec<String> = vals.iter().map(|v| format!("{v:.3}")).collect();
        writeln!(
            w,
            "{id}\t{}\t{}\t{:.1}\t{}",
            soup.n,
            soup.umi,
            soup.cpm(soup.ig),
            f.join("\t")
        )?;
    }
    let mut sm = std::fs::File::create(format!("{odir}/cite_soup_summary.txt"))?;
    writeln!(sm, "lanes with >= 10 plasma cells and >= 20 ambient Ig UMIs: {nl} (empty droplets: {}-{} RNA UMIs)", EMPTY.0, EMPTY.1)?;
    for (k, v) in &col {
        writeln!(
            sm,
            "median {k} {:.3} (range {:.3} to {:.3})",
            median(v.clone()),
            v.iter()
                .copied()
                .filter(|x| x.is_finite())
                .fold(f64::INFINITY, f64::min),
            v.iter().copied().fold(f64::NEG_INFINITY, f64::max)
        )?;
    }
    writeln!(sm, "Ig repertoire closer to the own-lane ambient profile than to any other lane: epithelial {own_e}/{nl}, T/NK {own_t}/{nl}")?;
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/cite_soup_summary.txt"))?
    );
    Ok(())
}
