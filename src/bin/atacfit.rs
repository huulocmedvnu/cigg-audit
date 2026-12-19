//! atacfit: Amendment 10 A, accessibility of the Ig J-C elements per cell group in tumour scATAC fragments.
//! Also writes coverage tracks (atac_tracks.tsv) and the genes of each track region (atac_track_genes.tsv) for Supplementary Figure 4.
//! usage: atacfit <Ensembl GTF.gz> <labels.tsv[,labels2.tsv...]> <out_dir> <sample=fragments.tsv.gz>...
//! Labels: columns Cell (sample#barcode), Sample, CellType (quotes allowed).
use anyhow::{Context, Result};
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, Write};

const B_LINEAGE: &[&str] = &["Plasma", "Memory B", "Naive B", "GC"];
const T_NK: &[&str] = &[
    "CD4+",
    "CD4+ 2",
    "CD4+ 3",
    "CD8+",
    "Tregs",
    "Exhausted T cells",
    "Naive T",
    "NK",
    "ILCs",
];
const GROUPS: [&str; 3] = ["epithelial", "B_lineage", "T_NK"];
const ELEMENTS: [&str; 3] = ["IGH-JCmu", "IGK-JC", "IGL-JC"];
const N_RANDOM: usize = 1000;
// display tracks: flank around each element and bin width (bp)
const FLANK: u64 = 20_000;
const BIN: u64 = 250;

#[derive(Clone)]
struct Win {
    chrom: String,
    s: u64,
    e: u64,
}

fn attr<'a>(a: &'a str, key: &str) -> Option<&'a str> {
    let i = a.find(&format!("{key} \""))? + key.len() + 2;
    Some(&a[i..i + a[i..].find('"')?])
}

type Gene = (String, String, u64, u64, char);

fn elements(gtf: &str) -> Result<(Vec<Win>, HashMap<String, u64>, Vec<Gene>)> {
    let mut genes: HashMap<String, (String, u64, u64, char)> = HashMap::new();
    let mut all: Vec<Gene> = vec![];
    let mut len: HashMap<String, u64> = HashMap::new();
    let gz = flate2::read::MultiGzDecoder::new(std::fs::File::open(gtf)?);
    for l in std::io::BufReader::new(gz).lines() {
        let l = l?;
        if l.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = l.splitn(9, '\t').collect();
        if f.len() < 9 || f[2] != "gene" {
            continue;
        }
        let (s, e): (u64, u64) = (f[3].parse()?, f[4].parse()?);
        let c = format!("chr{}", f[0]);
        let m = len.entry(c.clone()).or_default();
        *m = (*m).max(e);
        if let Some(g) = attr(f[8], "gene_name") {
            if ["chr2", "chr14", "chr22"].contains(&c.as_str()) {
                all.push((g.to_string(), c.clone(), s, e, f[6].chars().next().unwrap()));
            }
            if g.starts_with("IGKJ")
                || g.starts_with("IGHJ")
                || g.starts_with("IGLJ")
                || ["IGKC", "IGHM", "IGLC7"].contains(&g)
            {
                let canon = match &g[..3] {
                    "IGK" => c == "chr2",
                    "IGH" => c == "chr14",
                    _ => c == "chr22",
                };
                if canon {
                    genes.insert(g.to_string(), (c, s, e, f[6].chars().next().unwrap()));
                }
            }
        }
    }
    // same element definitions as chromfit (Amendment 9)
    let span = |pre: &str, anchor: &str, five: bool| -> Result<Win> {
        let a = genes.get(anchor).context("anchor gene")?;
        let (mut lo, mut hi) = if five {
            let p = if a.3 == '+' { a.1 } else { a.2 };
            (p, p)
        } else {
            (a.1, a.2)
        };
        for (g, v) in &genes {
            if g.starts_with(pre) && v.0 == a.0 && v.1.abs_diff(a.1) < 500_000 {
                lo = lo.min(v.1);
                hi = hi.max(v.2);
            }
        }
        Ok(Win {
            chrom: a.0.clone(),
            s: lo,
            e: hi,
        })
    };
    Ok((
        vec![
            span("IGHJ", "IGHM", true)?,
            span("IGKJ", "IGKC", false)?,
            span("IGLJ", "IGLC7", false)?,
        ],
        len,
        all,
    ))
}

fn random_windows(el: &[Win], len: &HashMap<String, u64>) -> Vec<Vec<Win>> {
    let mut st: u64 = 0x9E3779B97F4A7C15;
    let mut next = move || {
        st ^= st << 13;
        st ^= st >> 7;
        st ^= st << 17;
        st
    };
    el.iter()
        .map(|w| {
            let l = w.e - w.s;
            let cl = len[&w.chrom];
            let mut out = vec![];
            while out.len() < N_RANDOM {
                let s = 1_000_000 + next() % (cl - l - 2_000_000);
                let e = s + l;
                // exclude 2 Mb around every Ig element on the chromosome
                if el
                    .iter()
                    .any(|x| x.chrom == w.chrom && s < x.e + 2_000_000 && e + 2_000_000 > x.s)
                {
                    continue;
                }
                out.push(Win {
                    chrom: w.chrom.clone(),
                    s,
                    e,
                });
            }
            out
        })
        .collect()
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (gtf, labs, odir) = (&a[1], &a[2], &a[3]);
    std::fs::create_dir_all(odir)?;
    let (el, clen, genes) = elements(gtf)?;
    let rnd = random_windows(&el, &clen);
    let mut sm = std::fs::File::create(format!("{odir}/atac_summary.txt"))?;
    for (i, w) in el.iter().enumerate() {
        writeln!(
            sm,
            "element {} {}:{}-{} ({} bp)",
            ELEMENTS[i],
            w.chrom,
            w.s,
            w.e,
            w.e - w.s
        )?;
    }
    // coverage tracks for display: element +/- FLANK in BIN bins, fragments overlapping each bin per group
    let region: Vec<(u64, u64)> = el
        .iter()
        .map(|w| (w.s.saturating_sub(FLANK), w.e + FLANK))
        .collect();
    let mut gt = std::fs::File::create(format!("{odir}/atac_track_genes.tsv"))?;
    writeln!(gt, "element\tgene\tstart\tend\tstrand")?;
    for (k, w) in el.iter().enumerate() {
        for g in genes
            .iter()
            .filter(|g| g.1 == w.chrom && g.2 < region[k].1 && g.3 > region[k].0)
        {
            writeln!(gt, "{}\t{}\t{}\t{}\t{}", ELEMENTS[k], g.0, g.2, g.3, g.4)?;
        }
    }
    let mut tr = std::fs::File::create(format!("{odir}/atac_tracks.tsv"))?;
    writeln!(tr, "sample\tgroup\telement\tbin_start\tfragments")?;
    // labels: sample -> barcode -> group
    let mut lab: HashMap<String, HashMap<String, usize>> = HashMap::new();
    for p in labs.split(',') {
        let t = std::fs::read_to_string(p)?;
        let mut it = t.lines();
        let h: Vec<String> = it
            .next()
            .unwrap()
            .split('\t')
            .map(|x| x.trim_matches('"').to_string())
            .collect();
        let c = |n: &str| h.iter().position(|x| x == n).unwrap();
        let (cc, cs, ct) = (c("Cell"), c("Sample"), c("CellType"));
        let epi = p.contains("epi");
        for l in it {
            let f: Vec<&str> = l.split('\t').map(|x| x.trim_matches('"')).collect();
            let g = if epi {
                Some(0)
            } else if B_LINEAGE.contains(&f[ct]) {
                Some(1)
            } else if T_NK.contains(&f[ct]) {
                Some(2)
            } else {
                None
            };
            if let Some(g) = g {
                let bc = f[cc].split('#').nth(1).unwrap_or(f[cc]).to_string();
                lab.entry(f[cs].to_string()).or_default().insert(bc, g);
            }
        }
    }
    let mut tsv = std::fs::File::create(format!("{odir}/atac_groups.tsv"))?;
    writeln!(tsv, "sample\tgroup\tcells\tfragments\telement\telement_fragments\trandom_mean\tE\tfrac_cells_with_fragment")?;
    // per sample, per element: E by group
    let mut table: Vec<(String, [[f64; 3]; 3])> = vec![];
    for arg in &a[4..] {
        let (sample, path) = arg.split_once('=').context("sample=path")?;
        let Some(bl) = lab.get(sample) else {
            writeln!(sm, "{sample}: no labels")?;
            continue;
        };
        let mut elem = [[0f64; 3]; 3]; // [element][group]
        let mut rsum = [[0f64; 3]; 3];
        let mut frags = [0f64; 3];
        let mut hit: [[HashSet<String>; 3]; 3] = Default::default();
        let mut ncell = [0usize; 3];
        let nbins: Vec<usize> = region
            .iter()
            .map(|r| ((r.1 - r.0) / BIN + 1) as usize)
            .collect();
        let mut track: Vec<Vec<Vec<u32>>> = nbins.iter().map(|&n| vec![vec![0u32; n]; 3]).collect();
        for g in bl.values() {
            ncell[*g] += 1;
        }
        // random windows sorted per element for binary search
        let sorted: Vec<Vec<(u64, u64)>> = rnd
            .iter()
            .map(|v| {
                let mut x: Vec<(u64, u64)> = v.iter().map(|w| (w.s, w.e)).collect();
                x.sort();
                x
            })
            .collect();
        let maxlen: Vec<u64> = el.iter().map(|w| w.e - w.s).collect();
        let rd = std::io::BufReader::with_capacity(
            1 << 22,
            flate2::read::MultiGzDecoder::new(std::fs::File::open(path)?),
        );
        for l in rd.lines() {
            let l = l?;
            if l.starts_with('#') {
                continue;
            }
            let mut f = l.split('\t');
            let (c, s, e, b) = (
                f.next().unwrap(),
                f.next().unwrap(),
                f.next().unwrap(),
                f.next().unwrap(),
            );
            let Some(&g) = bl.get(b) else { continue };
            let (s, e): (u64, u64) = (s.parse()?, e.parse()?);
            frags[g] += 1.0;
            for (k, w) in el.iter().enumerate() {
                if c != w.chrom {
                    continue;
                }
                if s < region[k].1 && e > region[k].0 {
                    let lo = (s.max(region[k].0) - region[k].0) / BIN;
                    let hi = (e.min(region[k].1) - 1 - region[k].0) / BIN;
                    for bi in lo..=hi {
                        track[k][g][bi as usize] += 1;
                    }
                }
                if s < w.e && e > w.s {
                    elem[k][g] += 1.0;
                    hit[k][g].insert(b.to_string());
                }
                let v = &sorted[k];
                // windows with start < e, scanning back while start + maxlen > s
                let mut i = v.partition_point(|x| x.0 < e);
                while i > 0 {
                    i -= 1;
                    if v[i].0 + maxlen[k] <= s {
                        break;
                    }
                    if v[i].1 > s {
                        rsum[k][g] += 1.0;
                    }
                }
            }
        }
        let mut row = [[f64::NAN; 3]; 3];
        for k in 0..3 {
            for g in 0..3 {
                let rm = rsum[k][g] / N_RANDOM as f64;
                let e = if rm > 0.0 { elem[k][g] / rm } else { f64::NAN };
                row[k][g] = e;
                writeln!(
                    tsv,
                    "{sample}\t{}\t{}\t{}\t{}\t{}\t{:.3}\t{:.2}\t{:.4}",
                    GROUPS[g],
                    ncell[g],
                    frags[g],
                    ELEMENTS[k],
                    elem[k][g],
                    rm,
                    e,
                    hit[k][g].len() as f64 / ncell[g].max(1) as f64
                )?;
            }
        }
        for (k, t) in track.iter().enumerate() {
            for (g, v) in t.iter().enumerate() {
                for (bi, n) in v.iter().enumerate() {
                    writeln!(
                        tr,
                        "{sample}\t{}\t{}\t{}\t{n}",
                        GROUPS[g],
                        ELEMENTS[k],
                        region[k].0 + bi as u64 * BIN
                    )?;
                }
            }
        }
        eprintln!("{sample} done: cells {:?} fragments {:?}", ncell, frags);
        table.push((sample.to_string(), row));
    }
    // verdict on the CRC samples, primary element IGH-JCmu; the same rule reported for IGK and IGL
    let crc: Vec<&(String, [[f64; 3]; 3])> =
        table.iter().filter(|x| x.0.starts_with("CRC")).collect();
    for (k, name) in ELEMENTS.iter().enumerate() {
        writeln!(
            sm,
            "== {name}{}",
            if k == 0 { " (primary)" } else { " (secondary)" }
        )?;
        let (mut pc, mut closed, mut open, mut below25) = (0, 0, 0, 0);
        for (s, r) in &crc {
            let (ep, b, t) = (r[k][0], r[k][1], r[k][2]);
            let lr = (ep / t).log2();
            writeln!(sm, "{s}: E epithelial {ep:.2}, B lineage {b:.2}, T/NK {t:.2}; log2 epi/T {lr:.2}; epi/B {:.3}", ep / b)?;
            pc += (b >= 4.0 && b >= 2.0 * t) as usize;
            closed += (lr <= 0.5) as usize;
            open += (lr >= 1.0) as usize;
            below25 += (ep < 0.25 * b) as usize;
        }
        for (s, r) in table.iter().filter(|x| !x.0.starts_with("CRC")) {
            writeln!(
                sm,
                "exploratory {s}: E epithelial {:.2}, B lineage {:.2}, T/NK {:.2}",
                r[k][0], r[k][1], r[k][2]
            )?;
        }
        let n = crc.len();
        writeln!(sm, "positive control met in {pc}/{n}; log2 epi/T <= 0.5 in {closed}/{n}; >= 1 in {open}/{n}; epi < 25% of B in {below25}/{n}")?;
        let v = if n == 0 || 4 * pc < 3 * n {
            "INCONCLUSIVE (positive control not met)"
        } else if 4 * closed >= 3 * n && below25 == n {
            "CLOSED IN TUMOUR CELLS"
        } else if 4 * open >= 3 * n {
            "OPEN IN TUMOUR CELLS"
        } else {
            "INCONCLUSIVE"
        };
        writeln!(sm, "VERDICT {name} {v}")?;
    }
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/atac_summary.txt"))?
    );
    Ok(())
}
