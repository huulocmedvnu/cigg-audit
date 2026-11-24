//! pdxgenes: Amendment 11 E2 (exploratory), human Ig genes and marker content of the most Ig-rich human tumour
//! cells in xenograft samples of one series.
//! usage: pdxgenes <pdx_samples.tsv> <xeno dir> <series> <out_dir>
use anyhow::Result;
use std::collections::BTreeMap;
use std::io::{BufRead, Write};

const HUMAN_IG: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGKC", "IGLC1", "IGLC2",
    "IGLC3", "IGLC7",
];
const MARKERS: &[&str] = &["JCHAIN", "MZB1", "TNFRSF17", "CD79A", "MS4A1", "PTPRC"];
const PREFIXES: &[&str] = &[
    "GRCh38_", "GRCh38-", "hg19_", "hg19-", "hg38_", "mm10___", "mm10_", "mm10-",
];

fn symbol(name: &str) -> String {
    let s = PREFIXES
        .iter()
        .find_map(|p| name.strip_prefix(p))
        .unwrap_or(name);
    if s == "IGJ" {
        "JCHAIN".into()
    } else {
        s.to_string()
    }
}

fn lines(p: &str) -> Result<impl Iterator<Item = std::io::Result<String>>> {
    Ok(std::io::BufReader::with_capacity(
        1 << 22,
        flate2::read::MultiGzDecoder::new(std::fs::File::open(p)?),
    )
    .lines())
}

#[derive(Default, Clone)]
struct Cell {
    hum: f64,
    mus: f64,
    ig: Vec<f64>,
    mk: Vec<f64>,
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (cfg, root, series, odir) = (&a[1], &a[2], &a[3], &a[4]);
    std::fs::create_dir_all(odir)?;
    let mut sm = std::fs::File::create(format!("{odir}/pdx_genes_{series}.txt"))?;
    for l in std::fs::read_to_string(cfg)?.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[0] != series {
            continue;
        }
        let dir = format!("{root}/{}", f[2].trim_end_matches(['_', '.']));
        if !std::path::Path::new(&format!("{dir}/matrix.mtx.gz")).exists() {
            continue;
        }
        // feature roles: species, Ig gene index, marker index
        let (mut mouse, mut igi, mut mki) = (vec![], vec![], vec![]);
        for l in lines(&format!("{dir}/features.tsv.gz"))? {
            let l = l?;
            let x: Vec<&str> = l.split('\t').collect();
            let m = x[0].contains("ENSMUSG");
            let s = symbol(x.get(1).copied().unwrap_or(x[0]));
            mouse.push(m);
            igi.push(if m {
                None
            } else {
                HUMAN_IG.iter().position(|g| *g == s)
            });
            mki.push(if m {
                None
            } else {
                MARKERS.iter().position(|g| *g == s)
            });
        }
        if !mouse.iter().any(|&m| m) {
            continue;
        }
        let mut cells: Vec<Cell> = vec![];
        let mut head = false;
        for l in lines(&format!("{dir}/matrix.mtx.gz"))? {
            let l = l?;
            if l.starts_with('%') {
                continue;
            }
            let mut it = l.split_ascii_whitespace();
            let (r, c, v) = (it.next().unwrap(), it.next().unwrap(), it.next().unwrap());
            if !head {
                head = true;
                cells = vec![
                    Cell {
                        ig: vec![0.0; HUMAN_IG.len()],
                        mk: vec![0.0; MARKERS.len()],
                        ..Default::default()
                    };
                    c.parse()?
                ];
                continue;
            }
            let (g, k, v): (usize, usize, f64) =
                (r.parse::<usize>()? - 1, c.parse::<usize>()? - 1, v.parse()?);
            let x = &mut cells[k];
            if mouse[g] {
                x.mus += v;
            } else {
                x.hum += v;
            }
            if let Some(i) = igi[g] {
                x.ig[i] += v;
            }
            if let Some(i) = mki[g] {
                x.mk[i] += v;
            }
        }
        // human cells as in pdxfit (graft plasma cells kept here, to be inspected)
        let hum: Vec<&Cell> = cells
            .iter()
            .filter(|x| x.hum + x.mus >= 500.0 && x.mus < 0.1 * (x.hum + x.mus))
            .collect();
        let tot_ig: f64 = hum.iter().map(|x| x.ig.iter().sum::<f64>()).sum();
        let tot_umi: f64 = hum.iter().map(|x| x.hum + x.mus).sum();
        writeln!(
            sm,
            "== {} {} human cells {} human Ig UMI {tot_ig} ({:.2} CPM)",
            f[1],
            f[2],
            hum.len(),
            1e6 * tot_ig / tot_umi
        )?;
        let mut by: BTreeMap<&str, f64> = BTreeMap::new();
        for x in &hum {
            for (i, g) in HUMAN_IG.iter().enumerate() {
                *by.entry(g).or_default() += x.ig[i];
            }
        }
        let genes: Vec<String> = by
            .iter()
            .filter(|x| *x.1 > 0.0)
            .map(|(g, v)| format!("{g} {v}"))
            .collect();
        writeln!(sm, "by gene: {}", genes.join(", "))?;
        let mut ord: Vec<&&Cell> = hum.iter().collect();
        ord.sort_by(|a, b| {
            b.ig.iter()
                .sum::<f64>()
                .partial_cmp(&a.ig.iter().sum::<f64>())
                .unwrap()
        });
        let share = |n: usize| {
            ord.iter()
                .take(n)
                .map(|x| x.ig.iter().sum::<f64>())
                .sum::<f64>()
                / tot_ig.max(1.0)
        };
        let n1 = (hum.len() as f64 * 0.01).ceil() as usize;
        writeln!(
            sm,
            "share of human Ig in top 10 cells {:.3}, in top 1% ({n1} cells) {:.3}",
            share(10),
            share(n1)
        )?;
        // cells in which Ig makes up >= 10% of UMIs (plasma-like profile) and the Ig CPM of the other human cells
        let pl: Vec<&&Cell> = hum
            .iter()
            .filter(|x| x.ig.iter().sum::<f64>() >= 0.1 * (x.hum + x.mus))
            .collect();
        let pl_ig: f64 = pl.iter().map(|x| x.ig.iter().sum::<f64>()).sum();
        let pl_umi: f64 = pl.iter().map(|x| x.hum + x.mus).sum();
        writeln!(
            sm,
            "cells with Ig >= 10% of UMIs {} holding {:.3} of human Ig; Ig CPM of the other human cells {:.2}",
            pl.len(),
            pl_ig / tot_ig.max(1.0),
            1e6 * (tot_ig - pl_ig) / (tot_umi - pl_umi)
        )?;
        let with_ig = hum
            .iter()
            .filter(|x| x.ig.iter().sum::<f64>() > 0.0)
            .count();
        writeln!(
            sm,
            "human cells with >= 1 Ig UMI {with_ig}; with PTPRC >= 1 {}",
            hum.iter().filter(|x| x.mk[5] >= 1.0).count()
        )?;
        writeln!(sm, "top 10 cells: UMI\tIg\t{}", MARKERS.join("\t"))?;
        for x in ord.iter().take(10) {
            let mk: Vec<String> = x.mk.iter().map(|v| format!("{v}")).collect();
            writeln!(
                sm,
                "  {}\t{}\t{}",
                x.hum + x.mus,
                x.ig.iter().sum::<f64>(),
                mk.join("\t")
            )?;
        }
    }
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/pdx_genes_{series}.txt"))?
    );
    Ok(())
}
