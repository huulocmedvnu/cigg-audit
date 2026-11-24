//! igcell: stream a CELLxGENE h5ad once; dense per-cell counts of a small gene panel plus total UMI, and every
//! obs column. usage: igcell <file.h5ad> <out_prefix> [chunk=50000]
//! writes <out>.obs.tsv.gz (all obs columns, matrix order), <out>.genes.txt, <out>.cells.bin
//!        (per cell: u32 N, then u16 count per panel gene, little endian)
use anyhow::{bail, Context, Result};
use cigg::fastcsr::{prefetch_csr, row_ranges};
use flate2::{write::GzEncoder, Compression};
use hdf5::types::{VarLenAscii, VarLenUnicode};
use rayon::prelude::*;
use std::io::{BufWriter, Write};
use std::sync::Arc;

pub const PANEL: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGKC", "IGLC1", "IGLC2",
    "IGLC3", "IGLC7", "JCHAIN", "MZB1", "DERL3", "TNFRSF17", "CD274", "EPCAM", "PTPRC", "CD3E",
    "CD79A", "LYZ", "HBB",
];

fn read_strings(ds: &hdf5::Dataset) -> Result<Vec<String>> {
    if let Ok(v) = ds.read_raw::<VarLenUnicode>() {
        return Ok(v.iter().map(|s| s.as_str().to_string()).collect());
    }
    if let Ok(v) = ds.read_raw::<VarLenAscii>() {
        return Ok(v.iter().map(|s| s.as_str().to_string()).collect());
    }
    bail!("cannot read strings from {}", ds.name())
}
fn read_any(f: &hdf5::File, path: &str) -> Result<Vec<String>> {
    if let Ok(g) = f.group(path) {
        let cats = read_strings(&g.dataset("categories")?).or_else(|_| -> Result<Vec<String>> {
            Ok(g.dataset("categories")?
                .read_raw::<i64>()?
                .iter()
                .map(|x| x.to_string())
                .collect())
        })?;
        let codes: Vec<i64> = g.dataset("codes")?.read_raw::<i64>()?;
        return Ok(codes
            .iter()
            .map(|&c| {
                if c < 0 {
                    "NA".into()
                } else {
                    cats[c as usize].clone()
                }
            })
            .collect());
    }
    let d = f.dataset(path)?;
    if let Ok(v) = read_strings(&d) {
        return Ok(v);
    }
    if let Ok(v) = d.read_raw::<f64>() {
        return Ok(v.iter().map(|x| x.to_string()).collect());
    }
    if let Ok(v) = d.read_raw::<i64>() {
        return Ok(v.iter().map(|x| x.to_string()).collect());
    }
    if let Ok(v) = d.read_raw::<bool>() {
        return Ok(v.iter().map(|x| x.to_string()).collect());
    }
    bail!("cannot read {path}")
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (path, out) = (&a[1], &a[2]);
    let chunk: usize = a.get(3).map(|x| x.parse().unwrap()).unwrap_or(50_000);
    let f = hdf5::File::open(path).with_context(|| path.clone())?;
    let mpath = if f.group("raw/X").is_ok() {
        "raw/X"
    } else {
        "X"
    };
    let syms =
        read_any(&f, "raw/var/feature_name").or_else(|_| read_any(&f, "var/feature_name"))?;
    let m = f.group(mpath)?;
    let indptr: Vec<i64> = m.dataset("indptr")?.read_raw::<i64>()?;
    let nc = indptr.len() - 1;
    // obs dump
    {
        let obs = f.group("obs")?;
        let mut cols: Vec<(String, Vec<String>)> = Vec::new();
        let idx: String = obs
            .attr("_index")
            .ok()
            .and_then(|x| x.read_scalar::<VarLenUnicode>().ok())
            .map(|s| s.as_str().to_string())
            .unwrap_or("_index".into());
        if let Ok(v) = read_any(&f, &format!("obs/{idx}")) {
            cols.push(("cell_id".into(), v));
        }
        for n in obs.member_names()? {
            if n == idx || n == "__categories" {
                continue;
            }
            if let Ok(v) = read_any(&f, &format!("obs/{n}")) {
                if v.len() == nc {
                    cols.push((n, v));
                }
            }
        }
        let mut w = GzEncoder::new(
            BufWriter::new(std::fs::File::create(format!("{out}.obs.tsv.gz"))?),
            Compression::fast(),
        );
        writeln!(
            w,
            "{}",
            cols.iter()
                .map(|c| c.0.as_str())
                .collect::<Vec<_>>()
                .join("\t")
        )?;
        let mut line = String::new();
        for i in 0..nc {
            line.clear();
            for (j, (_, v)) in cols.iter().enumerate() {
                if j > 0 {
                    line.push('\t');
                }
                line.push_str(&v[i].replace(['\t', '\n'], " "));
            }
            writeln!(w, "{line}")?;
        }
        w.finish()?;
    }
    let ng = syms.len();
    let mut pidx = vec![u16::MAX; ng];
    let mut found = Vec::new();
    for (k, g) in PANEL.iter().enumerate() {
        if let Some(i) = syms.iter().position(|s| s == g) {
            pidx[i] = k as u16;
            found.push(*g);
        }
    }
    std::fs::write(format!("{out}.genes.txt"), PANEL.join("\n") + "\n")?;
    let np = PANEL.len();
    let mut w = BufWriter::new(std::fs::File::create(format!("{out}.cells.bin"))?);
    let indptr = Arc::new(indptr);
    for item in prefetch_csr(path, mpath, indptr.clone(), row_ranges(nc, chunk, 1)) {
        let (_r0, p, ix, v) = item?;
        let n = p.len() - 1;
        let rec: Vec<(u32, Vec<u16>)> = (0..n)
            .into_par_iter()
            .map(|c| {
                let (lo, hi) = (p[c], p[c + 1]);
                let mut cnt = vec![0u16; np];
                let mut tot = 0f64;
                for q in lo..hi {
                    tot += v[q] as f64;
                    let k = pidx[ix[q] as usize];
                    if k != u16::MAX {
                        cnt[k as usize] = (v[q].round() as u32).min(65535) as u16;
                    }
                }
                (tot.round() as u32, cnt)
            })
            .collect();
        for (t, cnt) in rec {
            w.write_all(&t.to_le_bytes())?;
            for x in cnt {
                w.write_all(&x.to_le_bytes())?;
            }
        }
    }
    w.flush()?;
    eprintln!(
        "{path}: {nc} cells, panel {}/{} genes found: {:?}",
        found.len(),
        np,
        found
    );
    Ok(())
}
