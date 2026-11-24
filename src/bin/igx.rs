//! igx: stream a CELLxGENE h5ad once; per group (cell_type, tissue, disease, donor|sample, assay, suspension)
//! sum raw counts of an Ig + marker panel over primary cells; per-cell records for all primary cells.
//! usage: igx <file.h5ad> <out_prefix> [chunk_cells=50000]
//! writes <out>.groups.tsv, <out>.panel_genes.txt, <out>.pb.tsv (gid, gene, umi), <out>.cells.bin
//!        (per primary cell u32: gid, N, Ig constant UMI, plasma marker UMI, epithelial marker UMI), <out>.info.txt
use anyhow::{bail, Context, Result};
use cigg::fastcsr::{prefetch_csr, row_ranges};
use hdf5::types::{VarLenAscii, VarLenUnicode};
use rayon::prelude::*;
use std::collections::HashMap;
use std::io::{BufWriter, Write};
use std::sync::Arc;

pub const IGC: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGHE", "IGKC", "IGLC1",
    "IGLC2", "IGLC3", "IGLC7", "IGLL5",
];
pub const PLASMA: &[&str] = &["JCHAIN", "MZB1", "DERL3", "TNFRSF17"];
pub const EPI: &[&str] = &["EPCAM", "KRT8", "KRT18", "KRT19", "CDH1"];
const OTHER: &[&str] = &[
    "FCRL5", "CD79A", "MS4A1", "PTPRC", "PIGR", "HBB", "HBA1", "HBA2", "LYZ", "CD3E", "COL1A1",
    "PECAM1", "MALAT1",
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
fn read_labels(f: &hdf5::File, path: &str) -> Result<Vec<String>> {
    if let Ok(g) = f.group(path) {
        let cats = read_strings(&g.dataset("categories")?).or_else(|_| {
            g.dataset("categories")?
                .read_raw::<i64>()
                .map(|v| v.iter().map(|x| x.to_string()).collect())
                .map_err(anyhow::Error::from)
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
    if let Ok(v) = d.read_raw::<bool>() {
        return Ok(v.iter().map(|x| x.to_string()).collect());
    }
    if let Ok(v) = d.read_raw::<i64>() {
        return Ok(v.iter().map(|x| x.to_string()).collect());
    }
    bail!("cannot read {path}")
}

fn is_ig_gene(s: &str) -> bool {
    if IGC.contains(&s) {
        return true;
    }
    let b = s.as_bytes();
    b.len() > 4
        && &b[..2] == b"IG"
        && matches!(b[2], b'H' | b'K' | b'L')
        && b[3] == b'V'
        && b[4].is_ascii_digit()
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
        read_labels(&f, "raw/var/feature_name").or_else(|_| read_labels(&f, "var/feature_name"))?;
    let m = f.group(mpath)?;
    let data = m.dataset("data")?;
    let indptr: Vec<i64> = m.dataset("indptr")?.read_raw::<i64>()?;
    let nc = indptr.len() - 1;
    let probe = data.read_slice_1d::<f32, _>(0..(indptr[nc] as usize).min(200_000))?;
    if probe.iter().any(|x| (x - x.round()).abs() > 1e-3) {
        bail!("{path}: {mpath} is not raw integer counts");
    }
    let fields = [
        "cell_type",
        "tissue",
        "disease",
        "donor_id",
        "assay",
        "suspension_type",
    ];
    let mut cols: Vec<Vec<String>> = fields
        .iter()
        .map(|k| read_labels(&f, &format!("obs/{k}")))
        .collect::<Result<_>>()?;
    let extra_list = std::env::var("IG_EXTRA").unwrap_or_else(|_| {
        "sample_id,sample,Sample,library_id,sample_uuid,library_uuid,orig.ident,patient_sample,batch".into()
    });
    let mut extra_used = String::from("none");
    for c in extra_list.split(',') {
        if let Ok(v) = read_labels(&f, &format!("obs/{c}")) {
            if v.len() == nc {
                for i in 0..nc {
                    cols[3][i] = format!("{}|{}", cols[3][i], v[i]);
                }
                extra_used = c.to_string();
                break;
            }
        }
    }
    let primary: Vec<bool> = read_labels(&f, "obs/is_primary_data")
        .map(|v| {
            v.iter()
                .map(|x| x == "true" || x == "True" || x == "1")
                .collect()
        })
        .unwrap_or_else(|_| vec![true; nc]);
    let mut gid: HashMap<String, u32> = HashMap::new();
    let mut gkeys: Vec<String> = Vec::new();
    let cg: Vec<u32> = (0..nc)
        .map(|i| {
            let k = cols
                .iter()
                .map(|c| c[i].replace('\t', " "))
                .collect::<Vec<_>>()
                .join("\t");
            let n = gid.len() as u32;
            *gid.entry(k.clone()).or_insert_with(|| {
                gkeys.push(k);
                n
            })
        })
        .collect();
    drop(cols);
    // panel
    let ng = syms.len();
    let mut pidx = vec![u16::MAX; ng];
    let mut pnames: Vec<String> = Vec::new();
    let mut role = vec![0u8; ng]; // 1 Ig constant, 2 plasma marker, 3 epithelial marker
    for g in 0..ng {
        let s = syms[g].as_str();
        if is_ig_gene(s) || PLASMA.contains(&s) || EPI.contains(&s) || OTHER.contains(&s) {
            pidx[g] = pnames.len() as u16;
            pnames.push(s.to_string());
        }
        role[g] = if IGC.contains(&s) {
            1
        } else if PLASMA.contains(&s) {
            2
        } else if EPI.contains(&s) {
            3
        } else {
            0
        };
    }
    let np = pnames.len();
    let ngrp = gkeys.len();
    let mut pb = vec![0u64; ngrp * np];
    let mut gn = vec![[0u64; 2]; ngrp]; // cells, total UMI
    let mut wc = BufWriter::new(std::fs::File::create(format!("{out}.cells.bin"))?);
    let indptr = Arc::new(indptr);
    for item in prefetch_csr(path, mpath, indptr.clone(), row_ranges(nc, chunk, 1)) {
        let (r0, p, ix, v) = item?;
        let n = p.len() - 1;
        let rec: Vec<([u32; 5], Vec<(u16, u32)>)> = (0..n)
            .into_par_iter()
            .map(|c| {
                let (lo, hi) = (p[c], p[c + 1]);
                let mut r = [cg[r0 + c], 0, 0, 0, 0];
                let mut pv = Vec::new();
                if !primary[r0 + c] {
                    r[0] = u32::MAX;
                    return (r, pv);
                }
                let mut tot = 0f64;
                for q in lo..hi {
                    let val = v[q];
                    tot += val as f64;
                    let g = ix[q] as usize;
                    let u = val.round() as u32;
                    match role[g] {
                        1 => r[2] += u,
                        2 => r[3] += u,
                        3 => r[4] += u,
                        _ => {}
                    }
                    if pidx[g] != u16::MAX && u > 0 {
                        pv.push((pidx[g], u));
                    }
                }
                r[1] = tot.round() as u32;
                (r, pv)
            })
            .collect();
        for (r, pv) in &rec {
            if r[0] == u32::MAX {
                continue;
            }
            let g = r[0] as usize;
            gn[g][0] += 1;
            gn[g][1] += r[1] as u64;
            for &(k, u) in pv {
                pb[g * np + k as usize] += u as u64;
            }
            for x in r {
                wc.write_all(&x.to_le_bytes())?;
            }
        }
    }
    wc.flush()?;
    std::fs::write(format!("{out}.panel_genes.txt"), pnames.join("\n") + "\n")?;
    let mut wg = BufWriter::new(std::fs::File::create(format!("{out}.groups.tsv"))?);
    writeln!(
        wg,
        "gid\tcell_type\ttissue\tdisease\tdonor\tassay\tsuspension\tn_cells\tumi"
    )?;
    for (i, k) in gkeys.iter().enumerate() {
        if gn[i][0] > 0 {
            writeln!(wg, "{i}\t{k}\t{}\t{}", gn[i][0], gn[i][1])?;
        }
    }
    drop(wg);
    let mut wp = BufWriter::new(std::fs::File::create(format!("{out}.pb.tsv"))?);
    writeln!(wp, "gid\tgene\tumi")?;
    for g in 0..ngrp {
        for k in 0..np {
            let u = pb[g * np + k];
            if u > 0 {
                writeln!(wp, "{g}\t{}\t{u}", pnames[k])?;
            }
        }
    }
    drop(wp);
    let nprim = primary.iter().filter(|&&x| x).count();
    std::fs::write(
        format!("{out}.info.txt"),
        format!("cells {nc}\nprimary {nprim}\nmatrix {mpath}\nextra {extra_used}\npanel_genes {np}\ngroups {ngrp}\n"),
    )?;
    eprintln!("{path}: {nc} cells ({nprim} primary), panel {np}, extra {extra_used}");
    Ok(())
}
