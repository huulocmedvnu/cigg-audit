//! cellcount: numbers of cells analysed, per atlas dataset and cell class, and per cohort of the other analyses.
//! usage: cellcount <x dir> <datasets.tsv> <results dir> <luca obs.tsv.gz> <out_dir>
//! Reads only tables written by earlier steps (groups.tsv per dataset, primary/samples.tsv, module tables).
use anyhow::Result;
use cigg::{classify, Class};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, Write};

const CLASSES: [(Class, &str); 8] = [
    (Class::Plasma, "plasma"),
    (Class::B, "B"),
    (Class::Epi, "epithelial"),
    (Class::Tnk, "T_NK"),
    (Class::Mye, "myeloid"),
    (Class::Fib, "fibroblast"),
    (Class::Endo, "endothelial"),
    (Class::Other, "other"),
];

fn ci(c: Class) -> usize {
    CLASSES.iter().position(|x| x.0 == c).unwrap()
}

fn tsv(p: &str) -> Result<(Vec<String>, Vec<Vec<String>>)> {
    let t = std::fs::read_to_string(p)?;
    let mut it = t.lines();
    let h = it
        .next()
        .unwrap_or("")
        .split('\t')
        .map(String::from)
        .collect();
    let rows = it
        .map(|l| l.split('\t').map(String::from).collect())
        .collect();
    Ok((h, rows))
}

fn col(h: &[String], n: &str) -> usize {
    h.iter()
        .position(|x| x == n)
        .unwrap_or_else(|| panic!("column {n}"))
}

fn median(mut v: Vec<u64>) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort();
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2] as f64
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2]) as f64
    }
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (xdir, dsfile, res, luca, odir) = (&a[1], &a[2], &a[3], &a[4], &a[5]);
    std::fs::create_dir_all(odir)?;
    let mut sm = std::fs::File::create(format!("{odir}/cell_counts_summary.txt"))?;

    // evaluable samples of the primary analysis (dataset, donor)
    let (h, rows) = tsv(&format!("{res}/primary/samples.tsv"))?;
    let (cd, cn) = (col(&h, "dataset"), col(&h, "donor"));
    let eval: HashSet<(String, String)> = rows
        .iter()
        .map(|r| (r[cd].clone(), r[cn].clone()))
        .collect();

    // atlas datasets
    let (h, rows) = tsv(dsfile)?;
    let (cid, ct) = (col(&h, "dataset_id"), col(&h, "dataset_title"));
    let mut out = std::fs::File::create(format!("{odir}/cell_counts_datasets.tsv"))?;
    let names: Vec<&str> = CLASSES.iter().map(|x| x.1).collect();
    writeln!(
        out,
        "dataset_id\tdataset_title\tassays\tsuspension\tsamples\tevaluable_samples\tcells\tcells_in_evaluable_samples\tmalignant\t{}",
        names.join("\t")
    )?;
    let (mut tot, mut tot_ev, mut tot_mal) = (0u64, 0u64, 0u64);
    let mut tot_cls = [0u64; 8];
    let mut tot_cls_ev = [0u64; 8];
    let (mut n_samp, mut n_ds) = (0usize, 0usize);
    let mut per_ds: Vec<u64> = vec![];
    let mut per_ds_ev: Vec<u64> = vec![];
    let mut per_samp_ev: Vec<u64> = vec![];
    for r in &rows {
        let id = &r[cid];
        let Ok((gh, g)) = tsv(&format!("{xdir}/{id}.groups.tsv")) else {
            continue;
        };
        n_ds += 1;
        let (gc, gd, ga, gs, gn) = (
            col(&gh, "cell_type"),
            col(&gh, "donor"),
            col(&gh, "assay"),
            col(&gh, "suspension"),
            col(&gh, "n_cells"),
        );
        let mut cls = [0u64; 8];
        let (mut cells, mut ev_cells, mut mal) = (0u64, 0u64, 0u64);
        let mut donors: BTreeMap<String, u64> = BTreeMap::new();
        let (mut assays, mut susp) = (HashSet::new(), HashSet::new());
        for x in &g {
            let n: u64 = x[gn].parse()?;
            let k = ci(classify(&x[gc]));
            cls[k] += n;
            cells += n;
            if x[gc].to_lowercase().contains("malignant") {
                mal += n;
            }
            *donors.entry(x[gd].clone()).or_default() += n;
            assays.insert(x[ga].clone());
            susp.insert(x[gs].clone());
            if eval.contains(&(id.clone(), x[gd].clone())) {
                ev_cells += n;
                tot_cls_ev[k] += n;
            }
        }
        let n_ev = donors
            .keys()
            .filter(|d| eval.contains(&(id.clone(), (*d).clone())))
            .count();
        for (d, n) in &donors {
            if eval.contains(&(id.clone(), d.clone())) {
                per_samp_ev.push(*n);
            }
        }
        let mut assays: Vec<String> = assays.into_iter().collect();
        assays.sort();
        let mut susp: Vec<String> = susp.into_iter().collect();
        susp.sort();
        let cs: Vec<String> = cls.iter().map(|v| v.to_string()).collect();
        writeln!(
            out,
            "{id}\t{}\t{}\t{}\t{}\t{n_ev}\t{cells}\t{ev_cells}\t{mal}\t{}",
            r[ct],
            assays.join(","),
            susp.join(","),
            donors.len(),
            cs.join("\t")
        )?;
        n_samp += donors.len();
        tot += cells;
        tot_ev += ev_cells;
        tot_mal += mal;
        for k in 0..8 {
            tot_cls[k] += cls[k];
        }
        per_ds.push(cells);
        if n_ev > 0 {
            per_ds_ev.push(ev_cells);
        }
    }
    let fmt = |v: &[u64; 8]| -> String {
        CLASSES
            .iter()
            .zip(v)
            .map(|(c, n)| format!("{} {n}", c.1))
            .collect::<Vec<_>>()
            .join(", ")
    };
    writeln!(
        sm,
        "atlas: datasets {n_ds}, samples {n_samp}, cells {tot} (malignant {tot_mal})"
    )?;
    writeln!(sm, "atlas cells by class: {}", fmt(&tot_cls))?;
    writeln!(
        sm,
        "atlas cells per dataset: median {:.0}, range {}-{}",
        median(per_ds.clone()),
        per_ds.iter().min().unwrap_or(&0),
        per_ds.iter().max().unwrap_or(&0)
    )?;
    writeln!(
        sm,
        "evaluable samples {} in {} datasets, cells {tot_ev}; cells per evaluable sample median {:.0}, range {}-{}",
        per_samp_ev.len(),
        per_ds_ev.len(),
        median(per_samp_ev.clone()),
        per_samp_ev.iter().min().unwrap_or(&0),
        per_samp_ev.iter().max().unwrap_or(&0)
    )?;
    writeln!(sm, "evaluable cells by class: {}", fmt(&tot_cls_ev))?;

    // LuCA: all primary cells, and cells of the 101 evaluable samples
    let gz = flate2::read::MultiGzDecoder::new(std::fs::File::open(luca)?);
    let mut lines = std::io::BufReader::with_capacity(1 << 22, gz).lines();
    let head: Vec<String> = lines
        .next()
        .unwrap()?
        .split('\t')
        .map(String::from)
        .collect();
    let prim = head.iter().position(|x| x == "is_primary_data");
    let (mut lc, mut lp) = (0u64, 0u64);
    for l in lines {
        let l = l?;
        lc += 1;
        if let Some(p) = prim {
            if matches!(l.split('\t').nth(p), Some("true" | "True" | "1")) {
                lp += 1;
            }
        }
    }
    let (h, rows) = tsv(&format!("{res}/luca_amendment2/luca_samples.tsv"))?;
    let (th, m, t, p) = (
        col(&h, "thr"),
        col(&h, "n_mal"),
        col(&h, "n_tnk"),
        col(&h, "n_pc"),
    );
    let s = |c: usize| -> u64 {
        rows.iter()
            .filter(|r| r[th] == "1000")
            .map(|r| r[c].parse::<u64>().unwrap_or(0))
            .sum()
    };
    let ns = rows.iter().filter(|r| r[th] == "1000").count();
    writeln!(
        sm,
        "LuCA: cells {lc} (primary {lp}); evaluable samples {ns}: malignant {}, T/NK {}, plasma {}",
        s(m),
        s(t),
        s(p)
    )?;

    // SCLC libraries
    let (h, rows) = tsv(&format!("{res}/sclc/sclc_libraries.tsv"))?;
    let cc = col(&h, "class_cells");
    let mut sc: BTreeMap<String, u64> = BTreeMap::new();
    for r in &rows {
        for kv in r[cc].split(',') {
            if let Some((k, v)) = kv.split_once(':') {
                *sc.entry(k.into()).or_default() += v.parse::<u64>().unwrap_or(0);
            }
        }
    }
    let total: u64 = sc.values().sum();
    let parts: Vec<String> = sc.iter().map(|(k, v)| format!("{k} {v}")).collect();
    writeln!(
        sm,
        "SCLC: libraries {}, classified cells {total} ({})",
        rows.len(),
        parts.join(", ")
    )?;

    // CITE-seq lanes
    let (h, rows) = tsv(&format!("{res}/cite/cite_lanes.tsv"))?;
    let (cl, cc, cs) = (col(&h, "lane"), col(&h, "class"), col(&h, "cells"));
    let mut by: BTreeMap<String, u64> = BTreeMap::new();
    let lanes: HashSet<&str> = rows.iter().map(|r| r[cl].as_str()).collect();
    for r in &rows {
        *by.entry(r[cc].clone()).or_default() += r[cs].parse::<u64>().unwrap_or(0);
    }
    let total: u64 = by.values().sum();
    let parts: Vec<String> = by.iter().map(|(k, v)| format!("{k} {v}")).collect();
    writeln!(
        sm,
        "CITE-seq: lanes {}, classified cells {total} ({})",
        lanes.len(),
        parts.join(", ")
    )?;

    // xenografts
    let (h, rows) = tsv(&format!("{res}/xeno/pdx_samples.tsv"))?;
    let (ce, chum, cmus) = (
        col(&h, "eligible"),
        col(&h, "human_cells"),
        col(&h, "mouse_cells"),
    );
    let el: Vec<&Vec<String>> = rows.iter().filter(|r| r[ce] == "true").collect();
    let su = |c: usize| -> u64 { el.iter().map(|r| r[c].parse::<u64>().unwrap_or(0)).sum() };
    writeln!(
        sm,
        "xenografts: eligible samples {}, human cells {}, mouse cells {}",
        el.len(),
        su(chum),
        su(cmus)
    )?;

    // scATAC: cells per group (rows repeat per element, counted once)
    let (h, rows) = tsv(&format!("{res}/atac/atac_groups.tsv"))?;
    let (cs, cg, cc, ce) = (
        col(&h, "sample"),
        col(&h, "group"),
        col(&h, "cells"),
        col(&h, "element"),
    );
    let mut by: BTreeMap<String, u64> = BTreeMap::new();
    let samples: HashSet<&str> = rows.iter().map(|r| r[cs].as_str()).collect();
    for r in rows.iter().filter(|r| r[ce] == "IGH-JCmu") {
        *by.entry(r[cg].clone()).or_default() += r[cc].parse::<u64>().unwrap_or(0);
    }
    let total: u64 = by.values().sum();
    let parts: Vec<String> = by.iter().map(|(k, v)| format!("{k} {v}")).collect();
    writeln!(
        sm,
        "scATAC: samples {}, labelled cells {total} ({})",
        samples.len(),
        parts.join(", ")
    )?;
    let mut crc: BTreeMap<String, u64> = BTreeMap::new();
    for r in rows
        .iter()
        .filter(|r| r[ce] == "IGH-JCmu" && r[cs].starts_with("CRC"))
    {
        *crc.entry(r[cg].clone()).or_default() += r[cc].parse::<u64>().unwrap_or(0);
    }
    let total: u64 = crc.values().sum();
    let parts: Vec<String> = crc.iter().map(|(k, v)| format!("{k} {v}")).collect();
    writeln!(
        sm,
        "scATAC colorectal tumours: labelled cells {total} ({})",
        parts.join(", ")
    )?;

    // cell lines
    let (h, rows) = tsv(&format!("{res}/cell_lines/cellline_lines.tsv"))?;
    let cs = col(&h, "set");
    let mut by: HashMap<String, usize> = HashMap::new();
    for r in &rows {
        *by.entry(r[cs].clone()).or_default() += 1;
    }
    let mut parts: Vec<String> = by.iter().map(|(k, v)| format!("{k} {v}")).collect();
    parts.sort();
    writeln!(sm, "cell lines (proteomic sets): {}", parts.join(", "))?;
    drop(sm);
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/cell_counts_summary.txt"))?
    );
    Ok(())
}
