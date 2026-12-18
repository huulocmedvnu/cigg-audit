//! pdxfit: Amendment 10 X, species origin of Ig transcripts in human tumour cells of mouse xenografts.
//! usage: pdxfit <pdx_samples.tsv> <dir with one sub-directory per sample prefix> <out_dir>
//!        pdxfit <pdx_samples.tsv> --table <per-sample table of an earlier run> <out_dir>
//! Libraries deposited in two series (column duplicate_of) are counted once.
//! Each sample directory holds barcodes.tsv.gz, features.tsv.gz and matrix.mtx.gz (10x, combined reference).
use anyhow::Result;
use std::io::{BufRead, Write};

const HUMAN_IG: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGKC", "IGLC1", "IGLC2",
    "IGLC3", "IGLC7",
];
const MOUSE_IG: &[&str] = &[
    "Ighg1", "Ighg2b", "Ighg2c", "Ighg3", "Igha", "Ighm", "Igkc", "Iglc1", "Iglc2", "Iglc3",
];
const MOUSE_PM: &[&str] = &["Jchain", "Mzb1", "Derl3", "Tnfrsf17"];
const PREFIXES: &[&str] = &[
    "GRCh38_", "GRCh38-", "hg19_", "hg19-", "hg38_", "mm10___", "mm10_", "mm10-", "GRCm39_",
    "GRCm38_",
];

fn symbol(name: &str) -> String {
    let mut s = name;
    for p in PREFIXES {
        if let Some(r) = s.strip_prefix(p) {
            s = r;
            break;
        }
    }
    match s {
        "IGJ" => "JCHAIN".into(),
        "Igj" => "Jchain".into(),
        _ => s.to_string(),
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Role {
    None,
    HIg,
    MIg,
    HJ,
    HM,
    MJ,
    MPm,
}

#[derive(Default, Clone)]
struct Cell {
    hum: f64,
    mus: f64,
    hig: f64,
    mig: f64,
    hj: f64,
    hm: f64,
    mj: f64,
    mpm: f64,
}

fn gz_lines(
    p: &str,
) -> Result<std::io::Lines<std::io::BufReader<flate2::read::MultiGzDecoder<std::fs::File>>>> {
    Ok(std::io::BufReader::with_capacity(
        1 << 22,
        flate2::read::MultiGzDecoder::new(std::fs::File::open(p)?),
    )
    .lines())
}

struct Res {
    series: String,
    sample: String,
    host: String,
    seen: bool,
    eligible: bool,
    note: String,
    n_h: usize,
    n_m: usize,
    n_mixed: usize,
    n_hpc: usize,
    n_mpc: usize,
    m_cpm: f64,
    h_cpm: f64,
    share: f64,
    f_mig: f64,
    f_hig: f64,
    l_mouse: f64,
}

fn run(dir: &str, series: &str, sample: &str, host: &str, seen: bool) -> Result<Res> {
    let mut r = Res {
        series: series.into(),
        sample: sample.into(),
        host: host.into(),
        seen,
        eligible: false,
        note: String::new(),
        n_h: 0,
        n_m: 0,
        n_mixed: 0,
        n_hpc: 0,
        n_mpc: 0,
        m_cpm: f64::NAN,
        h_cpm: f64::NAN,
        share: f64::NAN,
        f_mig: f64::NAN,
        f_hig: f64::NAN,
        l_mouse: f64::NAN,
    };
    // features: species and role
    let mut mouse_feat: Vec<bool> = vec![];
    let mut role: Vec<Role> = vec![];
    let (mut has_h, mut has_m, mut h_igkc, mut m_igkc) = (false, false, false, false);
    for l in gz_lines(&format!("{dir}/features.tsv.gz"))? {
        let l = l?;
        let f: Vec<&str> = l.split('\t').collect();
        let id = f[0];
        let name = f.get(1).copied().unwrap_or(id);
        let is_m = id.contains("ENSMUSG") || name.starts_with("mm10") || name.starts_with("GRCm");
        let is_h =
            !is_m && (id.contains("ENSG") || name.starts_with("GRCh") || name.starts_with("hg"));
        has_h |= is_h;
        has_m |= is_m;
        let s = symbol(name);
        let ro = if is_h && HUMAN_IG.contains(&s.as_str()) {
            h_igkc |= s == "IGKC";
            Role::HIg
        } else if is_m && MOUSE_IG.contains(&s.as_str()) {
            m_igkc |= s == "Igkc";
            Role::MIg
        } else if is_h && s == "JCHAIN" {
            Role::HJ
        } else if is_h && s == "MZB1" {
            Role::HM
        } else if is_m && s == "Jchain" {
            Role::MJ
        } else if is_m && MOUSE_PM.contains(&s.as_str()) {
            Role::MPm
        } else {
            Role::None
        };
        mouse_feat.push(is_m);
        role.push(ro);
    }
    if !(has_h && has_m && h_igkc && m_igkc) {
        r.note = format!(
            "reference lacks: {}",
            [
                (!has_h, "human"),
                (!has_m, "mouse"),
                (!h_igkc, "IGKC"),
                (!m_igkc, "Igkc")
            ]
            .iter()
            .filter(|x| x.0)
            .map(|x| x.1)
            .collect::<Vec<_>>()
            .join(",")
        );
        return Ok(r);
    }
    // matrix
    let mut cells: Vec<Cell> = vec![];
    let mut header = false;
    for l in gz_lines(&format!("{dir}/matrix.mtx.gz"))? {
        let l = l?;
        if l.starts_with('%') {
            continue;
        }
        let mut it = l.split_ascii_whitespace();
        let (a, b, c) = (it.next().unwrap(), it.next().unwrap(), it.next().unwrap());
        if !header {
            header = true;
            cells = vec![Cell::default(); b.parse()?];
            continue;
        }
        let (g, k, v): (usize, usize, f64) =
            (a.parse::<usize>()? - 1, b.parse::<usize>()? - 1, c.parse()?);
        let x = &mut cells[k];
        if mouse_feat[g] {
            x.mus += v;
        } else {
            x.hum += v;
        }
        match role[g] {
            Role::HIg => x.hig += v,
            Role::MIg => x.mig += v,
            Role::HJ => x.hj += v,
            Role::HM => x.hm += v,
            Role::MJ => {
                x.mj += v;
                x.mpm += v
            }
            Role::MPm => x.mpm += v,
            Role::None => {}
        }
    }
    // species calls
    let (mut tum, mut mpc): (Vec<&Cell>, Vec<&Cell>) = (vec![], vec![]);
    for x in &cells {
        let t = x.hum + x.mus;
        if t < 500.0 {
            continue;
        }
        if x.mus < 0.1 * t {
            r.n_h += 1;
            if x.hj >= 1.0 && x.hm >= 1.0 && x.hig >= 0.01 * t {
                r.n_hpc += 1;
            } else {
                tum.push(x);
            }
        } else if x.hum < 0.1 * t {
            r.n_m += 1;
            if x.mj >= 1.0 && x.mig >= 0.01 * t {
                r.n_mpc += 1;
                mpc.push(x);
            }
        } else {
            r.n_mixed += 1;
        }
    }
    if r.n_h < 300 {
        r.note = format!("{} human cells", r.n_h);
        return Ok(r);
    }
    r.eligible = true;
    let tot: f64 = tum.iter().map(|x| x.hum + x.mus).sum();
    let mig: f64 = tum.iter().map(|x| x.mig).sum();
    let hig: f64 = tum.iter().map(|x| x.hig).sum();
    r.m_cpm = 1e6 * mig / tot;
    r.h_cpm = 1e6 * hig / tot;
    r.share = if mig + hig > 0.0 {
        mig / (mig + hig)
    } else {
        f64::NAN
    };
    let n = tum.len() as f64;
    r.f_mig = tum.iter().filter(|x| x.mig >= 1.0).count() as f64 / n;
    r.f_hig = tum.iter().filter(|x| x.hig >= 1.0).count() as f64 / n;
    if !mpc.is_empty() {
        let q_t = cigg::marker_ratio(mig, tum.iter().map(|x| x.mpm).sum::<f64>());
        let q_p = (mpc.iter().map(|x| x.mig).sum::<f64>() + 0.5)
            / (mpc.iter().map(|x| x.mpm).sum::<f64>() + 0.5);
        r.l_mouse = (q_t / q_p).log2();
    }
    Ok(r)
}

/// Per-sample table written by an earlier run (values as printed there).
fn from_table(p: &str) -> Result<Vec<Res>> {
    let text = std::fs::read_to_string(p)?;
    let mut out = vec![];
    for l in text.lines().skip(1) {
        let f: Vec<&str> = l.split('\t').collect();
        out.push(Res {
            series: f[0].into(),
            sample: f[1].into(),
            host: f[2].into(),
            seen: f[3] == "true",
            eligible: f[4] == "true",
            note: f[5].into(),
            n_h: f[6].parse()?,
            n_m: f[7].parse()?,
            n_mixed: f[8].parse()?,
            n_hpc: f[9].parse()?,
            n_mpc: f[10].parse()?,
            m_cpm: f[11].parse()?,
            h_cpm: f[12].parse()?,
            share: f[13].parse()?,
            f_mig: f[14].parse()?,
            f_hig: f[15].parse()?,
            l_mouse: f[16].parse()?,
        });
    }
    Ok(out)
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let table = a[2] == "--table";
    let (cfg, root, odir) = if table {
        (&a[1], &a[3], &a[4])
    } else {
        (&a[1], &a[2], &a[3])
    };
    std::fs::create_dir_all(odir)?;
    let text = std::fs::read_to_string(cfg)?;
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| head.iter().position(|x| *x == n).unwrap();
    let c_dup = col("duplicate_of");
    let (c_se, c_sa, c_pr, c_ho, c_rd) = (
        col("series"),
        col("sample"),
        col("prefix"),
        col("host"),
        col("read_before_plan"),
    );
    let mut res: Vec<Res> = vec![];
    if table {
        let dup: std::collections::HashSet<&str> = lines
            .clone()
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .filter(|f| f[c_dup] != "-")
            .map(|f| f[c_sa])
            .collect();
        res = from_table(root)?;
        res.retain(|x| !dup.contains(x.sample.as_str()));
        lines = "".lines();
    }
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        if f[c_dup] != "-" {
            continue;
        }
        let dir = format!("{root}/{}", f[c_pr].trim_end_matches(['_', '.']));
        if !std::path::Path::new(&format!("{dir}/matrix.mtx.gz")).exists() {
            continue;
        }
        let x = run(&dir, f[c_se], f[c_sa], f[c_ho], f[c_rd] == "yes")?;
        eprintln!(
            "{} {} eligible {} {}",
            x.series, x.sample, x.eligible, x.note
        );
        res.push(x);
    }
    let mut w = std::fs::File::create(format!("{odir}/pdx_samples.tsv"))?;
    writeln!(w, "series\tsample\thost\tread_before_plan\teligible\tnote\thuman_cells\tmouse_cells\tmixed\thuman_plasma\tmouse_plasma\tmouse_Ig_CPM\thuman_Ig_CPM\tmouse_share\tfrac_mouseIg\tfrac_humanIg\tL_mouse")?;
    for x in &res {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.3}\t{:.4}\t{:.4}\t{:.2}",
            x.series,
            x.sample,
            x.host,
            x.seen,
            x.eligible,
            x.note,
            x.n_h,
            x.n_m,
            x.n_mixed,
            x.n_hpc,
            x.n_mpc,
            x.m_cpm,
            x.h_cpm,
            x.share,
            x.f_mig,
            x.f_hig,
            x.l_mouse
        )?;
    }
    let mut sm = std::fs::File::create(format!("{odir}/pdx_summary.txt"))?;
    for (label, keep) in [
        ("all eligible samples", None),
        (
            "confirmation subset (not read before the plan)",
            Some(false),
        ),
    ] {
        let el: Vec<&Res> = res
            .iter()
            .filter(|x| x.eligible && keep.is_none_or(|k| x.seen == k))
            .collect();
        let bdef: Vec<&Res> = el.iter().copied().filter(|x| x.host != "nude").collect();
        let rich: Vec<&Res> = el
            .iter()
            .copied()
            .filter(|x| x.host == "nude" && x.n_mpc >= 20)
            .collect();
        let med_m_bdef = cigg::median(bdef.iter().map(|x| x.m_cpm).collect());
        let med_h = cigg::median(el.iter().map(|x| x.h_cpm).collect());
        let rich_s: Vec<f64> = rich.iter().map(|x| x.share).collect();
        let n_hi = rich_s.iter().filter(|s| **s >= 0.8).count();
        let n_lo = rich_s.iter().filter(|s| **s < 0.5).count();
        writeln!(sm, "== {label}")?;
        writeln!(
            sm,
            "eligible samples {} (nude {}, B-cell-deficient {}), plasma-rich nude samples {}",
            el.len(),
            el.len() - bdef.len(),
            bdef.len(),
            rich.len()
        )?;
        writeln!(sm, "mapping control: median mouse Ig CPM in human tumour cells of B-cell-deficient hosts {:.2}", med_m_bdef)?;
        writeln!(
            sm,
            "plasma-rich nude samples with mouse share >= 0.8: {}/{}; < 0.5: {}/{}",
            n_hi,
            rich.len(),
            n_lo,
            rich.len()
        )?;
        writeln!(
            sm,
            "median human Ig CPM in human tumour cells, all eligible {:.2}",
            med_h
        )?;
        writeln!(
            sm,
            "median mouse Ig CPM in human tumour cells, plasma-rich nude {:.2}",
            cigg::median(rich.iter().map(|x| x.m_cpm).collect())
        )?;
        writeln!(sm, "median L (mouse Ig vs mouse plasma markers) in human tumour cells, plasma-rich nude {:.2}", cigg::median(rich.iter().map(|x| x.l_mouse).collect()))?;
        let nude: Vec<&Res> = el
            .iter()
            .copied()
            .filter(|x| x.host == "nude" && x.n_m > 0)
            .collect();
        if nude.len() >= 4 {
            let mf: Vec<f64> = nude.iter().map(|x| x.n_mpc as f64 / x.n_m as f64).collect();
            let mc: Vec<f64> = nude.iter().map(|x| x.m_cpm).collect();
            let r = cigg::spearman_rho(&mf, &mc);
            let n = nude.len() as f64;
            let pv = cigg::student_p(r * ((n - 2.0) / (1.0 - r * r)).sqrt(), n - 2.0);
            writeln!(sm, "exploratory: Spearman rho of mouse Ig CPM with mouse plasma fraction, nude samples (n {}) {:.2} (P {:.2e})", nude.len(), r, pv)?;
        }
        let v = if bdef.is_empty() || !(med_m_bdef <= 5.0) {
            "INCONCLUSIVE (mapping control not met)"
        } else if !rich.is_empty() && 3 * n_hi >= 2 * rich.len() && med_h < 29.0 {
            "AMBIENT-CONSISTENT"
        } else if med_h >= 147.0 && 2 * n_lo > rich.len() {
            "INTRINSIC-SUPPORTED"
        } else {
            "INCONCLUSIVE"
        };
        writeln!(sm, "VERDICT {v}")?;
    }
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/pdx_summary.txt"))?
    );
    Ok(())
}
