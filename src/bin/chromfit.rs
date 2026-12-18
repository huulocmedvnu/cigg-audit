//! chromfit: Amendment 9, accessibility of the Ig loci (kappa J-C, heavy-chain J-Cmu) in ENCODE DNase-seq peaks.
//! usage: chromfit <GRCh38.gtf.gz> <encode_dnase_peaks.tsv> <peak_dir> <model_list.csv.gz> <rnaseq_tpm.csv> <out_dir>
use anyhow::{Context, Result};
use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, Read, Write};

const IGC: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGKC", "IGLC1", "IGLC2",
    "IGLC3", "IGLC7",
];

fn attr<'a>(a: &'a str, key: &str) -> Option<&'a str> {
    let i = a.find(&format!("{key} \""))? + key.len() + 2;
    let j = a[i..].find('"')? + i;
    Some(&a[i..j])
}
fn csv_split(l: &str) -> Vec<String> {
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
}
fn norm(s: &str) -> String {
    s.chars()
        .filter(|c| c.is_ascii_alphanumeric())
        .collect::<String>()
        .to_uppercase()
}
/// P(X >= k), X ~ Binomial(n, p)
fn binom_upper(n: usize, k: usize, p: f64) -> f64 {
    let mut lp = vec![0.0f64; n + 1];
    let ln_fact = |m: usize| (1..=m).map(|i| (i as f64).ln()).sum::<f64>();
    for i in 0..=n {
        lp[i] = ln_fact(n) - ln_fact(i) - ln_fact(n - i)
            + i as f64 * p.ln()
            + (n - i) as f64 * (1.0 - p).ln();
    }
    lp[k..].iter().map(|x| x.exp()).sum::<f64>().min(1.0)
}

#[derive(Clone, Copy)]
struct Win {
    chrom: &'static str,
    s: u64,
    e: u64,
}

struct Peaks {
    by: HashMap<String, Vec<(u64, u64, f64)>>,
    med: f64,
}
impl Peaks {
    fn read(path: &str) -> Result<Peaks> {
        let gz = flate2::read::GzDecoder::new(
            std::fs::File::open(path).with_context(|| path.to_string())?,
        );
        let mut by: HashMap<String, Vec<(u64, u64, f64)>> = HashMap::new();
        let mut sig = vec![];
        for l in std::io::BufReader::new(gz).lines() {
            let l = l?;
            let x: Vec<&str> = l.split('\t').collect();
            if x.len() < 7 {
                continue;
            }
            let v: f64 = x[6].parse().unwrap_or(f64::NAN);
            sig.push(v);
            by.entry(x[0].to_string())
                .or_default()
                .push((x[1].parse()?, x[2].parse()?, v));
        }
        for v in by.values_mut() {
            v.sort_by(|a, b| a.0.cmp(&b.0));
        }
        Ok(Peaks {
            by,
            med: cigg::median(sig),
        })
    }
    /// max signal of peaks overlapping the window
    fn max_in(&self, w: Win) -> f64 {
        let Some(v) = self.by.get(w.chrom) else {
            return f64::NAN;
        };
        // peaks are short; start search a little before the window
        let i0 = v.partition_point(|p| p.0 + 100_000 < w.s);
        v[i0..]
            .iter()
            .take_while(|p| p.0 < w.e)
            .filter(|p| p.1 > w.s)
            .map(|p| p.2)
            .fold(f64::NAN, f64::max)
    }
    fn active(&self, w: Win) -> bool {
        self.max_in(w) >= self.med
    }
}

/// Carcinoma lines of ENCODE without an entry of the same name in the Cell Model Passports:
/// pancreatic (8988T), hepatocellular (HuH-7.5, a HuH-7 subclone) and renal cell carcinoma (RCC)
const CARCINOMA_UNLISTED: &[&str] = &["8988T", "HuH-7.5", "RCC"];

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (gtf, cfg, pdir, mlist, rna_path, odir) = (&a[1], &a[2], &a[3], &a[4], &a[5], &a[6]);
    std::fs::create_dir_all(odir)?;
    // elements from the GTF
    let mut genes: HashMap<String, (String, u64, u64, char)> = HashMap::new();
    let mut chrom_len: HashMap<String, u64> = HashMap::new();
    let gz = flate2::read::GzDecoder::new(std::fs::File::open(gtf)?);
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
        let m = chrom_len.entry(c.clone()).or_default();
        *m = (*m).max(e);
        if let Some(g) = attr(f[8], "gene_name") {
            if g.starts_with("IGKJ")
                || g.starts_with("IGHJ")
                || g.starts_with("IGLJ")
                || ["IGKC", "IGHM", "IGLC7", "GAPDH", "CD79A"].contains(&g)
            {
                // canonical loci only (orphon copies elsewhere are ignored)
                let canon = match &g[..3] {
                    "IGK" => c == "chr2",
                    "IGH" => c == "chr14",
                    "IGL" => c == "chr22",
                    _ => true,
                };
                if canon {
                    genes.insert(g.to_string(), (c, s, e, f[6].chars().next().unwrap()));
                }
            }
        }
    }
    let span = |pre: &str, extra: &[(&str, bool)]| -> Result<Win> {
        // J genes fully, plus extra genes (whole gene, or only the 5' end when flag is true)
        let mut lo = u64::MAX;
        let mut hi = 0;
        let anchor = extra
            .first()
            .and_then(|(g, _)| genes.get(*g))
            .map(|v| (v.0.clone(), v.1));
        for (g, v) in &genes {
            // J genes on the chromosome of the C gene and within 500 kb of it (excludes orphons)
            let near = anchor
                .as_ref()
                .map(|(c, p)| v.0 == *c && v.1.abs_diff(*p) < 500_000)
                .unwrap_or(true);
            if g.starts_with(pre) && near {
                lo = lo.min(v.1);
                hi = hi.max(v.2);
            }
        }
        for (g, five) in extra {
            let v = genes.get(*g).context("gene")?;
            let (s, e) = if *five {
                let p = if v.3 == '+' { v.1 } else { v.2 };
                (p, p)
            } else {
                (v.1, v.2)
            };
            lo = lo.min(s);
            hi = hi.max(e);
        }
        let c: &'static str = Box::leak(
            genes
                .iter()
                .find(|(g, _)| g.starts_with(pre))
                .unwrap()
                .1
                 .0
                .clone()
                .into_boxed_str(),
        );
        Ok(Win {
            chrom: c,
            s: lo,
            e: hi,
        })
    };
    let igk = span("IGKJ", &[("IGKC", false)])?;
    let igh = span("IGHJ", &[("IGHM", true)])?;
    let igl = span("IGLJ", &[("IGLC7", false)])?;
    let tss = |g: &str| -> Result<Win> {
        let v = genes.get(g).context("gene")?;
        let p = if v.3 == '+' { v.1 } else { v.2 };
        Ok(Win {
            chrom: Box::leak(v.0.clone().into_boxed_str()),
            s: p.saturating_sub(1000),
            e: p + 1000,
        })
    };
    let (gapdh, cd79a) = (tss("GAPDH")?, tss("CD79A")?);
    // model list: normalised name -> (model_id, cancer_type)
    let mut s = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(mlist)?).read_to_string(&mut s)?;
    let recs = cigg::csv_records(&s);
    let mut ml = recs.into_iter();
    let head = ml.next().unwrap();
    let col = |n: &str| head.iter().position(|x| x == n).unwrap();
    let (c_id, c_name, c_syn, c_ct) = (
        col("model_id"),
        col("model_name"),
        col("synonyms"),
        col("cancer_type"),
    );
    let mut cmp: HashMap<String, (String, String)> = HashMap::new();
    for x in ml {
        if x.len() <= c_ct {
            continue;
        }
        cmp.insert(norm(&x[c_name]), (x[c_id].clone(), x[c_ct].clone()));
        for syn in x[c_syn].split(';') {
            if !syn.trim().is_empty() {
                cmp.entry(norm(syn))
                    .or_insert((x[c_id].clone(), x[c_ct].clone()));
            }
        }
    }
    // Ig constant RNA per model (exploratory)
    let mut rna: HashMap<String, f64> = HashMap::new();
    {
        let f = std::io::BufReader::with_capacity(1 << 22, std::fs::File::open(rna_path)?);
        let mut it = f.lines();
        let ids: Vec<String> = csv_split(&it.next().unwrap()?);
        for _ in 0..3 {
            it.next();
        }
        let mut acc: HashMap<usize, f64> = HashMap::new();
        for l in it {
            let x = csv_split(&l?);
            if IGC.contains(&x[1].as_str()) {
                for k in 2..x.len() {
                    if let Ok(v) = x[k].parse::<f64>() {
                        *acc.entry(k).or_default() += v;
                    }
                }
            }
        }
        let mut per: HashMap<String, Vec<f64>> = HashMap::new();
        for (k, v) in acc {
            per.entry(ids[k].clone()).or_default().push(v);
        }
        for (m, v) in per {
            rna.insert(m, v.iter().sum::<f64>() / v.len() as f64);
        }
    }
    // experiments
    let mut rng: u64 = 0x9E3779B97F4A7C15;
    let mut next = || {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        rng
    };
    let (lk, lh) = (igk.e - igk.s, igh.e - igh.s);
    let (ck, ch) = (chrom_len[igk.chrom], chrom_len[igh.chrom]);
    let mut we = std::fs::File::create(format!("{odir}/chromatin_experiments.tsv"))?;
    writeln!(we, "cell_line\tgroup\texperiment\tpeaks_median_signal\tIGK_JC\tIGH_JCmu\tGAPDH\tCD79A\tchance_both")?;
    // line -> (group, model, Vec<(both active, chance)>)
    let mut lines: BTreeMap<String, (String, Option<String>, Vec<(bool, f64)>)> = BTreeMap::new();
    let mut expl: BTreeMap<String, Vec<(bool, bool)>> = BTreeMap::new(); // (heavy, heavy and any light)
    let cfgt = std::fs::read_to_string(cfg)?;
    for l in cfgt.lines().skip(1) {
        let x: Vec<&str> = l.split('\t').collect();
        let (line, exp, file, slims) = (x[0], x[1], x[2], x.get(5).copied().unwrap_or(""));
        let p = Peaks::read(&format!("{pdir}/{file}.bed.gz"))?;
        let key = norm(line);
        let key2 = norm(
            line.trim_end_matches("-S3")
                .split(" clone")
                .next()
                .unwrap_or(line),
        );
        let hit = cmp.get(&key).or_else(|| cmp.get(&key2)).cloned();
        let group = if slims.contains("B cell") {
            "B_positive_control".to_string()
        } else if CARCINOMA_UNLISTED.contains(&line) {
            "carcinoma".to_string()
        } else if hit
            .as_ref()
            .map(|h| h.1.contains("Carcinoma"))
            .unwrap_or(false)
        {
            if hit.as_ref().unwrap().1.starts_with("Small Cell Lung") {
                "SCLC".into()
            } else {
                "carcinoma".into()
            }
        } else {
            "other".into()
        };
        let mut both = 0;
        for _ in 0..1000 {
            let s1 = next() % (ck - lk);
            let s2 = next() % (ch - lh);
            if p.active(Win {
                chrom: igk.chrom,
                s: s1,
                e: s1 + lk,
            }) && p.active(Win {
                chrom: igh.chrom,
                s: s2,
                e: s2 + lh,
            }) {
                both += 1;
            }
        }
        let chance = both as f64 / 1000.0;
        let (ak, ah) = (p.active(igk), p.active(igh));
        expl.entry(line.to_string())
            .or_default()
            .push((ah, ah && (ak || p.active(igl))));
        writeln!(
            we,
            "{line}\t{group}\t{exp}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{:.2}\t{chance:.3}",
            p.med,
            p.max_in(igk),
            p.max_in(igh),
            p.max_in(gapdh),
            p.max_in(cd79a)
        )?;
        let e = lines
            .entry(line.to_string())
            .or_insert((group, hit.map(|h| h.0), vec![]));
        e.2.push((ak && ah, chance));
    }
    let mut sm = std::fs::File::create(format!("{odir}/chromatin_summary.txt"))?;
    writeln!(
        sm,
        "elements: IGK-JC {}:{}-{} ({} bp), IGH-JCmu {}:{}-{} ({} bp)",
        igk.chrom, igk.s, igk.e, lk, igh.chrom, igh.s, igh.e, lh
    )?;
    let mut wl = std::fs::File::create(format!("{odir}/chromatin_lines.tsv"))?;
    writeln!(
        wl,
        "cell_line\tgroup\tmodel_id\texperiments\tactive_ig_loci\tchance\tig_rna_tpm"
    )?;
    let mut grp: BTreeMap<String, Vec<(bool, f64, f64, String)>> = BTreeMap::new();
    for (l, (g, m, v)) in &lines {
        let act = v.iter().filter(|x| x.0).count() * 2 >= v.len();
        let ch = v.iter().map(|x| x.1).sum::<f64>() / v.len() as f64;
        let r = m
            .as_ref()
            .and_then(|m| rna.get(m))
            .copied()
            .unwrap_or(f64::NAN);
        writeln!(
            wl,
            "{l}\t{g}\t{}\t{}\t{act}\t{ch:.3}\t{r:.2}",
            m.clone().unwrap_or_default(),
            v.len()
        )?;
        grp.entry(g.clone())
            .or_default()
            .push((act, ch, r, l.clone()));
    }
    for (g, v) in &grp {
        let k = v.iter().filter(|x| x.0).count();
        let act: Vec<&String> = v.iter().filter(|x| x.0).map(|x| &x.3).collect();
        writeln!(
            sm,
            "{g}\tlines {}\tactive Ig loci {k} ({:.0}%)\tmean chance {:.3}\tactive: {:?}",
            v.len(),
            100.0 * k as f64 / v.len() as f64,
            v.iter().map(|x| x.1).sum::<f64>() / v.len() as f64,
            act
        )?;
    }
    let pos = grp.get("B_positive_control").cloned().unwrap_or_default();
    let mut carc = grp.get("carcinoma").cloned().unwrap_or_default();
    carc.extend(grp.get("SCLC").cloned().unwrap_or_default());
    let pos_rate = pos.iter().filter(|x| x.0).count() as f64 / pos.len().max(1) as f64;
    let kc = carc.iter().filter(|x| x.0).count();
    let rate = kc as f64 / carc.len().max(1) as f64;
    let chance = carc.iter().map(|x| x.1).sum::<f64>() / carc.len().max(1) as f64;
    let p = binom_upper(carc.len(), kc, chance.max(1e-6));
    writeln!(sm, "positive-control rate {pos_rate:.2}; carcinoma rate {rate:.3} ({kc}/{}), mean chance {chance:.3}, binomial P {p:.2e}", carc.len())?;
    let ra: Vec<f64> = carc.iter().filter(|x| x.0).map(|x| x.2).collect();
    let rn: Vec<f64> = carc.iter().filter(|x| !x.0).map(|x| x.2).collect();
    writeln!(sm, "exploratory: carcinoma Ig constant RNA median TPM, active loci {:.2} (n {}), inactive {:.2} (n {})", cigg::median(ra.clone()), ra.iter().filter(|x| x.is_finite()).count(), cigg::median(rn.clone()), rn.iter().filter(|x| x.is_finite()).count())?;
    // exploratory (defined after the pre-specified result): heavy-chain element alone; heavy plus kappa or lambda
    writeln!(
        sm,
        "exploratory: IGL-JC {}:{}-{} ({} bp)",
        igl.chrom,
        igl.s,
        igl.e,
        igl.e - igl.s
    )?;
    for (g, v) in &grp {
        let (mut h, mut hl) = (0, 0);
        for x in v {
            let e = &expl[&x.3];
            if e.iter().filter(|y| y.0).count() * 2 >= e.len() {
                h += 1;
            }
            if e.iter().filter(|y| y.1).count() * 2 >= e.len() {
                hl += 1;
            }
        }
        writeln!(sm, "exploratory {g}	lines {}	IGH-JCmu active {h}	IGH-JCmu and (IGK-JC or IGL-JC) active {hl}", v.len())?;
    }
    let v = if pos_rate >= 0.8 && rate <= chance + 0.05 {
        "CLOSED IN CARCINOMA"
    } else if rate >= 0.3 && p < 1e-3 {
        "OPEN IN CARCINOMA"
    } else {
        "INCONCLUSIVE"
    };
    writeln!(sm, "VERDICT {v}")?;
    eprint!(
        "{}",
        std::fs::read_to_string(format!("{odir}/chromatin_summary.txt"))?
    );
    Ok(())
}
