//! samig: per-barcode UMI counts of panel genes from SAM text (sam-dump of region queries on a Cell Ranger
//! cSRA run that keeps CB/UB tags). Reads: primary, MAPQ 255, with CB and UB; assigned to a gene when the
//! aligned span overlaps one panel gene's exons only; UMIs deduplicated per (CB, UB, gene).
//! usage: sam-dump ... | samig <panel_exons.tsv> <out_prefix>
//! writes <out>.bc.tsv (barcode, panel genes as columns), <out>.info.txt
use anyhow::Result;
use std::collections::{HashMap, HashSet};
use std::io::{BufRead, BufWriter, Write};

fn aligned_len(cigar: &[u8]) -> u64 {
    let (mut n, mut len) = (0u64, 0u64);
    for &c in cigar {
        if c.is_ascii_digit() {
            n = n * 10 + (c - b'0') as u64;
        } else {
            if matches!(c, b'M' | b'D' | b'N' | b'=' | b'X') {
                len += n;
            }
            n = 0;
        }
    }
    len
}

fn main() -> Result<()> {
    let a: Vec<String> = std::env::args().collect();
    let (exf, out) = (&a[1], &a[2]);
    let mut genes: Vec<String> = Vec::new();
    let mut gid: HashMap<String, u16> = HashMap::new();
    let mut ex: HashMap<String, Vec<(u64, u64, u16)>> = HashMap::new();
    for l in std::fs::read_to_string(exf)?.lines() {
        let x: Vec<&str> = l.split('\t').collect();
        let n = genes.len() as u16;
        let g = *gid.entry(x[0].to_string()).or_insert_with(|| {
            genes.push(x[0].to_string());
            n
        });
        ex.entry(x[1].to_string())
            .or_default()
            .push((x[2].parse()?, x[3].parse()?, g));
    }
    let mut maxlen: HashMap<String, u64> = HashMap::new();
    for (c, v) in ex.iter_mut() {
        v.sort();
        maxlen.insert(c.clone(), v.iter().map(|x| x.1 - x.0).max().unwrap_or(0));
    }
    let mut seen: HashSet<u64> = HashSet::new();
    let mut counts: HashMap<Vec<u8>, HashMap<u16, u32>> = HashMap::new();
    let (mut nrec, mut used, mut ambig) = (0u64, 0u64, 0u64);
    let stdin = std::io::stdin();
    let mut line = Vec::new();
    let mut rd = std::io::BufReader::with_capacity(1 << 22, stdin.lock());
    while {
        line.clear();
        rd.read_until(b'\n', &mut line)? > 0
    } {
        if line.first() == Some(&b'@') {
            continue;
        }
        nrec += 1;
        let f: Vec<&[u8]> = line.trim_ascii_end().split(|&c| c == b'\t').collect();
        if f.len() < 11 {
            continue;
        }
        let flag: u32 = std::str::from_utf8(f[1])?.parse().unwrap_or(4);
        if flag & (0x4 | 0x100 | 0x800) != 0 || f[4] != b"255" {
            continue;
        }
        let (mut cb, mut ub) = (None, None);
        for t in &f[11..] {
            if t.starts_with(b"CB:Z:") {
                cb = Some(&t[5..]);
            } else if t.starts_with(b"UB:Z:") {
                ub = Some(&t[5..]);
            }
        }
        let (Some(cb), Some(ub)) = (cb, ub) else {
            continue;
        };
        let chr = std::str::from_utf8(f[2])?;
        let Some(v) = ex.get(chr) else { continue };
        let pos: u64 = std::str::from_utf8(f[3])?.parse()?;
        let end = pos + aligned_len(f[5]).max(1) - 1;
        let ml = maxlen[chr];
        let lo = v.partition_point(|x| x.0 + ml < pos);
        let mut hit: Option<u16> = None;
        let mut multi = false;
        for &(s, e, g) in &v[lo..] {
            if s > end {
                break;
            }
            if e >= pos {
                match hit {
                    None => hit = Some(g),
                    Some(h) if h != g => multi = true,
                    _ => {}
                }
            }
        }
        if multi {
            ambig += 1;
            continue;
        }
        let Some(g) = hit else { continue };
        let key = {
            use std::hash::{Hash, Hasher};
            let mut h = std::collections::hash_map::DefaultHasher::new();
            cb.hash(&mut h);
            ub.hash(&mut h);
            g.hash(&mut h);
            h.finish()
        };
        if nrec % 10_000_000 == 0 {
            eprintln!("progress {nrec} records {used} umis");
        }
        if seen.insert(key) {
            used += 1;
            *counts.entry(cb.to_vec()).or_default().entry(g).or_default() += 1;
        }
    }
    let mut w = BufWriter::new(std::fs::File::create(format!("{out}.bc.tsv"))?);
    write!(w, "barcode")?;
    for g in &genes {
        write!(w, "\t{g}")?;
    }
    writeln!(w)?;
    for (b, m) in &counts {
        write!(w, "{}", String::from_utf8_lossy(b))?;
        for g in 0..genes.len() as u16 {
            write!(w, "\t{}", m.get(&g).copied().unwrap_or(0))?;
        }
        writeln!(w)?;
    }
    w.flush()?;
    std::fs::write(
        format!("{out}.info.txt"),
        format!(
            "records {nrec}\numis {used}\nambiguous_reads {ambig}\nbarcodes {}\ngenes {}\n",
            counts.len(),
            genes.len()
        ),
    )?;
    eprintln!("{nrec} records, {used} UMIs, {} barcodes", counts.len());
    Ok(())
}
