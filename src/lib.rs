pub mod fastcsr;
use std::collections::HashMap;

pub const IGC: &[&str] = &[
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGHE", "IGKC", "IGLC1",
    "IGLC2", "IGLC3", "IGLC7", "IGLL5",
];
pub const PLASMA: &[&str] = &["JCHAIN", "MZB1", "DERL3", "TNFRSF17"];

#[derive(Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord, Debug)]
pub enum Class {
    Plasma,
    B,
    Epi,
    Tnk,
    Fib,
    Endo,
    Mye,
    Other,
}
pub fn classify(ct: &str) -> Class {
    let c = ct.to_lowercase();
    if c.contains("plasma") {
        return Class::Plasma;
    }
    if c.contains("b cell")
        || c.contains("b-cell")
        || c.contains("memory b")
        || c.contains("naive b")
    {
        return Class::B;
    }
    for k in [
        "epithelial",
        "keratinocyte",
        "hepatocyte",
        "enterocyte",
        "malignant",
        "alveolar",
        "basal cell",
        "club",
        "goblet",
        "ductal",
        "luminal",
        "tubule",
        "colonocyte",
        "cholangiocyte",
        "pneumocyte",
    ] {
        if c.contains(k) {
            return Class::Epi;
        }
    }
    for k in [
        "t cell",
        "t-cell",
        "natural killer",
        "nk cell",
        "thymocyte",
        "t-regulatory",
        "gamma-delta",
    ] {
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
    for k in [
        "monocyte",
        "macrophage",
        "dendritic",
        "myeloid",
        "mast cell",
        "neutrophil",
    ] {
        if c.contains(k) {
            return Class::Mye;
        }
    }
    Class::Other
}
pub fn coarse_tissue(t: &str) -> String {
    let t = t.to_lowercase();
    for (k, v) in [
        ("lung", "lung"),
        ("bronch", "lung"),
        ("alveol", "lung"),
        ("trachea", "lung"),
        ("nose", "airway"),
        ("nasal", "airway"),
        ("breast", "breast"),
        ("mammary", "breast"),
        ("colon", "intestine"),
        ("intestin", "intestine"),
        ("ileum", "intestine"),
        ("rectum", "intestine"),
        ("duoden", "intestine"),
        ("jejun", "intestine"),
        ("caecum", "intestine"),
        ("cecum", "intestine"),
        ("liver", "liver"),
        ("hepat", "liver"),
        ("kidney", "kidney"),
        ("renal", "kidney"),
        ("skin", "skin"),
        ("stomach", "stomach"),
        ("gastric", "stomach"),
        ("esophag", "esophagus"),
        ("pancrea", "pancreas"),
        ("prostate", "prostate"),
        ("ovary", "ovary"),
        ("uter", "uterus"),
        ("endometr", "uterus"),
        ("brain", "brain"),
        ("blood", "blood"),
        ("lymph", "lymph node"),
        ("bladder", "bladder"),
        ("thyroid", "thyroid"),
        ("salivary", "salivary"),
        ("tongue", "oral"),
        ("oral", "oral"),
        ("gingiva", "oral"),
        ("bone marrow", "marrow"),
        ("spleen", "spleen"),
    ] {
        if t.contains(k) {
            return v.into();
        }
    }
    t
}
pub fn is_cancer(d: &str) -> bool {
    let d = d.to_lowercase();
    [
        "cancer",
        "carcinoma",
        "adenocarcinoma",
        "tumor",
        "neoplasm",
        "melanoma",
        "sarcoma",
        "malignant",
        "glioma",
        "blastoma",
    ]
    .iter()
    .any(|k| d.contains(k))
}

#[derive(Default, Clone)]
pub struct Agg {
    pub cells: u64,
    pub umi: u64,
    pub genes: HashMap<String, u64>,
}
impl Agg {
    pub fn add(&mut self, o: &Agg) {
        self.cells += o.cells;
        self.umi += o.umi;
        for (g, u) in &o.genes {
            *self.genes.entry(g.clone()).or_default() += u;
        }
    }
    pub fn sum(&self, set: &[&str]) -> u64 {
        set.iter()
            .map(|g| self.genes.get(*g).copied().unwrap_or(0))
            .sum()
    }
    pub fn igvec(&self, keys: &[String]) -> Vec<f64> {
        keys.iter()
            .map(|g| (self.genes.get(g).copied().unwrap_or(0) as f64).sqrt())
            .collect()
    }
}

/// Parse CSV text with quoted fields (commas, doubled quotes and line breaks inside quotes).
pub fn csv_records(text: &str) -> Vec<Vec<String>> {
    let mut out = Vec::new();
    let (mut row, mut cur, mut q) = (Vec::new(), String::new(), false);
    let mut it = text.chars().peekable();
    while let Some(ch) = it.next() {
        match ch {
            '"' if q && it.peek() == Some(&'"') => {
                cur.push('"');
                it.next();
            }
            '"' => q = !q,
            ',' if !q => row.push(std::mem::take(&mut cur)),
            '\r' if !q => {}
            '\n' if !q => {
                row.push(std::mem::take(&mut cur));
                out.push(std::mem::take(&mut row));
            }
            _ => cur.push(ch),
        }
    }
    if !cur.is_empty() || !row.is_empty() {
        row.push(cur);
        out.push(row);
    }
    out
}
