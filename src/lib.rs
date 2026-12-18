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
/// `key` occurs in `c` as a whole word at its start ("t cell" is not found in "mast cell")
fn has_word(c: &str, key: &str) -> bool {
    c.match_indices(key)
        .any(|(i, _)| !c[..i].ends_with(|x: char| x.is_alphanumeric()))
}
/// Class of a cell-type label. Tumour cells are epithelial only in carcinomas, so the disease is needed for them.
/// Labels of muscle, neural, trophoblast, mesothelial, stem and unspecific cells are `Other`.
pub fn classify(ct: &str, disease: &str) -> Class {
    let (c, d) = (ct.to_lowercase(), disease.to_lowercase());
    let any = |keys: &[&str]| keys.iter().any(|k| c.contains(k));
    let word = |keys: &[&str]| keys.iter().any(|k| has_word(&c, k));
    if any(&["plasma cell", "plasmablast", "antibody secreting cell"]) {
        return Class::Plasma;
    }
    if any(&["follicular dendritic", "erythroblast", "neuroepithelial"]) {
        return Class::Other;
    }
    // myeloid, stromal and endothelial labels may carry a site name ("alveolar macrophage")
    if any(&[
        "monocyte",
        "macrophage",
        "dendritic",
        "myeloid",
        "mast cell",
        "mast progenitor",
        "neutrophil",
        "granulocyte",
        "myelocyte",
        "basophil",
        "eosinophil",
        "kupffer",
        "hofbauer",
        "langerhans",
        "mononuclear phagocyte",
        "microglia",
    ]) {
        return Class::Mye;
    }
    if c.contains("fibroblast") {
        return Class::Fib;
    }
    if c.contains("endothelial") || c.contains("vasa recta") {
        return Class::Endo;
    }
    if c.contains("intraepithelial lymphocyte")
        || word(&[
            "t cell",
            "t-cell",
            "natural killer",
            "nk cell",
            "thymocyte",
            "t-regulatory",
            "t regulatory",
            "t follicular",
            "t-helper",
            "tc1 cell",
            "early t lineage",
            "gamma-delta",
            "hepatic pit cell",
        ])
    {
        return Class::Tnk;
    }
    if word(&[
        "b cell",
        "b-cell",
        "memory b",
        "naive b",
        "pre-b-",
        "be cell",
        "centroblast",
        "centrocyte",
        "lymphocyte of b lineage",
    ]) {
        return Class::B;
    }
    if any(&["malignant", "neoplastic"]) {
        let carcinoma = (d.contains("carcinoma") || d.contains("cancer"))
            && ![
                "lymphoma",
                "leukemia",
                "leukaemia",
                "myeloma",
                "melanoma",
                "sarcoma",
                "glioma",
                "blastoma",
            ]
            .iter()
            .any(|k| d.contains(k));
        return if carcinoma { Class::Epi } else { Class::Other };
    }
    // the keyword list of the analysis plan, without the epithelial labels it missed (sensitivity analysis)
    static PLAN: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    if *PLAN.get_or_init(|| std::env::var("CIGG_EPI").is_ok_and(|v| v == "plan")) {
        let k = [
            "epithelial",
            "keratinocyte",
            "hepatocyte",
            "enterocyte",
            "alveolar",
            "basal",
            "club",
            "goblet",
            "ductal",
            "luminal",
            "tubule",
        ];
        return if any(&k) {
            Class::Epi
        } else if c.contains("stromal") {
            Class::Fib
        } else {
            Class::Other
        };
    }
    if any(&[
        "epithelial",
        "keratinocyte",
        "hepatocyte",
        "enterocyte",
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
        "tuft cell",
        "ciliated cell",
        "multiciliated",
        "deuterosomal cell",
        "secretory cell",
        "collecting duct",
        "intercalated cell",
        "renal principal cell",
        "acinar cell",
        "foveolar cell",
        "mucous neck cell",
        "mucous cell",
        "mucus secreting cell",
        "serous secreting cell",
        "serous cell",
        "urothelial cell",
        "urothelium",
        "podocyte",
        "enteroendocrine cell",
        "neuroendocrine cell",
        "enterochromaffin-like cell",
        "paneth cell",
        "ionocyte",
        "hillock cell",
        "brush cell of trachea",
        "brush cell of tracheobronchial",
        "m cell of gut",
        "microfold cell",
        "peptic cell",
        "parietal cell",
        "peg cell",
        "thyroid follicular cell",
        "intestinal crypt stem cell",
        "transit amplifying cell of",
        "gip cell",
        "pp cell",
        "type b pancreatic cell",
        "pancreatic a cell",
        "pancreatic d cell",
        "pancreatic pp cell",
        "pancreatic epsilon cell",
        "pancreatic endocrine cell",
        "endocrine pancreas",
        "salivary gland",
        "glandular cell",
        "sebocyte",
        "sebaceous",
        "merkel cell",
        "taste receptor cell",
        "papillary tips cell",
        "epidermal cell",
        "of epidermis",
        "squamous cell",
        "gut absorptive cell",
        "lactocyte",
        "hepatoblast",
    ]) {
        return Class::Epi;
    }
    if c.contains("stromal") {
        return Class::Fib;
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
        ("colorect", "intestine"),
        ("tongue", "oral"),
        ("oral", "oral"),
        ("gingiva", "oral"),
        ("bone marrow", "marrow"),
        ("spleen", "spleen"),
    ] {
        if has_word(&t, k) {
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
        "lymphoma",
        "leukemia",
        "myeloma",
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

/// two-sided P of a t statistic with df degrees of freedom
pub fn student_p(t: f64, df: f64) -> f64 {
    let x = df / (df + t * t);
    inc_beta(df / 2.0, 0.5, x)
}
pub fn ln_gamma(x: f64) -> f64 {
    let c = [
        76.18009172947146,
        -86.50532032941677,
        24.01409824083091,
        -1.231739572450155,
        0.1208650973866179e-2,
        -0.5395239384953e-5,
    ];
    let mut y = x;
    let tmp = x + 5.5 - (x + 0.5) * (x + 5.5).ln();
    let mut ser = 1.000000000190015;
    for ci in c {
        y += 1.0;
        ser += ci / y;
    }
    -tmp + (2.5066282746310005 * ser / x).ln()
}
/// regularised incomplete beta function
pub fn inc_beta(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    let cf = |a: f64, b: f64, x: f64| {
        let (qab, qap, qam) = (a + b, a + 1.0, a - 1.0);
        let (mut c, mut d) = (1.0, 1.0 - qab * x / qap);
        d = 1.0 / if d.abs() < 1e-30 { 1e-30 } else { d };
        let mut h = d;
        for m in 1..300 {
            let m = m as f64;
            let m2 = 2.0 * m;
            let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
            d = 1.0 + aa * d;
            d = 1.0 / if d.abs() < 1e-30 { 1e-30 } else { d };
            c = 1.0 + aa / c;
            c = if c.abs() < 1e-30 { 1e-30 } else { c };
            h *= d * c;
            let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
            d = 1.0 + aa * d;
            d = 1.0 / if d.abs() < 1e-30 { 1e-30 } else { d };
            c = 1.0 + aa / c;
            c = if c.abs() < 1e-30 { 1e-30 } else { c };
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-12 {
                break;
            }
        }
        h
    };
    if x < (a + 1.0) / (a + b + 2.0) {
        bt * cf(a, b, x) / a
    } else {
        1.0 - bt * cf(b, a, 1.0 - x) / b
    }
}

// ---------- statistics shared by the analysis programs ----------

/// Median of the finite values (mean of the two middle values for an even count); NaN when none.
pub fn median(mut v: Vec<f64>) -> f64 {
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

/// Upper median (the higher middle value for an even count), used by the epithelial atlas tests; NaN when empty.
pub fn median_upper(mut v: Vec<f64>) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

/// Cosine similarity; NaN when either vector is zero.
pub fn cosine(a: &[f64], b: &[f64]) -> f64 {
    let (mut ab, mut aa, mut bb) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        ab += x * y;
        aa += x * x;
        bb += y * y;
    }
    if aa == 0.0 || bb == 0.0 {
        f64::NAN
    } else {
        ab / (aa * bb).sqrt()
    }
}

/// P(X >= x) for a sum of independent Bernoulli(p_i)
pub fn poisbin_upper(ps: &[f64], x: usize) -> f64 {
    let mut d = vec![0f64; ps.len() + 1];
    d[0] = 1.0;
    for (i, &p) in ps.iter().enumerate() {
        for k in (0..=i + 1).rev() {
            d[k] = d[k] * (1.0 - p) + if k > 0 { d[k - 1] * p } else { 0.0 };
        }
    }
    d[x..].iter().sum()
}

/// Mid-ranks (ties share the mean rank), 0-based.
pub fn ranks(v: &[f64]) -> Vec<f64> {
    let mut ix: Vec<usize> = (0..v.len()).collect();
    ix.sort_by(|&a, &b| v[a].partial_cmp(&v[b]).unwrap());
    let mut r = vec![0.0; v.len()];
    let mut i = 0;
    while i < ix.len() {
        let mut j = i;
        while j + 1 < ix.len() && v[ix[j + 1]] == v[ix[i]] {
            j += 1;
        }
        for k in i..=j {
            r[ix[k]] = (i + j) as f64 / 2.0;
        }
        i = j + 1;
    }
    r
}

/// Spearman correlation: Pearson correlation of mid-ranks.
pub fn spearman_rho(x: &[f64], y: &[f64]) -> f64 {
    let (a, b) = (ranks(x), ranks(y));
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for i in 0..a.len() {
        sab += (a[i] - ma) * (b[i] - mb);
        saa += (a[i] - ma).powi(2);
        sbb += (b[i] - mb).powi(2);
    }
    sab / (saa * sbb).sqrt()
}

/// Complementary error function (Numerical Recipes erfcc, relative error < 1.2e-7).
pub fn erfc(x: f64) -> f64 {
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.5 * z);
    let r = t
        * (-z * z - 1.26551223
            + t * (1.00002368
                + t * (0.37409196
                    + t * (0.09678418
                        + t * (-0.18628806
                            + t * (0.27886807
                                + t * (-1.13520398
                                    + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))))
            .exp();
    if x >= 0.0 {
        r
    } else {
        2.0 - r
    }
}

/// two-sided Mann-Whitney test, normal approximation with tie correction; returns (U / (n1 n2), P)
pub fn mann_whitney(a: &[f64], b: &[f64]) -> (f64, f64) {
    let mut v: Vec<(f64, usize)> = a
        .iter()
        .map(|&x| (x, 0))
        .chain(b.iter().map(|&x| (x, 1)))
        .collect();
    v.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
    let n = v.len();
    let mut r = vec![0.0; n];
    let mut tie = 0.0;
    let mut i = 0;
    while i < n {
        let mut j = i;
        while j + 1 < n && v[j + 1].0 == v[i].0 {
            j += 1;
        }
        let t = (j - i + 1) as f64;
        tie += t * t * t - t;
        for k in i..=j {
            r[k] = (i + j) as f64 / 2.0 + 1.0;
        }
        i = j + 1;
    }
    let (n1, n2) = (a.len() as f64, b.len() as f64);
    let r1: f64 = (0..n).filter(|&k| v[k].1 == 0).map(|k| r[k]).sum();
    let u = r1 - n1 * (n1 + 1.0) / 2.0;
    let nn = n1 + n2;
    let var = n1 * n2 / 12.0 * ((nn + 1.0) - tie / (nn * (nn - 1.0)));
    let z = (u - n1 * n2 / 2.0).abs() / var.sqrt();
    (u / (n1 * n2), erfc(z / std::f64::consts::SQRT_2))
}

/// Within-group (fixed-effects) OLS slope of y on x with groups given by the key; returns
/// (slope, standard error sqrt(RSS / ((N - G - 1) Sxx)), N, G).
pub fn fe_slope(pts: &[(String, f64, f64)]) -> (f64, f64, usize, usize) {
    let mut g: HashMap<&str, (f64, f64, f64)> = HashMap::new();
    for (k, x, y) in pts {
        let e = g.entry(k.as_str()).or_default();
        e.0 += x;
        e.1 += y;
        e.2 += 1.0;
    }
    let (mut sxy, mut sxx) = (0.0, 0.0);
    let dm: Vec<(f64, f64)> = pts
        .iter()
        .map(|(k, x, y)| {
            let e = g[k.as_str()];
            (x - e.0 / e.2, y - e.1 / e.2)
        })
        .collect();
    for (x, y) in &dm {
        sxy += x * y;
        sxx += x * x;
    }
    let b = sxy / sxx;
    let rss: f64 = dm.iter().map(|(x, y)| (y - b * x).powi(2)).sum();
    let df = pts.len() as f64 - g.len() as f64 - 1.0;
    let se = if df > 0.0 {
        (rss / df / sxx).sqrt()
    } else {
        f64::NAN
    };
    (b, se, pts.len(), g.len())
}

/// Ig-to-plasma-marker UMI ratio with a pseudocount of 0.5 on both counts (defined for zero counts);
/// the plasma-marker ratio L is log2 of this ratio in a cell class over that in the plasma cells.
pub fn marker_ratio(ig: f64, pm: f64) -> f64 {
    (ig + 0.5) / (pm + 0.5)
}

#[cfg(test)]
mod tests {
    use super::*;
    const EPS: f64 = 1e-9;

    #[test]
    fn cell_classes() {
        // every label of the Census release, as assigned by scripts/cell_classes.py and reviewed by hand
        for l in include_str!("../config/label_classes.tsv").lines().skip(1) {
            let x: Vec<&str> = l.split('\t').collect();
            let k = match classify(x[0], x[1]) {
                Class::Plasma => "pc",
                Class::B => "b",
                Class::Tnk => "tnk",
                Class::Epi => "epi",
                Class::Mye => "mye",
                Class::Fib => "fib",
                Class::Endo => "endo",
                Class::Other => "other",
            };
            assert_eq!(k, x[2], "{l}");
        }
    }

    #[test]
    fn median_variants() {
        assert_eq!(median(vec![3.0, 1.0, 2.0]), 2.0);
        assert_eq!(median(vec![4.0, 1.0, 3.0, 2.0]), 2.5);
        assert_eq!(median(vec![4.0, f64::NAN, 1.0, 3.0, 2.0]), 2.5);
        assert!(median(vec![]).is_nan());
        assert_eq!(median_upper(vec![4.0, 1.0, 3.0, 2.0]), 3.0);
        assert_eq!(median_upper(vec![3.0, 1.0, 2.0]), 2.0);
    }

    #[test]
    fn marker_ratio_and_l() {
        assert!((marker_ratio(0.0, 0.0) - 1.0).abs() < EPS);
        // a class with the plasma-cell composition at any depth gives L = 0
        let l = (marker_ratio(99.5, 9.5) / marker_ratio(9999.5, 999.5)).log2();
        assert!(l.abs() < EPS);
        // Ig without markers raises L
        assert!((marker_ratio(400.0, 9.5) / marker_ratio(9999.5, 999.5)).log2() > 2.0);
    }

    #[test]
    fn cosine_cases() {
        assert!((cosine(&[1.0, 0.0], &[0.0, 2.0])).abs() < EPS);
        assert!((cosine(&[1.0, 2.0], &[2.0, 4.0]) - 1.0).abs() < EPS);
        assert!(cosine(&[0.0, 0.0], &[1.0, 1.0]).is_nan());
    }

    #[test]
    fn poisson_binomial_tail() {
        assert!((poisbin_upper(&[0.5, 0.5], 0) - 1.0).abs() < EPS);
        assert!((poisbin_upper(&[0.5, 0.5], 1) - 0.75).abs() < EPS);
        assert!((poisbin_upper(&[0.5, 0.5], 2) - 0.25).abs() < EPS);
        assert!((poisbin_upper(&[0.1, 0.2, 0.3], 3) - 0.006).abs() < EPS);
    }

    #[test]
    fn ranks_and_spearman() {
        assert_eq!(ranks(&[10.0, 20.0, 20.0, 30.0]), vec![0.0, 1.5, 1.5, 3.0]);
        assert!((spearman_rho(&[1.0, 2.0, 3.0, 4.0], &[1.0, 4.0, 9.0, 16.0]) - 1.0).abs() < EPS);
        assert!((spearman_rho(&[1.0, 2.0, 3.0, 4.0], &[4.0, 3.0, 2.0, 1.0]) + 1.0).abs() < EPS);
    }

    #[test]
    fn erfc_values() {
        assert!((erfc(0.0) - 1.0).abs() < 1e-7);
        assert!((erfc(1.0) - 0.157_299_207).abs() < 1e-7);
        assert!((erfc(-1.0) - 1.842_700_793).abs() < 1e-7);
    }

    #[test]
    fn t_test_p() {
        assert!((student_p(0.0, 10.0) - 1.0).abs() < 1e-9);
        // two-sided 5% critical value of t with 10 df
        assert!((student_p(2.228_138_85, 10.0) - 0.05).abs() < 1e-6);
    }

    #[test]
    fn mann_whitney_cases() {
        let (a, b) = ([1.0, 2.0, 3.0, 4.0, 5.0], [6.0, 7.0, 8.0, 9.0, 10.0]);
        let (u1, p1) = mann_whitney(&a, &b);
        let (u2, p2) = mann_whitney(&b, &a);
        assert!((u1 + u2 - 1.0).abs() < EPS);
        assert!((p1 - p2).abs() < EPS && p1 < 0.05);
        let (u, p) = mann_whitney(&a, &a);
        assert!((u - 0.5).abs() < EPS && (p - 1.0).abs() < 1e-6);
    }

    #[test]
    fn fixed_effects_slope() {
        // y = 2x + group offset, exactly: slope 2, zero standard error
        let pts: Vec<(String, f64, f64)> = [
            ("a", 0.0),
            ("a", 1.0),
            ("a", 2.0),
            ("b", 5.0),
            ("b", 7.0),
            ("b", 8.0),
        ]
        .iter()
        .map(|(g, x)| {
            (
                g.to_string(),
                *x,
                2.0 * x + if *g == "a" { 1.0 } else { -30.0 },
            )
        })
        .collect();
        let (b, se, n, g) = fe_slope(&pts);
        assert!((b - 2.0).abs() < EPS && se.abs() < 1e-9 && n == 6 && g == 2);
    }
}
