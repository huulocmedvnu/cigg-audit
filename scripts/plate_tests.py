"""Amendment 12: contamination ratio of Ig in plate-based versus droplet libraries (P1, P2, exploratory)."""
import sys
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, binomtest

src, dst = sys.argv[1], sys.argv[2]
EPI = "epithel|keratinocyte|hepatocyte|enterocyte|malignant|alveolar|basal cell|club cell|goblet|ductal|luminal|tubule"


def classify(ct):
    ct = ct.astype(str)
    c = pd.Series("other", index=ct.index)
    c[ct.str.contains(EPI)] = "epi"
    c[ct.str.contains("T cell|natural killer|thymocyte")] = "tnk"
    c[ct.str.contains("B cell")] = "b"
    c[ct.str.contains("plasma")] = "pc"
    return c


def units(df, epi_class="epi"):
    df = df.copy()
    df["cls"] = classify(df.cell_type)
    if epi_class == "mal":
        df.loc[df.cls == "epi", "cls"] = "other"
        df.loc[df.cell_type.astype(str) == "malignant cell", "cls"] = "epi"
    df["plat"] = np.where(df.assay.astype(str) == "Smart-seq2", "plate",
                          np.where(df.assay.astype(str).str.startswith("10x"), "droplet", "other"))
    df = df[df.plat != "other"]
    g = df.groupby(["donor_id", "tissue_general", "plat", "cls"], observed=True)[["raw_sum", "ig", "ref"]].sum()
    g["n"] = df.groupby(["donor_id", "tissue_general", "plat", "cls"], observed=True).size()
    w = g.unstack("cls")
    out = pd.DataFrame(index=w.index)
    for c in ["epi", "tnk", "pc"]:
        out[f"n_{c}"] = w[("n", c)].fillna(0).astype(int)
        out[f"cpm_{c}"] = 1e6 * w[("ig", c)] / w[("raw_sum", c)]
    out["ref_cpm_epi"] = 1e6 * w[("ref", "epi")] / w[("raw_sum", "epi")]
    for c in ["epi", "tnk"]:
        out[f"logK_{c}"] = np.log10(out[f"cpm_{c}"] / out["cpm_pc"])
    # Ig-high fractions (exploratory)
    df["cpm"] = 1e6 * df.ig / df.raw_sum
    hi = df[df.cls.isin(["epi", "tnk"])].assign(h=lambda d: d.cpm >= 1000)
    f = hi.groupby(["donor_id", "tissue_general", "plat", "cls"], observed=True).h.mean().unstack("cls")
    out["ighigh_epi"], out["ighigh_tnk"] = f.get("epi"), f.get("tnk")
    return out.reset_index()


lines = []
log = lambda s: (print(s), lines.append(s))
fin = lambda v: v.replace([np.inf, -np.inf], np.nan)

# P1 Tabula Sapiens matched pairs
ts = units(pd.read_parquet(f"{src}/ts_cells.parquet"))
ts.to_csv(f"{dst}/ts_units.tsv", sep="\t", index=False)
ok = ts[(ts.n_pc >= 10) & (ts.n_epi >= 20)]
p = ok[ok.plat == "plate"].merge(ok[ok.plat == "droplet"], on=["donor_id", "tissue_general"], suffixes=("_pl", "_dr"))
p["D"] = fin(p.logK_epi_pl - p.logK_epi_dr)
p["Dref"] = np.log10(p.ref_cpm_epi_pl / p.ref_cpm_epi_dr)
p["D_tnk"] = fin(p.logK_tnk_pl - p.logK_tnk_dr)
p.to_csv(f"{dst}/ts_pairs.tsv", sep="\t", index=False)
log(f"P1 Tabula Sapiens: {len(p)} matched donor x tissue pairs")
for _, r in p.iterrows():
    log(f"  {r.donor_id} {r.tissue_general}: D {r.D:.2f}  Dref {r.Dref:.2f}  plate n_pc {r.n_pc_pl} n_epi {r.n_epi_pl}"
        f"  droplet n_pc {r.n_pc_dr} n_epi {r.n_epi_dr}  logK plate {r.logK_epi_pl:.2f} droplet {r.logK_epi_dr:.2f}")
d = p.D.dropna()
md, mref, neg = d.median(), p.Dref.abs().median(), (d < 0).mean()
log(f"P1 median D {md:.2f}, D<0 in {neg:.0%} ({(d<0).sum()}/{len(d)}), sign test P {binomtest(int((d<0).sum()), len(d), 0.5, 'greater').pvalue:.3g}, median |Dref| {mref:.2f}")
if len(d) >= 4 and mref <= 0.5 and md <= -1 and neg >= 0.8:
    v1 = "PLATFORM-DEPENDENT"
elif len(d) >= 4 and mref <= 0.5 and -0.3 <= md <= 0.3:
    v1 = "PLATFORM-INDEPENDENT"
else:
    v1 = "INCONCLUSIVE"
log(f"P1 VERDICT: {v1}")
log(f"P1 exploratory T/NK: median D_tnk {p.D_tnk.median():.2f} (n {p.D_tnk.notna().sum()})")

# P2 LuCA tumour units
lu = units(pd.read_parquet(f"{src}/luca_cells.parquet"), epi_class="mal")
lu.to_csv(f"{dst}/luca_units.tsv", sep="\t", index=False)
ok = lu[(lu.n_pc >= 10) & (lu.n_epi >= 20)]
pl, dr = fin(ok[ok.plat == "plate"].logK_epi).dropna(), fin(ok[ok.plat == "droplet"].logK_epi).dropna()
diff = pl.median() - dr.median()
log(f"P2 LuCA: plate units {len(pl)}, droplet units {len(dr)}; median log10 K_mal plate {pl.median():.2f}, droplet {dr.median():.2f}, difference {diff:.2f}; Mann-Whitney P {mannwhitneyu(pl, dr).pvalue:.3g}")
q = ok[ok.plat == "plate"]
rel = fin(q.logK_epi - q.logK_tnk).dropna()
log(f"P2 plate log10(K_mal/K_tnk): median {rel.median():.2f} (n {len(rel)})")
v2 = "PLATFORM-DEPENDENT" if diff <= -1 else ("PLATFORM-INDEPENDENT" if -0.3 <= diff <= 0.3 else "INCONCLUSIVE")
log(f"P2 VERDICT: {v2}")
for nm, u in [("ts", ts[(ts.n_pc >= 10) & (ts.n_epi >= 20)]), ("luca", ok)]:
    for pf in ["plate", "droplet"]:
        s = u[u.plat == pf]
        log(f"Exploratory {nm} {pf}: units {len(s)}, median Ig-high frac epi {s.ighigh_epi.median():.4f}, T/NK {s.ighigh_tnk.median():.4f}, median ref CPM epi {s.ref_cpm_epi.median():.0f}")
open(f"{dst}/plate_summary.txt", "w").write("\n".join(lines) + "\n")
