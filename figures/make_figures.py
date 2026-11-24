"""Figures 2-7 and Figure S1 from the result tables collected by workflow/10_figures.sh (plotly, kaleido).
Design system (print sizes, type, colours, primitives) in theme.py. Figure 1 is the schematic fig1_design.svg.
FIGDATA: input directory, FIGOUT: output directory."""
import csv, math, os, re, statistics as st
import plotly.graph_objects as go
import theme as T
from theme import COL, CLASS_COL

D = os.environ.get("FIGDATA", "data") + "/"
OUT = os.environ.get("FIGOUT", "figures")


def rows(f):
    return list(csv.DictReader(open(D + f), delimiter="\t"))


def text(f):
    return open(D + f).read()


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def spearman(a, b):
    def rk(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                j += 1
            for k in range(i, j + 1):
                r[o[k]] = (i + j) / 2
            i = j + 1
        return r
    return st.correlation(rk(a), rk(b))


CLS = [("Epi", "Epithelial"), ("Tnk", "T/NK"), ("Fib", "Fibroblast"), ("Endo", "Endothelial"), ("Mye", "Myeloid")]
lg10 = lambda v: math.log10(v + 0.1)

# ---------------- Figure 2: atlas ----------------
w = rows("widened_sample_class.tsv")
p = rows("primary_samples.tsv")
wsum = text("widened_summary.txt")
fig = T.new(2, 2, T.FULL_MM, 150, margin=(14, 3, 7, 19), horizontal_spacing=0.13, vertical_spacing=0.2)
for i, (k, lab) in enumerate(CLS):
    v = [num(r["L"]) for r in w if r["class"] == k]
    v = [x for x in v if x is not None]
    T.box(fig, 1, 1, i, v, CLASS_COL[k], points=False, width=0.55, fill=0.18)
    T.label(fig, 1, 1, i, -5.0, f"<i>n</i> = {len(v):,}", color=T.REF, xanchor="center")
T.hband(fig, 1, 1)
T.hline(fig, 1, 1, 0, dash="dot")
T.cats(fig, 1, 1, [lab for _, lab in CLS])
fig.update_yaxes(title_text="<i>L</i>, class vs plasma cells (log<sub>2</sub>)", range=[-5.6, 5.6], dtick=2, row=1, col=1)
T.note(fig, 1, 1, "ambient range |<i>L</i>| ≤ 1", x=0.99, y=0.99, xanchor="right", color=T.REF)
e = [(num(r["A"]), num(r["cpm"]), r["dataset"]) for r in w if r["class"] == "Epi" and (num(r["A"]) or 0) > 0 and num(r["cpm"]) is not None]
xs = [math.log10(a) for a, _, _ in e]
ys = [lg10(c) for _, c, _ in e]
fig.add_trace(go.Scatter(x=xs, y=ys, mode="markers", marker=dict(size=2.4, color=T.rgba(COL["epi"], 0.28), line_width=0), showlegend=False), 1, 2)
sl = [float(x) for x in re.search(r"^Epi\t.*slope ([\d.]+) \[([\d.]+), ([\d.]+)\]", wsum, re.M).groups()]
mx, my = st.mean(xs), st.mean(ys)
x0, x1 = min(xs), max(xs)
fig.add_trace(go.Scatter(x=[x0, x1], y=[my + sl[0] * (x0 - mx), my + sl[0] * (x1 - mx)], mode="lines", line=dict(color=T.INK, width=T.pt(1.2)),
                         showlegend=False), 1, 2)
T.note(fig, 1, 2, f"within-dataset slope {sl[0]:.2f}<br>95% CI {sl[1]:.2f} to {sl[2]:.2f}<br><i>n</i> = {len(e):,} samples", x=0.03, y=0.98)
fig.update_xaxes(title_text="Plasma-cell Ig share of sample UMIs (log<sub>10</sub>)", row=1, col=2)
fig.update_yaxes(title_text="Epithelial Ig CPM (log<sub>10</sub>)", row=1, col=2)
groups = [("All", lambda r: True), ("Cancer", lambda r: r["cancer"] == "true"), ("Non-cancer", lambda r: r["cancer"] == "false")] + \
         [(t.capitalize(), (lambda t: lambda r: r["tissue"] == t)(t)) for t in ["lung", "breast", "intestine", "kidney", "liver"]]
names, own, ch = [], [], []
for g, f in groups:
    s = [r for r in p if f(r) and int(r["n_compared"]) > 1]
    names.append(f"{g} ({len(s)})")
    own.append(100 * sum(r["rank_own"] == "1" for r in s) / len(s))
    ch.append(100 * sum(1 / int(r["n_compared"]) for r in s) / len(s))
xi = list(range(len(names)))
fig.add_trace(go.Bar(x=[x - 0.19 for x in xi], y=own, width=0.36, marker=dict(color=COL["epi"], line_width=0), name="Own sample ranks first"), 2, 1)
fig.add_trace(go.Bar(x=[x + 0.19 for x in xi], y=ch, width=0.36, marker=dict(color=COL["light"], line_width=0), name="Expected by chance"), 2, 1)
for x, a, b in zip(xi, own, ch):
    T.label(fig, 2, 1, x - 0.19, a, f"{a / b:.1f}×", xanchor="center", yanchor="bottom", yshift=1)
T.cats(fig, 2, 1, names, angle=-40)
fig.update_yaxes(title_text="Samples (%)", range=[0, max(own) * 1.22], row=2, col=1)
T.note(fig, 2, 1, f"<span style='color:{COL['epi']}'>■</span> own sample ranks first   <span style='color:#BBBBBB'>■</span> chance", x=0.99, y=1.0,
       xanchor="right", yanchor="bottom")
free = {m.group(1): float(m.group(2)) for m in re.finditer(r"^plasma-free (\w+)\tn \d+\tmedian CPM ([\d.]+)", wsum, re.M)}
for i, (k, lab) in enumerate(CLS):
    v = [lg10(num(r["cpm"])) for r in w if r["class"] == k and num(r["cpm"]) is not None]
    T.box(fig, 2, 2, i, v, CLASS_COL[k], points=False, width=0.5, fill=0.18)
    med = st.median(v)
    fig.add_trace(go.Scatter(x=[i], y=[lg10(free[k])], mode="markers", marker=dict(symbol="diamond", size=7, color="white",
                                                                                    line=dict(color=T.INK, width=T.pt(1))), showlegend=False), 2, 2)
    T.label(fig, 2, 2, i + 0.3, (med + lg10(free[k])) / 2, f"{10 ** med / free[k]:.0f}×", xanchor="left", color=T.REF)
T.cats(fig, 2, 2, [lab for _, lab in CLS])
fig.update_yaxes(title_text="Ig CPM (log<sub>10</sub>)", row=2, col=2)
T.note(fig, 2, 2, "box: samples with ≥ 20 plasma cells<br>◇ median of plasma-free samples", x=0.99, y=1.0, xanchor="right", yanchor="bottom")
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 2, 1), ("d", 2, 2)])
T.save(fig, OUT, "fig2_atlas")

# ---------------- Figure 3: positive control and suspension type ----------------
txt = text("amendment5_atlas.txt")
p1 = re.findall(r"P1 (\w+)\tm ([\d.]+)\tCPM added \d+\tmedian_L ([-\d.]+)\tfrac L>1 [\d.]+\town_match ([\d.]+)% \(chance ([\d.]+)%\)\tslope ([-\d.]+) \[([-\d.]+), ([-\d.]+)\]", txt)
fig = T.new(2, 2, T.FULL_MM, 145, margin=(14, 3, 7, 16), horizontal_spacing=0.13, vertical_spacing=0.2)
PROF = [("monoclonal", "Monoclonal", T.SERIES[0]), ("foreign", "Foreign polyclonal", T.SERIES[1])]
for prof, lab, c in PROF:
    s = [x for x in p1 if x[0] == prof]
    xs = [0.1 if float(x[1]) == 0 else float(x[1]) for x in s]
    mk = dict(size=4.5, color=c)
    fig.add_trace(go.Scatter(x=xs, y=[float(x[2]) for x in s], mode="lines+markers", line=dict(color=c, width=T.pt(1)), marker=mk, showlegend=False), 1, 1)
    lo, hi = [float(x[6]) for x in s], [float(x[7]) for x in s]
    fig.add_trace(go.Scatter(x=xs + xs[::-1], y=hi + lo[::-1], mode="lines", fill="toself", fillcolor=T.rgba(c, 0.15), line_width=0, showlegend=False, hoverinfo="skip"), 1, 2)
    fig.add_trace(go.Scatter(x=xs, y=[float(x[5]) for x in s], mode="lines+markers", line=dict(color=c, width=T.pt(1)), marker=mk, showlegend=False), 1, 2)
    fig.add_trace(go.Scatter(x=xs, y=[float(x[3]) for x in s], mode="lines+markers", line=dict(color=c, width=T.pt(1)), marker=mk, showlegend=False), 2, 1)
mono = [x for x in p1 if x[0] == "monoclonal"]
T.note(fig, 1, 1, f"<span style='color:{T.SERIES[0]}'>●</span> monoclonal profile<br><span style='color:{T.SERIES[1]}'>●</span> foreign polyclonal profile")
T.hline(fig, 1, 1, 2)
T.label(fig, 1, 1, math.log10(0.1), 2, "intrinsic Ig, <i>L</i> = 2", color=T.REF, yanchor="bottom", yshift=1)
T.hline(fig, 1, 2, 0.5)
T.label(fig, 1, 2, math.log10(30), 0.5, "slope = 0.5", color=T.REF, xanchor="right", yanchor="bottom", yshift=1)
chance = float(mono[0][4])
T.hline(fig, 2, 1, chance, dash="dot")
T.label(fig, 2, 1, math.log10(30), chance, "chance", color=T.REF, xanchor="right", yanchor="bottom", yshift=1)
for rr, cc in ((1, 1), (1, 2), (2, 1)):
    fig.update_xaxes(type="log", title_text="Added intrinsic Ig (multiple of median CPM)", tickvals=[0.1, 0.3, 1, 3, 10, 30],
                     ticktext=["0", "0.3", "1", "3", "10", "30"], row=rr, col=cc)
fig.update_yaxes(title_text="Median <i>L</i>", row=1, col=1)
fig.update_yaxes(title_text="Epithelial load slope (95% CI)", rangemode="tozero", row=1, col=2)
fig.update_yaxes(title_text="Own-match (%)", rangemode="tozero", row=2, col=1)
n1 = rows("n1_sample_class.tsv")
ctr = {m.group(1): (float(m.group(2)), float(m.group(3))) for m in re.finditer(r"^N1 (\w+)\tnucleus.*?contrast ([-\d.]+)\tAUC [\d.]+\tP ([\d.e+-]+)", txt, re.M)}
top = []
for i, (k, lab) in enumerate(CLS):
    for j, sus in enumerate(["cell", "nucleus"]):
        v = [num(r["D"]) for r in n1 if r["class"] == k and r["suspension"] == sus]
        v = T.box(fig, 2, 2, i + (j - 0.5) * 0.36, v, [COL["grey"], CLASS_COL[k]][j], width=0.32, size=1.5, alpha=[0.18, 0.4][j], fill=[0.08, 0.2][j])
        top.append(max(v))
ymax = max(top)
for i, (k, lab) in enumerate(CLS):
    c, pv = ctr[k]
    T.label(fig, 2, 2, i, ymax + 0.6, f"+{c:.2f}<br><i>P</i> {T.p_short(pv)}", xanchor="center", yanchor="bottom")
T.cats(fig, 2, 2, [lab for _, lab in CLS])
fig.update_yaxes(title_text="Class vs plasma Ig CPM (log<sub>2</sub>)", range=[None, ymax + 4.2], row=2, col=2)
T.note(fig, 2, 2, "left: cell   right: nucleus suspensions", x=0.01, y=0.0, yanchor="bottom", color=T.REF)
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 2, 1), ("d", 2, 2)])
T.save(fig, OUT, "fig3_sensitivity")

# ---------------- Figure 4: LuCA ----------------
ls = [r for r in rows("luca_samples.tsv") if r["thr"] == "1000"]
lsum = re.search(r"^thr 1000\tsamples (\d+)\trho\(frac_mal,A\) ([\d.]+) P ([\d.e+-]+)\tmedian R ([-\d.]+)", text("luca_summary.txt"), re.M).groups()
db = rows("doublet_samples.tsv")
fig = T.new(2, 2, T.FULL_MM, 140, margin=(14, 3, 7, 12), horizontal_spacing=0.13, vertical_spacing=0.2)
fig.add_trace(go.Scatter(x=[math.log10(num(r["A"])) for r in ls], y=[num(r["frac_mal"]) for r in ls], mode="markers",
                         marker=dict(color=T.rgba(COL["epi"], 0.6), size=4, line_width=0), showlegend=False), 1, 1)
fig.update_xaxes(title_text="Plasma-cell Ig share of sample UMIs (log<sub>10</sub>)", row=1, col=1)
fig.update_yaxes(title_text="Ig-high malignant cells (fraction)", row=1, col=1)
T.note(fig, 1, 1, f"Spearman <i>ρ</i> = {float(lsum[1]):.2f}, <i>P</i> = {T.fmt_p(float(lsum[2]))}<br><i>n</i> = {lsum[0]} samples")
fig.add_trace(go.Scatter(x=[0, 1], y=[0, 1], mode="lines", line=dict(dash="dash", color=T.REF, width=T.LINE), showlegend=False), 1, 2)
fig.add_trace(go.Scatter(x=[num(r["frac_tnk"]) for r in ls], y=[num(r["frac_mal"]) for r in ls], mode="markers",
                         marker=dict(color=T.rgba(COL["tnk"], 0.6), size=4, line_width=0), showlegend=False), 1, 2)
T.label(fig, 1, 2, 0.7, 0.7, "1:1", color=T.REF, xanchor="right", yanchor="bottom", xshift=-4, yshift=2)
T.note(fig, 1, 2, f"median log<sub>2</sub> ratio {T.m(float(lsum[3]))}<br>(UMI-matched)")
fig.update_xaxes(title_text="Ig-high T/NK cells (fraction)", range=[0, 1.02], row=1, col=2)
fig.update_yaxes(title_text="Ig-high malignant cells (fraction)", range=[0, 1.02], row=1, col=2)
for j, (k, lab, c) in enumerate([("D1_mal", "Malignant", COL["epi"]), ("D1_tnk", "T/NK", COL["tnk"])]):
    v = T.box(fig, 2, 1, j, [num(r[k]) for r in db], c, width=0.5, size=2.4)
    T.label(fig, 2, 1, j + 0.3, st.median(v), T.m(st.median(v)), xanchor="left")
T.hline(fig, 2, 1, 0)
T.cats(fig, 2, 1, ["Malignant", "T/NK"])
fig.update_yaxes(title_text="UMIs, Ig-high / Ig-low cells (log<sub>2</sub>)", row=2, col=1)
site = {r["sample"]: r["group"] for r in rows("meta_samples.tsv") if r["def"] == "DEF4" and r["thr"] == "1000"}
mrow = {r["sample"]: r for r in rows("meta_samples.tsv") if r["def"] == "DEF4" and r["thr"] == "1000"}
SITES = [("primary", "Primary tumour"), ("LN_metastasis", "Lymph node metastasis"), ("other_metastasis", "Other metastasis")]
for i, (g, lab) in enumerate(SITES):
    sub = [mrow[s] for s in mrow if site[s] == g]
    for j, (k, c) in enumerate([("frac_mal", COL["epi"]), ("frac_tnk", COL["tnk"])]):
        v = [num(r[k]) for r in sub if num(r[k]) is not None]
        x = i + (j - 0.5) * 0.36
        jx = T.jitter(len(v), 0.1)
        fig.add_trace(go.Scatter(x=[x + d for d in jx], y=v, mode="markers", marker=dict(size=2.8, color=T.rgba(c, 0.45), line_width=0), showlegend=False), 2, 2)
        m = st.mean(v)
        fig.add_trace(go.Scatter(x=[x - 0.14, x + 0.14], y=[m, m], mode="lines", line=dict(color=c, width=T.pt(1.6)), showlegend=False), 2, 2)
T.cats(fig, 2, 2, [f"{lab}<br>(<i>n</i> = {sum(site[s] == g for s in mrow)})" for g, lab in SITES])
fig.update_yaxes(title_text="Ig-high fraction per sample", rangemode="tozero", row=2, col=2)
T.note(fig, 2, 2, f"<span style='color:{COL['epi']}'>●</span> malignant   <span style='color:{COL['tnk']}'>●</span> T/NK   — mean",
       x=0.99, y=1.0, xanchor="right", yanchor="bottom")
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 2, 1), ("d", 2, 2)])
T.save(fig, OUT, "fig4_luca")

# ---------------- Figure 5: CITE-seq pooled runs ----------------
cl = rows("amendment6_cite_lanes.tsv")
lanes = sorted({r["lane"] for r in cl if r["sample"] == "pbmc"}, key=int)
pats = sorted({r["patient"] for r in cl if r["lane"] in lanes}, key=lambda q: -sum(1 for l in lanes if next(r["patient"] for r in cl if r["lane"] == l) == q))
PCOL = {q: T.SERIES[i] for i, q in enumerate(pats)}
fig = T.new(1, 3, T.FULL_MM, 64, margin=(14, 3, 9, 8), horizontal_spacing=0.1, column_widths=[0.36, 0.34, 0.30])
last = {}
for ln in lanes:
    g = {r["sample"]: num(r["ig_cpm"]) for r in cl if r["lane"] == ln and r["class"] == "tnk"}
    pat = next(r["patient"] for r in cl if r["lane"] == ln)
    fig.add_trace(go.Scatter(x=[0, 1, 2], y=[g.get("tumor"), g.get("normal"), g.get("pbmc")], mode="lines+markers",
                             line=dict(color=T.rgba(PCOL[pat], 0.8), width=T.pt(0.8)), marker=dict(size=3.5, color=PCOL[pat]), showlegend=False), 1, 1)
    last.setdefault(pat, []).append(g.get("pbmc"))
for i, q in enumerate(pats):
    T.label(fig, 1, 1, 2.08, math.log10(st.median(last[q])), f"Patient {i + 1}<br>({len(last[q])} runs)", color=PCOL[q], xanchor="left")
fig.update_xaxes(tickvals=[0, 1, 2], ticktext=["Tumour", "Normal lung", "Blood"], range=[-0.25, 2.75], row=1, col=1)
fig.update_yaxes(type="log", title_text="T/NK Ig CPM (pooled cells per run)", tickvals=[2000, 3000, 5000, 10000, 20000, 30000],
                 ticktext=["2k", "3k", "5k", "10k", "20k", "30k"], row=1, col=1)
SAMP = [("tumor", "Tumour", COL["epi"]), ("normal", "Normal lung", COL["fib"]), ("pbmc", "Blood", COL["tnk"])]
for i, (k, lab) in enumerate([("epithelial", "Epithelial"), ("tnk", "T/NK")]):
    for j, (s, sl_, c) in enumerate(SAMP):
        v = [num(r["L_vs_lane_plasma"]) for r in cl if r["sample"] == s and r["class"] == k]
        T.box(fig, 1, 2, i + (j - 1) * 0.28, v, c, width=0.24, size=2.6)
T.hband(fig, 1, 2)
T.cats(fig, 1, 2, ["Epithelial", "T/NK"])
fig.update_yaxes(title_text="<i>L</i> vs tissue plasma cells of the run", row=1, col=2)
T.note(fig, 1, 2, "   ".join(f"<span style='color:{c}'>■</span> {lab}" for _, lab, c in SAMP), x=0.5, y=1.02, xanchor="center", yanchor="bottom")
share = re.findall(r"C2 tag share lane (\d+)\tCD138 [^\t]+\tCD38 plasma ([\d.]+) T/NK ([\d.]+) epithelial ([\d.]+)", text("cite_summary.txt"))
for j, (lab, c) in enumerate([("Plasma", COL["plasma"]), ("T/NK", COL["tnk"]), ("Epithelial", COL["epi"])]):
    T.box(fig, 1, 3, j, [float(x[1 + j]) for x in share], c, width=0.6, size=3)
T.cats(fig, 1, 3, ["Plasma", "T/NK", "Epithelial"])
fig.update_yaxes(type="log", title_text="CD38 share of antibody tags (per run)", tickvals=[0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1],
                 ticktext=["0.001", "0.003", "0.01", "0.03", "0.1", "0.3", "1"], row=1, col=3)
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 1, 3)])
T.save(fig, OUT, "fig5_cite")

# ---------------- Figure 6: SCLC libraries and cell lines ----------------
fig = T.new(1, 3, T.FULL_MM, 72, margin=(14, 3, 7, 17), horizontal_spacing=0.1, column_widths=[0.26, 0.40, 0.34])
a4 = {r["sample"]: r for r in rows("sclc_libraries.tsv")}
a5 = {r["sample"]: r for r in rows("sclc_noDERL3_libraries.tsv")}
libs = [s for s in a4 if int(a4[s]["tumour"]) >= 20 and int(a4[s]["plasma"]) >= 10]
PC = {"P1": T.SERIES[0], "P2": T.SERIES[1], "P3": T.SERIES[2]}
ends = {}
for s in libs:
    pt_ = a4[s]["patient"]
    y = [num(a4[s]["L_tumour"]), num(a5[s]["L_tumour"])]
    fig.add_trace(go.Scatter(x=[0, 1], y=y, mode="lines+markers", line=dict(color=PC[pt_], width=T.pt(0.8)), marker=dict(size=3.5, color=PC[pt_]),
                             showlegend=False), 1, 1)
    ends.setdefault(pt_, []).append(y[1])
for pt_, v in ends.items():
    T.label(fig, 1, 1, 1.06, st.mean(v), f"Patient {pt_[1]}", color=PC[pt_], xanchor="left")
T.hband(fig, 1, 1)
fig.update_xaxes(tickvals=[0, 1], ticktext=["4 plasma<br>markers", "without<br><i>DERL3</i>"], range=[-0.2, 1.55], row=1, col=1)
fig.update_yaxes(title_text="<i>L</i>, tumour vs plasma cells", row=1, col=1)
cell = [r for r in rows("rna_lines.tsv") if num(r["ig_rna_tpm"]) is not None]
lt = lambda v: math.log10(v + 0.01)
GRP = [("Myeloma", "Myeloma", COL["plasma"]), ("BLymphoma", "B lymphoma", COL["B"]), ("Carcinoma", "Carcinoma", COL["epi"]), ("Other", "Other", COL["grey"])]
labs = []
for j, (g, lab, c) in enumerate(GRP):
    v = [lt(num(r["ig_rna_tpm"])) for r in cell if r["group"] == g]
    T.box(fig, 1, 2, j, v, c, width=0.6, size=1.6, alpha=0.35)
    labs.append(f"{lab}<br>({len(v)})")
    if g == "Myeloma":
        mm_med = st.median([num(r["ig_rna_tpm"]) for r in cell if r["group"] == g])
T.hline(fig, 1, 2, lt(0.01 * mm_med))
T.note(fig, 1, 2, "- - 1% of myeloma median", x=0.99, y=0.99, xanchor="right", color=T.REF)
T.cats(fig, 1, 2, labs)
fig.update_yaxes(title_text="Ig constant RNA, log<sub>10</sub>(TPM + 0.01)", range=[-2.4, 6.5], row=1, col=2)
g = [r for r in rows("rna_protein_genes.tsv") if r["set"] == "CCLE_TMT"]
ig = next(r for r in g if r["gene"].startswith("Ig constant"))
sd0, rho_ig = float(ig["rna_sd"]), float(ig["rho"])
ref = [float(r["rho"]) for r in g if not r["gene"].startswith("Ig") and num(r["rho"]) is not None and 0.75 * sd0 <= float(r["rna_sd"]) <= 1.33 * sd0]
n_ref = re.search(r"CCLE_TMT: RNA-SD-matched genes n (\d+)", text("rna_protein_reference.txt")).group(1)
pct = 100 * sum(x < rho_ig for x in ref) / len(ref)
fig.add_trace(go.Histogram(x=ref, xbins=dict(start=-0.4, end=1.0, size=0.05), marker=dict(color=COL["light"], line=dict(color="white", width=T.pt(0.5))),
                           showlegend=False), 1, 3)
fig.add_vline(x=rho_ig, line=dict(color=COL["tnk"], width=T.pt(1.2)), opacity=1, row=1, col=3)
fig.add_annotation(x=rho_ig, y=1, xref="x3", yref="y3 domain", xanchor="left", yanchor="top", xshift=3, showarrow=False, align="left",
                   text=f"<span style='color:{COL['tnk']}'>Ig constant</span><br><i>ρ</i> = {T.m(rho_ig)}, percentile {pct:.0f}", font=dict(size=T.SIZE_TICK))
T.note(fig, 1, 3, f"genes with matched<br>RNA variation<br>(<i>n</i> = {int(n_ref):,})", x=0.33, y=0.62, color=T.REF)
fig.update_xaxes(title_text="Spearman <i>ρ</i>, protein vs RNA", range=[-0.4, 1.0], row=1, col=3)
fig.update_yaxes(title_text="Genes", row=1, col=3)
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 1, 3)])
T.save(fig, OUT, "fig6_lines")

# ---------------- Figure 7: xenografts and Ig locus chromatin ----------------
xr = [r for r in rows("xeno_samples.tsv") if r["eligible"] == "true"]
xsum = text("pdx_summary.txt")
fig = T.new(2, 3, T.FULL_MM, 135, margin=(14, 3, 8, 8), horizontal_spacing=0.11, vertical_spacing=0.27)
lx = lambda v: math.log10(v + 0.01)
HOST = [("Nude", lambda r: r["host"] == "nude"), ("NSG or<br>NOD/SCID", lambda r: r["host"] != "nude")]
for i, (lab, f) in enumerate(HOST):
    sub = [r for r in xr if f(r)]
    for j, (k, c) in enumerate([("human_Ig_CPM", COL["human"]), ("mouse_Ig_CPM", COL["mouse"])]):
        T.box(fig, 1, 1, i + (j - 0.5) * 0.4, [lx(float(r[k])) for r in sub], c, width=0.34, size=2.8)
hcc = [lx(float(r["human_Ig_CPM"])) for r in xr if r["series"] == "GSE222791" and float(r["human_Ig_CPM"]) > 10]
if hcc:
    hx = [i for i, (_, f) in enumerate(HOST) if any(f(r) for r in xr if r["series"] == "GSE222791")][0]
    T.label(fig, 1, 1, hx - 0.2, max(hcc), "HCC graft<br>plasma cells", color=T.REF, xanchor="left", ax=40, ay=-4)
pmed = float(re.search(r"median epithelial Ig CPM ([\d.]+)", txt).group(1))
T.hline(fig, 1, 1, math.log10(pmed))
T.label(fig, 1, 1, 1.55, math.log10(pmed), "patient epithelial median", color=T.REF, xanchor="right", yanchor="bottom", yshift=1)
T.cats(fig, 1, 1, [lab for lab, _ in HOST])
fig.update_yaxes(title_text="log<sub>10</sub>(Ig CPM + 0.01), human tumour cells", range=[-2.2, 3.2], row=1, col=1)
T.note(fig, 1, 1, f"<span style='color:{COL['human']}'>■</span> human Ig   <span style='color:{COL['mouse']}'>■</span> mouse Ig", x=0.5, y=1.0,
       xanchor="center", yanchor="bottom")
nude = [r for r in xr if r["host"] == "nude" and int(r["mouse_cells"]) > 0]
fig.add_trace(go.Scatter(x=[100 * int(r["mouse_plasma"]) / int(r["mouse_cells"]) for r in nude], y=[lx(float(r["mouse_Ig_CPM"])) for r in nude], mode="markers",
                         marker=dict(size=4.5, color=T.rgba(COL["mouse"], 0.85), line=dict(color="white", width=0.5)), showlegend=False), 1, 2)
rx = re.search(r"nude samples \(n (\d+)\) ([\d.]+) \(P ([\d.e+-]+)\)", xsum).groups()
T.note(fig, 1, 2, f"Spearman <i>ρ</i> = {float(rx[1]):.2f}<br><i>P</i> = {T.fmt_p(float(rx[2]))}, <i>n</i> = {rx[0]}", x=0.97, y=0.03, xanchor="right", yanchor="bottom")
fig.update_xaxes(title_text="Mouse plasma cells (% of mouse cells)", row=1, col=2)
fig.update_yaxes(title_text="log<sub>10</sub>(mouse Ig CPM + 0.01)", row=1, col=2)
chrom = {}
cs = text("chromatin_summary.txt")
for m in re.finditer(r"^exploratory (\S+)\tlines (\d+)\tIGH-JCmu active (\d+)", cs, re.M):
    chrom[m.group(1)] = [int(m.group(2)), 0, int(m.group(3))]
for m in re.finditer(r"^(B_positive_control|carcinoma|other)\tlines (\d+)\tactive Ig loci (\d+)", cs, re.M):
    chrom[m.group(1)][1] = int(m.group(3))
CH = [("B_positive_control", "B cell<br>lines"), ("carcinoma", "Carcinoma<br>lines"), ("other", "Other<br>lines")]
for j, (idx, nm, c) in enumerate([(1, "<i>IGK</i> and <i>IGH</i> (pre-specified)", COL["plasma"]), (2, "<i>IGH</i> J-Cμ (exploratory)", COL["B"])]):
    xs = [i + (j - 0.5) * 0.38 for i in range(3)]
    ys = [100 * chrom[k][idx] / chrom[k][0] for k, _ in CH]
    fig.add_trace(go.Bar(x=xs, y=ys, width=0.36, marker=dict(color=c, line_width=0), showlegend=False,
                         text=[f"{chrom[k][idx]}/{chrom[k][0]}" for k, _ in CH], textposition="outside", textfont=dict(size=T.SIZE_TICK),
                         cliponaxis=False), 1, 3)
T.cats(fig, 1, 3, [lab for _, lab in CH])
fig.update_yaxes(title_text="Cell lines with accessible elements (%)", range=[0, 112], row=1, col=3)
T.note(fig, 1, 3, f"<span style='color:{COL['plasma']}'>■</span> <i>IGK</i> and <i>IGH</i> (pre-specified)<br>"
                  f"<span style='color:{COL['B']}'>■</span> <i>IGH</i> J-Cμ (exploratory)", x=0.99, y=1.0, xanchor="right", yanchor="bottom")
ag = [r for r in rows("atac_groups.tsv") if r["sample"].startswith("CRC")]
crc = sorted({r["sample"] for r in ag}, key=lambda s: int(s.split("-")[1]))
GR = [("epithelial", "Tumour epithelial", COL["epi"]), ("T_NK", "T and NK", COL["tnk"]), ("B_lineage", "B lineage", COL["plasma"])]
for col, el, lab in [(1, "IGH-JCmu", "<i>IGH</i> J-Cμ"), (2, "IGK-JC", "<i>IGK</i> J-C"), (3, "IGL-JC", "<i>IGL</i> J-C")]:
    for j, (gname, nm, c) in enumerate(GR):
        sub = {r["sample"]: float(r["E"]) for r in ag if r["element"] == el and r["group"] == gname}
        fig.add_trace(go.Scatter(x=[i + (j - 1) * 0.22 for i in range(len(crc))], y=[sub[s] for s in crc], mode="markers",
                                 marker=dict(size=5, color=c, line=dict(color="white", width=0.5)), name=nm, showlegend=(col == 1)), 2, col)
    T.hline(fig, 2, col, 1, dash="dot")
    T.title(fig, 2, col, lab)
    fig.update_xaxes(tickvals=list(range(len(crc))), ticktext=[f"CRC-{s.split('-')[1]}" for s in crc], range=[-0.5, len(crc) - 0.5], row=2, col=col)
    fig.update_yaxes(type="log", tickvals=[0.3, 1, 3, 10, 30], ticktext=["0.3", "1", "3", "10", "30"], range=[math.log10(0.25), math.log10(70)], row=2, col=col)
fig.update_yaxes(title_text="Fragments / random windows", row=2, col=1)
xd, yd = T.domain(fig, 2, 1)
fig.update_layout(showlegend=True, legend=dict(orientation="h", x=0.5, xanchor="center", y=yd[1] + 0.07, yanchor="bottom", itemwidth=30))
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 1, 3), ("d", 2, 1), ("e", 2, 2), ("f", 2, 3)])
T.save(fig, OUT, "fig7_xeno_atac")

# ---------------- Figure S1: ProCan reference ----------------
g = [r for r in rows("rna_protein_genes.tsv") if r["set"] == "ProCan"]
ig = next(r for r in g if r["gene"].startswith("Ig constant"))
sd0, rho_ig = float(ig["rna_sd"]), float(ig["rho"])
ref = [float(r["rho"]) for r in g if not r["gene"].startswith("Ig") and num(r["rho"]) is not None and 0.75 * sd0 <= float(r["rna_sd"]) <= 1.33 * sd0]
allg = [float(r["rho"]) for r in g if not r["gene"].startswith("Ig") and num(r["rho"]) is not None]
fig = T.new(1, 2, T.ONEHALF_MM, 55, margin=(14, 3, 7, 11), horizontal_spacing=0.16)
for c, (v, nm) in enumerate([(allg, "All genes"), (ref, "Genes with matched RNA variation")], start=1):
    fig.add_trace(go.Histogram(x=v, xbins=dict(start=-0.6, end=1.0, size=0.04), marker=dict(color=COL["light"] if c == 1 else COL["grey"],
                               line=dict(color="white", width=T.pt(0.4))), showlegend=False), 1, c)
    fig.add_vline(x=rho_ig, line=dict(color=COL["tnk"], width=T.pt(1.2)), opacity=1, row=1, col=c)
    T.title(fig, 1, c, f"{nm} (<i>n</i> = {len(v):,})")
    fig.update_xaxes(title_text="Spearman <i>ρ</i>, protein vs RNA", row=1, col=c)
fig.add_annotation(x=rho_ig, y=1, xref="x", yref="y domain", xanchor="left", yanchor="top", xshift=3, showarrow=False, align="left",
                   text=f"<span style='color:{COL['tnk']}'>Ig constant</span><br><i>ρ</i> = {T.m(rho_ig)}", font=dict(size=T.SIZE_TICK))
fig.update_yaxes(title_text="Genes", row=1, col=1)
T.letters(fig, [("a", 1, 1), ("b", 1, 2)], dy_mm=4)
T.save(fig, OUT, "figS1_procan")
print("figures written")
