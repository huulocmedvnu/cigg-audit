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
fig = T.new(2, 2, T.FULL_MM, 165, margin=(14, 3, 8, 16), horizontal_spacing=0.13, vertical_spacing=0.2)
# row 2: Ig CPM boxes (c) at left, repertoire own-match as horizontal bars (d) at right, category labels left of d
fig.update_xaxes(domain=[0, 0.5], row=1, col=1)
fig.update_xaxes(domain=[0.63, 1.0], row=1, col=2)
fig.update_xaxes(domain=[0, 0.5], row=2, col=1)
fig.update_xaxes(domain=[0.71, 1.0], row=2, col=2)
ncls = []
for i, (k, lab) in enumerate(CLS):
    v = [num(r["L"]) for r in w if r["class"] == k]
    v = [x for x in v if x is not None]
    T.box(fig, 1, 1, i, v, CLASS_COL[k], width=0.55, fill=0.18, size=1.4, alpha=0.25)
    ncls.append(len(v))
T.hband(fig, 1, 1)
T.hline(fig, 1, 1, 0, dash="dot")
T.cats(fig, 1, 1, [f"{lab}<br>({n:,})" for (_, lab), n in zip(CLS, ncls)])
fig.update_yaxes(title_text="<i>L</i>, class vs plasma cells (log<sub>2</sub>)", range=[-6, 6], dtick=2, row=1, col=1)
T.note(fig, 1, 1, "ambient range |<i>L</i>| ≤ 1", x=0.99, y=0.99, xanchor="right", color=T.INK)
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
# c: Ig CPM with and without plasma cells
free = {m.group(1): float(m.group(2)) for m in re.finditer(r"^plasma-free (\w+)\tn \d+\tmedian CPM ([\d.]+)", wsum, re.M)}
for i, (k, lab) in enumerate(CLS):
    v = [lg10(num(r["cpm"])) for r in w if r["class"] == k and num(r["cpm"]) is not None]
    v = T.box(fig, 2, 1, i, v, CLASS_COL[k], width=0.5, fill=0.18, size=1.4, alpha=0.25)
    med = st.median(v)
    fig.add_trace(go.Scatter(x=[i], y=[lg10(free[k])], mode="markers", marker=dict(symbol="diamond", size=7, color="white",
                                                                                    line=dict(color=T.INK, width=T.pt(1))),
                             name="median of plasma-free samples", showlegend=i == 0, legend="legend2"), 2, 1)
    T.label(fig, 2, 1, i, max(v) + 0.25, f"{10 ** med / free[k]:.0f}×", xanchor="center", yanchor="bottom", color=T.INK)
T.cats(fig, 2, 1, [lab for _, lab in CLS])
fig.update_yaxes(title_text="Ig CPM (log<sub>10</sub>)", range=[-1.3, 7.4], row=2, col=1)
T.note(fig, 2, 1, "box: samples with ≥ 20 plasma cells", x=0.0, y=1.0, xanchor="left", yanchor="bottom", )
T.legend_in(fig, 2, 1, x=0.0, y=1.0, xanchor="left", yanchor="top", which="legend2")
# d: repertoire own-match, horizontal bars
groups = [("All", lambda r: True), ("Cancer", lambda r: r["cancer"] == "true"), ("Non-cancer", lambda r: r["cancer"] == "false")] + \
         [(t.capitalize(), (lambda t: lambda r: r["tissue"] == t)(t)) for t in ["lung", "breast", "intestine", "kidney", "liver"]]
names, own, ch = [], [], []
for g, f in groups:
    s = [r for r in p if f(r) and int(r["n_compared"]) > 1]
    names.append(f"{g} ({len(s):,})")
    own.append(100 * sum(r["rank_own"] == "1" for r in s) / len(s))
    ch.append(100 * sum(1 / int(r["n_compared"]) for r in s) / len(s))
yi = list(range(len(names)))
fig.add_trace(go.Bar(y=[y - 0.19 for y in yi], x=own, width=0.36, orientation="h", marker=dict(color=COL["epi"], line_width=0), showlegend=False), 2, 2)
fig.add_trace(go.Bar(y=[y + 0.19 for y in yi], x=ch, width=0.36, orientation="h", marker=dict(color=T.rgba(COL["epi"], 0.3), line_width=0), showlegend=False), 2, 2)
for y, a, b in zip(yi, own, ch):
    T.label(fig, 2, 2, a, y - 0.19, f"{a / b:.1f}×", xanchor="left", xshift=2)
fig.update_yaxes(tickvals=yi, ticktext=names, range=[len(names) - 0.4, -0.6], row=2, col=2)
fig.update_xaxes(title_text="Samples (%)", range=[0, max(own) * 1.3], row=2, col=2)
T.note(fig, 2, 2, f"<span style='color:{COL['epi']}'>■</span> own sample ranks first<br><span style='color:{T.rgba(COL['epi'], 0.4)}'>■</span> chance", x=1.0, y=1.0,
       xanchor="right", yanchor="bottom")
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 2, 1)])
xd, yd = T.domain(fig, 2, 2)
W_ = fig.layout.width - fig.layout.margin.l - fig.layout.margin.r
H_ = fig.layout.height - fig.layout.margin.t - fig.layout.margin.b
fig.add_annotation(text="<b>d</b>", xref="paper", yref="paper", x=T.domain(fig, 1, 2)[0][0] - T.mm(11) / W_, y=yd[1] + T.mm(3) / H_,
                   xanchor="left", yanchor="bottom", showarrow=False, font=dict(size=T.SIZE_LETTER, color="black"))
T.save(fig, OUT, "fig2_atlas")

# ---------------- Figure 3: positive control and suspension type ----------------
txt = text("atlas_checks.txt")
p1 = re.findall(r"P1 (\w+)\tm ([\d.]+)\tCPM added \d+\tmedian_L ([-\d.]+)\tfrac L>1 [\d.]+\town_match ([\d.]+)% \(chance ([\d.]+)%\)\tslope ([-\d.]+) \[([-\d.]+), ([-\d.]+)\]", txt)
fig = T.new(2, 2, T.FULL_MM, 160, margin=(14, 3, 7, 16), horizontal_spacing=0.13, vertical_spacing=0.2)
PCOL = ["#00CC96", "#FFA15A"]
# the two profiles differ by marker symbol and line dash as well as colour
PROF = [("monoclonal", "monoclonal profile", PCOL[0], "circle", "solid"), ("foreign", "foreign polyclonal profile", PCOL[1], "square", "dash")]
for prof, lab, c, sym, dash in PROF:
    s = [x for x in p1 if x[0] == prof]
    xs = [0.1 if float(x[1]) == 0 else float(x[1]) for x in s]
    mk = dict(size=5, color=c, symbol=sym)
    ln = dict(color=c, width=T.pt(1), dash=dash)
    fig.add_trace(go.Scatter(x=xs, y=[float(x[2]) for x in s], mode="lines+markers", line=ln, marker=mk, name=lab, showlegend=True), 1, 1)
    lo, hi = [float(x[6]) for x in s], [float(x[7]) for x in s]
    fig.add_trace(go.Scatter(x=xs + xs[::-1], y=hi + lo[::-1], mode="lines", fill="toself", fillcolor=T.rgba(c, 0.15), line_width=0, showlegend=False, hoverinfo="skip"), 1, 2)
    fig.add_trace(go.Scatter(x=xs, y=[float(x[5]) for x in s], mode="lines+markers", line=ln, marker=mk, showlegend=False), 1, 2)
    fig.add_trace(go.Scatter(x=xs, y=[float(x[3]) for x in s], mode="lines+markers", line=ln, marker=mk, showlegend=False), 2, 1)
mono = [x for x in p1 if x[0] == "monoclonal"]
T.legend_in(fig, 1, 1, x=0.02, y=1.0)
T.hline(fig, 1, 1, 2)
T.label(fig, 1, 1, math.log10(0.1), 2, "intrinsic Ig, <i>L</i> = 2", color=T.INK, yanchor="bottom", yshift=1)
T.hline(fig, 1, 2, 0.5)
T.label(fig, 1, 2, math.log10(30), 0.5, "slope = 0.5", color=T.INK, xanchor="right", yanchor="bottom", yshift=1)
chance = float(mono[0][4])
T.hline(fig, 2, 1, chance, dash="dot")
T.label(fig, 2, 1, math.log10(30), chance, "chance", color=T.INK, xanchor="right", yanchor="bottom", yshift=1)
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
        v = T.box(fig, 2, 2, i + (j - 0.5) * 0.36, v, CLASS_COL[k], width=0.32, size=1.5, alpha=[0.12, 0.45][j], fill=[0.0, 0.3][j])
        top.append(max(v))
ymax = max(top)
for i, (k, lab) in enumerate(CLS):
    c, pv = ctr[k]
    T.label(fig, 2, 2, i, ymax + 0.6, f"+{c:.2f}<br><i>P</i> =<br>{T.p_short(pv)}", xanchor="center", yanchor="bottom")
T.cats(fig, 2, 2, [lab for _, lab in CLS])
fig.update_yaxes(title_text="Class vs plasma Ig CPM (log<sub>2</sub>)", range=[None, ymax + 8.5], row=2, col=2)
fig.update_xaxes(domain=[0, 0.41], row=2, col=1)
fig.update_xaxes(domain=[0.53, 1.0], row=2, col=2)
T.note(fig, 2, 2, "open box: cell suspensions<br>filled box: nucleus suspensions", x=0.01, y=0.0, yanchor="bottom", color=T.INK)
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 2, 1), ("d", 2, 2)])
T.save(fig, OUT, "fig3_sensitivity")

# ---------------- Figure 4: LuCA ----------------
ls = [r for r in rows("luca_samples.tsv") if r["thr"] == "1000"]
lsum = re.search(r"^thr 1000\tsamples (\d+)\trho\(frac_mal,A\) ([\d.]+) P ([\d.e+-]+)\tmedian R ([-\d.]+)", text("luca_summary.txt"), re.M).groups()
db = rows("doublet_samples.tsv")
fig = T.new(2, 2, T.FULL_MM, 150, margin=(14, 3, 8, 14), horizontal_spacing=0.13, vertical_spacing=0.2)
fig.add_trace(go.Scatter(x=[math.log10(num(r["A"])) for r in ls], y=[num(r["frac_mal"]) for r in ls], mode="markers",
                         marker=dict(color=T.rgba(COL["epi"], 0.6), size=4, line_width=0), showlegend=False), 1, 1)
fig.update_xaxes(title_text="Plasma-cell Ig share of sample UMIs (log<sub>10</sub>)", row=1, col=1)
fig.update_yaxes(title_text="Ig-high malignant cells (fraction)", row=1, col=1)
T.note(fig, 1, 1, f"Spearman <i>ρ</i> = {float(lsum[1]):.2f}, <i>P</i> = {T.fmt_p(float(lsum[2]))}<br><i>n</i> = {lsum[0]} samples")
fig.add_trace(go.Scatter(x=[0, 1], y=[0, 1], mode="lines", line=dict(dash="dash", color=T.INK, width=T.LINE), showlegend=False), 1, 2)
fig.add_trace(go.Scatter(x=[num(r["frac_tnk"]) for r in ls], y=[num(r["frac_mal"]) for r in ls], mode="markers",
                         marker=dict(color=T.rgba(COL["tnk"], 0.6), size=4, line_width=0), showlegend=False), 1, 2)
T.label(fig, 1, 2, 0.7, 0.7, "1:1", color=T.INK, xanchor="right", yanchor="bottom", xshift=-4, yshift=2)
T.note(fig, 1, 2, f"median log<sub>2</sub> ratio {T.m(float(lsum[3]))}<br>(UMI-matched)")
fig.update_xaxes(title_text="Ig-high T/NK cells (fraction)", range=[0, 1.02], row=1, col=2)
fig.update_yaxes(title_text="Ig-high malignant cells (fraction)", range=[0, 1.02], row=1, col=2)
for j, (k, lab, c) in enumerate([("D1_mal", "Malignant", COL["epi"]), ("D1_tnk", "T/NK", COL["tnk"])]):
    v = T.box(fig, 2, 2, j, [num(r[k]) for r in db], c, width=0.5, size=2.4)
    T.label(fig, 2, 2, j + 0.3, st.median(v), T.m(st.median(v)), xanchor="left")
T.hline(fig, 2, 2, 0)
T.cats(fig, 2, 2, ["Malignant", "T/NK"])
fig.update_yaxes(title_text="UMIs, Ig-high / Ig-low cells (log<sub>2</sub>)", row=2, col=2)
site = {r["sample"]: r["group"] for r in rows("meta_samples.tsv") if r["def"] == "DEF4" and r["thr"] == "1000"}
mrow = {r["sample"]: r for r in rows("meta_samples.tsv") if r["def"] == "DEF4" and r["thr"] == "1000"}
SITES = [("primary", "Primary<br>tumour"), ("LN_metastasis", "Lymph node<br>metastasis"), ("other_metastasis", "Other<br>metastasis")]
for i, (g, lab) in enumerate(SITES):
    sub = [mrow[s] for s in mrow if site[s] == g]
    for j, (k, c, sym) in enumerate([("frac_mal", COL["epi"], "circle"), ("frac_tnk", COL["tnk"], "square")]):
        v = [num(r[k]) for r in sub if num(r[k]) is not None]
        x = i + (j - 0.5) * 0.36
        jx = T.jitter(len(v), 0.1)
        fig.add_trace(go.Scatter(x=[x + d for d in jx], y=v, mode="markers", marker=dict(size=3, color=T.rgba(c, 0.5), line_width=0, symbol=sym), showlegend=False), 2, 1)
        m = st.mean(v)
        fig.add_trace(go.Scatter(x=[x - 0.14, x + 0.14], y=[m, m], mode="lines", line=dict(color=c, width=T.pt(1.6)), showlegend=False), 2, 1)
T.cats(fig, 2, 1, [f"{lab}<br>(<i>n</i> = {sum(site[s] == g for s in mrow)})" for g, lab in SITES])
fig.update_yaxes(title_text="Ig-high fraction per sample", rangemode="tozero", row=2, col=1)
T.note(fig, 2, 1, f"<span style='color:{COL['epi']}'>●</span> malignant   <span style='color:{COL['tnk']}'>■</span> T/NK   — mean",
       x=0.99, y=1.0, xanchor="right", yanchor="bottom")
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 2, 1), ("d", 2, 2)])
T.save(fig, OUT, "fig4_luca")

# ---------------- Figure 5: CITE-seq pooled runs ----------------
cl = rows("cite_lanes.tsv")
lanes = sorted({r["lane"] for r in cl if r["sample"] == "pbmc"}, key=int)
pats = sorted({r["patient"] for r in cl if r["lane"] in lanes}, key=lambda q: -sum(1 for l in lanes if next(r["patient"] for r in cl if r["lane"] == l) == q))
PCOL = {q: T.SERIES[i] for i, q in enumerate(pats)}
fig = T.new(2, 3, T.FULL_MM, 150, margin=(14, 3, 10, 9), horizontal_spacing=0.1, vertical_spacing=0.2, column_widths=[0.36, 0.34, 0.30])
last = {}
for ln in lanes:
    g = {r["sample"]: num(r["ig_cpm"]) for r in cl if r["lane"] == ln and r["class"] == "tnk"}
    pat = next(r["patient"] for r in cl if r["lane"] == ln)
    fig.add_trace(go.Scatter(x=[0, 1, 2], y=[g.get("tumor"), g.get("normal"), g.get("pbmc")], mode="lines+markers",
                             line=dict(color=T.rgba(PCOL[pat], 0.8), width=T.pt(0.8)), marker=dict(size=3.5, color=PCOL[pat]), showlegend=False), 1, 1)
    last.setdefault(pat, []).append(g.get("pbmc"))
for i, q in enumerate(pats):
    T.label(fig, 1, 1, 2.08, math.log10(st.median(last[q])), f"Patient {i + 1}<br>({len(last[q])} runs)", color=T.text_col(PCOL[q]), xanchor="left")
fig.update_xaxes(tickvals=[0, 1, 2], ticktext=["Tumour", "Normal lung", "Blood"], range=[-0.25, 2.75], row=1, col=1)
fig.update_yaxes(type="log", title_text="T/NK Ig CPM (pooled cells per run)", tickvals=[2000, 3000, 5000, 10000, 20000, 30000],
                 ticktext=["2k", "3k", "5k", "10k", "20k", "30k"], row=1, col=1)
SAMP = [("tumor", "Tumour", COL["epi"], "circle", "●"), ("normal", "Normal lung", COL["fib"], "square", "■"), ("pbmc", "Blood", COL["tnk"], "triangle-up", "▲")]
for i, (k, lab) in enumerate([("epithelial", "Epithelial"), ("tnk", "T/NK")]):
    for j, (s, sl_, c, sym, _) in enumerate(SAMP):
        v = [num(r["L_vs_lane_plasma"]) for r in cl if r["sample"] == s and r["class"] == k]
        T.box(fig, 1, 2, i + (j - 1) * 0.28, v, c, width=0.24, size=3, symbol=sym)
T.hband(fig, 1, 2)
T.cats(fig, 1, 2, ["Epithelial", "T/NK"])
fig.update_yaxes(title_text="<i>L</i> vs tissue plasma cells of the run", row=1, col=2)
T.note(fig, 1, 2, "   ".join(f"<span style='color:{c}'>{g}</span> {lab}" for _, lab, c, _, g in SAMP), x=0.5, y=1.02, xanchor="center", yanchor="bottom")
share = re.findall(r"C2 tag share lane (\d+)\tCD138 [^\t]+\tCD38 plasma ([\d.]+) T/NK ([\d.]+) epithelial ([\d.]+)", text("cite_summary.txt"))
for j, (lab, c) in enumerate([("Plasma", COL["plasma"]), ("T/NK", COL["tnk"]), ("Epithelial", COL["epi"])]):
    T.box(fig, 1, 3, j, [float(x[1 + j]) for x in share], c, width=0.6, size=3)
T.cats(fig, 1, 3, ["Plasma", "T/NK", "Epithelial"])
fig.update_yaxes(type="log", title_text="CD38 share of antibody tags (per run)", tickvals=[0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1],
                 ticktext=["0.001", "0.003", "0.01", "0.03", "0.1", "0.3", "1"], row=1, col=3)
# plate-based (Smart-seq2) versus droplet libraries
tp = rows("plate_ts_pairs.tsv")
for r in tp:
    a, b = num(r["logK_epi_dr"]), num(r["logK_epi_pl"])
    fig.add_trace(go.Scatter(x=[0, 1], y=[a, b], mode="lines+markers", line=dict(color=T.rgba(COL["epi"], 0.7), width=T.pt(0.8)),
                             marker=dict(size=4, color=COL["epi"]), showlegend=False), 2, 1)
labs = sorted(((num(r["logK_epi_pl"]), r["tissue_general"].replace("respiratory system", "trachea")) for r in tp), reverse=True)
yl = []
for y, t in labs:
    yl.append(min(y, yl[-1] - 0.3) if yl else y)
    T.label(fig, 2, 1, 1.06, yl[-1], t, xanchor="left")
pts = re.search(r"^P1 median D ([-\d.]+), D<0 in \d+% \((\d+)/(\d+)\), sign test P ([\d.e+-]+)", text("plate_summary.txt"), re.M).groups()
T.note(fig, 2, 1, f"median difference {T.m(float(pts[0]))}<br>{pts[1]} of {pts[2]} pairs lower in plate", x=0.98, xanchor="right")
T.cats(fig, 2, 1, ["Droplet", "Plate"])
fig.update_xaxes(range=[-0.3, 1.9], row=2, col=1)
fig.update_yaxes(title_text="Epithelial / plasma-cell Ig CPM (log<sub>10</sub>)", row=2, col=1)
lu = [r for r in rows("plate_luca_units.tsv") if int(r["n_pc"]) >= 10 and int(r["n_epi"]) >= 20]
for j, pf in enumerate(["droplet", "plate"]):
    v = [num(r["logK_epi"]) for r in lu if r["plat"] == pf]
    v = T.box(fig, 2, 2, j, [x for x in v if x is not None], COL["epi"], width=0.5, size=2.6)
    T.label(fig, 2, 2, j + 0.3, st.median(v), T.m(st.median(v)), xanchor="left")
    for k, (key, c, sym) in enumerate([("ighigh_epi", COL["epi"], "circle"), ("ighigh_tnk", COL["tnk"], "square")]):
        hv = [num(r[key]) for r in lu if r["plat"] == pf and num(r[key]) is not None]
        T.box(fig, 2, 3, j + (k - 0.5) * 0.36, hv, c, width=0.3, size=2.8, symbol=sym)
p2 = re.search(r"^P2 LuCA: plate units (\d+), droplet units (\d+);.*Mann-Whitney P ([\d.e+-]+)", text("plate_summary.txt"), re.M).groups()
T.note(fig, 2, 2, f"Mann-Whitney<br><i>P</i> = {T.fmt_p(float(p2[2]))}", x=0.98, y=0.98, xanchor="right", yanchor="top")
T.cats(fig, 2, 2, [f"Droplet<br>(<i>n</i> = {p2[1]})", f"Plate<br>(<i>n</i> = {p2[0]})"])
fig.update_yaxes(title_text="Malignant / plasma-cell Ig CPM (log<sub>10</sub>)", row=2, col=2)
T.cats(fig, 2, 3, ["Droplet", "Plate"])
fig.update_yaxes(title_text="Ig-high fraction per sample", rangemode="tozero", row=2, col=3)
T.note(fig, 2, 3, f"<span style='color:{COL['epi']}'>●</span> malignant   <span style='color:{COL['tnk']}'>■</span> T/NK",
       x=0.98, y=1.0, xanchor="right", yanchor="bottom")
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 1, 3), ("d", 2, 1), ("e", 2, 2), ("f", 2, 3)])
T.save(fig, OUT, "fig5_cite")

# ---------------- Figure 6: SCLC libraries and cell lines ----------------
fig = T.new(1, 3, T.FULL_MM, 72, margin=(14, 3, 7, 16), horizontal_spacing=0.1, column_widths=[0.26, 0.40, 0.34])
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
    T.label(fig, 1, 1, 1.06, st.mean(v), f"Patient {pt_[1]}", color=T.text_col(PC[pt_]), xanchor="left")
T.hband(fig, 1, 1)
fig.update_xaxes(tickvals=[0, 1], ticktext=["4 plasma<br>markers", "without<br><i>DERL3</i>"], range=[-0.2, 1.55], row=1, col=1)
fig.update_yaxes(title_text="<i>L</i>, tumour vs plasma cells", row=1, col=1)
cell = [r for r in rows("rna_lines.tsv") if num(r["ig_rna_tpm"]) is not None]
lt = lambda v: math.log10(v + 0.01)
GRP = [("Myeloma", "Myeloma", COL["plasma"]), ("BLymphoma", "B<br>lymphoma", COL["B"]), ("Carcinoma", "Carcinoma", COL["epi"]), ("Other", "Other<br>lineages", "#00CC96")]
labs = []
for j, (g, lab, c) in enumerate(GRP):
    v = [lt(num(r["ig_rna_tpm"])) for r in cell if r["group"] == g]
    T.box(fig, 1, 2, j, v, c, width=0.6, size=1.6, alpha=0.35)
    labs.append(f"{lab}<br>({len(v):,})")
    if g == "Myeloma":
        mm_med = st.median([num(r["ig_rna_tpm"]) for r in cell if r["group"] == g])
T.hline(fig, 1, 2, lt(0.01 * mm_med))
T.note(fig, 1, 2, "dashed line: 1% of myeloma median", x=0.99, y=0.99, xanchor="right", color=T.INK)
T.cats(fig, 1, 2, labs)
fig.update_yaxes(title_text="Ig constant RNA, log<sub>10</sub>(TPM + 0.01)", range=[-2.4, 6.5], row=1, col=2)
g = [r for r in rows("rna_protein_genes.tsv") if r["set"] == "CCLE_TMT"]
ig = next(r for r in g if r["gene"].startswith("Ig constant"))
sd0, rho_ig = float(ig["rna_sd"]), float(ig["rho"])
ref = [float(r["rho"]) for r in g if not r["gene"].startswith("Ig") and num(r["rho"]) is not None and 0.75 * sd0 <= float(r["rna_sd"]) <= 1.33 * sd0]
n_ref = re.search(r"CCLE_TMT: RNA-SD-matched genes n (\d+)", text("rna_protein_reference.txt")).group(1)
pct = 100 * sum(x < rho_ig for x in ref) / len(ref)
fig.add_trace(go.Histogram(x=ref, xbins=dict(start=-0.4, end=1.0, size=0.05), marker=dict(color=T.rgba(COL["epi"], 0.45), line=dict(color="white", width=T.pt(0.5))),
                           showlegend=False), 1, 3)
fig.add_vline(x=rho_ig, line=dict(color=COL["tnk"], width=T.pt(1.2)), opacity=1, row=1, col=3)
fig.add_annotation(x=rho_ig, y=1, xref="x3", yref="y3 domain", xanchor="left", yanchor="top", xshift=3, showarrow=False, align="left",
                   text=f"<span style='color:{T.text_col(COL['tnk'])}'>Ig constant</span><br><i>ρ</i> = {T.m(rho_ig)}<br>percentile {pct:.0f}", font=dict(size=T.SIZE_TICK))
T.note(fig, 1, 3, f"genes with matched<br>RNA variation<br>(<i>n</i> = {int(n_ref):,})", x=0.33, y=0.62, color=T.INK)
fig.update_xaxes(title_text="Spearman <i>ρ</i>, protein vs RNA", range=[-0.4, 1.0], row=1, col=3)
fig.update_yaxes(title_text="Genes", row=1, col=3)
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 1, 3)])
T.save(fig, OUT, "fig6_lines")

# ---------------- Figure 7: xenografts and Ig locus chromatin ----------------
xr = [r for r in rows("xeno_samples.tsv") if r["eligible"] == "true"]
xsum = text("pdx_summary.txt")
fig = T.new(2, 3, T.FULL_MM, 160, margin=(14, 3, 12, 9), horizontal_spacing=0.11, vertical_spacing=0.27)
lx = lambda v: math.log10(v + 0.01)
HOST = [("Nude", lambda r: r["host"] == "nude"), ("NSG or<br>NOD/SCID", lambda r: r["host"] != "nude")]
for i, (lab, f) in enumerate(HOST):
    sub = [r for r in xr if f(r)]
    for j, (k, c, sym) in enumerate([("human_Ig_CPM", COL["human"], "circle"), ("mouse_Ig_CPM", COL["mouse"], "square")]):
        T.box(fig, 1, 1, i + (j - 0.5) * 0.4, [lx(float(r[k])) for r in sub], c, width=0.34, size=3, symbol=sym)
hcc = [lx(float(r["human_Ig_CPM"])) for r in xr if r["series"] == "GSE222791" and float(r["human_Ig_CPM"]) > 10]
if hcc:
    hx = [i for i, (_, f) in enumerate(HOST) if any(f(r) for r in xr if r["series"] == "GSE222791")][0]
    T.label(fig, 1, 1, hx - 0.2, max(hcc), "HCC graft<br>plasma cells", color=T.INK, xanchor="left", ax=40, ay=-4)
pmed = float(re.search(r"median epithelial Ig CPM ([\d.]+)", txt).group(1))
T.hline(fig, 1, 1, math.log10(pmed))
T.label(fig, 1, 1, 1.55, math.log10(pmed), "patient epithelial median", color=T.INK, xanchor="right", yanchor="bottom", yshift=1)
T.cats(fig, 1, 1, [lab for lab, _ in HOST])
fig.update_yaxes(title_text="log<sub>10</sub>(Ig CPM + 0.01), human tumour cells", range=[-2.2, 3.2], row=1, col=1)
T.note(fig, 1, 1, f"<span style='color:{COL['human']}'>●</span> human Ig   <span style='color:{COL['mouse']}'>■</span> mouse Ig", x=0.5, y=1.0,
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
# exploratory bars carry a hatch as well as a different colour; counts written vertically above each bar
for j, (idx, nm, c, pat) in enumerate([(1, "<i>IGK</i> and <i>IGH</i> (pre-specified)", COL["plasma"], ""),
                                       (2, "<i>IGH</i> J-Cμ (exploratory)", COL["B"], "/")]):
    xs = [i + (j - 0.5) * 0.38 for i in range(3)]
    ys = [100 * chrom[k][idx] / chrom[k][0] for k, _ in CH]
    fig.add_trace(go.Bar(x=xs, y=ys, width=0.36, marker=dict(color=c, line_width=0, pattern=dict(shape=pat, fgcolor="white", size=5, solidity=0.3)),
                         name=nm, showlegend=True, legend="legend2",
                         text=[f"{chrom[k][idx]}/{chrom[k][0]}" for k, _ in CH], textposition="outside", textangle=-90,
                         textfont=dict(size=T.SIZE_TICK, color=T.INK), cliponaxis=False), 1, 3)
T.cats(fig, 1, 3, [lab for _, lab in CH])
fig.update_yaxes(title_text="Cell lines with accessible elements (%)", range=[0, 135], tickvals=[0, 50, 100], row=1, col=3)
T.legend_in(fig, 1, 3, x=1.0, y=1.0, xanchor="right", yanchor="bottom", which="legend2")
ag = [r for r in rows("atac_groups.tsv") if r["sample"].startswith("CRC")]
crc = sorted({r["sample"] for r in ag}, key=lambda s: int(s.split("-")[1]))
GR = [("epithelial", "Tumour epithelial", COL["epi"], "circle", "●"), ("T_NK", "T and NK", COL["tnk"], "square", "■"),
      ("B_lineage", "B lineage", COL["plasma"], "triangle-up", "▲")]
# panel order follows the text: IGH (d), IGL (e), IGK (f)
for col, el, lab in [(1, "IGH-JCmu", "<i>IGH</i> J-Cμ"), (2, "IGL-JC", "<i>IGL</i> J-C"), (3, "IGK-JC", "<i>IGK</i> J-C")]:
    for j, (gname, nm, c, sym, _) in enumerate(GR):
        sub = {r["sample"]: float(r["E"]) for r in ag if r["element"] == el and r["group"] == gname}
        fig.add_trace(go.Scatter(x=[i + (j - 1) * 0.22 for i in range(len(crc))], y=[sub[s] for s in crc], mode="markers",
                                 marker=dict(size=6, color=c, symbol=sym, line=dict(color="white", width=0.5)), showlegend=False), 2, col)
    T.hline(fig, 2, col, 1, dash="dot")
    T.title(fig, 2, col, lab)
    fig.update_xaxes(tickvals=list(range(len(crc))), ticktext=[f"CRC-{s.split('-')[1]}" for s in crc], range=[-0.5, len(crc) - 0.5], row=2, col=col)
    fig.update_yaxes(type="log", tickvals=[0.3, 1, 3, 10, 30], ticktext=["0.3", "1", "3", "10", "30"], range=[math.log10(0.25), math.log10(70)], row=2, col=col)
fig.update_yaxes(title_text="Fragments / random windows", row=2, col=1)
T.note(fig, 2, 3, "   ".join(f"<span style='color:{c}'>{g}</span> {nm}" for _, nm, c, _, g in GR), x=1.0, y=1.17, xanchor="right", yanchor="bottom")
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 1, 3), ("d", 2, 1), ("e", 2, 2), ("f", 2, 3)])
T.save(fig, OUT, "fig7_xeno_atac")

# ---------------- Figure S1: ProCan reference ----------------
g = [r for r in rows("rna_protein_genes.tsv") if r["set"] == "ProCan"]
ig = next(r for r in g if r["gene"].startswith("Ig constant"))
sd0, rho_ig = float(ig["rna_sd"]), float(ig["rho"])
ref = [float(r["rho"]) for r in g if not r["gene"].startswith("Ig") and num(r["rho"]) is not None and 0.75 * sd0 <= float(r["rna_sd"]) <= 1.33 * sd0]
allg = [float(r["rho"]) for r in g if not r["gene"].startswith("Ig") and num(r["rho"]) is not None]
fig = T.new(1, 2, T.FULL_MM, 66, margin=(14, 3, 9, 12), horizontal_spacing=0.13)
for c, (v, nm) in enumerate([(allg, "All genes"), (ref, "Genes with matched RNA variation")], start=1):
    fig.add_trace(go.Histogram(x=v, xbins=dict(start=-0.6, end=1.0, size=0.04), marker=dict(color=T.rgba(COL["epi"], 0.3 if c == 1 else 0.6),
                               line=dict(color="white", width=T.pt(0.4))), showlegend=False), 1, c)
    fig.add_vline(x=rho_ig, line=dict(color=COL["tnk"], width=T.pt(1.2)), opacity=1, row=1, col=c)
    T.title(fig, 1, c, f"{nm} (<i>n</i> = {len(v):,})")
    fig.update_xaxes(title_text="Spearman <i>ρ</i>, protein vs RNA", row=1, col=c)
fig.add_annotation(x=rho_ig, y=1, xref="x", yref="y domain", xanchor="right", yanchor="top", xshift=-3, showarrow=False, align="right",
                   text=f"<span style='color:{T.text_col(COL['tnk'])}'>Ig constant</span><br><i>ρ</i> = {T.m(rho_ig)}", font=dict(size=T.SIZE_TICK))
fig.update_yaxes(title_text="Genes", row=1, col=1)
T.letters(fig, [("a", 1, 1), ("b", 1, 2)], dy_mm=4.5)
T.save(fig, OUT, "figS1_procan")

# ---------------- Figure 8: every test against the two predictions ----------------
ws = text("widened_summary.txt")
cls_L = {m.group(1): float(m.group(2)) for m in re.finditer(r"^(\w+)\tn \d+\tmedian_L ([-\d.]+)", ws, re.M)}
cls_b = {m.group(1): [float(m.group(i)) for i in (2, 3, 4)] for m in re.finditer(r"^(\w+)\t.*slope ([-\d.]+) \[([-\d.]+), ([-\d.]+)\]", ws, re.M)}
pall = re.search(r"^ALL\tn \d+\town_match \d+ \(([\d.]+)%\)\tchance ([\d.]+)%\tP \S+\tmedian_L ([-\d.]+)", text("primary_summary.txt"), re.M).groups()
own_pct, chance_pct, epi_L = (float(x) for x in pall)
nuc = {m.group(1): float(m.group(2)) for m in re.finditer(r"^N1 (\w+)\tnucleus.*?contrast ([-\d.]+)\t", txt, re.M)}
shrink = float(re.search(r"^M1 LN_metastasis vs primary: .*\(shrink (\d+)%\)", text("meta_summary.txt"), re.M).group(1))
c1 = re.search(r"^C1 lanes (\d+)\town-match \d+ \((\d+)%\)\tmedian log2 ratio ([-\d.]+)", text("cite_summary.txt"), re.M).groups()
sclc_L = [float(x) for x in re.findall(r"^patient P\d\t.*L_tumour ([-\d.]+)", text("sclc_summary.txt"), re.M)]
r1 = re.search(r"myeloma n \d+ median ([\d.]+);.*carcinoma n \d+ median ([\d.]+)", text("cellline_summary.txt")).groups()
ig_pct = float(re.search(r"^CCLE_TMT: RNA-SD-matched genes .*Ig percentile ([\d.]+)", text("rna_protein_reference.txt"), re.M).group(1))
h_med = float(re.search(r"median human Ig CPM in human tumour cells, all eligible ([\d.]+)", xsum).group(1))
asum = text("atac_summary.txt")
blocks = re.split(r"^== ", asum, flags=re.M)
atac_lr = {b.split()[0]: [float(x) for x in re.findall(r"^CRC\S+: .*log2 epi/T ([-\d.]+)", b, re.M)] for b in blocks[1:]}
INF = 1e9
p2diff = float(re.search(r"^P2 LuCA: .*difference ([-\d.]+);", text("plate_summary.txt"), re.M).group(1))
# (group, label, observed values, ambient interval, intrinsic interval or None, axis range, log axis, value text)
SC = [
    ("Droplet atlases", "<i>L</i>, epithelial cells", [epi_L], (-1, 1), (2, INF), (-3, 4), False, T.m(epi_L)),
    ("", "<i>L</i>, five non-B classes", list(cls_L.values()), (-1, 1), (2, INF), (-3, 4), False, f"{T.m(min(cls_L.values()))} to {T.m(max(cls_L.values()))}"),
    ("", "Load slope, five classes", [v[0] for v in cls_b.values()], (0.5, 1.5), None, (0, 1.6), False,
     f"{min(v[0] for v in cls_b.values()):.2f} to {max(v[0] for v in cls_b.values()):.2f}"),
    ("", "Repertoire own-match (%)", [own_pct], (70, 100), (0, 2 * chance_pct), (0, 100), False, f"{own_pct:.1f}"),
    ("", "Nucleus minus cell, log<sub>2</sub>", list(nuc.values()), (1, INF), None, (-1, 3), False, f"{min(nuc.values()):.2f} to {max(nuc.values()):.2f}"),
    ("LuCA", "Ig-high fraction vs load, <i>ρ</i>", [float(lsum[1])], (0.5, 1), None, (-0.2, 1), False, f"{float(lsum[1]):.2f}"),
    ("", "Malignant vs T/NK Ig-high, log<sub>2</sub>", [float(lsum[3])], (-1, 1), None, (-3, 3), False, T.m(float(lsum[3]))),
    ("", "Lymph node effect explained (%)", [shrink], (50, 100), None, (0, 100), False, f"{shrink:.0f}"),
    ("Pooled runs, plate libraries, SCLC", "Blood vs tumour T/NK Ig, log<sub>2</sub>", [float(c1[2])], (-1, 1), None, (-3, 3), False, T.m(float(c1[2]))),
    ("", "Blood T/NK repertoire own-match (%)", [float(c1[1])], (80, 100), None, (0, 100), False, f"{c1[1]}"),
    ("", "Plate minus droplet, matched pairs, log<sub>10</sub>", [num(r["D"]) for r in tp], (-INF, -1), (-0.3, 0.3), (-5, 1), False,
     f"{T.m(min(num(r['D']) for r in tp))} to {T.m(max(num(r['D']) for r in tp))}"),
    ("", "Plate minus droplet, LuCA, log<sub>10</sub>", [p2diff], (-INF, -1), (-0.3, 0.3), (-5, 1), False, T.m(p2diff)),
    ("", "<i>L</i>, SCLC tumour cells", sclc_L, (-1, 1), (2, INF), (-3, 4), False, f"{T.m(min(sclc_L))} to {T.m(max(sclc_L))}"),
    ("Without plasma-cell RNA", "Carcinoma line Ig RNA (% of myeloma)", [100 * float(r1[1]) / float(r1[0])], (0, 1), None, (-3, 2.3), True,
     f"{100 * float(r1[1]) / float(r1[0]):.3f}"),
    ("", "Ig RNA-protein <i>ρ</i>, percentile", [ig_pct], (0, 5), None, (0, 100), False, f"{ig_pct:.0f}"),
    ("", "Xenograft human Ig CPM", [h_med], (0, 29), (147, INF), (-2, 3.3), True, f"{h_med:.2f}"),
    ("", "<i>IGH</i> J-Cμ, epithelial vs T/NK, log<sub>2</sub>", atac_lr["IGH-JCmu"], (-INF, 0.5), (1, INF), (-4, 4), False,
     f"{T.m(min(atac_lr['IGH-JCmu']))} to {T.m(max(atac_lr['IGH-JCmu']))}"),
    ("", "<i>IGK</i> J-C, epithelial vs T/NK, log<sub>2</sub>", atac_lr["IGK-JC"], (-INF, 0.5), (1, INF), (-4, 4), False,
     f"{T.m(min(atac_lr['IGK-JC']))} to {T.m(max(atac_lr['IGK-JC']))}"),
]
nr = len(SC)
fig = T.new(nr, 1, T.FULL_MM, 11 * nr + 24, margin=(64, 24, 15, 6), vertical_spacing=0.03)
AMB, INT = T.rgba(COL["epi"], 0.3), T.rgba(COL["tnk"], 0.3)
for i, (grp, lab, vals, amb, intr, rng, lg, vt) in enumerate(SC, start=1):
    tf = (lambda v: math.log10(v)) if lg else (lambda v: v)
    lo, hi = rng
    for band, colr in ((amb, AMB), (intr, INT)):
        if band:
            x0 = lo if band[0] <= -INF / 2 or (lg and band[0] <= 0) else max(lo, tf(band[0]))
            x1 = hi if band[1] >= INF / 2 else min(hi, tf(band[1]))
            fig.add_shape(type="rect", x0=x0, x1=x1, y0=0, y1=1, xref="x" if i == 1 else f"x{i}", yref=("y" if i == 1 else f"y{i}") + " domain",
                          fillcolor=colr, line_width=0, layer="below")
    fig.add_trace(go.Scatter(x=[tf(v) for v in vals], y=[0.5] * len(vals), mode="markers",
                             marker=dict(size=6, color=T.INK, line=dict(color="white", width=0.6)), showlegend=False), i, 1)
    ticks = dict(tickvals=[-3, -2, -1, 0, 1, 2], ticktext=["0.001", "0.01", "0.1", "1", "10", "100"]) if lg else {}
    fig.update_xaxes(range=[lo, hi], showline=True, ticklen=2, tickfont=dict(size=T.SIZE_TICK), **ticks, row=i, col=1)
    fig.update_yaxes(range=[0, 1], visible=False, row=i, col=1)
    xd, yd = T.domain(fig, i, 1)
    fig.add_annotation(text=lab, xref="paper", yref="paper", x=xd[0] - 0.01, y=(yd[0] + yd[1]) / 2, xanchor="right", yanchor="middle",
                       showarrow=False, font=dict(size=T.SIZE_TICK))
    fig.add_annotation(text=vt, xref="paper", yref="paper", x=xd[1] + 0.01, y=(yd[0] + yd[1]) / 2, xanchor="left", yanchor="middle",
                       showarrow=False, font=dict(size=T.SIZE_TICK))
    if grp:
        W = fig.layout.width - fig.layout.margin.l - fig.layout.margin.r
        fig.add_annotation(text=f"<b>{grp}</b>", xref="paper", yref="paper", x=-T.mm(62) / W, y=yd[1], xanchor="left", yanchor="bottom",
                           yshift=1, showarrow=False, font=dict(size=T.SIZE_TICK))
fig.add_annotation(text=f"<span style='color:{T.rgba(COL['epi'], 0.6)}'>■</span> range predicted by ambient plasma-cell RNA   "
                        f"<span style='color:{T.rgba(COL['tnk'], 0.6)}'>■</span> range predicted by intrinsic Ig   ● observed",
                   xref="paper", yref="paper", x=0.5, y=1, yshift=T.mm(6), xanchor="center", yanchor="bottom", showarrow=False, font=dict(size=T.SIZE_TICK))
T.save(fig, OUT, "fig8_scorecard")

# ---------------- Figure S2: Ig observed against Ig expected from plasma-marker transcripts ----------------
fig = T.new(1, 5, T.FULL_MM, 62, margin=(14, 3, 11, 15), horizontal_spacing=0.035, shared_yaxes=True)
for i, (k, lab) in enumerate(CLS, start=1):
    sub = [r for r in w if r["class"] == k and num(r["L"]) is not None]
    obs = [float(r["ig_umi"]) + 0.5 for r in sub]
    exp_ = [o / 2 ** float(r["L"]) for o, r in zip(obs, sub)]
    fig.add_trace(go.Scatter(x=[math.log10(v) for v in exp_], y=[math.log10(v) for v in obs], mode="markers",
                             marker=dict(size=2.2, color=T.rgba(CLASS_COL[k], 0.35), line_width=0), showlegend=False), 1, i)
    for d, dash in ((0, "solid"), (1, "dot"), (-1, "dot"), (2, "dash")):
        fig.add_trace(go.Scatter(x=[-0.5, 6.5], y=[-0.5 + d * math.log10(2), 6.5 + d * math.log10(2)], mode="lines",
                                 line=dict(color=COL["tnk"] if d == 2 else T.INK, width=T.LINE, dash=dash), showlegend=False), 1, i)
    T.title(fig, 1, i, f"{lab}<br>(<i>n</i> = {len(sub):,})")
    fig.update_xaxes(range=[-0.5, 6.2], tickvals=[0, 2, 4, 6], ticktext=["1", "10<sup>2</sup>", "10<sup>4</sup>", "10<sup>6</sup>"], row=1, col=i)
    fig.update_yaxes(range=[-0.5, 6.2], tickvals=[0, 2, 4, 6], ticktext=["1", "10<sup>2</sup>", "10<sup>4</sup>", "10<sup>6</sup>"], row=1, col=i)
fig.update_yaxes(title_text="Ig UMIs observed", row=1, col=1)
fig.add_annotation(text="Ig UMIs expected from plasma-marker UMIs at the plasma-cell ratio of the sample", xref="paper", yref="paper", x=0.5, y=0,
                   yshift=-T.mm(9), xanchor="center", yanchor="top", showarrow=False, font=dict(size=T.SIZE_TITLE))
T.note(fig, 1, 1, f"— <i>L</i> = 0<br>··· <i>L</i> = ±1<br><span style='color:{COL['tnk']}'>- -</span> <i>L</i> = 2", x=0.04, y=0.98, xanchor="left", yanchor="top")
T.save(fig, OUT, "figS2_dilution")

# ---------------- Figure S3: accessibility tracks over the Ig J-C elements ----------------
tr = rows("atac_tracks.tsv")
gn = rows("atac_track_genes.tsv")
tot = {}
for r in ag:
    if r["element"] == "IGH-JCmu":
        tot[r["group"]] = tot.get(r["group"], 0) + float(r["fragments"])
EL = [("IGH-JCmu", "<i>IGH</i>"), ("IGK-JC", "<i>IGK</i>"), ("IGL-JC", "<i>IGL</i>")]
GT = [("B_lineage", "B lineage", COL["plasma"]), ("T_NK", "T and NK", COL["tnk"]), ("epithelial", "Tumour<br>epithelial", COL["epi"])]
fig = T.new(4, 3, T.FULL_MM, 120, margin=(26, 3, 12, 14), horizontal_spacing=0.07, vertical_spacing=0.035, row_heights=[0.27, 0.27, 0.27, 0.19])
el_win = {m.group(1): (int(m.group(3)), int(m.group(4))) for m in re.finditer(r"^element (\S+) (chr\w+):(\d+)-(\d+)", asum, re.M)}
for c, (el, ename) in enumerate(EL, start=1):
    cov = {}
    for r in tr:
        if r["element"] == el and r["sample"].startswith("CRC"):
            k = (r["group"], int(r["bin_start"]))
            cov[k] = cov.get(k, 0) + float(r["fragments"])
    starts = sorted({b for _, b in cov})
    ymax = 0
    for j, (g, glab, colr) in enumerate(GT, start=1):
        y = [1e6 * cov[(g, b)] / tot[g] for b in starts]
        ymax = max(ymax, max(y))
        fig.add_trace(go.Scatter(x=[b / 1e6 for b in starts], y=y, mode="lines", line=dict(color=colr, width=T.pt(0.6), shape="hvh"),
                                 fill="tozeroy", fillcolor=T.rgba(colr, 0.45), showlegend=False), j, c)
        if c == 1:
            fig.update_yaxes(title_text=glab, title_font=dict(size=T.SIZE_TICK), row=j, col=c)
    for j in range(1, 4):
        fig.update_yaxes(range=[0, ymax * 1.08], nticks=3, row=j, col=c)
        fig.update_xaxes(showticklabels=False, row=j, col=c)
        fig.add_vrect(x0=el_win[el][0] / 1e6, x1=el_win[el][1] / 1e6, fillcolor=COL["band"], opacity=1, line_width=0, layer="below", row=j, col=c)
    gs = [r for r in gn if r["element"] == el and (r["gene"].startswith("IG") or r["gene"] == "JCHAIN")]
    for k, r in enumerate(gs):
        a, b = int(r["start"]) / 1e6, int(r["end"]) / 1e6
        fig.add_shape(type="rect", x0=a, x1=b, y0=0.35, y1=0.65, xref=f"x{9 + c}", yref=f"y{9 + c}", fillcolor=T.INK, line_width=0)
    for r in [r for r in gs if r["gene"] in ("IGHM", "IGHD", "IGKC", "IGLC1", "IGLC7")]:
        fig.add_annotation(x=(int(r["start"]) + int(r["end"])) / 2e6, y=0.7, xref=f"x{9 + c}", yref=f"y{9 + c}", text=f"<i>{r['gene']}</i>",
                           showarrow=False, yanchor="bottom", font=dict(size=T.SIZE_TICK))
    fig.update_yaxes(range=[0, 1.6], visible=False, row=4, col=c)
    lo_, hi_ = min(starts) / 1e6, max(starts) / 1e6
    fig.update_xaxes(range=[lo_, hi_], nticks=4, tickformat=".2f", title_text=f"{ename} region, chr{asum.split(el)[1].split()[0].split(':')[0][3:]} (Mb)",
                     row=4, col=c)
    T.title(fig, 1, c, f"{ename} J-C{'μ' if el == 'IGH-JCmu' else ''} element")
fig.add_annotation(text="Fragments per million fragments of the group,<br>four colorectal cancers", xref="paper", yref="paper", x=0, y=0.5,
                   xshift=-T.mm(21), textangle=-90, showarrow=False, font=dict(size=T.SIZE_TITLE))
T.letters(fig, [("a", 1, 1), ("b", 1, 2), ("c", 1, 3)], dx_mm=8, dy_mm=5)
T.save(fig, OUT, "figS3_tracks")

print("figures written")
