"""Figures 2-7 and Figure S1 from the result tables collected by workflow/10_figures.sh (plotly, Arial).
Figure 1 is the schematic fig1_design.svg in this directory. FIGDATA: input directory, FIGOUT: output directory."""
import csv, math, os, re, statistics as st, subprocess
import plotly.graph_objects as go
from plotly.subplots import make_subplots

D = os.environ.get("FIGDATA", "data") + "/"
OUT = os.environ.get("FIGOUT", "figures")
C = ["#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A", "#19D3F3", "#FF6692", "#B6E880"]
FONT = dict(family="Arial", size=12, color="black")


def rows(f):
    return list(csv.DictReader(open(D + f), delimiter="\t"))


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def style(fig, w, h, letters):
    fig.update_layout(template="plotly_white", font=FONT, width=w, height=h, margin=dict(l=60, r=20, t=40, b=55), showlegend=True,
                      legend=dict(font=dict(size=10)))
    doms = sorted({tuple(fig.layout[k].domain) for k in fig.layout if k.startswith("xaxis")})
    for ann in fig.layout.annotations:
        if ann.text in letters:
            left = max(d[0] for d in doms if d[0] <= ann.x)
            ann.update(text=f"<b>{ann.text}</b>", font=dict(family="Arial", size=16, color="black"), x=left - 0.04, xanchor="left")
    fig.update_xaxes(showline=True, linecolor="black", ticks="outside", mirror=False, zeroline=False)
    fig.update_yaxes(showline=True, linecolor="black", ticks="outside", mirror=False, zeroline=False)


def save(fig, name):
    fig.write_image(f"{OUT}/{name}.png", scale=3)
    fig.write_image(f"{OUT}/{name}.pdf")


CLS = [("Epi", "Epithelial"), ("Tnk", "T/NK"), ("Fib", "Fibroblast"), ("Endo", "Endothelial"), ("Mye", "Myeloid")]

# ---------------- Figure 2: atlas ----------------
w = rows("widened_sample_class.tsv")
p = rows("primary_samples.tsv")
fig = make_subplots(rows=2, cols=2, subplot_titles=["a", "b", "c", "d"], horizontal_spacing=0.12, vertical_spacing=0.18)
for i, (k, lab) in enumerate(CLS):
    v = [num(r["L"]) for r in w if r["class"] == k and num(r["L"]) is not None]
    fig.add_trace(go.Box(y=v, name=lab, marker_color=C[i], boxpoints=False, showlegend=False, width=0.5), 1, 1)
fig.add_hrect(y0=-1, y1=1, fillcolor="grey", opacity=0.12, line_width=0, row=1, col=1)
fig.update_yaxes(title_text="<i>L</i> (log<sub>2</sub>, class vs plasma cells)", range=[-8, 8], row=1, col=1)
e = [(num(r["A"]), num(r["cpm"])) for r in w if r["class"] == "Epi" and num(r["A"]) and num(r["A"]) > 0 and num(r["cpm"]) is not None]
fig.add_trace(go.Scattergl(x=[math.log10(a) for a, _ in e], y=[math.log10(c + 0.1) for _, c in e], mode="markers",
                           marker=dict(size=3, color=C[0], opacity=0.35), showlegend=False), 1, 2)
fig.update_xaxes(title_text="log<sub>10</sub> plasma-cell Ig share of sample UMIs", row=1, col=2)
fig.update_yaxes(title_text="log<sub>10</sub> epithelial Ig CPM", row=1, col=2)
sl = re.search(r"^Epi\t.*slope ([\d.]+) \[([\d.]+), ([\d.]+)\]", open(D + "widened_summary.txt").read(), re.M).groups()
fig.add_annotation(text=f"within-dataset slope {sl[0]} ({sl[1]} to {sl[2]})", xref="x2 domain", yref="y2 domain", x=0.02, y=0.98, showarrow=False, font=dict(size=10), xanchor="left")
groups = [("All", lambda r: True), ("Cancer", lambda r: r["cancer"] == "true"), ("Non-cancer", lambda r: r["cancer"] == "false")] + \
         [(t.capitalize(), (lambda t: lambda r: r["tissue"] == t)(t)) for t in ["lung", "breast", "intestine", "kidney", "liver"]]
own, ch, names = [], [], []
for g, f in groups:
    s = [r for r in p if f(r) and int(r["n_compared"]) > 1]
    names.append(f"{g} ({len(s)})")
    own.append(100 * sum(r["rank_own"] == "1" for r in s) / len(s))
    ch.append(100 * sum(1 / int(r["n_compared"]) for r in s) / len(s))
fig.add_trace(go.Bar(x=names, y=own, name="own sample ranks first", marker_color=C[0]), 2, 1)
fig.add_trace(go.Bar(x=names, y=ch, name="expected by chance", marker_color="lightgrey"), 2, 1)
fig.update_yaxes(title_text="Samples (%)", row=2, col=1)
fig.update_xaxes(tickangle=-35, row=2, col=1)
for i, (k, lab) in enumerate(CLS):
    with_pc = [math.log10(num(r["cpm"]) + 0.1) for r in w if r["class"] == k]
    fig.add_trace(go.Box(y=with_pc, x=[lab] * len(with_pc), name="samples with >= 20 plasma cells", marker_color=C[0], boxpoints=False, width=0.4,
                         showlegend=(i == 0), legendgroup="pc"), 2, 2)
fig.update_layout(boxmode="group")
free = {"Epi": 0.3, "Tnk": 3.4, "Fib": 0.6, "Endo": 0.2, "Mye": 1.0}
fig.add_trace(go.Scatter(x=[lab for _, lab in CLS], y=[math.log10(free[k] + 0.1) for k, _ in CLS], mode="markers", name="plasma-free samples (median)",
                         marker=dict(symbol="diamond", size=10, color=C[1])), 2, 2)
fig.update_yaxes(title_text="log<sub>10</sub> Ig CPM", row=2, col=2)
style(fig, 1000, 760, "abcd")
fig.update_layout(legend=dict(orientation="h", y=-0.2, x=0))
save(fig, "fig2_atlas")

# ---------------- Figure 3: positive control and suspension type ----------------
txt = open(D + "amendment5_atlas.txt").read()
p1 = re.findall(r"P1 (\w+)\tm ([\d.]+)\tCPM added \d+\tmedian_L ([-\d.]+)\tfrac L>1 [\d.]+\town_match ([\d.]+)% \(chance ([\d.]+)%\)\tslope ([-\d.]+) \[([-\d.]+), ([-\d.]+)\]", txt)
fig = make_subplots(rows=2, cols=2, subplot_titles=["a", "b", "c", "d"], horizontal_spacing=0.12, vertical_spacing=0.2)
for j, prof in enumerate(["monoclonal", "foreign"]):
    s = [x for x in p1 if x[0] == prof]
    m = [float(x[1]) for x in s]
    xs = [0.1 if v == 0 else v for v in m]
    lab = "monoclonal profile" if prof == "monoclonal" else "foreign polyclonal profile"
    fig.add_trace(go.Scatter(x=xs, y=[float(x[2]) for x in s], mode="lines+markers", name=lab, marker_color=C[j], legendgroup=prof), 1, 1)
    fig.add_trace(go.Scatter(x=xs, y=[float(x[5]) for x in s], mode="lines+markers", showlegend=False, marker_color=C[j],
                             error_y=dict(type="data", symmetric=False, array=[float(x[7]) - float(x[5]) for x in s], arrayminus=[float(x[5]) - float(x[6]) for x in s])), 1, 2)
    fig.add_trace(go.Scatter(x=xs, y=[float(x[3]) for x in s], mode="lines+markers", showlegend=False, marker_color=C[j]), 2, 1)
fig.add_trace(go.Scatter(x=[0.1, 30], y=[5.8, 5.8], mode="lines", line=dict(dash="dot", color="grey"), name="chance (own-match)"), 2, 1)
fig.add_hline(y=2, line_dash="dash", line_color="grey", row=1, col=1)
fig.add_hline(y=0.5, line_dash="dash", line_color="grey", row=1, col=2)
for rr, cc in ((1, 1), (1, 2), (2, 1)):
    fig.update_xaxes(type="log", title_text="added intrinsic Ig (multiple of median CPM)", tickvals=[0.1, 0.3, 1, 3, 10, 30], ticktext=["0", "0.3", "1", "3", "10", "30"], row=rr, col=cc)
fig.update_yaxes(title_text="median <i>L</i>", row=1, col=1)
fig.update_yaxes(title_text="load slope", row=1, col=2)
fig.update_yaxes(title_text="own-match (%)", row=2, col=1)
n1 = rows("n1_sample_class.tsv")
for j, sus in enumerate(["cell", "nucleus"]):
    for i, (k, lab) in enumerate(CLS):
        v = [num(r["D"]) for r in n1 if r["class"] == k and r["suspension"] == sus]
        fig.add_trace(go.Box(y=v, x=[lab] * len(v), name=f"{sus} suspensions", marker_color=[C[4], C[3]][j], boxpoints=False,
                             showlegend=(i == 0), legendgroup=sus, offsetgroup=sus), 2, 2)
fig.update_yaxes(title_text="log<sub>2</sub> (class Ig CPM / plasma Ig CPM)", row=2, col=2)
fig.update_xaxes(tickangle=-35, row=2, col=2)
style(fig, 1000, 820, "abcd")
fig.update_layout(boxmode="group", legend=dict(orientation="h", y=-0.2, x=0))
save(fig, "fig3_sensitivity")

# ---------------- Figure 4: LuCA ----------------
ls = [r for r in rows("luca_samples.tsv") if r["thr"] == "1000"]
db = rows("doublet_samples.tsv")
fig = make_subplots(rows=2, cols=2, subplot_titles=["a", "b", "c", "d"], horizontal_spacing=0.12, vertical_spacing=0.2)
fig.add_trace(go.Scatter(x=[math.log10(num(r["A"])) for r in ls], y=[num(r["frac_mal"]) for r in ls], mode="markers", marker=dict(color=C[0], size=6, opacity=0.7), showlegend=False), 1, 1)
fig.update_xaxes(title_text="log<sub>10</sub> plasma-cell Ig share", row=1, col=1)
fig.update_yaxes(title_text="Ig-high malignant cells (fraction)", row=1, col=1)
fig.add_annotation(text="Spearman rho 0.68", xref="x domain", yref="y domain", x=0.02, y=0.98, showarrow=False, font=dict(size=10), xanchor="left")
fig.add_trace(go.Scatter(x=[num(r["frac_tnk"]) for r in ls], y=[num(r["frac_mal"]) for r in ls], mode="markers", marker=dict(color=C[2], size=6, opacity=0.7), showlegend=False), 1, 2)
fig.add_trace(go.Scatter(x=[0, 1], y=[0, 1], mode="lines", line=dict(dash="dash", color="grey"), showlegend=False), 1, 2)
fig.update_xaxes(title_text="Ig-high T/NK cells (fraction)", range=[0, 1], row=1, col=2)
fig.update_yaxes(title_text="Ig-high malignant cells (fraction)", range=[0, 1], row=1, col=2)
for j, (k, lab) in enumerate([("D1_mal", "malignant"), ("D1_tnk", "T/NK")]):
    v = [num(r[k]) for r in db if num(r[k]) is not None]
    fig.add_trace(go.Box(y=v, name=lab, marker_color=C[j], boxpoints="all", jitter=0.4, pointpos=0, marker_size=3, showlegend=False), 2, 1)
fig.add_hline(y=0, line_dash="dash", line_color="grey", row=2, col=1)
fig.update_yaxes(title_text="log<sub>2</sub> UMIs, Ig-high / Ig-low cells", row=2, col=1)
grp = [("Primary tumour", 0.121, 0.165, 85), ("Lymph node metastasis", 0.007, 0.010, 7), ("Other metastasis", 0.045, 0.072, 7)]
fig.add_trace(go.Bar(x=[f"{g} ({n})" for g, _, _, n in grp], y=[a for _, a, _, _ in grp], name="malignant cells", marker_color=C[0]), 2, 2)
fig.add_trace(go.Bar(x=[f"{g} ({n})" for g, _, _, n in grp], y=[b for _, _, b, _ in grp], name="T/NK cells", marker_color=C[2]), 2, 2)
fig.update_yaxes(title_text="mean Ig-high fraction", row=2, col=2)
fig.update_xaxes(tickangle=-30, row=2, col=2)
style(fig, 1000, 840, "abcd")
fig.update_layout(legend=dict(orientation="h", y=-0.22, x=0.55))
save(fig, "fig4_luca")

# ---------------- Figure 5: CITE-seq pooled lanes ----------------
cl = rows("amendment6_cite_lanes.tsv")
lanes = sorted({r["lane"] for r in cl if r["sample"] == "pbmc"}, key=int)
fig = make_subplots(rows=1, cols=3, subplot_titles=["a", "b", "c"], horizontal_spacing=0.1, column_widths=[0.38, 0.32, 0.30])
for ln in lanes:
    g = {r["sample"]: num(r["ig_cpm"]) for r in cl if r["lane"] == ln and r["class"] == "tnk"}
    pat = next(r["patient"] for r in cl if r["lane"] == ln)
    fig.add_trace(go.Scatter(x=["T/NK, tumour", "T/NK, normal lung", "T/NK, blood"], y=[g.get("tumor"), g.get("normal"), g.get("pbmc")], mode="lines+markers",
                             line=dict(color=C[0] if pat == "706" else C[1], width=1), marker_size=6, showlegend=False), 1, 1)
fig.add_trace(go.Scatter(x=[None], y=[None], mode="lines", line=dict(color=C[0]), name="patient 1 lanes"), 1, 1)
fig.add_trace(go.Scatter(x=[None], y=[None], mode="lines", line=dict(color=C[1]), name="patient 2 lanes"), 1, 1)
fig.update_yaxes(type="log", title_text="Ig CPM (pooled cells per lane)", tickvals=[2000, 3000, 5000, 10000, 20000, 30000], ticktext=["2k", "3k", "5k", "10k", "20k", "30k"], row=1, col=1)
for j, s in enumerate(["tumor", "normal", "pbmc"]):
    for i, (k, lab) in enumerate([("epithelial", "epithelial"), ("tnk", "T/NK")]):
        v = [num(r["L_vs_lane_plasma"]) for r in cl if r["sample"] == s and r["class"] == k and num(r["L_vs_lane_plasma"]) is not None]
        fig.add_trace(go.Box(y=v, x=[lab] * len(v), name={"tumor": "tumour", "normal": "normal lung", "pbmc": "blood"}[s], marker_color=[C[0], C[2], C[1]][j],
                             boxpoints="all", jitter=0.4, pointpos=0, marker_size=3, showlegend=(i == 0), offsetgroup=s, legendgroup=s), 1, 2)
fig.add_hrect(y0=-1, y1=1, fillcolor="grey", opacity=0.12, line_width=0, row=1, col=2)
fig.update_yaxes(title_text="<i>L</i> vs tissue plasma cells of the lane", row=1, col=2)
share = re.findall(r"C2 tag share lane (\d+)\tCD138 [^\t]+\tCD38 plasma ([\d.]+) T/NK ([\d.]+) epithelial ([\d.]+)", open(D + "cite_summary.txt").read())
for j, lab in enumerate(["plasma cells", "T/NK", "epithelial"]):
    fig.add_trace(go.Box(y=[float(x[1 + j]) for x in share], name=lab, marker_color=[C[3], C[2], C[0]][j], boxpoints="all", jitter=0.4, pointpos=0, marker_size=4, showlegend=False), 1, 3)
fig.update_yaxes(type="log", title_text="CD38 share of antibody tags (per lane)", tickvals=[0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1], ticktext=["0.001", "0.003", "0.01", "0.03", "0.1", "0.3", "1"], row=1, col=3)
style(fig, 1250, 440, "abc")
fig.update_layout(boxmode="group", legend=dict(orientation="h", y=-0.3, x=0))
save(fig, "fig5_cite")

# ---------------- Figure 6: SCLC libraries and cell lines ----------------
fig = make_subplots(rows=1, cols=3, subplot_titles=["a", "b", "c"], horizontal_spacing=0.09)
a4 = {r["sample"]: r for r in rows("sclc_libraries.tsv")}
a5 = {r["sample"]: r for r in rows("sclc_noDERL3_libraries.tsv")}
libs = [s for s in a4 if int(a4[s]["tumour"]) >= 20 and int(a4[s]["plasma"]) >= 10]
for s in libs:
    fig.add_trace(go.Scatter(x=["four plasma markers", "without DERL3"], y=[num(a4[s]["L_tumour"]), num(a5[s]["L_tumour"])], mode="lines+markers",
                             line=dict(color={"P1": C[0], "P2": C[1], "P3": C[2]}[a4[s]["patient"]], width=1), showlegend=False), 1, 1)
for pt, c in [("P1", C[0]), ("P2", C[1]), ("P3", C[2])]:
    fig.add_trace(go.Scatter(x=[None], y=[None], mode="lines", line=dict(color=c), name=f"SCLC patient {pt[1]}"), 1, 1)
fig.add_hrect(y0=-1, y1=1, fillcolor="grey", opacity=0.12, line_width=0, row=1, col=1)
fig.update_yaxes(title_text="<i>L</i>, tumour cells vs plasma cells", row=1, col=1)
cell = [r for r in rows("rna_lines.tsv") if num(r["ig_rna_tpm"]) is not None]
for j, (g, lab) in enumerate([("Myeloma", "myeloma"), ("BLymphoma", "B lymphoma"), ("Carcinoma", "carcinoma"), ("Other", "other")]):
    v = [math.log10(num(r["ig_rna_tpm"]) + 0.01) for r in cell if r["group"] == g]
    fig.add_trace(go.Box(y=v, name=f"{lab} ({len(v)})", marker_color=C[j], boxpoints="all", jitter=0.4, pointpos=0, marker_size=2, showlegend=False), 1, 2)
fig.update_yaxes(title_text="log<sub>10</sub> (Ig constant TPM + 0.01)", row=1, col=2)
fig.update_xaxes(tickangle=-35, row=1, col=2)
g = [r for r in rows("rna_protein_genes.tsv") if r["set"] == "CCLE_TMT"]
ig = next(r for r in g if r["gene"].startswith("Ig constant"))
sd0 = float(ig["rna_sd"])
ref = [float(r["rho"]) for r in g if not r["gene"].startswith("Ig") and num(r["rho"]) is not None and 0.75 * sd0 <= float(r["rna_sd"]) <= 1.33 * sd0]
n_ref = re.search(r"CCLE_TMT: RNA-SD-matched genes n (\d+)", open(D + "rna_protein_reference.txt").read()).group(1)
fig.add_trace(go.Histogram(x=ref, nbinsx=40, marker_color="lightgrey", name=f"genes with matched RNA variation ({n_ref})"), 1, 3)
fig.add_vline(x=float(ig["rho"]), line_color=C[1], line_width=2, row=1, col=3)
fig.add_annotation(text="Ig constant", x=float(ig["rho"]), y=1, yref="y3 domain", xref="x3", showarrow=False, font=dict(color=C[1], size=11), xanchor="right")
fig.update_xaxes(title_text="Spearman rho, protein vs RNA", row=1, col=3)
fig.update_yaxes(title_text="genes", row=1, col=3)
style(fig, 1200, 470, "abc")
fig.update_layout(legend=dict(orientation="h", y=-0.35, x=0))
save(fig, "fig6_lines")

# ---------------- Figure 7: xenografts and Ig locus chromatin ----------------
xr = [r for r in rows("xeno_samples.tsv") if r["eligible"] == "true"]
fig = make_subplots(rows=2, cols=3, subplot_titles=["a", "b", "c", "d", "e", "f"], horizontal_spacing=0.1, vertical_spacing=0.22)
lg = lambda v: math.log10(v + 0.01)
for i, (lab, f) in enumerate([("nude host", lambda r: r["host"] == "nude"), ("NSG or NOD/SCID host", lambda r: r["host"] != "nude")]):
    sub = [r for r in xr if f(r)]
    for j, (k, nm) in enumerate([("human_Ig_CPM", "human Ig"), ("mouse_Ig_CPM", "mouse Ig")]):
        fig.add_trace(go.Box(y=[lg(float(r[k])) for r in sub], x=[lab] * len(sub), name=nm, marker_color=C[j], boxpoints="all", jitter=0.4,
                             pointpos=0, marker=dict(size=4), line_width=1, fillcolor="rgba(0,0,0,0)", showlegend=(i == 0), legendgroup=nm, offsetgroup=str(j)), 1, 1)
fig.update_layout(boxmode="group")
pmed = float(re.search(r"median epithelial Ig CPM ([\d.]+)", open(D + "amendment5_atlas.txt").read()).group(1))
fig.add_hline(y=math.log10(pmed), line_dash="dash", line_color="grey", row=1, col=1)
fig.add_annotation(text="patient epithelial median", x=0.5, xref="x domain", y=math.log10(pmed), yref="y", showarrow=False, yshift=9, font=dict(size=10, color="grey"))
fig.update_yaxes(title_text="log<sub>10</sub> (Ig CPM + 0.01), human tumour cells", range=[-2.2, 3], row=1, col=1)
nude = [r for r in xr if r["host"] == "nude" and int(r["mouse_cells"]) > 0]
fig.add_trace(go.Scatter(x=[100 * int(r["mouse_plasma"]) / int(r["mouse_cells"]) for r in nude], y=[lg(float(r["mouse_Ig_CPM"])) for r in nude], mode="markers",
                         marker=dict(size=7, color=C[1]), showlegend=False), 1, 2)
def _rk(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
            j += 1
        for k in range(i, j + 1):
            r[o[k]] = (i + j) / 2
        i = j + 1
    return r
_a = _rk([int(r["mouse_plasma"]) / int(r["mouse_cells"]) for r in nude]); _b = _rk([float(r["mouse_Ig_CPM"]) for r in nude])
rho_x = st.correlation(_a, _b)
fig.add_annotation(text=f"Spearman rho {rho_x:.2f}, {len(nude)} samples", xref="x2 domain", yref="y2 domain", x=0.03, y=0.97, showarrow=False, font=dict(size=10), xanchor="left")
fig.update_xaxes(title_text="mouse plasma cells (% of mouse cells)", row=1, col=2)
fig.update_yaxes(title_text="log<sub>10</sub> (mouse Ig CPM + 0.01)", row=1, col=2)
chrom = {}
for l in open(D + "chromatin_summary.txt"):
    m = re.match(r"exploratory (\S+)\tlines (\d+)\tIGH-JCmu active (\d+)", l)
    if m:
        chrom.setdefault(m.group(1), [int(m.group(2)), 0, 0])[2] = int(m.group(3))
for l in open(D + "chromatin_summary.txt"):
    m = re.match(r"(B_positive_control|carcinoma|other)\tlines (\d+)\tactive Ig loci (\d+)", l)
    if m:
        chrom[m.group(1)][1] = int(m.group(3))
chrom = {{"B_positive_control": "B cell lines", "carcinoma": "carcinoma lines", "other": "other lines"}[k]: v for k, v in chrom.items()}
x = list(chrom)
fig.add_trace(go.Bar(x=x, y=[100 * v[1] / v[0] for v in chrom.values()], name="kappa and heavy J-C (pre-specified)", marker_color=C[5]), 1, 3)
fig.add_trace(go.Bar(x=x, y=[100 * v[2] / v[0] for v in chrom.values()], name="heavy J-C&mu; (exploratory)", marker_color=C[4]), 1, 3)
fig.update_yaxes(title_text="cell lines with accessible elements (%)", row=1, col=3)
fig.update_xaxes(tickangle=-30, row=1, col=3)
ag = [r for r in rows("atac_groups.tsv") if r["sample"].startswith("CRC")]
GR = [("epithelial", "tumour epithelial"), ("B_lineage", "B and plasma"), ("T_NK", "T and NK")]
for col, el, lab in [(1, "IGH-JCmu", "IGH J-C&mu;"), (2, "IGK-JC", "IGK J-C"), (3, "IGL-JC", "IGL J-C")]:
    for j, (g, nm) in enumerate(GR):
        sub = [r for r in ag if r["element"] == el and r["group"] == g]
        fig.add_trace(go.Bar(x=[r["sample"].split("-")[0] + "-" + r["sample"].split("-")[1] for r in sub], y=[float(r["E"]) for r in sub], name=nm,
                             marker_color=[C[2], C[3], C[0]][j], showlegend=(col == 1)), 2, col)
    fig.add_hline(y=1, line_dash="dot", line_color="grey", row=2, col=col)
    fig.update_yaxes(title_text=f"{lab}, fragments / random windows", type="log", tickvals=[0.3, 1, 3, 10, 30], row=2, col=col)
style(fig, 1300, 860, "abcdef")
fig.update_layout(legend=dict(orientation="h", y=-0.12, x=0))
save(fig, "fig7_xeno_atac")

# ---------------- Figure S1: ProCan reference ----------------
g = [r for r in rows("rna_protein_genes.tsv") if r["set"] == "ProCan"]
ig = next(r for r in g if r["gene"].startswith("Ig constant"))
sd0 = float(ig["rna_sd"])
ref = [float(r["rho"]) for r in g if not r["gene"].startswith("Ig") and num(r["rho"]) is not None and 0.75 * sd0 <= float(r["rna_sd"]) <= 1.33 * sd0]
allg = [float(r["rho"]) for r in g if not r["gene"].startswith("Ig") and num(r["rho"]) is not None]
fig = make_subplots(rows=1, cols=2, subplot_titles=["a", "b"])
fig.add_trace(go.Histogram(x=allg, nbinsx=50, marker_color="lightgrey", name=f"all genes ({len(allg)})"), 1, 1)
fig.add_trace(go.Histogram(x=ref, nbinsx=40, marker_color="darkgrey", name=f"matched RNA variation ({len(ref)})"), 1, 2)
for c in (1, 2):
    fig.add_vline(x=float(ig["rho"]), line_color=C[1], line_width=2, row=1, col=c)
    fig.update_xaxes(title_text="Spearman rho, protein vs RNA", row=1, col=c)
fig.update_yaxes(title_text="genes", row=1, col=1)
style(fig, 900, 380, "ab")
save(fig, "figS1_procan")
print("figures written")
