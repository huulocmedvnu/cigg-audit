"""Figures S4 and S5: schematics of the computations in Methods, hand-written SVG exported to PNG (600 dpi) and PDF.
S4: measures in the droplet atlases (marker ratio, load slope, repertoire rank, positive control).
S5: measures in single cells and across library types (UMI-matched Ig-high rate, doublet measure, pooled runs,
plate versus droplet ratio). Marks are schematic, except the positive-control L values, which are read from
atlas_checks.txt. Canvas units: 10 per mm, 180 mm wide; every font size is at least 29 units (8.2 pt) at print size.
Usage: python3 method_schematics.py FIGDATA OUT_DIR"""
import os, random, re, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theme import text_col

D, F = sys.argv[1], sys.argv[2]
W = 1800
INK, GREY, LINE, EMPTY = "#111111", "#8C96A8", "#DCE1EA", "#EEF0F4"
BLUE, RED, GREEN, PURPLE, ORANGE, CYAN = "#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A", "#19D3F3"
PLASMA, EPI, TNK, MARK = PURPLE, BLUE, RED, ORANGE
FONT = "Arial, Helvetica, sans-serif"
FS, FL = 29, 36  # text and panel-letter sizes (8.2 pt and 10.2 pt)
C1, C2 = 40, 520
svg = []
add = svg.append


def text(x, y, s, size=FS, weight="normal", anchor="start", fill=INK, style="normal"):
    fill = text_col(fill)  # lettering in a data colour takes a darker shade of the hue (contrast >= 4.5:1)
    add(f"<text x='{x:.1f}' y='{y:.1f}' font-family='{FONT}' font-size='{size}' font-weight='{weight}' "
        f"font-style='{style}' text-anchor='{anchor}' fill='{fill}'>{s}</text>")


def line(x1, y1, x2, y2, col=INK, w=3, dash=None, head=False):
    d = f" stroke-dasharray='{dash}'" if dash else ""
    h = " marker-end='url(#ah)'" if head else ""
    add(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{col}' stroke-width='{w}'{d}{h}/>")


def rect(x, y, w, h, fill, op=1.0, stroke=None, dash=None, sw=2.5, rx=0):
    s = f" stroke='{stroke}' stroke-width='{sw}'" if stroke else ""
    d = f" stroke-dasharray='{dash}'" if dash else ""
    add(f"<rect x='{x:.1f}' y='{y:.1f}' width='{w:.1f}' height='{h:.1f}' rx='{rx}' fill='{fill}' fill-opacity='{op}'{s}{d}/>")


def circle(cx, cy, r, fill, op=1.0, stroke=None, sw=2.5, dash=None):
    s = f" stroke='{stroke}' stroke-width='{sw}'" if stroke else ""
    d = f" stroke-dasharray='{dash}'" if dash else ""
    add(f"<circle cx='{cx:.1f}' cy='{cy:.1f}' r='{r:.1f}' fill='{fill}' fill-opacity='{op}'{s}{d}/>")


def arrow(x1, y1, x2, y2=None):
    line(x1, y1, x2, y1 if y2 is None else y2, GREY, 4, head=True)


def cell(cx, cy, r, col, nucleus=True):
    circle(cx, cy, r, col, 0.22, col, 2.5)
    if nucleus:
        circle(cx, cy, r * 0.42, col, 0.75)


def bar_up(x, y0, h, col, w=34, op=0.9, dash=None):
    rect(x, y0 - h, w, h, col, op, col if dash else None, dash, 2.5)


def frac(x, y, num_h, den_h, w=34, lab=None, lab_col=INK, extra=0):
    """pictorial ratio: Ig bar above a fraction line, marker bar below"""
    if extra:
        rect(x, y - num_h - extra, w, extra, EPI, 0.9)
    bar_up(x, y, num_h, PLASMA)
    line(x - 10, y + 6, x + w + 10, y + 6, INK, 3)
    rect(x, y + 12, w, den_h, MARK, 0.9)
    if lab:
        for i, t in enumerate(lab.split("|")):
            text(x + w / 2, y + 12 + max(den_h, 20) + 34 + i * 34, t, anchor="middle", fill=lab_col)


def axis_L(x, y, w, lo, hi, marks, ticks=(-1, 0, 1, 2, 3, 4), title="<tspan font-style='italic'>L</tspan>"):
    sx = lambda v: x + (v - lo) / (hi - lo) * w
    rect(sx(-1), y - 34, sx(1) - sx(-1), 34, EPI, 0.18)
    rect(sx(2), y - 34, sx(hi) - sx(2), 34, TNK, 0.16)
    line(x, y, x + w, y, INK, 2.5)
    for t in ticks:
        line(sx(t), y, sx(t), y + 8, INK, 2)
        text(sx(t), y + 34, f"{t}".replace("-", "−"), anchor="middle")
    text(x + w + 14, y + 6, title)
    for v, col, lab in marks:
        circle(sx(v), y - 17, 9, col)
        if lab:
            text(sx(v), y - 46, lab, anchor="middle", fill=col)
    return sx


def start():
    svg.clear()
    add("<svg xmlns='http://www.w3.org/2000/svg' width='180mm' height='@HMM@mm' viewBox='0 0 1800 @H@'>")
    add(f"<defs><marker id='ah' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='4' markerHeight='4' orient='auto'>"
        f"<path d='M0,0 L10,5 L0,10 Z' fill='{GREY}'/></marker></defs>")
    add("<rect width='1800' height='@H@' fill='white'/>")


def frames(RH):
    Y = [30]
    for h in RH:
        Y.append(Y[-1] + h)
    return Y


def row_frame(Y, RH, k, col, letter, lines_):
    y = Y[k]
    rect(C1 - 20, y + 12, 8, RH[k] - 34, col)
    text(C1, y + 46, letter, FL, "bold")
    for i, s in enumerate(lines_):
        text(C1, y + 90 + i * 36, s)
    if k:
        line(C1, y, W - 40, y, LINE, 2)
    return y


def finish(Y, name):
    y_end = Y[-1] + 10
    line(C2 - 30, 30, C2 - 30, y_end - 10, LINE, 3)
    add("</svg>")
    Hf = y_end + 10
    out = "\n".join(svg).replace("@HMM@", f"{Hf / 10:.1f}").replace("@H@", str(Hf))
    os.makedirs(F, exist_ok=True)
    p = os.path.join(F, name + ".svg")
    open(p, "w").write(out + "\n")
    subprocess.run(["rsvg-convert", "-w", str(round(180 / 25.4 * 600)), "-b", "white", "-o", os.path.join(F, name + ".png"), p], check=True)
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", os.path.join(F, name + ".pdf"), p], check=True)
    print("wrote", p)


# ======================================================================= Figure S4
start()
RH = [380, 380, 380, 380]
Y = frames(RH)

# ---- a marker ratio
y = row_frame(Y, RH, 0, PLASMA, "a", ["UMIs pooled per class", "and sample", "Ig over plasma-marker", "UMIs, against the same", "ratio in plasma cells"])
for i in range(3):
    cell(C2 + 30 + i * 46, y + 84, 19, PLASMA)
text(C2 + 76, y + 134, "plasma cells", FS, anchor="middle", fill=PLASMA)
for i in range(3):
    cell(C2 + 30 + i * 46, y + 190, 19, EPI)
text(C2 + 76, y + 240, "epithelial cells", FS, anchor="middle", fill=EPI)
rect(C2 + 10, y + 290, 22, 22, PLASMA, 0.9); text(C2 + 42, y + 309, "Ig", FS)
rect(C2 + 10, y + 326, 22, 22, MARK, 0.9); text(C2 + 42, y + 345, "plasma markers", FS)
X0 = C2 + 270
text(X0 + 17, y + 44, "epithelial", FS, "bold", "middle", fill=EPI)
frac(X0, y + 236, 60, 12)
text(X0 + 92, y + 256, "÷", 40, anchor="middle")
text(X0 + 165, y + 44, "plasma", FS, "bold", "middle", fill=PLASMA)
frac(X0 + 148, y + 236, 110, 22)
arrow(X0 + 228, y + 248, X0 + 278)
ox = X0 + 300
text(ox + 17, y + 44, "ambient", FS, "bold", "middle", fill=EPI)
text(ox + 17, y + 78, "Ig", FS, "bold", "middle", fill=EPI)
frac(ox, y + 236, 60, 12, lab="same|ratio", lab_col=EPI)
text(ox + 187, y + 44, "Ig made", FS, "bold", "middle", fill=TNK)
text(ox + 187, y + 78, "by the cell", FS, "bold", "middle", fill=TNK)
frac(ox + 170, y + 236, 60, 12, extra=70, lab="higher|ratio", lab_col=TNK)
text(ox + 214, y + 150, "added Ig", FS, fill=EPI)
axis_L(C2 + 950, y + 200, 260, -2, 4, [(0, EPI, "ambient"), (3, TNK, "intrinsic")], ticks=(-2, 0, 2, 4))
text(C2 + 950, y + 270, "log<tspan baseline-shift='sub' font-size='29'>2</tspan> of the", FS)
text(C2 + 950, y + 304, "ratio of ratios", FS)

# ---- b load slope
y = row_frame(Y, RH, 1, GREEN, "b", ["Share of all sample UMIs", "that are plasma-cell Ig", "Epithelial Ig CPM against", "the load, within each", "dataset"])
for k, npl in enumerate((1, 3, 6)):
    x0 = C2 + 20 + k * 150
    rnd = random.Random(k + 2)
    pos = [(x0 + 18 + (i % 4) * 30, y + 80 + (i // 4) * 30) for i in range(12)]
    pl = set(rnd.sample(range(12), npl))
    rect(x0, y + 58, 138, 106, "none", 1, LINE, sw=2.5, rx=14)
    for i, (cx, cy) in enumerate(pos):
        circle(cx + 6, cy + 6, 11, PLASMA if i in pl else EPI, 0.85 if i in pl else 0.3)
text(C2 + 20, y + 200, "sample 1", FS); text(C2 + 170, y + 200, "sample 2", FS); text(C2 + 320, y + 200, "sample 3", FS)
line(C2 + 20, y + 236, C2 + 458, y + 236, GREY, 4, head=True)
text(C2 + 20, y + 274, "more plasma-cell Ig", FS)
text(C2 + 20, y + 308, "in the suspension", FS)
# scatter
px, py, pw, ph = C2 + 560, y + 60, 300, 250
line(px, py + ph, px + pw, py + ph, INK, 2.5); line(px, py, px, py + ph, INK, 2.5)
text(px + pw / 2, py + ph + 40, "plasma-cell Ig load (log)", FS, anchor="middle")
add(f"<text transform='translate({px - 22},{py + ph / 2}) rotate(-90)' font-family='{FONT}' font-size='29' text-anchor='middle' fill='{INK}'>epithelial Ig CPM (log)</text>")
for k, (col, off) in enumerate(((BLUE, -10), (GREEN, 30), (ORANGE, 70))):
    rnd = random.Random(10 + k)
    xs = [30 + 70 * i + rnd.uniform(-15, 15) for i in range(4)]
    for xv in xs:
        yv = ph - 25 - 0.55 * xv - off + rnd.uniform(-16, 16)
        circle(px + xv, py + yv, 8, col, 0.85)
    line(px + 20, py + ph - 25 - 0.55 * 20 - off, px + 260, py + ph - 25 - 0.55 * 260 - off, col, 3)
text(px + pw + 20, py + 60, "one line per dataset,", FS)
text(px + pw + 20, py + 90, "common slope", FS)
text(px + pw + 20, py + 150, "ambient: slope near 1", FS, fill=EPI)
text(px + pw + 20, py + 180, "intrinsic: slope near 0", FS, fill=TNK)

# ---- c repertoire rank
y = row_frame(Y, RH, 2, ORANGE, "c", ["Ig constant and variable", "gene UMIs (square root)", "Cosine similarity of the", "epithelial vector with plasma", "cells of every sample of", "the dataset"])
G = 8
prof = {1: [0.9, 0.3, 0.6, 0.2, 0.8, 0.4, 0.1, 0.5], 2: [0.3, 0.9, 0.2, 0.7, 0.3, 0.6, 0.8, 0.2],
        3: [0.6, 0.2, 0.9, 0.5, 0.2, 0.9, 0.3, 0.4], 4: [0.2, 0.6, 0.4, 0.9, 0.6, 0.2, 0.5, 0.9]}


def vec(x, y0, v, col, s=15):
    for i, h in enumerate(v):
        rect(x + i * (s + 4), y0 - h * 70, s, h * 70, col, 0.9)
    line(x - 3, y0, x + G * (s + 4), y0, INK, 2)


vec(C2 + 10, y + 150, [0.85, 0.35, 0.55, 0.25, 0.75, 0.4, 0.15, 0.45], EPI)
text(C2 + 10, y + 186, "epithelial,", FS, fill=EPI); text(C2 + 10, y + 214, "sample 1", FS, fill=EPI)
text(C2 + 10, y + 266, "bars: Ig genes", FS)
arrow(C2 + 190, y + 120, C2 + 240)
text(C2 + 260, y + 44, "plasma cells", FS, "bold", fill=PLASMA)
for k in (1, 2, 3, 4):
    xx = C2 + 260 + ((k - 1) % 2) * 190
    yy = y + 140 + ((k - 1) // 2) * 140
    vec(xx, yy, prof[k], PLASMA, s=12)
    text(xx, yy + 30, f"sample {k}", FS, fill=PLASMA, weight="bold" if k == 1 else "normal")
arrow(C2 + 640, y + 170, C2 + 690)
text(C2 + 720, y + 44, "similarity, ranked", FS, "bold")
for r, (k, s_) in enumerate(((1, 0.93), (3, 0.81), (4, 0.62), (2, 0.55))):
    yy = y + 66 + r * 44
    rect(C2 + 720, yy, s_ * 260, 30, PLASMA, 0.9 if k == 1 else 0.35)
    text(C2 + 720 + s_ * 260 + 12, yy + 23, f"sample {k}", FS, weight="bold" if k == 1 else "normal")
text(C2 + 720, y + 270, "own sample first: own match", FS, "bold")
text(C2 + 720, y + 305, "own-match rate against chance,", FS)
text(C2 + 720, y + 335, "1 / samples compared (here 1/4)", FS)

# ---- d positive control
ck = open(os.path.join(D, "atlas_checks.txt")).read()
PL = {float(m): float(v) for m, v in re.findall(r"^P1 monoclonal\tm ([\d.]+)\t.*?median_L ([-\d.]+)", ck, re.M)}
y = row_frame(Y, RH, 3, BLUE, "d", ["Ig without plasma markers", "added in silico to the", "epithelial cells of every", "sample, in multiples of", "the median epithelial Ig"])
MS = (0, 1, 3, 10)
for k, m in enumerate(MS):
    x0 = C2 + 30 + k * 130
    frac(x0, y + 240, 50, 10, extra=min(14 * m, 130) if m else 0)
    text(x0 + 17, y + 300, "none" if m == 0 else f"{m:g} ×", FS, anchor="middle")
text(C2 + 30, y + 340, "added Ig", FS, fill=EPI)
arrow(C2 + 560, y + 220, C2 + 620)
sx = axis_L(C2 + 680, y + 230, 560, -2, 4, [(PL[m], EPI if PL[m] < 2 else TNK, "none" if m == 0 else f"{m:g} ×") for m in MS])
text(C2 + 680, y + 300, "median <tspan font-style='italic'>L</tspan> over samples at each multiple", FS)
finish(Y, "figS4_measures")

# ======================================================================= Figure S5
start()
RH = [440, 360, 370, 350]
Y = frames(RH)

# ---- a UMI-matched Ig-high rate
y = row_frame(Y, RH, 0, TNK, "a", ["Malignant and T/NK cells of", "one sample split at the", "quartiles of their UMIs", "Ig-high: Ig CPM ≥ 1,000", "Ratio of Ig-high rates per", "quartile, weighted mean"])
rnd = random.Random(5)
qx = C2 + 10
HI = [(0, 4), (1, 3, 6), (2, 5), (0, 7)]
for q in range(4):
    x0 = qx + q * 150
    rect(x0, y + 60, 130, 240, EMPTY, 1, rx=10)
    text(x0 + 65, y + 48, f"quartile {q + 1}", FS, anchor="middle")
    r = 9 + q * 3
    for i in range(8):
        cx, cy = x0 + 40 + (i % 2) * 50, y + 92 + (i // 2) * 56
        col = EPI if i % 2 == 0 else TNK
        hi = i in HI[q]
        circle(cx, cy, r, col, 0.85 if hi else 0.22, col if hi else None, 2)
line(qx, y + 330, qx + 580, y + 330, GREY, 4, head=True)
text(qx, y + 364, "more UMIs per cell", FS)
mx_ = C2 + 610
circle(mx_ + 12, y + 72, 10, EPI, 0.85, EPI, 2); text(mx_ + 32, y + 80, "Ig-high malignant", FS, fill=EPI)
circle(mx_ + 12, y + 106, 10, TNK, 0.85, TNK, 2); text(mx_ + 32, y + 114, "Ig-high T/NK", FS, fill=TNK)
circle(mx_ + 12, y + 140, 10, GREY, 0.25); text(mx_ + 32, y + 148, "Ig-low", FS)
X0 = C2 + 920
text(X0, y + 48, "Ig-high rate per", FS, "bold")
text(X0, y + 82, "quartile", FS, "bold")
for q in range(4):
    a, b = (0.3, 0.25, 0.2, 0.15)[q], (0.28, 0.27, 0.19, 0.16)[q]
    rect(X0 + q * 75, y + 230 - a * 400, 26, a * 400, EPI, 0.85)
    rect(X0 + q * 75 + 28, y + 230 - b * 400, 26, b * 400, TNK, 0.85)
    text(X0 + q * 75 + 27, y + 262, f"{q + 1}", FS, anchor="middle")
line(X0 - 6, y + 230, X0 + 300, y + 230, INK, 2)
for i, t in enumerate(("log ratio of the two", "rates per quartile,", "mean weighted by the", "smaller class count")):
    text(X0, y + 306 + i * 34, t)

# ---- b doublet measure
y = row_frame(Y, RH, 1, PURPLE, "b", ["Ig UMIs of each Ig-high", "malignant cell against", "10% of the median Ig", "UMIs of a plasma cell of", "the same sample"])
bx, by0 = C2 + 60, y + 270
rect(bx, by0 - 200, 60, 200, PLASMA, 0.9)
text(bx + 30, by0 + 34, "plasma cell", FS, anchor="middle", fill=PLASMA)
line(bx - 20, by0 - 20, bx + 760, by0 - 20, INK, 2.5, "10 7")
text(bx + 770, by0 - 12, "10% of a plasma cell", FS)
for k, h in enumerate((4, 7, 3, 9, 5, 6)):
    rect(bx + 140 + k * 46, by0 - h, 30, h, EPI, 0.9)
text(bx + 140, by0 + 34, "Ig-high malignant cells,", FS, fill=EPI)
text(bx + 140, by0 + 62, "ambient: few UMIs", FS, fill=EPI)
rect(bx + 520, by0 - 170, 30, 170, PLASMA, 0.9); rect(bx + 520, by0 - 190, 30, 20, EPI, 0.9)
rect(bx + 566, by0 - 150, 30, 150, PLASMA, 0.9); rect(bx + 566, by0 - 168, 30, 18, EPI, 0.9)
text(bx + 520, by0 + 34, "doublet: a whole plasma cell", FS, fill=PLASMA)
line(bx - 20, by0, bx + 760, by0, INK, 2.5)
text(bx + 770, by0 - 90, "fraction of Ig-high cells", FS, "bold")
text(bx + 770, by0 - 60, "above the line", FS, "bold")

# ---- c pooled runs
y = row_frame(Y, RH, 2, GREEN, "c", ["Tumour, normal lung and", "blood of one patient", "labelled, pooled and", "encapsulated together", "Blood T/NK Ig against", "tumour T/NK Ig of the run"])
SRC = (("tumour", EPI), ("normal lung", GREEN), ("blood", TNK))
for k, (lab, col) in enumerate(SRC):
    x0 = C2 + 10 + k * 135
    rect(x0, y + 70, 110, 120, col, 0.15, col, rx=12)
    for i in range(4):
        circle(x0 + 30 + (i % 2) * 50, y + 105 + (i // 2) * 50, 13, col, 0.6)
    text(x0 + 55, y + 220, lab, anchor="middle", fill=col)
arrow(C2 + 420, y + 130, C2 + 470)
rect(C2 + 490, y + 60, 230, 150, PLASMA, 0.08, GREY, rx=16)
rnd = random.Random(9)
for i in range(9):
    col = SRC[i % 3][1]
    circle(C2 + 530 + (i % 3) * 70, y + 95 + (i // 3) * 42, 13, col, 0.6)
for i in range(26):
    circle(C2 + 505 + rnd.random() * 200, y + 72 + rnd.random() * 128, 3, PLASMA, 0.8)
text(C2 + 605, y + 240, "one droplet run,", FS, anchor="middle")
text(C2 + 605, y + 268, "one suspension", FS, anchor="middle")
text(C2 + 605, y + 310, "dots: cell-free plasma-cell RNA", FS, anchor="middle", fill=PLASMA)
arrow(C2 + 740, y + 130, C2 + 790)
text(C2 + 820, y + 50, "T/NK Ig CPM by origin", FS, "bold")
for k, (lab, col, h) in enumerate((("tumour", EPI, 120), ("blood", TNK, 116))):
    rect(C2 + 840 + k * 150, y + 210 - h, 70, h, col, 0.85)
    text(C2 + 875 + k * 150, y + 244, lab, anchor="middle", fill=col)
line(C2 + 820, y + 210, C2 + 1080, y + 210, INK, 2)

# ---- d plate versus droplet
y = row_frame(Y, RH, 3, ORANGE, "d", ["Same donor and tissue,", "two library types", "Ratio of epithelial to", "plasma-cell Ig CPM in", "each, then the difference", "(log<tspan baseline-shift='sub' font-size='29'>10</tspan>)"])
rect(C2 + 20, y + 60, 230, 160, PLASMA, 0.08, GREY, rx=16)
rnd = random.Random(4)
for i in range(6):
    circle(C2 + 62 + (i % 3) * 72, y + 105 + (i // 3) * 60, 16, PLASMA if i in (1, 5) else EPI, 0.6)
for i in range(30):
    circle(C2 + 35 + rnd.random() * 200, y + 72 + rnd.random() * 136, 3, PLASMA, 0.8)
text(C2 + 135, y + 252, "droplet: shared", FS, anchor="middle")
text(C2 + 135, y + 280, "suspension", FS, anchor="middle")
for r in range(2):
    for c in range(4):
        x0, y0 = C2 + 330 + c * 62, y + 80 + r * 70
        rect(x0, y0, 52, 52, EMPTY, 1, GREY, sw=2, rx=8)
        circle(x0 + 26, y0 + 26, 13, PLASMA if (r, c) in ((0, 1), (1, 3)) else EPI, 0.6)
text(C2 + 450, y + 252, "plate: one cell", FS, anchor="middle")
text(C2 + 450, y + 280, "per well", FS, anchor="middle")
arrow(C2 + 580, y + 150, C2 + 625)
X0 = C2 + 660
for k, (lab, eh) in enumerate((("droplet", 50), ("plate", 4))):
    xx = X0 + k * 160
    text(xx + 17, y + 50, lab, FS, "bold", "middle")
    rect(xx, y + 160 - eh, 34, eh, EPI, 0.9)
    line(xx - 10, y + 166, xx + 44, y + 166, INK, 3)
    rect(xx, y + 172, 34, 60, PLASMA, 0.9)
text(X0 + 97, y + 182, "vs", FS, "bold", "middle")
rect(X0 + 270, y + 78, 24, 24, EPI, 0.9); text(X0 + 304, y + 100, "epithelial Ig CPM", FS)
rect(X0 + 270, y + 118, 24, 24, PLASMA, 0.9); text(X0 + 304, y + 140, "plasma-cell Ig CPM", FS)
text(X0 + 270, y + 206, "ambient: lower in plate", FS, fill=EPI)
text(X0 + 270, y + 240, "intrinsic: equal", FS, fill=TNK)
finish(Y, "figS5_singlecell")
