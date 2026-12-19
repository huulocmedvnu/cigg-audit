"""Figures S5 and S6: schematics of the computations in the single-cohort analyses, hand-written SVG exported to PNG
(600 dpi) and PDF. S5: site model, hashtag assignment, cell classes, protein tag excess, read counting.
S6: RNA-protein reference, species of barcodes, mouse share, DNase elements, scATAC enrichment.
Marks are schematic, thresholds are those of the Methods. Canvas units: 10 per mm, 180 mm wide, text 29 units (8.2 pt).
Usage: python3 method_schematics_cohorts.py OUT_DIR"""
import math, os, random, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theme import text_col, svg_words

F = sys.argv[1]
INK, GREY, LINE, EMPTY = "#111111", "#8C96A8", "#DCE1EA", "#EEF0F4"
BLUE, RED, GREEN, PURPLE, ORANGE, CYAN = "#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A", "#19D3F3"
PLASMA, EPI, TNK, MOUSE = PURPLE, BLUE, RED, ORANGE
FONT, FS, FL, X = "Arial, Helvetica, sans-serif", 29, 36, 110
svg = []
add = svg.append


def text(x, y, s, anchor="start", weight="normal", fill=INK, size=FS, rot=None):
    t = f" transform='rotate({rot} {x:.1f} {y:.1f})'" if rot else ""
    add(f"<text x='{x:.1f}' y='{y:.1f}'{t} font-family='{FONT}' font-size='{size}' font-weight='{weight}' "
        f"text-anchor='{anchor}' fill='{text_col(fill)}'>{svg_words(s, size)}</text>")


def head(x, y, s, fill=INK, anchor="start"):
    text(x, y + 46, s, anchor, "bold", fill)


def line(x1, y1, x2, y2, col=INK, w=2.5, dash=None, arrow=False):
    d = f" stroke-dasharray='{dash}'" if dash else ""
    h = " marker-end='url(#ah)'" if arrow else ""
    add(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{col}' stroke-width='{w}'{d}{h}/>")


def arrow(x1, y, x2, y2=None):
    line(x1, y, x2, y if y2 is None else y2, GREY, 4, arrow=True)


def rect(x, y, w, h, fill, op=1.0, stroke=None, sw=2.5, rx=0, dash=None):
    s = f" stroke='{stroke}' stroke-width='{sw}'" if stroke else ""
    d = f" stroke-dasharray='{dash}'" if dash else ""
    add(f"<rect x='{x:.1f}' y='{y:.1f}' width='{w:.1f}' height='{h:.1f}' rx='{rx}' fill='{fill}' fill-opacity='{op}'{s}{d}/>")


def dot(cx, cy, r, fill, op=1.0, stroke=None, sw=2.5):
    s = f" stroke='{stroke}' stroke-width='{sw}'" if stroke else ""
    add(f"<circle cx='{cx:.1f}' cy='{cy:.1f}' r='{r:.1f}' fill='{fill}' fill-opacity='{op}'{s}/>")


def path(d, fill="none", op=1.0, stroke=None, sw=2.5):
    s = f" stroke='{stroke}' stroke-width='{sw}'" if stroke else ""
    add(f"<path d='{d}' fill='{fill}' fill-opacity='{op}'{s}/>")


def key(x, y, col, s, op=0.9, round_=False, stroke=None):
    dot(x + 12, y - 10, 11, col, op, stroke) if round_ else rect(x, y - 22, 24, 24, col, op, stroke)
    text(x + 36, y, s)


def start():
    svg.clear()
    add("<svg xmlns='http://www.w3.org/2000/svg' width='180mm' height='@HMM@mm' viewBox='0 0 1800 @H@'>")
    add("<defs><marker id='ah' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='4' markerHeight='4' orient='auto'>"
        f"<path d='M0,0 L10,5 L0,10 Z' fill='{GREY}'/></marker></defs>")
    add("<rect width='1800' height='@H@' fill='white'/>")


def row(y, h, col, letter, first=False):
    rect(20, y + 12, 8, h - 34, col)
    text(40, y + 46, letter, weight="bold", size=FL)
    if not first:
        line(40, y, 1760, y, LINE, 2)
    return y


def finish(h, name):
    add("</svg>")
    os.makedirs(F, exist_ok=True)
    p = os.path.join(F, name + ".svg")
    open(p, "w").write("\n".join(svg).replace("@HMM@", f"{h / 10:.1f}").replace("@H@", str(h)) + "\n")
    subprocess.run(["rsvg-convert", "-w", str(round(180 / 25.4 * 600)), "-b", "white", "-o", p[:-3] + "png", p], check=True)
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", p[:-3] + "pdf", p], check=True)
    print("wrote", p, f"{h / 10:.0f} mm high")


def band_axis(x, y, w, lo, hi, ticks, bands, title):
    """horizontal axis with shaded decision ranges; returns the position function"""
    sx = lambda v: x + (v - lo) / (hi - lo) * w
    for a, b, col, lab in bands:
        rect(sx(a), y - 46, sx(b) - sx(a), 46, col, 0.2)
        text((sx(a) + sx(b)) / 2, y - 60, lab, "middle", fill=col)
    line(x, y, x + w, y)
    for t in ticks:
        line(sx(t), y, sx(t), y + 8)
        text(sx(t), y + 38, f"{t:g}".replace("-", "−"), "middle")
    text(x + w / 2, y + 80, title, "middle")
    return sx


# ======================================================================= Figure S5
start()
H = [400, 400, 420, 400, 440]
Y = [20 + sum(H[:i]) for i in range(6)]

# ---- a site model
y = row(Y[0], H[0], BLUE, "a", True)
head(X, y, "samples by site")
SITES = (("primary", (1, 2, 5, 6, 8)), ("lymph node", (4,)), ("other metastasis", ()), ("normal", (7,)))
for k, (lab, hi) in enumerate(SITES):
    x0, y0 = X + (k % 2) * 250, y + 70 + (k // 2) * 140
    rect(x0, y0, 220, 86, "none", 1, LINE, rx=12)
    for i in range(10):
        dot(x0 + 30 + (i % 5) * 40, y0 + 25 + (i // 5) * 37, 13, EPI, 0.9 if i in hi else 0.22)
    text(x0, y0 + 118, lab)
text(X, y + 374, "filled: Ig-high malignant cells")
arrow(X + 490, y + 190, X + 540)
mxx = X + 570
head(mxx, y, "model covariates")


def chip(x, yy, w, s, col):
    rect(x, yy, w, 46, col, 0.16, col, 2, 10)
    text(x + w / 2, yy + 33, s, "middle")


chip(mxx, y + 74, 90, "site", BLUE)
chip(mxx, y + 190, 90, "site", BLUE)
text(mxx + 110, y + 222, "+", "middle")
chip(mxx + 130, y + 190, 310, "plasma-cell Ig load", PLASMA)
text(mxx + 110, y + 284, "+", "middle")
chip(mxx + 130, y + 252, 310, "T and NK Ig-high rate", TNK)
arrow(mxx + 460, y + 97, mxx + 510)
arrow(mxx + 460, y + 245, mxx + 510)
ax = mxx + 540
head(ax, y, "site effect")
zero = ax + 420
line(zero, y + 66, zero, y + 310, INK, 2.5, "9 7")
for yy, v, op, lab in ((97, 350, 0.45, "unadjusted"), (245, 95, 0.95, "adjusted")):
    rect(zero - v, y + yy - 15, v, 30, BLUE, op)
    dot(zero - v, y + yy, 14, BLUE, 1, INK)
    text(zero - v if v > 200 else zero - 14, y + yy + 50, lab, "start" if v > 200 else "end")
text(zero, y + 346, "primary = 0", "middle")
text(ax, y + 346, "log odds ratio")

# ---- b hashtag assignment
y = row(Y[1], H[1], GREEN, "b")
head(X, y, "hashtag counts of one barcode")
base = y + 240
CASES = (((118, 12, 8, 6), "tumour", EPI, "one leading", "hashtag"), ((100, 88, 10, 7), "tumour", EPI, "two hashtags,", "same sample"),
         ((98, 9, 7, 84), "excluded", INK, "two hashtags,", "two samples"), ((22, 12, 17, 9), "unassigned", INK, "below 10", "counts"))
HC = (EPI, EPI, GREEN, TNK)
x1 = X + 4 * 290 - 40
line(X - 4, base - 40, x1, base - 40, INK, 2, "9 7")
text(x1 + 12, base - 31, "10 counts")
for k, (v, res, col, l1, l2) in enumerate(CASES):
    x0 = X + k * 290
    for i, h in enumerate(v):
        rect(x0 + 8 + i * 48, base - h * 1.3, 38, h * 1.3, HC[i], 0.9)
    line(x0, base, x0 + 206, base)
    text(x0, base + 38, l1)
    text(x0, base + 70, l2)
    rect(x0, base + 88, 206, 46, col if col != INK else GREY, 0.18, col if col != INK else GREY, 2, 10, None if col != INK else "8 6")
    text(x0 + 103, base + 121, res, "middle", "bold")
kx = X + 1330
head(kx, y, "sample")
for i, (c, s) in enumerate(((EPI, "tumour"), (GREEN, "normal lung"), (TNK, "blood"))):
    key(kx, y + 94 + i * 42, c, s)

# ---- c barcodes and classes
y = row(Y[2], H[2], ORANGE, "c")
head(X, y, "RNA UMIs per barcode")
px, py, pw, ph = X, y + 80, 440, 210
lx = lambda u: px + math.log10(u) / 4 * pw
rect(lx(10), py, lx(100) - lx(10), ph, PLASMA, 0.16)
rect(lx(500), py, px + pw - lx(500), ph, BLUE, 0.16)
pts = [(i / 60 * 4, 190 * math.exp(-i / 60 * 3.6) + 88 * math.exp(-((i / 60 * 4 - 3.35) / 0.3) ** 2)) for i in range(61)]
path("M" + " L".join(f"{px + a / 4 * pw:.1f},{py + ph - b:.1f}" for a, b in pts), stroke=INK, sw=3.5)
line(px, py + ph, px + pw, py + ph)
for u, s in ((10, "10"), (100, "100"), (500, "500")):
    line(lx(u), py + ph, lx(u), py + ph + 8)
    text(lx(u), py + ph + 38, s, "middle")
text((lx(10) + lx(100)) / 2, py + 30, "ambient", "middle", fill=PLASMA)
text((lx(500) + px + pw) / 2, py + 30, "cells", "middle", fill=BLUE)
text(px + pw / 2, py + ph + 80, "RNA UMIs", "middle")
arrow(X + 460, y + 185, X + 510)
gx, gy, s = X + 710, y + 74, 42
head(gx - 170, y, "class marker UMIs, one column per cell")
CL = (("epithelial", EPI), ("T and NK", TNK), ("myeloid", CYAN), ("fibroblast", GREEN), ("endothelial", ORANGE), ("B cell", "#FF97FF"))
TOP = (0, 1, 0, 3, 2, 4, 1, 5)
rnd = random.Random(3)
for r, (lab, col) in enumerate(CL):
    text(gx - 14, gy + r * s + 31, lab, "end")
    for c, t in enumerate(TOP):
        best = t == r
        rect(gx + c * s, gy + r * s, s - 5, s - 5, col, 0.95 if best else rnd.choice((0.06, 0.1, 0.2)), INK if best else None, 3)
text(gx - 170, gy + 6 * s + 40, "outlined: largest sum, at least 3 UMIs")
bx = X + 1210
head(bx, y, "plasma cells", PLASMA)
for k, (lab, l2, thr, h, col) in enumerate((("plasma", "markers", "5", 120, ORANGE), ("Ig", "constant", "100", 160, PLASMA))):
    x0 = bx + 10 + k * 210
    rect(x0, y + 290 - h, 60, h, col, 0.9)
    line(x0 - 10, y + 290, x0 + 130, y + 290)
    line(x0 - 10, y + 220, x0 + 76, y + 220, INK, 2.5, "9 7")
    text(x0 + 84, y + 230, thr)
    text(x0 - 10, y + 328, lab)
    text(x0 - 10, y + 360, l2)

# ---- d protein tag excess
y = row(Y[3], H[3], PURPLE, "d")
head(X, y, "antibody tag share of single cells")
base = y + 300
MEAN = {"Ig-low": (60, EPI, 0.35), "Ig-high": (84, EPI, 0.95), "plasma cells": (205, PLASMA, 0.9)}
rnd = random.Random(8)
line(X, base, X + 640, base)
for k, (lab, (m, col, op)) in enumerate(MEAN.items()):
    cx = X + 100 + k * 210
    dev = [max(-32, min(32, rnd.gauss(0, 18))) for _ in range(16)]
    for i, d in enumerate(dev):
        dot(cx - 56 + i * 7.5, base - m - (d - sum(dev) / 16), 8, col, op * 0.75)
    line(cx - 70, base - m, cx + 70, base - m, INK, 5)
    text(cx, base + 38, lab, "middle", fill=col)
ex = X + 660
line(X + 170, base - 60, ex + 66, base - 60, INK, 2, "6 6")
line(X + 380, base - 84, ex + 12, base - 84, INK, 2, "6 6")
line(X + 590, base - 205, ex + 66, base - 205, INK, 2, "6 6")
line(ex + 12, base - 60, ex + 12, base - 84, BLUE, 12)
line(ex + 60, base - 60, ex + 60, base - 205, PLASMA, 12)
arrow(X + 760, y + 200, X + 810)
fx = X + 850
head(fx - 10, y, "excess")
line(fx + 22, y + 152, fx + 22, y + 178, BLUE, 14)
line(fx - 10, y + 192, fx + 54, y + 192, INK, 3)
line(fx + 22, y + 206, fx + 22, y + 350, PLASMA, 14)
arrow(fx + 90, y + 200, fx + 140)
ax = fx + 190
sx = band_axis(ax, y + 230, 580, -0.2, 1.2, (0, 0.3, 1), ((-0.05, 0.05, BLUE, "ambient"), (0.3, 1.2, RED, "doublet")), "tag excess relative to plasma cells")
dot(sx(0), y + 207, 11, BLUE)
dot(sx(1), y + 207, 11, RED)

# ---- e read counting
y = row(Y[4], H[4], RED, "e")
head(X, y, "aligned reads")
gy = y + 96


def gene(x, ex, w, col, lab):
    line(x, gy, x + w, gy, col, 4)
    for a, b in ex:
        rect(x + a, gy - 17, b, 34, col, 0.9)
    text(x + w / 2, gy - 34, lab, "middle", fill=col)


gene(X + 210, ((0, 80), (170, 90), (340, 80)), 420, PLASMA, "gene 1")
gene(X + 700, ((0, 90), (170, 90)), 260, BLUE, "gene 2")
R = (("exon", ((215, 60),), None, True, PLASMA), ("spliced", ((250, 38), (382, 38)), (288, 382), True, PLASMA),
     ("same UMI", ((400, 60), (410, 60)), None, True, PLASMA), ("intron", ((302, 60),), None, False, GREY),
     ("two genes", ((586, 42), (702, 42)), (628, 702), False, GREY))
for i, (lab, seg, gap, ok, col) in enumerate(R):
    yy = gy + 52 + i * 50
    text(X, yy + 22, lab)
    if gap:
        line(X + gap[0], yy + 12, X + gap[1], yy + 12, col, 3, "7 5")
    for j, (a, w) in enumerate(seg):
        o = j * 12 if lab == "same UMI" else 0
        rect(X + a, yy + 2 + o, w, 18, col, 0.9 if ok else 0.2, None if ok else GREY, 2.5, 5, None if ok else "6 5")
    text(X + 800, yy + 22, "1 UMI" if ok else "not counted", weight="bold" if ok else "normal")
text(X, y + 412, "spans of unique primary alignments, introns included in the span")
arrow(X + 985, y + 200, X + 1035)
ux = X + 1070
head(ux, y, "UMIs per barcode")
for k, (n, lab1, lab2, col, yy) in enumerate(((10, "cell", "at least 10 lineage-marker UMIs", BLUE, 78), (4, "ambient pool", "1 to 5 panel UMIs", PLASMA, 238))):
    dot(ux + 34, y + yy + 34, 32, col, 0.15, col)
    for i in range(n):
        rect(ux + 90 + i * 30, y + yy + 20, 22, 28, col, 0.9)
    text(ux, y + yy + 104, lab1, weight="bold", fill=col)
    text(ux, y + yy + 138, lab2)
finish(Y[5] + 10, "figS5_lung")

# ======================================================================= Figure S6
start()
H = [420, 420, 400, 450, 400]
Y = [20 + sum(H[:i]) for i in range(6)]


def axes(px, py, pw, ph, xl, yl):
    line(px, py, px, py + ph)
    line(px, py + ph, px + pw, py + ph)
    text(px + pw / 2, py + ph + 40, xl, "middle")
    text(px - 18, py + ph / 2, yl, "middle", rot=-90)


# ---- a RNA-protein reference
y = row(Y[0], H[0], PURPLE, "a", True)
head(X, y, "one protein")
px, py, pw, ph = X + 45, y + 80, 270, 230
axes(px, py, pw, ph, "RNA", "protein")
rnd = random.Random(12)
for i in range(22):
    a = rnd.uniform(20, 250)
    dot(px + a, py + ph - 35 - a * 0.55 + rnd.gauss(0, 26), 8, BLUE, 0.6)
text(X, y + 390, "points: carcinoma lines")
arrow(X + 350, y + 195, X + 400)
px = X + 510
head(px - 60, y, "all proteins")
pw = 420
axes(px, py, pw, ph, "SD of RNA across lines", "correlation")
bx0, bx1 = px + 190, px + 320
rect(bx0, py, bx1 - bx0, ph, PURPLE, 0.16)
rnd = random.Random(21)
inb = []
for i in range(95):
    a, b = 14 + rnd.expovariate(1 / 130) % 390, max(14, min(ph - 12, rnd.gauss(125, 46)))
    m = bx0 < a + px < bx1
    dot(px + a, py + ph - b, 7.5, PURPLE if m else GREY, 0.85 if m else 0.35)
    if m: inb.append(b)
igx, igy = px + 245, 34
dot(igx, py + ph - igy, 12, RED, 1, INK)
text(igx + 18, py + ph - igy + 12, "Ig", weight="bold", fill=RED)
text(X + 450, y + 390, "shaded: 0.75 to 1.33 times the SD of Ig")
arrow(X + 960, y + 195, X + 1010)
rx = X + 1050
head(rx, y, "matched proteins, ranked")
inb = sorted(inb + [igy])
n = len(inb)
bw = min(30, 520 / n)
for i, b in enumerate(inb):
    rect(rx + i * bw, y + 310 - b, bw - 5, b, RED if b == igy else PURPLE, 0.95 if b == igy else 0.6)
line(rx - 6, y + 310, rx + n * bw, y + 310)
k = inb.index(igy)
text(rx + k * bw, y + 350, "Ig", weight="bold", fill=RED)
text(rx, y + 390, "percentile = rank of Ig")

# ---- b species of barcodes
y = row(Y[1], H[1], ORANGE, "b")
head(X, y, "barcodes of a xenograft")
px, py, pw, ph = X + 45, y + 80, 400, 230
axes(px, py, pw, ph, "human UMIs", "mouse UMIs")
P = lambda a, b: f"{px + a:.1f},{py + ph - b:.1f}"
path(f"M{P(0, 0)} L{P(pw, 0)} L{P(pw, pw / 9)} Z", EPI, 0.2)
path(f"M{P(0, 0)} L{P(0, ph)} L{P(ph / 9, ph)} Z", MOUSE, 0.3)
path(f"M{P(0, 0)} L{P(0, 70)} L{P(70, 0)} Z", "#FFFFFF", 1)
line(px, py + ph - 70, px + 70, py + ph, INK, 2.5, "8 6")
line(px, py, px, py + ph); line(px, py + ph, px + pw, py + ph)
rnd = random.Random(5)
for i in range(26):
    a = rnd.uniform(95, 385); dot(px + a, py + ph - a * rnd.uniform(0.02, 0.085), 7.5, EPI, 0.8)
for i in range(16):
    b = rnd.uniform(95, 220); dot(px + b * rnd.uniform(0.02, 0.085), py + ph - b, 7.5, MOUSE, 0.95)
for i in range(7):
    a = rnd.uniform(90, 290); dot(px + a, py + ph - min(205, a * rnd.uniform(0.35, 1.1)), 7.5, GREY, 0.8)
for i in range(14):
    a = rnd.uniform(5, 50); dot(px + a, py + ph - rnd.uniform(4, 58 - a), 5, GREY, 0.45)
text(X, y + 390, "dashed: 500 UMIs in total")
arrow(X + 480, y + 195, X + 530)
gx = X + 570
head(gx, y, "UMIs of a barcode")
for i, (lab, f, col) in enumerate((("human cell", 0.96, EPI), ("mouse cell", 0.04, MOUSE), ("mixed, excluded", 0.6, GREY))):
    yy = y + 78 + i * 88
    rect(gx, yy, 380 * f, 34, EPI, 0.85)
    rect(gx + 380 * f, yy, 380 * (1 - f), 34, MOUSE, 0.9)
    text(gx + 404, yy + 27, lab, weight="bold", fill=col if col != GREY else INK)
for v in (0.1, 0.9):
    line(gx + 380 * v, y + 68, gx + 380 * v, y + 300, INK, 2.5, "8 6")
    text(gx + 380 * v, y + 334, f"{int(v * 100)}%", "middle")
text(gx, y + 390, "human share of the UMIs")
key(gx + 740, y + 105, EPI, "human UMIs")
key(gx + 740, y + 149, MOUSE, "mouse UMIs")

# ---- c mouse share
y = row(Y[2], H[2], BLUE, "c")
head(X, y, "xenograft suspension")
rect(X, y + 70, 360, 200, MOUSE, 0.07, GREY, rx=20)
rnd = random.Random(17)
for i in range(11):
    cx, cy = X + 50 + (i % 4) * 86 + (i // 4 % 2) * 22, y + 108 + (i // 4) * 60
    mp = i in (3, 8)
    dot(cx, cy, 22, MOUSE if mp else EPI, 0.35, MOUSE if mp else EPI)
for i in range(44):
    dot(X + 16 + rnd.random() * 328, y + 84 + rnd.random() * 172, 3.5, MOUSE, 1)
key(X, y + 316, EPI, "human tumour cell", 0.35, True, EPI)
key(X, y + 358, MOUSE, "mouse plasma cell", 0.35, True, MOUSE)
arrow(X + 390, y + 170, X + 440)
hx = X + 480
head(hx, y, "tumour-cell Ig CPM")
for i, (lab, col, h) in enumerate((("human", EPI, 26), ("mouse", MOUSE, 170))):
    rect(hx + i * 120, y + 270 - h, 70, h, col, 0.9)
    text(hx + i * 120 + 35, y + 308, lab, "middle", fill=col)
line(hx - 10, y + 270, hx + 210, y + 270)
arrow(hx + 240, y + 170, hx + 290)
tx = hx + 330
head(tx, y, "share")
rect(tx + 10, y + 100, 50, 92, MOUSE, 0.9)
line(tx - 6, y + 202, tx + 76, y + 202, INK, 3)
rect(tx + 10, y + 212, 50, 92, MOUSE, 0.9)
rect(tx + 10, y + 304, 50, 14, EPI, 0.9)
arrow(tx + 110, y + 170, tx + 160)
sx = band_axis(tx + 210, y + 230, 560, 0, 1, (0, 0.5, 0.8, 1), ((0, 0.5, RED, "intrinsic"), (0.8, 1, BLUE, "ambient")), "mouse share of Ig")
dot(sx(170 / 196), y + 207, 11, MOUSE, 1, INK)

# ---- d DNase elements
y = row(Y[3], H[3], GREEN, "d")
head(X, y, "peaks of one experiment")


def track(x, yb, w, lab, peaks, el):
    hs = sorted(h for _, h in peaks)
    med = (hs[2] + hs[3]) / 2
    rect(x + el[0], yb - 96, el[1], 96, GREEN, 0.18)
    for c, h in peaks:
        inside = el[0] < c < el[0] + el[1] and h > med
        path(f"M{x + c - 20},{yb} Q{x + c - 5},{yb - 4} {x + c},{yb - h} Q{x + c + 5},{yb - 4} {x + c + 20},{yb} Z", GREEN if inside else GREY, 0.95 if inside else 0.6)
    line(x, yb, x + w, yb)
    line(x, yb - med, x + w, yb - med, INK, 2.5, "9 7")
    text(x, yb + 36, lab)


track(X, y + 180, 480, "heavy-chain J-Cμ element", ((40, 60), (100, 25), (210, 84), (262, 30), (370, 45), (440, 70)), (170, 130))
track(X, y + 335, 480, "kappa J-C element", ((50, 75), (130, 35), (205, 26), (255, 66), (350, 80), (430, 30)), (170, 130))
text(X, y + 420, "dashed: median signal of all peaks")
arrow(X + 510, y + 200, X + 560)
gx = X + 720
head(gx - 130, y, "experiments of one line")
M = ((1, 1, 0, 1, 1), (1, 1, 1, 0, 1))
for r, lab in enumerate(("heavy", "kappa", "both")):
    yy = y + 78 + r * 66 + (16 if r == 2 else 0)
    text(gx - 14, yy + 35, lab, "end", "bold" if r == 2 else "normal")
    for c in range(5):
        on = M[r][c] if r < 2 else M[0][c] and M[1][c]
        rect(gx + c * 60, yy, 50, 50, GREEN if on else EMPTY, 0.9 if on else 1, INK if r == 2 and on else None, 3, 6)
text(gx - 130, y + 330, "accessible: both in at", weight="normal")
text(gx - 130, y + 364, "least half (here 3 of 5)")
line(X + 1080, y + 60, X + 1080, y + 400, LINE, 2.5)
cx = X + 1120
head(cx, y, "chance rate")
rnd = random.Random(31)
for i in range(5):
    yy = y + 92 + i * 50
    line(cx, yy, cx + 400, yy, GREY, 6)
    a, b = rnd.uniform(10, 130), rnd.uniform(210, 340)
    on = i == 3
    for q, st in ((a, on), (b, on or i == 1)):
        rect(cx + q, yy - 16, 46, 32, GREEN if st else "#FFFFFF", 1, INK if st else GREY, 2.5, 4)
    text(cx + 424, yy + 10, "both" if on else "no")
text(cx, y + 364, "1,000 random window pairs of the")
text(cx, y + 398, "same sizes and chromosomes")

# ---- e scATAC enrichment
y = row(Y[4], H[4], CYAN, "e")
head(X, y, "fragments of one cell group on one chromosome")
yb = y + 220
elx, elw = X + 360, 60
rect(elx - 120, yb - 120, elw + 240, 120, EMPTY, 1)
line(X, yb, X + 880, yb, GREY, 8)
rect(elx, yb - 120, elw, 120, PLASMA, 0.25)
rnd = random.Random(2)
for q in (60, 150, 580, 690, 800):
    rect(X + q, yb - 120, elw, 120, "#FFFFFF", 0, GREY, 2.5, 4, "8 6")
for i in range(9):
    rect(elx - 8 + rnd.uniform(-6, 34), yb - 112 + i * 12, 40, 7, PLASMA, 0.95, rx=3)
for q, m in ((60, 2), (150, 1), (580, 3), (690, 1), (800, 2)):
    for i in range(m):
        rect(X + q + rnd.uniform(0, 20), yb - 40 - i * 30, 40, 7, GREY, 0.95, rx=3)
text(elx + elw / 2, yb + 42, "J-C element", "middle", "bold", PLASMA)
for a, b in ((elx - 4, elx - 120), (elx + elw + 4, elx + elw + 120)):
    line(a, yb - 138, b, yb - 138, INK, 2.5)
    line(b, yb - 148, b, yb - 128, INK, 2.5)
    text((a + b) / 2, yb - 60, "2 Mb", "middle")
text(X, yb + 84, "dashed: random windows of the same length")
text(X, yb + 124, "bars: overlapping fragments")
arrow(X + 910, y + 190, X + 960)
fx = X + 1010
head(fx - 30, y, "enrichment")
rect(fx, y + 80, 56, 108, PLASMA, 0.9)
line(fx - 16, y + 198, fx + 72, y + 198, INK, 3)
rect(fx, y + 208, 56, 24, GREY, 0.9)
text(fx - 30, y + 274, "mean of 1,000")
text(fx - 30, y + 308, "windows")
arrow(fx + 160, y + 190, fx + 210)
sx = band_axis(fx + 250, y + 230, 380, -1, 2.5, (-1, 0, 0.5, 1, 2), ((-1, 0.5, BLUE, "closed"), (1, 2.5, RED, "open")), "log2 tumour over T and NK")
finish(Y[5] + 10, "figS6_lines_chromatin")
