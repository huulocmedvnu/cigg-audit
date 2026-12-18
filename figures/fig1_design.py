"""Figure 1: study design, hand-written SVG exported to PNG (600 dpi) and PDF.
a: the two sources of Ig transcripts in a droplet with a non-B cell. b: each test with its data and a pictogram of
the readout expected under each source. Marks are schematic. Canvas units: 10 per mm, 180 mm wide; every font size is
at least 29 units (8.2 pt) at print size.
Usage: python3 fig1_design.py OUT_DIR"""
import math, os, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from theme import text_col, blend, svg_words

F = sys.argv[1]
W = 1800
INK, GREY, LINE, EMPTY = "#111111", "#8C96A8", "#DCE1EA", "#EEF0F4"
BLUE, RED, GREEN, PURPLE, ORANGE, CYAN, MOUSE = "#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A", "#19D3F3", "#FFA15A"
PLASMA, EPI, TNK, MARK = PURPLE, BLUE, RED, ORANGE
# lettering shades of the data colours, contrast >= 4.5:1 on white and on every tinted band or row they sit on
ROWBG = blend(EMPTY, 0.55)
T_PLASMA = text_col(PLASMA, bg=["#FFFFFF", blend(PLASMA, 0.05)])
T_EPI = text_col(EPI, bg=["#FFFFFF", ROWBG, blend(EPI, 0.05), blend(EPI, 0.14)])
T_TNK = text_col(TNK, bg=["#FFFFFF", ROWBG, blend(TNK, 0.12)])
FONT = "Arial, Helvetica, sans-serif"
FS, FL = 29, 36  # text and panel-letter sizes (8.2 pt and 10.2 pt)
LH = 34  # line spacing
svg = []
add = svg.append


def text(x, y, s, size=FS, weight="normal", anchor="start", fill=INK, style="normal"):
    add(f"<text x='{x:.1f}' y='{y:.1f}' font-family='{FONT}' font-size='{size}' font-weight='{weight}' "
        f"font-style='{style}' text-anchor='{anchor}' fill='{fill}'>{svg_words(s, size)}</text>")


def lines(x, yc, s, **kw):
    """Text block of one or more lines ('|' separated), vertically centred on yc."""
    ls = s.split("|")
    y0 = yc + 10 - (len(ls) - 1) * LH / 2
    for i, t in enumerate(ls):
        text(x, y0 + i * LH, t, **kw)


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


def wave(x, y, col, n=4, a=7, w=3.5):
    d = f"M{x:.1f},{y:.1f} " + " ".join(f"q{7.5:.1f},{-a if i % 2 == 0 else a} 15,0" for i in range(n))
    add(f"<path d='{d}' fill='none' stroke='{col}' stroke-width='{w}' stroke-linecap='round'/>")


def bars(x, y0, hs, cols, w=36, step=140, labs=None):
    """bars centred step apart from x + w/2, category labels below"""
    for i, (h, c) in enumerate(zip(hs, cols)):
        cx = x + w / 2 + i * step
        rect(cx - w / 2, y0 - max(h, 2), w, max(h, 2), c, 0.9)
        if labs:
            text(cx, y0 + 30, labs[i], anchor="middle")
    line(x - 10, y0, x + w + (len(hs) - 1) * step + 10, y0, INK, 2)


# ------------------------------------------------------------------ glyphs for panel b (each within 270 x 90, origin top-left)
GH = 56  # glyph baseline below the glyph origin


def g_axis(x, y, v):
    lo, hi, w = -2, 4, 240
    sx = lambda t: x + 10 + (t - lo) / (hi - lo) * w
    rect(sx(-1), y + 14, sx(1) - sx(-1), 32, EPI, 0.18)
    rect(sx(2), y + 14, sx(4) - sx(2), 32, TNK, 0.16)
    line(sx(lo), y + 46, sx(hi), y + 46, INK, 2)
    for t in (0, 2):
        line(sx(t), y + 46, sx(t), y + 54, INK, 2)
        text(sx(t), y + 84, str(t), anchor="middle")
    circle(sx(v), y + 30, 10, EPI if v < 2 else TNK)


def g_rep(x, y, same):
    a = [0.9, 0.3, 0.6, 0.2, 0.8]
    b = a if same else [0.2, 0.8, 0.3, 0.9, 0.25]
    for k, (v, col) in enumerate(((a, EPI), (b, PLASMA))):
        for i, h in enumerate(v):
            rect(x + 10 + k * 140 + i * 18, y + 70 - h * 60, 14, h * 60, col, 0.9)
        line(x + 6 + k * 140, y + 70, x + 98 + k * 140, y + 70, INK, 2)
    # approximately-equal or not-equal sign drawn as strokes (no font glyph)
    cx, cy = x + 129, y + 40
    if same:
        for dy in (-6, 6):
            add(f"<path d='M{cx - 12},{cy + dy + 2} q6,-8 12,0 t12,0' fill='none' stroke='{INK}' stroke-width='3.5' stroke-linecap='round'/>")
    else:
        for dy in (-6, 6):
            line(cx - 12, cy + dy, cx + 12, cy + dy, INK, 3.5)
        line(cx + 7, cy - 16, cx - 7, cy + 16, INK, 3.5)


def g_slope(x, y, s):
    x += 10
    line(x, y + 76, x + 220, y + 76, INK, 2); line(x, y + 6, x, y + 76, INK, 2)
    pts = [(25, 0.1), (70, 0.35), (115, 0.5), (160, 0.75), (200, 0.9)]
    for i, (px, f) in enumerate(pts):
        yy = y + 68 - (f * 56 if s else 28 + (0.08 if i % 2 else -0.08) * 56)
        circle(x + px, yy, 6, EPI, 0.85)
    line(x + 12, y + 68 - (0.05 * 56 if s else 28), x + 212, y + 68 - (0.95 * 56 if s else 28), INK, 2.5)


def g_pair(x, y, hs, cols, labs):
    bars(x + 40, y + GH, hs, cols, step=135, labs=labs)


def g_track(x, y, peak):
    x += 20
    pts = []
    for i in range(41):
        t = i / 40
        h = 3 + (44 * math.exp(-((t - 0.5) / 0.07) ** 2) if peak else 0)
        pts.append(f"{x + t * 200:.1f},{y + GH - h:.1f}")
    rect(x + 75, y + 4, 50, GH - 4, LINE, 0.6)
    add(f"<polyline points='{' '.join(pts)}' fill='none' stroke='{EPI}' stroke-width='3'/>")
    line(x, y + GH, x + 200, y + GH, INK, 2)
    text(x + 100, y + GH + 30, "J-C", anchor="middle")


def g_rise(x, y):
    x += 10
    line(x, y + 76, x + 220, y + 76, INK, 2); line(x, y + 6, x, y + 76, INK, 2)
    pts = [(15, 70), (65, 62), (115, 50), (160, 30), (205, 10)]
    add(f"<polyline points='{' '.join(f'{x + a},{y + b}' for a, b in pts)}' fill='none' stroke='{EPI}' stroke-width='3'/>")
    for a, b in pts:
        circle(x + a, y + b, 6, EPI)


# ------------------------------------------------------------------ canvas
add("<svg xmlns='http://www.w3.org/2000/svg' width='180mm' height='@HMM@mm' viewBox='0 0 1800 @H@'>")
add(f"<defs><marker id='ah' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='4' markerHeight='4' orient='auto'>"
    f"<path d='M0,0 L10,5 L0,10 Z' fill='{GREY}'/></marker></defs>")
add("<rect width='1800' height='@H@' fill='white'/>")

# ------------------------------------------------------------------ panel a
ya = 20
text(8, ya + 30, "a", FL, "bold")
BH = 440
rect(50, ya, 840, BH, PLASMA, 0.05, LINE, rx=14)
text(74, ya + 44, "Ambient plasma-cell RNA", weight="bold", fill=T_PLASMA)
# lysed plasma cell
circle(185, ya + 240, 78, PLASMA, 0.12, PLASMA, 3, dash="14 8")
circle(173, ya + 235, 28, PLASMA, 0.6)
text(185, ya + 362, "lysed plasma", anchor="middle", fill=T_PLASMA)
text(185, ya + 396, "cell", anchor="middle", fill=T_PLASMA)
for (wx, wy, c) in ((290, 180, PLASMA), (330, 235, PLASMA), (290, 285, MARK), (370, 320, PLASMA), (385, 165, MARK), (410, 270, PLASMA)):
    wave(wx, ya + wy, c)
line(485, ya + 240, 545, ya + 240, GREY, 4, head=True)
# droplet with epithelial cell
circle(710, ya + 240, 120, "white", 1, GREY, 3)
circle(710, ya + 250, 62, EPI, 0.22, EPI, 3)
circle(710, ya + 250, 24, EPI, 0.7)
for (wx, wy, c) in ((630, 170, PLASMA), (730, 158, PLASMA), (760, 330, MARK)):
    wave(wx, ya + wy, c)
text(710, ya + 396, "droplet", anchor="middle")
# intrinsic
rect(920, ya, 830, BH, EPI, 0.05, LINE, rx=14)
text(944, ya + 44, "Intrinsic Ig", weight="bold", fill=T_EPI)
circle(1335, ya + 245, 105, EPI, 0.18, EPI, 3)
circle(1335, ya + 245, 48, "white", 1, EPI, 2.5)
line(1302, ya + 245, 1368, ya + 245, GREY, 4)
rect(1320, ya + 236, 30, 18, PLASMA, 0.95)
for (wx, wy) in ((1370, 200), (1365, 285), (1265, 320)):
    wave(wx, ya + wy, PLASMA)
text(1335, ya + 396, "open Ig locus", anchor="middle")
yk = ya + BH + 46
wave(270, yk - 8, PLASMA); text(342, yk, "Ig transcript")
wave(560, yk - 8, MARK); text(632, yk, "plasma-marker transcript")

# ------------------------------------------------------------------ panel b
yb = yk + 60
text(8, yb + 34, "b", FL, "bold")
XT, XD, XA, XI = 50, 400, 720, 1255
RX = 285  # readout text offset from the column start
hy = yb
rect(XA - 15, hy, XI - XA - 10, 50, EPI, 0.14)
rect(XI - 15, hy, W - 10 - XI + 15, 50, TNK, 0.12)
text(XT, hy + 35, "Test", weight="bold"); text(XD, hy + 35, "Data", weight="bold")
text(XA, hy + 35, "Ambient plasma-cell RNA", weight="bold", fill=T_EPI)
text(XI, hy + 35, "Intrinsic Ig", weight="bold", fill=T_TNK)
IL = "<tspan font-style='italic'>L</tspan>"
ROWS = [
    (f"Plasma-marker ratio {IL}", "58 atlases, LuCA,|SCLC, CITE-seq",
     (lambda x, y: g_axis(x, y, 0), f"{IL} near 0"), (lambda x, y: g_axis(x, y, 3), f"{IL} above 2")),
    ("Repertoire|fingerprint", "58 atlases, SCLC,|CITE-seq",
     (lambda x, y: g_rep(x, y, True), "matches own|sample"), (lambda x, y: g_rep(x, y, False), "no match")),
    ("Plasma-cell load", "58 atlases, LuCA",
     (lambda x, y: g_slope(x, y, True), "rises with load"), (lambda x, y: g_slope(x, y, False), "flat")),
    ("Cells that cannot|make Ig", "T/NK cells, LuCA,|pooled blood",
     (lambda x, y: g_pair(x, y, [50, 48], [EPI, TNK], ["tumour", "T/NK"]), "equal in both"),
     (lambda x, y: g_pair(x, y, [50, 3], [EPI, TNK], ["tumour", "T/NK"]), "malignant|cells only")),
    ("Nucleus vs cell|suspensions", "58 atlases,|11 with nuclei",
     (lambda x, y: g_pair(x, y, [22, 52], ["#B6BCFD", EPI], ["cell", "nucleus"]), "higher in nuclei"),
     (lambda x, y: g_pair(x, y, [34, 34], ["#B6BCFD", EPI], ["cell", "nucleus"]), "no difference")),
    ("Plate vs droplet|libraries", "Tabula Sapiens,|LuCA",
     (lambda x, y: g_pair(x, y, [52, 4], [EPI, EPI], ["droplet", "plate"]), "lower in plate"),
     (lambda x, y: g_pair(x, y, [40, 40], [EPI, EPI], ["droplet", "plate"]), "equal")),
    ("Plasma-cell|doublets", "CITE-seq|antibody tags",
     (lambda x, y: g_pair(x, y, [52, 3], [PLASMA, EPI], ["plasma", "Ig-high"]), "no plasma-cell|protein"),
     (lambda x, y: g_pair(x, y, [52, 45], [PLASMA, EPI], ["plasma", "Ig-high"]), "if doublets:|protein excess")),
    ("Cultured|carcinoma lines", "RNA-seq, two|proteomic sets",
     (lambda x, y: g_pair(x, y, [52, 2], [PLASMA, EPI], ["myeloma", "carcinoma"]), "no Ig RNA"),
     (lambda x, y: g_pair(x, y, [52, 34], [PLASMA, EPI], ["myeloma", "carcinoma"]), "Ig RNA and|protein")),
    ("Tumours grown|in mice", "xenograft|scRNA-seq",
     (lambda x, y: g_pair(x, y, [40, 3], [MOUSE, EPI], ["mouse", "human"]), "host (mouse) Ig"),
     (lambda x, y: g_pair(x, y, [6, 46], [MOUSE, EPI], ["mouse", "human"]), "human Ig")),
    ("Ig locus chromatin", "DNase-seq lines,|tumour scATAC",
     (lambda x, y: g_track(x, y, False), "closed J-C"), (lambda x, y: g_track(x, y, True), "accessible J-C")),
    ("Sensitivity|(positive control)", "Ig added in silico",
     (lambda x, y: g_rise(x, y), "rises with|added Ig"), None),
]
RHb = 112
y0 = hy + 56
for k, (test, data, amb, intr) in enumerate(ROWS):
    y = y0 + k * RHb
    yc = y + RHb / 2
    if k % 2 == 0:
        rect(XT - 10, y, W - 10 - XT + 10, RHb, EMPTY, 0.55)
    lines(XT, yc, test, weight="bold")
    lines(XD, yc, data)
    for col, spec, c in ((XA, amb, T_EPI), (XI, intr, T_TNK)):
        if spec is None:
            continue
        spec[0](col, y + 12)
        lines(col + RX, yc, spec[1], fill=c)
yend = y0 + len(ROWS) * RHb
line(XT - 10, yend, W - 10, yend, INK, 2.5)
line(XT - 10, y0, W - 10, y0, INK, 2.5)

Hf = yend + 20
add("</svg>")
out = "\n".join(svg).replace("@HMM@", f"{Hf / 10:.1f}").replace("@H@", str(Hf))
os.makedirs(F, exist_ok=True)
p = os.path.join(F, "fig1_design.svg")
open(p, "w").write(out + "\n")
subprocess.run(["rsvg-convert", "-w", str(round(180 / 25.4 * 600)), "-b", "white", "-o", os.path.join(F, "fig1_design.png"), p], check=True)
subprocess.run(["rsvg-convert", "-f", "pdf", "-o", os.path.join(F, "fig1_design.pdf"), p], check=True)
print("wrote", p)
