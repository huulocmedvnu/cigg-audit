"""Figure 1: study design, hand-written SVG exported to PNG (600 dpi) and PDF.
a: the two sources of Ig transcripts in a droplet with a non-B cell. b: each test with its data and a pictogram of
the readout expected under each source. Marks are schematic. Canvas units: 10 per mm, 180 mm wide.
Usage: python3 fig1_design.py OUT_DIR"""
import math, os, subprocess, sys

F = sys.argv[1]
W = 1800
INK, GREY, LINE, EMPTY = "#111111", "#8C96A8", "#DCE1EA", "#EEF0F4"
BLUE, RED, GREEN, PURPLE, ORANGE, CYAN, MOUSE = "#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A", "#19D3F3", "#FFA15A"
PLASMA, EPI, TNK, MARK = PURPLE, BLUE, RED, ORANGE
FONT = "Arial, Helvetica, sans-serif"
svg = []
add = svg.append


def text(x, y, s, size=25, weight="normal", anchor="start", fill=INK, style="normal"):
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


def wave(x, y, col, n=4, a=7, w=3.5):
    d = f"M{x:.1f},{y:.1f} " + " ".join(f"q{7.5:.1f},{-a if i % 2 == 0 else a} 15,0" for i in range(n))
    add(f"<path d='{d}' fill='none' stroke='{col}' stroke-width='{w}' stroke-linecap='round'/>")


def bars(x, y0, hs, cols, w=30, gap=36, labs=None, lab_size=18):
    for i, (h, c) in enumerate(zip(hs, cols)):
        rect(x + i * (w + gap), y0 - max(h, 2), w, max(h, 2), c, 0.9)
        if labs:
            text(x + i * (w + gap) + w / 2, y0 + 22, labs[i], lab_size, anchor="middle")
    line(x - 6, y0, x + len(hs) * (w + gap) - gap + 6, y0, INK, 2)


# ------------------------------------------------------------------ glyphs for panel b (each ~150 x 70, origin top-left)
def g_axis(x, y, v):
    lo, hi, w = -2, 4, 150
    sx = lambda t: x + (t - lo) / (hi - lo) * w
    rect(sx(-1), y + 18, sx(1) - sx(-1), 26, EPI, 0.18)
    rect(sx(2), y + 18, sx(4) - sx(2), 26, TNK, 0.16)
    line(x, y + 44, x + w, y + 44, INK, 2)
    for t in (0, 2):
        line(sx(t), y + 44, sx(t), y + 51, INK, 2)
        text(sx(t), y + 70, str(t), 18, anchor="middle")
    circle(sx(v), y + 31, 8, EPI if v < 2 else TNK)


def g_rep(x, y, same):
    a = [0.9, 0.3, 0.6, 0.2, 0.8]
    b = a if same else [0.2, 0.8, 0.3, 0.9, 0.25]
    for k, (v, col) in enumerate(((a, EPI), (b, PLASMA))):
        for i, h in enumerate(v):
            rect(x + k * 82 + i * 13, y + 56 - h * 46, 10, h * 46, col, 0.9)
        line(x + k * 82 - 3, y + 56, x + k * 82 + 66, y + 56, INK, 2)
    text(x + 74, y + 40, "≈" if same else "≠", 26, "bold", "middle")


def g_slope(x, y, s):
    line(x, y + 62, x + 140, y + 62, INK, 2); line(x, y + 4, x, y + 62, INK, 2)
    pts = [(15, 0.1), (45, 0.35), (75, 0.5), (105, 0.75), (130, 0.9)]
    for px, f in pts:
        yy = y + 54 - (f * 44 if s else 22 + (0.08 if px % 2 else -0.08) * 44)
        circle(x + px, yy, 5, EPI, 0.85)
    line(x + 10, y + 54 - (0.05 * 44 if s else 22), x + 135, y + 54 - (0.95 * 44 if s else 22), INK, 2.5)


def g_cells(x, y, equal):
    bars(x + 20, y + 56, [44, 42 if equal else 3], [EPI, TNK], labs=["tumour", "T/NK"])


def g_pair(x, y, hs, cols, labs, gap=36):
    bars(x + 20 - (gap - 36) / 2, y + 56, hs, cols, labs=labs, gap=gap)


def g_track(x, y, peak):
    pts = []
    for i in range(41):
        t = i / 40
        h = 3 + (36 * math.exp(-((t - 0.5) / 0.07) ** 2) if peak else 0)
        pts.append(f"{x + t * 140:.1f},{y + 56 - h:.1f}")
    rect(x + 52, y + 8, 36, 48, LINE, 0.6)
    add(f"<polyline points='{' '.join(pts)}' fill='none' stroke='{EPI}' stroke-width='3'/>")
    line(x, y + 56, x + 140, y + 56, INK, 2)
    text(x + 70, y + 76, "J-C", 18, anchor="middle")


def g_rise(x, y):
    line(x, y + 62, x + 140, y + 62, INK, 2); line(x, y + 4, x, y + 62, INK, 2)
    pts = [(10, 56), (45, 50), (80, 40), (110, 24), (135, 8)]
    add(f"<polyline points='{' '.join(f'{x + a},{y + b}' for a, b in pts)}' fill='none' stroke='{EPI}' stroke-width='3'/>")
    for a, b in pts:
        circle(x + a, y + b, 5, EPI)


# ------------------------------------------------------------------ canvas
add("<svg xmlns='http://www.w3.org/2000/svg' width='180mm' height='@HMM@mm' viewBox='0 0 1800 @H@'>")
add(f"<defs><marker id='ah' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='4' markerHeight='4' orient='auto'>"
    f"<path d='M0,0 L10,5 L0,10 Z' fill='{GREY}'/></marker></defs>")
add("<rect width='1800' height='@H@' fill='white'/>")

# ------------------------------------------------------------------ panel a
text(10, 40, "a", 34, "bold")
text(50, 40, "Two sources of Ig transcripts in a droplet that contains a non-B cell", 28, "bold")
ya = 60
rect(50, ya, 850, 380, PLASMA, 0.05, LINE, rx=14)
text(74, ya + 42, "Ambient plasma-cell RNA", 27, "bold", fill=PLASMA)
text(74, ya + 76, "cell-free RNA of the same suspension", 24)
# lysed plasma cell
circle(190, ya + 210, 78, PLASMA, 0.12, PLASMA, 3, dash="14 8")
circle(178, ya + 205, 28, PLASMA, 0.6)
text(190, ya + 330, "lysed plasma cell", 24, anchor="middle", fill=PLASMA)
for (wx, wy, c) in ((300, 150, PLASMA), (340, 205, PLASMA), (300, 255, MARK), (380, 290, PLASMA), (395, 135, MARK), (420, 240, PLASMA)):
    wave(wx, ya + wy, c)
line(500, ya + 210, 560, ya + 210, GREY, 4, head=True)
# droplet with epithelial cell
circle(720, ya + 210, 120, "white", 1, GREY, 3)
circle(720, ya + 220, 62, EPI, 0.22, EPI, 3)
circle(720, ya + 220, 24, EPI, 0.7)
for (wx, wy, c) in ((640, 140, PLASMA), (740, 128, PLASMA), (770, 300, MARK)):
    wave(wx, ya + wy, c)
text(720, ya + 362, "droplet with an epithelial cell", 24, anchor="middle")
# intrinsic
rect(930, ya, 820, 380, EPI, 0.05, LINE, rx=14)
text(954, ya + 42, "Ig made by the non-B cell", 27, "bold", fill=EPI)
text(954, ya + 76, "transcribed from its own Ig locus", 24)
circle(1120, ya + 215, 110, EPI, 0.18, EPI, 3)
circle(1120, ya + 215, 50, "white", 1, EPI, 2.5)
line(1085, ya + 215, 1155, ya + 215, GREY, 4)
rect(1105, ya + 206, 30, 18, PLASMA, 0.95)
for (wx, wy) in ((1185, 170), (1180, 255), (1050, 290)):
    wave(wx, ya + wy, PLASMA)
text(1120, ya + 362, "open Ig locus", 24, anchor="middle")
text(1290, ya + 140, "Expected marks", 25, "bold")
for i, s in enumerate(("Ig without plasma-marker RNA", "repertoire of its own", "independent of plasma-cell load",
                       "Ig in cultured lines and xenografts", "accessible Ig J-C elements")):
    text(1290, ya + 178 + i * 32, s, 23)
wave(600, ya + 420, PLASMA); text(672, ya + 428, "Ig transcript", 24)
wave(880, ya + 420, MARK); text(952, ya + 428, "plasma-marker transcript (JCHAIN, MZB1, DERL3, TNFRSF17)", 24)

# ------------------------------------------------------------------ panel b
yb = ya + 490
text(10, yb, "b", 34, "bold")
text(50, yb, "Tests, data and the readout expected under each source", 28, "bold")
XT, XD, XA, XI = 50, 420, 790, 1290
hy = yb + 30
rect(XA - 20, hy, 490, 46, EPI, 0.14)
rect(XI - 20, hy, 480, 46, TNK, 0.12)
text(XT, hy + 32, "Test", 24, "bold"); text(XD, hy + 32, "Data", 24, "bold")
text(XA, hy + 32, "Ambient plasma-cell RNA", 24, "bold", fill=EPI)
text(XI, hy + 32, "Intrinsic Ig", 24, "bold", fill=TNK)
ROWS = [
    ("Plasma-marker ratio <tspan font-style='italic'>L</tspan>", "74 atlases, LuCA, SCLC, CITE-seq",
     (lambda x, y: g_axis(x, y, 0), "<tspan font-style='italic'>L</tspan> near 0"), (lambda x, y: g_axis(x, y, 3), "<tspan font-style='italic'>L</tspan> above 2")),
    ("Repertoire fingerprint", "74 atlases, SCLC, CITE-seq",
     (lambda x, y: g_rep(x, y, True), "matches own sample"), (lambda x, y: g_rep(x, y, False), "no match")),
    ("Plasma-cell load", "74 atlases, LuCA",
     (lambda x, y: g_slope(x, y, True), "rises with load"), (lambda x, y: g_slope(x, y, False), "flat")),
    ("Cells that cannot make Ig", "T/NK cells, LuCA, pooled blood",
     (lambda x, y: g_cells(x, y, True), "equal in both"), (lambda x, y: g_cells(x, y, False), "malignant cells only")),
    ("Nucleus vs cell suspensions", "11 nucleus, 63 cell atlases",
     (lambda x, y: g_pair(x, y, [20, 46], ["#B6BCFD", EPI], ["cell", "nucleus"], gap=50), "higher in nuclei"),
     (lambda x, y: g_pair(x, y, [30, 30], ["#B6BCFD", EPI], ["cell", "nucleus"], gap=50), "no difference")),
    ("Plate vs droplet libraries", "Tabula Sapiens, LuCA",
     (lambda x, y: g_pair(x, y, [46, 4], [EPI, EPI], ["droplet", "plate"], gap=50), "lower in plate"),
     (lambda x, y: g_pair(x, y, [36, 36], [EPI, EPI], ["droplet", "plate"], gap=50), "equal")),
    ("Plasma-cell doublets", "CITE-seq antibody tags",
     (lambda x, y: g_pair(x, y, [46, 3], [PLASMA, EPI], ["plasma", "Ig-high"], gap=56), "no CD38 excess"),
     (lambda x, y: g_pair(x, y, [46, 40], [PLASMA, EPI], ["plasma", "Ig-high"], gap=56), "if doublets: CD38")),
    ("Cultured carcinoma lines", "RNA-seq, two proteomic sets",
     (lambda x, y: g_pair(x, y, [46, 2], [PLASMA, EPI], ["myeloma", "carcinoma"], gap=62), "no Ig RNA"),
     (lambda x, y: g_pair(x, y, [46, 30], [PLASMA, EPI], ["myeloma", "carcinoma"], gap=62), "Ig RNA and protein")),
    ("Tumours grown in mice", "xenograft scRNA-seq",
     (lambda x, y: g_pair(x, y, [36, 3], [MOUSE, EPI], ["mouse", "human"]), "host (mouse) Ig"),
     (lambda x, y: g_pair(x, y, [6, 40], [MOUSE, EPI], ["mouse", "human"]), "human Ig")),
    ("Ig locus chromatin", "DNase-seq lines, tumour scATAC",
     (lambda x, y: g_track(x, y, False), "closed J-C"), (lambda x, y: g_track(x, y, True), "accessible J-C")),
    ("Sensitivity (positive control)", "Ig added in silico",
     (lambda x, y: g_rise(x, y), "<tspan font-style='italic'>L</tspan> rises with added Ig"), None),
]
RHb = 104
y0 = hy + 56
for k, (test, data, amb, intr) in enumerate(ROWS):
    y = y0 + k * RHb
    if k % 2 == 0:
        rect(XT - 10, y, W - 50 - XT + 10, RHb, EMPTY, 0.55)
    text(XT, y + 58, test, 24, "bold")
    text(XD, y + 58, data, 23)
    for col, spec, c in ((XA, amb, EPI), (XI, intr, TNK)):
        if spec is None:
            text(col, y + 58, "calibrates the first three tests", 23, style="italic")
            continue
        spec[0](col, y + 16)
        text(col + 180, y + 58, spec[1], 23, fill=c)
yend = y0 + len(ROWS) * RHb
line(XT - 10, yend, W - 40, yend, INK, 2.5)
line(XT - 10, y0, W - 40, y0, INK, 2.5)

Hf = yend + 20
add("</svg>")
out = "\n".join(svg).replace("@HMM@", f"{Hf / 10:.1f}").replace("@H@", str(Hf))
os.makedirs(F, exist_ok=True)
p = os.path.join(F, "fig1_design.svg")
open(p, "w").write(out + "\n")
subprocess.run(["rsvg-convert", "-w", str(round(180 / 25.4 * 600)), "-b", "white", "-o", os.path.join(F, "fig1_design.png"), p], check=True)
subprocess.run(["rsvg-convert", "-f", "pdf", "-o", os.path.join(F, "fig1_design.pdf"), p], check=True)
print("wrote", p)
