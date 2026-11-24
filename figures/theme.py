"""Shared figure design system: print sizes in mm, type sizes in pt, semantic colours and plot primitives.

Plotly lays out in CSS pixels (96 per inch) and its PDF export maps 1 px to 0.75 pt, so sizes given here in mm and pt
come out at exactly that physical size in the PDF and SVG files."""
import math
import plotly.graph_objects as go
import plotly.io as pio
from plotly.subplots import make_subplots

pio.kaleido.scope.mathjax = None  # otherwise kaleido can bake a MathJax loading box into PDF output

PX_PER_MM = 96 / 25.4
FULL_MM = 180  # double-column width
ONEHALF_MM = 130  # 1.5-column width


def mm(x):
    return x * PX_PER_MM


def pt(x):
    return x / 0.75


FONT = "Arial, Helvetica, Liberation Sans, sans-serif"
SIZE_LETTER = pt(8.5)
SIZE_TITLE = pt(7)
SIZE_TICK = pt(6.5)
INK = "#222222"
REF = "#666666"
LINE = pt(0.75)

# semantic colours, one per cell class or source, shared by every figure (colour-blind safe, NPG and Okabe-Ito based)
COL = {
    "plasma": "#7B4F9E",
    "epi": "#3C5488",
    "tnk": "#D55E00",
    "fib": "#00A087",
    "endo": "#E69F00",
    "mye": "#4DBBD5",
    "B": "#A27FC0",
    "human": "#3C5488",
    "mouse": "#E69F00",
    "grey": "#999999",
    "light": "#D9D9D9",
    "band": "#ECEFF4",
}
CLASS_COL = {"Epi": COL["epi"], "Tnk": COL["tnk"], "Fib": COL["fib"], "Endo": COL["endo"], "Mye": COL["mye"]}
SERIES = ["#3C5488", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9"]  # unordered groups (patients, profiles)


def rgba(hex_, a):
    h = hex_.lstrip("#")
    return f"rgba({int(h[0:2], 16)},{int(h[2:4], 16)},{int(h[4:6], 16)},{a})"


def new(rows, cols, w_mm, h_mm, margin=(14, 3, 6, 12), **kw):
    """margin (left, right, top, bottom) in mm."""
    fig = make_subplots(rows=rows, cols=cols, **kw)
    l, r, t, b = (mm(x) for x in margin)
    fig.update_layout(
        width=mm(w_mm), height=mm(h_mm), margin=dict(l=l, r=r, t=t, b=b, autoexpand=False),
        template="simple_white", font=dict(family=FONT, size=SIZE_TICK, color=INK),
        showlegend=False, plot_bgcolor="white", paper_bgcolor="white",
        legend=dict(font=dict(size=SIZE_TICK), bgcolor="rgba(0,0,0,0)", itemwidth=30, tracegroupgap=0),
    )
    ax = dict(showline=True, linecolor=INK, linewidth=LINE, ticks="outside", tickwidth=LINE, ticklen=3, tickcolor=INK,
              mirror=False, showgrid=False, zeroline=False, title_font=dict(size=SIZE_TITLE), tickfont=dict(size=SIZE_TICK),
              title_standoff=4)
    fig.update_xaxes(**ax)
    fig.update_yaxes(**ax)
    return fig


def domain(fig, row, col):
    sp = fig.get_subplot(row, col)
    return sp.xaxis.domain, sp.yaxis.domain


def letters(fig, cells, dx_mm=11, dy_mm=3):
    """cells: list of (letter, row, col). The letter sits dx_mm left of the plot area and dy_mm above it, so letters of
    one column share x and letters of one row share y."""
    W = fig.layout.width - fig.layout.margin.l - fig.layout.margin.r
    H = fig.layout.height - fig.layout.margin.t - fig.layout.margin.b
    for s, r, c in cells:
        xd, yd = domain(fig, r, c)
        fig.add_annotation(text=f"<b>{s}</b>", xref="paper", yref="paper", x=xd[0] - mm(dx_mm) / W, y=yd[1] + mm(dy_mm) / H,
                           xanchor="left", yanchor="bottom", showarrow=False, font=dict(size=SIZE_LETTER, color="black"))


def title(fig, row, col, text, dy_mm=0.8):
    xd, yd = domain(fig, row, col)
    H = fig.layout.height - fig.layout.margin.t - fig.layout.margin.b
    fig.add_annotation(text=text, xref="paper", yref="paper", x=(xd[0] + xd[1]) / 2, y=yd[1] + mm(dy_mm) / H, xanchor="center",
                       yanchor="bottom", showarrow=False, font=dict(size=SIZE_TITLE))


def note(fig, row, col, text, x=0.02, y=0.98, xanchor="left", yanchor="top", color=INK, size=SIZE_TICK):
    sp = fig.get_subplot(row, col)
    xr = sp.xaxis.plotly_name.replace("axis", "")
    yr = sp.yaxis.plotly_name.replace("axis", "")
    fig.add_annotation(text=text, xref=f"{xr} domain", yref=f"{yr} domain", x=x, y=y, xanchor=xanchor, yanchor=yanchor,
                       showarrow=False, font=dict(size=size, color=color), align="left")


def label(fig, row, col, x, y, text, color=INK, xanchor="left", yanchor="middle", xshift=0, yshift=0, ax=None, ay=None):
    """Direct label at data coordinates, with an optional leader line from (x, y) to the text offset (ax, ay) in px."""
    fig.add_annotation(text=text, x=x, y=y, xanchor=xanchor, yanchor=yanchor, xshift=xshift, yshift=yshift,
                       showarrow=ax is not None, ax=ax or 0, ay=ay or 0, arrowhead=0, arrowwidth=LINE, arrowcolor=REF,
                       font=dict(size=SIZE_TICK, color=color), row=row, col=col)


def hband(fig, row, col, y0=-1, y1=1):
    fig.add_hrect(y0=y0, y1=y1, fillcolor=COL["band"], opacity=1, line_width=0, layer="below", row=row, col=col)


def hline(fig, row, col, y, dash="dash"):
    fig.add_hline(y=y, line_dash=dash, line_color=REF, line_width=LINE, layer="below", row=row, col=col)


def vline(fig, row, col, x, color=REF, dash="dash", width=LINE):
    fig.add_vline(x=x, line_dash=dash, line_color=color, line_width=width, row=row, col=col)


def jitter(n, half):
    """Deterministic, evenly spread offsets (golden-ratio sequence) in [-half, half]."""
    return [((i * 0.6180339887) % 1 - 0.5) * 2 * half for i in range(n)]


def quartiles(v):
    """Quartiles by linear interpolation (type 7)."""
    s = sorted(v)
    def q(p):
        h = (len(s) - 1) * p
        i = math.floor(h)
        return s[i] + (s[min(i + 1, len(s) - 1)] - s[i]) * (h - i)
    return q(0.25), q(0.5), q(0.75)


def box(fig, row, col, x, values, color, width=0.55, points=True, size=2.6, alpha=0.55, fill=0.12, name=None, legend=False):
    """Box (median, IQR, 1.5 IQR whiskers) at numeric position x, with the individual values as a jittered strip."""
    v = [y for y in values if y is not None and math.isfinite(y)]
    if not v:
        return v
    q1, med, q3 = quartiles(v)
    lo = min(y for y in v if y >= q1 - 1.5 * (q3 - q1))
    hi = max(y for y in v if y <= q3 + 1.5 * (q3 - q1))
    # Tukey box from precomputed statistics: whiskers end at the furthest value within 1.5 IQR
    fig.add_trace(go.Box(x=[x], q1=[q1], median=[med], q3=[q3], lowerfence=[lo], upperfence=[hi], width=width, boxpoints=False,
                         line=dict(color=color, width=LINE), fillcolor=rgba(color, fill), name=name or "", showlegend=legend,
                         whiskerwidth=0.5), row, col)
    if points and v:
        o = sorted(range(len(v)), key=lambda i: v[i])
        jx = jitter(len(v), width * 0.32)
        xs = [0.0] * len(v)
        for k, i in enumerate(o):
            xs[i] = x + jx[k]
        fig.add_trace(go.Scatter(x=xs, y=v, mode="markers", marker=dict(size=size, color=rgba(color, alpha), line_width=0),
                                 showlegend=False, hoverinfo="skip"), row, col)
    return v


def cats(fig, row, col, names, angle=0):
    fig.update_xaxes(tickvals=list(range(len(names))), ticktext=names, tickangle=angle, range=[-0.6, len(names) - 0.4], row=row, col=col)


def legend_top(fig, x=0, y=1.0, xref="paper", yanchor="bottom"):
    fig.update_layout(showlegend=True, legend=dict(orientation="h", x=x, y=y, xanchor="left", yanchor=yanchor, xref=xref))


def save(fig, out, name):
    fig.write_image(f"{out}/{name}.pdf")
    fig.write_image(f"{out}/{name}.svg")
    fig.write_image(f"{out}/{name}.png", scale=600 / 96)


def fmt_p(p):
    """P value as a x 10^b for annotations."""
    if p >= 0.001:
        return f"{p:.3f}".rstrip("0")
    e = math.floor(math.log10(p))
    return f"{p / 10 ** e:.1f} × 10<sup>{e}</sup>".replace("-", "−")


def m(x, f=".2f"):
    """Number with a typographic minus sign."""
    return format(x, f).replace("-", "−")


def p_short(p):
    e = math.floor(math.log10(p))
    return f"{p / 10 ** e:.0f}×10<sup>{e}</sup>".replace("-", "−")
