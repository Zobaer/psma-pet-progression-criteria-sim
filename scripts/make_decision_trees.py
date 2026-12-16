"""Figures 1-3 of the manuscript: PCWG4, RECIP 1.0 and PPP progression logic on PSMA-PET
(decision trees of the three criteria; no simulated data are used).

Usage:  python scripts/make_decision_trees.py [output_folder]   (default: figures/)
Writes Figure1_PCWG4_decision_tree.png, Figure2_RECIP1_decision_tree.png and
Figure3_PPP_decision_tree.png at 600 dpi. Text is 10.5 pt when a figure is inserted at its saved size.
Uses Liberation Sans (metrically identical to Arial); falls back to Arial or the default sans-serif font.
"""
import sys
from pathlib import Path as FPath

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle, FancyArrowPatch
from matplotlib.path import Path

OUT = FPath(sys.argv[1]) if len(sys.argv) > 1 else FPath(__file__).resolve().parent.parent / "figures"
OUT.mkdir(parents=True, exist_ok=True)
_names = {f.name for f in font_manager.fontManager.ttflist}
FONT = next((f for f in ("Liberation Sans", "Arial", "Helvetica") if f in _names), "sans-serif")
plt.rcParams.update({"font.family": FONT, "savefig.bbox": "tight", "savefig.pad_inches": 0.04})

LINE = "#156082"
FILL = dict(start="#F4F5F6", proc="#D8D8D8", pd="#FFBDBD", npd="#B3E5A1", yellow="#FFFFAE",
            orange="#FFD697", purple="#D7AEFF", pink="#FFAEFF")
LS, LW, ALW = 1.15, 1.0, 1.2          # line spacing, shape outline width, arrow width (pt)
FS, FSN = 10.5, 9                     # text size, note size (pt)
VG, VGL, HG = 0.30, 0.48, 0.48        # gaps (in): plain arrow, labelled vertical arrow, labelled horizontal arrow
HEAD = 0.55 * 15 / 72                 # arrowhead length (in)
R = 0.13                              # corner radius of start/end boxes (in)

_mfig = plt.figure(figsize=(4, 4), dpi=100)
_rend = _mfig.canvas.get_renderer()


def tsize(text, fs, bold=False):
    t = _mfig.text(0.5, 0.5, text, fontsize=fs, fontweight="bold" if bold else "normal",
                   linespacing=LS, ha="center", va="center", multialignment="center")
    bb = t.get_window_extent(renderer=_rend)
    t.remove()
    return bb.width / 100, bb.height / 100


class Node:
    def __init__(s, kind, text, fill, fs, bold=False):
        s.kind, s.text, s.fill, s.fs, s.bold = kind, text, fill, fs, bold
        s.cx = s.cy = None
        if kind == "start":
            w1, h1 = tsize(text[0], fs, True)
            w2, h2 = tsize(text[1], fs)
            s.h1, s.h2 = h1, h2
            tw, th = max(w1, w2), h1 + h2
            s.h = th + 0.18
            s.w = tw + 0.40
        elif kind == "term":
            tw, th = tsize(text, fs, bold)
            s.h = max(th + 0.20, 0.46)
            s.w = tw + 0.40
        elif kind == "proc":
            tw, th = tsize(text, fs, bold)
            s.w, s.h = tw + 0.34, th + 0.22

    top = property(lambda s: (s.cx, s.cy + s.h / 2))
    bottom = property(lambda s: (s.cx, s.cy - s.h / 2))
    left = property(lambda s: (s.cx - s.w / 2, s.cy))
    right = property(lambda s: (s.cx + s.w / 2, s.cy))


def diamond(lines, fill, fs, H, K=0.92):
    """Narrowest diamond of height H in which every text line fits."""
    pitch, v = fs * LS / 72, 0.45 * fs / 72
    ws = [tsize(l, fs)[0] for l in lines]
    n = len(lines)
    ys = [((n - 1) / 2 - i) * pitch for i in range(n)]
    den = [K - (abs(y) + v) / (H / 2) for y in ys]
    nd = Node("diam", "\n".join(lines), fill, fs)
    nd.w, nd.h = 2 * max(w / 2 / d for w, d in zip(ws, den)), H
    return nd


def draw_node(ax, n):
    x0, y0 = n.cx - n.w / 2, n.cy - n.h / 2
    if n.kind == "proc":
        p = Rectangle((x0, y0), n.w, n.h, fc=n.fill, ec=LINE, lw=LW)
    elif n.kind in ("term", "start"):
        p = FancyBboxPatch((x0, y0), n.w, n.h, boxstyle=f"round,pad=0,rounding_size={R}",
                           fc=n.fill, ec=LINE, lw=LW)
    else:
        p = Polygon([(n.cx, y0 + n.h), (n.cx + n.w / 2, n.cy), (n.cx, y0), (n.cx - n.w / 2, n.cy)],
                    closed=True, fc=n.fill, ec=LINE, lw=LW, joinstyle="miter")
    ax.add_patch(p)
    if n.kind == "start":
        tot = n.h1 + n.h2
        ax.text(n.cx, n.cy + tot / 2 - n.h1 / 2, n.text[0], fontsize=n.fs, fontweight="bold", ha="center", va="center")
        ax.text(n.cx, n.cy - tot / 2 + n.h2 / 2, n.text[1], fontsize=n.fs, ha="center", va="center",
                linespacing=LS, multialignment="center")
    else:
        ax.text(n.cx, n.cy, n.text, fontsize=n.fs, fontweight="bold" if n.bold else "normal",
                ha="center", va="center", linespacing=LS, multialignment="center")


def edge(ax, pts, label=None, seg=0):
    ax.add_patch(FancyArrowPatch(path=Path(pts), arrowstyle="-|>,head_length=0.55,head_width=0.28",
                                 mutation_scale=15, lw=ALW, color=LINE, joinstyle="miter", capstyle="butt", zorder=3))
    if label:
        (x0, y0), (x1, y1) = pts[seg], pts[seg + 1]
        L = ((x1 - x0) ** 2 + (y1 - y0) ** 2) ** 0.5
        d = (L - HEAD) / 2 if seg == len(pts) - 2 else L / 2      # centre the label on the line, clear of the head
        ax.text(x0 + (x1 - x0) * d / L, y0 + (y1 - y0) * d / L, label, fontsize=FS, ha="center", va="center",
                zorder=5, bbox=dict(boxstyle="square,pad=0.12", fc="white", ec="none"))


def render(nodes, edges_fn, fname, extra=None, m=0.05):
    xs0 = min(n.cx - n.w / 2 for n in nodes); xs1 = max(n.cx + n.w / 2 for n in nodes)
    ys0 = min(n.cy - n.h / 2 for n in nodes); ys1 = max(n.cy + n.h / 2 for n in nodes)
    W, H = xs1 - xs0 + 2 * m, ys1 - ys0 + 2 * m
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(xs0 - m, xs1 + m); ax.set_ylim(ys0 - m, ys1 + m); ax.axis("off")
    for n in nodes:
        draw_node(ax, n)
    edges_fn(ax)
    if extra:
        extra(ax)
    fig.savefig(OUT / fname, dpi=600)
    plt.close(fig)
    print("wrote", OUT / fname)


# ===================== Figure 1: PCWG4 =====================
st = Node("start", ("Start", "(PSMA-PET baseline imaging)"), FILL["start"], FS)
fu = Node("proc", "PSMA-PET follow-up\nassessment", FILL["proc"], FS)
d1 = diamond(["≥1 new", "non-pulmonary", "visceral lesions?", "OR", ">5 new lesions?"], "#C1E4F5", FS, H=1.62)
d2 = diamond(["2–5 new lesions?"], FILL["yellow"], FS, H=0.95)
rp = Node("proc", "Repeat PSMA-PET\n≥6 weeks later", FILL["proc"], FS)
d3 = diamond(["Are ≥2 of the", "new lesions", "confirmed?"], FILL["orange"], FS, H=0.95)
d2.w = d3.w = max(d2.w, d3.w)
pd = Node("term", "Progressive disease\n(PD)", FILL["pd"], FS, bold=True)
npd = Node("term", "Non-progressive disease\n(Non-PD)", FILL["npd"], FS, bold=True)
fu.w = rp.w = max(fu.w, rp.w)
xL = max(d1.w, st.w, npd.w) / 2
for n in (st, fu, d1, d2, npd):
    n.cx = xL
st.cy = -st.h / 2
fu.cy = st.cy - st.h / 2 - VG - fu.h / 2
d1.cy = fu.cy - fu.h / 2 - VG - d1.h / 2
d2.cy = d1.cy - d1.h / 2 - VGL - d2.h / 2
rp.cy = d2.cy; rp.cx = xL + d2.w / 2 + HG + rp.w / 2
d3.cx = rp.cx; d3.cy = rp.cy - rp.h / 2 - VG - d3.h / 2
npd.cy = min(d3.cy - d3.h / 2 - 0.28, d2.cy - d2.h / 2 - VGL - npd.h / 2)
xc = d3.cx + d3.w / 2 + 0.28
pd.cy = d1.cy
pd.cx = max(xL + d1.w / 2 + HG + pd.w / 2, xc + R + 0.08 - pd.w / 2)


def e1(ax):
    edge(ax, [st.bottom, fu.top]); edge(ax, [fu.bottom, d1.top])
    edge(ax, [d1.right, pd.left], "Yes"); edge(ax, [d1.bottom, d2.top], "No")
    edge(ax, [d2.right, rp.left], "Yes"); edge(ax, [d2.bottom, npd.top], "No")
    edge(ax, [rp.bottom, d3.top])
    edge(ax, [d3.right, (xc, d3.cy), (xc, pd.cy - pd.h / 2)], "Yes", seg=1)
    edge(ax, [d3.bottom, (d3.cx, npd.cy), npd.right], "No", seg=1)


render([st, fu, d1, d2, rp, d3, pd, npd], e1, "Figure1_PCWG4_decision_tree.png")

# ===================== Figure 2: RECIP 1.0 =====================
st2 = Node("start", ("Start", "(PSMA-PET baseline\nimaging)"), FILL["start"], FS)
fu2 = Node("proc", "PSMA-PET follow-up\nassessment", FILL["proc"], FS)
r1 = diamond(["≥1 new lesion?", "AND", "Total PSMA Tumor Volume", "increase ≥20%", "from baseline?"], "#BFEAFA", FS, H=1.62)
pd2 = Node("term", "Progressive disease\n(PD)", FILL["pd"], FS, bold=True)
npd2 = Node("term", "Non-progressive disease\n(Non-PD)", FILL["npd"], FS, bold=True)
xL = max(r1.w, npd2.w) / 2
for n in (st2, fu2, r1, npd2):
    n.cx = xL
st2.cy = -st2.h / 2
fu2.cy = st2.cy - st2.h / 2 - VG - fu2.h / 2
r1.cy = fu2.cy - fu2.h / 2 - VG - r1.h / 2
npd2.cy = r1.cy - r1.h / 2 - VGL - npd2.h / 2
pd2.cy = r1.cy; pd2.cx = xL + r1.w / 2 + HG + pd2.w / 2


def e2(ax):
    edge(ax, [st2.bottom, fu2.top]); edge(ax, [fu2.bottom, r1.top])
    edge(ax, [r1.right, pd2.left], "Yes"); edge(ax, [r1.bottom, npd2.top], "No")


render([st2, fu2, r1, pd2, npd2], e2, "Figure2_RECIP1_decision_tree.png")

# ===================== Figure 3: PPP =====================
st3 = Node("start", ("Start", "(PSMA-PET baseline\nimaging)"), FILL["start"], FS)
fu3 = Node("proc", "PSMA-PET follow-up\nassessment", FILL["proc"], FS)
pa = diamond(["≥2 new distant", "lesions?"], "#A2D7F0", FS, H=0.85)
pb = diamond(["1 new distant", "lesion with consistent", "clinical / lab data?"], FILL["orange"], FS, H=1.25)
pc = diamond(["≥30% lesion size", "or uptake increase with", "consistent clinical /", "lab data?"], FILL["purple"], FS, H=1.55)
pk = diamond(["Confirmed by", "biopsy or correlative", "imaging within", "3 months?"], FILL["pink"], FS, H=1.55)
PDT = [Node("term", f"Progressive\ndisease (PD)\n(Criterion {c})", FILL["pd"], FS, bold=True) for c in "ABC"]
npd3 = Node("term", "Non-progressive\ndisease (Non-PD)", FILL["npd"], FS, bold=True)
inc = Node("term", "Inconclusive /\npending confirmation", FILL["yellow"], FS, bold=True)
note_txt = "(Confirmation by biopsy or\ncorrelative imaging within\n3 months recommended)"
nw, nh = tsize(note_txt, FSN)
wpd = max(t.w for t in PDT)
for t in PDT:
    t.w = wpd
xL = max(pa.w, pb.w, pc.w, st3.w, fu3.w, npd3.w) / 2
for n in (st3, fu3, pa, pb, pc, npd3):
    n.cx = xL
st3.cy = -st3.h / 2
fu3.cy = st3.cy - st3.h / 2 - VG - fu3.h / 2
pa.cy = fu3.cy - fu3.h / 2 - VG - pa.h / 2
pb.cy = pa.cy - pa.h / 2 - VGL - pb.h / 2
pc.cy = pb.cy - pb.h / 2 - VGL - pc.h / 2
pk.cy = pc.cy; pk.cx = xL + pc.w / 2 + HG + pk.w / 2
xR = max(pk.cx + pk.w / 2 + HG + wpd / 2, pk.cx + nw / 2 - wpd / 2)
for t, d in zip(PDT, (pa, pb, pc)):
    t.cx, t.cy = xR, d.cy
need = PDT[1].cy - PDT[1].h / 2 - 0.08 - nh - 0.12 - PDT[2].h / 2      # keep the note under PD(B) clear of PD(C)
if PDT[2].cy > need:
    shift = PDT[2].cy - need
    pc.cy -= shift; pk.cy -= shift; PDT[2].cy -= shift
npd3.cy = inc.cy = min(pc.cy - pc.h / 2, pk.cy - pk.h / 2) - VGL - npd3.h / 2
inc.cx = pk.cx


def e3(ax):
    edge(ax, [st3.bottom, fu3.top]); edge(ax, [fu3.bottom, pa.top])
    edge(ax, [pa.right, PDT[0].left], "Yes"); edge(ax, [pa.bottom, pb.top], "No")
    edge(ax, [pb.right, PDT[1].left], "Yes"); edge(ax, [pb.bottom, pc.top], "No")
    edge(ax, [pc.right, pk.left], "Yes"); edge(ax, [pk.right, PDT[2].left], "Yes")
    edge(ax, [pc.bottom, npd3.top], "No"); edge(ax, [pk.bottom, inc.top], "No")


def x3(ax):
    ax.text(PDT[1].cx, PDT[1].cy - PDT[1].h / 2 - 0.08, note_txt, fontsize=FSN, ha="center", va="top", linespacing=LS)


render([st3, fu3, pa, pb, pc, pk, npd3, inc] + PDT, e3, "Figure3_PPP_decision_tree.png", extra=x3)
plt.close(_mfig)
