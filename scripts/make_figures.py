"""Figures 4 and 5 of the manuscript, drawn from the tables in outputs/.

Figure 4: progression rates (A) and Cohen's kappa for each pair of criteria (B) under the 0%,
50% and 100% confirmation scenarios. Points are base-case values (run_main.py); horizontal bars
are 95% uncertainty intervals, the 2.5th and 97.5th percentiles across the 1,000 iterations of the
probabilistic sensitivity analysis (run_sensitivity.py). Background bands in B are the Landis-Koch
agreement categories.

Figure 5: patients classified as PD by one criterion but not the other (0% confirmed), divided by
the rule of the second criterion that withheld PD (outputs/discordance_by_rule.csv).

Writes figures/Figure4_rates_kappa_forest.png and figures/Figure5_discordance_sources.png at 600 dpi.

Usage:  python scripts/make_figures.py   (after run_main.py and run_sensitivity.py)
"""
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "outputs")
FIG = os.path.join(ROOT, "figures")
os.makedirs(FIG, exist_ok=True)

# Text 9 pt (labels), 8 pt (legend, annotations), 7 pt (ticks) at the saved size; DejaVu Sans,
# matplotlib's default sans-serif font, so the figures look the same on every system.
plt.rcParams.update({
    "font.family": "sans-serif", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.linewidth": 0.6, "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.size": 3, "ytick.major.size": 3, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False, "legend.frameon": False,
    "figure.dpi": 200, "savefig.dpi": 600, "savefig.bbox": "tight", "axes.titleweight": "normal",
    "axes.titlelocation": "left", "axes.labelweight": "normal", "lines.linewidth": 1.5,
    "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
})

base = pd.read_csv(os.path.join(OUT, "rates_concordance_by_scenario.csv"), index_col="scenario")
summ = pd.read_csv(os.path.join(OUT, "sensitivity_summary.csv"), index_col=0)
TAG = {"0%": "conf0", "50%": "conf50", "100%": "conf100"}


def ui(metric, s):
    return tuple(summ.loc[f"{metric}_{TAG[s]}", ["p2.5", "p97.5"]])


def panel_letter(ax, letter, dx, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom", ha="left")


# ---------------------------------------------------------------- Figure 4
STYLE = {"0%": dict(marker="o", mfc="white", mec="#2171B5", color="#2171B5"),
         "50%": dict(marker="s", mfc="#4292C6", mec="#08519C", color="#4292C6"),
         "100%": dict(marker="D", mfc="#08306B", mec="#08306B", color="#08306B")}
NOCONF = dict(marker="o", mfc="#6B6B6B", mec="#6B6B6B", color="#6B6B6B")
LABEL = {"0%": "0% confirmed", "50%": "50% confirmed", "100%": "100% confirmed"}


def draw_rows(ax, groups, getter, x_head):
    y, yt, yl = 0.0, [], []
    for gname, scens in groups:
        ax.text(x_head, y, gname, ha="left", va="center", fontsize=9, fontweight="bold")
        y -= 1.0
        for s in scens:
            pt, lo, hi = getter(gname, s)
            st = STYLE[s] if s else NOCONF
            ax.plot([lo, hi], [y, y], color=st["color"], lw=1.3, solid_capstyle="butt", zorder=2)
            for xx in (lo, hi):
                ax.plot([xx, xx], [y - .18, y + .18], color=st["color"], lw=1.0, zorder=2)
            ax.plot(pt, y, marker=st["marker"], ms=5.5, mfc=st["mfc"], mec=st["mec"], mew=1.2, ls="none", zorder=3)
            yt.append(y)
            yl.append(LABEL[s] if s else "No confirmation step")
            y -= 1.0
        y -= 0.35
    ax.set_yticks(yt)
    ax.set_yticklabels(yl)
    ax.set_ylim(y + 0.75, 0.6)
    ax.tick_params(axis="y", length=0)


# RECIP 1.0 has no confirmation step, so it is shown once.
crit = [("PCWG4", "PCWG4", ["0%", "50%", "100%"]), ("RECIP 1.0", "RECIP", [None]),
        ("PPP", "PPP", ["0%", "50%", "100%"])]
key = {g: k for g, k, _ in crit}


def get_rate(g, s):
    s2 = s or "0%"
    lo, hi = ui(f"rate_{key[g]}", s2)
    return 100 * base.loc[s2, f"rate_{key[g]}"], 100 * lo, 100 * hi


pairs = [("PCWG4 vs RECIP 1.0", ("PCWG4", "RECIP")), ("PCWG4 vs PPP", ("PCWG4", "PPP")),
         ("RECIP 1.0 vs PPP", ("RECIP", "PPP"))]
pk = dict(pairs)


def get_kappa(g, s):
    a, b = pk[g]
    lo, hi = ui(f"kappa_{a}_{b}", s)
    return base.loc[s, f"kappa_{a}_{b}"], lo, hi


zones = [(0.0, 0.2, "Slight"), (0.2, 0.4, "Fair"), (0.4, 0.6, "Moderate"), (0.6, 0.8, "Substantial"),
         (0.8, 1.0, "Almost perfect")]

fig, (axA, axB) = plt.subplots(2, 1, figsize=(6.5, 6.8), gridspec_kw=dict(height_ratios=[10.0, 12.0], hspace=0.32))
draw_rows(axA, [(g, sc) for g, _, sc in crit], get_rate, x_head=0.8)
axA.set_xlim(0, 80)
axA.grid(axis="x", color="#E6E6E6", lw=0.6, zorder=0)
axA.set_axisbelow(True)
axA.set_xlabel("Patients classified as progressive disease (%)")
for i, (a, b, lab) in enumerate(zones):
    axB.axvspan(a, b, color="#F2F2F2" if i % 2 else "#FFFFFF", zorder=0, lw=0)
for xv in (0.2, 0.4, 0.6, 0.8):
    axB.axvline(xv, color="#BDBDBD", lw=0.6, zorder=1)
draw_rows(axB, [(g, ["0%", "50%", "100%"]) for g, _ in pairs], get_kappa, x_head=0.01)
top = axB.get_ylim()[1]
for a, b, lab in zones:
    axB.text((a + b) / 2, top + 0.2, lab, ha="center", va="bottom", fontsize=7, color="#000000")
axB.set_xlim(0, 1)
axB.set_xticks(np.arange(0, 1.01, 0.2))
axB.set_xlabel("Cohen's kappa")
panel_letter(axA, "A", dx=-0.21)
panel_letter(axB, "B", dx=-0.21, dy=1.07)
fig.savefig(os.path.join(FIG, "Figure4_rates_kappa_forest.png"))
plt.close(fig)

# ---------------------------------------------------------------- Figure 5
rules = pd.read_csv(os.path.join(OUT, "discordance_by_rule.csv"))
CAUSES = {  # rule: (legend label, colour, hatch)
    "tv_decrease": ("RECIP 1.0: net PSMA-TV decrease", "#B35806", ""),
    "tv_rise_lt20": ("RECIP 1.0: PSMA-TV rise below 20%", "#F1A340", "////"),
    "pcwg4_band": ("PCWG4: 2-5 new lesions awaiting confirmation", "#08519C", ""),
    "single_new": ("PCWG4: only one new non-visceral lesion", "#6BAED6", "////"),
    "one_distant_no_psa": ("PPP: one new distant lesion without PSA progression", "#542788", ""),
    "local_only": ("PPP: new lesions only in pelvic nodes", "#B2ABD2", "////"),
}
DIRS = [("PCWG4", "RECIP 1.0"), ("RECIP 1.0", "PCWG4"), None, ("PPP", "PCWG4"), ("PCWG4", "PPP"), None,
        ("PPP", "RECIP 1.0"), ("RECIP 1.0", "PPP")]
fig, ax = plt.subplots(figsize=(5.95, 3.8))
y, yt, yl = 0.0, [], []
for d in DIRS:
    if d is None:
        y -= 0.45
        continue
    sub = rules[(rules.PD_by == d[0]) & (rules.not_PD_by == d[1])].set_index("rule")["n"]
    assert set(sub[sub > 0].index) <= set(CAUSES), f"rule not drawn for {d}: {sub[sub > 0].to_dict()}"
    left = 0
    for c, (lab, col, hat) in CAUSES.items():
        n = int(sub.get(c, 0))
        if n:
            ax.barh(y, n, left=left, height=0.62, color=col, hatch=hat, edgecolor="#FFFFFF", lw=0.6, zorder=2)
            left += n
    ax.text(left + 3, y, f"{left}", va="center", ha="left", fontsize=8)
    yt.append(y)
    yl.append(f"PD by {d[0]}, not {d[1]}")
    y -= 1.0
ax.set_yticks(yt)
ax.set_yticklabels(yl)
ax.tick_params(axis="y", length=0)
ax.set_ylim(y + 0.4, 0.6)
ax.set_xlim(0, 260)
ax.set_xlabel("Discordant patients (0% confirmed)")
ax.grid(axis="x", color="#E6E6E6", lw=0.6, zorder=0)
ax.set_axisbelow(True)
ax.legend(handles=[Patch(facecolor=col, hatch=hat, edgecolor="#FFFFFF", label=lab) for lab, col, hat in CAUSES.values()],
          loc="upper left", bbox_to_anchor=(-0.36, -0.2), ncol=2, frameon=False, fontsize=8, handlelength=1.6,
          columnspacing=1.0)
fig.savefig(os.path.join(FIG, "Figure5_discordance_sources.png"))
plt.close(fig)
print("written to", FIG)
