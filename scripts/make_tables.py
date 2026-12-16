"""Table II of the manuscript: progression rates (%), pairwise agreement (%) and Cohen's kappa
with Landis-Koch agreement categories under the three confirmation scenarios, each with its 95%
uncertainty interval (UI) from the probabilistic sensitivity analysis.

Reads outputs written by run_main.py and run_sensitivity.py and writes
outputs/table2_rates_agreement_kappa.csv.

Usage:  python scripts/make_tables.py   (after run_main.py and run_sensitivity.py)
"""
import os
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "outputs")

SCEN = {"0%": "conf0", "50%": "conf50", "100%": "conf100"}
NAME = {"PCWG4": "PCWG4", "RECIP": "RECIP 1.0", "PPP": "PPP"}
PAIRS = [("PCWG4", "RECIP"), ("PCWG4", "PPP"), ("RECIP", "PPP")]

base = pd.read_csv(os.path.join(OUT, "rates_concordance_by_scenario.csv"), index_col="scenario")
ui = pd.read_csv(os.path.join(OUT, "sensitivity_summary.csv"), index_col=0)
agr = pd.read_csv(os.path.join(OUT, "agreement_by_scenario.csv"))


def cell(metric, scenario, percent):
    v = base.loc[scenario, metric]
    lo, hi = ui.loc[f"{metric}_{SCEN[scenario]}", ["p2.5", "p97.5"]]
    if percent:
        return f"{100 * v:.1f} ({100 * lo:.1f}-{100 * hi:.1f})"
    return f"{v:.2f} ({lo:.2f}-{hi:.2f})"


rows = []
for c in ("PCWG4", "RECIP", "PPP"):
    rows.append(("Progression rate (%)", NAME[c], *[cell(f"rate_{c}", s, True) for s in SCEN]))
for a, b in PAIRS:
    rows.append(("Pairwise agreement (%)", f"{NAME[a]} vs {NAME[b]}",
                 *[cell(f"agree_{a}_{b}", s, True) for s in SCEN]))
for a, b in PAIRS:
    rows.append(("Cohen's kappa", f"{NAME[a]} vs {NAME[b]}", *[cell(f"kappa_{a}_{b}", s, False) for s in SCEN]))
    cat = agr[(agr.criterion_A == NAME[a]) & (agr.criterion_B == NAME[b])].set_index("scenario")
    rows.append(("Cohen's kappa", f"{NAME[a]} vs {NAME[b]}: agreement category",
                 *[cat.loc[s, "landis_koch_category"] for s in SCEN]))

table = pd.DataFrame(rows, columns=["section", "measure", "0% confirmed", "50% confirmed", "100% confirmed"])
table.to_csv(os.path.join(OUT, "table2_rates_agreement_kappa.csv"), index=False)
pd.set_option("display.width", 200)
print(table.to_string(index=False))
