"""Probabilistic sensitivity analysis.

1,000 parameter sets (iterations) are drawn uniformly from the ranges in RANGES; each
set simulates a 1,000-patient cohort (new seed per set) and is classified with 0%, 50%
and 100% of confirmation-dependent findings confirmed. Progression rates, percent
agreement and Cohen's kappa are recorded for every set; their 2.5th and 97.5th
percentiles are the 95% uncertainty intervals (UI) of Table II and Figure 4.

Usage:  python scripts/run_sensitivity.py
"""
import os
import sys
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from psma_sim.model import simulate_cohort, classify, summarize, DEFAULT_PARAMS as P  # noqa: E402

OUT = os.path.join(ROOT, "outputs")
os.makedirs(OUT, exist_ok=True)

# name: (low, high, label, source of range)
RANGES = {
    "tv0_median": (357.0, 731.0, "Baseline PSMA-TV median (mL)", "Telli 2026 to Hartrampf 2024"),
    "psa0_median": (42.0, 485.0, "Baseline PSA median (ng/mL)", "Bailly 2026 to Telli 2026"),
    "rho_psa_tv": (0.30, 0.80, "Baseline PSA-PSMA-TV correlation", "assumption"),
    "n0_at_median_tv": (10.0, 30.0, "Baseline lesions at median PSMA-TV", "assumption"),
    "lnR_mean": (P["lnR_mean"] - 0.25, P["lnR_mean"] + 0.25, "Mean log response of existing disease", "calibrated +/-0.25"),
    "lnR_sd": (P["lnR_sd"] * 0.75, P["lnR_sd"] * 1.25, "SD of log response", "calibrated +/-25%"),
    "lesion_sd": (0.30, 0.80, "Lesion-level response heterogeneity", "assumption"),
    "nl_a": (P["nl_a"] - 0.5, P["nl_a"] + 0.5, "New-lesion logit intercept", "calibrated +/-0.5"),
    "nl_b": (P["nl_b"] * 0.5, P["nl_b"] * 1.5, "New-lesion logit slope on response", "calibrated +/-50%"),
    "nlc_mu": (P["nlc_mu"] - 0.4, P["nlc_mu"] + 0.4, "New-lesion count location", "fitted +/-0.4"),
    "nlc_sd": (P["nlc_sd"] * 0.75, P["nlc_sd"] * 1.25, "New-lesion count spread", "fitted +/-25%"),
    "nl_vol_median": (1.0, 5.0, "New-lesion volume median (mL)", "assumption"),
    "p_new_visceral": (0.05, 0.25, "P(new visceral lesion | new lesions)", "Yadav 2026 +/-"),
    "pelvic_share": (0.05, 0.25, "Pelvic-node share of new lesions", "assumption"),
    "psa_alpha": (P["psa_alpha"] - 0.3, P["psa_alpha"] + 0.3, "PSA change intercept", "calibrated +/-0.3"),
    "psa_beta": (P["psa_beta"] * 0.5, P["psa_beta"] * 1.5, "PSA change slope on PSMA-TV change", "calibrated +/-50%"),
    "psa_sd": (P["psa_sd"] * 0.75, P["psa_sd"] * 1.25, "PSA change noise SD", "calibrated +/-25%"),
}


def to_params(v: dict) -> dict:
    """Translate a flat draw into model parameters (scales IQRs with medians)."""
    p = {}
    for k, x in v.items():
        if k == "tv0_median":
            r = x / P["tv0_target_median"]
            p.update(tv0_median=P["tv0_median"] * r, tv0_q1=P["tv0_q1"] * r, tv0_q3=P["tv0_q3"] * r,
                     tv0_target_median=x)
        elif k == "psa0_median":
            r = x / P["psa0_target_median"]
            p.update(psa0_median=P["psa0_median"] * r, psa0_q1=P["psa0_q1"] * r, psa0_q3=P["psa0_q3"] * r,
                     psa0_target_median=x)
        elif k == "pelvic_share":
            base = dict(P["new_site_probs"])
            rest = 1 - x
            other = {c: base[c] for c in base if c != "pelvic_ln"}
            tot = sum(other.values())
            p["new_site_probs"] = {**{c: rest * w / tot for c, w in other.items()}, "pelvic_ln": x}
        else:
            p[k] = x
    return p


def run_once(params, n, seed):
    df = simulate_cohort(n, params, seed=seed)
    out = {}
    for tag, f in (("conf0", 0.0), ("conf50", 0.5), ("conf100", 1.0)):
        s = summarize(classify(df, confirm_rate=f, params=params, seed=seed + 7))
        r = [s["rate_PCWG4"], s["rate_RECIP"], s["rate_PPP"]]
        s["recip_lowest"] = float(r[1] < min(r[0], r[2]))
        s["ppp_highest"] = float(r[2] > max(r[0], r[1]))
        s["order_recip_pcwg4_ppp"] = float(r[1] < r[0] < r[2])
        out.update({f"{k}_{tag}": val for k, val in s.items()})
    return out


if __name__ == "__main__":
    # ---------------- probabilistic --------------------------------------
    rng = np.random.default_rng(20261205)
    N_ITER, N_PAT = 1000, 1000
    rows = []
    for it in range(N_ITER):
        draw = {k: rng.uniform(lo, hi) for k, (lo, hi, *_r) in RANGES.items()}
        res = run_once(to_params(draw), N_PAT, seed=1000 + it)
        rows.append({**draw, **res})
    psa = pd.DataFrame(rows)
    psa.to_csv(os.path.join(OUT, "sensitivity_iterations.csv"), index=False)
    metrics = [c for c in psa.columns if c not in RANGES]
    summ = pd.DataFrame({
        "median": psa[metrics].median(),
        "p2.5": psa[metrics].quantile(0.025),
        "p97.5": psa[metrics].quantile(0.975),
    })
    summ.to_csv(os.path.join(OUT, "sensitivity_summary.csv"))
    order_cols = [c for c in psa.columns if c.startswith(("recip_lowest", "ppp_highest", "order_"))]
    pd.DataFrame({"metric": order_cols, "fraction_of_sets": psa[order_cols].mean().round(3).values}).to_csv(
        os.path.join(OUT, "sensitivity_ordering_fractions.csv"), index=False)

    pd.DataFrame([{"parameter": k, "low": v[0], "high": v[1], "label": v[2], "range_source": v[3]}
                  for k, v in RANGES.items()]).to_csv(os.path.join(OUT, "sensitivity_ranges.csv"), index=False)
    pd.set_option("display.width", 200)
    pct = [m for m in summ.index if not m.startswith("kappa_")]
    print((summ.loc[pct] * 100).round(1).to_string())
    print(summ.loc[[m for m in summ.index if m.startswith("kappa_")]].round(2).to_string())
    print(pd.read_csv(os.path.join(OUT, "sensitivity_ordering_fractions.csv")).to_string(index=False))
