"""Main analysis: simulate the 1,000-patient cohort, apply the three criteria
under three confirmation scenarios, and write all tables to outputs/.

Usage:  python scripts/run_main.py
"""
import os
import sys
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from psma_sim.model import simulate_cohort, classify, summarize, CRITERIA  # noqa: E402

N, SEED = 1000, 42
SCENARIOS = {"0%": 0.0, "50%": 0.5, "100%": 1.0}
OUT = os.path.join(ROOT, "outputs")
os.makedirs(OUT, exist_ok=True)

cohort, lesions = simulate_cohort(N, seed=SEED, return_lesions=True)

# ---- Cohort description -------------------------------------------------
def q(s):
    return f"{s.median():.1f} ({s.quantile(.25):.1f}-{s.quantile(.75):.1f})"

d = cohort
desc = {
    "Baseline PSA, ng/mL, median (IQR)": q(d.psa_bl),
    "Baseline PSMA-TV, mL, median (IQR)": q(d.tv_bl_ml),
    "Baseline lesions, median (IQR)": q(d.n_bl_total),
    "Spearman rho, log PSA vs log PSMA-TV at baseline": f"{d[['psa_bl', 'tv_bl_ml']].corr('spearman').iloc[0, 1]:.2f}",
    "PSMA-TV change, median (IQR)": q(d.tv_change * 100) + " %",
    "PSMA-TV decrease >=30%": f"{(d.tv_change <= -0.30).mean():.1%}",
    "PSMA-TV increase >=20%": f"{(d.tv_change >= 0.20).mean():.1%}",
    ">=1 new lesion": f"{(d.n_new_total >= 1).mean():.1%}",
    ">=2 new lesions": f"{(d.n_new_total >= 2).mean():.1%}",
    "2-5 new lesions without new visceral lesion (PCWG4 confirmation band)": None,
    ">=6 new lesions": f"{(d.n_new_total >= 6).mean():.1%}",
    ">=1 new non-pulmonary visceral lesion": f"{(d.n_new_visceral >= 1).mean():.1%}",
    "New lesions that were osseous": f"{d.n_new_bone.sum() / d.n_new_total.sum():.1%}",
    "PSA decline >=50%": f"{(d.psa_change <= -0.5).mean():.1%}",
    "PSA rise >=25% and >=2 ng/mL": None,
}

# ---- Classification under each confirmation scenario ----------------------
rows, cls_all = [], {}
for name, f in SCENARIOS.items():
    cls = classify(cohort, confirm_rate=f)
    cls_all[name] = cls
    s = summarize(cls)
    s["scenario"] = name
    rows.append(s)
summary = pd.DataFrame(rows).set_index("scenario")
c0 = cls_all["0%"]
desc["2-5 new lesions without new visceral lesion (PCWG4 confirmation band)"] = f"{c0.pcwg4_confirm_band.mean():.1%}"
desc["PSA rise >=25% and >=2 ng/mL"] = f"{c0.psa_consistent_progression.mean():.1%}"
pd.Series(desc, name="value").to_csv(os.path.join(OUT, "cohort_description.csv"))
summary.to_csv(os.path.join(OUT, "rates_concordance_by_scenario.csv"))

# ---- PPP and PCWG4 pathway breakdown (each scenario) ---------------------
path = {}
for name, cls in cls_all.items():
    path[name] = {
        "PPP_A": int(cls.ppp_A.sum()), "PPP_B": int(cls.ppp_B.sum()),
        "PPP_C_pending": int(cls.ppp_C_pending.sum()),
        "PPP_C_confirmed": int((cls.PD_PPP & ~cls.ppp_A & ~cls.ppp_B).sum()),
        "PCWG4_immediate": int(cls.pcwg4_immediate.sum()),
        "PCWG4_band": int(cls.pcwg4_confirm_band.sum()),
        "PCWG4_band_confirmed": int((cls.PD_PCWG4 & ~cls.pcwg4_immediate).sum()),
    }
pd.DataFrame(path).to_csv(os.path.join(OUT, "pathway_counts.csv"))

# ---- Discordance mechanisms (primary scenario) ----------------------------
m = cohort.join(c0.drop(columns="patient_id"))
mech = {
    "PPP+ RECIP-: total": int((m.PD_PPP & ~m.PD_RECIP).sum()),
    "PPP+ RECIP-: PSMA-TV increase <20%": int((m.PD_PPP & ~m.PD_RECIP & (m.tv_change < 0.20)).sum()),
    "PPP+ RECIP-: net PSMA-TV decrease": int((m.PD_PPP & ~m.PD_RECIP & (m.tv_change < 0)).sum()),
    "RECIP+ PPP-: total": int((m.PD_RECIP & ~m.PD_PPP).sum()),
    "RECIP+ PPP-: only local (pelvic) new lesions": int((m.PD_RECIP & ~m.PD_PPP & (m.n_new_distant == 0)).sum()),
    "RECIP+ PPP-: one new distant lesion, no PSA progression": int((m.PD_RECIP & ~m.PD_PPP & (m.n_new_distant == 1)).sum()),
    "PPP+ PCWG4-: total": int((m.PD_PPP & ~m.PD_PCWG4).sum()),
    "PPP+ PCWG4-: in PCWG4 confirmation band": int((m.PD_PPP & ~m.PD_PCWG4 & m.pcwg4_confirm_band).sum()),
    "PCWG4+ PPP-: total": int((m.PD_PCWG4 & ~m.PD_PPP).sum()),
    "PCWG4+ RECIP-: total": int((m.PD_PCWG4 & ~m.PD_RECIP).sum()),
    "PCWG4+ RECIP-: net PSMA-TV decrease": int((m.PD_PCWG4 & ~m.PD_RECIP & (m.tv_change < 0)).sum()),
    "Lesion-based PD (PCWG4 or PPP) without RECIP PD": int(((m.PD_PCWG4 | m.PD_PPP) & ~m.PD_RECIP).sum()),
    "  of which net PSMA-TV decrease": int(((m.PD_PCWG4 | m.PD_PPP) & ~m.PD_RECIP & (m.tv_change < 0)).sum()),
    "Median share of follow-up PSMA-TV from new lesions, patients with new lesions (%)":
        round(float((m.tv_fu_new_ml / m.tv_fu_ml)[m.n_new_total > 0].median() * 100), 2),
}
pd.Series(mech, name="n").to_csv(os.path.join(OUT, "discordance_mechanisms.csv"))

# ---- Per-patient dataset --------------------------------------------------
full = cohort.copy()
for name, cls in cls_all.items():
    tag = {"0%": "conf0", "50%": "conf50", "100%": "conf100"}[name]
    for c in CRITERIA:
        full[f"PD_{c}_{tag}"] = cls[f"PD_{c}"].astype(int).values
for col in ["psa_consistent_progression", "pcwg4_immediate", "pcwg4_confirm_band", "ppp_A", "ppp_B", "ppp_C_pending"]:
    full[col] = c0[col].astype(int).values
full.to_csv(os.path.join(OUT, "simulated_cohort_per_patient.csv"), index=False)
lesions.to_csv(os.path.join(OUT, "simulated_baseline_lesions.csv"), index=False)

pd.set_option("display.width", 200)
print(pd.Series(desc).to_string())
print((summary * 100).round(1).T.to_string())
print(pd.DataFrame(path).to_string())
print(pd.Series(mech).to_string())
