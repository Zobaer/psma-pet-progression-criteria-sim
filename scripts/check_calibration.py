"""Compare a large simulated cohort (n = 50,000) with the calibration targets
(Supplementary Table I) and write outputs/calibration_check_n50000.csv.

Usage:  python scripts/check_calibration.py
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from psma_sim.model import simulate_cohort  # noqa: E402

df, les = simulate_cohort(50000, seed=99, return_lesions=True)
d = df.tv_change.values
nl = df.n_new_total.values > 0
cats = [d <= -0.30, (d > -0.30) & (d < 0.20), d >= 0.20]
n = df.n_new_total[nl]
pct = lambda x: round(100 * float(np.mean(x)), 1)
rows = [
    ("Baseline PSA, median (ng/mL)", 139, np.median(df.psa_bl), "Gafita 2022"),
    ("Baseline PSA, Q1", 37, np.quantile(df.psa_bl, .25), "Gafita 2022"),
    ("Baseline PSA, Q3", 427, np.quantile(df.psa_bl, .75), "Gafita 2022"),
    ("Baseline PSMA-TV, median (mL)", 708, np.median(df.tv_bl_ml), "Djaileb 2026"),
    ("Baseline PSMA-TV, Q1", 242, np.quantile(df.tv_bl_ml, .25), "Djaileb 2026"),
    ("Baseline PSMA-TV, Q3", 1946, np.quantile(df.tv_bl_ml, .75), "Djaileb 2026"),
    ("PSMA-TV change, Q1 (%)", -39.8, 100 * np.quantile(d, .25), "Gafita 2022"),
    ("PSMA-TV change, median (%)", -2.2, 100 * np.median(d), "Gafita 2022"),
    ("PSMA-TV change, Q3 (%)", 46.2, 100 * np.quantile(d, .75), "Gafita 2022"),
    ("PSMA-TV decrease >=30% (%)", 37.1, pct(cats[0]), "Gafita 2022, corrected 2023 (not matched, see Supplementary Table I)"),
    ("PSMA-TV stable (%)", 26.6, pct(cats[1]), "Gafita 2022, corrected 2023 (not matched, see Supplementary Table I)"),
    ("PSMA-TV increase >=20% (%)", 36.3, pct(cats[2]), "Gafita 2022"),
    ("New lesions | decrease >=30% (%)", 28, pct(nl[cats[0]]), "Gafita 2022, corrected 2023"),
    ("New lesions | stable (%)", 61, pct(nl[cats[1]]), "Gafita 2022, corrected 2023"),
    ("New lesions | increase >=20% (%)", 87, pct(nl[cats[2]]), "Gafita 2022, corrected 2023"),
    ("Any new lesion (%)", 58, pct(nl), "Gafita 2022; Djaileb 2026"),
    ("New lesions 1 | any (%)", 8.9, pct(n == 1), "Telli 2026"),
    ("New lesions 2-3 | any (%)", 20.0, pct((n >= 2) & (n <= 3)), "Telli 2026"),
    ("New lesions 4-5 | any (%)", 17.8, pct((n >= 4) & (n <= 5)), "Telli 2026"),
    ("New lesions >=6 | any (%)", 53.3, pct(n >= 6), "Telli 2026"),
    ("New visceral lesion, all patients (%)", 7, pct(df.n_new_visceral > 0), "Yadav 2026"),
    ("Osseous share of new lesions (%)", 64, round(100 * df.n_new_bone.sum() / df.n_new_total.sum(), 1), "Yadav 2026"),
    ("PSA decline >=50% (%)", 38.7, pct(df.psa_change <= -0.5), "Gafita 2022"),
    ("PSA rise >=25% (%)", 32.3, pct(df.psa_change >= 0.25), "Gafita 2022"),
    ("Spearman PSA vs PSMA-TV change", 0.6, stats.spearmanr(df.psa_change, d)[0], "assumption (Murthy 2023: 0.77)"),
    ("Baseline lesions, median", None, np.median(df.n_bl_total), "assumption"),
    ("Spearman baseline PSA vs PSMA-TV (after truncation)", None, stats.spearmanr(df.psa_bl, df.tv_bl_ml)[0],
     "assumption (0.55 in log space before truncation)"),
]
out = pd.DataFrame(rows, columns=["quantity", "target", "achieved", "source"])
out["achieved"] = out["achieved"].astype(float).round(2)
out.to_csv(os.path.join(ROOT, "outputs", "calibration_check_n50000.csv"), index=False)
print(out.to_string(index=False))
