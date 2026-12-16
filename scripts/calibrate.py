"""Re-run the calibration fits that produced the values in psma_sim/model.py.

The fitted values are printed, not written back. DEFAULT_PARAMS holds the values
used in the manuscript; small differences from a new optimizer run are expected.

Usage:  python scripts/calibrate.py
"""
import math
import os
import sys
import numpy as np
from scipy import optimize, stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from psma_sim.model import simulate_cohort, _ln_params, DEFAULT_PARAMS as P  # noqa: E402

# 1. Number of new lesions | >=1, Telli et al. 2026 (n = 45 with new lesions):
#    1 lesion: 4, 2-3: 9, 4-5: 8, >=6: 24.  N = ceil(exp(mu + sd Z))
tgt = np.array([4 / 45, 13 / 45, 21 / 45])
cdf = lambda mu, sd: np.array([stats.norm.cdf((math.log(k) - mu) / sd) for k in (1, 3, 5)])
r = optimize.minimize(lambda x: np.sum((cdf(*x) - tgt) ** 2), [1.8, 1.4], method="Nelder-Mead")
print("new-lesion count: mu = %.3f, sd = %.3f" % tuple(r.x))

# 2. Response of existing disease and probability of new lesions, RECIP 1.0
#    development cohort (Gafita et al. 2022): PSMA-TV change quartiles, share with
#    >=20% increase, and new lesions by volume category. The new-lesion shares use the
#    values corrected in the erratum (J Nucl Med 2023;64:1503): 28%, 61%, 87%. The values in
#    DEFAULT_PARAMS were fitted to the original 31%, 59%, 89% and fit the corrected ones as
#    well (28.7%, 61.0%, 84.7%), so a new run moves them only slightly.
T_q = np.array([-0.398, -0.022, 0.462]); T_nl = np.array([13 / 46, 20 / 33, 39 / 45]); T_all = 72 / 124
T_pd = 45 / 124


def vol_stats(df):
    d = df.tv_change.values; nl = df.n_new_total.values > 0
    cats = [d <= -0.30, (d > -0.30) & (d < 0.20), d >= 0.20]
    return np.quantile(d, [.25, .5, .75]), np.array([nl[c].mean() for c in cats]), nl.mean(), cats[2].mean()


def loss(x):
    q, pnl, alln, pd_ = vol_stats(simulate_cohort(20000, dict(lnR_mean=x[0], lnR_sd=abs(x[1]), nl_a=x[2], nl_b=x[3]), seed=11))
    return (np.sum(((q - T_q) / 0.06) ** 2) + np.sum(((pnl - T_nl) / 0.02) ** 2)
            + ((alln - T_all) / 0.02) ** 2 + ((pd_ - T_pd) / 0.015) ** 2)


r = optimize.minimize(loss, [P["lnR_mean"], P["lnR_sd"], P["nl_a"], P["nl_b"]], method="Nelder-Mead",
                      options=dict(maxfev=300, xatol=1e-3, fatol=1e-3))
print("response and new lesions: lnR_mean = %.3f, lnR_sd = %.3f, nl_a = %.3f, nl_b = %.3f" % tuple(r.x))

# 3. PSA change: decline >=50% in 38.7%, rise >=25% in 32.3% (same cohort),
#    assumed Spearman correlation 0.6 with PSMA-TV change.
def lossp(x):
    df = simulate_cohort(20000, dict(psa_alpha=x[0], psa_beta=x[1], psa_sd=abs(x[2])), seed=11)
    d = df.psa_change.values
    rho = stats.spearmanr(d, df.tv_change.values)[0]
    return (((d <= -.5).mean() - 48 / 124) / .01) ** 2 + (((d >= .25).mean() - 40 / 124) / .01) ** 2 + ((rho - .6) / .02) ** 2


r = optimize.minimize(lossp, [P["psa_alpha"], P["psa_beta"], P["psa_sd"]], method="Nelder-Mead",
                      options=dict(maxfev=200, xatol=1e-3, fatol=1e-3))
print("PSA change: alpha = %.3f, beta = %.3f, sd = %.3f" % tuple(r.x))

# 4. Underlying (pre-truncation) baseline log-normal so that truncated draws reproduce
#    PSA 139 (37-427) ng/mL and PSMA-TV 708 (242-1946) mL.
T = np.log([37, 139, 427, 242, 708, 1946])


def qloss(x):
    mp, sp = _ln_params(np.exp(x[0]), np.exp(x[0] - x[1]), np.exp(x[0] + x[1]))
    mt, st = _ln_params(np.exp(x[2]), np.exp(x[2] - x[3]), np.exp(x[2] + x[3]))
    c = P["rho_psa_tv"] * sp * st
    z = np.exp(np.random.default_rng(5).multivariate_normal([mp, mt], [[sp ** 2, c], [c, st ** 2]], 200000))
    z = z[(z[:, 0] >= 0.5) & (z[:, 0] <= 5000) & (z[:, 1] >= 5) & (z[:, 1] <= 5000)]
    q = np.log(np.r_[np.quantile(z[:, 0], [.25, .5, .75]), np.quantile(z[:, 1], [.25, .5, .75])])
    return np.sum((q - T) ** 2)


x0 = [math.log(139), math.log(427 / 139), math.log(708), math.log(1946 / 708)]
r = optimize.minimize(qloss, x0, method="Nelder-Mead", options=dict(maxfev=400, xatol=1e-4, fatol=1e-7))
m_p, h_p, m_t, h_t = r.x
print("underlying PSA median %.1f (IQR %.1f-%.1f); PSMA-TV median %.1f (IQR %.1f-%.1f)" % (
    math.exp(m_p), math.exp(m_p - h_p), math.exp(m_p + h_p), math.exp(m_t), math.exp(m_t - h_t), math.exp(m_t + h_t)))
