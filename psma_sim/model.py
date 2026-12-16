"""
Lesion-level Monte Carlo model of baseline and interim PSMA-PET in metastatic
castration-resistant prostate cancer (mCRPC) treated with 177Lu-PSMA, and
rule-based classification by PCWG4, RECIP 1.0 and PPP.

Design summary
--------------
Baseline
  1. (PSA0, PSMA-TV0) drawn from a bivariate log-normal distribution truncated to
     plausible ranges (out-of-range pairs are redrawn, not capped).
  2. Baseline lesion count N0 depends on PSMA-TV0 (log-log model).
  3. Lesions are allocated to five compartments (bone, pelvic lymph nodes,
     distant lymph nodes, non-pulmonary viscera, lung).
  4. Individual lesion volumes are Dirichlet shares of PSMA-TV0, so the lesion
     volumes sum exactly to PSMA-TV0.

Interim scan (about 12 weeks after treatment start, after two cycles)
  5. A patient-level response factor R scales every pre-existing lesion, with
     lesion-level log-normal noise (mixed responses). Lesions that fall below
     the detection threshold disappear.
  6. New lesions appear with probability logistic(a + b ln R); their number,
     sites and individual volumes are drawn separately.
  7. Follow-up PSMA-TV is the sum of all surviving and new lesion volumes.
  8. PSA change is log-linear in the realised PSMA-TV change plus noise.

All parameters live in DEFAULT_PARAMS. Parameters marked "calibrated" were fitted
by scripts/calibrate.py to published targets; see docs/PARAMETERS.md.
"""
from __future__ import annotations

import math
import numpy as np
import pandas as pd

COMPARTMENTS = ("bone", "pelvic_ln", "distant_ln", "visceral", "lung")
# PPP: pelvic lymph nodes (with prostate bed) are local; all others distant.
# PCWG4: only non-pulmonary visceral lesions trigger the single-lesion rule.

DEFAULT_PARAMS = {
    # ---- Baseline (Gafita et al. JNM 2022; Djaileb et al. JNM 2026; same cohort)
    # Targets after truncation: PSA median 139 (IQR 37-427) ng/mL; PSMA-TV median 708
    # (IQR 242-1946) mL. The values below are the underlying (pre-truncation) log-normal
    # medians/quartiles fitted so that the truncated draws reproduce these targets.
    "psa0_median": 236.2, "psa0_q1": 59.8, "psa0_q3": 932.3,
    "tv0_median": 1653.2, "tv0_q1": 411.7, "tv0_q3": 6638.5,
    "psa0_target_median": 139.0, "tv0_target_median": 708.0,
    "rho_psa_tv": 0.55,            # assumption, varied 0.3-0.8
    "psa0_cap": (0.5, 5000.0),
    "tv0_cap": (5.0, 5000.0),
    # ---- Baseline lesion count: ln N0 = ln(n_at_median) + b (ln TV0 - ln tv0_median) + e
    "n0_at_median_tv": 18.0,       # assumption
    "n0_slope": 0.45,              # assumption (sub-linear)
    "n0_sd": 0.42,                 # assumption
    "n0_cap": (1, 80),
    # ---- Compartment involvement (between Gafita et al. JNM 2022 [bone 92%, nodal 81%, visceral 26%]
    #      and Bailly et al. JNM 2026 [bone 92.1%, nodes 59.5%, liver 8.3%, lung 8.2%])
    "p_involved": {"bone": 0.92, "pelvic_ln": 0.50, "distant_ln": 0.45,
                   "visceral": 0.15, "lung": 0.09},
    "count_weight": {"bone": 6.0, "pelvic_ln": 1.5, "distant_ln": 1.5,
                     "visceral": 0.6, "lung": 0.4},
    "dirichlet_alpha": 0.9,
    "vol_weight": {"bone": 1.0, "pelvic_ln": 1.3, "distant_ln": 1.2,
                   "visceral": 1.8, "lung": 0.8},
    # ---- Response of pre-existing disease (calibrated to realised PSMA-TV change)
    "lnR_mean": -0.083,            # calibrated
    "lnR_sd": 0.599,               # calibrated
    "lesion_sd": 0.50,             # lesion-level heterogeneity, assumption
    "detect_ml": 0.5,              # PET detection threshold for a lesion
    # ---- New lesions (calibrated: Gafita 2022 conditional rates; Telli 2026 counts)
    "nl_a": 0.658,                 # calibrated intercept of logit P(new lesion)
    "nl_b": 1.947,                 # calibrated slope on ln R
    "nlc_mu": 1.737,               # count | >=1 new lesion: ceil(exp(mu + sd Z)); fitted to Telli 2026
    "nlc_sd": 1.230,
    "nlc_cap": 50,
    "nl_vol_median": 2.0,          # mL, assumption
    "nl_vol_sd": 0.8,              # log-scale, assumption
    "p_new_visceral": 0.12,        # P(>=1 new non-pulmonary visceral lesion | new lesions); ~7% of all patients (Yadav 2026)
    "p_second_visceral": 0.30,
    "new_site_probs": {"bone": 0.68, "distant_ln": 0.14, "pelvic_ln": 0.12, "lung": 0.06},  # ~64% osseous at cycle 2 (Yadav 2026)
    # ---- PSA change: ln(PSA1/PSA0) = alpha + beta ln(TV1/TV0) + e
    "psa_alpha": -0.288,           # calibrated
    "psa_beta": 1.156,             # calibrated
    "psa_sd": 0.973,               # calibrated
    # ---- Classification thresholds
    "psa_rise_rel": 0.25,          # PCWG3/4 relative rise
    "psa_rise_abs": 2.0,           # ng/mL absolute rise
    "recip_tv_rise": 0.20,
    "pppc_growth": 0.30,           # lesion volume increase used as the PPP-C size surrogate
}


def _ln_params(median, q1, q3):
    return math.log(median), (math.log(q3) - math.log(q1)) / (2 * 0.6745)


def _group_sum(values, groups, n):
    return np.bincount(groups, weights=values, minlength=n)


def simulate_cohort(n: int, params: dict | None = None, seed: int = 42,
                    return_lesions: bool = False):
    """Simulate n patients. Returns a patient-level DataFrame (and optionally
    a lesion-level DataFrame of baseline lesions)."""
    p = dict(DEFAULT_PARAMS)
    if params:
        p.update(params)
    rng = np.random.default_rng(seed)

    # 1. Baseline PSA and PSMA-TV
    mu_psa, sd_psa = _ln_params(p["psa0_median"], p["psa0_q1"], p["psa0_q3"])
    mu_tv, sd_tv = _ln_params(p["tv0_median"], p["tv0_q1"], p["tv0_q3"])
    cov = [[sd_psa ** 2, p["rho_psa_tv"] * sd_psa * sd_tv],
           [p["rho_psa_tv"] * sd_psa * sd_tv, sd_tv ** 2]]
    # truncated bivariate log-normal: pairs outside the plausible ranges are redrawn
    z = np.empty((0, 2))
    while len(z) < n:
        cand = np.exp(rng.multivariate_normal([mu_psa, mu_tv], cov, size=2 * n))
        ok = ((cand[:, 0] >= p["psa0_cap"][0]) & (cand[:, 0] <= p["psa0_cap"][1]) &
              (cand[:, 1] >= p["tv0_cap"][0]) & (cand[:, 1] <= p["tv0_cap"][1]))
        z = np.vstack([z, cand[ok]])
    psa0, tv0 = z[:n, 0], z[:n, 1]

    # 2. Baseline lesion count
    ln_n0 = (math.log(p["n0_at_median_tv"]) + p["n0_slope"] * (np.log(tv0) - math.log(p["tv0_target_median"]))
             + rng.normal(0, p["n0_sd"], n))
    n0 = np.clip(np.rint(np.exp(ln_n0)), *p["n0_cap"]).astype(int)

    # 3. Allocate lesions to compartments
    k = len(COMPARTMENTS)
    involved = np.column_stack([rng.random(n) < p["p_involved"][c] for c in COMPARTMENTS])
    none = ~involved.any(axis=1)
    involved[none, 0] = True                       # at least bone if nothing drawn
    w = involved * np.array([p["count_weight"][c] for c in COMPARTMENTS])
    w = w / w.sum(axis=1, keepdims=True)
    alloc = np.vstack([rng.multinomial(n0[i], w[i]) for i in range(n)])

    # 4. Lesion-level volumes (Dirichlet shares of TV0)
    pid = np.repeat(np.arange(n), alloc.sum(axis=1))
    comp = np.concatenate([np.repeat(np.arange(k), alloc[i]) for i in range(n)])
    vw = np.array([p["vol_weight"][c] for c in COMPARTMENTS])
    g = rng.gamma(p["dirichlet_alpha"] * vw[comp])
    g = np.maximum(g, 1e-12)
    share = g / _group_sum(g, pid, n)[pid]
    v0 = share * tv0[pid]

    # 5. Response of pre-existing lesions
    lnR = rng.normal(p["lnR_mean"], p["lnR_sd"], n)
    R = np.exp(lnR)
    s = p["lesion_sd"]
    eta = rng.normal(-0.5 * s ** 2, s, v0.size)
    v1 = v0 * R[pid] * np.exp(eta)
    v1 = np.where(v1 < p["detect_ml"], 0.0, v1)
    surv_vol = _group_sum(v1, pid, n)
    n_disappeared = np.bincount(pid, weights=(v1 == 0).astype(float), minlength=n).astype(int)
    # largest relative growth of any surviving pre-existing lesion (PPP criterion C surrogate)
    growth = np.where(v1 > 0, v1 / v0 - 1.0, -1.0)
    max_growth = np.full(n, -1.0)
    np.maximum.at(max_growth, pid, growth)

    # 6. New lesions
    logit = p["nl_a"] + p["nl_b"] * lnR
    has_nl = rng.random(n) < 1.0 / (1.0 + np.exp(-logit))
    cnt = np.ceil(np.exp(p["nlc_mu"] + p["nlc_sd"] * rng.standard_normal(n)))
    cnt = np.clip(cnt, 1, p["nlc_cap"]).astype(int)
    n_new = np.where(has_nl, cnt, 0)
    # visceral (patient level)
    vis_flag = has_nl & (rng.random(n) < p["p_new_visceral"])
    n_vis = np.where(vis_flag, 1 + (rng.random(n) < p["p_second_visceral"]), 0)
    n_vis = np.minimum(n_vis, n_new)
    n_rest = n_new - n_vis
    sites = list(p["new_site_probs"].keys())
    probs = np.array([p["new_site_probs"][c] for c in sites], dtype=float)
    probs = probs / probs.sum()
    rest_alloc = rng.multinomial(n_rest, probs)        # vectorised over patients
    new = {c: rest_alloc[:, j] for j, c in enumerate(sites)}
    new["visceral"] = n_vis
    for c in COMPARTMENTS:
        new.setdefault(c, np.zeros(n, dtype=int))
    # new-lesion volumes
    tot_new = n_new.sum()
    nl_pid = np.repeat(np.arange(n), n_new)
    nl_vol = np.maximum(rng.lognormal(math.log(p["nl_vol_median"]), p["nl_vol_sd"], tot_new), p["detect_ml"])
    new_vol = _group_sum(nl_vol, nl_pid, n)

    # 7. Follow-up PSMA-TV (sum of surviving and new lesion volumes)
    tv1 = surv_vol + new_vol
    dtv = tv1 / tv0 - 1.0

    # 8. PSA change
    ln_psa_ratio = p["psa_alpha"] + p["psa_beta"] * np.log(np.maximum(tv1, 1e-3) / tv0) + rng.normal(0, p["psa_sd"], n)
    psa1 = psa0 * np.exp(ln_psa_ratio)
    dpsa = psa1 / psa0 - 1.0

    new_distant = new["bone"] + new["distant_ln"] + new["visceral"] + new["lung"]
    df = pd.DataFrame({
        "patient_id": [f"P{i + 1:04d}" for i in range(n)],
        "psa_bl": psa0.round(2), "psa_fu": psa1.round(2), "psa_change": dpsa.round(4),
        "tv_bl_ml": tv0.round(2), "tv_fu_ml": tv1.round(2), "tv_change": dtv.round(4),
        "existing_response_R": R.round(4),
        "tv_fu_existing_ml": surv_vol.round(2), "tv_fu_new_ml": new_vol.round(2),
        "n_bl_total": n0,
        **{f"n_bl_{c}": alloc[:, j] for j, c in enumerate(COMPARTMENTS)},
        "n_disappeared": n_disappeared,
        "max_existing_lesion_growth": max_growth.round(4),
        **{f"n_new_{c}": new[c] for c in COMPARTMENTS},
        "n_new_total": n_new, "n_new_distant": new_distant, "n_new_local": new["pelvic_ln"],
    })
    if return_lesions:
        les = pd.DataFrame({"patient_id": df["patient_id"].values[pid],
                            "compartment": np.array(COMPARTMENTS)[comp],
                            "vol_bl_ml": v0.round(3), "vol_fu_ml": v1.round(3)})
        return df, les
    return df


def classify(df: pd.DataFrame, confirm_rate: float = 0.0, params: dict | None = None,
             seed: int = 2026) -> pd.DataFrame:
    """Apply PCWG4, RECIP 1.0 and PPP. `confirm_rate` is the share of
    confirmation-dependent cases that are confirmed (PCWG4 2-5 new lesions;
    PPP criterion C). The same uniform draw per patient is used across rates,
    so scenarios are nested. PPP criterion B's recommended (not mandatory)
    confirmation is not applied."""
    p = dict(DEFAULT_PARAMS)
    if params:
        p.update(params)
    u = np.random.default_rng(seed).random(len(df))
    psa_cons = ((df["psa_change"] >= p["psa_rise_rel"]) &
                ((df["psa_fu"] - df["psa_bl"]) >= p["psa_rise_abs"])).to_numpy()
    nt = df["n_new_total"].to_numpy()
    nd = df["n_new_distant"].to_numpy()
    nv = df["n_new_visceral"].to_numpy()

    pcwg4_imm = (nv >= 1) | (nt >= 6)
    pcwg4_band = (~pcwg4_imm) & (nt >= 2) & (nt <= 5)
    pcwg4 = pcwg4_imm | (pcwg4_band & (u < confirm_rate))

    recip = (nt >= 1) & (df["tv_change"].to_numpy() >= p["recip_tv_rise"])

    ppp_a = nd >= 2
    ppp_b = (~ppp_a) & (nd == 1) & psa_cons
    ppp_c_pending = (~ppp_a) & (~ppp_b) & (df["max_existing_lesion_growth"].to_numpy() >= p["pppc_growth"]) & psa_cons
    ppp = ppp_a | ppp_b | (ppp_c_pending & (u < confirm_rate))

    return pd.DataFrame({
        "patient_id": df["patient_id"].values,
        "psa_consistent_progression": psa_cons,
        "pcwg4_immediate": pcwg4_imm, "pcwg4_confirm_band": pcwg4_band, "PD_PCWG4": pcwg4,
        "PD_RECIP": recip,
        "ppp_A": ppp_a, "ppp_B": ppp_b, "ppp_C_pending": ppp_c_pending, "PD_PPP": ppp,
    })


CRITERIA = ("PCWG4", "RECIP", "PPP")
PAIRS = (("PCWG4", "RECIP"), ("PCWG4", "PPP"), ("RECIP", "PPP"))


def cohen_kappa(a, b) -> float:
    """Cohen's kappa for two binary classifications (PD versus non-PD) of the same patients.

    kappa = (p_o - p_e) / (1 - p_e), where p_o is the observed (percent) agreement and
    p_e = p_A p_B + (1 - p_A)(1 - p_B) is the agreement expected by chance from the two PD rates
    (Supplementary Methods VIII)."""
    a = np.asarray(a, dtype=bool)
    b = np.asarray(b, dtype=bool)
    po = np.mean(a == b)
    pa, pb = a.mean(), b.mean()
    pe = pa * pb + (1 - pa) * (1 - pb)
    return float((po - pe) / (1 - pe)) if pe < 1 else float("nan")


def kappa_max(pa: float, pb: float) -> float:
    """Largest kappa attainable by two classifications with PD rates pa and pb: the observed
    agreement cannot exceed 1 - |pa - pb| when the rates differ."""
    pe = pa * pb + (1 - pa) * (1 - pb)
    return float((1 - abs(pa - pb) - pe) / (1 - pe)) if pe < 1 else float("nan")


def landis_koch(k: float) -> str:
    """Agreement category of Landis and Koch (1977) for a kappa reported to two decimals:
    slight 0.00-0.20, fair 0.21-0.40, moderate 0.41-0.60, substantial 0.61-0.80,
    almost perfect 0.81-1.00 (poor below 0)."""
    k = round(float(k), 2)
    if k < 0:
        return "poor"
    for upper, name in ((0.20, "slight"), (0.40, "fair"), (0.60, "moderate"), (0.80, "substantial")):
        if k <= upper:
            return name
    return "almost perfect"


def summarize(cls: pd.DataFrame) -> dict:
    """PD rate of each criterion, and percent agreement and Cohen's kappa for each pair."""
    out = {}
    for c in CRITERIA:
        out[f"rate_{c}"] = cls[f"PD_{c}"].mean()
    for x, y in PAIRS:
        a, b = cls[f"PD_{x}"], cls[f"PD_{y}"]
        out[f"agree_{x}_{y}"] = np.mean(a == b)
    for x, y in PAIRS:
        out[f"kappa_{x}_{y}"] = cohen_kappa(cls[f"PD_{x}"], cls[f"PD_{y}"])
    return out
