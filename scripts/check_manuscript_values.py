"""Check that every number reported in the manuscript and its supplementary material is
reproduced by the outputs of this repository.

Each check names the document and the place where a number is printed, the text as printed
(numbers only, as they appear there) and the reproduced values, which come from the files in
outputs/ and from DEFAULT_PARAMS. A printed number matches when it is the reproduced value
rounded to the printed number of decimals (half a unit in the last printed digit). Checks of a
statement rather than a number ("at least", "fair to moderate") test the statement itself.
Rule checks re-derive the PD calls of the per-patient dataset from the rules in Methods 2.3.

Writes outputs/manuscript_values_check.csv and exits with status 1 if any check fails.

Usage:  python scripts/check_manuscript_values.py   (after all other scripts)
"""
import os
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "outputs")
sys.path.insert(0, ROOT)
from psma_sim.model import DEFAULT_PARAMS as P  # noqa: E402


def read(name, **kw):
    return pd.read_csv(os.path.join(OUT, name), **kw)


base = read("rates_concordance_by_scenario.csv", index_col="scenario")
summ = read("sensitivity_summary.csv", index_col=0)
iters = read("sensitivity_iterations.csv")
ranges = read("sensitivity_ranges.csv").set_index("parameter")
pathc = read("pathway_counts.csv", index_col=0)
mech = read("discordance_mechanisms.csv", index_col=0)["n"]
rules = read("discordance_by_rule.csv")
agr = read("agreement_by_scenario.csv")
cal = read("calibration_check_n50000.csv").set_index("quantity")
pts = read("simulated_cohort_per_patient.csv")
table2 = read("table2_rates_agreement_kappa.csv")

SC = {"0%": "conf0", "50%": "conf50", "100%": "conf100"}
NAME = {"PCWG4": "PCWG4", "RECIP": "RECIP 1.0", "PPP": "PPP"}
N = len(pts)


def rate(c, s):
    return 100 * base.loc[s, f"rate_{c}"]


def agree(a, b, s):
    return 100 * base.loc[s, f"agree_{a}_{b}"]


def kappa(a, b, s):
    return base.loc[s, f"kappa_{a}_{b}"]


def ui(metric, s, scale=100.0):
    return [scale * summ.loc[f"{metric}_{SC[s]}", q] for q in ("p2.5", "p97.5")]


def share(metric, s):
    """Percentage of sensitivity-analysis iterations in which an ordering held."""
    return 100 * iters[f"{metric}_{SC[s]}"].mean()


def category(a, b, s):
    r = agr[(agr.criterion_A == NAME[a]) & (agr.criterion_B == NAME[b]) & (agr.scenario == s)]
    return r.landis_koch_category.item()


def calv(q, col="achieved"):
    return float(cal.loc[q, col])


def pct(mask):
    return 100 * float(np.mean(mask))


def mech_n(key):
    return int(mech[key])


def rule_n(first, second, rule=None):
    r = rules[(rules.PD_by == NAME[first]) & (rules.not_PD_by == NAME[second])]
    return int(r.n.sum() if rule is None else r.loc[r.rule == rule, "n"].sum())


# ---------------------------------------------------------------- machinery
# A number: optional minus sign (U+2212, or a hyphen not preceded by a digit, a point or a per cent
# sign), digits with optional thousands separators and decimals. A hyphen after a number is a range
# separator ("18.9-47.5", "5%-25%").
NUM = re.compile(r"(?:(?<![\d.%])[-−])?\d+(?:,\d{3})*(?:\.\d+)?")
rows = []


def _parse(tok):
    neg = tok[0] in "-−"
    body = tok[1:] if neg else tok
    dec = len(body.split(".")[1]) if "." in body else 0
    return (-1 if neg else 1) * float(body.replace(",", "")), dec, "," in body, tok[0] if neg else ""


def check(doc, where, quantity, reported, values=None, ok=None, reproduced=None):
    """Compare the numbers printed in `reported` with `values` (same order and units), or record
    the outcome `ok` of a statement check with its `reproduced` description."""
    if values is not None:
        values = [float(v) for v in np.atleast_1d(values)]
        toks = NUM.findall(reported)
        if len(toks) != len(values):
            raise ValueError(f"{doc}, {where}: {len(toks)} numbers in {reported!r} but {len(values)} values")
        parsed = [_parse(t) for t in toks]
        ok = all(abs(r - v) <= 0.5 * 10 ** -d + 1e-9 for (r, d, _, _), v in zip(parsed, values))
        it = iter(zip(parsed, values))

        def fmt(_m):
            (_, d, comma, minus), v = next(it)
            s = f"{abs(v):,.{d}f}" if comma else f"{abs(v):.{d}f}"
            return ((minus or "−") if v < 0 and float(s.replace(",", "")) != 0 else "") + s

        reproduced = NUM.sub(fmt, reported)
    rows.append({"document": doc, "location": where, "quantity": quantity, "reported": reported,
                 "reproduced": reproduced, "match": bool(ok)})


MS, SU = "Manuscript", "Supplement"

# ======================================================================== Manuscript: Abstract
check(MS, "Abstract, Methods", "Synthetic patients", "1,000", N)
check(MS, "Abstract, Methods", "Model parameters varied in the sensitivity analysis", "17", len(ranges))
check(MS, "Abstract, Methods", "Sensitivity-analysis iterations (random draws)", "1,000", len(iters))
check(MS, "Abstract, Results", "RECIP 1.0 PD rate, 0% confirmed (95% UI)", "32.0% (UI 18.9-47.5%)",
      [rate("RECIP", "0%"), *ui("rate_RECIP", "0%")])
check(MS, "Abstract, Results", "PCWG4 PD rate, 0% confirmed (95% UI)", "36.2% (24.4-50.3%)",
      [rate("PCWG4", "0%"), *ui("rate_PCWG4", "0%")])
check(MS, "Abstract, Results", "PPP PD rate, 0% confirmed (95% UI)", "54.0% (41.4-69.2%)",
      [rate("PPP", "0%"), *ui("rate_PPP", "0%")])
check(MS, "Abstract, Results", "PCWG4 PD rate, 50% and 100% confirmed", "45.3% and 55.3%",
      [rate("PCWG4", "50%"), rate("PCWG4", "100%")])
check(MS, "Abstract, Results", "PPP PD rate, 50% and 100% confirmed", "56.9% and 60.1%",
      [rate("PPP", "50%"), rate("PPP", "100%")])
v = [share("ppp_highest", s) for s in SC]
check(MS, "Abstract, Results", "PPP most inclusive (% of iterations with 0%, 50%, 100% confirmed)", "at least 99.9%",
      ok=round(min(v), 9) >= 99.9, reproduced=", ".join(f"{x:.1f}%" for x in v))
check(MS, "Abstract, Results", "RECIP 1.0 most stringent, 0% confirmed (% of iterations)", "69%",
      share("recip_lowest", "0%"))
v = [share("recip_lowest", s) for s in ("50%", "100%")]
check(MS, "Abstract, Results", "RECIP 1.0 most stringent, 50% and 100% confirmed (% of iterations)",
      "more than 99%", ok=min(v) > 99, reproduced=f"{v[0]:.1f}% and {v[1]:.1f}%")
check(MS, "Abstract, Results", "PCWG4 vs PPP agreement and kappa, 0% confirmed", "81.6%; kappa 0.64",
      [agree("PCWG4", "PPP", "0%"), kappa("PCWG4", "PPP", "0%")])
check(MS, "Abstract, Results", "PCWG4 vs PPP agreement and kappa, 100% confirmed", "91.2%; kappa 0.82",
      [agree("PCWG4", "PPP", "100%"), kappa("PCWG4", "PPP", "100%")])
check(MS, "Abstract, Results", "PCWG4 vs PPP category: 0% substantial, 100% almost perfect",
      "substantial; almost perfect",
      ok=(category("PCWG4", "PPP", "0%"), category("PCWG4", "PPP", "100%")) == ("substantial", "almost perfect"),
      reproduced=f"{category('PCWG4', 'PPP', '0%')}; {category('PCWG4', 'PPP', '100%')}")
check(MS, "Abstract, Results", "RECIP 1.0 vs PCWG4 agreement and kappa, 0% confirmed", "72.8%; kappa 0.40",
      [agree("PCWG4", "RECIP", "0%"), kappa("PCWG4", "RECIP", "0%")])
check(MS, "Abstract, Results", "RECIP 1.0 vs PPP agreement and kappa, 0% confirmed", "74.0%; kappa 0.49",
      [agree("RECIP", "PPP", "0%"), kappa("RECIP", "PPP", "0%")])
lesion_no_recip = mech_n("Lesion-based PD (PCWG4 or PPP) without RECIP PD")
lesion_no_recip_dec = mech_n("  of which net PSMA-TV decrease")
check(MS, "Abstract, Results", "PD by PCWG4 or PPP but not RECIP 1.0; of these, net PSMA-TV decrease (n, %)",
      "242 patients ... 187 (77.3%)", [lesion_no_recip, lesion_no_recip_dec, 100 * lesion_no_recip_dec / lesion_no_recip])

# ======================================================================== Manuscript: Methods
check(MS, "2.1", "Confirmation scenarios (% confirmed)", "0%, 50% and 100%",
      [float(s.rstrip("%")) for s in base.index])
check(MS, "2.2.1", "Baseline PSA target, median (IQR), ng/mL", "139 ng/mL (IQR 37-427 ng/mL)",
      [calv(q, "target") for q in ("Baseline PSA, median (ng/mL)", "Baseline PSA, Q1", "Baseline PSA, Q3")])
check(MS, "2.2.1", "Baseline PSMA-TV target, median (IQR), mL", "708 mL (IQR 242-1,946 mL)",
      [calv(q, "target") for q in ("Baseline PSMA-TV, median (mL)", "Baseline PSMA-TV, Q1", "Baseline PSMA-TV, Q3")])
check(MS, "2.2.1", "Correlation of log PSA and log PSMA-TV (before truncation)", "0.55", P["rho_psa_tv"])
check(MS, "2.2.1", "Truncation ranges: PSA (ng/mL) and PSMA-TV (mL)", "0.5-5,000 ng/mL ... 5-5,000 mL",
      [*P["psa0_cap"], *P["tv0_cap"]])
check(MS, "2.2.3", "Lesion detection threshold (mL)", "0.5 mL", P["detect_ml"])
check(MS, "2.2.3", "Calibration target: PSMA-TV increase of at least 20% (%)", "(36%)",
      calv("PSMA-TV increase >=20% (%)", "target"))
check(MS, "2.2.3", "Calibration targets: PSA decline >=50%, PSA rise >=25% (%), Spearman correlation",
      "(38.7%) ... (32.3%) ... 0.6", [calv("PSA decline >=50% (%)", "target"), calv("PSA rise >=25% (%)", "target"),
                                      calv("Spearman PSA vs PSMA-TV change", "target")])
check(MS, "2.2.3", "PSA progression: relative rise (%) and absolute rise (ng/mL)", "25% and at least 2 ng/mL",
      [100 * P["psa_rise_rel"], P["psa_rise_abs"]])
check(MS, "2.2.4", "Calibration targets: new lesions by PSMA-TV category (%)", "(31%) ... (59%) ... (89%)",
      [calv(f"New lesions | {c} (%)", "target") for c in ("decrease >=30%", "stable", "increase >=20%")])
check(MS, "2.2.4", "Calibration targets: 1, 2-3, 4-5, >=6 new lesions among patients with any (%)",
      "9%, 20%, 18% and 53%", [calv(f"New lesions {c} | any (%)", "target") for c in ("1", "2-3", "4-5", ">=6")])
check(MS, "2.2.4", "New non-pulmonary visceral lesion: % of patients with new lesions; % of cohort",
      "12% ... about 7%", [100 * P["p_new_visceral"], calv("New visceral lesion, all patients (%)")])
sp = P["new_site_probs"]
check(MS, "2.2.4", "Sites of other new lesions: bone, distant nodes, pelvic nodes, lung",
      "0.68, 0.14, 0.12 and 0.06", [sp["bone"], sp["distant_ln"], sp["pelvic_ln"], sp["lung"]])
check(MS, "2.2.4", "Target osseous share of new lesions (%)", "64%", calv("Osseous share of new lesions (%)", "target"))
check(MS, "2.2.4", "Median volume of a new lesion (mL)", "2 mL", P["nl_vol_median"])
check(MS, "2.3.2", "RECIP 1.0 PSMA-TV rise threshold (%)", "20%", 100 * P["recip_tv_rise"])
check(MS, "2.3.3", "PPP criterion C lesion-volume increase threshold (%)", "30%", 100 * P["pppc_growth"])
check(MS, "2.4", "Parameter sets and patients per set in the sensitivity analysis", "1,000 ... 1,000-patient",
      [len(iters), N])

# Rules of Methods 2.3, re-derived from the per-patient dataset
nt, nv, nd = pts.n_new_total, pts.n_new_visceral, pts.n_new_distant
psa_prog = (pts.psa_change >= P["psa_rise_rel"]) & (pts.psa_fu - pts.psa_bl >= P["psa_rise_abs"])
imm = (nv >= 1) | (nt >= 6)
band = ~imm & nt.between(2, 5)
ppp_ab = (nd >= 2) | ((nd == 1) & psa_prog)
ppp_c = ~ppp_ab & (pts.max_existing_lesion_growth >= P["pppc_growth"]) & psa_prog
recip = (nt >= 1) & (pts.tv_change >= P["recip_tv_rise"])
for where, what, cond in [
    ("2.2.3", "PSA progression flag = rise >=25% and >=2 ng/mL", (pts.psa_consistent_progression == 1) == psa_prog),
    ("2.3.1", "PCWG4 PD, 0% confirmed = new non-pulmonary visceral lesion or >=6 new lesions", (pts.PD_PCWG4_conf0 == 1) == imm),
    ("2.3.1", "PCWG4 PD, 100% confirmed = above, or 2-5 new lesions", (pts.PD_PCWG4_conf100 == 1) == (imm | band)),
    ("2.3.2", "RECIP 1.0 PD = >=1 new lesion and PSMA-TV rise >=20% (every scenario)",
     ((pts.PD_RECIP_conf0 == 1) == recip) & (pts.PD_RECIP_conf50 == pts.PD_RECIP_conf0) & (pts.PD_RECIP_conf100 == pts.PD_RECIP_conf0)),
    ("2.3.3", "PPP PD, 0% confirmed = criterion A (>=2 new distant) or B (1 new distant with PSA progression)", (pts.PD_PPP_conf0 == 1) == ppp_ab),
    ("2.3.3", "PPP PD, 100% confirmed = A or B or C (existing lesion +30% with PSA progression)", (pts.PD_PPP_conf100 == 1) == (ppp_ab | ppp_c)),
    ("2.3.1, 2.3.3, Discussion", "Scenarios nested: PD at 0% implies PD at 50% implies PD at 100% (PCWG4, PPP)",
     (pts.PD_PCWG4_conf0 <= pts.PD_PCWG4_conf50) & (pts.PD_PCWG4_conf50 <= pts.PD_PCWG4_conf100)
     & (pts.PD_PPP_conf0 <= pts.PD_PPP_conf50) & (pts.PD_PPP_conf50 <= pts.PD_PPP_conf100)),
]:
    check(MS, where, what, f"holds for all {N:,} patients", ok=bool(np.all(cond)),
          reproduced=f"holds for {int(np.sum(cond)):,} of {N:,} patients")

# ======================================================================== Manuscript: Results
check(MS, "Results, paragraph 1", "Baseline PSA, median (IQR), ng/mL", "130.6 ng/mL (IQR 41.1-443.7)",
      [pts.psa_bl.median(), pts.psa_bl.quantile(.25), pts.psa_bl.quantile(.75)])
check(MS, "Results, paragraph 1", "Baseline PSMA-TV, median (IQR), mL", "789.5 mL (IQR 283.3-1,978.9)",
      [pts.tv_bl_ml.median(), pts.tv_bl_ml.quantile(.25), pts.tv_bl_ml.quantile(.75)])
check(MS, "Results, paragraph 1", "Baseline lesions, median (IQR)", "18 baseline lesions (IQR 11-30)",
      [pts.n_bl_total.median(), pts.n_bl_total.quantile(.25), pts.n_bl_total.quantile(.75)])
check(MS, "Results, paragraph 1", "Change in PSMA-TV, median (IQR), %", "−4.8% (IQR −38.9% to 48.6%)",
      [100 * pts.tv_change.median(), 100 * pts.tv_change.quantile(.25), 100 * pts.tv_change.quantile(.75)])
check(MS, "Results, paragraph 1", "PSMA-TV increase of at least 20% (%)", "37.1%", pct(pts.tv_change >= 0.20))
check(MS, "Results, paragraph 1", "Any new lesion; >=2; >=6 new lesions; new non-pulmonary visceral lesion (%)",
      "58.9% ... 54.9% ... 33.6% ... 7.1%", [pct(nt >= 1), pct(nt >= 2), pct(nt >= 6), pct(nv >= 1)])
check(MS, "Results, paragraph 1", "PCWG4 confirmation band (2-5 new lesions, no new visceral lesion), n (%)",
      "191 patients (19.1%)", [pathc.loc["PCWG4_band", "0%"], 100 * pathc.loc["PCWG4_band", "0%"] / N])
check(MS, "Results, paragraph 1", "PSA decline of at least 50%; PSA progression (%)", "40.6% ... 29.7%",
      [pct(pts.psa_change <= -0.5), pct(psa_prog)])
check(MS, "Results, paragraph 2", "RECIP 1.0, PCWG4 and PPP PD rates, 0% confirmed (95% UI)",
      "32.0% ... (UI 18.9-47.5%), ... 36.2% (UI 24.4-50.3%) ... 54.0% (UI 41.4-69.2%)",
      [rate("RECIP", "0%"), *ui("rate_RECIP", "0%"), rate("PCWG4", "0%"), *ui("rate_PCWG4", "0%"),
       rate("PPP", "0%"), *ui("rate_PPP", "0%")])
check(MS, "Results, paragraph 2", "PPP PD by criterion A; by criterion B; awaiting confirmation under criterion C (n)",
      "524 ... 16 ... 61", [pathc.loc[k, "0%"] for k in ("PPP_A", "PPP_B", "PPP_C_pending")])
check(MS, "Results, paragraph 2", "PCWG4 at 50% and 100%; PPP at 50% and 100% confirmed (%)",
      "45.3% and 55.3% ... 56.9% and 60.1%",
      [rate("PCWG4", "50%"), rate("PCWG4", "100%"), rate("PPP", "50%"), rate("PPP", "100%")])
check(MS, "Results, paragraph 2", "RECIP 1.0 rate unchanged by confirmation", "unchanged",
      ok=base.rate_RECIP.nunique() == 1, reproduced=", ".join(f"{100 * x:.1f}%" for x in base.rate_RECIP))
check(MS, "Results, paragraph 2", "Patients whose classification confirmation can change: PCWG4 band, PPP criterion C (n)",
      "191 ... 61", [pathc.loc["PCWG4_band", "0%"], pathc.loc["PPP_C_pending", "0%"]])
check(MS, "Results, paragraph 2", "Rise in PD rate per 10% more confirmed: PCWG4, PPP (percentage points)",
      "about 1.9 percentage points ... about 0.6 points",
      [(rate("PCWG4", "100%") - rate("PCWG4", "0%")) / 10, (rate("PPP", "100%") - rate("PPP", "0%")) / 10])
check(MS, "Results, paragraph 3", "PCWG4 vs PPP: agreement and kappa at 0% and at 100% confirmed",
      "(81.6%; kappa 0.64) ... (91.2%; kappa 0.82)",
      [agree("PCWG4", "PPP", "0%"), kappa("PCWG4", "PPP", "0%"), agree("PCWG4", "PPP", "100%"), kappa("PCWG4", "PPP", "100%")])
cats = {category(a, b, s) for a, b in (("PCWG4", "RECIP"), ("RECIP", "PPP")) for s in SC}
check(MS, "Results, paragraph 3", "Agreement involving RECIP 1.0 is fair to moderate in every scenario",
      "fair to moderate", ok=cats <= {"fair", "moderate"}, reproduced=", ".join(sorted(cats)))
kr = [kappa("PCWG4", "RECIP", s) for s in SC]
kp = [kappa("RECIP", "PPP", s) for s in SC]
check(MS, "Results, paragraph 3", "Range of kappa across scenarios: RECIP 1.0 vs PCWG4; RECIP 1.0 vs PPP",
      "0.40 to 0.49 ... 0.41 to 0.49", [min(kr), max(kr), min(kp), max(kp)])
check(MS, "Results, paragraph 4", "PD by PCWG4 or PPP but not RECIP 1.0 (n); all with PSMA-TV increase below 20%",
      "All 242", lesion_no_recip)
check(MS, "Results, paragraph 4", "... of which PSMA-TV increase below 20% (n)", "242",
      mech_n("  of which PSMA-TV increase <20%"))
check(MS, "Results, paragraph 4", "... of which net PSMA-TV decrease, n (%)", "187 of them (77.3%)",
      [lesion_no_recip_dec, 100 * lesion_no_recip_dec / lesion_no_recip])
n_ppp_pcwg4 = mech_n("PPP+ PCWG4-: total")
n_ppp_pcwg4_band = mech_n("PPP+ PCWG4-: in PCWG4 confirmation band")
check(MS, "Results, paragraph 4", "PD by PPP but not PCWG4; of these in the PCWG4 confirmation band, n (%)",
      "181 patients ... 174 (96.1%)", [n_ppp_pcwg4, n_ppp_pcwg4_band, 100 * n_ppp_pcwg4_band / n_ppp_pcwg4])
check(MS, "Results, paragraph 4", "PD by RECIP 1.0 but not PPP; PD by PCWG4 but not PPP (n)", "only 20 ... only 3",
      [mech_n("RECIP+ PPP-: total"), mech_n("PCWG4+ PPP-: total")])
check(MS, "Results, paragraph 4", "PD by PCWG4 only vs RECIP 1.0; RECIP 1.0 only vs PCWG4; of these, in the PCWG4 band (n)",
      "157 ... 115 ... Of these 115, 100", [mech_n("PCWG4+ RECIP-: total"), mech_n("RECIP+ PCWG4-: total"),
                                             mech_n("RECIP+ PCWG4-: total"), mech_n("RECIP+ PCWG4-: in PCWG4 confirmation band")])
v = [share("ppp_highest", s) for s in SC]
check(MS, "Results, paragraph 5", "PPP highest rate in at least 99.9% of iterations in every scenario (% at 0%, 50%, 100%)",
      "at least 99.9%", ok=round(min(v), 9) >= 99.9, reproduced=", ".join(f"{x:.1f}%" for x in v))
check(MS, "Results, paragraph 5", "RECIP 1.0 lowest rate, 0% confirmed (% of iterations)", "69.4%",
      share("recip_lowest", "0%"))
check(MS, "Results, paragraph 5", "RECIP 1.0 lowest rate, 50% and 100% confirmed (% of iterations)", "99.4% and 100%",
      [share("recip_lowest", "50%"), share("recip_lowest", "100%")])

# ======================================================================== Manuscript: Discussion, Conclusion
r0 = [rate(c, "0%") for c in ("PCWG4", "RECIP", "PPP")]
check(MS, "Discussion, paragraph 1", "Range of PD rates at 0% confirmed; highest rate with confirmation (%)",
      "32.0% ... 54.0% ... 60.1%", [min(r0), max(r0), max(rate(c, s) for c in ("PCWG4", "RECIP", "PPP") for s in SC)])
kmax = max(max(kr), max(kp))
check(MS, "Discussion, paragraph 1", "Kappa of RECIP 1.0 with either lesion-based criterion no better than moderate",
      "no better than moderate", ok=round(kmax, 2) <= 0.60, reproduced=f"highest kappa {kmax:.2f}")
check(MS, "Discussion, paragraph 2", "More than three-quarters of lesion-based PD without RECIP 1.0 PD had a net decrease",
      "more than three-quarters", ok=lesion_no_recip_dec / lesion_no_recip > 0.75,
      reproduced=f"{100 * lesion_no_recip_dec / lesion_no_recip:.1f}%")
check(MS, "Discussion, paragraph 3", "About one in five patients in the PCWG4 confirmation band", "one in five",
      ok=abs(pathc.loc["PCWG4_band", "0%"] / N - 0.2) < 0.025, reproduced=f"{100 * pathc.loc['PCWG4_band', '0%'] / N:.1f}%")
check(MS, "Discussion, paragraph 3", "Nearly all PD by PPP but not PCWG4 were in the band", "nearly all",
      ok=n_ppp_pcwg4_band / n_ppp_pcwg4 > 0.95, reproduced=f"{100 * n_ppp_pcwg4_band / n_ppp_pcwg4:.1f}%")
check(MS, "Discussion, paragraph 3", "Full confirmation raised PCWG4 vs PPP agreement above 90%", "above 90%",
      ok=agree("PCWG4", "PPP", "100%") > 90, reproduced=f"{agree('PCWG4', 'PPP', '100%'):.1f}%")
check(MS, "Discussion, paragraph 3", "Half confirmation: RECIP 1.0 most stringent in nearly all parameter sets",
      "nearly all", ok=share("recip_lowest", "50%") > 99, reproduced=f"{share('recip_lowest', '50%'):.1f}%")
a0 = [agree(a, b, "0%") for a, b in (("PCWG4", "RECIP"), ("PCWG4", "PPP"), ("RECIP", "PPP"))]
k0 = [kappa(a, b, "0%") for a, b in (("PCWG4", "RECIP"), ("PCWG4", "PPP"), ("RECIP", "PPP"))]
check(MS, "Conclusion", "PD rates at 0% confirmed and highest with confirmation (%)", "32.0% to 54.0% ... 60.1%",
      [min(r0), max(r0), max(rate(c, "100%") for c in ("PCWG4", "RECIP", "PPP"))])
check(MS, "Conclusion", "Range of pairwise agreement (%) and kappa, 0% confirmed", "72.8% to 81.6% (kappa 0.40 to 0.64)",
      [min(a0), max(a0), min(k0), max(k0)])

# ======================================================================== Manuscript: Table II
T2 = {  # measure: (0%, 50%, 100%) as printed
    ("rate", "PCWG4"): ("36.2 (24.4-50.3)", "45.3 (33.8-59.6)", "55.3 (41.8-69.6)"),
    ("rate", "RECIP"): ("32.0 (18.9-47.5)", "32.0 (18.9-47.5)", "32.0 (18.9-47.5)"),
    ("rate", "PPP"): ("54.0 (41.4-69.2)", "56.9 (44.4-72.4)", "60.1 (47.6-75.5)"),
    ("agree", "PCWG4_RECIP"): ("72.8 (66.2-80.8)", "72.5 (65.0-80.9)", "73.7 (62.3-82.4)"),
    ("agree", "PCWG4_PPP"): ("81.6 (71.0-87.7)", "86.6 (79.2-90.5)", "91.2 (84.7-94.8)"),
    ("agree", "RECIP_PPP"): ("74.0 (63.8-83.3)", "71.3 (60.5-79.8)", "68.1 (57.8-77.2)"),
    ("kappa", "PCWG4_RECIP"): ("0.40 (0.28-0.54)", "0.43 (0.30-0.59)", "0.49 (0.31-0.65)"),
    ("kappa", "PCWG4_PPP"): ("0.64 (0.46-0.75)", "0.74 (0.59-0.81)", "0.82 (0.68-0.89)"),
    ("kappa", "RECIP_PPP"): ("0.49 (0.33-0.66)", "0.45 (0.29-0.60)", "0.41 (0.26-0.55)"),
}
CATS = {"PCWG4_RECIP": ("fair", "moderate", "moderate"), "PCWG4_PPP": ("substantial", "substantial", "almost perfect"),
        "RECIP_PPP": ("moderate", "moderate", "moderate")}
LABEL = {"PCWG4": "PCWG4", "RECIP": "RECIP 1.0", "PPP": "PPP", "PCWG4_RECIP": "PCWG4 vs RECIP 1.0",
         "PCWG4_PPP": "PCWG4 vs PPP", "RECIP_PPP": "RECIP 1.0 vs PPP"}
KIND = {"rate": "Progression rate (%)", "agree": "Pairwise agreement (%)", "kappa": "Cohen's kappa"}
for (kind, key), printed in T2.items():
    for s, text in zip(SC, printed):
        metric = f"{kind}_{key}"
        scale = 1.0 if kind == "kappa" else 100.0
        check(MS, f"Table II, {s} confirmed", f"{KIND[kind]}: {LABEL[key]} (95% UI)", text,
              [scale * base.loc[s, metric], *ui(metric, s, scale)])
        row = table2[table2.measure == LABEL[key]]
        row = row[row.section == KIND[kind]]
        check(MS, f"Table II, {s} confirmed", f"{KIND[kind]}: {LABEL[key]}, as written in "
              "outputs/table2_rates_agreement_kappa.csv", text, ok=row[f"{s} confirmed"].item() == text,
              reproduced=row[f"{s} confirmed"].item())
for key, printed in CATS.items():
    a, b = key.split("_")
    for s, text in zip(SC, printed):
        check(MS, f"Table II, {s} confirmed", f"Agreement category: {LABEL[key]}", text, ok=category(a, b, s) == text,
              reproduced=category(a, b, s))

# ======================================================================== Manuscript: Figure 5
for (first, second), total, segs in [
    (("PCWG4", "RECIP"), 157, {"tv_decrease": 118, "tv_rise_lt20": 39}),
    (("RECIP", "PCWG4"), 115, {"pcwg4_band": 100, "single_new": 15}),
    (("PPP", "PCWG4"), 181, {"pcwg4_band": 174, "single_new": 7}),
    (("PCWG4", "PPP"), 3, {"one_distant_no_psa": 3}),
    (("PPP", "RECIP"), 240, {"tv_decrease": 186, "tv_rise_lt20": 54}),
    (("RECIP", "PPP"), 20, {"one_distant_no_psa": 16, "local_only": 4}),
]:
    check(MS, "Figure 5", f"PD by {NAME[first]}, not {NAME[second]}: total (printed at the bar end) and segments "
          f"({', '.join(segs)})", f"{total} = " + " + ".join(str(x) for x in segs.values()),
          [rule_n(first, second), *[rule_n(first, second, r) for r in segs]])

# ======================================================================== Supplement
check(SU, "Section I", "Correlation rho of log PSA and log PSMA-TV", "ρ = 0.55", P["rho_psa_tv"])
check(SU, "Section I", "Truncation ranges: PSA (ng/mL), PSMA-TV (mL)", "0.5-5,000 ng/mL ... 5-5,000 mL",
      [*P["psa0_cap"], *P["tv0_cap"]])
check(SU, "Section I", "Underlying log-normal: PSA median (IQR), ng/mL; PSMA-TV median (IQR), mL",
      "236.2 ng/mL (IQR 59.8-932.3) ... 1,653 mL (IQR 412-6,639)",
      [P["psa0_median"], P["psa0_q1"], P["psa0_q3"], P["tv0_median"], P["tv0_q1"], P["tv0_q3"]])
check(SU, "Section I", "Targets: PSA median (IQR), ng/mL; PSMA-TV median (IQR), mL", "139 ng/mL (IQR 37-427) and 708 mL (IQR 242-1,946)",
      [calv(q, "target") for q in ("Baseline PSA, median (ng/mL)", "Baseline PSA, Q1", "Baseline PSA, Q3",
                                   "Baseline PSMA-TV, median (mL)", "Baseline PSMA-TV, Q1", "Baseline PSMA-TV, Q3")])
check(SU, "Section I", "50,000-patient run: retained PSA median (IQR), ng/mL; PSMA-TV median (IQR), mL",
      "132.3 ng/mL (IQR 38.5-432.9) and 735 mL (IQR 238-1,869)",
      [calv(q) for q in ("Baseline PSA, median (ng/mL)", "Baseline PSA, Q1", "Baseline PSA, Q3",
                         "Baseline PSMA-TV, median (mL)", "Baseline PSMA-TV, Q1", "Baseline PSMA-TV, Q3")])
check(SU, "Section I", "50,000-patient run: Spearman correlation of baseline PSA and PSMA-TV "
      "(0.36 in the 1,000-patient base-case cohort, Supplementary Table I)", "0.38",
      calv("Spearman baseline PSA vs PSMA-TV (after truncation)"))
check(SU, "Section II", "Baseline lesions at median PSMA-TV; slope; median PSMA-TV (mL); residual SD; limits",
      "ln 18 + 0.45 (ln PSMA-TV₀ − ln708) + e, e ∼ N(0, 0.42²) ... 1-80",
      [P["n0_at_median_tv"], P["n0_slope"], P["tv0_target_median"], 0, P["n0_sd"], *P["n0_cap"]])
check(SU, "Section II", "Sensitivity range of baseline lesions at the median volume", "varied from 10 to 30",
      [ranges.loc["n0_at_median_tv", "low"], ranges.loc["n0_at_median_tv", "high"]])
vw = P["vol_weight"]
check(SU, "Section II", "Dirichlet concentration: 0.9 times site factors (bone, pelvic, distant nodes, viscera, lung)",
      "0.9 times ... 1.0 ... 1.3 ... 1.2 ... 1.8 ... 0.8",
      [P["dirichlet_alpha"], vw["bone"], vw["pelvic_ln"], vw["distant_ln"], vw["visceral"], vw["lung"]])
pi, cw = P["p_involved"], P["count_weight"]
check(SU, "Section III", "Involvement probabilities (bone, pelvic nodes, distant nodes, viscera, lung)",
      "0.92 ... 0.50 ... 0.45 ... 0.15 ... 0.09", [pi[c] for c in ("bone", "pelvic_ln", "distant_ln", "visceral", "lung")])
check(SU, "Section III", "Allocation weights (same order)", "6.0, 1.5, 1.5, 0.6 and 0.4",
      [cw[c] for c in ("bone", "pelvic_ln", "distant_ln", "visceral", "lung")])
check(SU, "Section IV", "Response of existing disease mu_R, sigma_R; lesion heterogeneity sigma_L",
      "μ_(R) = −0.083 and σ_(R) = 0.599 ... σ_(L) = 0.50", [P["lnR_mean"], P["lnR_sd"], P["lesion_sd"]])
check(SU, "Section IV", "Detection threshold (mL); new-lesion volume median (mL) and log SD", "0.5 mL ... N(ln 2, 0.8²)",
      [P["detect_ml"], P["nl_vol_median"], P["nl_vol_sd"]])
check(SU, "Section V", "PSA change alpha, beta, SD of epsilon", "α = −0.288, β = 1.156 and σ_(ε) = 0.973",
      [P["psa_alpha"], P["psa_beta"], P["psa_sd"]])
check(SU, "Section V", "Targets: PSA decline >=50%, rise >=25% (%), Spearman correlation", "(38.7%) ... (32.3%) ... 0.6",
      [calv("PSA decline >=50% (%)", "target"), calv("PSA rise >=25% (%)", "target"), calv("Spearman PSA vs PSMA-TV change", "target")])
check(SU, "Section V", "PSA progression: rise of at least 25% and at least 2 ng/mL", "25% ... 2 ng/mL",
      [100 * P["psa_rise_rel"], P["psa_rise_abs"]])
check(SU, "Section VI", "New-lesion logistic intercept b0 and slope b1", "0.658 ... 1.947", [P["nl_a"], P["nl_b"]])
check(SU, "Section VI", "Targets: new lesions by PSMA-TV category (%)", "(31%) ... (59%) ... (89%)",
      [calv(f"New lesions | {c} (%)", "target") for c in ("decrease >=30%", "stable", "increase >=20%")])
check(SU, "Section VI", "New-lesion count mu_N, sigma_N, upper limit", "1.737 ... 1.230 ... 50",
      [P["nlc_mu"], P["nlc_sd"], P["nlc_cap"]])
check(SU, "Section VI", "New visceral lesion in % of patients with new lesions; second one in % of these", "12% ... 30%",
      [100 * P["p_new_visceral"], 100 * P["p_second_visceral"]])
check(SU, "Section VI", "Sites of other new lesions: bone, distant nodes, pelvic nodes, lung", "0.68, 0.14, 0.12 and 0.06",
      [sp["bone"], sp["distant_ln"], sp["pelvic_ln"], sp["lung"]])
check(SU, "Section VII", "Parameters varied; iterations; patients per iteration", "17 ... 1,000 ... 1,000",
      [len(ranges), len(iters), N])
check(SU, "Section VII", "Confirmation scenarios in every iteration (% confirmed)", "0%, 50% and 100%",
      [float(c.split("conf")[1]) for c in iters.columns if c.startswith("rate_PCWG4_conf")])
pp = agr[(agr.criterion_A == "PCWG4") & (agr.criterion_B == "PPP") & (agr.scenario == "0%")].iloc[0]
check(SU, "Section VIII", "PCWG4 vs PPP, 0% confirmed: kappa, maximum kappa, PD rates (%), PD by PPP only, PD by PCWG4 only",
      "kappa of 0.64 ... maximum of 0.65 ... 36.2% and 54.0% ... (181 ... only 3",
      [pp.kappa, pp.kappa_max, 100 * pp.rate_A, 100 * pp.rate_B, pp.n_PD_B_only, pp.n_PD_A_only])

# Supplementary Table I
S1 = "Supplementary Table I"
check(SU, S1, "Baseline PSA: truncation; target median (IQR); underlying median (IQR); achieved (n = 50,000)",
      "0.5-5,000 ... 139 ng/mL (IQR 37-427) ... 236.2 (IQR 59.8-932.3) ... 132.3 (38.5-432.9)",
      [*P["psa0_cap"], *[calv(q, "target") for q in ("Baseline PSA, median (ng/mL)", "Baseline PSA, Q1", "Baseline PSA, Q3")],
       P["psa0_median"], P["psa0_q1"], P["psa0_q3"],
       *[calv(q) for q in ("Baseline PSA, median (ng/mL)", "Baseline PSA, Q1", "Baseline PSA, Q3")]])
check(SU, S1, "Baseline PSMA-TV: truncation; target median (IQR); underlying median (IQR); achieved (n = 50,000)",
      "5-5,000 ... 708 mL (IQR 242-1,946) ... 1,653 (IQR 412-6,639) ... 735 (238-1,869)",
      [*P["tv0_cap"], *[calv(q, "target") for q in ("Baseline PSMA-TV, median (mL)", "Baseline PSMA-TV, Q1", "Baseline PSMA-TV, Q3")],
       P["tv0_median"], P["tv0_q1"], P["tv0_q3"],
       *[calv(q) for q in ("Baseline PSMA-TV, median (mL)", "Baseline PSMA-TV, Q1", "Baseline PSMA-TV, Q3")]])
check(SU, S1, "Sensitivity ranges of the PSA and PSMA-TV medians", "Median 42-485 ng/mL ... Median 357-731 mL",
      [*ranges.loc["psa0_median", ["low", "high"]], *ranges.loc["tv0_median", ["low", "high"]]])
check(SU, S1, "Correlation of log PSA0 and log PSMA-TV0: value; Spearman in the base-case cohort; range",
      "0.55 ... Spearman 0.36 ... 0.3-0.8",
      [P["rho_psa_tv"], stats.spearmanr(pts.psa_bl, pts.tv_bl_ml)[0], *ranges.loc["rho_psa_tv", ["low", "high"]]])
check(SU, S1, "Baseline lesion count: model; median (IQR) in the base-case cohort; range",
      "ln 18 + 0.45 (ln PSMA-TV₀ - ln 708) + e, e ~ N(0, 0.42²); limited to 1-80 ... Median 18 (IQR 11-30) ... 10-30",
      [P["n0_at_median_tv"], P["n0_slope"], P["tv0_target_median"], 0, P["n0_sd"], *P["n0_cap"],
       pts.n_bl_total.median(), pts.n_bl_total.quantile(.25), pts.n_bl_total.quantile(.75),
       *ranges.loc["n0_at_median_tv", ["low", "high"]]])
check(SU, S1, "Compartment involvement probabilities", "0.92 ... 0.50 ... 0.45 ... 0.15 ... 0.09",
      [pi[c] for c in ("bone", "pelvic_ln", "distant_ln", "visceral", "lung")])
check(SU, S1, "Lesion allocation weights", "6.0 ... 1.5 ... 1.5 ... 0.6 ... 0.4",
      [cw[c] for c in ("bone", "pelvic_ln", "distant_ln", "visceral", "lung")])
check(SU, S1, "Dirichlet concentration of lesion volumes", "0.9 times 1.0 ... 1.3 ... 1.2 ... 1.8 ... 0.8",
      [P["dirichlet_alpha"], vw["bone"], vw["pelvic_ln"], vw["distant_ln"], vw["visceral"], vw["lung"]])
q = ["PSMA-TV change, Q1 (%)", "PSMA-TV change, median (%)", "PSMA-TV change, Q3 (%)"]
check(SU, S1, "Response ln R: N(mean, SD^2); achieved and target quartiles of PSMA-TV change (%)",
      "N(-0.083, 0.599²) ... quartiles -38.1%, -3.4%, 49.3% (target -39.8%, -2.2%, 46.2%)",
      [P["lnR_mean"], P["lnR_sd"], *[calv(x) for x in q], *[calv(x, "target") for x in q]])
q = ["PSMA-TV decrease >=30% (%)", "PSMA-TV stable (%)", "PSMA-TV increase >=20% (%)"]
check(SU, S1, "PSMA-TV decrease >=30%, stable, increase >=20%: achieved (target), %",
      "31.2% (41.9%) ... 32.0% (21.8%) ... 36.8% (36.3%)",
      [x for qq in q for x in (calv(qq), calv(qq, "target"))])
check(SU, S1, "Sensitivity range of ln R: mean +/-, SD +/- %", "Mean ±0.25; SD ±25%",
      [(ranges.loc["lnR_mean", "high"] - ranges.loc["lnR_mean", "low"]) / 2,
       100 * (ranges.loc["lnR_sd", "high"] / P["lnR_sd"] - 1)])
check(SU, S1, "Lesion-level heterogeneity sigma_L; range", "0.50 ... 0.3-0.8",
      [P["lesion_sd"], *ranges.loc["lesion_sd", ["low", "high"]]])
check(SU, S1, "Detection threshold (mL)", "0.5 mL", P["detect_ml"])
q = ["New lesions | decrease >=30% (%)", "New lesions | stable (%)", "New lesions | increase >=20% (%)"]
check(SU, S1, "P(any new lesion): b0, b1; achieved by category (target); overall (target), %",
      "b₀ = 0.658, b₁ = 1.947 ... 28.7%, 61.0% and 84.7% ... (target 31%, 59%, 89%); 59.6% overall (58%)",
      [P["nl_a"], P["nl_b"], *[calv(x) for x in q], *[calv(x, "target") for x in q],
       calv("Any new lesion (%)"), calv("Any new lesion (%)", "target")])
check(SU, S1, "Sensitivity range: b0 +/-, b1 +/- %", "b₀ ±0.5; b₁ ±50%",
      [(ranges.loc["nl_a", "high"] - ranges.loc["nl_a", "low"]) / 2, 100 * (ranges.loc["nl_b", "high"] / P["nl_b"] - 1)])
q = ["New lesions 1 | any (%)", "New lesions 2-3 | any (%)", "New lesions 4-5 | any (%)", "New lesions >=6 | any (%)"]
check(SU, S1, "Number of new lesions: mu_N, sigma_N, limit; achieved 1, 2-3, 4-5, >=6 (target), %",
      "μ_(N) = 1.737, σ_(N) = 1.230, limited to 50 ... 7.9%, 22.6%, 15.5%, 54.1% (target 8.9%, 20.0%, 17.8%, 53.3%)",
      [P["nlc_mu"], P["nlc_sd"], P["nlc_cap"], *[calv(x) for x in q], *[calv(x, "target") for x in q]])
check(SU, S1, "Sensitivity range: mu_N +/-, sigma_N +/- %", "±0.4; ±25%",
      [(ranges.loc["nlc_mu", "high"] - ranges.loc["nlc_mu", "low"]) / 2, 100 * (ranges.loc["nlc_sd", "high"] / P["nlc_sd"] - 1)])
check(SU, S1, "New non-pulmonary visceral lesion: % of patients with new lesions; second one; achieved (target) % of all; range",
      "12% ... 30% ... 7.0% of all patients (about 7%) ... 5%-25%",
      [100 * P["p_new_visceral"], 100 * P["p_second_visceral"], calv("New visceral lesion, all patients (%)"),
       calv("New visceral lesion, all patients (%)", "target"), *(100 * ranges.loc["p_new_visceral", ["low", "high"]])])
check(SU, S1, "Sites of other new lesions; osseous share achieved (target); pelvic-share range",
      "Bone 0.68, distant nodes 0.14, pelvic nodes 0.12, lung 0.06 ... 67.1% ... (64% ... Pelvic share 5%-25%",
      [sp["bone"], sp["distant_ln"], sp["pelvic_ln"], sp["lung"], calv("Osseous share of new lesions (%)"),
       calv("Osseous share of new lesions (%)", "target"), *(100 * ranges.loc["pelvic_share", ["low", "high"]])])
check(SU, S1, "Volume of each new lesion: median (mL), log SD; range of the median (mL)", "N(ln 2 mL, 0.8²) ... Median 1-5 mL",
      [P["nl_vol_median"], P["nl_vol_sd"], *ranges.loc["nl_vol_median", ["low", "high"]]])
check(SU, S1, "PSA change alpha, beta, SD; achieved (target) decline >=50%, rise >=25%, Spearman",
      "α = -0.288, β = 1.156, SD of ε = 0.973 ... 38.3% (38.7%); ... 32.6% (32.3%); ... 0.60 (0.60)",
      [P["psa_alpha"], P["psa_beta"], P["psa_sd"],
       calv("PSA decline >=50% (%)"), calv("PSA decline >=50% (%)", "target"),
       calv("PSA rise >=25% (%)"), calv("PSA rise >=25% (%)", "target"),
       calv("Spearman PSA vs PSMA-TV change"), calv("Spearman PSA vs PSMA-TV change", "target")])
check(SU, S1, "Sensitivity range: alpha +/-, beta +/- %, SD +/- %", "α ±0.3; β ±50%; SD ±25%",
      [(ranges.loc["psa_alpha", "high"] - ranges.loc["psa_alpha", "low"]) / 2,
       100 * (ranges.loc["psa_beta", "high"] / P["psa_beta"] - 1), 100 * (ranges.loc["psa_sd", "high"] / P["psa_sd"] - 1)])
check(SU, S1, "Classification thresholds: PSA rise (%), absolute (ng/mL); RECIP 1.0 (%); PPP criterion C (%)",
      "rise ≥25% and ≥2 ng/mL; ... ≥20%; ... ≥30%",
      [100 * P["psa_rise_rel"], P["psa_rise_abs"], 100 * P["recip_tv_rise"], 100 * P["pppc_growth"]])

# ---------------------------------------------------------------- report
res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUT, "manuscript_values_check.csv"), index=False)
bad = res[~res.match]
print(f"{len(res)} checks: {int(res.match.sum())} reproduced, {len(bad)} not reproduced")
pd.set_option("display.width", 250)
pd.set_option("display.max_colwidth", 120)
if len(bad):
    print(bad[["document", "location", "quantity", "reported", "reproduced"]].to_string(index=False))
    sys.exit(1)
