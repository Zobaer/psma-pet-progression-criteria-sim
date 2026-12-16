# Model parameters

All values are in `DEFAULT_PARAMS` in `psma_sim/model.py`. "Calibrated" values were fitted with
`scripts/calibrate.py`; `scripts/check_calibration.py` compares a 50,000-patient cohort with the
targets and writes `outputs/calibration_check_n50000.csv`. The last column gives the range used in
the probabilistic sensitivity analysis (`outputs/sensitivity_ranges.csv`).

Calibration sources: Gafita et al., J Nucl Med 2022 (RECIP 1.0 development cohort, n = 124,
PSMA-PET at baseline and 12 weeks; values as corrected in the erratum, J Nucl Med 2023;64:1503); Djaileb et al., J Nucl Med 2026 (same 124 patients);
Telli et al., EJNMMI 2026 (n = 84); Yadav et al., J Nucl Med 2026 (n = 361);
Bailly et al., J Nucl Med 2026 (n = 3,709); Hartrampf et al., J Nucl Med 2024;
Murthy et al., Eur J Hybrid Imaging 2023.

## Baseline

| Parameter | Value | Basis | Target (achieved, n = 50,000) | Sensitivity range |
|---|---|---|---|---|
| Baseline PSA | Underlying log-normal: median 236.2, Q1 59.8, Q3 932.3 ng/mL; truncated to 0.5-5,000 | Fitted so the truncated draws match Gafita 2022 | 139 (37-427) ng/mL; achieved 132 (39-433) | Median 42-485 ng/mL (Bailly 2026 to Telli 2026) |
| Baseline PSMA-TV | Underlying log-normal: median 1,653.2, Q1 411.7, Q3 6,638.5 mL; truncated to 5-5,000 | Fitted so the truncated draws match Djaileb 2026 | 708 (242-1,946) mL; achieved 735 (238-1,869) | Median 357-731 mL (Telli 2026 to Hartrampf 2024) |
| PSA-TV correlation (log scale) | 0.55 before truncation | Assumption | Not a target; Spearman after truncation 0.36 in the 1,000-patient base case (0.38, n = 50,000) | 0.3-0.8 |
| Baseline lesion count | 18 at median PSMA-TV; log-log slope 0.45; SD 0.42; 1-80 | Assumption | Median 18 | 10-30 at median PSMA-TV |
| Compartment involvement | Bone 0.92, pelvic nodes 0.50, distant nodes 0.45, non-pulmonary viscera 0.15, lung 0.09 | Metastatic sites in Gafita 2022 and Bailly 2026 | Not a target | Not varied |
| Lesion allocation weights | Bone 6, pelvic nodes 1.5, distant nodes 1.5, viscera 0.6, lung 0.4 | Assumption (bone-predominant disease) | Not a target | Not varied |
| Lesion volumes | Dirichlet shares of PSMA-TV (alpha 0.9; volume weights bone 1.0, pelvic 1.3, distant nodes 1.2, viscera 1.8, lung 0.8) | Assumption; sum equals PSMA-TV exactly | Not a target | Not varied |

## Interim scan

| Parameter | Value | Basis | Target (achieved) | Sensitivity range |
|---|---|---|---|---|
| Response of existing disease, ln R | Normal(-0.083, 0.599) | Calibrated to Gafita 2022 | PSMA-TV change Q1, median, Q3 -39.8%, -2.2%, 46.2% (-38.1%, -3.4%, 49.3%); increase of 20% or more 36.3% (36.8%) | Mean ±0.25; SD ±25% |
| Lesion-level heterogeneity | Log-normal SD 0.50 | Assumption | Not a target | 0.3-0.8 |
| Detection threshold | 0.5 mL | Assumption | Not a target | Not varied |
| P(any new lesion) | logistic(0.658 + 1.947 ln R) | Calibrated to Gafita 2022 | 28%, 61%, 87% by volume category (28.7%, 61.0%, 84.7%); overall 58% (59.6%) | Intercept ±0.5; slope ±50% |
| Number of new lesions, given any | ceil(exp(1.737 + 1.230 Z)), at most 50 | Fitted to Telli 2026 | 1, 2-3, 4-5, 6 or more: 8.9%, 20.0%, 17.8%, 53.3% (7.9%, 22.6%, 15.5%, 54.1%) | Location ±0.4; spread ±25% |
| New-lesion sites | Bone 0.68, distant nodes 0.14, pelvic nodes 0.12, lung 0.06 | Yadav 2026 | About 64% osseous (67.1%) | Pelvic share 5%-25% |
| New non-pulmonary visceral lesion | 12% of patients with new lesions; a second one in 30% | Yadav 2026 | About 7% of all patients (7.0%) | 5%-25% |
| New-lesion volume | Log-normal, median 2.0 mL, log SD 0.8 | Assumption | Not a target | Median 1-5 mL |
| PSA change | ln(PSA1/PSA0) = -0.288 + 1.156 ln(PSMA-TV1/PSMA-TV0) + N(0, 0.973) | Calibrated to Gafita 2022 | PSA decline of 50% or more 38.7% (38.3%); rise of 25% or more 32.3% (32.6%); Spearman 0.6 (0.60) | Intercept ±0.3; slope ±50%; SD ±25% |

The response model cannot match both the published quartiles of PSMA-TV change and the split
between decrease of 30% or more (37.1%) and stable disease (26.6%); achieved values are 31.2% and
32.0%. The fit favours the proportion with an increase of 20% or more, which RECIP 1.0 uses.

## Classification thresholds (fixed)

| Rule | Value |
|---|---|
| PSA progression | Rise of at least 25% and at least 2 ng/mL from baseline |
| RECIP 1.0 | PSMA-TV increase of at least 20% with at least one new lesion |
| PCWG4 | New non-pulmonary visceral lesion or 6 or more new lesions; 2-5 new lesions need confirmation |
| PPP criterion C | Volume increase of at least 30% in any existing lesion, with PSA progression; needs confirmation |
| Confirmation scenarios | 0%, 50%, 100% confirmed; one uniform draw per patient, so scenarios are nested |
