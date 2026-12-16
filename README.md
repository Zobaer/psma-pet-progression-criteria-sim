# PSMA-PET progression criteria: a lesion-level simulation of PCWG4, RECIP 1.0 and PPP

Code, documentation and simulated data for the manuscript
*Comparison of Contemporary Progression Criteria for PSMA-PET in Metastatic Androgen-Pathway-Modulator
Resistant Prostate Cancer Treated with 177Lu-PSMA: A Simulation Study of PCWG4, RECIP 1.0, and PPP*.
Every number, table and figure of the manuscript and its supplementary material can be regenerated
from this repository, and `scripts/check_manuscript_values.py` checks them one by one.

The model creates a synthetic cohort of patients with metastatic androgen-pathway-modulator resistant
(APMR) prostate cancer, the PCWG4 term that largely corresponds to metastatic castration-resistant
prostate cancer (mCRPC). Each patient has a baseline and an interim (about 12 weeks, after two
cycles) PSMA-PET during 177Lu-PSMA therapy and is classified as progressive disease (PD) or not
under three frameworks:

| Framework | PD rule as implemented |
|---|---|
| PCWG4 | Any new non-pulmonary visceral lesion, or 6 or more new lesions. 2-5 new lesions need confirmation on a later scan (mandatory; modeled as 0%, 50% and 100% confirmed). |
| RECIP 1.0 | At least one new lesion and an increase in total PSMA-TV of 20% or more. |
| PPP | A: 2 or more new distant lesions. B: 1 new distant lesion with PSA progression (recommended confirmation not applied). C: 30% or greater volume increase of an existing lesion with PSA progression (mandatory confirmation; modeled as scenarios). |

PSA progression means a rise of at least 25% and at least 2 ng/mL from baseline.
Confirmation uses one uniform draw per patient, so the 0%, 50% and 100% scenarios are nested
(a patient confirmed at 50% is also confirmed at 100%).
All patients are synthetic. No patient data are used or included.

## Model in brief

1. Baseline PSA and total PSMA-TV come from a truncated bivariate log-normal distribution.
2. The number of baseline lesions depends on PSMA-TV; lesions are placed in bone, pelvic nodes,
   distant nodes, non-pulmonary viscera and lung, and receive Dirichlet shares of PSMA-TV.
3. At the interim scan each existing lesion changes by a patient-level response factor R and a
   lesion-level factor; lesions below 0.5 mL disappear.
4. New lesions appear with probability logistic(a + b ln R). Their number follows a discretized
   log-normal distribution; each has its own site and volume.
5. Follow-up PSMA-TV is the sum of surviving and new lesion volumes.
6. PSA change is log-linear in the realized PSMA-TV change plus noise.

Calibration targets come mainly from the RECIP 1.0 development cohort (Gafita et al., J Nucl Med
2022, with its 2023 erratum; Djaileb et al., J Nucl Med 2026), with new-lesion counts from Telli et al. (EJNMMI 2026),
new-lesion sites from Yadav et al. (J Nucl Med 2026) and ranges from Bailly et al. (J Nucl Med
2026) and Hartrampf et al. (J Nucl Med 2024). See [docs/PARAMETERS.md](docs/PARAMETERS.md).

## Agreement between criteria

For each pair of criteria and confirmation scenario the analysis reports percent agreement on PD
versus non-PD and Cohen's kappa, kappa = (p_o - p_e) / (1 - p_e) with p_e = p_A p_B + (1 - p_A)(1 - p_B),
where p_o is the percent agreement and p_A and p_B are the two PD rates (Supplementary Methods VIII).
Kappa is described with the Landis and Koch categories: slight (0.00-0.20), fair (0.21-0.40),
moderate (0.41-0.60), substantial (0.61-0.80) and almost perfect (0.81-1.00).
`outputs/agreement_by_scenario.csv` also gives the 2 x 2 counts and the largest kappa that the two
PD rates allow.

## Repository layout

```
psma_sim/model.py                    model, classification rules, Cohen's kappa
scripts/run_main.py                  base case: 1,000 patients, seed 42, three confirmation scenarios
scripts/run_sensitivity.py           probabilistic sensitivity analysis (1,000 iterations x 1,000 patients)
scripts/check_calibration.py         compares a 50,000-patient cohort with the calibration targets
scripts/make_tables.py               Table II (rates, agreement and kappa with 95% uncertainty intervals)
scripts/make_decision_trees.py       Figures 1-3 (decision trees of PCWG4, RECIP 1.0 and PPP)
scripts/make_figures.py              Figures 4 and 5
scripts/export_excel.py              writes the dataset and main tables to one Excel workbook
scripts/check_manuscript_values.py   checks every number of the manuscript and supplement against outputs/
scripts/calibrate.py                 re-runs the calibration fits and prints the fitted values
docs/PARAMETERS.md                   every parameter with value, source and calibration target
docs/data_dictionary.csv             column definitions for the simulated datasets
outputs/                             simulated datasets (CSV and XLSX) and result tables
figures/                             Figures 1-5 of the manuscript (PNG, 600 dpi)
```

## Reproduce

```bash
python -m pip install -r requirements.txt
python scripts/run_main.py
python scripts/run_sensitivity.py          # under a minute
python scripts/check_calibration.py
python scripts/make_tables.py
python scripts/make_decision_trees.py
python scripts/make_figures.py
python scripts/export_excel.py
python scripts/check_manuscript_values.py  # prints how many reported values were reproduced
```

Versions used for the manuscript: Python 3.13, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1,
matplotlib 3.11.2, openpyxl 3.1.5. Figures 1-3 use Liberation Sans (metrically identical to Arial;
package `fonts-liberation` on Debian and Ubuntu) and Figures 4-5 use DejaVu Sans, which comes with
matplotlib. The workflow in `.github/workflows/reproduce.yml` runs these steps on GitHub, fails if any
reported value is not reproduced, and commits the regenerated `outputs/` and `figures/`.
`outputs/SHA256SUMS.txt` lists the checksums of the CSV outputs.

## Where each result comes from

| Manuscript or supplement | Output | Script |
|---|---|---|
| Results, paragraph 1 (cohort description) | `cohort_description.csv`, `pathway_counts.csv` | `run_main.py` |
| Table II and Figure 4: PD rates, percent agreement, Cohen's kappa and agreement categories with 95% UIs | `table2_rates_agreement_kappa.csv` (from `rates_concordance_by_scenario.csv`, `agreement_by_scenario.csv` and `sensitivity_summary.csv`); `figures/Figure4_rates_kappa_forest.png` | `run_main.py`, `run_sensitivity.py`, `make_tables.py`, `make_figures.py` |
| Results, paragraph 2: PPP criteria A, B and C; the PCWG4 confirmation band | `pathway_counts.csv` | `run_main.py` |
| Results, paragraph 4 and Figure 5: sources of discordance | `discordance_mechanisms.csv`, `discordance_by_rule.csv`; `figures/Figure5_discordance_sources.png` | `run_main.py`, `make_figures.py` |
| Results, paragraph 5: how often PPP was highest and RECIP 1.0 lowest | `sensitivity_ordering_fractions.csv` (per iteration: `sensitivity_iterations.csv`) | `run_sensitivity.py` |
| Figures 1-3: decision trees | `figures/Figure1_PCWG4_decision_tree.png`, `Figure2_RECIP1_decision_tree.png`, `Figure3_PPP_decision_tree.png` | `make_decision_trees.py` |
| Supplementary Methods I-VI and Supplementary Table I: parameter values and achieved calibration | `psma_sim/model.py` (`DEFAULT_PARAMS`), `calibration_check_n50000.csv`, `cohort_description.csv`, `sensitivity_ranges.csv` | `check_calibration.py`, `run_main.py`, `run_sensitivity.py` |
| Supplementary Methods VIII: kappa and its maximum for PCWG4 versus PPP | `agreement_by_scenario.csv` | `run_main.py` |
| Every number above, checked against the text | `manuscript_values_check.csv` | `check_manuscript_values.py` |

## Main outputs

| File | Content |
|---|---|
| `outputs/simulated_cohort_per_patient.csv` | One row per synthetic patient: baseline and follow-up PSA and PSMA-TV, lesion counts by site, new lesions, PD under each criterion and scenario |
| `outputs/simulated_baseline_lesions.csv` | One row per baseline lesion: site, baseline and follow-up volume |
| `outputs/psma_pet_progression_simulation.xlsx` | The two datasets, the main result tables and the data dictionary |
| `outputs/cohort_description.csv` | Characteristics of the base-case cohort |
| `outputs/rates_concordance_by_scenario.csv` | PD rates, pairwise percent agreement and Cohen's kappa by confirmation scenario |
| `outputs/agreement_by_scenario.csv` | For each pair and scenario: 2 x 2 counts, percent agreement, kappa, largest attainable kappa, Landis-Koch category |
| `outputs/table2_rates_agreement_kappa.csv` | Table II as printed in the manuscript |
| `outputs/pathway_counts.csv` | Patients meeting each PPP criterion and each PCWG4 pathway, by scenario |
| `outputs/discordance_mechanisms.csv` | Counts behind each type of disagreement |
| `outputs/discordance_by_rule.csv` | Discordant patients by the rule that withheld PD (Figure 5) |
| `outputs/sensitivity_iterations.csv` | Parameter values and results of each of the 1,000 iterations, for 0%, 50% and 100% confirmed |
| `outputs/sensitivity_summary.csv` | Median and 95% uncertainty interval (2.5th and 97.5th percentiles) of each result |
| `outputs/sensitivity_ordering_fractions.csv` | Share of iterations in which each criterion ranked highest or lowest |
| `outputs/sensitivity_ranges.csv` | The 17 parameters varied in the sensitivity analysis and their ranges |
| `outputs/calibration_check_n50000.csv` | Calibration targets versus achieved values |
| `outputs/manuscript_values_check.csv` | Each number reported in the manuscript and supplement, the reproduced value and whether they match |

Base case (no confirmation): PD in 36.2% (PCWG4), 32.0% (RECIP 1.0) and 54.0% (PPP).
With half and with all confirmation-dependent findings confirmed: 45.3% and 55.3% (PCWG4),
32.0% (RECIP 1.0), 56.9% and 60.1% (PPP). Cohen's kappa without confirmation: 0.40 (PCWG4 vs RECIP 1.0),
0.64 (PCWG4 vs PPP) and 0.49 (RECIP 1.0 vs PPP).

## Citation

Please cite the article when it is published (see `CITATION.cff`).

## License

MIT, see [LICENSE](LICENSE).
