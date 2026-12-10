# PSMA-PET progression criteria: a lesion-level simulation of PCWG4, RECIP 1.0 and PPP

Code, documentation and simulated data for the manuscript
*Comparison of Contemporary Progression Criteria for PSMA-PET in Metastatic Androgen-Pathway-Modulator
Resistant Prostate Cancer Treated with 177Lu-PSMA: A Simulation Study of PCWG4, RECIP 1.0, and PPP*.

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
2022; Djaileb et al., J Nucl Med 2026), with new-lesion counts from Telli et al. (EJNMMI 2026),
new-lesion sites from Yadav et al. (J Nucl Med 2026) and ranges from Bailly et al. (J Nucl Med
2026) and Hartrampf et al. (J Nucl Med 2024). See [docs/PARAMETERS.md](docs/PARAMETERS.md).

## Repository layout

```
psma_sim/model.py           model and classification rules
scripts/run_main.py         base case: 1,000 patients, seed 42, three confirmation scenarios
scripts/run_sensitivity.py  probabilistic sensitivity analysis (1,000 sets x 1,000 patients)
scripts/calibrate.py        re-runs the calibration fits and prints the fitted values
scripts/check_calibration.py compares a 50,000-patient cohort with the calibration targets
scripts/export_excel.py     writes the dataset and main tables to one Excel workbook
docs/PARAMETERS.md          every parameter with value, source and calibration target
docs/data_dictionary.csv    column definitions for the simulated datasets
outputs/                    simulated datasets (CSV and XLSX) and result tables
```

## Reproduce

```bash
python -m pip install -r requirements.txt
python scripts/run_main.py
python scripts/run_sensitivity.py   # about a minute
python scripts/check_calibration.py
python scripts/export_excel.py
```

Versions used for the manuscript: Python 3.13, numpy 2.5.3, pandas 3.0.5, scipy 1.18.1,
matplotlib 3.11.2, openpyxl 3.1.5. The workflow in `.github/workflows/reproduce.yml` runs these
steps on GitHub and commits the regenerated `outputs/`.

## Main outputs

| File | Content |
|---|---|
| `outputs/simulated_cohort_per_patient.csv` | One row per synthetic patient: baseline and follow-up PSA and PSMA-TV, lesion counts by site, new lesions, PD under each criterion and scenario |
| `outputs/simulated_baseline_lesions.csv` | One row per baseline lesion: site, baseline and follow-up volume |
| `outputs/psma_pet_progression_simulation.xlsx` | The two datasets, the main result tables and the data dictionary |
| `outputs/rates_concordance_by_scenario.csv` | PD rates and pairwise percent agreement by confirmation scenario |
| `outputs/sensitivity_summary.csv` | 95% uncertainty intervals from the probabilistic sensitivity analysis |
| `outputs/sensitivity_ordering_fractions.csv` | Share of parameter sets in which each criterion ranked highest or lowest |
| `outputs/discordance_mechanisms.csv` | Counts behind each type of disagreement |
| `outputs/calibration_check_n50000.csv` | Calibration targets versus achieved values |

Base case (no confirmation): PD in 36.2% (PCWG4), 32.0% (RECIP 1.0) and 54.0% (PPP).
With all confirmation-dependent findings confirmed: 55.3%, 32.0% and 60.1%.

## Citation

Please cite the article when it is published (see `CITATION.cff`).

## License

MIT, see [LICENSE](LICENSE).
