"""Write the simulated dataset and the main result tables to one Excel workbook.

Usage:  python scripts/export_excel.py   (after the other scripts)
"""
import os
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "outputs")
sheets = {
    "patients": "simulated_cohort_per_patient.csv",
    "baseline_lesions": "simulated_baseline_lesions.csv",
    "rates_agreement": "rates_concordance_by_scenario.csv",
    "pathway_counts": "pathway_counts.csv",
    "discordance_mechanisms": "discordance_mechanisms.csv",
    "sensitivity_summary": "sensitivity_summary.csv",
    "sensitivity_ranges": "sensitivity_ranges.csv",
}
with pd.ExcelWriter(os.path.join(OUT, "psma_pet_progression_simulation.xlsx")) as xw:
    for name, f in sheets.items():
        p = os.path.join(OUT, f)
        if os.path.exists(p):
            pd.read_csv(p).to_excel(xw, sheet_name=name, index=False)
    pd.read_csv(os.path.join(ROOT, "docs", "data_dictionary.csv")).to_excel(xw, sheet_name="data_dictionary", index=False)
print("written")
