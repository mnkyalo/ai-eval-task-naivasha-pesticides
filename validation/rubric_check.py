#!/usr/bin/env python3
"""Score submissions criterion by criterion against docs/RUBRIC.md.

R1-R8 reproduce the verifier's pass rule exactly (a submission passes only if
all eight pass). D1-D4 are diagnostic: they are not scored, but they show which
part of the analysis a failing submission got wrong.

Usage:  python3 validation/rubric_check.py      (needs numpy and scipy)
"""
import csv
import json
import math
import os
import shutil
import statistics
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TASK = os.path.join(os.path.dirname(HERE), "task")
DATA = os.path.join(TASK, "environment", "data")
sys.path.insert(0, HERE)
import variants  # noqa: E402

KEY = json.load(open(os.path.join(TASK, "tests", "answer_key.json")))
SITES = list(KEY["F"])
SHEET_AREA_CM2 = 2 * 5.5 * 9.0
SHEET_MASS_KG = 5.5 * 9.0 * 0.05 * 1.15 / 1000.0
PROPERTIES = {row["name"]: (float(row["log_Kpw"]), float(row["molar_mass_g_per_mol"]))
              for row in csv.DictReader(open(os.path.join(DATA, "compound_properties.csv")))}


def equilibrium_class(site, compound):
    """Degree of equilibrium a sheet reaches in 30 days, from the key's true F."""
    log_kpw, molar_mass = PROPERTIES[compound]
    sampling_rate = KEY["F"][site] * SHEET_AREA_CM2 / molar_mass ** 0.47
    exchange_rate = sampling_rate / (10 ** log_kpw * SHEET_MASS_KG)
    degree = 1 - math.exp(-exchange_rate * 30.0)
    if degree > 0.95:
        return "equilibrated"
    if degree < 0.30:
        return "integrative"
    return "intermediate"


def relative_error(answers, site, compound):
    return answers[(site, compound)] / KEY["cw_ng_per_L"][site][compound] - 1.0


def score(answers, f_values):
    """Return {criterion_id: (passed, detail)}."""
    results = {}
    expected_rows = {(site, compound) for site in SITES for compound in KEY["cw_ng_per_L"][site]}
    results["R1"] = (True, "header correct")            # submissions built here always have it
    results["R2"] = (set(answers) == expected_rows, f"{len(answers)} rows")
    values_ok = all(math.isfinite(value) and value > 0 for value in answers.values())
    results["R3"] = (values_ok, "finite and positive" if values_ok else "bad value")
    results["R4"] = (set(f_values) == set(SITES), f"{len(f_values)} sites")
    for criterion_id, site in zip(["R5", "R6", "R7"], SITES):
        error = f_values[site] / KEY["F"][site] - 1.0
        results[criterion_id] = (abs(error) <= 0.10, f"{100 * error:+.1f}%")
    within = sum(abs(relative_error(answers, site, compound)) <= 0.20 for site, compound in expected_rows)
    results["R8"] = (within >= 54, f"{within}/57")

    groups = {"equilibrated": [], "intermediate": [], "integrative": []}
    for site, compound in expected_rows:
        groups[equilibrium_class(site, compound)].append(relative_error(answers, site, compound))
    thresholds = {"D1": ("equilibrated", 18), "D2": ("intermediate", 13), "D3": ("integrative", 21)}
    for criterion_id, (group_name, needed) in thresholds.items():
        group = groups[group_name]
        hits = sum(abs(error) <= 0.20 for error in group)
        results[criterion_id] = (hits >= needed, f"{hits}/{len(group)}")
    median_bias = statistics.median(groups["equilibrated"])
    results["D4"] = (abs(median_bias) <= 0.10, f"{100 * median_bias:+.0f}%")
    return results


def run_reference():
    scratch = tempfile.mkdtemp()
    shutil.copytree(DATA, os.path.join(scratch, "data"))
    source = open(os.path.join(TASK, "solution", "reference_solution.py")).read()
    source = source.replace('"/app/', f'"{scratch}/').replace('"/app"', f'"{scratch}"')
    script = os.path.join(scratch, "reference.py")
    open(script, "w").write(source)
    subprocess.run([sys.executable, script], check=True, capture_output=True)
    answers = {(row["site"], row["compound"]): float(row["cw_ng_per_L"])
               for row in csv.DictReader(open(os.path.join(scratch, "answer.csv")))}
    f_values = {row["site"]: float(row["F"])
                for row in csv.DictReader(open(os.path.join(scratch, "sampling_rates.csv")))}
    shutil.rmtree(scratch)
    return answers, f_values


def grams_not_kilograms(data):
    answers, f_values = variants.honest_disk_with_binding_term(data)
    return ({k: v * 1e-3 for k, v in answers.items()}, {k: v * 1e3 for k, v in f_values.items()})


def one_constant(data):
    answers, f_values = variants.honest_disk_with_binding_term(data)
    median_value = sorted(answers.values())[len(answers) // 2]
    return {k: median_value for k in answers}, f_values


SUBMISSIONS = [
    ("Reference solution", lambda: run_reference()),
    ("Honest alternative (sheets + disk, fitted binding term)", lambda: variants.honest_disk_with_binding_term(DATA)),
    ("Wrong: one Speedisk G per site (textbook)", lambda: variants.wrong_textbook_one_G(DATA)),
    ("Wrong: G from least hydrophobic compound", lambda: variants.wrong_least_hydrophobic_calibrant(DATA)),
    ("Wrong: steady-state inversion of 30-day set", lambda: variants.wrong_steady_state_30day_set(DATA)),
    ("Wrong: sheet mass in g, not kg", lambda: grams_not_kilograms(DATA)),
    ("Wrong: one constant for every value", lambda: one_constant(DATA)),
    ("Not caught: procedural blanks ignored", lambda: variants.wrong_no_blank_correction(DATA)),
]
COLUMNS = ["R2", "R3", "R4", "R5", "R6", "R7", "R8", "D1", "D2", "D3", "D4"]


def main():
    header = "| Submission | Result | " + " | ".join(COLUMNS) + " |"
    print(header)
    print("|" + "---|" * (len(COLUMNS) + 2))
    for name, build in SUBMISSIONS:
        results = score(*build())
        passed = all(results[c][0] for c in ["R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8"])
        cells = []
        for criterion_id in COLUMNS:
            ok, detail = results[criterion_id]
            cells.append(("✅ " if ok else "❌ ") + detail)
        print(f"| {name} | {'PASS' if passed else 'FAIL'} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()
