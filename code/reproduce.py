"""Recompute the pooled results from data/trial_values.csv and compare them with data/results.json."""
import csv
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "code"))
from analyse import results  # noqa: E402

rows = csv.DictReader(open(ROOT / "data" / "trial_values.csv", encoding="utf-8"))
values = {f"{r['outcome']}|{r['trial']}": (float(r["hr"]), float(r["lower"]), float(r["upper"])) for r in rows}
got, stored = results(values), json.loads((ROOT / "data" / "results.json").read_text(encoding="utf-8"))["results"]
for name, result in stored.items():
    for key, value in result.items():
        if not math.isclose(got[name][key], value, rel_tol=1e-6, abs_tol=1e-9):
            sys.exit(f"FAIL: {name} {key}: {got[name][key]} is not {value}")
    print(f"{name}: HR {got[name]['hr']:.4f} ({got[name]['lo']:.4f} to {got[name]['hi']:.4f})")
print("All stored pooled results reproduced.")
