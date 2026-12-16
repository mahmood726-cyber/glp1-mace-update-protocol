"""The rebuilt (pseudo) patients, written out for pooling -> data/km_ipd.csv. ADDED AFTER RESULTS WERE KNOWN (2026-11-30); see docs/KM-IPD-SPEC.md.

Uses the same reconstruction as scripts/km_wasserstein.py and stops unless every trial's rebuilt event counts equal the ones recorded there.
These are not real patients and must never be described as individual patient data. Usage: python scripts/build_km_ipd.py"""
import csv
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
D = ROOT / "data"
sys.path.insert(0, str(ROOT / "scripts"))
import km_wasserstein as K  # noqa: E402


def build():
    curves = K.rows("km_curves.csv")
    recorded = json.loads((D / "km_wasserstein.json").read_text(encoding="utf-8"))["trials"]
    out = []
    for trial, spec in K.TRIALS.items():
        _, _, ipd = K.rebuild_ipd(trial, spec, curves)
        events = {arm: sum(r["status"] for r in ipd[arm]) for arm in ipd}
        if events != recorded[trial]["events_rebuilt"]:
            raise SystemExit(f"FAIL: {trial}: events {events} differ from km_wasserstein.json {recorded[trial]['events_rebuilt']}; run scripts/km_wasserstein.py first")
        if not recorded[trial]["pooled"]:
            continue          # a rebuilt hazard ratio outside the published interval is not pooled
        for arm, code in (("drug", 1), ("placebo", 0)):
            out += sorted(({"trial": trial, "arm": code, "month": f"{r['time']:.6f}", "event": int(r["status"])} for r in ipd[arm]), key=lambda r: (float(r["month"]), r["event"]))
    with open(D / "km_ipd.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["trial", "arm", "month", "event"])
        w.writeheader()
        w.writerows(out)
    return out


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    got = build()
    print(f"rebuilt patients: {len(got)} from {len({r['trial'] for r in got})} trials; events {sum(r['event'] for r in got)}")
