"""Events avoided against harms added, per 1,000 people, at several starting risks -> data/net_benefit.json.
Benefit: treated risk = 1 - (1 - starting risk)^HR, with the hazard ratio's interval (the form the committee page uses); starting risks are a low, the typical (derived from the pack's own estimate) and a high one.
Harms: the pooled excess per 1,000 from data/etd_t2d_ascvd.json. They do NOT scale with the starting heart-attack risk and cover each trial's own follow-up, so they are not raised or lowered here.
Risk-difference check: the trials' starting risks differ (spread of the logit of the control-group risk is above 0.1), so a ratio applied to one risk can mislead. This script also
pools the crude difference in event proportions (REML random effects, trials of differing length) as a cross-check on the typical-risk figure.
Added after the results were known; it re-expresses numbers already in the pack and adds no new trial data."""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parent.parent
LOW, HIGH = 0.06, 0.20  # 3-year starting risks for a lower-risk and a higher-risk group; illustrative bookends, not estimates from the trials


def reml_pool(y, v):
    def nll(t2):
        w = 1 / (v + t2)
        m = (w * y).sum() / w.sum()
        return 0.5 * (np.log(v + t2).sum() + np.log(w.sum()) + (w * (y - m) ** 2).sum())
    t2 = minimize_scalar(nll, bounds=(0, 1), method="bounded").x
    w = 1 / (v + t2)
    m = (w * y).sum() / w.sum()
    se = math.sqrt(1 / w.sum())
    return m, se, t2


def main():
    etd = json.loads((ROOT / "data" / "etd_t2d_ascvd.json").read_text(encoding="utf-8"))
    mace = etd["outcomes"][0]
    hr, lo, hi = mace["est"], mace["lo"], mace["hi"]
    ben = etd["net_balance"]["benefit"]
    typical = etd["outcomes"][0]["absolute"]["typical"]["control_per_1000"] / 1000  # the control risk the committee page itself uses (median placebo rate of 5 trials, over the horizon)
    hz = etd["question"]["horizon_years"]

    def treated(p, h):
        """A hazard ratio multiplies the hazard, not the cumulative risk: treated risk = 1 - (1 - control)^HR. The committee page uses this form, so every scenario here does too."""
        return 1 - (1 - p) ** h

    scen = []
    for name, base in (("Lower starting risk", LOW), ("Typical starting risk (from the trials)", typical), ("Higher starting risk", HIGH)):
        b = base * 1000
        a, a_lo, a_hi = base - treated(base, hr), base - treated(base, hi), base - treated(base, lo)  # a_lo uses the upper HR limit, a_hi the lower
        scen.append({"name": name, "risk_3y_per_1000": b, "avoided": a * 1000, "avoided_lo": a_lo * 1000, "avoided_hi": a_hi * 1000,
                     "nnt": 1 / a, "nnt_lo": 1 / a_hi, "nnt_hi": 1 / a_lo})
    harms = {h["label"]: h for h in etd["net_balance"]["harms"]}
    serious = [h for h in etd["net_balance"]["harms"] if h["severity"] == "serious" and h["excess"] > 0 or h["label"].startswith("Serious") and h["excess"] > 0]
    ser = {"labels": [h["label"] for h in serious], "excess": sum(h["excess"] for h in serious)}
    for s in scen:
        s["avoided_per_serious_harm_added"] = s["avoided"] / ser["excess"] if ser["excess"] > 0 else None
    tc = [r for r in csv.DictReader((ROOT / "data" / "trial_counts.csv").open(encoding="utf-8"))]
    rows = [r for r in tc if r["drug_events"] and r["placebo_events"] and r["drug_n"] and r["placebo_n"]]
    d_ev, d_n, p_ev, p_n = (np.array([float(r[k]) for r in rows]) for k in ("drug_events", "drug_n", "placebo_events", "placebo_n"))
    pa, pb = d_ev / d_n, p_ev / p_n
    rd = pa - pb
    var = pa * (1 - pa) / d_n + pb * (1 - pb) / p_n
    m, se, t2 = reml_pool(rd, var)
    fu = np.array([float(r["median_followup_years"]) for r in rows])
    ctrl = float(p_ev.sum() / p_n.sum())
    logit = np.log(pb / (1 - pb))
    out = {"hr": hr, "hr_lo": lo, "hr_hi": hi, "horizon_years": hz, "typical_risk_3y": typical, "scenarios": scen, "serious_harms_added": ser,
           "other_harms": [{"label": h["label"], "excess": h["excess"], "lo": h["lo"], "hi": h["hi"], "certainty": h["certainty"]} for h in etd["net_balance"]["harms"]],
           "risk_difference_check": {"k": len(rows), "trials": [r["trial"] for r in rows], "spread_of_logit_control_risk": float(np.std(logit, ddof=1)), "control_risk_pooled_crude": ctrl, "median_followup_years_mean": float(fu.mean()),
                                     "pooled_rd_per_1000": m * 1000, "rd_lo_per_1000": (m - 1.96 * se) * 1000, "rd_hi_per_1000": (m + 1.96 * se) * 1000, "tau2": t2,
                                     "hr_implied_at_same_control_risk_per_1000": -(ctrl - treated(ctrl, hr)) * 1000,
                                     "note": "Crude proportions over each trial's own follow-up; trials differ in length (median follow-up 1.6 to 5.4 years) so this is a cross-check on size, not a replacement."},
           "note": "Harms are over each trial's own follow-up and do not scale with starting heart risk; certainty differs by harm (see the harms table). Tolerability harms are not weighed against events here; that weighing is the committee's."}
    (ROOT / "data" / "net_benefit.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps({k: out[k] for k in ("typical_risk_3y", "serious_harms_added", "risk_difference_check")}, indent=1))
    for s in scen:
        print(s["name"], round(s["risk_3y_per_1000"]), round(s["avoided"], 1), round(s["avoided_lo"], 1), round(s["avoided_hi"], 1), "NNT", round(s["nnt"]), round(s["nnt_lo"]), round(s["nnt_hi"]), round(s["avoided_per_serious_harm_added"], 1))


if __name__ == "__main__":
    main()
