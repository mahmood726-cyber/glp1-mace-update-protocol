"""Time to benefit and crossing curves, from the survival curves read by scripts/read_curves.py. ADDED AFTER RESULTS WERE KNOWN (2026-11-28).

Reuses the wasserstein repository (scripts/vendor/wasserstein, see NOTICE.md): its faithful Guyot reconstruction rebuilds pseudo-patients from
each curve and the numbers at risk, and its Kaplan-Meier and RMST functions work on them. Event totals are NOT forced to the published ones, so
the rebuilt events and hazard ratio are an independent check; a trial whose rebuilt hazard ratio leaves the published 95% interval is not pooled.

When curves cross, the signed area between them (difference in restricted mean event-free time) can cancel to nothing. The Wasserstein-1
distance, the area between the curves whichever is higher, cannot cancel. Both are reported; W1 has no direction and is never pooled, and
because chance alone makes it positive it is compared with its value after the drug and placebo labels are shuffled.
Usage: python scripts/km_wasserstein.py -> data/km_wasserstein.json, data/km_by_time.csv"""
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
D, S = ROOT / "data", ROOT / "scripts"
sys.path.insert(0, str(S / "vendor" / "wasserstein"))
sys.path.insert(0, str(S))
from faithful_guyot import reconstruct_arm_faithful  # noqa: E402
from km_metrics import km_from_ipd, rmst  # noqa: E402
from read_curves import MIN_SHARE, TRIALS  # noqa: E402

DAYS = 365.25 / 12                     # days in a month
TIMES = tuple(range(3, 49, 3))
CROSS_TOL = 0.15                       # percentage points: closer than this the two curves cannot be told apart in the pictures
SHUFFLES, SEED = 4000, 20261128


def rows(name):
    with open(D / name, encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def w1_and_signed(t, drug_pct, placebo_pct, tau):
    """(Wasserstein-1, signed area, share of W1 where the drug curve is the worse one) between two cumulative-incidence curves, in months."""
    keep = t <= tau + 1e-9
    x, gap = t[keep], (placebo_pct[keep] - drug_pct[keep]) / 100          # positive: fewer events on the drug
    fine = np.linspace(0, x[-1], 20001)
    g = np.interp(fine, x, gap)
    w1, signed = float(np.trapezoid(np.abs(g), fine)), float(np.trapezoid(g, fine))
    worse = float(np.trapezoid(np.maximum(-g, 0), fine))
    return w1, signed, (worse / w1 if w1 > 0 else 0.0)


def crossings(t, drug_pct, placebo_pct, tau):
    """Months at which the lower curve changes, counting only separations larger than the reading tolerance."""
    out, last_sign, last_t = [], 0, 0.0
    for x, a, b in zip(t, drug_pct, placebo_pct):
        if x > tau + 1e-9:
            break
        gap = b - a
        if abs(gap) <= CROSS_TOL:
            continue
        sign = 1 if gap > 0 else -1
        if last_sign and sign != last_sign:
            out.append(round(float(x + last_t) / 2, 2))
        last_sign, last_t = sign, x
    return out


def survival_at(ipd, month):
    """Kaplan-Meier survival at a month, with Greenwood's variance."""
    time = np.array([r["time"] for r in ipd])
    status = np.array([r["status"] for r in ipd])
    s, total = 1.0, 0.0
    for u in np.unique(time[(status == 1) & (time <= month + 1e-9)]):
        n = int((time >= u).sum())
        d = int(((time == u) & (status == 1)).sum())
        s *= 1 - d / n
        if n > d:
            total += d / (n * (n - d))
    return s, s * s * total


def rmst_variance(ipd, tau):
    """Greenwood-type variance of the restricted mean up to tau."""
    time = np.array([r["time"] for r in ipd])
    status = np.array([r["status"] for r in ipd])
    ets, svs = km_from_ipd(time, status)
    edges = np.append(ets[ets < tau], tau)
    area = np.append(0.0, np.cumsum(svs[: len(edges) - 1] * np.diff(edges)))          # area from 0 to each edge
    total = 0.0
    for u in np.unique(time[(status == 1) & (time < tau)]):
        n = int((time >= u).sum())
        d = int(((time == u) & (status == 1)).sum())
        if n > d:
            tail = area[-1] - float(np.interp(u, edges, area))
            total += tail * tail * d / (n * (n - d))
    return total


def cox(drug, placebo):
    import pandas as pd
    from lifelines import CoxPHFitter
    table = pd.DataFrame([(r["time"], r["status"], 1) for r in drug] + [(r["time"], r["status"], 0) for r in placebo], columns=["T", "E", "x"])
    fit = CoxPHFitter().fit(table, duration_col="T", event_col="E")
    return float(math.exp(fit.params_["x"])), float(fit.standard_errors_["x"])


def shuffle_test(drug, placebo, tau, step, rng):
    """W1 on the rebuilt patients, and how often shuffled arm labels give a value at least as large."""
    time = np.array([r["time"] for r in drug + placebo])
    status = np.array([r["status"] for r in drug + placebo])
    bins = int(round(tau / step))
    where = np.minimum(np.ceil(time / step - 1e-9).astype(int), bins + 1)          # bin bins+1 holds everyone still followed after tau
    label = np.zeros(len(time), dtype=bool)
    label[: len(drug)] = True

    def w1(mask):
        curves = []
        for m in (mask, ~mask):
            events = np.bincount(where[m & (status == 1)], minlength=bins + 2)[: bins + 1]
            leaving = np.bincount(where[m], minlength=bins + 2)
            at_risk = m.sum() - np.concatenate(([0], np.cumsum(leaving)[:bins]))
            curves.append(np.cumprod(1 - events / np.maximum(at_risk, 1)))
        return float(np.sum(np.abs(curves[0] - curves[1])[:bins]) * step)

    seen = w1(label)
    null = np.empty(SHUFFLES)
    for i in range(SHUFFLES):
        null[i] = w1(rng.permutation(label))
    return seen, float(null.mean()), float((1 + (null >= seen - 1e-12).sum()) / (SHUFFLES + 1))


def rebuild_ipd(trial, spec, curves):
    """(months, cumulative percentages by arm, rebuilt patients by arm) for one trial, from its curve reading and its numbers at risk."""
    mine = [r for r in curves if r["trial"] == trial]
    t = np.array([float(r["month"]) for r in mine])
    pct = {arm: np.array([float(r[f"{arm}_pct"]) for r in mine]) for arm in ("drug", "placebo")}
    end = float(t[-1])
    risk_t, drug_n, placebo_n = spec["risk"]
    ipd = {}
    for arm, numbers in (("drug", drug_n), ("placebo", placebo_n)):
        used = [(x, n) for x, n in zip(risk_t, numbers) if x < end - 1e-9]
        ipd[arm] = reconstruct_arm_faithful(t, 1 - pct[arm] / 100, numbers[0], [x for x, _ in used], [n for _, n in used], follow_up=end)
        if len(ipd[arm]) != numbers[0]:
            raise SystemExit(f"FAIL: {trial}: rebuilt {len(ipd[arm])} patients, expected {numbers[0]}")
    return t, pct, ipd


def analyse():
    curves = rows("km_curves.csv")
    counts = {r["trial"].replace("-MACE", ""): r for r in rows("trial_counts.csv")}
    published = {r["trial"].replace("-MACE", ""): r for r in rows("precise_inputs.csv") if r["set"] == "main"}
    rng = np.random.default_rng(SEED)
    out, by_time = {}, []
    for trial, spec in TRIALS.items():
        t, pct, ipd = rebuild_ipd(trial, spec, curves)
        end = float(t[-1])
        risk_t, drug_n, placebo_n = spec["risk"]
        hr, se = cox(ipd["drug"], ipd["placebo"])
        p = published[trial]
        events = {arm: sum(r["status"] for r in ipd[arm]) for arm in ipd}
        printed = {arm: int(counts[trial][f"{arm}_events"]) for arm in ipd}
        inside = float(p["lo"]) <= hr <= float(p["hi"])
        horizon = max(float(x) for x in t if all(np.interp(x, risk_t, n) >= MIN_SHARE * n[0] for n in (drug_n, placebo_n)))
        horizon = math.floor(horizon * 4) / 4
        w1, signed, worse = w1_and_signed(t, pct["drug"], pct["placebo"], horizon)
        km = {arm: km_from_ipd([r["time"] for r in ipd[arm]], [r["status"] for r in ipd[arm]]) for arm in ipd}
        rebuilt_signed = rmst(*km["drug"], horizon) - rmst(*km["placebo"], horizon)
        seen, null_mean, p_value = shuffle_test(ipd["drug"], ipd["placebo"], horizon, 0.25, rng)
        out[trial] = {
            "horizon_months": horizon, "curve_end_months": end,
            "events_rebuilt": events, "events_published": printed,
            "hr_rebuilt": hr, "hr_rebuilt_ci": [hr * math.exp(-1.959964 * se), hr * math.exp(1.959964 * se)],
            "hr_published": float(p["hr"]), "hr_published_ci": [float(p["lo"]), float(p["hi"])],
            "hr_difference_percent": 100 * (hr / float(p["hr"]) - 1), "pooled": bool(inside),
            "rmst_difference_days": signed * DAYS, "rmst_difference_days_rebuilt": rebuilt_signed * DAYS,
            "w1_days": w1 * DAYS, "share_of_w1_with_drug_worse": worse, "crossings_months": crossings(t, pct["drug"], pct["placebo"], horizon),
            "shuffle": {"w1_days": seen * DAYS, "null_mean_days": null_mean * DAYS, "p": p_value, "shuffles": SHUFFLES, "seed": SEED},
        }
        for month in TIMES:
            if month > horizon + 0.26:
                break
            at = min(float(month), horizon)
            a, va = survival_at(ipd["drug"], at)
            b, vb = survival_at(ipd["placebo"], at)
            diff = rmst(*km["drug"], at) - rmst(*km["placebo"], at)
            var = rmst_variance(ipd["drug"], at) + rmst_variance(ipd["placebo"], at)
            w, sg, _ = w1_and_signed(t, pct["drug"], pct["placebo"], at)
            by_time.append({"trial": trial, "month": month, "pooled": "yes" if inside else "no",
                            "rmstd_days": diff * DAYS, "rmstd_se": math.sqrt(var) * DAYS,
                            "rd_per_1000": 1000 * (a - b), "rd_se": 1000 * math.sqrt(va + vb), "w1_days": w * DAYS, "signed_days": sg * DAYS})
    (D / "km_wasserstein.json").write_text(json.dumps({"note": "Rebuilt from published figures; not individual patient data. Read by AI; a person's checks of the tracings are recorded in data/new_checks.csv.",
                                                       "missing": {},
                                                       "cross_tolerance_points": CROSS_TOL, "trials": out}, indent=1), encoding="utf-8")
    with open(D / "km_by_time.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(by_time[0]))
        w.writeheader()
        w.writerows(by_time)
    return out


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    for name, r in analyse().items():
        print(f"{name:12s} tau {r['horizon_months']:5.2f} events {r['events_rebuilt']['drug']}/{r['events_rebuilt']['placebo']} (pub {r['events_published']['drug']}/{r['events_published']['placebo']}) "
              f"HR {r['hr_rebuilt']:.3f} vs {r['hr_published']:.3f} ({r['hr_difference_percent']:+.1f}%) {'ok' if r['pooled'] else 'OUTSIDE CI'} | dRMST {r['rmst_difference_days']:6.2f} d (rebuilt {r['rmst_difference_days_rebuilt']:6.2f}) "
              f"W1 {r['w1_days']:6.2f} worse {100 * r['share_of_w1_with_drug_worse']:4.1f}% cross {r['crossings_months']} p {r['shuffle']['p']:.4f} null {r['shuffle']['null_mean_days']:.2f}")
