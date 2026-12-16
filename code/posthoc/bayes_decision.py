"""Bayesian reading of the heart-outcome pool for a committee -> data/bayes_decision.json.
(1) Probability the true average hazard ratio lies below decision thresholds, and the chance a NEW trial or setting would show a ratio below 1 (predictive), under two
    half-normal priors on between-trial spread. Flat prior on the average effect; exact grid over the spread; same inputs as the main pool (data/method_mace.csv).
(2) Model averaging over 'effect present / absent' and 'spread present / absent' (Bayes factors), by the allmeta project's shared/robma.js (numerical integration, no MCMC,
    so no JAGS). That is the effect-and-spread part of the robust Bayesian model only; it has NO publication-bias models. Needs the ALLMETA_DIR environment variable (folder of the allmeta repository).
Priors for (2): the app default (effect ~ N(0,1), spread half-N(0,1) on the log scale) and a tighter one (0.5, 0.3) as a sensitivity run. Added after the results were known.
Usage: ALLMETA_DIR=<path> python scripts/bayes_decision.py"""
import csv
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
THRESH = [1.0, 0.95, 0.90, 0.85]
JS = """const R=require(process.argv[1]);const d=JSON.parse(process.argv[2]);
const out={};for(const [k,o] of Object.entries(d.runs)){out[k]=R.analysis(d.y,d.se,o);}console.log(JSON.stringify(out));"""


def grid(y, se, scale, seed=20261204):
    v = se ** 2
    tau = np.linspace(0.0005, 1.5, 6000)
    lp, mus, vm = [], [], []
    for t in tau:
        w = 1 / (v + t * t)
        m = (w * y).sum() / w.sum()
        lp.append(-0.5 * np.log(v + t * t).sum() - 0.5 * np.log(w.sum()) - 0.5 * (w * (y - m) ** 2).sum() - 0.5 * (t / scale) ** 2)
        mus.append(m)
        vm.append(1 / w.sum())
    lp = np.array(lp)
    pw = np.exp(lp - lp.max())
    pw /= pw.sum()
    rng = np.random.default_rng(seed)
    idx = rng.choice(len(tau), size=400000, p=pw)
    mu = np.array(mus)[idx] + np.sqrt(np.array(vm))[idx] * rng.standard_normal(len(idx))
    new = mu + tau[idx] * rng.standard_normal(len(idx))
    res = {"hr_median": float(np.exp(np.median(mu))), "p_true_hr_below": {str(t): float((mu < math.log(t)).mean()) for t in THRESH},
           "p_new_setting_hr_below": {str(t): float((new < math.log(t)).mean()) for t in THRESH}, "tau_median": float(np.median(tau[idx]))}
    return res


def main():
    ad = os.environ.get("ALLMETA_DIR")
    if not ad or not (Path(ad) / "shared" / "robma.js").exists():
        raise SystemExit("FAIL: set ALLMETA_DIR to the allmeta repository folder (needs shared/robma.js)")
    rows = list(csv.DictReader((ROOT / "data" / "method_mace.csv").open(encoding="utf-8")))
    y = np.array([float(r["loghr"]) for r in rows])
    se = np.array([float(r["se"]) for r in rows])
    out = {"k": len(rows), "trials": [r["trial"] for r in rows], "thresholds": THRESH, "priors_on_spread": {}}
    for sc in (0.5, 0.25):
        out["priors_on_spread"][f"half_normal_{sc}"] = grid(y, se, sc)
    payload = {"y": y.tolist(), "se": se.tolist(), "runs": {"default_prior": {"muSD": 1, "tauSD": 1}, "tight_prior": {"muSD": 0.5, "tauSD": 0.3}}}
    p = subprocess.run(["node", "-e", JS, str(Path(ad) / "shared" / "robma.js"), json.dumps(payload)], capture_output=True, text=True, timeout=300)
    if p.returncode != 0:
        raise SystemExit("FAIL: node: " + p.stderr[:400])
    out["model_averaging"] = json.loads(p.stdout)
    out["model_averaging_note"] = "Effect and spread model averaging only (allmeta shared/robma.js); no publication-bias models. Mean is on the log hazard-ratio scale."
    out["allmeta_commit"] = subprocess.run(["git", "-C", ad, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    (ROOT / "data" / "bayes_decision.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    for k, v in out["priors_on_spread"].items():
        print(k, round(v["hr_median"], 3), v["p_true_hr_below"], v["p_new_setting_hr_below"])
    for k, v in out["model_averaging"].items():
        print(k, "BF effect %.3g" % v["bfEffect"], "BF spread %.3g" % v["bfHetero"], "post", {a: round(b, 3) for a, b in v["postProb"].items()}, "HR(MA) %.3f" % math.exp(v["muMA"]))


if __name__ == "__main__":
    main()
