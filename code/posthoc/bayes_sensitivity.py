"""Bayesian random-effects sensitivity for the MACE pool: flat prior on mu, half-normal prior on tau (scale 0.5 and 0.25), grid over tau, exact conditional normal for mu.
Reports posterior median HR, 95% CrI and 95% predictive interval for a new trial effect. Writes data/bayes_sensitivity.json."""
import csv, json, math, sys
import numpy as np
sys.stdout.reconfigure(encoding="utf-8", errors="replace")
sys.path.insert(0, "scripts"); import pool_giugliano as P
from precise import precise
rows = precise(list(csv.DictReader(open("data/k11_inputs.csv", encoding="utf-8"))))
y = np.array([math.log(float(r["hr"])) for r in rows])
se = np.array([(math.log(float(r["hi"])) - math.log(float(r["lo"]))) / (2 * P.stats.norm.ppf(1 - (1 - float(r["ci_level"])) / 2)) for r in rows]); v = se ** 2
tau = np.linspace(0.0005, 1.5, 6000); rng = np.random.default_rng(20261111); out = {}
for scale in (0.5, 0.25):
    logpost = []; mus = []; vm = []
    for t in tau:
        w = 1 / (v + t * t); m = (w * y).sum() / w.sum()
        ll = -0.5 * np.log(v + t * t).sum() - 0.5 * np.log(w.sum()) - 0.5 * (w * (y - m) ** 2).sum()
        logpost.append(ll - 0.5 * (t / scale) ** 2); mus.append(m); vm.append(1 / w.sum())
    lp = np.array(logpost); pw = np.exp(lp - lp.max()); pw /= pw.sum()
    idx = rng.choice(len(tau), size=400000, p=pw); t_s = tau[idx]; m_s = np.array(mus)[idx]; s_s = np.sqrt(np.array(vm)[idx])
    mu = m_s + s_s * rng.standard_normal(len(idx)); new = mu + t_s * rng.standard_normal(len(idx))
    q = lambda a, p_: float(np.exp(np.percentile(a, p_)))
    out[f"half_normal_{scale}"] = {"hr_median": q(mu, 50), "crI": [q(mu, 2.5), q(mu, 97.5)], "predictive": [q(new, 2.5), q(new, 97.5)], "tau_median": float(np.median(t_s)), "p_hr_lt_1": float((mu < 0).mean())}
    print(f"half-normal({scale}) on tau: HR median {out[f'half_normal_{scale}']['hr_median']:.3f}, 95% CrI {out[f'half_normal_{scale}']['crI'][0]:.3f}-{out[f'half_normal_{scale}']['crI'][1]:.3f}; predictive {out[f'half_normal_{scale}']['predictive'][0]:.2f}-{out[f'half_normal_{scale}']['predictive'][1]:.2f}; P(HR<1)={out[f'half_normal_{scale}']['p_hr_lt_1']:.4f}")
json.dump(out, open("data/bayes_sensitivity.json", "w", encoding="utf-8"), indent=1)
