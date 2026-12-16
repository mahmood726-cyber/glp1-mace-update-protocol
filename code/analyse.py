"""Pooled results and reviewer agreement from the agreed file saved by the checking page.

Fails closed: every number must be accepted by both reviewers or settled in the agreed file.
Model (fixed in PROTOCOL.md): log hazard ratios, REML between-trial variance, Hartung-Knapp with the variance factor not below 1,
95% prediction interval on k-1 degrees of freedom.
Usage: python update_review/analyse.py glp1_update_agreed.json"""
import json
import math
import sys
from pathlib import Path

from scipy import optimize, stats

HERE = Path(__file__).resolve().parent


def pool(values):
    """values: [(hr, lo, hi)] with 95% intervals."""
    k = len(values)
    if k < 2:
        raise ValueError("need at least two trials")
    y = [math.log(h) for h, _, _ in values]
    v = [((math.log(u) - math.log(l)) / (2 * stats.norm.ppf(0.975))) ** 2 for _, l, u in values]

    def minus_restricted_ll(t2):
        w = [1 / (vi + t2) for vi in v]
        mu = sum(a * b for a, b in zip(w, y)) / sum(w)
        return 0.5 * (sum(math.log(vi + t2) for vi in v) + math.log(sum(w)) + sum(a * (b - mu) ** 2 for a, b in zip(w, y)))

    best = optimize.minimize_scalar(minus_restricted_ll, bounds=(0, 1), method="bounded", options={"xatol": 1e-12})
    tau2 = 0.0 if minus_restricted_ll(0.0) <= best.fun else float(best.x)
    w = [1 / (vi + tau2) for vi in v]
    mu = sum(a * b for a, b in zip(w, y)) / sum(w)
    factor = max(1.0, sum(a * (b - mu) ** 2 for a, b in zip(w, y)) / (k - 1))
    se = math.sqrt(factor / sum(w))
    t = stats.t.ppf(0.975, k - 1)
    spread = t * math.sqrt(tau2 + se ** 2)
    wf = [1 / vi for vi in v]
    muf = sum(a * b for a, b in zip(wf, y)) / sum(wf)
    q = sum(a * (b - muf) ** 2 for a, b in zip(wf, y))
    return {"k": k, "hr": math.exp(mu), "lo": math.exp(mu - t * se), "hi": math.exp(mu + t * se), "tau2": tau2,
            "pi_lo": math.exp(mu - spread), "pi_hi": math.exp(mu + spread),
            "q": q, "q_p": float(stats.chi2.sf(q, k - 1)), "i2": max(0.0, (q - (k - 1)) / q) * 100 if q > 0 else 0.0}


def kappa(pairs):
    """Cohen's kappa; None when it is undefined (both reviewers used a single identical category)."""
    n = len(pairs)
    if not n:
        return None
    observed = sum(a == b for a, b in pairs) / n
    cats = {x for p in pairs for x in p}
    expected = sum((sum(a == c for a, _ in pairs) / n) * (sum(b == c for _, b in pairs) / n) for c in cats)
    return None if expected >= 1 - 1e-12 else (observed - expected) / (1 - expected)


def final_values(agreed, items):
    """{item id: (hr, lo, hi)} after both reviews; raises on anything unsettled."""
    out = {}
    for item in items:
        i = item["id"]
        a, b = (agreed[p]["numbers"].get(i) for p in ("first", "second"))
        if not a or not b:
            raise SystemExit(f"FAIL: {i} was not checked by both reviewers")
        for answer in (a, b):
            if answer["fingerprint"] != item["fingerprint"]:
                raise SystemExit(f"FAIL: {i}: the source has changed since it was checked")
        value = (item["hr"], item["lo"], item["hi"])
        if not (a["answer"] == b["answer"] == "Matches"):
            done = agreed["finals"]["numbers"].get(i) or {}
            if done.get("answer") == "Value is wrong":
                parts = [p.strip() for p in done.get("note", "").split(",")]
                if len(parts) != 3:
                    raise SystemExit(f"FAIL: {i}: give the correct value as 'HR, lower, upper'")
                value = tuple(parts)
            elif done.get("answer") != "Value is right":
                raise SystemExit(f"FAIL: {i} is not settled")
        h, l, u = (float(x) for x in value)
        if not 0 < l < h < u:
            raise SystemExit(f"FAIL: {i}: impossible interval {value}")
        out[i] = (h, l, u)
    return out


def results(values):
    out = {}
    for outcome in ("mace", "cv_death", "mi", "stroke", "all_cause_death"):
        mine = {i.split("|")[1]: v for i, v in values.items() if i.startswith(outcome + "|") and not i.endswith("FREEDOM-CVO")}
        out[outcome] = pool(list(mine.values()))
        if outcome == "mace":
            for name, drop in (("without ELIXA", "ELIXA"), ("without FLOW", "FLOW")):
                out[f"mace {name}"] = pool([v for t, v in mine.items() if t != drop])
            out["mace with FREEDOM-CVO"] = pool(list(mine.values()) + [values["mace|FREEDOM-CVO"]])
    return out


SECOND = "reviewer 2"


def second_reviewer(agreed):
    found = [agreed[p] for p in ("first", "second") if agreed[p]["reviewer"].strip().lower() == SECOND.lower()]
    if len(found) != 1:
        raise SystemExit(f"FAIL: the agreed file must hold exactly one set of answers from {SECOND}")
    return found[0]


def final_rob(agreed):
    """Amendment 2: the second reviewer against the stored AI judgements; every difference settled by a person."""
    human, ai = second_reviewer(agreed)["rob"], agreed["ai_rob"]
    out = {}
    for i, choice in ai.items():
        mine = (human.get(i) or {}).get("answer")
        if not mine:
            raise SystemExit(f"FAIL: {i} has no human risk-of-bias judgement")
        settled = (agreed["finals"]["rob"].get(i) or {}).get("answer")
        if mine != choice and not settled:
            raise SystemExit(f"FAIL: {i} is not settled")
        out[i] = mine if mine == choice else settled
    return out


def agreement(agreed):
    out = {}
    human, ai = second_reviewer(agreed)["rob"], agreed["ai_rob"]
    pairs = [(human[i]["answer"], ai[i]) for i in ai if i in human]
    out["rob_human_vs_ai"] = {"both": len(pairs), "same": sum(x == y for x, y in pairs), "kappa": kappa(pairs)}
    for kind in ("screen",):
        a, b = agreed["first"][kind], agreed["second"][kind]
        only = set(a) ^ set(b)
        pairs = [(a[i]["answer"], b[i]["answer"]) for i in set(a) & set(b)]
        out[kind] = {"both": len(pairs), "only_one_reviewer": len(only), "same": sum(x == y for x, y in pairs), "kappa": kappa(pairs)}
    out["planted"] = {agreed[p]["reviewer"]: agreed[p]["planted"] for p in ("first", "second")}
    out["had_seen_earlier_work"] = {agreed[p]["reviewer"]: agreed[p]["exposure"] for p in ("first", "second")}
    return out


def main(path):
    sys.path.insert(0, str(HERE))
    import build_check
    agreed = json.loads(Path(path).read_text(encoding="utf-8"))
    report = {"agreement": agreement(agreed), "risk_of_bias": final_rob(agreed), "results": results(final_values(agreed, build_check.numbers()))}
    (HERE / "results.json").write_text(json.dumps(report, indent=1), encoding="utf-8")
    print(json.dumps(report, indent=1))


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    main(sys.argv[1])
