"""Re-run the 13-network corpus with heterogeneity and multiplicity corrections, and measure
false alarms by simulating perfectly consistent data on each network's own design.

    python -m analysis.run_adjusted_corpus            # about 5 minutes on 2 cores
"""
from __future__ import annotations

import argparse
import csv
import json
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
from pathlib import Path

import numpy as np
from scipy import stats

from sheafnma.__main__ import DEFAULT_EDGE_THRESHOLD
from sheafnma.adjusted import _Model, _studies, adjusted_inconsistency
from sheafnma.core import build_coboundary, edge_residuals
from sheafnma.io import load_csv


def one(job):
    name, path, reps, seed = job
    net = load_csv(path)
    res = adjusted_inconsistency(net)
    alt = adjusted_inconsistency(net, local_tau2="consistency")
    old = np.abs(edge_residuals(net)) > DEFAULT_EDGE_THRESHOLD
    studies, _ = _studies(net)
    m = _Model(studies)
    rng = np.random.default_rng([seed, sum(map(ord, name))])
    # v0.2 residuals on simulated data: one row per pairwise contrast of each study
    rows, se, edges = [], [], []
    for s, sl in zip(studies, m.sl):
        for i, j in combinations(range(len(s["arms"])), 2):
            c = np.zeros(m.N)
            c[sl.start + j - 1] = 1.0
            if i:
                c[sl.start + i - 1] = -1.0
            rows.append(c)
            se.append(np.sqrt(c @ m.S0 @ c))
            edges.append({"treat1": s["arms"][i], "treat2": s["arms"][j], "se": se[-1]})
    A, se = np.array(rows), np.array(se)
    F = build_coboundary({"nodes": m.treats, "edges": edges})
    M = np.eye(len(se)) - F @ np.linalg.pinv(F)
    tau2 = res["tau2_within"] if res["tau2_within"] is not None else res["tau2_consistency"]
    out = {"network": name, "studies": res["n_studies"], "excluded": len(res["excluded_studies"]),
           "tau": tau2 ** 0.5, "v02_flagged_rows": int(old.sum()), "p_global_corrected": res["p_global"],
           "distinct_tests": res["n_distinct_tests"], "min_p_uncorrected": min(c["p"] for c in res["contrasts"]),
           "min_p_adjusted": min(c["p_adjusted"] for c in res["contrasts"]), "corrected_flagged": res["n_flagged"],
           "corrected_flagged_consistency_tau2": alt["n_flagged"]}

    def draw(t2):
        return np.linalg.cholesky(m.S0 + t2 * m.T)

    for lab, t2 in (("tau0", 0.0), ("tau", tau2)):
        L, k = draw(t2), np.zeros(5)
        for _ in range(reps):
            y = L @ rng.standard_normal(m.N)
            t = m.tests(y)
            k += [np.abs(M @ (A @ y / se)).max() > DEFAULT_EDGE_THRESHOLD, t["p"].min() < 0.05,
                  t["p_adj"].min() < 0.05, t.get("p_global", 1.0) < 0.05,
                  m.tests(y, "consistency")["p_adj"].min() < 0.05]
        for a, b in zip(("v02", "uncorrected", "corrected", "global", "corrected_consistency_tau2"), k / reps):
            out[f"fa_{a}_{lab}"] = b
    # Power for a planted conflict in one two-arm design. Its size would give 80% power if tau were known.
    fit = m.fit(np.zeros(m.N), tau2)
    crit = stats.norm.isf(0.025 / res["n_distinct_tests"]) + stats.norm.ppf(0.8)
    mde = {}
    for d, s in zip(m.designs, m.dsl):
        if len(d) == 2 and fit["cov_r"][s.start, s.start] > 1e-10:
            mde[d] = crit * fit["V"][s.start, s.start] / np.sqrt(fit["cov_r"][s.start, s.start])
    if mde:
        out["planted_conflict_median"] = float(np.median(list(mde.values())))
        L, hit = draw(tau2), np.zeros(2)
        ds = list(mde)
        for r in range(reps):
            d = ds[r % len(ds)]
            y = L @ rng.standard_normal(m.N)
            for i in m.by_design[m.designs.index(d)]:
                y[m.sl[i]] += mde[d]
            for w, how in enumerate(("within", "consistency")):
                t = m.tests(y, how)
                p = [q for c, q in zip([c for c, ok in zip(m.contrasts, t["tested"]) if ok], t["p_adj"]) if c[0] == d]
                hit[w] += bool(p) and p[0] < 0.05
        out["power_planted"], out["power_planted_consistency_tau2"] = hit / reps
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=4000)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--out", default="analysis/inconsistency_false_alarms/results/corpus_adjusted.csv")
    a = ap.parse_args()
    names = json.loads(Path("corpus/data/_manifest.json").read_text(encoding="utf-8"))["datasets"]
    jobs = [(n, f"corpus/data/{n}.csv", a.reps, a.seed) for n in names]
    with ProcessPoolExecutor(a.workers) as ex:
        res = list(ex.map(one, jobs))
    cols = list(dict.fromkeys(k for r in res for k in r))
    with open(a.out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, cols)
        w.writeheader()
        for r in res:
            w.writerow({k: round(v, 4) if isinstance(v, float) else v for k, v in r.items()})
    for r in res:
        print(r["network"].ljust(17), *(f"{k}={r[k]:.3g}" if r.get(k) is not None else f"{k}=NA" for k in cols[1:]))
    uniq = [r for r in res if r["network"] != "parkinson"]  # same data as Franchini2012
    print("distinct networks", len(uniq), {k: round(sum(r[k] for r in uniq), 2) for k in cols if k.startswith("fa_")},
          "v0.2:", sum(r["v02_flagged_rows"] > 0 for r in uniq), "corrected:", sum(r["corrected_flagged"] > 0 for r in uniq))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
