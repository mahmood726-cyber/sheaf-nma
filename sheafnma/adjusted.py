"""Inconsistency tests that allow for heterogeneity, multi-arm trials and multiple testing.

The v0.2 residuals (``core.edge_residuals``) are computed per study contrast with no
between-study variance, so an outlying study and a real direct/indirect conflict look
the same. Here studies are first pooled within designs (sets of arms compared), and
only disagreement BETWEEN designs counts as inconsistency.

- global: design-by-treatment Q with within-design DerSimonian-Laird tau^2, referred to
  F(df_inc, df_het) after dividing by max(1, Q_het / df_het)
- local: residual of each design contrast from the consistency model, standardized by its
  own variance; p multiplied by the number of distinct tests. Default heterogeneity is the
  within-design tau^2 with the same scale and a t reference. ``local_tau2="consistency"``
  uses the consistency-model tau^2 and a normal reference, as node-splitting in netmeta does;
  a real conflict inflates that tau^2 and can hide itself.
"""
from __future__ import annotations

from collections import defaultdict
from itertools import combinations

import numpy as np
from scipy import stats as sp_stats


def _studies(network: dict) -> tuple[list[dict], list[str]]:
    """Per-study basic contrasts (vs first arm) and covariance, from pairwise contrasts."""
    rows = defaultdict(list)
    for e in network["edges"]:
        rows[str(e["study"])].append(e)
    studies, excluded = [], []
    for name, es in rows.items():
        arms = sorted({e["treat1"] for e in es} | {e["treat2"] for e in es})
        eff, var = {}, {}
        for e in es:
            key = (e["treat1"], e["treat2"])
            if key in eff or key[::-1] in eff:
                raise ValueError(f"study {name!r} reports the contrast {key} twice; study labels must be unique")
            eff[key], eff[key[::-1]] = e["effect"], -e["effect"]
            var[key] = var[key[::-1]] = e["se"] ** 2
        k = len(arms)
        if len(es) != k * (k - 1) // 2:
            excluded.append(name)  # covariance not recoverable
            continue
        y = np.array([eff[(arms[0], a)] for a in arms[1:]])
        if k == 2:
            cov = np.array([[var[tuple(arms)]]])
        else:
            pairs = list(combinations(range(k), 2))
            A = np.zeros((len(pairs), k))
            for r, (i, j) in enumerate(pairs):
                A[r, i] = A[r, j] = 1.0
            b = np.array([var[(arms[i], arms[j])] for i, j in pairs])
            v = np.linalg.lstsq(A, b, rcond=None)[0]
            if np.any(v < -1e-9) or np.max(np.abs(A @ v - b)) > 1e-3 * b.max():
                raise ValueError(f"study {name!r}: contrast variances do not fit any set of arm variances")
            cov = np.diag(v[1:]) + v[0]
            full = np.concatenate([[0.0], y])
            gap = max(abs(eff[(arms[i], arms[j])] - (full[j] - full[i])) / np.sqrt(var[(arms[i], arms[j])])
                      for i, j in pairs)
            if gap > 0.1:
                raise ValueError(f"study {name!r}: contrasts do not add up (off by {gap:.2g} standard errors)")
        studies.append({"name": name, "arms": tuple(arms), "y": y, "cov": cov})
    return studies, excluded


class _Model:
    """Fixed parts of the GLS problem; ``fit(y, tau2)`` does the rest."""

    def __init__(self, studies: list[dict]):
        self.designs = sorted({s["arms"] for s in studies})
        self.by_design = [[i for i, s in enumerate(studies) if s["arms"] == d] for d in self.designs]
        self.studies = studies
        off = np.cumsum([0] + [len(s["y"]) for s in studies])
        self.sl = [slice(a, b) for a, b in zip(off, off[1:])]
        self.N = int(off[-1])
        treats = sorted({a for d in self.designs for a in d})
        self.treats = treats
        doff = np.cumsum([0] + [len(d) - 1 for d in self.designs])
        self.dsl = [slice(a, b) for a, b in zip(doff, doff[1:])]
        self.D = int(doff[-1])
        X = np.zeros((self.D, len(treats)))
        for d, s in zip(self.designs, self.dsl):
            for r, a in zip(range(s.start, s.stop), d[1:]):
                X[r, treats.index(a)], X[r, treats.index(d[0])] = 1.0, -1.0
        self.X = X[:, 1:]
        if np.linalg.matrix_rank(self.X) < len(treats) - 1:
            raise ValueError("network is disconnected")
        self.df_inc = self.D - (len(treats) - 1)
        self.df_het = self.N - self.D
        Z = np.zeros((self.N, self.D))
        for ds, idx in zip(self.dsl, self.by_design):
            for i in idx:
                Z[self.sl[i], ds] = np.eye(ds.stop - ds.start)
        self.Z = Z
        S0, T = np.zeros((self.N, self.N)), np.zeros((self.N, self.N))
        for s, sl in zip(studies, self.sl):
            S0[sl, sl] = s["cov"]
            T[sl, sl] = 0.5 * (np.eye(len(s["y"])) + 1.0)
        self.S0, self.T = S0, T
        W = np.linalg.inv(S0)
        self.P_het, self.P_tot = self._proj(W, Z), self._proj(W, Z @ self.X)
        self.c_het, self.c_tot = np.trace(self.P_het @ T), np.trace(self.P_tot @ T)
        # design contrasts, one row per pair of arms
        self.contrasts, rows = [], []
        for d, s in zip(self.designs, self.dsl):
            for i, j in combinations(range(len(d)), 2):
                c = np.zeros(self.D)
                c[s.start + j - 1] = 1.0
                if i:
                    c[s.start + i - 1] = -1.0
                self.contrasts.append((d, d[i], d[j]))
                rows.append(c)
        self.C = np.array(rows)

    @staticmethod
    def _proj(W, A):
        WA = W @ A
        return W - WA @ np.linalg.solve(A.T @ WA, WA.T)

    def tau2(self, y: np.ndarray) -> tuple[float | None, float | None]:
        """DerSimonian-Laird tau^2: (within designs, consistency model)."""
        het = max(0.0, (y @ self.P_het @ y - self.df_het) / self.c_het) if self.df_het > 0 else None
        df = self.df_het + self.df_inc
        return het, max(0.0, (y @ self.P_tot @ y - df) / self.c_tot) if df > 0 else None

    def fit(self, y: np.ndarray, tau2: float) -> dict:
        W = np.zeros((self.N, self.N))
        for s, sl in zip(self.studies, self.sl):
            W[sl, sl] = np.linalg.inv(s["cov"] + tau2 * self.T[sl, sl])
        Wd = self.Z.T @ W @ self.Z
        V = np.linalg.inv(Wd)
        yd = V @ (self.Z.T @ (W @ y))
        e = y - self.Z @ yd
        XtW = self.X.T @ Wd
        cov_b = np.linalg.inv(XtW @ self.X)
        r = yd - self.X @ (cov_b @ (XtW @ yd))
        return {"q_het": float(e @ W @ e), "q_inc": float(r @ Wd @ r), "yd": yd, "V": V,
                "r": r, "cov_r": V - self.X @ cov_b @ self.X.T}

    def local(self, fit: dict) -> tuple[np.ndarray, np.ndarray, int]:
        """z for each testable contrast, mask of testable contrasts, number of distinct tests.

        A contrast is testable if its residual variance is more than rounding error. That is
        judged in each fit: it is zero on a bridge, but in a multi-arm design it also depends
        on the weights, so no unweighted (baseline-dependent) rule is right.
        """
        cov = self.C @ fit["cov_r"] @ self.C.T
        var = np.diag(cov)
        ok = var > 1e-6 * np.einsum("ij,jk,ik->i", self.C, fit["V"], self.C)
        se = np.sqrt(var[ok])
        same = np.abs(cov[np.ix_(ok, ok)] / np.outer(se, se)) > 1 - 1e-7
        return self.C[ok] @ fit["r"] / se, ok, len(set(same.argmax(axis=1).tolist()))

    def tests(self, y: np.ndarray, local_tau2: str = "within") -> dict:
        if local_tau2 not in ("within", "consistency"):
            raise ValueError("local_tau2 must be 'within' or 'consistency'")
        t_het, t_con = self.tau2(y)
        out = {"tau2_within": t_het, "tau2_consistency": t_con}
        if self.df_inc < 1:
            return out
        if self.df_het > 0:
            f = self.fit(y, t_het)
            scale = max(1.0, f["q_het"] / self.df_het)
            out.update(q=f["q_inc"], scale=scale,
                       p_chi2=float(sp_stats.chi2.sf(f["q_inc"], self.df_inc)),
                       p_global=float(sp_stats.f.sf(f["q_inc"] / self.df_inc / scale, self.df_inc, self.df_het)))
        if local_tau2 == "within" and self.df_het > 0:
            z, ok, m = self.local(f)
            z = z / np.sqrt(scale)
            p = 2 * sp_stats.t.sf(np.abs(z), self.df_het)
            out["local_method"] = "within"
        else:  # no replicated design: within-design tau^2 cannot be estimated
            z, ok, m = self.local(self.fit(y, t_con))
            p = 2 * sp_stats.norm.sf(np.abs(z))
            out["local_method"] = "consistency"
        out.update(z=z, tested=ok, n_distinct=m, p=p, p_adj=np.minimum(1.0, p * m))
        return out


def adjusted_inconsistency(network: dict, alpha: float = 0.05, local_tau2: str = "within") -> dict:
    """Global and local inconsistency tests with heterogeneity and multiplicity corrections.

    Every study needs a unique label and all pairwise contrasts between its arms. Multi-arm
    studies without all contrasts are left out and listed in ``excluded_studies``.
    """
    studies, excluded = _studies(network)
    if not studies:
        raise ValueError("no usable studies")
    m = _Model(studies)
    res = m.tests(np.concatenate([s["y"] for s in studies]), local_tau2)
    out = {"n_studies": len(studies), "excluded_studies": excluded, "n_designs": len(m.designs),
           "df_inconsistency": m.df_inc, "df_heterogeneity": m.df_het,
           "tau2_within": res["tau2_within"], "tau2_consistency": res["tau2_consistency"],
           "q_inconsistency": res.get("q"), "p_global_chi2": res.get("p_chi2"),
           "p_global": res.get("p_global"), "local_method": res.get("local_method"),
           "n_distinct_tests": res.get("n_distinct", 0), "contrasts": []}
    if m.df_inc > 0:
        for (d, a, b), z, p, q in zip([c for c, t in zip(m.contrasts, res["tested"]) if t],
                                      res["z"], res["p"], res["p_adj"]):
            out["contrasts"].append({"design": ":".join(d), "treat1": a, "treat2": b, "statistic": float(z),
                                     "p": float(p), "p_adjusted": float(q), "flagged": bool(q < alpha)})
    out["n_flagged"] = sum(c["flagged"] for c in out["contrasts"])
    return out
