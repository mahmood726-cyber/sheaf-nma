"""Corrected tests: agreement with R netmeta 3.7-0, invariances, and basic calibration."""
from pathlib import Path

import numpy as np
import pytest

from sheafnma import adjusted_inconsistency, load_csv
from sheafnma.__main__ import main
from sheafnma.adjusted import _Model, _studies

DATA = Path(__file__).parents[1] / "corpus" / "data"

# netmeta: tau (consistency model); decomp.design()$Q.inc.random: Q, df, p, tau.within
NETMETA = {
    "Baker2009": (0.1055302, 14.5327, 12, 0.2679911, 0.0995327),
    "Dogliotti2014": (0.115824, 3.117501, 5, 0.6818763, 0.158001),
    "Linde2015": (0.1875179, 23.71975, 19, 0.2071228, 0.1594852),
    "Linde2016": (0.1319167, 41.59075, 33, 0.1450163, 0.08493037),
    "Senn2013": (0.3297225, 2.194, 7, 0.9483271, 0.379745),
    "Stowe2010": (0.3895766, 0.4544221, 2, 0.7967526, 0.4546548),
    "dietaryfat": (0.06567489, 2.338493, 1, 0.1262116, 0.0),
    "smokingcessation": (0.7738703, 4.663506, 7, 0.7009494, 0.8131065),
}


def net(rows):
    edges = [dict(study=s, treat1=a, treat2=b, effect=float(y), se=float(se)) for s, a, b, y, se in rows]
    return {"nodes": sorted({x for e in edges for x in (e["treat1"], e["treat2"])}), "edges": edges}


@pytest.mark.parametrize("name", NETMETA)
def test_matches_netmeta(name):
    tau, q, df, p, tau_w = NETMETA[name]
    r = adjusted_inconsistency(load_csv(DATA / f"{name}.csv"))
    assert r["tau2_consistency"] ** 0.5 == pytest.approx(tau, abs=1e-6)
    assert r["tau2_within"] ** 0.5 == pytest.approx(tau_w, abs=1e-6)
    assert r["q_inconsistency"] == pytest.approx(q, rel=1e-5)
    assert r["df_inconsistency"] == df
    assert r["p_global_chi2"] == pytest.approx(p, abs=1e-6)


LOOP = [("1", "A", "B", 1.0, .2), ("2", "A", "B", 1.1, .2), ("3", "B", "C", 1.0, .2), ("4", "B", "C", .9, .2),
        ("5", "A", "C", 2.0, .2), ("6", "A", "C", 2.1, .2), ("7", "C", "D", 1.0, .2)]


def test_local_equals_bucher_in_one_loop():
    r = adjusted_inconsistency(net(LOOP), local_tau2="consistency")
    z = (1.05 + 0.95 - 2.05) / np.sqrt(3 * 0.02)
    assert [abs(c["statistic"]) for c in r["contrasts"]] == pytest.approx([abs(z)] * 3)
    assert r["n_distinct_tests"] == 1 and "C:D" not in {c["design"] for c in r["contrasts"]}


def test_outlying_studies_without_conflict_are_not_flagged():
    rows = [r for r in LOOP if r[0] not in "12"] + [("1", "A", "B", 3.0, .2), ("2", "A", "B", -1.0, .2)]
    r = adjusted_inconsistency(net(rows))
    assert r["tau2_within"] > 0 and r["n_flagged"] == 0


def test_real_conflict_is_flagged():
    rows = [(s, a, b, y + (5 if (a, b) == ("A", "C") else 0), se) for s, a, b, y, se in LOOP]
    r = adjusted_inconsistency(net(rows))
    assert r["p_global"] < 0.01 and r["n_flagged"] == 3


def test_label_and_direction_invariance():
    base = load_csv(DATA / "Linde2015.csv")
    names = {t: f"{i:02d}" for i, t in enumerate(reversed(base["nodes"]))}
    swapped = net([(e["study"], names[e["treat2"]], names[e["treat1"]], -e["effect"], e["se"]) for e in base["edges"]])
    a, b = adjusted_inconsistency(base), adjusted_inconsistency(swapped)
    assert a["p_global"] == pytest.approx(b["p_global"]) and a["n_distinct_tests"] == b["n_distinct_tests"]
    assert sorted(c["p"] for c in a["contrasts"]) == pytest.approx(sorted(c["p"] for c in b["contrasts"]))


def test_incomplete_multiarm_is_reported_and_duplicates_rejected():
    assert adjusted_inconsistency(load_csv(DATA / "Dong2013.csv"))["excluded_studies"] == ["33", "41"]
    with pytest.raises(ValueError, match="twice"):
        adjusted_inconsistency(net(LOOP + [("1", "B", "A", 1.0, .2)]))


def test_tree_has_nothing_to_test():
    r = adjusted_inconsistency(net([("1", "A", "B", 1, .2), ("2", "B", "C", 1, .2)]))
    assert r["df_inconsistency"] == 0 and r["contrasts"] == [] and r["p_global"] is None


def test_false_alarm_rate_with_multiarm_trials():
    m = _Model(_studies(load_csv(DATA / "Senn2013.csv"))[0])
    rng, L = np.random.default_rng(1), np.linalg.cholesky(m.S0 + 0.1 * m.T)
    p = [m.tests(L @ rng.standard_normal(m.N)) for _ in range(600)]
    assert np.mean([t["p_adj"].min() < 0.05 for t in p]) < 0.08
    assert np.mean([t["p_global"] < 0.05 for t in p]) < 0.08


def test_cli(capsys):
    assert main([str(DATA / "Senn2013.csv"), "--adjusted"]) == 0
    assert "0 contrast(s) flagged" in capsys.readouterr().out


def test_testable_contrasts_do_not_depend_on_baseline_arm():
    """Regression: a multi-arm design's baseline arm used to decide which contrasts were tested."""
    rng = np.random.default_rng(4)
    v = {}

    def arms(study, treats):
        y = {t: rng.normal(0, .3) for t in treats}
        for t in treats:
            v[study, t] = rng.uniform(.02, .2)
        return [(study, a, b, y[b] - y[a], np.sqrt(v[study, a] + v[study, b]))
                for i, a in enumerate(treats) for b in treats[i + 1:]]

    rows = (arms("1", "ABC") + arms("2", "AB") + arms("3", "AB") + arms("4", "CD") + arms("5", "CD")
            + arms("6", "ABC") + arms("7", "DE"))
    res = []
    for perm in ("ABCDE", "CABDE", "BCADE", "EDCBA"):
        m = dict(zip(perm, "ABCDE"))
        r = adjusted_inconsistency(net([(s, m[a], m[b], y, se) for s, a, b, y, se in rows]))
        assert all(np.isfinite(c["statistic"]) for c in r["contrasts"])
        res.append((r["n_distinct_tests"], sorted(round(c["p"], 8) for c in r["contrasts"])))
    assert all(x == res[0] for x in res)
    assert len(res[0][1]) == 4  # AB, and all three contrasts of ABC; CD and DE are on no loop


def test_multiarm_effects_that_do_not_add_up_are_rejected():
    rows = LOOP + [("8", "A", "B", 1.0, .2), ("8", "B", "C", 1.0, .2), ("8", "A", "C", 2.0, .2)]
    adjusted_inconsistency(net(rows))
    with pytest.raises(ValueError, match="do not add up"):
        adjusted_inconsistency(net(rows[:-1] + [("8", "A", "C", 1.5, .2)]))
