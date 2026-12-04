"""Regression tests from the P57 validation lane (netmeta 3.7-0 reference values).

Requirements tested (not current behaviour):
1. A study contributing more than one contrast row (multi-arm study) has correlated rows; the engine ignores that covariance,
   so GII/residuals would be silently wrong -> the engine must refuse such networks (validate_network AND gii).
2. design_by_treatment_chi2 must equal the common-effect between-designs Q of the design decomposition (Krahn et al. 2013;
   netmeta::decomp.design), with df = designs - (treatments - 1); a loop-free network has df 0 and no p-value.
"""
import math

import pytest

from sheafnma.comparators import design_by_treatment_chi2
from sheafnma.core import edge_residuals, gii
from sheafnma.validate import NetworkValidationError, validate_network


def _multiarm():
    return {"nodes": ["A", "B", "C"], "edges": [
        {"study": "m1", "treat1": "A", "treat2": "B", "effect": 0.2, "se": 0.15},
        {"study": "m1", "treat1": "A", "treat2": "C", "effect": 0.5, "se": 0.16},
        {"study": "m1", "treat1": "B", "treat2": "C", "effect": 0.3, "se": 0.14},
        {"study": "s2", "treat1": "A", "treat2": "B", "effect": 0.1, "se": 0.20},
    ]}


def _example():  # the CLI --example network; netmeta 3.7-0: Q between designs = 50 (df 3)
    rows = [("S1", "A", "B", 1.0), ("S2", "B", "C", 1.0), ("S3", "C", "D", 1.0),
            ("S4", "A", "C", 2.0), ("S5", "B", "D", 2.0), ("S6", "A", "D", 6.0)]
    return {"nodes": ["A", "B", "C", "D"],
            "edges": [{"study": s, "treat1": a, "treat2": b, "effect": e, "se": 0.30} for s, a, b, e in rows]}


def test_multiarm_study_is_refused_by_validate():
    with pytest.raises(NetworkValidationError, match="multi-arm"):
        validate_network(_multiarm())


def test_multiarm_study_is_refused_by_gii_and_residuals():
    with pytest.raises(NetworkValidationError, match="multi-arm"):
        gii(_multiarm())
    with pytest.raises(NetworkValidationError, match="multi-arm"):
        edge_residuals(_multiarm())


def test_dbt_equals_between_designs_q_on_example():
    r = design_by_treatment_chi2(_example())
    assert abs(r["chi2"] - 50.0) <= 1e-9 * 50.0
    assert r["df"] == 3


def test_dbt_loop_free_network_has_df_zero_and_no_p():
    star = {"nodes": ["A", "B", "C"], "edges": [
        {"study": "s1", "treat1": "A", "treat2": "B", "effect": 0.1, "se": 0.2},
        {"study": "s2", "treat1": "A", "treat2": "B", "effect": 0.3, "se": 0.2},
        {"study": "s3", "treat1": "A", "treat2": "C", "effect": 0.2, "se": 0.2}]}
    r = design_by_treatment_chi2(star)
    assert r["df"] == 0
    assert abs(r["chi2"]) < 1e-12
    assert math.isnan(r["p_value"])
