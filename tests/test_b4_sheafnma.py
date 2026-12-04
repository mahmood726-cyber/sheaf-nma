"""[B4] regression tests: Python package against netmeta, hash-seed independence, honest GII label.

Reference values: tests/r_reference/netmeta_reference.json, written by tests/r_reference/netmeta_reference.R
(common-effect netmeta fit; decomp.design for the between-designs Q). The tests never run R.

Requirements tested (not current behaviour):
1. gii() equals netmeta's common-effect total Q on two-arm networks (it is a total heterogeneity Q).
2. design_by_treatment_chi2() equals netmeta's between-designs Q (decomp.design) with the same df.
3. design_by_treatment_chi2() gives the same answer under every Python string-hash seed (PYTHONHASHSEED).
   v0.2 built its cycle basis by iterating over a set of strings, so Senn2013 gave 6.147, 3.270 or 7.619
   depending on the seed.
4. The CLI does not call the total Q an inconsistency index, and reports it with its df.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from sheafnma.__main__ import _example_network, _print_human, analyze
from sheafnma.comparators import design_by_treatment_chi2
from sheafnma.core import gii
from sheafnma.io import load_csv

REPO = Path(__file__).resolve().parents[1]
FIX = REPO / "tests" / "fixtures"
REF = json.loads((REPO / "tests" / "r_reference" / "netmeta_reference.json").read_text(encoding="utf-8"))
NETS = sorted(REF["networks"])
RTOL = 1e-8


def _close(a: float, b: float) -> bool:
    return abs(a - b) <= RTOL * max(1.0, abs(b))


def test_reference_file_is_complete():
    assert NETS == ["b4_example", "b4_replicated", "b4_senn2013_twoarm"]
    assert REF["netmeta_version"] and REF["R_version"]


@pytest.mark.parametrize("name", NETS)
def test_gii_equals_netmeta_total_q(name):
    net = load_csv(FIX / f"{name}.csv")
    assert _close(gii(net), REF["networks"][name]["total_q"])


@pytest.mark.parametrize("name", NETS)
def test_dbt_equals_netmeta_between_designs_q(name):
    net = load_csv(FIX / f"{name}.csv")
    ref = REF["networks"][name]
    r = design_by_treatment_chi2(net)
    assert r["df"] == ref["between_df"], (r, ref)
    assert _close(r["chi2"], ref["between_q"]), (r, ref)


_SEED_SCRIPT = r"""
import json, sys
from sheafnma.io import load_csv
from sheafnma.comparators import design_by_treatment_chi2
try:
    r = design_by_treatment_chi2(load_csv(sys.argv[1]))
    print(json.dumps({"chi2": round(r["chi2"], 10), "df": r["df"]}))
except Exception as exc:  # a refusal is an answer too; it must not depend on the seed either
    print(json.dumps({"refused": type(exc).__name__}))
"""


def _dbt_under_seed(csv_path: Path, seed: int) -> dict:
    env = dict(os.environ, PYTHONHASHSEED=str(seed))
    p = subprocess.run([sys.executable, "-c", _SEED_SCRIPT, str(csv_path)], cwd=REPO, env=env,
                       capture_output=True, text=True, timeout=600)
    assert p.returncode == 0, p.stderr
    return json.loads(p.stdout.strip().splitlines()[-1])


@pytest.mark.parametrize("csv_path", [REPO / "corpus" / "data" / "Senn2013.csv", FIX / "b4_senn2013_twoarm.csv"],
                         ids=["Senn2013", "Senn2013_twoarm"])
def test_dbt_does_not_depend_on_string_hash_seed(csv_path):
    results = {seed: _dbt_under_seed(csv_path, seed) for seed in (0, 1, 2, 3)}
    assert len({json.dumps(v, sort_keys=True) for v in results.values()}) == 1, results


def test_cli_reports_gii_as_total_q_with_df():
    res = analyze(_example_network(), threshold=2.6912, permute=0, seed=42)
    ref = REF["networks"]["b4_example"]
    assert _close(res["total_q"], ref["total_q"])
    assert res["total_q_df"] == ref["total_df"]
    assert _close(res["gii"], res["total_q"])  # GII is kept as the same number under its old name


def test_cli_does_not_call_total_q_an_inconsistency_index(capsys):
    _print_human(analyze(_example_network(), threshold=2.6912, permute=0, seed=42))
    out = capsys.readouterr().out
    assert "Global Inconsistency Index" not in out
    assert "total Q" in out
