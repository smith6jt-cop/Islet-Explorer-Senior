"""The notebooks' donor and tissue selection rules.

    .venv/bin/python -m pytest -q -p no:cacheprovider analysis/phenocycler/notebooks/test_scope.py
"""
import pandas as pd
import pytest

import scope

AVAILABLE = ["6347", "6450", "6539", "115"]
META = pd.DataFrame({"donor": [6347, 6450, 6539, 115], "disease": ["ND", "T1D", "T1D", "ND"]})


@pytest.mark.parametrize("value, expected", [("Pancreas", "pancreas"), ("pLN", "pln"),
                                             ("lymph node", "pln"), ("pancreatic_lymph_node", "pln")])
def test_tissue_spellings(value, expected):
    assert scope.tissue(value) == expected


def test_unknown_tissue_is_refused():
    with pytest.raises(scope.ScopeError, match="pancreas' or 'pln"):
        scope.tissue("spleen")


def test_one_donor_a_subset_and_the_cohort():
    assert scope.donors(6450, AVAILABLE) == ["6450"]
    assert scope.donors(["115", "6450"], AVAILABLE) == ["6450", "115"]
    assert scope.donors("all", AVAILABLE) == AVAILABLE
    assert scope.donors(None, AVAILABLE) == AVAILABLE


def test_unknown_donor_is_refused_not_dropped():
    with pytest.raises(scope.ScopeError, match="9999"):
        scope.donors(["6450", "9999"], AVAILABLE)


def test_disease_filter_reads_the_metadata():
    assert scope.donors("all", AVAILABLE, disease="T1D", metadata=META) == ["6450", "6539"]
    with pytest.raises(scope.ScopeError, match="no selected donor"):
        scope.donors("6347", AVAILABLE, disease="T1D", metadata=META)


def test_requirements_stop_with_the_reason():
    with pytest.raises(scope.ScopeError, match="Pancreas only, not pLN"):
        scope.require_tissue("pLN", ["pancreas"], "Islet trajectories")
    with pytest.raises(scope.ScopeError, match="at least 2 donors"):
        scope.require_donors(["6450"], 2, "A group comparison")
    assert scope.describe(["6450"], AVAILABLE, tissue_name="pln") == "pLN · Donor 6450"
    assert scope.describe(AVAILABLE, AVAILABLE) == "All 4 donors"
