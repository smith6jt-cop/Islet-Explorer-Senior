"""Donor/tissue selection in the notebook helpers, on tiny synthetic tables.

    .venv/bin/python -m pytest -q -p no:cacheprovider analysis/phenocycler/notebooks/test_notebook_scope_functions.py
"""
import anndata as ad
import numpy as np
import pandas as pd
import pytest

import cohort_views as cv
import fitted_views as fv
import scope

DONORS = pd.DataFrame({"donor": ["6539", "115", "6450", "6347"], "disease": ["T1D", "ND", "AAb+", "ND"]})


def test_donors_are_ordered_by_disease_then_number():
    assert cv.order_donors(DONORS).donor.tolist() == ["115", "6347", "6450", "6539"]


def test_select_filters_by_disease_and_titles_the_tissue():
    table = cv.order_donors(DONORS)
    chosen = cv.select(table, donors="all", tissue="pLN", disease="ND")
    assert chosen.donors == ["115", "6347"] and not chosen.is_all
    assert chosen.title == "pLN · 2 donors (115, 6347) · ND"
    assert chosen.groups == ("ND", "AAb+", "T1D")
    assert cv.select(table, tissue="pancreas").is_all


def test_group_comparisons_need_enough_groups():
    with pytest.raises(scope.ScopeError, match="at least 2 disease groups; the selection has ND"):
        cv.require_groups(DONORS, ["115", "6347"], 2, "A comparison")
    assert cv.require_groups(DONORS, ["6539", "115"], 2, "A comparison") == ["ND", "T1D"]


def test_scoped_step_reports_only_scope_errors():
    with cv.scoped_step("islets"):
        scope.require_tissue("pln", [scope.PANCREAS], "The islet view")
    with pytest.raises(ValueError):
        with cv.scoped_step():
            raise ValueError("a real failure")


def test_comparison_scopes_and_views_filter_cells():
    selection = cv.select(cv.order_donors(DONORS), donors=["6450", "6539"])
    scopes = cv.comparison_scopes(selection, "T1D")
    assert [title for title, _ in scopes] == ["All donors", "T1D", "2 donors (6450, 6539)"]
    with pytest.raises(scope.ScopeError):
        cv.comparison_scopes(cv.Selection("pancreas", ["115"], ["115"], None, "", ("ND",)), "T1D")
    obs = pd.DataFrame({"donor": ["115", "6450", "6539", "6539"], "disease": ["ND", "AAb+", "T1D", "T1D"]})
    cells = ad.AnnData(np.zeros((4, 1), dtype="float32"), obs=obs.set_axis([f"c{i}" for i in range(4)]))
    sizes = [view.n_obs for view, _ in cv.scope_views(cells, scopes)]
    assert sizes == [4, 2, 3]


def _counts():
    rows = []
    for donor, disease, cells in [("115", "ND", (6, 4)), ("6450", "AAb+", (1, 9)), ("6539", "T1D", (5, 5))]:
        for label, n in zip(["Beta", "Exocrine"], cells):
            rows.append(dict(tissue="Pancreas", level="subtype", donor=donor, disease=disease, label=label,
                             cells=n, eligible_cells=10, comparable=label != "Beta" or donor != "6450"))
    return pd.DataFrame(rows)


def test_composition_uses_only_selected_donors():
    selection = cv.select(cv.order_donors(DONORS.iloc[:3]), donors=["6450", "115"])
    wide, percent, comparable = cv.composition(_counts(), selection)
    assert percent.index.get_level_values("donor").tolist() == ["115", "6450"]
    assert percent.loc[("AAb+", "6450"), "Exocrine"] == 90
    assert not comparable.loc[("AAb+", "6450"), "Beta"]


def test_pooled_review_weights_by_measured_cells_and_keeps_unmeasured_missing():
    review = pd.DataFrame({"donor": ["1", "2", "2", "3"], "review_group": ["A", "A", "B", "A"],
                           "marker": ["CD3e"] * 4, "n_measured": [1, 3, 0, 100], "n_positive": [1, 0, 0, 50],
                           "mean_scaled": [1.0, 0.0, np.nan, 0.5]})
    counts = pd.DataFrame({"donor": ["1", "2", "2", "3"], "review_group": ["A", "A", "B", "A"], "cells": [1, 3, 2, 100]})
    pooled, support = cv.pooled_review(review, counts, ["1", "2"])
    assert pooled.loc[("A", "CD3e"), "mean"] == pytest.approx(.25)
    assert pooled.loc[("A", "CD3e"), "fraction"] == pytest.approx(.25)
    assert np.isnan(pooled.loc[("B", "CD3e"), "mean"])
    assert support.to_dict() == {"A": 4, "B": 2}


def test_fitted_bundle_ids_follow_the_bundle_spelling():
    available = ["0112", "115", "6450"]
    assert fv.bundle_ids("112", available) == ["0112"]
    assert fv.bundle_ids(["115", 6450], available) == ["115", "6450"]
    assert fv.bundle_ids("all", available) == "all"
    with pytest.raises(scope.ScopeError, match="available: 0112, 115, 6450"):
        scope.donors(fv.bundle_ids("9999", available), available)


def test_fitted_frequency_table_counts_absent_labels_as_zero_cells():
    table = fv.order_sections(DONORS)
    selection = fv.FittedSelection("pln", ["115", "6539"], table.donor.tolist(), None, "", table)
    frequencies = pd.DataFrame({"tissue": "pln", "donor": ["115", "115", "6539", "6450"],
                                "disease": ["ND", "ND", "T1D", "AAb+"], "qc": False,
                                "label": ["B cell", "T cell", "B cell", "B cell"], "frequency": [.4, .6, 1., 1.]})
    percent = fv.frequency_table(frequencies, selection)
    assert percent.index.get_level_values("donor").tolist() == ["115", "6539"]
    assert percent.loc[("T1D", "6539"), "T cell"] == 0
    assert selection.groups == ["ND", "T1D"]


def test_trajectory_donors_map_spellings_and_refuse_missing_islets():
    islets = pd.DataFrame({"donor": ["0112", "6450"]})
    table = fv.order_sections(pd.DataFrame({"donor": ["0112", "6450", "6539"], "disease": ["ND", "AAb+", "T1D"]}))
    pick = lambda donors: fv.FittedSelection("pancreas", donors, table.donor.tolist(), None, "", table)
    assert fv.trajectory_donors(islets, pick(["0112", "6450"])) == ["0112", "6450"]
    with pytest.raises(scope.ScopeError, match="6539"):
        fv.trajectory_donors(islets, pick(["6539"]))
