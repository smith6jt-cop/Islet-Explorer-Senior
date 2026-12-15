"""The declared producers -- one per tissue x modality.

    .venv/bin/python -m pytest core/multiplex5000/tests/current/test_declared_producers.py -q

``docs/PRODUCERS.md`` is the ledger this file holds to.  Four producers are declared there:

    pancreas x PhenoCycler   core/multiplex5000/scripts/typing/subpanel.py + build_cells.py
                             -> data/development/typing/cells            (cell_class)
    pancreas x Xenium        multiplex5000.tissues.pancreas_xenium_worker, run by
                             panc_xenium_release.py -> /data/xenium_typing/panc_2026-09-17/release
                                                                          (lineage, common_lineage)
    pLN x Xenium             multiplex5000.tissues.lymph_node_xenium_worker
                             -> data/development/xenium_typing/release_pln_immune_v3
                                                                          (lineage, common_lineage)
    pLN x PhenoCycler        core/multiplex5000/scripts/typing/build_pln_immune_pheno.py
                             -> data/development/typing/pln/pheno          (immune_class, ...)

The two Xenium roots are never spelled by a builder: ``scripts/senior/xenium_release.py``
resolves them from each release's own ``release.json``, searching its two roots
(``REPO_RELATIVE_ROOT`` inside the repo, ``EXTERNAL_ROOT_DEFAULT`` outside it).  A declared
input under either root is therefore a declared-producer root here; which release inside it is
current is the resolver's answer, and that answer is checked in ``test_xenium_release.py`` and,
against the real manifests, in the one ``data``-marked test at the bottom of this file.

THE ARTIFACT GRAPH IS GONE.  ``scripts/senior/build_layers.py`` -- the September layer graph
this file used to hold to the four producers, node by node -- was removed with the change
that first shipped the display-dataset exporter (``scripts/senior/export_display_dataset.py``;
plan of 2026-11-14).  The tests that walked its nodes went with it.  What stays is what
does not need a graph: the producers exist, the ledger names them, their roots are their
own spellings, and the two identity-release bindings are blank.

THE LEAK THAT WAS MEASURED (2026-09-21) AND CLOSED (2026-09-23).  ``config.ini:153`` bound
``data/development/xenium_typing/release`` -- the scANVI two-donor release that the declared
pancreas producer supersedes (``panc_xenium_release.py:86-96``) -- as the integration lane's
Xenium identity release; ``phenospace.py:532-533`` wrote its ``lineage_native`` and
``lineage_common`` onto ``cells_xen``, and two nodes read them as a fallback when no typed
release resolved: ``availability`` (``xenium_ingest_availability``) and ``distance_profiles``
(``_pln_arm``).  Step 5 blanked both bindings at ``config.ini:152-153``, removed both readers,
and declared the release roots as inputs of the two nodes.  The binding test at the end pins the two keys BLANK so the leak cannot come back
unannounced.  Nothing here asserts a biological number, and nothing here reruns a builder.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[4]
PRODUCERS_MD = REPO / "docs/PRODUCERS.md"
CONFIG_INI = REPO / "core/multiplex5000/config.ini"

sys.path.insert(0, str(REPO))
from scripts.senior import xenium_release as xr  # noqa: E402


# ---------------------------------------------------------------------------------------------
# The ledger, as docs/PRODUCERS.md declares it
# ---------------------------------------------------------------------------------------------

#: (tissue, modality) -> the scripts that ARE the producer.  Paths, not names: two files in
#: this tree are called aggregate_islets.py and three pins.py, so a basename is not an identity.
DECLARED_PRODUCERS: dict[tuple[str, str], tuple[str, ...]] = {
    ("pancreas", "PhenoCycler"): (
        "core/multiplex5000/scripts/typing/subpanel.py",
        "core/multiplex5000/scripts/typing/build_cells.py",
        # The refinement pass, joined back by `build_cells.py --refine` (ruled in 2026-09-23).
        "core/multiplex5000/scripts/typing/refine.py",
    ),
    ("pancreas", "Xenium"): (
        "core/multiplex5000/multiplex5000/tissues/pancreas_xenium_worker.py",
        "analysis/xenium/scripts/panc_xenium_release.py",
    ),
    ("pLN", "Xenium"): (
        "core/multiplex5000/multiplex5000/tissues/lymph_node_xenium_worker.py",
    ),
    ("pLN", "PhenoCycler"): (
        "core/multiplex5000/scripts/typing/build_pln_immune_pheno.py",
    ),
}

#: The output roots the four producers write, spelled as PRODUCERS.md spells them, so the doc
#: can be checked for naming each one.  The two Xenium spellings are the CURRENT releases as
#: measured 2026-09-22.
DECLARED_OUTPUT_ROOTS_AS_WRITTEN = (
    "data/development/typing/cells",
    "/data/xenium_typing/panc_2026-09-17/release",
    "data/development/xenium_typing/release_pln_immune_v3",
    "data/development/typing/pln/pheno",
)

#: The release ids the two current Xenium releases declare, read from their release.json on
#: 2026-09-22 (panc_xenium_release.py writes the first; pln_immune_typing_v3.py:103 the second).
DECLARED_RELEASE_IDS = {
    xr.PANC: "xenium-panc-cluster-name-20260917",
    xr.PLN: "xenium-pln-immune-tnk-split-dev-20260917",
}


# ---------------------------------------------------------------------------------------------
# The producers exist, and the ledger names them
# ---------------------------------------------------------------------------------------------

def test_the_four_declared_producers_exist_on_disk():
    missing = [p for scripts in DECLARED_PRODUCERS.values() for p in scripts
               if not (REPO / p).is_file()]
    assert not missing, f"declared producers that are not on disk: {missing}"
    assert len(DECLARED_PRODUCERS) == 4
    assert {t for t, _ in DECLARED_PRODUCERS} == {"pancreas", "pLN"}
    assert {m for _, m in DECLARED_PRODUCERS} == {"PhenoCycler", "Xenium"}


def test_producers_md_names_each_declared_producer_with_its_path():
    assert PRODUCERS_MD.is_file(), "docs/PRODUCERS.md is the ledger this file holds to"
    text = PRODUCERS_MD.read_text()
    unnamed = [p for scripts in DECLARED_PRODUCERS.values() for p in scripts if p not in text]
    assert not unnamed, f"docs/PRODUCERS.md does not name {unnamed} by path"
    roots_unnamed = [r for r in DECLARED_OUTPUT_ROOTS_AS_WRITTEN if r not in text]
    assert not roots_unnamed, f"docs/PRODUCERS.md does not name the output root(s) {roots_unnamed}"
    for key in ("phenocycler_identity_release", "xenium_identity_release", "config.ini:152",
                "config.ini:153"):
        assert key in text, f"docs/PRODUCERS.md must record the measured leak by name: {key}"


def test_every_declared_producer_root_is_spelled_by_its_producer_or_its_resolver():
    """The roots this file checks the graph against are the producers' own spellings, read out
    of their modules rather than restated: build_cells.OUT, build_pln_immune_pheno.OUT, and the
    resolver's two search roots.  If a producer moves its output, this is the test that says
    the table above has drifted from it."""
    typing = REPO / "core/multiplex5000/scripts/typing"
    text_cells = (typing / "build_cells.py").read_text()
    assert 'OUT = S.OUT / "cells"' in text_cells, "build_cells.py:88 no longer writes S.OUT/cells"
    text_pln = (typing / "build_pln_immune_pheno.py").read_text()
    assert 'OUT = REPO / "data/development/typing/pln/pheno"' in text_pln, (
        "build_pln_immune_pheno.py:168 no longer writes data/development/typing/pln/pheno")
    assert REPO / xr.REPO_RELATIVE_ROOT == REPO / "data/development/xenium_typing"
    assert xr.EXTERNAL_ROOT_DEFAULT == Path("/data/xenium_typing")
    assert set(xr.default_roots(REPO)) == {REPO / xr.REPO_RELATIVE_ROOT, xr.EXTERNAL_ROOT_DEFAULT}


def test_both_identity_release_bindings_are_blank():
    """config.ini:152-153 are the two bindings that carried a second method into the ingest
    trees.  Both keys stay in the file (the ledger cites them by line) and both are BLANK,
    which config.ini:151 names as the fail-closed state.  A value here is the leak coming
    back: phenospace.load_release_or_none attaches whatever the key points at."""
    import configparser
    cfg = configparser.ConfigParser(interpolation=None)
    cfg.read(CONFIG_INI)
    values = {k: v for section in cfg.sections() for k, v in cfg.items(section)
              if k in ("xenium_identity_release", "phenocycler_identity_release")}
    assert set(values) == {"xenium_identity_release", "phenocycler_identity_release"}, (
        f"config.ini no longer carries both identity-release keys: {sorted(values)}")
    for key, value in values.items():
        assert value.strip() == "", (
            f"{key} = {value!r}: a declared identity release attaches a class column to the "
            "ingest that no declared producer wrote. Blank is the fail-closed state "
            "(config.ini:151; docs/PRODUCERS.md)")


# ---------------------------------------------------------------------------------------------
# Against the real releases (deselected by default; `make test-data`)
# ---------------------------------------------------------------------------------------------

@pytest.mark.data
def test_the_resolver_selects_the_declared_producers_releases_on_this_checkout():
    """The two Xenium roots the graph is checked against are search roots; this is the one
    place the selection inside them is checked against the ledger: the resolver's answer for
    each tissue is the release the declared producer wrote, by its own release_id."""
    expected_root = {
        xr.PANC: Path("/data/xenium_typing/panc_2026-09-17/release"),
        xr.PLN: REPO / "data/development/xenium_typing/release_pln_immune_v3",
    }
    for tissue, release_id in DECLARED_RELEASE_IDS.items():
        found = xr.resolve(tissue, repo=REPO)
        if not found.available:
            # The pattern test_xenium_release.py uses: a worktree carries no data/, and the
            # pLN release lives only under the main checkout's. A skip is reported, not hidden.
            pytest.skip(f"no {tissue} release on this checkout: {found.reason}")
        assert found.release_id == release_id, (
            f"{tissue}: the resolver selects {found.release_id} at {found.root}, but the "
            f"ledger declares {release_id}; docs/PRODUCERS.md has drifted from the tree")
        assert found.root == expected_root[tissue], (
            f"{tissue}: {release_id} now lives at {found.root}; docs/PRODUCERS.md spells "
            f"{expected_root[tissue]}")
    for root in (REPO / "data/development/typing/cells", REPO / "data/development/typing/pln/pheno"):
        if not root.is_dir():
            pytest.skip(f"{root} is not on this checkout")
        assert any(root.glob("donor_id=*")), f"{root} holds no donor partition"
