"""Choose which donors and which tissue a notebook function works on.

Every notebook in this folder takes the same two choices:

* ``donors``: one donor (``"6450"``), a list (``["6450", "6539"]``) or the whole cohort
  (``"all"``, the default). Donor IDs are compared as text, so ``6450`` and ``"6450"`` agree.
* ``tissue``: ``"pancreas"`` or ``"pln"`` (pancreatic lymph node). Common spellings such as
  ``"Pancreas"``, ``"pLN"`` or ``"lymph node"`` are accepted.

A selection only chooses what is shown or summarized. It never refits a model that was fitted
on the cohort, and functions that need more than one donor, or only exist for one tissue, stop
with a message saying so rather than returning a misleading result.
"""
from __future__ import annotations

from collections.abc import Iterable

import pandas as pd

PANCREAS, PLN = "pancreas", "pln"

#: Accepted spellings -> canonical tissue. The bundles spell tissues as "Pancreas"/"pLN"
#: (Nov 13 tables) and "pancreas"/"pln" (Nov 16 section manifest); notebooks run without
#: multiplex5000, so its tissue registry cannot be imported here.
_SPELLINGS = {"pancreas": PANCREAS, "panc": PANCREAS,
              "pln": PLN, "lymph_node": PLN, "lymphnode": PLN,
              "pancreatic_lymph_node": PLN}

#: Canonical tissue -> how the release tables (donor_counts, donor_markers) spell it.
_RELEASE_LABELS = {PANCREAS: "Pancreas", PLN: "pLN"}


class ScopeError(ValueError):
    """A donor or tissue selection that cannot be used for the requested step."""


def tissue(value: str) -> str:
    """The canonical tissue name, ``"pancreas"`` or ``"pln"``."""
    key = str(value).strip().lower().replace(" ", "_").replace("-", "_")
    if key not in _SPELLINGS:
        raise ScopeError(f"tissue must be 'pancreas' or 'pln', not {value!r}")
    return _SPELLINGS[key]


def release_label(value: str) -> str:
    """The tissue as the release tables spell it: ``"Pancreas"`` or ``"pLN"``."""
    return _RELEASE_LABELS[tissue(value)]


def display_name(value: str) -> str:
    return {PANCREAS: "Pancreas", PLN: "pLN"}[tissue(value)]


def donors(selection=None, available: Iterable | None = None, *, disease: str | None = None,
           metadata: pd.DataFrame | None = None) -> list[str]:
    """The donors a step should use, in the order ``available`` lists them.

    ``selection`` is ``None`` or ``"all"`` for every available donor, one donor ID, or a list
    of IDs. ``disease`` keeps only donors whose disease status in ``metadata`` (columns
    ``donor`` and ``disease``) matches. Unknown donors raise ``ScopeError`` listing the
    available ones, because silently dropping them would change a cohort without saying so.
    """
    pool = list(dict.fromkeys(str(d) for d in available)) if available is not None else None
    if selection is None or (isinstance(selection, str) and selection.lower() == "all"):
        if pool is None:
            raise ScopeError("donors='all' needs the list of available donors")
        chosen = list(pool)
    elif isinstance(selection, (str, int)):
        chosen = [str(selection)]
    else:
        chosen = list(dict.fromkeys(str(d) for d in selection))
    if not chosen:
        raise ScopeError("the donor selection is empty")
    if pool is not None:
        unknown = [d for d in chosen if d not in pool]
        if unknown:
            raise ScopeError(f"donors {unknown} are not available here; available: "
                             f"{', '.join(pool)}")
        chosen = [d for d in pool if d in chosen]
    if disease is not None:
        if metadata is None:
            raise ScopeError("filtering by disease needs metadata with donor and disease")
        status = (metadata.assign(donor=metadata["donor"].astype(str))
                  .drop_duplicates("donor").set_index("donor")["disease"].astype(str))
        known = set(status.unique())
        if disease not in known:
            raise ScopeError(f"disease must be one of {sorted(known)}, not {disease!r}")
        chosen = [d for d in chosen if status.get(d) == disease]
        if not chosen:
            raise ScopeError(f"no selected donor has disease status {disease}")
    return chosen


def describe(chosen: list[str], available: Iterable | None = None, *,
             tissue_name: str | None = None) -> str:
    """A short title for a selection: 'All 25 donors', 'Donor 6450' or '3 donors (...)'."""
    pool = [str(d) for d in available] if available is not None else None
    if pool is not None and len(chosen) == len(pool) and len(pool) > 1:
        text = f"All {len(pool)} donors"
    elif len(chosen) == 1:
        text = f"Donor {chosen[0]}"
    elif len(chosen) <= 4:
        text = f"{len(chosen)} donors ({', '.join(chosen)})"
    else:
        text = f"{len(chosen)} donors"
    return f"{display_name(tissue_name)} · {text}" if tissue_name else text


def require_tissue(value: str, supported: Iterable[str], what: str) -> str:
    """Stop unless ``what`` exists for this tissue; return the canonical tissue."""
    name = tissue(value)
    allowed = [tissue(t) for t in supported]
    if name not in allowed:
        raise ScopeError(f"{what} is available for {', '.join(display_name(t) for t in allowed)} "
                         f"only, not {display_name(name)}")
    return name


def require_donors(chosen: list[str], minimum: int, what: str) -> None:
    """Stop unless at least ``minimum`` donors are selected for ``what``."""
    if len(chosen) < minimum:
        raise ScopeError(f"{what} needs at least {minimum} donors; the selection has "
                         f"{len(chosen)} ({', '.join(chosen)})")
