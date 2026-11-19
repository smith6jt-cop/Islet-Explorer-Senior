"""Disease status for a source that records none.

A source that does not carry its donors' disease status takes it from the recorded status
sources, read the way the Source Inventory stage reads them: the cohort profile's spellings
and declared ``donor_aliases``, the donor metadata first, then the case export. A donor id is
never padded, stripped or read out of another name; a spelling the profile does not declare
is not a donor's.
"""
from __future__ import annotations

from types import SimpleNamespace

from .sources import ExportError, Extras, core_package, sha256_file


def read_statuses(extras: Extras, donors: list[str], key: str) -> tuple[dict[str, str], dict, list]:
    """Each donor's disease status. Returns (donor -> status, what was read as the manifest
    lists it, the files to re-hash). A donor no source records has no entry."""
    if extras.cohort_profile is None or not extras.donor_status:
        raise ExportError(f"source {key}: the release records no disease status; give "
                          "--cohort-profile and at least one --donor-status <name>=<file>,<sha256>")
    core_package()
    from multiplex5000 import profiles
    from multiplex5000.stages import inventory

    known = [name for name, _, _ in inventory.STATUS_SOURCES]
    paths = {}
    for item in extras.donor_status:
        if item.name not in known:
            raise ExportError(f"--donor-status {item.name}: not a status source the Source "
                              f"Inventory stage reads ({', '.join(known)})")
        paths[item.name] = item.checked()
    if not extras.cohort_profile.is_file():
        raise ExportError(f"--cohort-profile {extras.cohort_profile.name} does not exist")
    try:
        cohort = profiles.load_profile(extras.cohort_profile)
        ids = {donor: cohort.donor_aliases.get(donor, donor) for donor in donors}
        task = SimpleNamespace(inputs=paths, input=lambda name: paths[name])
        found, disagree, unknown = inventory._statuses(task, cohort, set(ids.values()))
    except (ValueError, KeyError) as error:
        raise ExportError(f"disease status could not be read: {error}") from error
    if disagree or unknown:
        raise ExportError("disease status: the recorded sources disagree or use a spelling the "
                          "cohort profile does not declare: " + "; ".join([*disagree, *unknown]))
    inputs = {
        "cohort_profile": {"file": extras.cohort_profile.name,
                           "sha256": sha256_file(extras.cohort_profile),
                           "donor_aliases": dict(sorted(cohort.donor_aliases.items()))},
        "donor_status": [{"name": item.name, "file": item.path.name, "sha256": item.sha256}
                         for item in extras.donor_status],
    }
    watched = [(extras.cohort_profile, inputs["cohort_profile"]["sha256"]),
               *((item.path, item.sha256) for item in extras.donor_status)]
    return ({donor: found[ids[donor]][0] for donor in donors if ids[donor] in found},
            inputs, watched)
