"""Resolve the samples compared by a saved expression contrast."""

from math import isfinite

from .store import read_table
from .study_files import read_rows


def saved_groups(inputs, contrast):
    """Return nonzero model cells in saved order, using the run's own inputs."""

    def table(name, required):
        path = inputs / name
        if not path.is_file():
            raise ValueError(f"This run does not contain {name}.")
        frame = read_table(path, path.stat().st_mtime_ns)
        if not set(required) <= set(frame):
            raise ValueError(f"The saved {name} is missing columns needed to identify the groups.")
        return frame

    samples = table("samples.tsv", ["sample_id"])
    ids = samples.sample_id
    if ids.duplicated().any() or ids.str.strip().eq("").any():
        raise ValueError("The saved sample sheet needs unique, nonempty sample IDs.")
    if "include" in samples:
        flag = samples["include"].str.strip().str.lower()
        if not flag.isin(["", "1", "true", "yes", "0", "false", "no"]).all():
            raise ValueError("The saved sample inclusion flags are ambiguous.")
        samples = samples[flag.isin(["", "1", "true", "yes"])]
    matrix = inputs / "counts.tsv"
    if matrix.is_file():
        columns = read_rows(matrix, header_only=True)[1:]
        if not set(columns) <= set(ids):
            raise ValueError("The saved count matrix and sample sheet disagree about the samples in the fit.")
        samples = samples[samples.sample_id.isin(columns)]

    factor = contrast.get("factor")
    if factor in samples and contrast.get("denominator"):
        fields = [factor]
        cells = [(contrast["denominator"], -1.0), (contrast["numerator"], 1.0)]
    else:
        weights = table("estimand_cell_weights.tsv", ["estimand_id", "family_id", "cell_key", "weight"])
        weights = weights[weights.estimand_id == contrast["contrast_id"]]
        if weights.empty or weights.family_id.nunique() != 1:
            raise ValueError("The run has no unambiguous group weights for this contrast.")
        families = table("families.tsv", ["family_id", "cells"])
        family = families[families.family_id == weights.family_id.iloc[0]]
        if len(family) != 1:
            raise ValueError("The saved model does not identify one family for this contrast.")
        fields = family.cells.iloc[0].split("|")
        cells = [(row.cell_key, float(row.weight)) for row in weights.itertuples()]

    if not set(fields) <= set(samples.columns):
        raise ValueError("The saved sample sheet does not contain the factors used in this comparison.")
    by_cell = {}
    for sample_id, *levels in samples[["sample_id", *fields]].itertuples(index=False, name=None):
        by_cell.setdefault(tuple(levels), []).append(sample_id)
    groups = []
    seen = set()
    for key, weight in cells:
        if not isfinite(weight) or key in seen:
            raise ValueError("The saved contrast contains ambiguous group weights.")
        seen.add(key)
        if weight == 0:
            continue
        levels = (key,) if len(fields) == 1 else tuple(key.split("|"))
        if levels not in by_cell:
            raise ValueError("A group in the saved contrast could not be matched to the saved samples.")
        groups.append(dict(key=key, weight=weight, levels=dict(zip(fields, levels)), samples=by_cell[levels]))
    if not groups:
        raise ValueError("The run has no contributing groups for this contrast.")
    return groups


def group_label(levels, axes):
    """Reviewed axes can label model levels but never select samples."""
    labels = []
    for axis in axes:
        field = axis["field"]
        if field in levels:
            value = levels[field]
            labels.append(axis.get("labels", {}).get(value, value))
    named = {axis["field"] for axis in axes}
    labels.extend(f"{field} = {value}" for field, value in levels.items() if field not in named)
    return " · ".join(labels)
