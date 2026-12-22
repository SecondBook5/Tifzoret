"""Read one pathway across the three contrasts of a saved factorial analysis."""

import csv
from math import isfinite

from .genes import comparison_groups
from .store import manifest, outputs, read_table, run_guide


def term_statistics(folder, filename, term, contrast_id, fields):
    path = folder / filename
    if not path.is_file():
        return None
    table = read_table(path, path.stat().st_mtime_ns)
    if not {"pathway", *fields} <= set(table):
        return None
    match = table.loc[table.pathway == term]
    if "contrast_id" in match:
        match = match.loc[match.contrast_id == contrast_id]
    if len(match) != 1:
        return None
    values = {}
    if "pathway_label" in match:
        values["pathway_label"] = match.iloc[0]["pathway_label"]
    for field, value in match.iloc[0][fields].items():
        try:
            numeric = float(value)
        except (ValueError, TypeError):
            numeric = None
        values[field] = numeric if numeric is not None and isfinite(numeric) else None
    return values


def response_order(rows):
    """Identify the minuend from the fitted cell weights, even for a reversed interaction."""
    first, second, interaction = rows
    a, b = first["weights"], second["weights"]
    if not (len(a) == len(b) == 2 and set(a.values()) == set(b.values()) == {-1, 1} and a.keys().isdisjoint(b)):
        return None
    difference = {**b, **{cell: -weight for cell, weight in a.items()}}
    if interaction["weights"] == difference:
        return second, first
    if interaction["weights"] == {cell: -weight for cell, weight in difference.items()}:
        return first, second
    return None


def factorial_pathway(key, current, term, audit):
    root = outputs(key)
    path = root / "manifest.json"
    release = manifest(path, path.stat().st_mtime_ns)
    config = release.get("configuration", {})
    settings = config.get("analysis", {}).get("settings", {}).get("factorial", {})
    summary = root / "factorial/factorial_summary.json"
    if summary.is_file():
        saved = manifest(summary, summary.stat().st_mtime_ns)
        ids = [saved.get(k) for k in ("arm_a", "arm_b", "interaction")]
    else:
        ids = [*settings.get("arms", []), settings.get("interaction")]
    records = {c["contrast_id"]: c for c in release["contrasts"]}
    if len(ids) != 3 or len(set(ids)) != 3 or current not in ids or any(k not in records for k in ids):
        return None

    guide = run_guide(key)
    rows = []
    for cid in ids:
        record = records[cid]
        try:
            groups, shared, unit = comparison_groups(key, record)
        except (OSError, ValueError, csv.Error):
            groups, shared, unit = [], "", "samples"
        is_interaction = cid == ids[2]
        label = shared or record.get("numerator") or cid
        cohort = ""
        if len(groups) == 2 and [g["weight"] for g in groups] == [-1, 1]:
            cohort = " vs ".join(f"{g['label']} (n = {len(g['samples'])})" for g in reversed(groups))
        elif is_interaction and groups:
            count = len({s for g in groups for s in g["samples"]})
            cohort = f"{count} {unit} across {len(groups)} groups"
        folder = root / "contrasts" / cid / "analyses/pathways/tables"
        verdict = audit.get("verdicts", {}).get(cid, {})
        flag = str(verdict.get("confounded", "")).lower()
        rows.append(
            dict(
                id=cid,
                interaction=is_interaction,
                label="Interaction" if is_interaction else label,
                cohort=cohort,
                weights={g["key"]: g["weight"] for g in groups},
                groups=groups,
                unit=unit,
                enrichment=term_statistics(folder, "fgsea.tsv", term, cid, ["NES", "padj"]),
                score=term_statistics(folder, "gsva_differential.tsv", term, cid, ["logFC", "adj.P.Val"]),
                verdict=verdict,
                flag=flag,
                note=guide.get("questions", {}).get(cid, {}).get("note"),
            )
        )
    interaction = rows[-1]
    order = response_order(rows)
    if order:
        positive, negative = order
        interaction["label"] = f"Interaction · {positive['label']} minus {negative['label']}"
        rows = [positive, negative, interaction]
    else:
        interaction["label"] = f"Interaction · {records[ids[2]].get('numerator') or ids[2]}"
    threshold = float(config.get("figures", {}).get("de", {}).get("fdr", 0.05))
    heading = guide.get("questions", {}).get(ids[2], {}).get("title") or "Does the response differ between groups?"
    score_method = config.get("figures", {}).get("pathways", {}).get("gsva_method", "ssgsea") if config else None
    return dict(
        rows=rows,
        interaction=interaction,
        order=order,
        threshold=threshold,
        heading=heading,
        method={"gsva": "GSVA", "ssgsea": "ssGSEA"}.get(score_method, "Pathway"),
        score_style=guide.get("pathway_score_figure", {}),
        palette=config.get("figures", {}).get("palette", {}),
        context=guide.get("context", ""),
    )
