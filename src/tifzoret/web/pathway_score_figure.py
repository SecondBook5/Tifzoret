"""Build a two-by-two score panel from the interaction's per-sample matrix."""

import csv
from math import isfinite

from .store import read_table


def score_panel(root, comparison, term):
    if not comparison or not comparison["order"]:
        raise ValueError("The saved design does not identify both within-group responses and their interaction.")
    interaction = comparison["interaction"]
    folder = root / "contrasts" / interaction["id"] / "analyses/pathways/tables"
    path = folder / "gsva_scores.tsv"
    if not path.is_file():
        raise ValueError("This interaction has no saved per-sample pathway scores.")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader, [])
        if not header or header[0] != "pathway" or len(header) != len(set(header)):
            raise ValueError("The score matrix needs unique sample IDs.")
        matches = [row for row in reader if row and row[0] == term]
    if len(matches) != 1 or len(matches[0]) != len(header):
        raise ValueError("No unique, complete score row was saved for this pathway in the interaction.")
    scores = dict(zip(header[1:], matches[0][1:], strict=True))
    model_cells = {g["key"]: set(g["samples"]) for g in interaction["groups"]}
    seen = set()
    cells = []
    style = comparison["score_style"]
    conditions = {}
    displayed = folder / "gsva_heatmap_displayed.tsv"
    if displayed.is_file():
        frame = read_table(displayed, displayed.stat().st_mtime_ns)
        if {"sample_id", "condition"} <= set(frame):
            conditions = dict(zip(frame.sample_id, frame.condition))
    for arm in reversed(comparison["order"]):
        for group in arm["groups"]:  # Saved reference (−1) precedes the challenged group (+1).
            ids = group["samples"]
            if set(ids) != model_cells[group["key"]] or seen.intersection(ids) or len(set(ids)) != len(ids):
                raise ValueError("The saved sample membership disagrees between an arm and the interaction.")
            seen.update(ids)
            points = []
            for sample in ids:
                try:
                    value = float(scores.get(sample, ""))
                    if not isfinite(value):
                        raise ValueError
                except ValueError:
                    raise ValueError(f"The interaction has no finite pathway score for {sample}.") from None
                points.append(dict(sample=sample, score=value, original=scores[sample]))
            color = style.get("colors", {}).get(group["key"], group["color"])
            recorded = {conditions.get(s) for s in ids}
            if len(recorded) == 1:
                color = comparison["palette"].get(recorded.pop(), color)
            cells.append(dict(key=group["key"], arm=arm["label"], label=group["label"], color=color, points=points))

    fit = interaction["score"] or {}
    # MSigDB descriptions can be full paragraphs. Use its stable set name as the figure title.
    if term.startswith(("HALLMARK_", "REACTOME_")):
        collection, name = term.split("_", 1)
        default_title = f"{collection.title()} · {name.replace('_', ' ')}"
    else:
        default_title = fit.get("pathway_label") or term
    title = style.get("titles", {}).get(term) or default_title
    unit = "mouse" if interaction["unit"] == "mice" else "sample"
    caption = [
        f"Each column is one {unit}. Cell labels show {comparison['method']} scores. Color shows the row z-score."
    ]
    if [c["label"] for c in cells[:2]] == [c["label"] for c in cells[2:]]:
        contrast = f"{cells[2]['arm']} minus {cells[0]['arm']} for {cells[1]['label']} versus {cells[0]['label']}"
    else:
        contrast = " minus ".join(
            f"({b['label']} versus {a['label']} in {a['arm']})" for a, b in [(cells[2], cells[3]), (cells[0], cells[1])]
        )
    effect, fdr = fit.get("logFC"), fit.get("adj.P.Val")
    if effect is None:
        caption.append(f"The fitted interaction estimate is unavailable ({contrast}).")
    else:
        adjusted = "FDR unavailable" if fdr is None else f"FDR {fdr:.3g}"
        caption.append(f"The fitted interaction ({contrast}) was {effect:+.3g} score units ({adjusted}).")
    if interaction["flag"] == "true":
        caveat = interaction["note"] or "Genetic background confounds the comparison between groups."
        audit_caption = f"The genetics audit flagged this interaction. {caveat}"
    elif interaction["flag"] == "false":
        audit_caption = "The genetics audit found no evidence of background confounding for this interaction."
    else:
        audit_caption = "No genetics audit verdict is recorded for this interaction."
    return dict(
        term=term,
        title=title,
        method=comparison["method"],
        unit=unit,
        cells=cells,
        count=len(seen),
        interaction=interaction["id"],
        caption=" ".join(caption) + "\n" + audit_caption,
        context=comparison["context"],
        label_ids=True,
    )
