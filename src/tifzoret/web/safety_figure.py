"""Data-bound publication editor for the genetics contrast-safety heatmap."""

import csv
import hashlib
import io
import re
import textwrap
from pathlib import Path

from flask import Blueprint, abort, render_template, request, send_file

from .audits import audit_record

bp = Blueprint("safety_figure", __name__)
TITLE = "Genetic Background Divergence Across Contrasts"
PALETTE = {"low": "#fffdf6", "mid": "#ffca76", "high": "#e63946", "clean": "#2a9d8f", "flagged": "#e63946"}


def evidence(key):
    record = audit_record(key)
    if not record.get("source"):
        abort(404)
    path = Path(record["source"])
    if not path.is_file():
        abort(404)
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != record.get("sha256"):
        raise ValueError("The evidence file has changed since this audit was linked.")
    rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t"))
    return rows, digest


def label(value, limit):
    if not isinstance(value, str) or not value.strip() or len(value) > limit or not value.isprintable():
        raise ValueError("Enter a printable label within the character limit.")
    return value.strip()


@bp.get("/study/<key>/figures/contrast-safety")
def editor(key):
    rows, digest = evidence(key)
    defaults = dict(title=TITLE, colors=PALETTE, rows=[dict(id=r["contrast"], label=r["contrast"]) for r in rows])
    return render_template("safety_editor.html", key=key, defaults=defaults, digest=digest)


@bp.post("/study/<key>/figures/contrast-safety/<fmt>")
def render(key, fmt):
    if fmt not in {"svg", "pdf", "png"}:
        abort(404)
    rows, digest = evidence(key)
    design = request.get_json()
    if not isinstance(design, dict) or design.get("source") != digest:
        raise ValueError("Reopen the editor for the current audit.")
    title = label(design.get("title"), 120)
    colors = design.get("colors")
    if (
        not isinstance(colors, dict)
        or colors.keys() != PALETTE.keys()
        or not all(isinstance(c, str) and re.fullmatch(r"#[0-9a-fA-F]{6}", c) for c in colors.values())
    ):
        raise ValueError("Choose a color for each palette entry.")
    selected = design.get("rows")
    by_id = {r["contrast"]: r for r in rows}
    if (
        not isinstance(selected, list)
        or len(selected) != len(rows)
        or any(not isinstance(item, dict) or not isinstance(item.get("id"), str) for item in selected)
        or {item["id"] for item in selected} != set(by_id)
    ):
        raise ValueError("Each contrast must appear exactly once.")
    labels = [label(item.get("label"), 100) for item in selected]
    ordered = [by_id[item["id"]] for item in selected]
    return draw(title, labels, ordered, colors, fmt, digest)


def draw(title, labels, rows, colors, fmt, digest):
    from matplotlib import rc_context
    from matplotlib.colors import LinearSegmentedColormap, Normalize, to_rgb
    from matplotlib.figure import Figure
    from matplotlib.patches import Patch, Rectangle
    from matplotlib.cm import ScalarMappable

    ink = "#1d3557"
    cmap = LinearSegmentedColormap.from_list("divergence", [colors[k] for k in ("low", "mid", "high")])
    values = [[int(r[k]) for k in ("worst_pair_fixed", "worst_pair_presence_absence")] for r in rows]
    norm = Normalize(0, max(1, max(max(pair) for pair in values)))
    with rc_context({"pdf.fonttype": 42, "svg.fonttype": "none", "text.parse_math": False}):
        fig = Figure(figsize=(10, max(5, len(rows) * 0.78 + 2.2)), layout="constrained")
        ax, legend = fig.subplots(1, 2, gridspec_kw={"width_ratios": [4, 1]})
        fig.suptitle(textwrap.fill(title, 65), fontsize=16, weight="bold", color=ink)
        ax.set(
            xlim=(0, 2.15),
            ylim=(len(rows), 0),
            xticks=[0.5, 1.5],
            xticklabels=["Fixed differences", "Presence/absence"],
            yticks=[i + 0.5 for i in range(len(rows))],
            yticklabels=[textwrap.fill(s, 30) for s in labels],
        )
        ax.tick_params(length=0, pad=6, labelsize=10, colors=ink)
        ax.spines[:].set_visible(False)
        for i, (row, pair) in enumerate(zip(rows, values)):
            for j, count in enumerate(pair):
                color = cmap(norm(count))
                ax.add_patch(Rectangle((j, i), 1, 1, facecolor=color, edgecolor="white"))
                rgb = [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in to_rgb(color)]
                lum = sum(v * w for v, w in zip(rgb, (0.2126, 0.7152, 0.0722)))
                ax.text(
                    j + 0.5, i + 0.5, str(count), ha="center", va="center", color="black" if lum > 0.179 else "white"
                )
            status = "flagged" if row["confounded"].upper() == "TRUE" else "clean"
            ax.add_patch(Rectangle((2.03, i), 0.12, 1, facecolor=colors[status], edgecolor="white"))
        legend.axis("off")
        bar = legend.inset_axes([0.12, 0.53, 0.18, 0.38])
        fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=bar)
        bar.set_title("Divergence", loc="left", fontsize=10, color=ink)
        legend.legend(
            handles=[Patch(color=colors["clean"], label="Clean"), Patch(color=colors["flagged"], label="Confounded")],
            title="Verdict",
            loc="center left",
            bbox_to_anchor=(0, 0.32),
            frameon=False,
            fontsize=9,
        )
        out = io.BytesIO()
        metadata = {"Creator": "Tifzoret", "Title": title} if fmt != "png" else {"Software": "Tifzoret", "Title": title}
        metadata["Subject" if fmt == "pdf" else "Description"] = "Contrast safety source SHA-256 " + digest
        fig.savefig(out, format=fmt, dpi=300, metadata=metadata)
    out.seek(0)
    return send_file(
        out,
        mimetype={"svg": "image/svg+xml", "pdf": "application/pdf", "png": "image/png"}[fmt],
        download_name="Fig4_contrast_safety." + fmt,
        as_attachment=True,
    )
