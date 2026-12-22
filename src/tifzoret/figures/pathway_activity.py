"""Resolve the saved activity heatmap and render selections using its R constructor."""

import fcntl
import hashlib
import json
import re
import subprocess
import tempfile
from pathlib import Path

from .registry import PANEL_REGISTRY

SCRIPTS = Path(__file__).resolve().parents[1] / "workflow/scripts"
EXPORT = SCRIPTS / "04_enrichment/export_score_heatmap.R"


def heatmap_variant():
    constructor = PANEL_REGISTRY["gsva_heatmap"]
    return constructor.variants[constructor.default_variant]


def selected_heatmap(root, cache_root, panel, fmt, args):
    variant = heatmap_variant()
    matrix = root / next(p for p in variant.displayed_data if p.endswith("/gsva_scores.tsv")).format(
        contrast=panel["interaction"]
    )
    title = args.get("title", "").strip() or panel["title"]
    if len(title) > 140 or any(ord(c) < 32 for c in title):
        raise ValueError("Use a single-line title of up to 140 characters.")
    samples = []
    for i, cell in enumerate(panel["cells"]):
        color = args.get(f"color{i}", cell["color"])
        if not re.fullmatch(r"#[0-9a-fA-F]{6}", color):
            raise ValueError("Use six-digit hex colors for the condition strip.")
        label = f"{cell['arm']}\n{cell['label']}"
        samples.extend(dict(sample=p["sample"], label=label, color=color) for p in cell["points"])
    options = dict(
        samples=samples,
        title=title,
        method=panel["method"],
        caption=panel["caption"],
        ids=args.get("ids", "1" if panel["label_ids"] else "0") == "1",
    )
    sources = (matrix, EXPORT, EXPORT.with_name("score_heatmap.R"), SCRIPTS / "utils.R")
    stamps = [(str(p), p.stat().st_mtime_ns, p.stat().st_size) for p in sources]
    digest = hashlib.sha256(json.dumps([options, panel["term"], stamps], sort_keys=True).encode()).hexdigest()
    cache = cache_root / digest
    cache.mkdir(parents=True, exist_ok=True)
    out = cache / f"panel.{fmt}"
    if out.is_file():
        return out
    with (cache / "render.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if out.is_file():
            return out
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            tmp = Path(tmp)
            if not (cache / "panel.pdf").is_file():
                spec = tmp / "selection.json"
                spec.write_text(json.dumps(options), encoding="utf-8")
                subprocess.run(
                    ["Rscript", "--vanilla", str(EXPORT), str(matrix), panel["term"], str(spec), str(tmp / "panel")],
                    check=True,
                    timeout=120,
                )
                for name in ("panel.png", "panel.pdf"):
                    (tmp / name).replace(cache / name)
            if fmt == "svg":
                # Preserve editable text from the same engine PDF used for download.
                subprocess.run(
                    [
                        "mutool",
                        "convert",
                        "-F",
                        "svg",
                        "-O",
                        "text=text",
                        "-o",
                        str(tmp / "page%d.svg"),
                        str(cache / "panel.pdf"),
                        "1",
                    ],
                    check=True,
                    timeout=60,
                )
                (tmp / "page1.svg").replace(out)
    return out
