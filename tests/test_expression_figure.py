"""Display edits must preserve model cell identity and saved export URLs."""

import pytest

pytest.importorskip("flask")
pytest.importorskip("pandas")
figure_style = pytest.importorskip("tifzoret.web.expression_figure").figure_style


def test_reversed_export_keeps_labels_and_colors_attached_to_cells():
    data = {
        "gene": "id",
        "symbol": "symbol",
        "group_info": [
            dict(key="baseline", model_index=1, label="Baseline", color="#aaaaaa"),
            dict(key="day7", model_index=0, label="Day 7", color="#bb0000"),
        ],
    }
    groups, title = figure_style(data, dict(reverse="1", color0="#778899", label0="Untreated"))
    assert title == "symbol"
    assert [(g["key"], g["color"], g["label"]) for g in groups] == [
        ("day7", "#bb0000", "Day 7"),
        ("baseline", "#778899", "Untreated"),
    ]
    legacy, _ = figure_style(data, dict(colorA="#010203", colorB="#030201"))
    assert [(g["key"], g["color"]) for g in legacy] == [("day7", "#010203"), ("baseline", "#030201")]
    with pytest.raises(ValueError, match="hex color"):
        figure_style(data, {"color0": "invalid"})
