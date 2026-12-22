"""Per-sample expression panels in the Tifzoret publication style."""

import re
import textwrap
from statistics import mean

from .publication_style import publication_style, save_publication_figure

DEFAULT_COLORS = ("#247686", "#b85a36", "#745894", "#a27726")


def figure_style(data, args):
    title = args.get("title", "").strip() or data["symbol"] or data["gene"]
    groups = []
    legacy = "colorA" in args or "colorB" in args
    for i, group in enumerate(data["group_info"]):
        color = args.get(f"color{i}", group["color"])
        if legacy and group["model_index"] < 2:
            color = args.get(("colorA", "colorB")[group["model_index"]], color)
        if not re.fullmatch(r"#[0-9A-Fa-f]{6}", color):
            raise ValueError("Choose a six-digit hex color for each group.")
        label = args.get(f"label{i}", "").strip() or group["label"]
        if len(label) > 100:
            raise ValueError("Use group labels of 100 characters or fewer.")
        groups.append(dict(group, color=color, label=label))
    if len(title) > 140:
        raise ValueError("Use a figure title of 140 characters or fewer.")
    if legacy:
        groups.sort(key=lambda group: group["model_index"])
    if args.get("reverse") == "1":
        groups.reverse()
    return groups, title


def render_expression(buffer, fmt, data, groups, title):
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    navy, muted = "#183B56", "#697783"
    with publication_style():
        fig = Figure(figsize=(max(4.5, 1.45 * len(groups)), 3.8), layout="constrained")
        ax = fig.subplots()
        fig.suptitle(textwrap.fill(title, 46), fontweight="bold", fontsize=13)
        ax.set_title(data["context"], color=muted, fontsize=10)
        means, labels = [], []
        for i, group in enumerate(groups):
            values = [row["cpm"] for row in data["rows"] if row["group"] == group["key"]]
            n = len(values)
            x = [i + 0.32 * ((j + 0.5) / n - 0.5) for j in range(n)]
            ax.scatter(x, values, facecolor=group["color"], edgecolor="white", linewidth=0.65, s=40, zorder=3)
            means.append(mean(values))
            labels.append(f"{textwrap.fill(group['label'], 19)}\n(n = {n})")
        # Only a two-group effect has a meaningful line between its two means.
        paired_levels = len(groups) == 2 and {g["weight"] for g in groups} == {-1, 1}
        centers = [i + 0.21 for i in range(len(groups))]
        ax.plot(
            centers,
            means,
            color=navy,
            linestyle="-" if paired_levels else "none",
            lw=0.85,
            marker="D",
            markersize=4.5,
            zorder=2,
        )
        ax.set(
            xticks=range(len(groups)),
            xticklabels=labels,
            xlim=(-0.48, len(groups) - 0.48),
            ylabel="Expression (counts per million)",
        )
        top = max(row["cpm"] for row in data["rows"]) or 1
        ax.set_ylim(-0.035 * top, 1.14 * top)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5, min_n_ticks=2))
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E7ECF0", linewidth=0.65)
        ax.yaxis.label.set_fontweight("bold")
        unit = "mouse" if data["unit"] == "mice" else "sample"
        handles = [
            Line2D([], [], ls="", marker="o", color=muted, markersize=5, label=f"One {unit}"),
            Line2D([], [], ls="", marker="D", color=navy, markersize=4, label="Group mean"),
        ]
        fig.legend(handles=handles, loc="outside lower center", frameon=False, ncols=2, fontsize=8)
        description = f"{data['gene']} | {data['contrast']} | per-sample counts per million"
        save_publication_figure(fig, buffer, fmt, title, description)
