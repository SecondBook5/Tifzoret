"""Typography and export settings shared by the sample-level publication panels."""

from contextlib import contextmanager
from pathlib import Path
from threading import Lock

_render_lock = Lock()


@contextmanager
def publication_style():
    from matplotlib import rc_context

    navy = "#183B56"
    with (
        _render_lock,
        rc_context(
            {
                "font.family": "sans-serif",
                "font.sans-serif": ["Inter", "DejaVu Sans"],
                "font.size": 9,
                "text.color": navy,
                "axes.labelcolor": navy,
                "axes.edgecolor": navy,
                "xtick.color": navy,
                "ytick.color": navy,
                "svg.fonttype": "none",
                "pdf.fonttype": 42,
                "text.parse_math": False,
            }
        ),
    ):
        yield


def save_publication_figure(fig, buffer, fmt, title, description):
    from matplotlib.text import Text

    fonts = Path(__file__).resolve().parents[1] / "web_assets/fonts"
    for text in fig.findobj(Text):
        face = "Bold" if text.get_fontweight() == "bold" else "Regular"
        prop = text.get_fontproperties().copy()
        prop.set_file(fonts / f"Inter-{face}.ttf")
        text.set_fontproperties(prop)
    metadata = {"Creator": "Tifzoret", "Title": title, "Subject" if fmt == "pdf" else "Description": description}
    fig.savefig(buffer, format=fmt, dpi=600, facecolor="white", metadata=metadata)
