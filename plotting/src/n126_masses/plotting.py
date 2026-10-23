"""Shared figure style, adapted from the manuscript reproduction repository."""

import matplotlib as mpl
from matplotlib.text import Text
import json

DOUBLE_COLUMN_WIDTH_IN = 183 / 25.4
TEXT_SIZE_PT = 7.0
PANEL_LABEL_SIZE_PT = 8.0


def set_style() -> None:
    """Compact, journal-style matplotlib rcParams shared by all figures."""
    mpl.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "mathtext.fontset": "dejavusans",
            "mathtext.default": "regular",
            "axes.unicode_minus": False,
            "font.size": TEXT_SIZE_PT,
            "axes.labelsize": TEXT_SIZE_PT,
            "xtick.labelsize": 6.8,
            "ytick.labelsize": 6.8,
            "legend.fontsize": 6.8,
            "axes.linewidth": 0.75,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "savefig.dpi": 600,
            "figure.dpi": 140,
        }
    )


def verify_typography(fig, output_path):
    """Check nominal text sizes at the native export size before writing."""
    fig.canvas.draw()
    ordinary, panels = [], []
    for text in fig.findobj(Text):
        if not text.get_visible() or not text.get_text().strip():
            continue
        size = float(text.get_fontsize())
        value = text.get_text()
        if value in {"a", "b", "c", "d", "e"}:
            assert abs(size - PANEL_LABEL_SIZE_PT) < 1e-8, (output_path.name, value, size)
            assert text.get_fontweight() in {"bold", "heavy", 700, 800, 900}, (output_path.name, value)
            panels.append(value)
        else:
            assert 5.0 <= size <= TEXT_SIZE_PT, (output_path.name, value, size)
            ordinary.append(size)
    report = {
        "ordinary_text_nominal_sizes_pt": sorted(set(ordinary)),
        "ordinary_text_count": len(ordinary),
        "panel_letters": panels,
        "panel_letter_size_pt": PANEL_LABEL_SIZE_PT,
        "panel_letters_bold": True,
        "all_nominal_sizes_passed": True,
        "mathematical_superscripts_and_subscripts": "Natural mathtext scaling within the nominal label size.",
    }
    destination = output_path.parent.parent / "validation/typography"
    destination.mkdir(parents=True, exist_ok=True)
    (destination / (output_path.name + ".json")).write_text(json.dumps(report, indent=2) + "\n")
    return report
