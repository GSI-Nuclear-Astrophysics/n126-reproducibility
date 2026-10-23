"""Spectrum panels adapted from the manuscript repository, with ODS labels."""

from __future__ import annotations

import csv
import json
from io import BytesIO
from itertools import pairwise
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from PIL import Image

from .plotting import (
    DOUBLE_COLUMN_WIDTH_IN, PANEL_LABEL_SIZE_PT, TEXT_SIZE_PT, set_style, verify_typography,
)

ROOT = Path(__file__).resolve().parents[2]
COLORS = {"target": "#C00000", "calibrant": "#1F4E79", "isomer": "#7A3E9D"}
STYLES = {"target": "-", "calibrant": ":", "isomer": "--"}


def load_setting(name, spectrum_file=None):
    path = ROOT / spectrum_file if spectrum_file else ROOT / "inputs/spectra" / f"{name}.npz"
    with np.load(path, allow_pickle=False) as arrays:
        data = {key: arrays[key] for key in arrays.files}
    with (ROOT / "inputs/spectra" / f"{name}_labels.csv").open() as stream:
        peaks = list(csv.DictReader(stream))
    for peak in peaks:
        peak["rf_frequency_hz"] = float(peak["rf_frequency_hz"])
        peak["harmonic"] = int(peak["harmonic"])
    return data, peaks


def close_box(ax):
    ax.tick_params(direction="in", which="both", top=True, right=True)
    ax.minorticks_on()
    for spine in ax.spines.values():
        spine.set_visible(True)


def break_marks(left, right):
    d = 0.012
    for ax, x0 in ((left, 1), (right, 0)):
        for y0 in (0, 1):
            ax.plot(
                (x0 - d, x0 + d),
                (y0 - d, y0 + d),
                transform=ax.transAxes,
                color="black",
                lw=0.75,
                clip_on=False,
            )


def spectrum_row(
    fig, slot, name, title, *, spectrum_file=None,
    label_fontsize_pt=5.8, show_harmonics=True,
    frequency_axis_label="RF frequency (MHz)",
    segments_mhz=None,
):
    data, peaks = load_setting(name, spectrum_file=spectrum_file)
    segments = data["segments_mhz"] if segments_mhz is None else np.asarray(segments_mhz)
    widths = np.diff(segments, axis=1)[:, 0]
    grid = slot.subgridspec(1, len(segments), width_ratios=widths, wspace=0.065)
    power = data["power_arb"]
    floor = max(float(np.percentile(power, 99.9)) * 1e-5, np.finfo(float).eps)
    offset = max(floor - float(power.min()), 0)
    axes, labels = [], []
    for i, (lo, hi) in enumerate(segments):
        ax = fig.add_subplot(grid[0, i], sharey=axes[0] if axes else None)
        axes.append(ax)
        mask = (data["frequency_hz"] >= lo * 1e6) & (data["frequency_hz"] <= hi * 1e6)
        ax.plot(
            data["frequency_hz"][mask] / 1e6,
            power[mask] + offset,
            color="black",
            lw=0.7,
        )
        ax.set_yscale("log")
        ax.set_xlim(lo, hi)
        visible = [p for p in peaks if lo * 1e6 <= p["rf_frequency_hz"] <= hi * 1e6]
        for peak in visible:
            rf = peak["rf_frequency_hz"] / 1e6
            color = COLORS[peak["role"]]
            ax.axvline(rf, color=color, ls=STYLES[peak["role"]], lw=0.9, alpha=0.95)
            ax.text(
                rf,
                0.95,
                peak["label"],
                transform=ax.get_xaxis_transform(),
                rotation=90,
                ha="right",
                va="top",
                fontsize=label_fontsize_pt,
                color=color,
                clip_on=True,
            )
            labels.append(peak["species_id"])
        if show_harmonics:
            harmonics = sorted({p["harmonic"] for p in visible})
            ax.text(
                0.97,
                0.04,
                "$h=" + ",".join(map(str, harmonics)) + "$",
                transform=ax.transAxes,
                ha="right",
                va="bottom",
                fontsize=6.5,
            )
        ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=2, prune="both"))
        ax.xaxis.set_major_formatter(mpl.ticker.FormatStrFormatter("%.3f"))
        ax.set_xlabel(frequency_axis_label)
        close_box(ax)
        ax.spines["left"].set_visible(i == 0)
        ax.spines["right"].set_visible(i == len(segments) - 1)
        ax.tick_params(
            axis="y",
            which="both",
            left=i == 0,
            right=i == len(segments) - 1,
            labelleft=i == 0,
        )
        if i == 0:
            ax.set_ylabel("Power (arb.)")
    for left, right in pairwise(axes):
        break_marks(left, right)
    axes[0].text(
        0.01, 1.09, title, transform=axes[0].transAxes, va="bottom", fontsize=TEXT_SIZE_PT
    )
    assert sorted(labels) == sorted(p["species_id"] for p in peaks)
    return axes, labels


def spectrum_legend(fig, y=1.01):
    handles = [Line2D([], [], color="black", lw=0.9, label="Spectrum")]
    for role, label in (
        ("target", "Reported mass"),
        ("calibrant", "Reference"),
        ("isomer", "Isomer"),
    ):
        handles.append(Line2D([], [], color=COLORS[role], ls=STYLES[role], label=label))
    fig.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, y),
        ncol=4,
        frameon=False,
        fontsize=6.8,
    )


def make_setting(name, title):
    set_style()
    config = json.loads((ROOT / "config/spectra.json").read_text())
    display = dict(config.get("spectrum_display_defaults", {}))
    if name == "205Au77":
        display.update(config.get("figure2c", {}))
    if name == "203Pt":
        display.update(config.get("extended_data", {}).get(name, {}))
    fig = plt.figure(figsize=(DOUBLE_COLUMN_WIDTH_IN, 2.7))
    spectrum_row(fig, fig.add_gridspec(1, 1)[0, 0], name, title, **display)
    spectrum_legend(fig, y=1.08)
    return fig


def make_extended(settings):
    set_style()
    config = json.loads((ROOT / "config/spectra.json").read_text())
    display = config.get("spectrum_display_defaults", {})
    chosen = [s for s in settings if s["name"] != "205Au77"]
    fig = plt.figure(figsize=(DOUBLE_COLUMN_WIDTH_IN, 6.4))
    grid = fig.add_gridspec(len(chosen), 1, hspace=0.72)
    for i, setting in enumerate(chosen):
        row_display = dict(display)
        row_display.update(config.get("extended_data", {}).get(setting["name"], {}))
        axes, _ = spectrum_row(
            fig, grid[i, 0], setting["name"], setting["title"], **row_display
        )
        for ax in axes:
            ax.yaxis.set_major_locator(mpl.ticker.LogLocator(base=10, numticks=100))
            ax.yaxis.set_major_formatter(mpl.ticker.LogFormatterMathtext(base=10))
            ax.yaxis.set_minor_locator(
                mpl.ticker.LogLocator(base=10, subs=np.arange(2, 10), numticks=100)
            )
            ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        axes[0].text(
            0,
            1.25,
            "abc"[i],
            transform=axes[0].transAxes,
            fontsize=PANEL_LABEL_SIZE_PT,
            fontweight="bold",
            va="bottom",
        )
    spectrum_legend(fig, y=1.015)
    return fig


def make_figure2():
    set_style()
    fig = plt.figure(figsize=(DOUBLE_COLUMN_WIDTH_IN, 4.3))
    grid = fig.add_gridspec(2, 1, height_ratios=(1, 1.35), hspace=0.38)
    config = json.loads((ROOT / "config/spectra.json").read_text())
    display = config.get("figure2c", {})
    detail = config.get("figure2de", {})
    axes, _ = spectrum_row(
        fig, grid[0, 0], "205Au77", "$^{205}$Au$^{77+}$ setting", **display
    )
    axes[0].text(
        0, 1.28, "c", transform=axes[0].transAxes,
        fontsize=PANEL_LABEL_SIZE_PT, fontweight="bold"
    )
    bottom = grid[1, 0].subgridspec(
        1, 2, width_ratios=detail.get("panel_width_ratios", [1.15, 1.0]), wspace=0.35
    )
    ax_d = fig.add_subplot(bottom[0, 0])
    with np.load(ROOT / "inputs/spectra/205Au77_fit.npz", allow_pickle=False) as raw:
        fit = {key: raw[key] for key in raw.files}
    info = json.loads((ROOT / "inputs/spectra/205Au77_fit.json").read_text())
    data, _ = load_setting("205Au77")
    tx = fit["template_u"] + info["raw_cog_hz"]
    template_lo, template_hi = info["template_region_hz"]
    padding = detail.get("template_data_padding_hz", 200.0)
    mask = ((data["frequency_hz"] >= template_lo - padding)
            & (data["frequency_hz"] <= template_hi + padding))
    ax_d.plot(
        data["frequency_hz"][mask] / 1e6,
        data["power_arb"][mask] * 1e4,
        "o",
        ms=2.4,
        color="black",
        label="Data",
    )
    ax_d.plot(
        tx / 1e6,
        info["raw_area"] * fit["template_pdf"] * 1e4,
        color="black",
        lw=1.0,
        label="Template",
    )
    background_color = "#9E928D"
    ax_d.axhline(0, color=background_color, ls="--", lw=0.8, zorder=0)
    ax_d.axvline(info["raw_cog_hz"] / 1e6, color="0.25", ls="--", lw=0.8)
    label_size = detail.get("component_label_fontsize_pt", TEXT_SIZE_PT)
    ax_d.text(
        0.12, 0.53, r"$^{\mathbf{205}}\mathbf{Hg}^{\mathbf{77+}}$",
        transform=ax_d.transAxes, fontsize=label_size, fontweight="bold", color="0.2",
    )
    ax_d.set_xlim(
        min(tx.min(), template_lo - padding) / 1e6,
        max(tx.max(), template_hi + padding) / 1e6,
    )
    ax_d.set_xlabel("Frequency (MHz)")
    ax_d.set_ylabel(r"Power (arb.) $\times10^{-4}$")
    ax_d.legend(frameon=False, fontsize=6, loc="upper left")
    ax_d.annotate(
        "d", (0, 1), xycoords="axes fraction", xytext=(0, 2),
        textcoords="offset points", va="bottom", fontsize=PANEL_LABEL_SIZE_PT, fontweight="bold",
    )
    sub = bottom[0, 1].subgridspec(2, 1, height_ratios=(2.6, 1), hspace=0.12)
    ax_e = fig.add_subplot(sub[0, 0])
    ax_r = fig.add_subplot(sub[1, 0], sharex=ax_e)
    x_limits = detail.get("doublet_xlim_mhz", [412.5147, 412.51775])
    if detail.get("fit_parameters_file"):
        parameters = json.loads((ROOT / detail["fit_parameters_file"]).read_text())
        assert parameters["source_overlay_sha256"] == info["source_overlay_sha256"]
        assert parameters["background"] == 0 and np.all(fit["background"] == 0)

        def components_at(frequencies):
            return np.array([
                area / scale * np.interp(
                    (frequencies - mu) / scale, fit["template_u"], fit["template_pdf"],
                    left=0, right=0,
                )
                for area, scale, mu in zip(
                    parameters["areas"], parameters["scales"], fit["mus"]
                )
            ])

        np.testing.assert_array_equal(components_at(fit["x"]), fit["components"])
        extra = ((data["frequency_hz"] >= x_limits[0] * 1e6)
                 & (data["frequency_hz"] < fit["x"][0]))
        prefix_x, prefix_y = data["frequency_hz"][extra], data["power_arb"][extra]
        prefix_components = components_at(prefix_x)
        prefix_model = prefix_components.sum(axis=0)
        for key, prefix in (
            ("x", prefix_x), ("y", prefix_y), ("background", np.zeros(len(prefix_x))),
            ("y_model", prefix_model), ("residual", prefix_y - prefix_model),
        ):
            fit[key] = np.concatenate((prefix, fit[key]))
        fit["components"] = np.concatenate((prefix_components, fit["components"]), axis=1)
    x = fit["x"] / 1e6
    ax_e.plot(
        x, fit["y"] * 1e4, "o", ms=2.4, color="black", label="Data", zorder=5
    )
    ax_e.plot(
        x, fit["y_model"] * 1e4, color="#C00000", lw=1.2,
        label="Total fit", zorder=4,
    )
    colors = ("#0072B2", "#D55E00", "0.55")
    for index, (component, color) in enumerate(zip(fit["components"], colors)):
        if index < 2:
            ax_e.fill_between(x, 0, component * 1e4, color=color, alpha=0.18, zorder=1)
            ax_e.plot(x, component * 1e4, color=color, lw=0.95, zorder=2)
            ax_e.axvline(fit["mus"][index] / 1e6, color=color, ls=":", lw=0.7)
        else:
            ax_e.plot(x, component * 1e4, "--", color=color, lw=0.7, zorder=2)
    ax_e.plot(
        x, fit["background"] * 1e4, color=background_color, ls="--",
        lw=0.8, label="Background", zorder=3,
    )
    ax_e.text(
        fit["mus"][0] / 1e6 + 0.00015, 0.85,
        r"$^{\mathbf{205m}}\mathbf{Au}^{\mathbf{77+}}$",
        ha="center", fontsize=label_size, fontweight="bold", color="0.2", zorder=6,
    )
    ax_e.text(
        fit["mus"][1] / 1e6 + 0.00005, 0.43,
        r"$^{\mathbf{205g}}\mathbf{Au}^{\mathbf{77+}}$",
        ha="center", fontsize=label_size, fontweight="bold", color="#C00000", zorder=6,
    )
    ax_e.set_xlim(*x_limits)
    ax_e.set_ylim(-0.1, 3.2)
    ax_e.set_ylabel(r"Power (arb.) $\times10^{-4}$")
    ax_e.legend(
        frameon=False,
        fontsize=5.7, loc="upper left", handlelength=1.5,
        labelspacing=0.25, borderaxespad=0.35,
    )
    ax_e.annotate(
        "e", (0, 1), xycoords="axes fraction", xytext=(0, 2),
        textcoords="offset points", va="bottom", fontsize=PANEL_LABEL_SIZE_PT, fontweight="bold",
    )
    ax_e.tick_params(labelbottom=False)
    ax_r.plot(x, fit["residual"] * 1e4, ".-", ms=2, lw=0.6, color="0.2")
    ax_r.axhline(0, color="black", lw=0.7)
    ax_r.set_xlabel("Frequency (MHz)")
    ax_r.set_ylabel(r"Residual $\times10^{-4}$")
    ax_r.yaxis.set_major_locator(mpl.ticker.MultipleLocator(0.25))
    for ax in (ax_d, ax_e, ax_r):
        close_box(ax)
        ax.xaxis.set_major_formatter(mpl.ticker.FormatStrFormatter("%.3f"))
    ax_d.xaxis.set_major_locator(mpl.ticker.FixedLocator([412.520, 412.521]))
    ax_e.xaxis.set_major_locator(mpl.ticker.FixedLocator([412.515, 412.516, 412.517]))
    spectrum_legend(fig, y=1.005)
    return fig


def save_figure(fig, path):
    verify_typography(fig, path)
    for suffix in ("pdf", "svg", "png"):
        fig.savefig(path.with_suffix("." + suffix), bbox_inches="tight", dpi=300)
    if path.name == "extended_data_figure1":
        export_extended_data(fig, path)
    plt.close(fig)


def export_extended_data(fig, path):
    """Write matching RGB, 300-dpi TIFF and JPEG submission copies."""
    with BytesIO() as stream:
        fig.savefig(stream, format="png", bbox_inches="tight", dpi=300,
                    facecolor="white", transparent=False)
        stream.seek(0)
        with Image.open(stream) as source:
            rgb = source.convert("RGB")
    rgb.save(path.with_suffix(".tif"), format="TIFF", compression="tiff_lzw", dpi=(300, 300))
    rgb.save(path.with_suffix(".jpg"), format="JPEG", quality=95, subsampling=0,
             optimize=True, dpi=(300, 300))
    record = {
        "colour_mode": "RGB", "dpi": 300,
        "pixel_size": list(rgb.size),
        "physical_size_mm": [pixels / 300 * 25.4 for pixels in rgb.size],
        "TIFF_compression": "LZW (lossless)",
        "JPEG_quality": 95, "JPEG_chroma_subsampling": "4:4:4",
        "source": "Same figure object, crop and 300-dpi rasterization as the vector master.",
    }
    validation = path.parent.parent / "validation"
    validation.mkdir(parents=True, exist_ok=True)
    (validation / "extended_data_export.json").write_text(json.dumps(record, indent=2) + "\n")
    rgb.close()


def build():
    settings = json.loads((ROOT / "config/spectra.json").read_text())["settings"]
    output = ROOT / "build/figures"
    output.mkdir(parents=True, exist_ok=True)
    for setting in settings:
        save_figure(
            make_setting(setting["name"], setting["title"]),
            output / ("spectrum_" + setting["name"]),
        )
    save_figure(make_extended(settings), output / "extended_data_figure1")
    save_figure(make_figure2(), output / "figure2_data_panels")
    return {
        s["name"]: [p["species_id"] for p in load_setting(s["name"])[1]]
        for s in settings
    }
