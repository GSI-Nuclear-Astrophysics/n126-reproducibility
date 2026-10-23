"""Figures 1(a,b), 3(a-c), 4: mass-systematics plots built from data/reference/*.csv.

Data provenance: README.md, provenance.json and the regenerated
mass-combination tables from scripts/build_mass_figures.py.
"""

from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from n126_masses import mass_tables as mt
from n126_masses.plotting import (
    DOUBLE_COLUMN_WIDTH_IN, PANEL_LABEL_SIZE_PT, TEXT_SIZE_PT, set_style,
)

BLACK = "black"
GREY = "0.55"
RED = "red"
YUAN22_COLOR = "#7A3E9D"

ELEMENTS_Z76_82 = {76: "Os", 77: "Ir", 78: "Pt", 79: "Au", 80: "Hg", 81: "Tl", 82: "Pb"}
ELEMENTS_Z76_92 = {
    **ELEMENTS_Z76_82,
    83: "Bi",
    84: "Po",
    85: "At",
    86: "Rn",
    87: "Fr",
    88: "Ra",
    89: "Ac",
    90: "Th",
    91: "Pa",
    92: "U",
}
ELEMENT_COLORS = {
    "Pt": "#56B4E9",
    "Au": "#009E73",
    "Hg": "#CC79A7",
    "Tl": "#E69F00",
    "Pb": "black",
}
ELEMENT_MARKERS = {76: "o", 77: "s", 78: "^", 79: "D", 80: "v", 81: "P", 82: "X"}

MODEL_STYLE = {
    "FRDM12_MeV": {"color": "#D55E00", "marker": "X", "ls": "-", "label": "FRDM12"},
    "BSk21_MeV": {"color": "#0072B2", "marker": "^", "ls": "-", "label": "BSk21"},
    "WS4_RBF_MeV": {"color": "#009E73", "marker": "v", "ls": "-", "label": "WS4+RBF"},
    "Yuan22_SM_MeV": {
        "color": YUAN22_COLOR,
        "marker": "s",
        "ls": "--",
        "label": "Shell model",
    },
}


def _close_box(ax) -> None:
    for side in ("left", "right", "top", "bottom"):
        ax.spines[side].set_visible(True)
    ax.tick_params(direction="in", which="both", top=True, right=True)
    ax.tick_params(which="major", length=4.0, width=0.75)
    ax.tick_params(which="minor", length=2.2, width=0.55)
    ax.xaxis.set_minor_locator(mpl.ticker.AutoMinorLocator())
    ax.yaxis.set_minor_locator(mpl.ticker.AutoMinorLocator())


def _grid(ax) -> None:
    ax.grid(True, which="major", alpha=0.28, lw=0.6)
    ax.grid(True, which="minor", alpha=0.12, lw=0.4)
    ax.set_axisbelow(True)


def _contiguous_segments(
    ax, df: pd.DataFrame, xcol: str, ycol: str, *, step: int, **kwargs
) -> None:
    """Plot only across x-values `step` apart -- no line bridging a gap."""
    d = df.dropna(subset=[xcol, ycol]).sort_values(xcol)
    if d.empty:
        return
    segments, current = [], [d.iloc[0]]
    for i in range(1, len(d)):
        if int(d.iloc[i][xcol]) == int(d.iloc[i - 1][xcol]) + step:
            current.append(d.iloc[i])
        else:
            segments.append(pd.DataFrame(current))
            current = [d.iloc[i]]
    segments.append(pd.DataFrame(current))
    label = kwargs.pop("label", None)
    for seg in segments:
        if len(seg) >= 2:
            ax.plot(seg[xcol], seg[ycol], label=label, **kwargs)
            label = None


def _errorbar_group(
    ax,
    sub: pd.DataFrame,
    xcol: str,
    ycol: str,
    errcol,
    *,
    marker: str,
    color: str,
    open_face: bool = False,
    ms: float = 5.0,
    alpha: float = 1.0,
    zorder: int = 5,
    x_offset: float = 0.0,
    label=None,
    edge_color=None,
) -> None:
    if sub.empty:
        return
    yerr = sub[errcol] if errcol and errcol in sub else None
    ax.errorbar(
        sub[xcol] + x_offset,
        sub[ycol],
        yerr=yerr,
        fmt=marker,
        ms=ms,
        mfc=("none" if open_face else color),
        mec=edge_color or color,
        mew=0.55 if edge_color else 0.8,
        color=color,
        ecolor=color,
        elinewidth=0.8,
        capsize=1.8,
        capthick=0.8,
        alpha=alpha,
        zorder=zorder,
        label=label,
    )


def _plot_star_series(
    ax,
    df: pd.DataFrame,
    xcol: str,
    ycol: str,
    errcol: str,
    *,
    marker: str,
    x_offset: float = 0.0,
    ms: float = 5.0,
    this_work_ms: float = 8.0,
    base_color: str = BLACK,
) -> None:
    """Draw measured baselines, extrapolated companions and updated stars."""
    is_this_work = df["uses_new_exp"]
    is_extrap = df["uses_ame2020_extrapolated"] | df["uses_ame2026_extrapolated"]
    extrapolated_update = (df["variant"] != "AME2020") & ~is_this_work & is_extrap

    _errorbar_group(
        ax,
        df[~is_this_work & ~is_extrap],
        xcol,
        ycol,
        errcol,
        marker=marker,
        color=base_color,
        ms=ms,
        zorder=4,
        x_offset=x_offset,
    )
    _errorbar_group(
        ax,
        df[~is_this_work & is_extrap & ~extrapolated_update],
        xcol,
        ycol,
        errcol,
        marker=marker,
        color=GREY if base_color == BLACK else base_color,
        open_face=True,
        alpha=0.65,
        ms=ms,
        zorder=3,
        x_offset=x_offset,
    )
    _errorbar_group(
        ax,
        df[extrapolated_update],
        xcol,
        ycol,
        errcol,
        marker="D",
        color="#E69F00",
        open_face=True,
        ms=ms,
        zorder=7,
        x_offset=x_offset,
    )

    closed = df[is_this_work & (df["star_style"] == "closed_star_only_experimental")]
    open_ = df[
        is_this_work & (df["star_style"] == "open_star_uses_extrapolated_companion")
    ]
    _errorbar_group(
        ax,
        closed,
        xcol,
        ycol,
        errcol,
        marker="*",
        color=RED,
        edge_color=BLACK,
        ms=this_work_ms,
        zorder=8,
        x_offset=x_offset,
    )
    _errorbar_group(
        ax,
        open_,
        xcol,
        ycol,
        errcol,
        marker="*",
        color=RED,
        open_face=True,
        ms=this_work_ms,
        zorder=8,
        x_offset=x_offset,
    )


def _preferred_series(df: pd.DataFrame, coordinate: str) -> pd.DataFrame:
    """Select one adopted result per coordinate, preferring updated inputs."""
    selected = df.assign(_updated=df["variant"].ne("AME2020"))
    return (
        selected.sort_values([coordinate, "_updated"])
        .drop_duplicates(coordinate, keep="last")
        .sort_values(coordinate)
    )


def _connect_comparison_series(
    ax, df: pd.DataFrame, coordinate: str, *, step: int, color: str, x_offset: float = 0
) -> None:
    """Connect measured combinations and draw extrapolation branches dotted."""
    preferred = _preferred_series(df, coordinate)

    def measured(row):
        return not (
            row["uses_ame2020_extrapolated"] or row["uses_ame2026_extrapolated"]
        )

    for (_, left), (_, right) in zip(
        preferred.iloc[:-1].iterrows(), preferred.iloc[1:].iterrows()
    ):
        if int(right[coordinate]) - int(left[coordinate]) != step:
            continue
        if measured(left) and measured(right):
            ax.plot(
                [left[coordinate] + x_offset, right[coordinate] + x_offset],
                [left["value_MeV"], right["value_MeV"]],
                color=color,
                ls="-",
                lw=1.05,
                zorder=2,
            )

    # The baseline continuation starts at the last unchanged measured
    # point, so its dashed line visibly separates from the revised curve.
    baseline = df[df["variant"].eq("AME2020")].sort_values(coordinate)
    changed = set(df.loc[df["variant"].ne("AME2020"), coordinate])
    for (_, left), (_, right) in zip(
        baseline.iloc[:-1].iterrows(), baseline.iloc[1:].iterrows()
    ):
        comparison = (
            left[coordinate] in changed
            or right[coordinate] in changed
            or not measured(left)
            or not measured(right)
        )
        if comparison and int(right[coordinate]) - int(left[coordinate]) == step:
            ax.plot(
                [left[coordinate] + x_offset, right[coordinate] + x_offset],
                [left["value_MeV"], right["value_MeV"]],
                color=color if color != BLACK else GREY,
                ls=":",
                lw=0.8,
                zorder=1,
            )


def add_figure3_legend(
    fig: Figure, *, standalone: bool = False, include_extrapolated: bool = False
) -> None:
    """Put source and model keys above the panels."""
    handles = [
        Line2D([0], [0], marker="o", color=BLACK, lw=0, ms=4.2, label="AME2020"),
        Line2D(
            [0],
            [0],
            marker="*",
            mfc=RED,
            mec=BLACK,
            mew=0.55,
            color=RED,
            lw=0,
            ms=8,
            label="This work",
        ),
        Line2D([0], [0], color=YUAN22_COLOR, lw=1.1, ls="--", label="Shell model"),
    ]
    if include_extrapolated:
        handles.append(
            Line2D(
                [0],
                [0],
                marker="D",
                mfc="none",
                mec="#E69F00",
                color="#E69F00",
                lw=0,
                ms=4.5,
                label="Updated extrapolation",
            )
        )
    columns = 2 if standalone and include_extrapolated else len(handles)
    if standalone:
        fig.legend(
            handles=handles,
            ncol=columns,
            frameon=False,
            loc="upper center",
            bbox_to_anchor=(0.52, 1.015),
            fontsize=7.0,
            handlelength=1.4,
            handletextpad=0.4,
            columnspacing=1.1,
        )
    else:
        fig.axes[0].legend(
            handles=handles,
            ncol=3,
            frameon=False,
            loc="lower left",
            bbox_to_anchor=(0.0, 1.045),
            fontsize=6.7,
            handlelength=1.25,
            handletextpad=0.3,
            columnspacing=0.9,
        )


def _integer_x_ticks(ax) -> None:
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    ax.tick_params(axis="x", which="minor", bottom=False, top=False)


# --- Figure 1a ---------------------------------------------------------


def make_figure1_panel_a() -> Figure:
    set_style()
    status = mt.load_figure1_chart_status()
    fig, ax = plt.subplots(figsize=(108 / 25.4, 83 / 25.4))

    cell_w, cell_h = 0.92, 0.82
    color_measured, color_measured_edge = "0.62", "0.25"
    color_extrap_edge = "0.35"
    color_new, color_new_extrap, color_auxiliary = "#D73027", "#E69F00", "#F26B38"
    anchor = (82, 126)

    for row in status.itertuples():
        z, n = int(row.Z), int(row.N)
        is_new = row.is_new_this_work
        is_aux = row.is_auxiliary_this_work_unlabelled
        is_anchor = (z, n) == anchor
        is_new_extrap = row.is_new_extrap_this_work
        is_extrap20 = row.is_AME2020_extrapolated
        is_stable = row.is_stable_anchor

        alpha = 1.0
        if is_new:
            face, edge, lw = color_new, "black", 1.15
        elif is_aux:
            face, edge, lw = color_auxiliary, "black", 1.05
        elif is_anchor:
            face, edge, lw = "black", "black", 1.05
        elif is_new_extrap:
            face, edge, lw = color_new_extrap, "black", 1.05
        elif is_extrap20:
            face, edge, lw = "white", color_extrap_edge, 0.95
        elif row.has_AME2020:
            face, edge, lw, alpha = color_measured, color_measured_edge, 0.55, 0.72
        else:
            face, edge, lw, alpha = "white", "0.82", 0.45, 0.45

        ax.add_patch(
            Rectangle(
                (n - cell_w / 2, z - cell_h / 2),
                cell_w,
                cell_h,
                facecolor=face,
                edgecolor=edge,
                linewidth=lw,
                alpha=alpha,
                zorder=2,
            )
        )
        if is_extrap20 and not (is_new or is_new_extrap or is_aux):
            ax.plot(
                [n - 0.32, n + 0.32],
                [z - 0.26, z + 0.26],
                color="0.70",
                lw=0.55,
                zorder=3,
            )
        if is_stable:
            ax.add_patch(
                Rectangle(
                    (n - cell_w / 2, z - cell_h / 2),
                    cell_w,
                    cell_h,
                    facecolor="black",
                    edgecolor="black",
                    linewidth=0.9,
                    zorder=5,
                )
            )

        label, label_color = None, "black"
        if is_new:
            label, label_color = row.symbol, "white"
        elif is_aux or is_new_extrap:
            label, label_color = row.symbol, "black"
        elif is_anchor:
            label, label_color = r"$^{208}$Pb", "white"
        if label is not None:
            display = (
                f"{int(row.A)}\n{row.symbol}"
                if is_new or is_aux or is_new_extrap
                else label
            )
            ax.text(
                n,
                z,
                display,
                ha="center",
                va="center",
                fontsize=6.4,
                color=label_color,
                fontweight="bold",
                linespacing=0.8,
                zorder=8,
            )

    ax.axvspan(125.5, 126.5, color="black", alpha=0.045, zorder=0)
    ax.axvline(126, color="black", lw=1.15, alpha=0.82, zorder=1)

    zs = sorted(status["Z"].unique())
    ns = sorted(status["N"].unique())
    ax.set_xlim(min(ns) - 0.75, max(ns) + 0.75)
    ax.set_ylim(min(zs) - 0.75, max(zs) + 0.95)
    ax.set_xticks(ns)
    ax.set_yticks(zs)
    ax.set_yticklabels([f"{z} ({ELEMENTS_Z76_82[z]})" for z in zs])
    ax.set_xlabel("Neutron number N")
    ax.set_ylabel("Proton number Z")
    ax.set_axisbelow(True)
    for side in ("left", "right", "top", "bottom"):
        ax.spines[side].set_visible(True)
    ax.tick_params(direction="in", which="both", top=True, right=True)
    ax.set_aspect("equal", adjustable="box")

    legend_handles = [
        Rectangle(
            (0, 0),
            1,
            1,
            facecolor=color_measured,
            edgecolor=color_measured_edge,
            lw=0.55,
            label="AME2020 measured",
        ),
        Rectangle(
            (0, 0),
            1,
            1,
            facecolor="white",
            edgecolor=color_extrap_edge,
            lw=0.95,
            label="AME2020 extrapolated",
        ),
        Rectangle(
            (0, 0),
            1,
            1,
            facecolor=color_new,
            edgecolor="black",
            lw=1.0,
            label="This work",
        ),
        Rectangle(
            (0, 0),
            1,
            1,
            facecolor=color_new_extrap,
            edgecolor="black",
            lw=1.0,
            label="This work extrapolated",
        ),
        Rectangle(
            (0, 0),
            1,
            1,
            facecolor="black",
            edgecolor="black",
            lw=1.0,
            label="Stable nuclides",
        ),
    ]
    ax.legend(
        handles=legend_handles,
        frameon=False,
        loc="lower left",
        bbox_to_anchor=(0.0, 1.01),
        ncol=2,
        handlelength=1.2,
        columnspacing=0.9,
        handletextpad=0.35,
        borderaxespad=0.0,
    )
    ax.text(
        0.0,
        1.30,
        "a",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=PANEL_LABEL_SIZE_PT,
        fontweight="bold",
    )
    fig.tight_layout()
    return fig


# --- Figure 1b ---------------------------------------------------------


def make_figure1_panel_b() -> Figure:
    set_style()
    df = mt.load_figure1_table8().sort_values("Z").reset_index(drop=True)
    df["delta_me_MeV"] = df["ME_exp_MeV"] - df["DZ_MeV"]

    fig, ax = plt.subplots(figsize=(89 / 25.4, 72 / 25.4))
    ax.axhline(0, color="0.25", lw=0.8, ls="--", zorder=0, label="DZ")

    baseline = df.copy()
    baseline["delta_me_MeV"] = baseline["ME_AME2020_MeV"] - baseline["DZ_MeV"]
    baseline["sigma_exp_MeV"] = baseline["sigma_AME2020_MeV"]
    extrapolated = (
        baseline["AME2020_extrapolated"].astype(str).str.lower().isin(["true", "1"])
    )
    _contiguous_segments(
        ax,
        baseline,
        "Z",
        "delta_me_MeV",
        step=1,
        color="0.55",
        ls=":",
        lw=1.0,
        alpha=0.95,
        zorder=1,
    )
    adopted = df[df["source"].isin(["AME2020", "This work"])]
    _contiguous_segments(
        ax, adopted, "Z", "delta_me_MeV", step=1, color="black", lw=1.25, zorder=2
    )

    _errorbar_group(
        ax,
        baseline[~extrapolated],
        "Z",
        "delta_me_MeV",
        "sigma_exp_MeV",
        marker="o",
        color=BLACK,
        ms=4.2,
        zorder=5,
        label="AME2020",
    )
    _errorbar_group(
        ax,
        baseline[extrapolated],
        "Z",
        "delta_me_MeV",
        "sigma_exp_MeV",
        marker="o",
        color="0.45",
        open_face=True,
        ms=4.3,
        zorder=4,
    )
    _errorbar_group(
        ax,
        df[df["source"] == "This work"],
        "Z",
        "delta_me_MeV",
        "sigma_exp_MeV",
        marker="*",
        color=RED,
        edge_color=BLACK,
        ms=7.4,
        zorder=8,
        label="This work",
    )

    for col, style in MODEL_STYLE.items():
        y = df[col] - df["DZ_MeV"]
        ax.plot(
            df["Z"],
            y,
            color=style["color"],
            marker=style["marker"],
            ls=style["ls"],
            mfc="none",
            mec=style["color"],
            mew=0.7,
            lw=0.85,
            ms=3.0 if col == "BSk21_MeV" else 3.8,
            zorder=4 if col == "BSk21_MeV" else 3,
            label=style["label"],
        )

    xticks = list(df["Z"])
    ax.set_xticks(xticks)
    ax.set_xticklabels([f"{z}\n{ELEMENTS_Z76_82[z]}" for z in xticks])
    ax.set_xlim(min(xticks) - 0.45, max(xticks) + 0.45)
    ax.set_xlabel("Proton number Z")
    ax.set_ylabel(r"$ME - ME_{\mathrm{DZ}}$ (MeV)")
    _grid(ax)
    _close_box(ax)
    _integer_x_ticks(ax)

    handles, labels = ax.get_legend_handles_labels()
    seen: dict[str, object] = {}
    for h, l in zip(handles, labels):
        seen.setdefault(l, h)
    order = ["DZ", "AME2020", "This work", "Shell model", "FRDM12", "BSk21", "WS4+RBF"]
    ax.legend(
        [seen[label] for label in order],
        order,
        frameon=False,
        loc="best",
        ncol=2,
        handlelength=1.7,
        columnspacing=0.75,
        handletextpad=0.35,
        fontsize=6.3,
    )
    ax.text(
        0.0,
        1.05,
        "b",
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=PANEL_LABEL_SIZE_PT,
        fontweight="bold",
    )
    fig.tight_layout()
    return fig


# --- Figure 3 ------------------------------------------------------------


def make_figure3() -> Figure:
    df_a = mt.load_figure3_delta2n_panel_a()
    df_bc = mt.load_figure3_delta1n_panels_bc()
    df12 = mt.load_figure3_table12()
    df13 = mt.load_figure3_table13()

    set_style()
    fig = plt.figure(figsize=(DOUBLE_COLUMN_WIDTH_IN, 3.7))
    outer = fig.add_gridspec(
        1,
        2,
        width_ratios=(1.0, 1.0),
        wspace=0.26,
        left=0.08,
        right=0.99,
        bottom=0.15,
        top=0.86,
    )

    ax_a = fig.add_subplot(outer[0, 0])
    plus = df_a[df_a["filter"] == "Delta2n_plus"]
    minus = df_a[df_a["filter"] == "Delta2n_minus"]
    _connect_comparison_series(ax_a, plus, "Z", step=1, color=BLACK, x_offset=-0.055)
    _connect_comparison_series(
        ax_a, minus, "Z", step=1, color="#0072B2", x_offset=0.055
    )
    _plot_star_series(
        ax_a, plus, "Z", "value_MeV", "unc_MeV", marker="o", x_offset=-0.055
    )
    _plot_star_series(
        ax_a,
        minus,
        "Z",
        "value_MeV",
        "unc_MeV",
        marker="s",
        x_offset=+0.055,
        base_color="#0072B2",
    )

    ax_a.plot(df12["Z"], df12["delta2n_N126_MeV"], "--", color=YUAN22_COLOR, lw=1.1)
    ax_a.plot(df12["Z"], df12["delta2n_N124_MeV"], ":", color=YUAN22_COLOR, lw=1.1)

    xticks = sorted(set(df_a["Z"]))
    ax_a.set_xticks(xticks)
    ax_a.set_xticklabels(
        [f"{z}\n{ELEMENTS_Z76_92.get(z, '')}" for z in xticks], fontsize=6.0
    )
    ax_a.set_xlabel("Proton number Z")
    ax_a.set_ylabel(r"$\Delta_{2n}$ (MeV)")
    _grid(ax_a)
    _close_box(ax_a)
    _integer_x_ticks(ax_a)
    filter_legend = ax_a.legend(
        handles=[
            Line2D(
                [0], [0], marker="o", color=BLACK, lw=1.1, label=r"$\Delta_{2n}(N=126)$"
            ),
            Line2D(
                [0],
                [0],
                marker="s",
                color="#0072B2",
                lw=1.1,
                label=r"$\Delta_{2n}(N=124)$",
            ),
        ],
        frameon=False,
        fontsize=6.3,
        loc="upper right",
        handlelength=1.6,
        handletextpad=0.35,
    )
    ax_a.add_artist(filter_legend)
    ax_a.text(
        -0.10, 1.05, "a", transform=ax_a.transAxes, ha="left", va="bottom",
        fontsize=PANEL_LABEL_SIZE_PT, fontweight="bold",
    )

    inner_bc = outer[0, 1].subgridspec(2, 1, hspace=0.15)
    n_values = sorted(df_bc["N"].unique())
    shared_x = None
    for row, (element, panel_letter, sm_df) in enumerate(
        [
            ("Pt", "b", df13[df13["element"] == "Pt"]),
            ("Au", "c", df13[df13["element"] == "Au"]),
        ]
    ):
        ax = fig.add_subplot(inner_bc[row, 0], sharex=shared_x)
        if row == 0:
            shared_x = ax
        color = ELEMENT_COLORS[element]
        d = df_bc[df_bc["Element"] == element].sort_values("N")
        _connect_comparison_series(ax, d, "N", step=2, color=color)
        _plot_star_series(
            ax,
            d,
            "N",
            "value_MeV",
            "unc_MeV",
            marker="o",
            ms=4.2,
            this_work_ms=7.0,
            base_color=color,
        )
        ax.plot(sm_df["N"], sm_df["delta1n_MeV"], "--", color=YUAN22_COLOR, lw=1.0)

        ax.set_xticks(n_values)
        ax.set_xticklabels([str(n) for n in n_values])
        ax.set_xlim(min(n_values) - 0.6, max(n_values) + 0.6)
        ax.set_ylabel(r"$\Delta_{1n}$ (MeV)")
        _grid(ax)
        _close_box(ax)
        _integer_x_ticks(ax)
        ax.text(
            0.03,
            0.93,
            element,
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=TEXT_SIZE_PT,
            color=color,
            fontweight="bold",
        )
        if row == 0:
            ax.text(
                -0.10,
                1.08,
                "b",
                transform=ax.transAxes,
                ha="left",
                va="bottom",
                fontsize=PANEL_LABEL_SIZE_PT,
                fontweight="bold",
            )
        if row == 1:
            ax.set_xlabel("Neutron number N")
        else:
            ax.tick_params(labelbottom=False)
    add_figure3_legend(fig)
    return fig


# --- Figure 4 --------------------------------------------------------------


def make_figure4() -> Figure:
    df = mt.load_figure4_delta_vpn()
    set_style()
    fig, ax = plt.subplots(figsize=(89 / 25.4, 72 / 25.4))

    added_this_work_label = False
    for element, color in ELEMENT_COLORS.items():
        d = df[df["Element"] == element].sort_values("N")
        if d.empty:
            continue
        z = int(d["Z"].iloc[0])
        marker = ELEMENT_MARKERS.get(z, "o")
        _contiguous_segments(
            ax, d, "N", "dVpn_keV", step=2, color=color, lw=1.05, alpha=0.95, zorder=5
        )

        direct = d[~d["uses_new_exp"]]
        _errorbar_group(
            ax,
            direct,
            "N",
            "dVpn_keV",
            "sigma_keV",
            marker=marker,
            color=color,
            ms=4.2,
            zorder=6,
            label=element,
        )

        this_work = d[d["uses_new_exp"]]
        if not this_work.empty:
            label = "This work" if not added_this_work_label else None
            ax.errorbar(
                this_work["N"],
                this_work["dVpn_keV"],
                yerr=this_work["sigma_keV"],
                fmt="*",
                ms=7.5,
                mfc=RED,
                mec="black",
                mew=0.55,
                color=RED,
                ecolor="black",
                elinewidth=0.75,
                capsize=1.9,
                capthick=0.75,
                zorder=9,
                label=label,
            )
            added_this_work_label = True

    n_values = sorted(df["N"].unique())
    ax.set_xticks([120, 122, 124, 126])
    ax.set_xlim(min(n_values) - 0.4, max(n_values) + 0.4)
    ax.set_xlabel("Neutron number N")
    ax.set_ylabel(r"$\delta V_{pn}$ (keV)")
    _grid(ax)
    _close_box(ax)
    ax.xaxis.set_minor_locator(mpl.ticker.NullLocator())

    handles, labels = ax.get_legend_handles_labels()
    seen: dict[str, object] = {}
    for h, l in zip(handles, labels):
        if l:
            seen.setdefault(l, h)
    ax.legend(
        seen.values(),
        seen.keys(),
        frameon=False,
        loc="upper left",
        handlelength=1.5,
        handletextpad=0.35,
        borderaxespad=0.3,
        fontsize=6.5,
    )
    fig.tight_layout()
    return fig
