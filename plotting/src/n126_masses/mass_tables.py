"""Load the regenerated figure data from data/reference/*.csv.

scripts/build_mass_figures.py calculates the experimental mass
combinations before these loaders assemble the figures. Row definitions
and supplied model curves are in inputs/reference_tables.
"""

from __future__ import annotations

import csv
from pathlib import Path

import pandas as pd

REFERENCE_DIR = Path(__file__).resolve().parents[2] / "build" / "data" / "reference"


def _read_csv(name: str) -> pd.DataFrame:
    with open(REFERENCE_DIR / name, newline="") as fh:
        lines = [line for line in fh if not line.lstrip().startswith("#")]
    return pd.DataFrame(csv.DictReader(lines))


def _numeric(df: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    df = df.copy()
    for c in cols:
        df[c] = pd.to_numeric(df[c])
    return df


def load_table1_table2() -> pd.DataFrame:
    return _numeric(
        _read_csv("table1_table2_masses.csv"),
        ["Z", "N", "A", "mass_excess_keV", "uncertainty_keV"],
    )


def load_figure1_table8() -> pd.DataFrame:
    cols = [
        "Z",
        "N",
        "ME_AME2020_MeV",
        "sigma_AME2020_MeV",
        "ME_exp_MeV",
        "sigma_exp_MeV",
        "FRDM12_MeV",
        "WS4_RBF_MeV",
        "DZ_MeV",
        "BSk21_MeV",
        "Yuan22_SM_MeV",
    ]
    return _numeric(_read_csv("figure1_table8_mass_excess.csv"), cols)


def load_figure1_chart_status() -> pd.DataFrame:
    df = _read_csv("figure1_nuclide_chart_status.csv")
    for c in ["Z", "N", "A"]:
        df[c] = pd.to_numeric(df[c])
    for c in [
        "has_AME2020",
        "is_AME2020_extrapolated",
        "is_new_this_work",
        "is_new_extrap_this_work",
        "is_auxiliary_this_work_unlabelled",
        "is_stable_anchor",
    ]:
        df[c] = df[c].map({"True": True, "False": False, True: True, False: False})
    return df


def load_figure3_delta2n_panel_a() -> pd.DataFrame:
    df = _numeric(
        _read_csv("figure3_delta2n_panel_a.csv"), ["Z", "N", "value_MeV", "unc_MeV"]
    )
    for c in ["uses_new_exp", "uses_ame2020_extrapolated", "uses_ame2026_extrapolated"]:
        df[c] = df[c].astype(float).astype(bool)
    return df


def load_figure3_delta1n_panels_bc() -> pd.DataFrame:
    df = _numeric(
        _read_csv("figure3_delta1n_panels_bc.csv"), ["Z", "N", "value_MeV", "unc_MeV"]
    )
    for c in ["uses_new_exp", "uses_ame2020_extrapolated", "uses_ame2026_extrapolated"]:
        df[c] = df[c].astype(float).astype(bool)
    return df


def load_figure3_table12() -> pd.DataFrame:
    return _numeric(
        _read_csv("figure3_table12_shellmodel_delta2n.csv"),
        ["Z", "N", "delta2n_N126_MeV", "delta2n_N124_MeV"],
    )


def load_figure3_table13() -> pd.DataFrame:
    return _numeric(
        _read_csv("figure3_table13_shellmodel_delta1n.csv"), ["Z", "N", "delta1n_MeV"]
    )


def load_figure4_delta_vpn() -> pd.DataFrame:
    df = _numeric(
        _read_csv("figure4_delta_vpn.csv"), ["Z", "N", "dVpn_keV", "sigma_keV"]
    )
    for c in ["uses_extrapolated_AME", "uses_new_exp"]:
        df[c] = df[c].astype(str).map({"True": True, "False": False})
    return df
