"""Check ODS annotations, mass propagation, shared axes and extrapolation updates."""

import argparse
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", str(ROOT / "build/.mplconfig"))
sys.path.insert(0, str(ROOT / "src"))

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from n126_masses import mass_figures
from n126_masses.setting_inputs import ods_peaks
from n126_masses.spectra import load_setting


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--settings-root", type=Path)
    args = parser.parse_args()
    settings = json.loads((ROOT / "config/spectra.json").read_text())["settings"]
    counts = {}
    for setting in settings:
        data, peaks = load_setting(setting["name"])
        assert set(data) == {"frequency_hz", "power_arb", "segments_mhz"}
        assert (
            np.isfinite(data["frequency_hz"]).all()
            and np.isfinite(data["power_arb"]).all()
        )
        assert (np.diff(data["frequency_hz"]) > 0).all()
        if args.settings_root is not None:
            actual = ods_peaks(args.settings_root / setting["name"])
            assert [p["species_id"] for p in actual] == [p["species_id"] for p in peaks]
            np.testing.assert_allclose(
                [p["rf_frequency_hz"] for p in actual],
                [p["rf_frequency_hz"] for p in peaks],
                atol=1e-7,
                rtol=0,
            )
        counts[setting["name"]] = len(peaks)
    assert counts == {"205Au77": 7, "203Pt": 5, "204AuPt": 7, "206Au": 5}
    figure = mass_figures.make_figure3()
    limits = [ax.get_xlim() for ax in figure.axes[1:]]
    assert len(limits) == 2 and limits[0] == limits[1] and limits[0][1] >= 130
    plt.close(figure)
    values = pd.read_csv(ROOT / "build/data/observable_values.csv")
    primitives = pd.read_csv(ROOT / "build/data/mass_primitives.csv")
    with np.load(ROOT / "build/data/propagation.npz") as saved:
        matrix, cov = saved["observable_matrix"], saved["mass_covariance_keV2"]
        np.testing.assert_allclose(
            matrix @ primitives.ME_keV.to_numpy() + saved["deterministic_offsets_keV"],
            values.value_keV,
            atol=1e-8,
            rtol=0,
        )
        propagated = matrix @ cov @ matrix.T
        np.testing.assert_allclose(
            propagated, saved["observable_covariance_keV2"], atol=1e-8, rtol=0
        )
        np.testing.assert_allclose(
            np.sqrt(np.diag(propagated)), values.sigma_keV, atol=1e-8, rtol=0
        )

    # A revised 205Pt extrapolation must shift the Pt N=126 finite difference by the same amount.
    config = json.loads((ROOT / "config/figures.json").read_text())
    original_path = ROOT / config["extrapolations"]
    extrapolations = pd.read_csv(original_path)
    original_bytes = original_path.read_bytes()
    with tempfile.TemporaryDirectory(prefix="extrapolation-check-") as temporary:
        temporary = Path(temporary)
        revised = extrapolations.copy()
        revised.loc[revised.nuclide == "205Pt", "ME_keV"] += 1.0
        alternate = temporary / "revised.csv"
        revised.to_csv(alternate, index=False)
        output = temporary / "generated"
        subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts/build_mass_figures.py"),
                "--tables-only",
                "--extrapolations",
                str(alternate),
                "--out-dir",
                str(output),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        changed = pd.read_csv(output / "data/observable_values.csv").set_index(
            "observable_id"
        )
        original = values.set_index("observable_id")
        key = "Delta1n:78:126:updated"
        assert (
            abs(changed.loc[key, "value_keV"] - original.loc[key, "value_keV"] - 1)
            < 1e-8
        )
        measured = pd.read_csv(ROOT / "inputs/measured_masses.csv")
        # Reject a replacement table that would overwrite an experimentally measured mass.
        bad = revised.astype({"ME_keV": float, "sigma_keV": float}).copy()
        for key in ("Z", "N", "A", "nuclide", "ME_keV", "sigma_keV", "source"):
            bad.loc[0, key] = measured.iloc[0][key]
        bad_path = temporary / "invalid.csv"
        bad.to_csv(bad_path, index=False)
        rejected = subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts/build_mass_figures.py"),
                "--tables-only",
                "--extrapolations",
                str(bad_path),
                "--out-dir",
                str(temporary / "invalid"),
            ],
            check=False,
            capture_output=True,
            text=True,
        )
        assert (
            rejected.returncode != 0
            and "cannot replace a measured mass" in rejected.stderr
        )
    assert original_path.read_bytes() == original_bytes
    result = {
        "ods_label_counts": counts,
        "ods_annotations_verified": args.settings_root is not None,
        "mass_observables_verified": len(values),
        "Pt_Au_share_axis_through_N130": True,
        "alternative_extrapolation_update_verified": True,
        "measured_masses_protected_from_extrapolation_override": True,
        "original_extrapolation_file_preserved": True,
    }
    target = ROOT / "build/validation/figure_checks.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
