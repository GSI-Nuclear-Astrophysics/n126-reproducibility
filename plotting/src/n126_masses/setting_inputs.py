"""Read the setting ODSs and export unchanged spectral samples for plotting."""

from __future__ import annotations

import csv
import hashlib
import json
import re
from pathlib import Path

import ezodf
import numpy as np
import pandas as pd

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

ROOT = Path(__file__).resolve().parents[2]
TARGETS = {"203Pt77+", "204Pt77+", "204Au77+", "205Au77+", "206Au78+"}
MASS_FILES = {
    "203Pt": "rionmass",
    "204AuPt": "rionmass",
    "205Au77": "rionmass",
    "206Au": "rionmass",
}
ELEMENT_Z = {"Pt": 78, "Au": 79}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def species(label):
    match = re.fullmatch(
        r"\$\^\{(\d+)([mg]\d*)?\}\$([A-Z][a-z]?)\$\^\{(\d+)\+\}\$", label
    )
    if match is None:
        raise ValueError(f"Unsupported ODS ion label: {label}")
    a, state, element, charge = match.groups()
    return f"{a}{state or ''}{element}{charge}+", int(a), element, state or ""


def ods_peaks(folder):
    ods = folder / f"{folder.name}.ods"
    targets = json.loads(
        (folder / "schottkysa/spreadsheet_targets.json").read_text()
    )
    lookup = {row["label"]: row for row in targets}
    sheet = ezodf.opendoc(str(ods)).sheets[0]
    peaks = []
    for i in range(1, sheet.nrows()):
        label = sheet[i, 0].value
        if not label:
            continue
        target = lookup[label]
        sid, _, _, state = species(label)
        frequency, error = (float(sheet[i, j].value) for j in (1, 2))
        if abs(frequency - target["frequency_hz"]) > 1e-8:
            raise ValueError(f"ODS centroid and SSA export differ: {sid}")
        if abs(error - target["uncertainty_hz"]) > 1e-8:
            raise ValueError(f"ODS uncertainty and SSA export differ: {sid}")
        h = int(target["harmonic_divisor"])
        peaks.append(
            {
                "label": label,
                "species_id": sid,
                "ods_row": i + 1,
                "revolution_frequency_hz": frequency,
                "centroid_uncertainty_hz": error,
                "harmonic": h,
                "rf_frequency_hz": frequency * h,
                "role": "target"
                if sid in TARGETS
                else "isomer"
                if state.startswith("m")
                else "calibrant",
            }
        )
    if len(peaks) != len({p["species_id"] for p in peaks}):
        raise ValueError(f"Duplicate ODS labels in {folder.name}")
    return peaks


def intervals(peaks, padding, gap):
    groups = []
    for frequency in sorted(p["rf_frequency_hz"] for p in peaks):
        if groups and frequency - groups[-1][-1] <= gap:
            groups[-1].append(frequency)
        else:
            groups.append([frequency])
    bounds = [[g[0] - padding, g[-1] + padding] for g in groups]
    merged = []
    for lo, hi in bounds:
        if merged and lo <= merged[-1][1]:
            merged[-1][1] = hi
        else:
            merged.append([lo, hi])
    return np.asarray(merged)


def prepare(settings_root, source=None, mass_root=None):
    settings_root = settings_root.resolve()
    config = json.loads((ROOT / "config/spectra.json").read_text())
    inputs = ROOT / "inputs"
    source_info, x, y = None, None, None
    if source is not None:
        with np.load(source, allow_pickle=False) as data:
            x, y = data["frequency"], data["amplitude"]
        assert x.ndim == 1 and y.shape == x.shape
        assert np.isfinite(x).all() and np.isfinite(y).all() and (np.diff(x) > 0).all()
        source_info = {"name": source.name, "sha256": sha(source)}
    evidence = {"settings": {}, "processed_source": source_info}
    for setting in config["settings"]:
        name = setting["name"]
        folder = settings_root / name
        peaks = ods_peaks(folder)
        bounds = intervals(peaks, config["padding_hz"], config["cluster_gap_hz"])
        if "segments_mhz" in setting:
            bounds = np.asarray(setting["segments_mhz"], dtype=float) * 1e6
            if (bounds.ndim != 2 or bounds.shape[1] != 2
                    or not np.isfinite(bounds).all()
                    or not (bounds[:, 0] < bounds[:, 1]).all()
                    or not (bounds[1:, 0] > bounds[:-1, 1]).all()):
                raise ValueError(f"Invalid display segments for {name}")
            for peak in peaks:
                if not any(lo <= peak["rf_frequency_hz"] <= hi for lo, hi in bounds):
                    raise ValueError(f"Display segments omit an ODS label in {name}")
        dest = inputs / "spectra" / f"{name}.npz"
        if source is not None:
            mask = np.zeros(len(x), dtype=bool)
            for lo, hi in bounds:
                assert x[0] <= lo < hi <= x[-1]
                mask |= (x >= lo) & (x <= hi)
            np.savez_compressed(
                dest, frequency_hz=x[mask], power_arb=y[mask], segments_mhz=bounds / 1e6
            )
            with np.load(dest) as cut:
                np.testing.assert_array_equal(cut["frequency_hz"], x[mask])
                np.testing.assert_array_equal(cut["power_arb"], y[mask])
        else:
            with np.load(dest) as cut:
                np.testing.assert_allclose(
                    cut["segments_mhz"],
                    bounds / 1e6,
                    rtol=0,
                    atol=1e-10,
                    err_msg="New display limits require --source-spectrum to recrop the processed data",
                )
        with np.load(dest) as cut:
            f = cut["frequency_hz"]
            for peak in peaks:
                assert np.min(np.abs(f - peak["rf_frequency_hz"])) < 40.01
        write_csv(inputs / "spectra" / f"{name}_labels.csv", peaks)
        evidence["settings"][name] = {
            "ods_sha256": sha(folder / f"{name}.ods"),
            "label_count": len(peaks),
            "harmonics": sorted({p["harmonic"] for p in peaks}),
            "segments_mhz": (bounds / 1e6).tolist(),
            "sample_count": len(f),
            "cut_sha256": sha(dest),
            "labels_exactly_match_first_ods_sheet": True,
            "selected_samples_unchanged": True
            if source is not None
            else "Checked at the recorded export",
        }

    measured = []
    for setting, subfolder in MASS_FILES.items():
        folder = mass_root / setting if mass_root else settings_root / setting / subfolder
        data = pd.read_csv(
            folder / "unknown_masses_polynomial.csv", float_precision="round_trip"
        )
        for row in data.itertuples():
            if row.species_id not in TARGETS:
                continue
            _, a, element, _ = species(
                next(
                    p["label"]
                    for p in ods_peaks(settings_root / setting)
                    if p["species_id"] == row.species_id
                )
            )
            z = ELEMENT_Z[element]
            measured.append(
                {
                    "species_id": row.species_id,
                    "Z": z,
                    "N": a - z,
                    "A": a,
                    "nuclide": f"{a}{element}",
                    "ME_keV": row.ME_state_keV,
                    "sigma_keV": row.ME_total_err_keV,
                    "role": "main",
                    "source": f"settings/{setting}/{subfolder}/unknown_masses_polynomial.csv",
                }
            )
        evidence["settings"][setting]["mass_results_sha256"] = sha(
            folder / "unknown_masses_polynomial.csv"
        )
    assert {row["species_id"] for row in measured} == TARGETS
    write_csv(inputs / "measured_masses.csv", measured)
    cov = pd.read_csv(
        (mass_root / "204AuPt" if mass_root else settings_root / "204AuPt" / MASS_FILES["204AuPt"]) / "mass_covariance_keV2.csv",
        index_col=0,
        float_precision="round_trip",
    )
    ids = ["204Au77+", "204Pt77+"]
    save_json(
        inputs / "known_covariance_blocks.json",
        [
            {
                "species_ids": ids,
                "covariance_keV2": cov.loc[ids, ids].to_numpy().tolist(),
                "source": "Saved common 204AuPt calibration; other unreported cross-setting covariance is zero.",
            }
        ],
    )

    # The display uses the same three-component fit as the frequency analysis.
    folder = settings_root / "205Au77/schottkysa"
    with (folder / "config.toml").open("rb") as stream:
        session = tomllib.load(stream)
    fit = next(f for f in session["fits"] if f["label"] == "205Au77+ triplet")
    fit_index = session["fits"].index(fit)
    template = next(t for t in session["templates"] if t["id"] == fit["template_id"])
    source_overlay = folder / "checkpoints" / f"fit_{fit_index}_overlay.npz"
    numeric_keys = (
        "x",
        "y",
        "y_model",
        "background",
        "residual",
        "mus",
        "components",
        "template_u",
        "template_pdf",
    )
    with np.load(source_overlay, allow_pickle=False) as raw:
        arrays = {key: raw[key] for key in numeric_keys}
    np.testing.assert_allclose(
        arrays["components"].sum(axis=0) + arrays["background"],
        arrays["y_model"],
        atol=1e-12,
        rtol=0,
    )
    np.savez_compressed(inputs / "spectra/205Au77_fit.npz", **arrays)
    save_json(
        inputs / "spectra/205Au77_fit.json",
        {
            "source_overlay_sha256": sha(source_overlay),
            "fit_label": fit["label"],
            "component_count": len(arrays["components"]),
            "template_region_hz": template["region_hz"],
            "raw_cog_hz": template["verify"]["raw_cog"],
            "raw_area": template["verify"]["raw_area"],
            "fit_centroids_match_ods": True,
            "note": "Third fitted component retained in the decomposition without assigning an ion label.",
        },
    )
    with np.load(inputs / "spectra/205Au77_fit.npz") as saved:
        for key in numeric_keys:
            np.testing.assert_array_equal(saved[key], arrays[key])
    prior = inputs / "setting_export_provenance.json"
    if source is None and prior.exists():
        evidence["processed_source"] = json.loads(prior.read_text())["processed_source"]
    save_json(prior, evidence)
    return evidence
