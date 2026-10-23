"""Recalculate the Nature mass figures from frozen author and AME inputs."""

from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from importlib.metadata import version
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "build"
EXTRAPOLATIONS = (
    ROOT / json.loads((ROOT / "config/figures.json").read_text())["extrapolations"]
)
sys.path.insert(0, str(ROOT / "src"))


def read_csv(path):
    with path.open() as stream:
        return list(
            csv.DictReader(line for line in stream if not line.lstrip().startswith("#"))
        )


def save_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def truth(value):
    return str(value).lower() in {"true", "1", "1.0"}


def tex_table(path, heading, rows):
    with path.open("w") as stream:
        stream.write(" & ".join(heading) + r" \\" + "\n\\midrule\n")
        for fields in rows:
            stream.write(" & ".join(map(str, fields)) + r" \\" + "\n")


def isotope(row):
    a = int(row["A"]) if "A" in row else int(row["Z"]) + int(row["N"])
    element = "".join(c for c in row["nuclide"] if c.isalpha())
    return rf"$^{{{a}}}\mathrm{{{element}}}$"


def primitive_inputs():
    baseline_rows = read_csv(ROOT / "inputs/ame2020_selected_records.csv")
    measured = read_csv(ROOT / "inputs/measured_masses.csv") + read_csv(
        ROOT / "inputs/auxiliary_masses.csv"
    )
    extrapolated = read_csv(EXTRAPOLATIONS)
    expected = {
        "Z",
        "N",
        "A",
        "nuclide",
        "ME_keV",
        "sigma_keV",
        "extrapolated",
        "source",
    }
    if not extrapolated or not expected.issubset(extrapolated[0]):
        raise ValueError(
            "Extrapolation CSV requires columns: " + ", ".join(sorted(expected))
        )
    keys = [(int(r["Z"]), int(r["N"])) for r in extrapolated]
    if len(keys) != len(set(keys)):
        raise ValueError("Duplicate nuclides in extrapolation CSV")
    if set(keys) & {(int(r["Z"]), int(r["N"])) for r in measured}:
        raise ValueError("Extrapolations cannot replace a measured mass")
    for record in extrapolated:
        if int(record["A"]) != int(record["Z"]) + int(record["N"]):
            raise ValueError("Inconsistent A, Z and N in extrapolation CSV")
        if (
            not np.isfinite(float(record["ME_keV"]))
            or not np.isfinite(float(record["sigma_keV"]))
            or float(record["sigma_keV"]) <= 0
        ):
            raise ValueError(
                "Extrapolated masses require finite values and positive uncertainties"
            )
    primitives = []
    baseline, updated, ids = {}, {}, {}
    for kind, records in [
        ("AME2020", baseline_rows),
        ("measured", measured),
        ("updated_extrapolation", extrapolated),
    ]:
        for record in records:
            z, n = int(record["Z"]), int(record["N"])
            i = len(primitives)
            primitives.append(
                {
                    "input_id": kind + ":" + record["nuclide"],
                    "nuclide": record["nuclide"],
                    "Z": z,
                    "N": n,
                    "A": z + n,
                    "ME_keV": record["ME_keV"],
                    "sigma_keV": record["sigma_keV"],
                    "source_kind": kind,
                    "extrapolated": truth(record.get("extrapolated", False)),
                    "source": record["source"],
                }
            )
            if kind == "AME2020":
                baseline[z, n] = i
                updated[z, n] = i
            else:
                updated[z, n] = i
            if kind == "measured":
                ids[record["species_id"]] = i
    masses = np.array([float(r["ME_keV"]) for r in primitives])
    errors = np.array([float(r["sigma_keV"]) for r in primitives])
    covariance = np.diag(errors**2)
    for block in json.loads((ROOT / "inputs/known_covariance_blocks.json").read_text()):
        indices = [ids[sid] for sid in block["species_ids"]]
        covariance[np.ix_(indices, indices)] = block["covariance_keV2"]
    np.testing.assert_allclose(np.diag(covariance), errors**2, rtol=0, atol=1e-9)
    np.testing.assert_allclose(covariance, covariance.T, rtol=0, atol=1e-9)
    assert np.linalg.eigvalsh(covariance).min() > 0
    save_csv(OUTPUT / "data/mass_primitives.csv", primitives)
    adopted = []
    for key, i in sorted(updated.items()):
        record = dict(primitives[i])
        old = primitives[baseline[key]]
        record.update(
            AME2020_ME_keV=old["ME_keV"],
            AME2020_sigma_keV=old["sigma_keV"],
            AME2020_extrapolated=old["extrapolated"],
        )
        adopted.append(record)
    save_csv(OUTPUT / "data/adopted_mass_inputs.csv", adopted)
    return primitives, masses, covariance, baseline, updated, measured, extrapolated


def coefficients(quantity, z, n):
    if quantity == "Delta2n":
        return {(z, n - 2): 1, (z, n): -2, (z, n + 2): 1}
    if quantity == "Delta1n":
        return {(z, n - 1): 1, (z, n): -2, (z, n + 1): 1}
    if quantity == "deltaVpn":
        proton_step = 2 if z % 2 == 0 else 1
        factor = 1 / (2 * proton_step)
        return {
            (z, n): -factor,
            (z, n - 2): factor,
            (z - proton_step, n): factor,
            (z - proton_step, n - 2): -factor,
        }
    if quantity == "ME_DZ_residual":
        return {(z, n): 1}
    raise ValueError(quantity)


def build_data():
    for name in ["data/reference", "figures", "tables"]:
        (OUTPUT / name).mkdir(parents=True, exist_ok=True)
    primitives, masses, covariance, baseline, updated, measured, extrapolated = (
        primitive_inputs()
    )
    archive = ROOT / "inputs/reference_tables"
    output = OUTPUT / "data/reference"
    vectors, offsets, results, changes = [], [], [], []
    environment = dict(
        python=sys.version,
        **{name: version(name) for name in ["numpy", "scipy", "pandas", "matplotlib"]},
    )
    (OUTPUT / "data/reproduction_environment.json").write_text(
        json.dumps(environment, indent=2) + "\n"
    )

    def evaluate(quantity, z, n, scheme="updated", offset=0):
        lookup = baseline if scheme == "AME2020" else updated
        sparse = coefficients(quantity, z, n)
        vector = np.zeros(len(primitives))
        decimal_value = Decimal(str(offset))
        for key, weight in sparse.items():
            i = lookup[key]
            vector[i] += weight
            decimal_value += Decimal(str(weight)) * Decimal(
                str(primitives[i]["ME_keV"])
            )
        value = float(decimal_value)
        np.testing.assert_allclose(value, vector @ masses + offset, rtol=0, atol=1e-8)
        sigma = float(np.sqrt(vector @ covariance @ vector))
        used = [primitives[i] for i in np.flatnonzero(vector)]
        flags = {
            "uses_new_exp": int(any(r["source_kind"] == "measured" for r in used)),
            "uses_ame2020_extrapolated": int(
                any(r["source_kind"] == "AME2020" and r["extrapolated"] for r in used)
            ),
            "uses_ame2026_extrapolated": int(
                any(r["source_kind"] == "updated_extrapolation" for r in used)
            ),
            "uses_updated_extrapolated": int(
                any(r["source_kind"] == "updated_extrapolation" for r in used)
            ),
        }
        variant = "AME2020" if scheme == "AME2020" else "updated"
        results.append(
            {
                "observable_id": f"{quantity}:{z}:{n}:{variant}",
                "quantity": quantity,
                "Z": z,
                "N": n,
                "variant": variant,
                "value_keV": value,
                "sigma_keV": sigma,
                "input_ids": ";".join(r["input_id"] for r in used),
            }
        )
        vectors.append(vector)
        offsets.append(offset)
        return value, sigma, flags

    # Model curves remain the repository's frozen theoretical inputs.
    for name in [
        "figure3_table12_shellmodel_delta2n.csv",
        "figure3_table13_shellmodel_delta1n.csv",
        "figure1_nuclide_chart_status.csv",
    ]:
        shutil.copy2(archive / name, output / name)

    residual_rows = []
    displayed_residuals = []
    for old in read_csv(archive / "figure1_table8_mass_excess.csv"):
        row = dict(old)
        z, n = int(row["Z"]), int(row["N"])
        current = primitives[updated[z, n]]
        ame = primitives[baseline[z, n]]
        scheme = "updated"
        if current["source_kind"] == "updated_extrapolation":
            current = ame
            scheme = "AME2020"
        value, sigma, _ = evaluate(
            "ME_DZ_residual", z, n, scheme, offset=-1000 * float(row["DZ_MeV"])
        )
        row.update(
            ME_AME2020_MeV=float(ame["ME_keV"]) / 1000,
            sigma_AME2020_MeV=float(ame["sigma_keV"]) / 1000,
            ME_exp_MeV=float(current["ME_keV"]) / 1000,
            sigma_exp_MeV=sigma / 1000,
            delta_ME_DZ_MeV=value / 1000,
            AME2020_extrapolated=ame["extrapolated"],
        )
        row["source"] = (
            "This work"
            if current["source_kind"] == "measured"
            else "Updated extrapolation"
            if current["source_kind"] == "updated_extrapolation"
            else "AME2020#"
            if current["extrapolated"]
            else "AME2020"
        )
        changes.append(
            {
                "figure": "1b",
                "nuclide": row["nuclide"],
                "quantity": "ME",
                "variant": "updated",
                "N": n,
                "archived_value_keV": float(old["ME_exp_MeV"]) * 1000,
                "updated_value_keV": float(current["ME_keV"]),
                "change_keV": float(current["ME_keV"])
                - float(old["ME_exp_MeV"]) * 1000,
                "archived_sigma_keV": float(old["sigma_exp_MeV"]) * 1000,
                "updated_sigma_keV": sigma,
            }
        )
        residual_rows.append(row)
        displayed_residuals.append(
            {
                "nuclide": row["nuclide"],
                "Z": z,
                "N": n,
                "source": row["source"],
                "ME_MeV": row["ME_exp_MeV"],
                "sigma_MeV": row["sigma_exp_MeV"],
                "residual_MeV": value / 1000,
            }
        )
        if row["source"] == "This work":
            old_value, old_sigma, _ = evaluate(
                "ME_DZ_residual", z, n, "AME2020", offset=-1000 * float(row["DZ_MeV"])
            )
            displayed_residuals.append(
                {
                    "nuclide": row["nuclide"],
                    "Z": z,
                    "N": n,
                    "source": "AME2020#" if ame["extrapolated"] else "AME2020",
                    "ME_MeV": float(ame["ME_keV"]) / 1000,
                    "sigma_MeV": old_sigma / 1000,
                    "residual_MeV": old_value / 1000,
                }
            )
    save_csv(output / "figure1_table8_mass_excess.csv", residual_rows)

    def update_neutron_table(name, two_neutron):
        records = []
        for old in read_csv(archive / name):
            row = dict(old)
            z = int(row["Z"])
            n = (
                (124 if row["filter"] == "Delta2n_minus" else 126)
                if two_neutron
                else int(row["N"])
            )
            scheme = "AME2020" if row["variant"] == "AME2020" else "updated"
            quantity = "Delta2n" if two_neutron else "Delta1n"
            value, sigma, flags = evaluate(quantity, z, n, scheme)
            row.update(
                value_MeV=value / 1000, unc_MeV=sigma / 1000, evaluated_N=n, **flags
            )
            if scheme != "AME2020":
                row["variant"] = (
                    "updated + AME2020"
                    if not flags["uses_updated_extrapolated"]
                    else "updated + extrapolations"
                )
                row["star_style"] = (
                    "open_star_uses_extrapolated_companion"
                    if flags["uses_updated_extrapolated"]
                    or flags["uses_ame2020_extrapolated"]
                    else "closed_star_only_experimental"
                )
                row["plot_source"] = (
                    "This work" if flags["uses_new_exp"] else "Updated extrapolation"
                )
            records.append(row)
            changes.append(
                {
                    "figure": "3a" if two_neutron else "3b" if z == 78 else "3c",
                    "nuclide": row["nuclide"],
                    "quantity": quantity,
                    "variant": scheme,
                    "N": n,
                    "archived_value_keV": float(old["value_MeV"]) * 1000,
                    "updated_value_keV": value,
                    "change_keV": value - float(old["value_MeV"]) * 1000,
                    "archived_sigma_keV": float(old["unc_MeV"]) * 1000,
                    "updated_sigma_keV": sigma,
                }
            )
        save_csv(output / name, records)
        return records

    two_neutron = update_neutron_table("figure3_delta2n_panel_a.csv", True)
    one_neutron = update_neutron_table("figure3_delta1n_panels_bc.csv", False)
    interaction_rows = []
    for old in read_csv(archive / "figure4_delta_vpn.csv"):
        row = dict(old)
        z, n = int(row["Z"]), int(row["N"])
        assert row["dVpn_kind"] == ("ee" if z % 2 == 0 else "oe")
        value, sigma, flags = evaluate("deltaVpn", z, n)
        row.update(
            dVpn_keV=value,
            sigma_keV=sigma,
            uses_new_exp=bool(flags["uses_new_exp"]),
            uses_extrapolated_AME=bool(
                flags["uses_ame2020_extrapolated"] or flags["uses_updated_extrapolated"]
            ),
        )
        interaction_rows.append(row)
        changes.append(
            {
                "figure": "4",
                "nuclide": row["nuclide"],
                "quantity": "deltaVpn",
                "variant": "updated",
                "N": n,
                "archived_value_keV": float(old["dVpn_keV"]),
                "updated_value_keV": value,
                "change_keV": value - float(old["dVpn_keV"]),
                "archived_sigma_keV": float(old["sigma_keV"]),
                "updated_sigma_keV": sigma,
            }
        )
    save_csv(output / "figure4_delta_vpn.csv", interaction_rows)

    # Keep the auxiliary input identifiable in the exported mass table.
    input_rows = []
    measurement_comparisons = []
    for record in measured + extrapolated:
        z, n = int(record["Z"]), int(record["N"])
        is_measured = "species_id" in record
        input_rows.append(
            {
                "nuclide": record["nuclide"],
                "Z": z,
                "N": n,
                "A": z + n,
                "mass_excess_keV": record["ME_keV"],
                "uncertainty_keV": record["sigma_keV"],
                "source_table": "Auxiliary"
                if record.get("role") == "auxiliary"
                else "Table1"
                if is_measured
                else "Table2",
                "status": "measured_this_work" if is_measured else "extrapolated",
            }
        )
        if is_measured:
            previous = primitives[baseline[z, n]]
            measurement_comparisons.append(
                dict(
                    **record,
                    AME2020_ME_keV=previous["ME_keV"],
                    AME2020_sigma_keV=previous["sigma_keV"],
                    delta_ME_keV=float(record["ME_keV"]) - float(previous["ME_keV"]),
                )
            )
    save_csv(output / "table1_table2_masses.csv", input_rows)
    save_csv(OUTPUT / "tables/updated_measured_masses.csv", measurement_comparisons)
    save_csv(OUTPUT / "tables/updated_extrapolations.csv", extrapolated)
    save_csv(OUTPUT / "tables/figure1b_mass_residuals.csv", residual_rows)
    save_csv(OUTPUT / "tables/figure1b_displayed_points.csv", displayed_residuals)
    save_csv(OUTPUT / "tables/figure3a_delta2n.csv", two_neutron)
    save_csv(
        OUTPUT / "tables/figure3b_delta1n_Pt.csv",
        [r for r in one_neutron if r["Element"] == "Pt"],
    )
    save_csv(
        OUTPUT / "tables/figure3c_delta1n_Au.csv",
        [r for r in one_neutron if r["Element"] == "Au"],
    )
    save_csv(OUTPUT / "tables/figure4_deltaVpn.csv", interaction_rows)
    save_csv(OUTPUT / "tables/changes_from_archived_figures.csv", changes)

    matrix = np.array(vectors)
    observable_covariance = matrix @ covariance @ matrix.T
    np.testing.assert_allclose(
        observable_covariance, observable_covariance.T, rtol=0, atol=1e-8
    )
    assert np.linalg.eigvalsh(observable_covariance).min() > -1e-7
    assert len({r["observable_id"] for r in results}) == len(results)
    np.savez(
        OUTPUT / "data/propagation.npz",
        mass_covariance_keV2=covariance,
        observable_matrix=matrix,
        deterministic_offsets_keV=np.array(offsets),
        observable_covariance_keV2=observable_covariance,
    )
    save_csv(OUTPUT / "data/observable_values.csv", results)
    save_csv(
        OUTPUT / "data/observable_coefficients.csv",
        [
            dict(
                observable_id=r["observable_id"],
                **{p["input_id"]: matrix[i, j] for j, p in enumerate(primitives)},
            )
            for i, r in enumerate(results)
        ],
    )

    tex_table(
        OUTPUT / "tables/updated_measured_masses.tex",
        [
            r"Nuclide",
            r"$N$",
            r"ME (keV)",
            r"$\sigma$ (keV)",
            r"$\Delta\mathrm{ME}_{\rm AME2020}$ (keV)",
        ],
        [
            [
                isotope(r),
                r["N"],
                f"{float(r['ME_keV']):.3f}",
                f"{float(r['sigma_keV']):.3f}",
                f"{r['delta_ME_keV']:+.3f}",
            ]
            for r in measurement_comparisons
        ],
    )
    tex_table(
        OUTPUT / "tables/updated_extrapolations.tex",
        ["Nuclide", r"$N$", "ME (keV)", r"$\sigma$ (keV)"],
        [
            [isotope(r) + r"$^{\#}$", r["N"], r["ME_keV"], r["sigma_keV"]]
            for r in extrapolated
        ],
    )
    for filename, records in [
        ("figure3a_delta2n", two_neutron),
        ("figure3b_delta1n_Pt", [r for r in one_neutron if r["Element"] == "Pt"]),
        ("figure3c_delta1n_Au", [r for r in one_neutron if r["Element"] == "Au"]),
    ]:
        tex_table(
            OUTPUT / "tables" / f"{filename}.tex",
            ["Element", r"$N$", "Inputs", "Value (MeV)", r"$\sigma$ (MeV)"],
            [
                [
                    r["Element"],
                    r["evaluated_N"],
                    "AME2020" if r["variant"] == "AME2020" else "Updated",
                    f"{r['value_MeV']:.6f}",
                    f"{r['unc_MeV']:.6f}",
                ]
                for r in records
            ],
        )
    tex_table(
        OUTPUT / "tables/figure4_deltaVpn.tex",
        ["Element", r"$N$", "Parity", r"$\delta V_{pn}$ (keV)", r"$\sigma$ (keV)"],
        [
            [
                r["Element"],
                r["N"],
                r["dVpn_kind"],
                f"{r['dVpn_keV']:.3f}",
                f"{r['sigma_keV']:.3f}",
            ]
            for r in interaction_rows
        ],
    )
    tex_table(
        OUTPUT / "tables/figure1b_mass_residuals.tex",
        [
            "Nuclide",
            "Inputs",
            r"ME (MeV)",
            r"$\sigma$ (MeV)",
            r"ME$-$ME$_{\rm DZ}$ (MeV)",
        ],
        [
            [
                isotope(r),
                r["source"].replace("#", r"\#"),
                f"{r['ME_MeV']:.6f}",
                f"{r['sigma_MeV']:.6f}",
                f"{r['residual_MeV']:+.6f}",
            ]
            for r in sorted(displayed_residuals, key=lambda r: (r["Z"], r["source"]))
        ],
    )

    claims = [
        r
        for r in results
        if r["variant"] == "updated"
        and (
            (
                r["quantity"] == "Delta2n"
                and r["N"] in [124, 126]
                and r["Z"] in [77, 78, 79]
            )
            or (r["quantity"] == "Delta1n" and r["N"] == 126)
            or (r["quantity"] == "deltaVpn" and r["N"] == 126 and r["Z"] in [79, 80])
        )
    ]
    symbols = {
        "Delta2n": r"$\Delta_{2n}$",
        "Delta1n": r"$\Delta_{1n}$",
        "deltaVpn": r"$\delta V_{pn}$",
    }
    tex_table(
        OUTPUT / "tables/key_results.tex",
        ["Observable", r"$Z$", r"$N$", "Value (MeV)", r"$\sigma$ (MeV)"],
        [
            [
                symbols[r["quantity"]],
                r["Z"],
                r["N"],
                f"{r['value_keV'] / 1000:.6f}",
                f"{r['sigma_keV'] / 1000:.6f}",
            ]
            for r in claims
        ],
    )
    summary = {
        "mass_primitives": len(primitives),
        "adopted_masses": len(updated),
        "confirmed_measurements": len(measured),
        "updated_extrapolations": len(extrapolated),
        "derived_observables": len(results),
        "key_results": claims,
        "uncertainty_convention": "Supplied standard uncertainties and recorded within-fit covariance; unreported covariances set to zero.",
        "legacy_column": "uses_ame2026_extrapolated is retained for the upstream plotting API; it denotes the dated extrapolation CSV selected for this run.",
        "electronic_correction": "Inputs are atomic masses; no additional electron correction enters these filters.",
    }
    (OUTPUT / "data/results_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    print(
        f"Recalculated {len(results)} figure observables from {len(primitives)} frozen mass primitives."
    )
    return summary


def render_figure(name):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from n126_masses import mass_figures
    from n126_masses.plotting import PANEL_LABEL_SIZE_PT, verify_typography

    if name == "figure1_panel_a":
        figure = mass_figures.make_figure1_panel_a()
    elif name == "figure1_panel_b":
        figure = mass_figures.make_figure1_panel_b()
    elif name == "figure4_delta_vpn":
        figure = mass_figures.make_figure4()
    else:
        figure = mass_figures.make_figure3()
        if name != "figure3_shell_gaps":
            selection = {
                "figure3_panel_a": 0,
                "figure3_panel_b": 1,
                "figure3_panel_c": 2,
            }[name]
            axis = figure.axes[selection]
            for other in list(figure.axes):
                if other is not axis:
                    figure.delaxes(other)
            for legend in list(figure.legends):
                legend.remove()
            if axis.get_legend() is not None:
                axis.get_legend().remove()
            figure.set_size_inches(
                (125 if selection == 0 else 89) / 25.4,
                (90 if selection == 0 else 72) / 25.4,
            )
            axis.set_position(
                [
                    0.13 if selection == 0 else 0.16,
                    0.17,
                    0.83 if selection == 0 else 0.79,
                    0.67,
                ]
            )
            if selection != 0:
                axis.set_xlabel("Neutron number N")
                axis.tick_params(labelbottom=True)
            if selection == 2:
                axis.text(
                    -0.10,
                    1.05,
                    "b",
                    transform=axis.transAxes,
                    ha="left",
                    va="bottom",
                    fontsize=PANEL_LABEL_SIZE_PT,
                    fontweight="bold",
                )
            mass_figures.add_figure3_legend(
                figure, standalone=True, include_extrapolated=selection == 1
            )
    verify_typography(figure, OUTPUT / "figures" / name)
    for suffix in ["pdf", "svg", "png"]:
        figure.savefig(
            OUTPUT / "figures" / f"{name}.{suffix}", bbox_inches="tight", dpi=600
        )
    plt.close(figure)
    return name


def main():
    global EXTRAPOLATIONS, OUTPUT
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--workers",
        type=int,
        default=3,
        help="Number of independent plotting processes (default: 3).",
    )
    parser.add_argument("--tables-only", action="store_true")
    parser.add_argument(
        "--out-dir", type=Path, help="Alternative generated-output directory."
    )
    parser.add_argument(
        "--extrapolations",
        type=Path,
        help="Alternative extrapolation CSV; the saved default remains unchanged.",
    )
    args = parser.parse_args()
    if args.out_dir is not None:
        OUTPUT = args.out_dir.resolve()
    if args.extrapolations is not None:
        EXTRAPOLATIONS = args.extrapolations.resolve()
    if args.workers < 1:
        parser.error("--workers must be positive")
    build_data()
    if args.tables_only:
        return
    names = [
        "figure1_panel_a",
        "figure1_panel_b",
        "figure3_shell_gaps",
        "figure3_panel_a",
        "figure3_panel_b",
        "figure3_panel_c",
        "figure4_delta_vpn",
    ]
    with ProcessPoolExecutor(max_workers=min(args.workers, len(names))) as pool:
        for name in pool.map(render_figure, names):
            print(f"Wrote {name}: PDF, SVG and 600-dpi PNG.")


if __name__ == "__main__":
    main()
