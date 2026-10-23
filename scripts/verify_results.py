"""Check finite differences independently of the plotting implementation."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

from replay_masses import ROOT, read_csv


def verify(data):
    folder = data / 'observables'
    primitives = read_csv(folder / 'mass_primitives.csv')
    adopted = read_csv(folder / 'adopted_mass_inputs.csv').set_index('nuclide')
    baseline = primitives[primitives.source_kind == 'AME2020'].set_index('nuclide')
    positions = {name: i for i, name in enumerate(primitives.input_id)}
    masses = primitives.ME_keV.to_numpy()
    with np.load(folder / 'propagation.npz', allow_pickle=False) as saved:
        covariance = saved['mass_covariance_keV2']
        matrix = saved['observable_matrix']
        np.testing.assert_allclose(matrix @ covariance @ matrix.T, saved['observable_covariance_keV2'], rtol=1e-12, atol=1e-8)
    np.testing.assert_allclose(np.diag(covariance), primitives.sigma_keV**2, rtol=1e-12, atol=1e-9)
    np.testing.assert_allclose(covariance, covariance.T, rtol=0, atol=1e-10)
    assert np.linalg.eigvalsh(covariance).min() > -1e-8

    def evaluate(terms, surface):
        weights = np.zeros(len(primitives))
        for name, coefficient in terms.items():
            weights[positions[surface.loc[name, 'input_id']]] += coefficient
        return np.array([weights @ masses, np.sqrt(weights @ covariance @ weights)])

    gap_count = 0
    for name in ('figure3_delta2n_panel_a.csv', 'figure3_delta1n_panels_bc.csv'):
        for row in read_csv(folder / 'reference' / name).itertuples():
            n = 124 if row.filter == 'Delta2n_minus' else int(row.N)
            step = 1 if row.filter == 'Delta1n' else 2
            a = int(row.Z) + n
            terms = {f'{a-step}{row.Element}': 1, f'{a}{row.Element}': -2, f'{a+step}{row.Element}': 1}
            actual = evaluate(terms, baseline if row.variant == 'AME2020' else adopted) / 1000
            np.testing.assert_allclose(actual, [row.value_MeV, row.unc_MeV], rtol=0, atol=1e-10)
            gap_count += 1
    elements = {76: 'Os', 77: 'Ir', 78: 'Pt', 79: 'Au', 80: 'Hg', 81: 'Tl', 82: 'Pb'}
    vpn = read_csv(folder / 'reference/figure4_delta_vpn.csv')
    for row in vpn.itertuples():
        z, n = int(row.Z), int(row.N)
        dz, scale = (2, .25) if row.dVpn_kind == 'ee' else (1, .5)
        terms = {f'{z+n}{elements[z]}': -scale, f'{z+n-2}{elements[z]}': scale,
                 f'{z-dz+n}{elements[z-dz]}': scale, f'{z-dz+n-2}{elements[z-dz]}': -scale}
        np.testing.assert_allclose(evaluate(terms, adopted), [row.dVpn_keV, row.sigma_keV], rtol=0, atol=1e-8)
        assert not row.uses_extrapolated_AME
    reported = read_csv(data / 'reported_masses.csv')
    for row in reported.itertuples():
        name = re.sub(r'\d+\+$', '', row.species_id)
        np.testing.assert_allclose(adopted.loc[name, ['ME_keV', 'sigma_keV']].astype(float),
                                   [row.ME_state_keV, row.ME_total_err_keV], rtol=0, atol=1e-10)
        total = row.ME_x_err_keV**2 + row.ME_curve_err_keV**2 + row.ME_electronic_err_keV**2 + row.ME_extra_sys_keV**2
        np.testing.assert_allclose(total, row.ME_total_err_keV**2, rtol=1e-12)
    values = read_csv(folder / 'observable_values.csv').set_index('observable_id')
    gold = values.loc['Delta1n:79:126:updated']
    np.testing.assert_allclose([gold.value_keV, gold.sigma_keV], [3048.32426, 29.99069], atol=1e-4, rtol=0)
    pb = baseline.loc['208Pb', 'sigma_keV']
    assert pb == 1.148
    summary = {'passed': True, 'mass_primitives': len(primitives), 'observables': len(values),
               'independent_shell_gap_checks': gap_count, 'independent_proton_neutron_checks': len(vpn),
               'ground_state_mass_budgets_checked': len(reported),
               'gold_Delta1n_keV': float(gold.value_keV), 'gold_Delta1n_sigma_keV': float(gold.sigma_keV)}
    print(json.dumps(summary, indent=2))
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=ROOT / 'data')
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    result = verify(args.data)
    if args.report:
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    main()
