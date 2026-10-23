"""Replay the five local calibrations, including both stages of the 206Au setting."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil

import ezodf
import numpy as np
import pandas as pd
from rionmass.api import export_result_tables
from rionmass.session import replay_run_configuration

ROOT = Path(__file__).resolve().parents[1]
CALIBRATIONS = {
    '203Pt': ('203Pt', 'rionmass'),
    '204AuPt': ('204AuPt', 'rionmass'),
    '205Au77': ('205Au77', 'rionmass'),
    '201Pt_direct': ('206Au', 'rionmass_stage1'),
    '206Au': ('206Au', 'rionmass'),
}


def read_csv(path):
    return pd.read_csv(path, float_precision='round_trip')


def compare_tables(expected, actual):
    checks = 0
    for path in sorted(expected.glob('*.csv')):
        left, right = read_csv(path), read_csv(actual / path.name)
        if list(left.columns) != list(right.columns) or left.shape != right.shape:
            raise ValueError(f'Table structure changed: {path.name}')
        for column in left:
            if pd.api.types.is_numeric_dtype(left[column]):
                tolerance = 1e-12 if path.name in ('polynomial_parameters.csv', 'polynomial_covariance.csv') else 2e-6
                np.testing.assert_allclose(right[column], left[column], rtol=1e-7,
                                           atol=tolerance, equal_nan=True,
                                           err_msg=f'{path.name}: {column}')
            else:
                assert left[column].fillna('').equals(right[column].fillna('')), (path.name, column)
            checks += len(left)
    return checks


def frequency_config(source, output, frequency_file):
    """Use regenerated observables without changing the archived spreadsheet."""
    payload = json.loads((source / 'config.json').read_text())
    original = (source / payload['ods']['filename']).resolve()
    ods = output / original.name
    shutil.copyfile(original, ods)
    document = ezodf.opendoc(str(ods))
    sheet = document.sheets[payload['ods']['sheet_index']]
    observed = read_csv(frequency_file).set_index('Label')
    labels = set()
    for row in range(1, sheet.nrows()):
        label = sheet[row, 0].value
        if not label:
            continue
        labels.add(label)
        for column, field in [(1, 'CoG_over_h (Hz)'), (2, 'CoG_Err (Hz)')]:
            sheet[row, column].set_value(float(observed.loc[label, field]))
    assert labels == set(observed.index)
    document.save()
    payload['ods']['filename'] = ods.name
    payload['inputs']['ods'] = {'path': ods.name, 'sha256': hashlib.sha256(ods.read_bytes()).hexdigest()}
    config = output / 'config.json'
    config.write_text(json.dumps(payload, indent=2) + '\n')
    return config


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--frequency-root', type=Path,
                        help='Directory containing SETTING/frequency_observables.csv from spectral replay.')
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    reports = {}
    for name, (setting, directory) in CALIBRATIONS.items():
        source = ROOT / 'settings' / setting / directory
        target = output / name
        target.mkdir()
        config = source / 'config.json'
        if args.frequency_root:
            config = frequency_config(source, target, args.frequency_root / setting / 'frequency_observables.csv')
        report = replay_run_configuration(config)
        if report.warnings or report.mismatches:
            raise ValueError(f'{name}: {report.warnings + report.mismatches}')
        export_result_tables(report.result, str(target))
        checks = compare_tables(source, target)
        covariance = read_csv(target / 'mass_covariance_keV2.csv').iloc[:, 1:].to_numpy()
        np.testing.assert_allclose(covariance, covariance.T, atol=1e-9, rtol=0)
        assert np.linalg.eigvalsh(covariance).min() > -1e-8
        unknowns = read_csv(target / 'unknown_masses_polynomial.csv')
        budget = unknowns[['ME_x_err_keV', 'ME_curve_err_keV', 'ME_electronic_err_keV', 'ME_extra_sys_keV']]
        np.testing.assert_allclose(np.square(budget).sum(axis=1),
                                   np.square(unknowns.ME_total_err_keV), rtol=1e-12, atol=1e-8)
        anchors = report.payload['calibration']['loo_anchor_species']
        expected = {'204AuPt': ['204Hg77+'], '205Au77': ['205Hg77+']}.get(name, [])
        assert anchors == expected, (name, anchors)
        reports[name] = {'passed': True, 'table_values_checked': checks,
                         'extra_scatter_keV': report.result.extra_sys_keV,
                         'retained_anchors': anchors,
                         'measured_states': unknowns.species_id.tolist()}
        print(f'{name}: numerical checkpoints and {checks} exported table values agree.', flush=True)
    stage1 = read_csv(output / '201Pt_direct/unknown_masses_polynomial.csv').set_index('species_id')
    stage2 = read_csv(output / '206Au/unknown_masses_polynomial.csv').set_index('species_id')
    assert abs(stage1.loc['206Au78+', 'ME_state_keV'] - stage2.loc['206Au78+', 'ME_state_keV']) < 1e-4
    # Reinsertion changes the propagated uncertainty slightly, below the reported precision.
    assert abs(stage1.loc['206Au78+', 'ME_total_err_keV'] - stage2.loc['206Au78+', 'ME_total_err_keV']) < .002
    summary = {'passed': True, 'frequencies_regenerated': args.frequency_root is not None,
               'calibrations': reports, '206Au_stages_agree': True}
    (output / 'verification.json').write_text(json.dumps(summary, indent=2) + '\n')


if __name__ == '__main__':
    main()
