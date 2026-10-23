"""Refit a local spectrum and verify its frequency observables."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

for variable in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[variable] = '1'

import numpy as np
import scipy
import ssa
from ssa.io import export_current_overlay_npz
from ssa.session import load_session, replay_session

ROOT = Path(__file__).resolve().parents[1]
SETTINGS = ('203Pt', '204AuPt', '205Au77', '206Au')


def plain(value):
    if isinstance(value, dict):
        return {k: plain(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [plain(v) for v in value]
    if isinstance(value, np.ndarray):
        return plain(value.tolist())
    if isinstance(value, np.generic):
        return plain(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def write_json(path, value):
    path.write_text(json.dumps(plain(value), indent=2, allow_nan=False) + '\n')


def write_csv(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def refit(folder, index, output, save_draws):
    session = load_session(folder / 'config.toml')
    fit = session.fits[index]
    needed = {fit.template_id, *(fit.component_template_ids or [])}
    session.templates = [t for t in session.templates if t.id in needed]
    session.fits, session.comparisons = [fit], []
    started = time.monotonic()
    print(f'Starting {index}: {fit.label}', flush=True)
    report = replay_session(session, data_path_override=folder / 'input_spectrum.npz')
    result = report.fits[0]['result']
    export_current_overlay_npz(result['fit'], output / f'fit_{index}_overlay.npz')
    covariances, draws = {}, {}
    for name, key in [('target', 'bootstrap'), ('reference', 'template_propagation')]:
        parameters = result[key]['params']
        matrix = np.atleast_2d(np.cov(parameters[:, :fit.fit_config.n_peaks], rowvar=False, ddof=1))
        np.testing.assert_array_less(-1e-8, np.linalg.eigvalsh(matrix))
        covariances[name] = matrix
        draws[name + '_parameters'] = parameters
    covariances['combined'] = covariances['target'] + covariances['reference']
    for name, matrix in covariances.items():
        np.savetxt(output / f'fit_{index}_centroid_covariance_{name}_Hz2.csv', matrix, delimiter=',')
    if save_draws:
        np.savez_compressed(output / f'fit_{index}_bootstrap_parameters.npz', **draws)
    details = {
        'label': fit.label,
        'rows': report.fits[0]['rows'],
        'mismatches': report.mismatches,
        'input_warnings': report.input_warnings,
        'fit_success': bool(result['fit']['success']),
        'elapsed_seconds': time.monotonic() - started,
        'centroid_covariance_Hz2': covariances,
    }
    write_json(output / f'fit_{index}_validation.json', details)
    print(f"Finished {index}: {fit.label} ({details['elapsed_seconds']:.1f} s)", flush=True)
    return index, details


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--setting', choices=SETTINGS, required=True)
    parser.add_argument('--workers', type=int, default=3)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--save-draws', action='store_true')
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('--workers must be positive')
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    folder = ROOT / 'settings' / args.setting / 'schottkysa'
    session = load_session(folder / 'config.toml')
    expected = json.loads((folder / 'expected_fit_rows.json').read_text())
    targets = json.loads((folder / 'spreadsheet_targets.json').read_text())
    results = {}
    with ProcessPoolExecutor(max_workers=min(args.workers, len(session.fits))) as pool:
        jobs = [pool.submit(refit, folder, i, output, args.save_draws) for i in range(len(session.fits))]
        for future in as_completed(jobs):
            index, details = future.result()
            results[index] = details
    rows = [row for i in range(len(session.fits)) for row in results[i]['rows']]
    write_csv(output / 'fit_history.csv', rows)
    write_json(output / 'fit_rows.json', rows)
    checks = []
    for saved, actual in zip(expected, rows, strict=True):
        if (saved['label'], saved['component']) != (actual['label'], actual['component']):
            raise ValueError('Fit component order differs from the saved checkpoint')
        for key, value in saved.items():
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                continue
            observed = actual.get(key)
            position = key.endswith('_Hz') and abs(value) > 1e6
            tolerance = 2e-6 if position else 1e-6 + 1e-7 * abs(value)
            delta = None if observed is None else float(observed) - value
            checks.append({'label':saved['label'], 'field':key, 'expected':value,
                           'actual':observed, 'tolerance':tolerance,
                           'passed':delta is not None and math.isfinite(delta) and abs(delta) <= tolerance})
    converted = []
    for target in targets:
        row = results[target['fit_index']]['rows'][target['component']]
        entry = {'Label':target['label']}
        columns = [('CoG_over_h (Hz)', 'mu_fit_Hz', 'frequency_hz'),
                   ('CoG_Err (Hz)', 'mu_combined_sigma_Hz', 'uncertainty_hz')]
        if 'width_hz' in target:
            columns.append(('Sigma_over_h (Hz)', 'rms_width_Hz', 'width_hz'))
        for column, key, reference in columns:
            observed = row[key] / target['harmonic_divisor']
            entry[column] = observed
            checks.append({'label':target['label'], 'field':column,
                           'expected':target[reference], 'actual':observed,
                           'tolerance':1e-8, 'passed':abs(observed-target[reference]) <= 1e-8})
        converted.append(entry)
    write_csv(output / 'frequency_observables.csv', converted)
    write_csv(output / 'checkpoint_checks.csv', checks)
    summary = {
        'setting':args.setting,
        'passed':all(c['passed'] for c in checks) and all(r['fit_success'] and not r['mismatches'] and not r['input_warnings'] for r in results.values()),
        'numerical_checks':len(checks),
        'failed_checks':[c for c in checks if not c['passed']],
        'replay_mismatches':{str(i):r['mismatches'] for i,r in results.items() if r['mismatches']},
        'input_warnings':{str(i):r['input_warnings'] for i,r in results.items() if r['input_warnings']},
        'frequency_rows':len(converted),
        'fits':len(results),
        'versions':{'SchottkySA':ssa.__version__, 'numpy':np.__version__, 'scipy':scipy.__version__},
        'input_sha256':hashlib.sha256((folder/'input_spectrum.npz').read_bytes()).hexdigest(),
        'config_sha256':hashlib.sha256((folder/'config.toml').read_bytes()).hexdigest(),
    }
    write_json(output / 'verification.json', summary)
    print(json.dumps(summary, indent=2), flush=True)
    raise SystemExit(0 if summary['passed'] else 1)


if __name__ == '__main__':
    main()
