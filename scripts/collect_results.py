"""Export numerical source data from the calibration tables and figure calculations."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import shutil

import ezodf
import numpy as np
import pandas as pd

from replay_masses import CALIBRATIONS, ROOT, read_csv

STATES = [('203Pt', '203Pt77+'), ('204AuPt', '204Pt77+'),
          ('204AuPt', '204Au77+'), ('205Au77', '205Au77+'), ('206Au', '206Au78+')]


def collect(output, mass_root=None):
    output.mkdir(parents=True, exist_ok=True)

    def folder(name):
        if mass_root is not None:
            return mass_root / name
        setting, directory = CALIBRATIONS[name]
        return ROOT / 'settings' / setting / directory

    masses = []
    for name, species in STATES:
        row = read_csv(folder(name) / 'unknown_masses_polynomial.csv').set_index('species_id').loc[species]
        masses.append({'setting': name, 'species_id': species, **row.to_dict()})
    pd.DataFrame(masses).to_csv(output / 'reported_masses.csv', index=False)
    frequencies, comparisons, influence = [], [], []
    targets = STATES + [('205Au77', '205mAu77+'), ('201Pt_direct', '201Pt76+'),
                        ('201Pt_direct', '206Au78+')]
    for name, (setting, _) in CALIBRATIONS.items():
        frame = read_csv(folder(name) / 'leave_one_out_with_extra_sys.csv')
        frame.insert(0, 'setting', name)
        comparisons.append(frame)
        if name == '201Pt_direct':
            continue
        sheet = ezodf.opendoc(str(ROOT / 'settings' / setting / f'{setting}.ods')).sheets[0]
        for row in range(1, sheet.nrows()):
            frequencies.append({'setting': setting, 'label': sheet[row, 0].value,
                                'f_rev_Hz': sheet[row, 1].value,
                                'centroid_uncertainty_Hz': sheet[row, 2].value})
    for name, species in targets:
        frame = read_csv(folder(name) / f"prediction_influence_{species.replace('+', 'p')}.csv")
        frame.insert(0, 'target', species)
        frame.insert(0, 'setting', name)
        influence.append(frame)
    pd.DataFrame(frequencies).to_csv(output / 'input_frequencies.csv', index=False)
    pd.concat(comparisons).to_csv(output / 'reference_redeterminations.csv', index=False)
    pd.concat(influence).to_csv(output / 'flow_of_information.csv', index=False)
    order = ['205mAu77+', '205Au77+']
    frame = read_csv(folder('205Au77') / 'unknown_masses_polynomial.csv').set_index('species_id')
    masses = frame.loc[order, 'ME_state_keV'].to_numpy()
    covariance = read_csv(folder('205Au77') / 'mass_covariance_keV2.csv').set_index('Unnamed: 0').loc[order, order].to_numpy()
    response = np.array([1., -1.])
    energy, variance = float(response @ masses), float(response @ covariance @ response)
    assert abs(energy - 922.089328) < 1e-4 and abs(np.sqrt(variance) - 10.386610) < 1e-4
    summary = {'state_order': order, 'state_mass_excesses_keV': masses.tolist(),
               'mass_covariance_keV2': covariance.tolist(), 'excitation_energy_keV': energy,
               'excitation_standard_deviation_keV': float(np.sqrt(variance)),
               'covariance_source': 'settings/205Au77/rionmass/mass_covariance_keV2.csv',
               'note': 'The saved mass covariance is used directly; spectral variance is not added a second time.'}
    (output / 'excitation_205Au_summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    source = ROOT / 'plotting/build/data'
    destination = output / 'observables'
    destination.mkdir(exist_ok=True)
    for path in source.rglob('*'):
        if path.is_file():
            target = destination / path.relative_to(source)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, target)
    print(f'Exported five ground-state masses, {len(frequencies)} frequencies, reference checks and derived observables.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--mass-root', type=Path)
    args = parser.parse_args()
    collect(args.output.resolve(), args.mass_root.resolve() if args.mass_root else None)


if __name__ == '__main__':
    main()
