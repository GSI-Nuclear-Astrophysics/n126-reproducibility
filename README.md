# Reproducibility archive for the Nature article: "Masses of Pt and Au nuclei reveal enhanced N=126 shell strength"

Data and scripts supporting the Nature article *Masses of Pt and Au nuclei reveal enhanced N=126 shell strength* https://doi.org/10.1038/s41586-026-11467-7.

The analysis starts from the selected, processed Schottky spectra. It reproduces the frequency fits, local mass calibrations, mass filters, uncertainty propagation and data figures. The manuscript, correspondence and working drafts are kept separately.

## Reproduce the results

Use Python 3.10 and a fresh environment. The recorded numerical environment used Python 3.10.4; dependencies are pinned in `requirements.txt`.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/reproduce.py
```

This recalculates all five calibration configurations from the saved frequencies, builds the figures and checks the derived observables. Results go to `build/`; figure intermediates go to `plotting/build/`. Choose a new output directory for another run:

```sh
python scripts/reproduce.py --output build/check-2
```

To repeat all 18 spectral fits, including the full bootstrap calculations, use:

```sh
python scripts/reproduce.py --full --workers 3 --output build/full
```

The full run uses SchottkySA 1.1.0 directly. Each fit uses 6,000 target residual refits and 3,000 template-propagation refits from a bank of 6,000 template realizations, with the recorded seeds. Its runtime depends mainly on the overlapping peaks. No GUI or network access is needed after installation.

To check the archive without rerunning the fits:

```sh
python scripts/reproduce.py --verify-only
```

## Container and offline use

A pinned Python 3.10.4 container runs both analysis packages and the complete study workflow. Its dependency lock includes all 30 packages and wheel hashes. See [the container instructions](docker/README.md) for building, running and using the offline release archives. Large installation bundles and image archives are kept outside Git in `dist/`.

## Where to look

| Path | Contents |
| --- | --- |
| `settings/` | Four spectral settings, frequency spreadsheets, SchottkySA sessions and RionMASS configurations with numerical checkpoints |
| `data/` | Reported masses, frequency inputs, reference checks, calibration influence, doublet covariance and derived figure data |
| `plotting/inputs/` | Selected AME2020 records, adopted extrapolations, auxiliary inputs, model predictions and plotting spectra |
| `figures/` | PDF, SVG and raster exports of the reproducible data figures |
| `scripts/` | Spectral replay, mass calibration, source-data export and independent numerical checks |
| `docs/analysis.md` | Analysis choices, covariance conventions and reproduction boundary |
| `docs/data.md` | File formats, units, figure mapping and input attribution |
| `docker/` | Pinned container build, dependency lock, wheel manifest and runtime checks |
| `software_versions.json` | Archived software versions, wheel hashes and numerical constants |
| `provenance/` | Input origins and file checksums |

The five reported ground-state masses are 203,204Pt and 204,205,206Au. The 205Au isomer is retained for the overlapping-peak fit and excitation-energy check. The 201Pt calibration stage and the adopted 201Ir scalar input have specific roles explained in [the analysis notes](docs/analysis.md).

Figure 2's apparatus schematic and full broadband overview are outside these selected spectral cuts. The archive reproduces its data panels c–e, Figures 1, 3 and 4, and Extended Data Figure 1. Model curves and the local AME extrapolations are supplied as numerical inputs; their original theoretical calculations and evaluation network are not rerun here.

## Citation and reuse

Please cite the associated study and the analysis software used. `CITATION.cff` describes this repository; software DOIs are listed in [the data notes](docs/data.md).

Code and analysis configurations use GPL-3.0-only (`LICENSE`). Study-generated processed data, numerical results and figures use CC BY 4.0 (`DATA_LICENSE.md`). AME/NIST records and published model inputs retain their source attribution.
