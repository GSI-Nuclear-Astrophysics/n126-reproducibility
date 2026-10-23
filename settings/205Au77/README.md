# 205Au77 setting

Six fits provide seven frequency rows. The Au region uses an isomer/ground-state fit with a third unassigned component. The 205Hg77+ anchor remains in reduced calibrations; the neighbouring 205Tl line is not a calibration reference.

Replay commands, run from the repository root:

```sh
python scripts/replay_spectra.py --setting 205Au77 --output build/spectra-205Au77 --workers 3
```

The shared `scripts/replay_masses.py --output build/masses` command checks all calibrations. Use new output directories.
