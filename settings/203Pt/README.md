# 203Pt setting

Three local spectral fits provide five frequency rows. The physical harmonics are 213 and 214, as recorded in schottkysa/spreadsheet_targets.json. The sole mass target is 203Pt77+; overlapping components remain in the fits.

Replay commands, run from the repository root:

```sh
python scripts/replay_spectra.py --setting 203Pt --output build/spectra-203Pt --workers 3
```

The shared `scripts/replay_masses.py --output build/masses` command checks all calibrations. Use new output directories.
