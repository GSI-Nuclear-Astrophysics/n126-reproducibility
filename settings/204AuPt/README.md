# 204AuPt setting

Five fits provide seven frequency rows. Retain the 207mTl78+ reference and its 1348.18(16) keV excitation energy. The 204Hg77+ anchor remains in reduced calibrations. All templates use the released edge treatment for both nominal and resampled profiles.

Replay commands, run from the repository root:

```sh
python scripts/replay_spectra.py --setting 204AuPt --output build/spectra-204AuPt --workers 3
```

The shared `scripts/replay_masses.py --output build/masses` command checks all calibrations. Use new output directories.
