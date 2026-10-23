# 206Au setting

Four fits provide five frequency rows. rionmass_stage1 determines 201Pt and 206Au directly. rionmass preserves the adopted same-data 201Pt reinsertion. The first-stage covariance and both results are retained; see docs/analysis.md for the correlation limitation.

Replay commands, run from the repository root:

```sh
python scripts/replay_spectra.py --setting 206Au --output build/spectra-206Au --workers 3
```

The shared `scripts/replay_masses.py --output build/masses` command checks all calibrations. Use new output directories.
