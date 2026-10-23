# Analysis notes

## From spectra to masses

The four settings are local regions of the same processed experimental spectrum, rather than four separate experiments. `schottkysa/input_spectrum.npz` preserves the selected frequency and linear-power samples. Baseline subtraction, injection alignment and averaging occurred before these inputs; replaying those steps requires the original acquisition records.

A nearby isolated peak defines the empirical template for each fit. The archived sessions retain smoothing, edge treatment, optimizer bounds, component counts and seeds. Nominal and resampled templates use the same edge settings in SchottkySA 1.1.0. Target residual and finite-template fluctuations are propagated separately and combined in quadrature. The reported centroid error is half the central 16–84% interval; it is distinct from the peak width and need not equal the sample standard deviation of the bootstrap draws.

`spreadsheet_targets.json` maps a fitted component to its spreadsheet row and physical harmonic. The 203Pt setting uses harmonics 213 and 214; the other settings use 214. Some saved fits use an internal harmonic of 1 for their RF coordinate. The explicit physical divisor in the mapping governs the final frequency conversion.

The 205Au region contains three fitted components. The ground state and isomer are assigned; the third component is retained as an unassigned spectral contribution. Its presence is needed for the adopted decomposition. The figure uses this same fit.

## Local calibration and uncertainty

RionMASS 1.0.1 fits a linear or quadratic polynomial in a centred, scaled frequency coordinate. Each `config.json` includes the selected AME2020 mass inputs, isomer energies and resolved NIST electronic primitives with their covariance. Replaying a saved configuration requires no database download.

The uncertainty budget separates target frequency, reference calibration, electronic binding and an empirical excess-scatter term. Reference frequency and mass errors enter the coefficient covariance; electronic errors are propagated jointly through calibration and conversion to a neutral atom. Repeated uses of a shared electronic input remain correlated. Distinct electronic primitives have independent errors under the saved convention.

Magnetic-field drift correction precedes the local fits. The empirical line shapes contain the shared effects of momentum acceptance and ring optics on the spectra. Their resampling determines centroid precision; it does not establish the absence of a species-dependent bias. The local polynomial describes the nonlinear frequency-to-mass relation. The additional calibration term allows for excess scatter in reference-mass redeterminations beyond their propagated errors. A zero term means that these comparisons require no extra allowance.

The retained reference-check anchors are 204Hg77+ in the 204Au/Pt setting and 205Hg77+ in the 205Au setting. Their uncertainties remain in the calibration, but they are not omitted or included in the excess-scatter sum. The 207mTl78+ reference is required in the 204Au/Pt calibration; its adopted excitation energy is 1348.18(16) keV. The neighbouring 205Tl spectral peak is not a reference for the 205Au calibration.

For the 206Au setting, `rionmass_stage1/` determines 201Pt and 206Au directly. The saved `rionmass/` configuration reinserts the rounded 201Pt result as a scalar reference. This is a same-data calibration chain, not an independent measurement. The scalar recipe does not preserve the full shared-data covariance. Both stages are provided; their 206Au central values agree within 0.0001 keV and their uncertainties within 0.002 keV, below the reported precision. Neither stage excludes a reference-check anchor.

## Derived observables

Shell-gap indicators and proton–neutron double differences are evaluated from neutral-atom mass excesses. Linear nucleon-mass terms and the adopted Z-dependent electronic binding terms cancel. The saved propagation uses `F = H m + d` and `C_F = H C_m Hᵀ`.

The recorded common-calibration covariance of 204Au and 204Pt is retained. Cross-setting covariances that were not supplied are zero under the stated propagation convention. Extrapolation errors enter every combination that uses an extrapolated mass. Filled and open symbols distinguish experimental combinations from those requiring extrapolations.

The 205Au excitation energy uses the saved joint isomer/ground-state mass covariance directly. Spectral variance is not added again. Its reproduced value rounds to 922.1(10.4) keV.

The 201Ir mass was measured in this experiment; its detailed analysis is reserved for a separate publication. Only the adopted scalar input is included here because it constrains the iridium double differences and the local AME readjustment. It is separate from the five ground-state masses reported in this study. The five updated extrapolations are the adopted local evaluation inputs, not newly reproduced experimental measurements.

## Verification

Spectral replay checks the archived fit rows and all 24 exported frequency observables. Calibration replay checks saved configurations, exported tables, covariance symmetry, variance budgets and retained anchors. `verify_results.py` independently reconstructs 55 shell-gap points and 17 proton–neutron points from their defining mass combinations. Figure checks also exercise a replacement extrapolation table and reject attempts to replace measured masses with extrapolations.

Hashes identify the distributed files. Numerical checks allow only small floating-point differences; byte-identical image output is not required because rendering and file metadata can differ between systems.
