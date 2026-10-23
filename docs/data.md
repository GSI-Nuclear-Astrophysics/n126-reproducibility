# Data guide

## Formats and units

| File | Meaning |
| --- | --- |
| `settings/*/schottkysa/input_spectrum.npz` | Frequency and power samples consumed by SchottkySA; inspect keys with `numpy.load(..., allow_pickle=False)` |
| `settings/*/schottkysa/config.toml` | Templates, fits, bootstrap settings and numerical verification fields |
| `settings/*/schottkysa/expected_fit_rows.json` | Expected fitted components in RF coordinates |
| `settings/*/schottkysa/spreadsheet_targets.json` | Component-to-ion mapping and physical harmonic divisors |
| `settings/*/*.ods` | Fundamental revolution frequencies and centroid errors in Hz; any fourth-column widths are descriptive metadata |
| `settings/*/rionmass*/config.json` | Portable calibration settings, frozen AME/NIST inputs and expected results |
| `settings/*/rionmass*/*.csv` | Fitted coefficients, references, predictions, covariance matrices, electronic responses and validation diagnostics |
| `data/reported_masses.csv` | Five adopted ground-state mass excesses and uncertainty budgets in keV |
| `data/input_frequencies.csv` | All 24 frequency inputs in Hz |
| `data/reference_redeterminations.csv` | Reference checks, including anchor eligibility flags |
| `data/flow_of_information.csv` | Signed reference weights and fractions of calibration variance, not total mass variance |
| `data/excitation_205Au_summary.json` | Isomer/ground-state order, joint mass covariance and excitation energy |
| `data/observables/` | Mass primitives, adopted surface, finite-difference coefficients, derived values and full propagated covariance |
| `plotting/inputs/extrapolations/2026-10-12.csv` | Five adopted updated mass extrapolations and uncertainties in keV |
| `plotting/inputs/auxiliary_masses.csv` | The adopted experimental 201Ir scalar input |
| `plotting/inputs/ame2020_selected_records.csv` | Selected evaluation records and their original source lines |
| `plotting/inputs/reference_tables/` | Figure-row definitions and supplied theoretical predictions; measured values are recalculated during the build |
| `plotting/inputs/spectra/` | Display cuts and ion labels; the 205Au fit overlay contains numeric arrays only |

For `data/observables/propagation.npz`, primitive row order is that of `mass_primitives.csv`; observable row order is that of `observable_values.csv`. `mass_covariance_keV2` and `observable_covariance_keV2` use keV². `observable_matrix` holds the dimensionless linear coefficients. CSV display tables can use MeV; their headers state the units.

Species identifiers include charge states: `205mAu77+` denotes the isomer. They should not be parsed as neutral-nuclide names by simply removing all digits. RionMASS's `extra_sys` column names are software export names for the empirical additional calibration term.

## Figures

| Export stem | Content |
| --- | --- |
| `figure1_panel_a`, `figure1_panel_b` | Nuclide chart and N=126 mass residuals |
| `figure2_data_panels` | Local spectrum, reference template and overlapping 205Au fit (panels c–e) |
| `figure3_shell_gaps` | Combined shell-gap figure |
| `figure3_panel_a`, `figure3_panel_b`, `figure3_panel_c` | Two-neutron panel and separate platinum/gold one-neutron panels |
| `figure4_delta_vpn` | Proton–neutron interaction strengths |
| `extended_data_figure1` | Three additional fitting regions |
| `spectrum_203Pt`, `spectrum_204AuPt`, `spectrum_205Au77`, `spectrum_206Au` | Individual local spectra |

PDF and SVG exports are accompanied by 600-dpi PNGs. Extended Data also has TIFF and JPEG exports. Editable plot styles and limits are in `plotting/config/`. Change extrapolations with `python plotting/build_figures.py --extrapolations path/to/table.csv`; the adopted table is preserved.

## Input attribution

- AME2020: Wang, M. et al. *Chin. Phys. C* **45**, 030003 (2021), [Atomic Mass Data Center](https://www-nds.iaea.org/amdc/).
- Electronic binding inputs: Kramida, A., Ralchenko, Yu., Reader, J. & NIST ASD Team, *NIST Atomic Spectra Database*, version 5.12 (2024), [doi:10.18434/T4W30F](https://doi.org/10.18434/T4W30F). Resolved inputs and assumptions are frozen in each calibration configuration.
- Global mass curves: Duflo & Zuker, *Phys. Rev. C* **52**, R23–R27 (1995); Möller et al., *At. Data Nucl. Data Tables* **109–110**, 1–204 (2016); Wang et al., *Phys. Lett. B* **734**, 215–219 (2014); Goriely et al., *Phys. Rev. C* **82**, 035804 (2010).
- Shell-model curves: Yuan et al., *Phys. Rev. C* **106**, 044314 (2022). These are supplied numerical predictions, not a KSHELL executable or interaction archive.
- The updated local AME extrapolations were supplied for this study after incorporation of the new experimental inputs. Their quoted errors are propagated without reducing them based on the appearance of the mass trends.

## Software records

| Package | Use | Archive |
| --- | --- | --- |
| SchottkySA 1.1.0 | Empirical-template fits and frequency uncertainties | [10.5281/zenodo.23370845](https://doi.org/10.5281/zenodo.23370845) |
| RionMASS 1.0.1 | Local mass calibration and uncertainty propagation | [10.5281/zenodo.23506012](https://doi.org/10.5281/zenodo.23506012) |
| RionID | Original ion identification; assignments are frozen here | [10.5281/zenodo.8169341](https://doi.org/10.5281/zenodo.8169341) |

Only the first two packages are needed to replay this archive. Production and transmission simulations and the upstream identification search are outside the processed-spectrum reproduction boundary.

The published SchottkySA and RionMASS wheels are preserved in `docker/wheels/`. The complete container dependency set, including download locations and SHA-256 hashes, is recorded in `docker/wheels.json`. See `docker/README.md` for offline installation and container use.
