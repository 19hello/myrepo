# PR #8598: constructed silicon BFGS comparisons

Inputs, complete original/latest ABACUS output directories and one comparison figure per case. These are local manual validation results for https://github.com/deepmodeling/abacus-develop/pull/8598; this branch contains evidence only.

Baseline source: `c99da0f0c58ecf4b2dfe48acae40316901a78bb4`; modified numerical algorithm: the fixes submitted in `8acfad81278b7a57649bed2c222258738ad05823`. Calculations used pre-commit executable snapshots; the subsequent equivalent radius-expression simplification was checked with unit tests. Both executables reported ABACUS v3.11.0-beta15.

Fixed-cell silicon; PBE; Si_ONCV_PBE-1.0.upf; PW cutoff 80 Ry; Si2 k-mesh 3x3x3, Si8 k-mesh 2x2x2; scf_thr=1e-9; force_thr_ev=0.005; symmetry=0; 4 MPI ranks per calculation; OMP_NUM_THREADS=1 and OPENBLAS_NUM_THREADS=1. Each before/after pair used identical INPUT, STRU, KPT and pseudopotential files.

All 12 runs converged. Ionic evaluation counts include rejected trial geometries. Final residual forces differ within the common stopping threshold; these constructed cases are not a general performance benchmark.

| Case | Original evaluations | Latest evaluations | Original final max force (eV/Angstrom) | Latest final max force (eV/Angstrom) |
|---|---:|---:|---:|---:|
| S1_A_units_standard | 5 | 4 | 0.000218473 | 0.00492466 |
| S1_B_units_small_lat0 | 5 | 4 | 6.64227e-05 | 0.00492318 |
| S2_A_skew_centered | 13 | 6 | 0.000483989 | 0.000137171 |
| S2_B_skew_boundary | 13 | 6 | 0.000479879 | 0.000136934 |
| S3_A_si8_normal_step | 24 | 14 | 0.00368136 | 0.00273967 |
| S3_B_si8_large_step | 21 | 14 | 0.00241889 | 0.00273967 |

Download `pr8598_bfgs_cases_and_results.zip` for the complete six-case dataset. Each case has one INPUT/STRU/KPT/pseudopotential set, OUT.before, OUT.after and bfgs_comparison.png. The OUT directories include running_relax.log, warning.log, stdout.log, final structures and native restart/output files.

Archive SHA-256: `07d9243ebda401192a7e25c4bb120cdb1afa0e3b7e9dc442629ac944d18189f1`.
