# Validation

## Archived numerical checkpoints

| Calculation | Recorded checkpoint |
| --- | --- |
| Full alpha scan | 90 distinct alpha values, 90 analytic Schwarzschild rows, 51 converged Lü rows, 38 off-segment Lü rows, and one GR-point Lü row with a blank response |
| Reference scan point, `p=1`, `alpha_hat=0.5` | `M/r_h = 0.2755350525` and `k2_horizon = -0.1837391274` with the original scan settings |
| Reference quadrupole on the shared 56-radius background | At tidal endpoint 48, `k2_horizon = -0.18373912466843`. The shift from using a shared 48-radius background at the same endpoint was about `-2.64e-12`. The empirical combined budget was `7.91e-12` and gave the rounded value `-0.1837391247`. |
| Full-grid refinement | All 51 numerical samples satisfied the empirical convergence criteria and had a central matching spectrum. The static mode and cutoff-model screens flagged zero samples. |
| Small positive-mass extrapolation | Five usable samples reached a measured `M/r_h = 1.00196e-5`. The archived fit intercepts for `lambda_E2/r_h^5` span approximately `-0.71394774` to `-0.71394749`. |
| Schwarzschild merger | `p_star = 0.876160402034` and `alpha_hat_star = 0.651332518786`. The linear coefficient `dk2/ddelta = 4.73e-10` was smaller in magnitude than its empirical sensitivity of `1.74e-9`. |
| Reference octupole at `p=1` | At tidal endpoint 52 on the 56-radius background, `k3_horizon = -0.52070165433349` and `lambda_E3/r_h^7 = -0.06942688724446`. The maximum tested shift in `k3_horizon` was `1.03e-8` on that background. |

The [archived results index](archived_results/README.md) links the corresponding
tables, settings, figures and diagnostics. These checkpoints come from
historical runs with different code hashes. Match the run settings and
comparison quantities before interpreting small numerical differences.
The October pilot's three hairy values are preserved in
[the pilot table](validation/pilot_results.csv).

## Checks during repackaging

- Compiled the Python files and checked the numerical dependencies in a Linux
  environment using Python 3.12, SymPy 1.14.0, mpmath 1.3.0, NumPy 2.3.5,
  SciPy 1.17.0, Matplotlib 3.10.8 and tqdm 4.70.1.
- Ran both fast controls, checked the archived baseline physical state against
  the original equations, and generated the full alpha scan plan and standalone
  analytic GR result. Verified scan-validation, uncertainty, and fixed-p
  mass-limit plans.
- Recomputed the reference quadrupole at tidal endpoint 36 on a fresh
  background ending at 40. The resulting `k2_horizon` differed from the
  archived 36-radius coefficient by about `4.24e-26`. This was a single
  cutoff check.
- Recomputed the independent Schwarzschild merger and first-order response.
  The reported merger coordinates and first-order slope matched the archive at
  the stored precision.
- Recomputed the octupole at tidal endpoints 40 and 44 on the archived
  56-radius background. Both values matched the archived cutoff rows within
  `1e-12`.

The full grids, the complete sensitivity suites and the nonlinear bifurcation
scan are historical results. The packaged checks above used the shipped code.
Windows and JupyterLab were outside the platforms tested during repackaging.
