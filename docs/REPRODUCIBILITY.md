# Reproduce the calculations

Use the environment described in the [README](../README.md) and start from the
repository root. Each long workflow prints its output directory. Use the
[archived results index](../archived_results/README.md) to locate the
matching comparison files. The commands below use independent output roots
where the drivers support them.

| Workflow | Entry point | Main output |
| --- | --- | --- |
| Fixed-horizon quadrupole scan | `run_alpha_scan.py` | `summary.csv`, `alpha_scan.png`, `run_manifest.json` |
| Reference quadrupole cutoff sweep | `run_p1_convergence.py` | `convergence.csv`, `baseline_settings.json` |
| Shared background through 56 horizon radii | `run_p1_background56.py` | Cross-background comparison CSV and per-cutoff JSON |
| Reference quadrupole sensitivity budget | `run_p1_uncertainty.py` | CSV with case settings, shifts and combined empirical budget |
| Scan-wide refinement and homogeneous-mode screen | `run_p1_scan_validation.py` | `p1_scan_points.csv`, `p1_matching_spectra.csv`, `p1_near_pairs.csv`, `p1_scan_report.json` |
| Small positive-mass endpoint | `run_p1_mass_limit_fixed_p.py` | `mass_limit_fixed_p_points.csv`, `mass_limit_fixed_p_summary.json` |
| Schwarzschild bifurcation | `run_schwarzschild_bifurcation.py` | `first_order.json`, `bifurcation_points.csv`, `bifurcation_fits.csv`, `bifurcation.png` |
| Reference electric octupole | `run_p1_electric_octupole.py` | `summary.json`, `convergence.csv`, per-case JSON |

## 1. Fixed-horizon quadrupole scan

```sh
python run_alpha_scan.py --plan-only --output reproduction_runs/alpha-plan
python run_alpha_scan.py --pilot --workers 2 --output reproduction_runs/alpha-pilot
python run_alpha_scan.py --workers 6
```

The final command writes to `results/run_<hash>/`. The archived laptop run
used ten workers. Worker count controls scheduling and can change the sequence
of neighboring shooting guesses. Each target background is solved at its
own parameters. Use `--alphas 0 0.45 0.5 0.55 0.6` for a custom sample and
`--config path/to/config.json` for changed numerical settings. Supply a
separate `--output` for different grids or experiments. The scan hash is based
on numerical settings and backend bytes. Separate grids using the same settings
share that hash and would overwrite the top-level manifest and summary in a
shared output root.

The summary has a Schwarzschild and a Lü row for each alpha. Read
`alpha_over_rh2`, `branch`, `status`, `k2_horizon`,
`lambda_over_rh5`, `mass_over_rh`, and the sensitivity columns together.
Missing hairy values are expected outside the selected branch. Match archived
rows by alpha and branch, since output hashes can change. Pass `--no-plot`
for tables alone.

## 2. Reference quadrupole at p = 1

```sh
python run_p1_convergence.py --radii 28 36 40 --output reproduction_runs/p1-background40
python run_p1_convergence.py --output reproduction_runs/p1-background48
python run_p1_background56.py
python run_p1_uncertainty.py --plan
python run_p1_uncertainty.py --workers 4
```

- The first command repeats tidal endpoints 28, 36, 40 on a background ending
  at 40. The second uses a shared background ending at 48 for tidal endpoints
  28, 36, 40, 44, 48. Each explicit output directory must be new.
- The 56-radius run separately solves a shared background through 56 and
  matches to tidal endpoints 40, 44, 48. It compares against the packaged
  [48-radius table](../validation/p1_convergence/convergence.csv).
  Read the cross-background CSV beside its run folder in `benchmark_runs/`.
- The uncertainty driver uses the packaged 48-radius settings and comparison
  rows. It solves a baseline on a 56-radius background, then varies matching
  radius, startup offsets, series and propagation settings, arithmetic
  precision, and the shooting residual tolerance. It includes a joint
  refinement and writes `benchmark_runs/p1_uncertainty_<id>.csv`. The tolerance
  applies to the shooting boundary residual. The measured shooting parameter
  `delta` is in the output.
- `python validation/recheck_saved_point.py validation/baseline` checks the
  original equations at a saved physical state using the retained KI
  reference chart. It reads saved background and matched states.

Both the 56-radius and uncertainty commands create fresh directories and use
the packaged reference files directly. They can be run from a fresh checkout
without completing the preceding convergence commands first.

## 3. Validate the archived scan grid

```sh
python run_p1_scan_validation.py --source archived_results/results/run_532c6722cbc5c399 --plan
python run_p1_scan_validation.py --source archived_results/results/run_532c6722cbc5c399 --pilot --workers 2 --output reproduction_runs/validation-pilot
python run_p1_scan_validation.py --source archived_results/results/run_532c6722cbc5c399 --workers 6
```

The source provides the exact alpha grid, settings, archived values, and eligible
shooting seeds. The pilot selects the first hairy point by alpha, the point
nearest `p=1`, and the last hairy point. For selected archived values, use
`--alpha 0.5` or other exact alpha strings from the plan. For a follow-up on a
new full scan, point `--source` at that run directory. Use `--from-config`
to plan from the bundled configuration without archived points.

The default output is `p1_scan_validation/run_<hash>/`. The driver combines
short- and long-background calculations with joint refinement. Inspect the
absolute uncertainty and `convergence` columns alongside the
`mode_screen` and cutoff-model flags. The nearby-point table identifies close
grid pairs, and the spectra table records the actual matching singular values.

## 4. Small positive-mass endpoint

```sh
python run_p1_mass_limit_fixed_p.py --plan
python run_p1_mass_limit_fixed_p.py --workers 5 --output reproduction_runs/mass-limit
```

Five fixed `p` values target nominal `M/r_h` of 0.003, 0.0008, 0.0002,
0.00005 and 0.00001. Read the measured mass and its refinement spread from the
points CSV. The summary fits the radius-normalized deformability, `p`, and the
normalized matching gap over nested windows of usable positive-mass samples.
The intercepts estimate the endpoint and their spread depends on the fit
window. This workflow samples positive masses. The points and fits do not
include a direct background solve at exactly zero ADM mass.

## 5. Schwarzschild bifurcation

```sh
python run_schwarzschild_bifurcation.py --linear-only --output reproduction_runs/bifurcation-linear
python run_schwarzschild_bifurcation.py --pilot --workers 2 --output reproduction_runs/bifurcation-pilot
python run_schwarzschild_bifurcation.py --workers 6
```

The linear run locates `p_star` and evaluates the first-order response in the
hair parameter. The pilot uses the two widest default offsets. The full run
uses `p - p_star = 0.010, 0.006, 0.003, 0.0015, 0.0007, 0.0003`, with
standard and jointly refined solutions at each offset. SciPy is required for
the independent linear calculation. Use `--offsets`, `--p`, or
`--alpha-hat` to replace the grid and a distinct output root for each study.
The default output is `results/bifurcation/run_<hash>/`.

For the archived continuation strategy, first run the full alpha scan under
its default `results/` directory. The bifurcation driver discovers eligible
completed scan shots there and uses them as initial guesses. To supply the
original seeds without another full scan, copy the complete
[archived full-scan run](../archived_results/results/run_532c6722cbc5c399/)
directory into the generated `results/` directory. The bifurcation script
shoots fresh target backgrounds in either case. When comparing results, read
the measured first-order slope and empirical sensitivity in `first_order.json`
and the nonlinear fit-window results in `bifurcation_fits.csv`.

## 6. Reference electric octupole

```sh
python run_p1_electric_octupole.py --self-test
python run_p1_electric_octupole.py
```

The default run shoots its reference background to `56 r_h` and solves
`ell=3` at tidal endpoints `40, 44, 48, 52 r_h`. It checks the matching radius,
horizon and asymptotic series, integration settings and working precision.
The work is saved under `benchmark_runs/p1_electric_octupole/<hash>/`. To reuse
the numerically validated archived background, run:

```sh
python run_p1_electric_octupole.py --background-dir archived_results/benchmark_runs/p1_electric_octupole/d7840a720106
```

Use `--endpoint-only` for the cutoff sweep with the other sensitivity checks
omitted. For the archived comparison, use the last endpoint and
`k3_horizon`, `lambda_E3_over_rh7`, and the empirical sensitivity recorded in
`summary.json`. The command returns exit code 2 if measured sensitivity exceeds
the requested tolerance.

## Runtime and restart

Use up to the available physical cores for long jobs, leaving memory and CPU
available for the rest of the system. A worker generally launches an independent
solver subprocess. Expensive shooting and large-radius refinements can dominate
wall time. For an active point, inspect its most recent `worker.log` and
`progress.json`. Notebook users should invoke the CLI through `%run`.

For the alpha scan, scan validation, fixed-p mass run and bifurcation, repeat
the same invocation with the same output root after an interruption. Completed
points or cases are reused where the corresponding compatible records exist.
Partial work may restart from its latest supported checkpoint or from the
start of a case. The octupole reuses completed cases with matching background
digests. If its `.running` marker survives an abrupt termination, remove it
only after confirming the prior process has exited. The reference convergence,
56-radius and uncertainty commands generate fresh runs. Keep active runs in a
local working tree to avoid synchronization conflicts.

For comparisons, preserve full-precision strings from CSV and JSON, record
the actual dependency versions, and compare within the empirical sensitivities
reported for the corresponding calculation. Elapsed times, absolute paths
and hash-derived directory names depend on the environment and execution.
