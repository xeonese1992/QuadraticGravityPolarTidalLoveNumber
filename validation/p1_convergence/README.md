# Packaged p = 1 comparison on a 48-horizon-radius background

The five tidal endpoints are 28, 36, 40, 44 and 48 in units of the horizon
radius. Each uses the same nonlinear background ending at 48.
[The settings](baseline_settings.json) document the shooting seed, series
orders, working precision, and matching radii.
[The convergence table](convergence.csv) gives the extracted Love number,
changes between successive cutoffs, and differences from earlier archived
values where a corresponding tidal radius exists.

The 56-radius benchmark and uncertainty-budget driver read this
comparison directly. Preserve the relative path and filenames. A fresh
default run of `run_p1_convergence.py` creates another copy of the sweep
in a generated directory. See the [reproduction guide](../../docs/REPRODUCIBILITY.md).
