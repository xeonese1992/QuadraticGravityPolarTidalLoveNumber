# Archived results

These files come from the supplied laptop archive. Use the tables, reports,
and manifests to compare a fresh calculation with the recorded one.
Machine-specific absolute paths were made repository-relative or redacted.
Historical hashes and run IDs are kept as recorded. Intermediate integration
caches, duplicated operator copies, worker logs, transient status files,
and synchronization backups were omitted. Some historical records refer to
those omitted intermediates. New runs recreate their own working data.

| Calculation | Archived comparison |
| --- | --- |
| Full fixed-horizon scan | [Summary](results/run_532c6722cbc5c399/summary.csv), [figure](results/run_532c6722cbc5c399/alpha_scan.png), [manifest](results/run_532c6722cbc5c399/run_manifest.json) |
| Original trial and pilot | [Archived trial](../reference/love_number_results.json), [pilot table](../validation/pilot_results.csv) |
| Reference cutoff sweep | [48-radius comparison](../validation/p1_convergence/convergence.csv), [benchmark run folder](benchmark_runs/p1_07ifzny0/) |
| Reference background extended to 56 | [Cross-background comparison](benchmark_runs/p1_background56_1dj_rnta_convergence.csv), [benchmark run folder](benchmark_runs/p1_background56_1dj_rnta/) |
| Reference quadrupole sensitivity | [Budget CSV](benchmark_runs/p1_uncertainty_hrzvtxtl.csv), [per-case inputs and results](benchmark_runs/p1_uncertainty_hrzvtxtl/) |
| Full-grid refinement | [Points](p1_scan_validation/run_f5c03e58fe874f71/p1_scan_points.csv), [spectra](p1_scan_validation/run_f5c03e58fe874f71/p1_matching_spectra.csv), [nearby pairs](p1_scan_validation/run_f5c03e58fe874f71/p1_near_pairs.csv), [report](p1_scan_validation/run_f5c03e58fe874f71/p1_scan_report.json), [figure](p1_scan_validation/run_f5c03e58fe874f71/p1_scan_diagnostics.png) |
| Three-point refinement pilot | [Pilot report](p1_scan_validation/run_a55e2313cd2d33fd/p1_scan_report.json) |
| Small positive-mass endpoint | [Points](mass_limit_fixed_p/run_118efa5fe39a9e17/mass_limit_fixed_p_points.csv), [extrapolations](mass_limit_fixed_p/run_118efa5fe39a9e17/mass_limit_fixed_p_summary.json) |
| Schwarzschild bifurcation | [Linear calculation](results/bifurcation/run_41b32a27d8c63ed1/first_order.json), [points](results/bifurcation/run_41b32a27d8c63ed1/bifurcation_points.csv), [fits](results/bifurcation/run_41b32a27d8c63ed1/bifurcation_fits.csv), [figure](results/bifurcation/run_41b32a27d8c63ed1/bifurcation.png) |
| Reference electric octupole | [Summary](benchmark_runs/p1_electric_octupole/d7840a720106/summary.json), [convergence](benchmark_runs/p1_electric_octupole/d7840a720106/convergence.csv), [background and settings](benchmark_runs/p1_electric_octupole/d7840a720106/) |

The full-scan directory includes the per-point metadata and background
checkpoints used as initial guesses by the validation and bifurcation
drivers. Two additional per-point records at alpha 0.49 and 0.51 come from
pilot calculations. The octupole background CSV and metadata are retained so the
octupole can also be repeated on the exact stored background. Use
[the reproduction guide](../docs/REPRODUCIBILITY.md) to generate new output
directories.
