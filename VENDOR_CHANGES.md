# Numerical backend provenance

The basis data and symbolic operators originate in the earlier
`Lu_KI_Static_Tide_Complete_Calculation.zip` research calculation. Files under
`vendor/` supply the portions required by the numerical drivers. The
[reproduction guide](docs/REPRODUCIBILITY.md) starts from the bundled
operators. It requires no external symbolic archive.

| Location | Role |
| --- | --- |
| `vendor/prior_calculations/KI_Lu_hairy_BH_calculations/` | Cached symbolic KI and metric operators and first-order coefficients |
| `vendor/prior_calculations/hairy_background_calculation/` | Nonlinear background integrator and earlier reference data |
| `vendor/step5/` | Invariant system construction and checks against the original projected equations |
| `vendor/step6_9/` | Horizon and asymptotic series, two-sided matching, numerical propagation and physical reconstruction |

The scan backend adapts the original reference calculation by parameterizing
the horizon radius, recomputing the time normalization and asymptotic mass
for each shot, and building the horizon and tidal expansions for the target
background. Matching uses the variable distance from the horizon and it
records radii in the chosen units. Workers direct generated basis files to
their own work directories. The exact Schwarzschild massive endpoint operator
at internal m₂ = 1 is reused, with the asymptotic expansion evaluated at the
new mass. The scan driver supplies deflated shooting, continuation, unit
conversion and result tracking.

The bundled `.pkl` files are executable Python serialization and should be
loaded only from this trusted source. Keep them at the supplied relative
paths when moving the repository. `sympy==1.14.0` and `mpmath==1.3.0` are
pinned to the versions used by the archived calculation. The standalone
archive of the original symbolic derivation is outside the scope of this
package.
