# Conventions and numerical method

## Fixed physical horizon and branch selection

The calculation uses geometric units, $G=c=1$. On the scalar-free $R=0$
backgrounds, the static sector considered here has vanishing scalar
perturbation. The code uses a positive scalar mass squared when the scalar is
present, or the trace constraint when its coupling vanishes. The applied tide
is the massless electric multipole. Horizon regularity and the absence of
independent growing massive tides are imposed. Decaying massive responses
are allowed.

Let $m_2$ be the extra spin-2 mass, $\rho=m_2r$ and $p=m_2r_h$. The
background operator is evaluated in units with $m_2=1$. The code varies
the dimensionless horizon $p$, which varies the coupling in units of the
fixed *physical* horizon radius:

$$
\hat\alpha=\frac{\alpha}{r_h^2}=\frac{1}{2p^2},
\qquad \frac{M}{r_h}=\frac{M_{\mathrm{internal}}}{p}.
$$

The parameter `delta` labels the background horizon slope,
$\delta=p\,dB/d\rho\vert_{\rho=p}-1$. Deflated shooting follows the original
positive-$\delta$ non-Schwarzschild branch by continuation. Every target
background is solved from the nonlinear equations and the mass is estimated
from the large-radius solution. Schwarzschild has $M/r_h=1/2$.

The main grid spans $0\leq\hat\alpha\leq0.645$ and selects the hairy branch
for $0.88\leq p\leq1.14$, subject to that grid range. This policy restricts
the scan to an interior part of the original positive-mass branch. The
endpoint scripts supply separate grids close to the branch merger and the
small-mass limit. At $\hat\alpha=0$ the massive formulation is singular.
The scan records only the analytic Schwarzschild zero response there and
leaves the hairy coefficient blank.

Set `horizon_radius_km` in `scan_config.json` to write
$\hat\alpha\,[r_h/(\mathrm{km})]^2$ as a numerical value in
square kilometres. The optional GW comparison in the manifest uses the
extra spin-2 mass estimate from
[Kim, Kobakhidze and Picker (2021)](https://doi.org/10.1140/epjc/s10052-021-09138-0).
The comparison depends on the assumptions of that perturbative estimate and
serves only as a reference for the scan.

## Love-number normalization

The solver sets the internal massless source coefficient $a=1$ and
determines the massless response coefficient $b$. It uses the full
Schwarzschild asymptotic source and response solutions together with two
decaying massive columns. The normalizations used by these scripts are:

| Quantity | Electric quadrupole | Electric octupole |
| --- | --- | --- |
| Horizon-normalized Love number | $k_2^{$r_h$}=b/(2ap^5)$ | $k_3^{$r_h$}=b/(2ap^7)$ |
| Horizon-normalized deformability | $\lambda_{E2}/r_h^5=b/(3ap^5)$ | $\lambda_{E3}/r_h^7=b/(15ap^7)$ |
| Mass-normalized deformability | $\Lambda_{E2}=b/(3aM_{\mathrm{internal}}^5)$ | $\Lambda_{E3}=b/(15aM_{\mathrm{internal}}^7)$ |

Read `k2_horizon` or `k3_horizon` for horizon-normalized comparisons.
Factors of $M^{-5}$ or $M^{-7}$ affect the mass-normalized quantities
near a small-mass endpoint. The fixed-p mass workflow fits
$\lambda_{E2}/r_h^5$.

## Propagation and matching

The background uses Decimal Taylor propagation initialized by a
regular horizon series. Default background Taylor and horizon orders are
30 and 22. The quadrupole uses the six-dimensional first-order
Kodama–Ishibashi (KI) invariant system and the bundled regularization at
the removable photon-sphere pole. The auxiliary reference mass used for the
KI chart is retained from the archived operators. The physical mass and
Love number come from the evolving background and physical perturbation basis.

The main scan uses 90 working digits, 100-digit background arithmetic,
a perturbation horizon series of order 16, Taylor order 22, and massive
asymptotic order 28. It normally uses tidal endpoints
$36\max(1,p)$ and $40\max(1,p)$ in $\rho$ on a common background.
Matching is at $\rho=6p$, with a separate check at $8p$.
For $p=1$, numerical radii in internal units also give radii in units of
$r_h$. For other points distinguish $\rho$ from $r/r_h$.

## How to read the diagnostics

- **Matching residual** measures agreement of the two propagated solutions
  at the match. The reconstructed state is also checked against the original
  projected equations and an independent metric operator. Small equation
  residuals measure internal consistency. Finite-cutoff and numerical
  sensitivities provide separate accuracy information.
- **Tidal and background cutoffs** test different effects. Varying the tidal
  endpoint on a common background probes the endpoint approximation.
  Comparing background radii at the same tidal endpoint probes the
  sensitivity of the underlying background.
- **Matching singular values** use the homogeneous, unit-column matching
  matrix with the applied tide removed. The ratios depend on the basis and
  state coordinates. The scan validation compares the smallest singular
  value with the change in the normalized matrix under refinements. The
  resulting screen concerns resolved source-free *static* modes at sampled
  points in this sector. It does not determine dynamical stability.
- **Empirical uncertainty** is calculated separately by each workflow.
  The reference budget adds background and tidal terms to the larger of the
  summed one-factor maxima and the joint refinement shift. The scan-wide
  budget additionally uses its own matching-radius shift and cutoff-model
  test. The octupole summary reports the largest tested shift on its common
  background. Use each reported status and budget with the corresponding
  central value. These are numerical sensitivity estimates.

The archived basis files and scripts implement a static metric and curvature
response. The package does not carry out independent worldline EFT or
scattering-amplitude matching.
