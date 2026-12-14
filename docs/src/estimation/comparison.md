# Choosing an estimator

This page helps you pick between the two state estimators in PowerOptLab and
lists the differences that change results when you move a study from one to
the other. Both estimators minimize a weighted sum of squared measurement
residuals subject to exact passive network equations. They differ in which
measurements and device laws they accept, which diagnostics they return, and
how they solve the problem.

For new work, use the compiled estimator
([`compile_state_estimator`](@ref) with the dense, sparse or Ipopt solver). Use
the legacy estimator ([`solve_state_estimation`](@ref)) when you want a JuMP
model you can extend, and your measurement set has paired P/Q injections at
every non-zero-injection terminal.

## Side by side

| | Legacy WLS | Compiled constrained NLLS |
|---|---|---|
| Entry point | [`solve_state_estimation`](@ref) | [`compile_state_estimator`](@ref) and a solver |
| Problem | ``\min \sum_j (z_j-h_j(x))^2/\sigma_j^2`` in JuMP | ``\min \tfrac12\lVert r(x)\rVert^2`` subject to ``c(x)=0`` |
| Solver | Ipopt with exact Hessian | dense composite step, sparse Hachtel system, or Ipopt with a Gauss–Newton Hessian (see [Solvers and convergence](solvers.md)) |
| State | rectangular voltages at non-source terminals, plus a free injection current per measured terminal | rectangular voltages, plus branch currents where they cannot be eliminated |
| Node measurements | `:vr`, `:vi`, `:vmag`, `:pinj`, `:qinj` | `:vr`, `:vi`, `:vmag`, `:pinj`, `:qinj` |
| Branch measurements | none | `:ire`, `:iim`, `:imag`, `:pflow`, `:qflow` on lines, transformer ports and shunts; custom scalar functions |
| Exact device laws | none | `ConstantPowerDevice`, `ConstantCurrentDevice`, `ZIPDevice` |
| Source neutral | must be bonded to earth | may float or be impedance-grounded |
| Input contract | rejects loads, generators, limits and unmetered non-zero-injection phases | preflight reports unsupported models and omitted devices; no coverage requirement |
| Observability | rank on the exact-KCL tangent space at the solution | rank of ``HZ`` on the feasible tangent space, ``CZ=0`` |
| Covariance | not provided | [`selected_state_covariance`](@ref), [`derived_covariance`](@ref) |
| Time series and priors | no | [`solve_time_series_state_estimator`](@ref), [`StatePrior`](@ref) |
| Bad-data test | none | none |

## Differences that change results

These differences are easy to miss when you port a study between estimators.

**Residual sign.** The legacy result reports `residual = measured − estimated`.
The compiled evaluation reports `(predicted − measured)/σ`. A positive legacy
residual corresponds to a negative compiled residual.

**Objective scale.** The legacy `objective` is ``\sum_j r_j^2``. The compiled
solvers minimize ``\tfrac12\lVert r\rVert^2``, and the compiled diagnostics
report the chi-square statistic ``J=\lVert r\rVert^2`` without the factor
one half.

**`zero_injection` expansion.** A bare bus name expands over the phase
terminals for the legacy estimator and over all conductors, neutral included,
for the compiled estimator. Pass explicit `(bus, terminal)` tuples when you
compare the two.

**Undeclared neutrals.** The legacy estimator treats a non-source neutral that
is neither metered nor declared as zero injection, and logs a warning. The
compiled estimator leaves that injection free and reports it in
`structure.preflight` as `:undeclared_injection`. The two estimators can then
report different observable dimensions for the same measurements; the
[observability page](observability.md#Four-wire-networks-and-gauge-freedoms) shows an
example.

**Rank threshold.** The compiled diagnostics count a singular value as nonzero
when it exceeds a relative threshold that includes `rank_rtol = √eps`. The
legacy diagnostic uses only round-off floors. On a poorly scaled problem the
legacy estimator can report a direction as observed that the compiled
estimator reports as unobserved; see
[observability](observability.md#Numerical-and-topological-observability).

## Exact information and stochastic information

Equality-constrained weighted least squares is classical
([Aschmoneit et al., 1977](#References); [Abur and Expósito,
2004](#References)), and both estimators impose zero injections as hard
equations. The compiled estimator additionally accepts exact nonlinear device
laws, so it keeps three kinds of information apart:

| Kind | Where it lives | Examples |
|---|---|---|
| Network identity | compiled into `SEStructure` | admittance matrix, conductor incidence, closed-switch aliases |
| Exact equation | ``c(x)=0`` | true zero injection, an exact device law |
| Stochastic information | whitened residual ``r(x)`` | meters, forecasts, nominal loads, priors |

A reading with a very small variance is still a residual. It is not
equivalent to an equality constraint: it dominates the objective,
worsens the conditioning of ``H``, and hides an inconsistency in the data
instead of making the problem infeasible. Use an equality only for
information that is exact by construction.

## Four-wire networks

Both estimators keep explicitly modeled neutral voltages as states. The legacy
estimator attaches a free current to each measured terminal and returns it
with the opposite sign on the terminal's reference. The compiled estimator
keeps explicit currents for merged or overlapping customers and for known and
unknown devices sharing conductors. For disjoint paths it eliminates those
currents and imposes one current-sum equation for each connected return
component, so several measured phases sharing one neutral contribute one
combined balance.

Use `injection_connections` in the compiled API to keep those paths when power
telemetry drops out; by default the paths are inferred from the available P/Q
rows. Distinct customers at a merged bus keep separate powers, whose values and
variances add. Repeated readings of the same customer share its power and
combine by precision.

## Error models

The Gaussian log-likelihood is the only error model in either estimator. The
Gauss–Newton step, the Hachtel system and the covariance
``Z(Z^\top H^\top H Z)^{-1}Z^\top`` all depend on the least-squares structure.
Robust losses would need new step weights, new convergence tests and a new
uncertainty calculation in the compiled solvers. The legacy JuMP model is the
easier place to experiment: it can represent a weighted least-absolute-value
objective exactly with an epigraph, at the cost of extra variables and
inequalities. See [Likelihood, loss and priors](maximum_likelihood.md).

## The input contract

[`solve_state_estimation`](@ref) refuses a network that carries loads,
generators, inverter-based resources or operating limits, and refuses a bus
that is neither measured nor declared zero injection. A retained load would
add its injection to the estimated one, and a retained voltage limit would pin
the estimate to the limit, both while Ipopt reports `LOCALLY_SOLVED`.

[`compile_state_estimator`](@ref) runs an electrical preflight and records the
network injections and operating limits it omits. It does not require complete
injection telemetry and does not reject an underdetermined problem; the rank
diagnostics describe the information at the evaluation point. Inspect both
`structure.preflight` and [`observability_diagnostics`](@ref).

## Reading the status

A successful status from either estimator means first-order termination. It
does not mean the estimate is unique or correct.

* Legacy: check `solve_status(result).publishable`, then
  `result.observability.observable`. Voltages are `NaN` when the solve did not
  converge.
* Compiled: `:converged_unique` means feasible, stationary, and full rank of
  ``HZ`` at the returned point. `:converged_underobserved` means feasible and
  stationary but not identified. Two different points can both earn
  `:converged_unique`; the [current-magnitude page](current_magnitude.md#Two-states-that-fit-the-same-magnitudes)
  shows a mirror pair.

The full status list is on [Solvers and convergence](solvers.md#Statuses).

## Agreement between the estimators

The test suite checks agreement on specific problems; see
[Verification](verification.md). The compiled solvers are compared with each
other, with a BMOPFTools power flow recovered from exact telemetry, and with
the legacy fit on noisy phase-to-neutral measurements. Merged-customer tests
compare summed power, unequal variances, repeated readings, missing components
and row permutations against a JuMP formulation. These cases establish
agreement within their models and tolerances, not equivalence on every
network.

## Limitations shared by both

* Diagonal measurement covariance only.
* No chi-square test, largest-normalized-residual identification, or topology
  error search.
* No multistart or global search on a nonconvex problem.
* Rank and covariance use dense decompositions and are sized for small and
  medium networks. The sparse solver's step is sparse; its rank diagnostic is
  dense.

See [Literature and open questions](state_of_the_art.md) for how each of these
is handled in the literature.

## References

* Aschmoneit, F. C., Peterson, N. M., and Adrian, E. C. (1977). State
  estimation with equality constraints. *Proceedings of the 10th Power Industry
  Computer Applications Conference (PICA)*.
* Abur, A., and Expósito, A. G. (2004). *Power System State Estimation: Theory
  and Implementation.* Marcel Dekker.
  [doi:10.1201/9780203913673](https://doi.org/10.1201/9780203913673)
