# Verification

This page lists the evidence that the state estimators compute what the other
pages say they compute, and the limits of that evidence. It is written for
reviewers and for researchers who want to know which claims are tested, against
which reference, and at what tolerance. Every item names the test file that
checks it, under `test/` in the repository.

Run the whole suite with

```bash
julia --project -e 'using Pkg; Pkg.test()'
```

OpenDSSDirect and StableRNGs are declared test dependencies.

## Kinds of evidence

A test that compares two solvers sharing one evaluator cannot detect a bug in
that evaluator. The suite therefore uses four kinds of reference, in decreasing
order of independence:

| Reference | What it can detect | Example |
|---|---|---|
| External simulator | Errors in the admittance model, transformer referral, sign conventions | OpenDSS terminal voltages and currents |
| Independent circuit equations | Errors in assembly and elimination | Hand-written series Ohm's law and electrode KCL |
| Independent formulation | Errors in derivatives, step logic and stopping tests | JuMP/Ipopt with automatic differentiation of scalar equations |
| Another solver on the same evaluator | Errors in one algorithm | dense against sparse against Ipopt |

## Consistency tests

`test/state_estimation_consistency_tests.jl` uses references that do not
generate an answer from the estimator's own admittance matrix:

| Test | Independent evidence |
|---|---|
| Four-wire linear WLS | Series Ohm's law and electrode KCL give a closed-form constrained optimum and covariance. |
| Representation changes | Renaming buses, reversing a line, permuting conductors and readings, and consistent voltage and current rescaling preserve the statistical problem. |
| Noisy nonlinear fits | Legacy SI and per-unit WLS agree with all three compiled solvers on the same readings and tolerances. |
| Floating exact devices | Hand-constructed constant-current, constant-power and ZIP equilibria expose redundant KCL; inconsistent constants must remain non-publishable. |
| Gauge freedom | Solvers agree on identified voltage differences, objective and derived covariance; individual conductor voltages need not agree. |
| Three-winding transformer | An OpenDSS deck supplies voltages and winding-port currents and powers for a grounded single-phase WYE/WYE/WYE case, with excitation and anti-float shunts disabled explicitly. |
| Mixed winding connections and grounding | Hidden-emf and star-leakage equations cover WYE/DELTA/WYE, DELTA/WYE/DELTA and WYE/WYE/DELTA, both DELTA rotations, two winding orders, unbalanced loads and floating, solid and complex-electrode grounding; OpenDSS terminal equations check every phase and neutral port current, with zero and nonzero excitation. |
| Loaded 5-, 20- and 40-bus four-wire feeders | Series Ohm's law and electrode KCL generate unbalanced operating points. Noiseless fits must match conductor-voltage truth within 1e-8 V for all four solvers; noisy P, Q and magnitude fits compare states, J and degrees of freedom. |
| Nonlinear statistical calibration | See [Statistical calibration](#Statistical-calibration). |
| Fully fixed source voltages | Conflicting noisy voltage readings keep J = 13 and 2 residual degrees of freedom in the legacy estimator and all three compiled solvers. |
| Floating winding rank and covariance | A completely uninformative projected Jacobian must not turn round-off into observability; all solvers and the legacy diagnostic keep gauges, reject absolute-voltage covariance, and retain weak genuine reference information. |

For under-observed problems the tests compare predicted measurements and
identifiable derived quantities, not arbitrary gauge choices. External
component checks evaluate OpenDSS terminal equations at specified voltages, so
OpenDSS's own gauge choice does not become ground truth.

## Transformer and regulator matrix

`test/state_estimation_network_tests.jl` runs both trust-region solvers on
single-phase (including a 1.03 primary tap), wye–delta, delta–wye and
center-tap transformers, single-phase and open-delta fixed regulators, and a
network called SE-IEEE13-finite. The OpenDSS decks and their provenance notes
are under `test/`.

SE-IEEE13-finite is a modified IEEE 13-node feeder: finite winding resistance
of 0.5% per winding, regulator XHL of 1%, transformer XHL of 2%, fixed unequal
phase taps, constant-power loads, omitted line shunts, and a source at bus 650.
It keeps mixed phases, delta loads, mutual line coupling and the 4.16 kV / 480 V
transition. It does not reproduce the original IEEE operating case. The
open-delta component includes 1 kΩ phase-to-earth shunts.

OpenDSS supplies conductor voltages. Injection readings are built from the
specified load currents and those voltages, independently of the estimator's
admittance evaluator, and the OpenDSS source-terminal voltages are the fixed
boundary. Readings are redundant rectangular voltages and P/Q injections, with
exact zero-injection equations and Gaussian perturbations of one standard
deviation (seed 349). Voltage standard deviations are 0.2% of the oracle phasor
magnitude; power standard deviations are 1% of apparent injection with a
10 W/var floor.

| Check | Acceptance |
|---|---|
| Voltage component error, clean data | 0.2% of the oracle phasor magnitude (100 V floor) |
| Voltage component error, noisy data | 0.6% of the same scale |
| Objective, compiled against JuMP | `atol = rtol = 1e-5` |
| Fitted state, compiled against JuMP | 0.01 V |
| Status | `:converged_unique`, exact equations satisfied, finite selected covariance |

These are regression acceptance criteria, not confidence bounds. The JuMP check
differentiates the scalar equations independently but shares the compiled
electrical matrices; OpenDSS is the independent physical model.

## Unit and regression suites

| File | What it checks |
|---|---|
| `constrained_state_estimation_tests.jl` | Finite-difference Jacobians on loaded four-wire feeders with complex and mutual impedance at both line ends; an analytic noisy reactive-power optimum; conflicting exact constraints; square rank deficiency; negative-curvature rejection; identifiable covariance; Monte Carlo variance of a linear estimate |
| `state_estimation_regression_tests.jl` | Merged source and measurement aliases; noisy customer injections with exact neutral return; shared and earth returns; compiled solvers against legacy JuMP/Ipopt; angle-aware current starts in SI and per unit |
| `state_estimation_quality_tests.jl` | Snapshot identities, device topology validation, named grounded returns, explicit zero source neutrals, solver-option validation, continuation stages against physical estimates |
| `state_estimation_injection_tests.jl` | Summed merged-customer powers with unequal variances, repeated and missing channels, aggregate-equivalent voltage covariance, return-reference order independence, grounded-neutral line telemetry, time-series request counts |
| `state_estimation_compatibility_tests.jl` | Every measurement type, with finite-difference derivatives and agreement across all three solvers |
| `state_estimation_solver_regression_tests.jl` | Stopping-test and time-series defects found in review (below) |
| `state_estimation_documentation_tests.jl` | Every number quoted on the [observability](observability.md) and [current-magnitude](current_magnitude.md) pages |

The solver regression file includes two cases worth reading as examples of what
the stopping test must not do:

- **One precise meter elsewhere.** A two-section feeder has a voltage reading
  with ``\sigma = 10^{-4}`` V at one bus and ``\sigma = 100`` V at the other,
  started 99 V from the truth at the second bus. A stationarity test scaled by
  the largest Jacobian entry would accept the start; the test on
  [Solvers and convergence](solvers.md#Stopping-tests) does not, and all three
  solvers must reach the truth within 1 mV with status `:converged_unique`.
- **Time-series prior on an unobserved entry.** When snapshot ``t-1`` is
  under-observed, its unidentified entries must not become a confident prior
  for snapshot ``t``. The test checks `series.priors[t]` and that
  `set_state_prior!` with that prior reproduces the snapshot's diagnostics.

## Statistical calibration

`test/state_estimation_review_tests.jl` draws 500 noise realizations
(StableRNG seed 8941) for one low-noise nonlinear circuit with unequal
variances, repeated readings and merged customers, solved from the true state.
It compares three sample statistics with their predictions under the local
Gaussian model:

| Statistic | Prediction | Recorded value | Acceptance |
|---|---|---|---|
| Mean of ``J`` | 3 (degrees of freedom) | 2.85 | within 0.5, about 4.6 standard errors |
| Mean whitened voltage error ``e^\top \Sigma^{-1} e`` | 2 | 1.87 | within ``4 \cdot 2/\sqrt{500} \approx 0.36`` |
| Relative Frobenius error of the sample covariance | 0 | 7.1% | reported, not asserted |

The recorded values are from the run made for this page. Ten of the draws are
also solved with the explicit-current formulation and all three solvers, which
must agree with the profiled formulation on state, ``J`` and degrees of freedom.

``J`` includes measurement and prior residuals; `solve_diagnostics` reports
the two parts separately. In the optional voltage-profile formulation, fitted
customer powers are nuisance parameters and are subtracted from the degrees of
freedom. In the current formulation their directions already enter the rank of
``HZ`` and are not subtracted again. A chi-square reading of ``J`` is local and
asymptotic and requires independent Gaussian errors, a correct physical model
and independent prior information. A previous estimate used as a prior reuses
earlier data and is not independent.

## Documentation numbers

`test/state_estimation_documentation_tests.jl` rebuilds each example on the
[observability](observability.md) and [current-magnitude](current_magnitude.md)
pages and asserts every number those pages quote, to the printed precision. A
change in the estimator that moves a documented number fails this test before
the page drifts. The two computed figures on the current-magnitude page are
produced by `docs/scripts/generate_state_estimation_figures.jl`.

## Performance measurements

Run `julia --project=. scripts/benchmark_compiled_state_estimation.jl` to
reproduce allocation measurements for a sparse chain. With Julia 1.12.6, 12 BLAS
threads and compilation excluded, the September 2026 run gave:

| States | Residual evaluation allocated | Residual Jacobian allocated |
|---:|---:|---:|
| 100 | 28 kB | 115 kB |
| 400 | 105 kB | 457 kB |
| 1,600 | 420 kB | 1,969 kB |

A complete sparse solve still runs dense rank and null-space diagnostics: an
exact 1,600-state warm start allocated about 196 MB. No real-time or
large-feeder performance claim follows from these synthetic measurements.

## What the evidence does not establish

- Coverage of operational feeders, sparse field telemetry, correlated
  forecasts, unknown taps, switching hypotheses or automatic regulator control.
- Calibration beyond the one 500-draw circuit, or any bad-data performance.
- Global uniqueness of a nonlinear fit. Agreement between solvers shows they
  reach the same local point.
- Scalability beyond 40 downstream buses.

[Literature and open questions](state_of_the_art.md) lists the work that would
close these gaps.
