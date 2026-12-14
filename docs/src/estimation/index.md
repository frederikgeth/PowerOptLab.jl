# State estimation

These pages are for researchers and engineers who want to estimate the
conductor voltages of a distribution network, including ungrounded neutrals,
from a limited and noisy set of readings. After reading them you can set up an
estimate, judge whether the readings determine it, and report its local
uncertainty. Both estimators are research prototypes: they are tested on
synthetic feeders and component decks, not validated on field data.

## The problem in one paragraph

State estimation combines a network model with measurements to infer the
network's operating state. Distribution networks have few real-time meters,
so an estimate usually mixes a handful of accurate readings with smart-meter
data and load forecasts of uneven quality. PowerOptLab poses the estimate as
the state that best explains the readings, weighted by their standard
deviations, while satisfying Kirchhoff's laws exactly:

```math
\min_x \tfrac12 \lVert r(x) \rVert_2^2
\quad\text{subject to}\quad c(x) = 0 ,
```

where ``r`` holds the whitened measurement residuals and ``c`` the exact
network equations. [The estimation problem](formulation.md) defines every
symbol.

![Workflow of the compiled estimator: compile the network once, solve each snapshot, then read status, observability, residuals and uncertainty in that order.](../assets/estimation/workflow.svg)

## Two estimators

| | [Compiled estimator](../problems/constrained_state_estimation.md) | [Legacy WLS](../problems/state_estimation.md) |
|---|---|---|
| Entry point | `compile_state_estimator`, then a solver | `solve_state_estimation(net, measurements)` |
| Solvers | dense composite step, sparse Hachtel, Ipopt | Ipopt through a JuMP model |
| Readings | node, line, transformer, shunt, net-injection, user functions | node voltages and customer P/Q only |
| Exact device laws | constant power, constant current, ZIP | none |
| Uncertainty | local covariance of any derived quantity | none |
| Use it for | new work | a JuMP model you want to extend, such as a non-Gaussian loss |

Both report ``J=\sum_i r_i^2`` through `solve_diagnostics`.
[Choosing an estimator](comparison.md) compares them in detail.

## Reading order

1. [Worked study on a four-wire feeder](../tutorials/constrained_nlls_state_estimation.md)
   (tutorial): estimate a displaced neutral, then remove readings and see
   what stays observable. Its code runs in CI.
2. [The estimation problem](formulation.md): state, measurement functions,
   exact equations, covariance and degrees of freedom.
3. [Observability and under-observed estimates](observability.md): which
   directions the readings determine, how well, and what to report when they
   do not.
4. [Current-magnitude measurements](current_magnitude.md): why ampere readings
   can be ill-conditioned or ambiguous, with the remedies.
5. [Likelihood, loss, and priors](maximum_likelihood.md): when the estimate is
   a maximum-likelihood or maximum a posteriori estimate, and which error
   models each estimator can represent.
6. [Solvers and convergence](solvers.md): the three algorithms, their stopping
   tests and every status they return.

Reference pages: [compiled estimator](../problems/constrained_state_estimation.md),
[legacy WLS](../problems/state_estimation.md),
[measurement and electrical compatibility](compatibility.md),
[verification evidence](verification.md) and the
[API](../api/state_estimation.md). [Literature and open questions](state_of_the_art.md)
places the work in the state-estimation literature.

## Assumptions behind every estimate

An estimate can converge and still be wrong if one of these assumptions
fails. None of them is checked by the solver.

- **Independent reading errors with known standard deviations.** Each
  residual is divided by its `sigma`, and errors are assumed uncorrelated. With
  zero-mean Gaussian errors the objective is the negative log-likelihood; under
  other errors it remains a weighted least-squares fit, but the covariance and
  the ``\chi^2`` interpretation of ``J`` need separate justification. Load
  forecasts derived from a common allocation are correlated in practice, which
  makes the estimate look more certain than it is.
- **Exact topology and parameters.** Switch states, impedances and taps are
  inputs. A wrong one produces large residuals or is absorbed into the
  estimated voltages. [Parameter calibration](../problems/parameter_estimation.md)
  and [inverse Carson reconstruction](../problems/inverse_carson.md) address
  parts of this separately.
- **A local solution.** The problem is nonconvex, and the solvers return a
  stationary point. A converged status is not a uniqueness claim:
  [current-magnitude measurements](current_magnitude.md) shows two states that
  fit the same readings exactly.
- **Weights that match the evidence.** Giving a forecast the standard
  deviation of a calibrated meter overstates its information and hides
  conflicts with real readings.

## Further work

Neither estimator detects or identifies bad data, models correlated errors,
tests topology hypotheses or searches for multiple solutions.
[Literature and open questions](state_of_the_art.md) relates each gap to the
methods in the literature.
