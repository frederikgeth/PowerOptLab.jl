# Solvers and convergence

This page explains how the three solvers of the compiled estimator compute a
step, when they stop, and what each returned status means. It is for readers
who need to judge a result's numerical quality or compare the algorithms. The
notation (``r``, ``c``, ``H``, ``C``, ``Z``) is defined in
[the estimation problem](formulation.md).

All three solvers use the same compiled residuals, constraints and first
derivatives. They differ only in how they compute a step, so on a well-posed
problem they reach the same stationary point; the
[verification page](verification.md) lists the cases where this is tested.

| Solver | Step | Linear algebra | Suited to |
|:--|:--|:--|:--|
| `solve_compiled_state_estimator` | composite (normal + tangential) trust-region step | dense SVD | small cases and checking the others |
| `solve_sparse_state_estimator` | Gauss–Newton step from the Hachtel augmented system | sparse QR | larger feeders |
| `solve_ipopt_state_estimator` | interior-point Newton step with a Gauss–Newton Hessian | Ipopt's sparse ``LDL^\top`` | comparison with a general NLP solver |

## The Gauss–Newton model

Every solver approximates the objective near the current point ``x`` by
linearizing the residual: ``r(x+p) \approx r + Hp``. The quadratic model
``\tfrac12\lVert r + Hp\rVert^2`` has Hessian ``H^\top H``, which omits the
term ``\sum_i r_i \nabla^2 r_i``. That term is small when residuals are small
or nearly linear, which is why Gauss–Newton methods converge fast on
consistent data and more slowly on badly fitting data. The constraints are
linearized as ``c + Cp = 0``.

## Dense composite-step solver

`solve_compiled_state_estimator` is a trust-region sequential quadratic
programming method of the Byrd–Omojokun type. Each iteration splits the step
``p = n + t`` into two parts:

1. A normal step ``n`` reduces the constraint violation: the minimum-norm
   least-squares solution of ``Cn = -c``, limited to a fraction
   `normal_fraction` of the trust radius.
2. A tangential step ``t = Zq`` reduces the Gauss–Newton model without undoing
   the normal step: ``q`` minimizes ``\lVert r + Hn + HZq\rVert``, limited to the
   remaining radius.

The step is accepted when the actual reduction of the exact-penalty merit
function

```math
\phi(x) = \tfrac12\lVert r(x)\rVert^2 + \mu\,\max\bigl(\lVert c(x)\rVert - c_{\mathrm{tol}},\,0\bigr)
```

is at least `acceptance_threshold` times the reduction the model predicts.
The penalty ``\mu`` grows whenever a step that improves feasibility would
otherwise be predicted to increase ``\phi``. The deadband ``c_{\mathrm{tol}}``
stops round-off in an already feasible KCL equation from vetoing a final
objective improvement. A rejected step is retried once with a second-order
correction for constraint curvature before the radius shrinks.

The trust region is measured in local voltage units: each voltage component
is divided by the load-free voltage level of its bus (at least 1 V), so a
step of one unit is one nominal voltage on every voltage level.

## Sparse Hachtel solver

`solve_sparse_state_estimator` computes the equality-constrained Gauss–Newton
step from the augmented system

```math
\begin{bmatrix} I & H & 0 \\ H^\top & -\gamma I & C^\top \\ 0 & C & 0 \end{bmatrix}
\begin{bmatrix} w \\ p \\ \lambda \end{bmatrix}
=
\begin{bmatrix} -r \\ 0 \\ -c \end{bmatrix},
```

in the scaled variables of the trust region. Eliminating ``w = -r - Hp``
gives ``(H^\top H + \gamma I)\,p = -H^\top r + C^\top \lambda`` with ``Cp = -c``:
the Karush–Kuhn–Tucker conditions of the linearized problem. The small damping
``\gamma`` (`damping=1e-10`) selects a stable step when ``HZ`` is rank
deficient. Solving the augmented system with sparse QR avoids forming
``H^\top H``, whose condition number is the square of that of ``H``. This is
Hachtel's augmented-matrix method as applied to state estimation by Gjelsvik,
Aam and Holten (1985). The step is truncated to the trust radius and accepted
with the same merit test as the dense solver; there is no second-order
correction. The multipliers ``\lambda`` are returned as
`constraint_multipliers`.

## Ipopt

`solve_ipopt_state_estimator` passes the compiled residuals and constraints to
Ipopt, a primal-dual interior-point method with a filter line search, through
the MathOptInterface nonlinear evaluator. It supplies sparse first derivatives
and ``H^\top H`` as the Hessian of the Lagrangian, so it is also a
Gauss–Newton method; constraint curvature from exact device laws is omitted.
Before solving, it removes KCL equations that are exactly implied by others,
which happens on floating networks, after proving the dependency from the
affine coefficients; the final checks use every original equation. The
returned point is checked with the same feasibility, stationarity, rank and
curvature tests as the other solvers, whatever Ipopt's own termination
status, which `solve_diagnostics` reports separately.

## Stopping tests

A solver reports convergence only when both of these hold:

- **Feasibility.** ``\lVert c\rVert \le \max(\texttt{constraint\_tolerance},\;
  \texttt{constraint\_rtol}\cdot s_I)``, where ``s_I`` is the largest
  admittance entry times the largest source voltage, in amperes. The relative
  term matters on high-voltage networks, where round-off in ``YV`` alone
  exceeds a fixed tolerance in amperes. Defaults are `1e-8` A and `1e-11`.
- **Stationarity.** Let ``B = HZ``. The Gauss–Newton change of the whitened
  residual that a feasible step could still make is ``d = B B^{+} r``, and it
  predicts an objective reduction ``\lVert d\rVert^2/2``. The test is
  ``\lVert d\rVert / \max(1, \lVert r\rVert) \le \texttt{optimality\_tolerance}``,
  default `1e-6`, floored at ``\sqrt{8\varepsilon}`` because a smaller
  reduction is not resolvable in double precision. For a large residual the
  quantity is the cosine of the angle between ``r`` and the range of ``HZ``.
  It does not depend on the choice of tangent basis, and one very precise
  reading does not loosen it for the other directions.

One further rule ends a solve that cannot make measurable progress: if
the trust region collapses at a feasible point while the model predicts a
relative objective reduction below ``\sqrt{\varepsilon}``, the solver reports
convergence rather than a stall. A collapse with a larger predicted reduction
is reported as `:trust_region_stalled`.

At a converged point, a solver with nonlinear residuals or constraints and a
nonzero residual also checks the curvature of the Lagrangian on the tangent
space, by finite differences of its gradient: exactly up to 64 tangent
dimensions, and with 40 Lanczos steps above that. Detected negative curvature
returns `:stationary_not_minimum`. Not finding it is not a proof of a local
minimum.

## Statuses

`solve_status(result).publishable` is true only for the first two rows.

| Status | Meaning |
|:--|:--|
| `:converged_unique` | Feasible and stationary, and ``HZ`` has full column rank at the returned point. The point is locally identified; it is not necessarily the global minimum, and another point may fit equally well. |
| `:converged_underobserved` | Feasible and stationary, but some tangent directions are not determined by the readings. Read [observability](observability.md) before using it. |
| `:converged_regularized` | A continuation stage with ``\alpha<1`` converged on the internal regularized device law. Not an estimate of the physical network. |
| `:stationary_not_minimum` | Stationary with detected negative curvature: a saddle or maximum. |
| `:curvature_check_failed` | The curvature check could not evaluate a nearby point (device domain or derivative). |
| `:undefined_derivative` | A `:vmag` or `:imag` row is exactly zero, where the magnitude has no derivative. See [current-magnitude measurements](current_magnitude.md). |
| `:invalid_initial_domain`, `:invalid_final_domain` | A constant-power device voltage is below `voltage_min_model` at the start or at Ipopt's final point. |
| `:constraint_not_satisfied` | The iteration limit was reached before the exact equations were satisfied. This does not prove that they are inconsistent. |
| `:constraint_restoration_failed` | Steps to restore feasibility were repeatedly rejected. Inconsistent exact equations are a common cause. |
| `:trust_region_stalled` | The trust region collapsed at a feasible point that is not stationary. |
| `:max_iterations` | The iteration limit was reached at a feasible point that is not stationary. |
| `:optimality_not_satisfied` | Ipopt returned a feasible point that fails the stationarity test. |
| `:numerical_failure`, `:optimizer_failed` | The sparse factorization failed, or Ipopt returned no primal point. |

Two driver statuses wrap these. `solve_with_continuation` returns
`:power_flow_initialization_failed` when any stage fails; the stage results
carry the cause. `solve_time_series_state_estimator` returns
`:time_series_stalled` at the first failed snapshot and publishes no later
snapshot.

## Continuation for exact constant-power devices

A constant-power law ``I = \overline{S/V}`` is singular at zero voltage, which a
load-free start does not avoid at every node. `solve_with_continuation` solves
a sequence of models with the law

```math
I_\alpha = \alpha\,\overline{S/V} + (1-\alpha)\,\frac{\overline{S}\,V}{\lvert V\rvert^2 + v_{\mathrm{reg}}^2},
```

for increasing ``\alpha`` that must end at one, each starting from the previous
solution. The default ``v_{\mathrm{reg}}`` is the largest nominal conductor
voltage, so the ``\alpha=0`` stage is a lightly loaded network that is defined
at zero volts. Only the final ``\alpha=1`` stage can be publishable.

## Settings that change results

- `rank_rtol` (default ``\sqrt{\varepsilon}\approx 1.5\times10^{-8}``) is the
  relative singular-value threshold below which a direction counts as
  unobserved, in the step, the status and the covariance. It is relative to
  the largest singular value of ``HZ``, so it compares the weakest direction
  with the best-measured one. Adding a far more precise meter elsewhere can
  therefore turn a weakly measured direction from observed into unobserved,
  once the ratio of their whitened sensitivities passes about ``10^8``. The
  [legacy WLS diagnostic](../problems/state_estimation.md) has no such relative
  threshold and uses round-off floors only, so the two estimators can classify
  an extremely weak direction differently.
- `initial_radius` and `max_radius` are in nominal-voltage units. A small
  initial radius is safer for magnitude-only readings, whose
  [mirror solutions](current_magnitude.md) a long first step can jump
  between.
- `magnitude_epsilon` and `current_epsilon` smooth magnitudes at zero. They
  change the model, not only the numerics.

## Scope of the evidence

The solvers are tested on feeders of 5 to 40 buses and on component
transformer decks (see [verification evidence](verification.md)). Rank,
null-space, covariance and curvature computations use dense SVDs, so their
cost grows with the cube of the tangent dimension. No claim about large
networks or real-time use follows from these tests.

## References

- Omojokun, E. O., *Trust region algorithms for optimization with nonlinear
  equality and inequality constraints*, PhD thesis, University of Colorado,
  Boulder, 1989.
- Nocedal, J. and Wright, S. J., *Numerical Optimization*, 2nd ed., Springer,
  2006, chapter 10 (least squares) and chapter 18 (trust-region SQP).
  DOI: 10.1007/978-0-387-40065-5.
- Gjelsvik, A., Aam, S. and Holten, L., "Hachtel's augmented matrix method — a
  rapid method improving numerical stability in power system static state
  estimation", *IEEE Trans. Power Apparatus and Systems*,
  PAS-104(11):2987–2993, Nov. 1985. DOI: 10.1109/TPAS.1985.318939.
- Holten, L., Gjelsvik, A., Aam, S., Wu, F. F. and Liu, W.-H. E., "Comparison of
  different methods for state estimation", *IEEE Trans. Power Systems*,
  3(4):1798–1806, Nov. 1988. DOI: 10.1109/59.192998.
- Wächter, A. and Biegler, L. T., "On the implementation of an interior-point
  filter line-search algorithm for large-scale nonlinear programming",
  *Mathematical Programming*, 106(1):25–57, 2006.
  DOI: 10.1007/s10107-004-0559-y.
