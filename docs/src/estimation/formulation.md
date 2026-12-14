# The estimation problem

This page states the mathematical problem that the compiled state estimator
solves, with every symbol defined. It is written for two readers: power
engineers who know distribution networks but may be new to constrained
least squares, and optimization researchers who know least squares but may be
new to four-wire network models. Read it before the
[observability](observability.md) and [solver](solvers.md) pages, which build
on its notation. The [legacy WLS estimator](../problems/state_estimation.md)
solves the same problem through a different model; the
[comparison](comparison.md) lists where they differ.

![Workflow of the compiled estimator: compile the network once, solve each snapshot, then read status, observability, residuals and uncertainty in that order.](../assets/estimation/workflow.svg)

## Terms used on these pages

| Term | Meaning |
|:--|:--|
| Conductor, terminal | One wire at a bus, named by `(bus, terminal)`, for example `("load", "n")` for a neutral. |
| Four-wire network | Three phase conductors and a neutral are modeled explicitly. The neutral voltage is a state unless the data declare it perfectly grounded. |
| Ybus | The nodal admittance matrix ``Y`` of the passive network: lines, transformers and shunts, without loads or generators. |
| KCL | Kirchhoff's current law: the currents leaving a conductor node sum to zero. |
| Zero injection | A conductor with nothing attached, so its KCL holds with no external current. |
| Pseudo-measurement | A forecast or allocated load used as if it were a reading, with a large standard deviation. |
| Whitening | Dividing each residual by its standard deviation, so that every row is dimensionless and has unit variance under the error model. |
| Tangent space | The directions in which the state can move, to first order, without violating the exact equations. |
| Observable | The measurements determine the state, locally, in every tangent direction. |
| Gauge freedom | A change of the state that no equation and no measurement can detect, such as a common shift of a floating neutral system. |

## State

The state ``x`` holds the real and imaginary parts of every free conductor
voltage, measured from earth, in volts:

```math
x = \begin{bmatrix} \operatorname{Re} V_{\mathrm{free}} \\ \operatorname{Im} V_{\mathrm{free}} \end{bmatrix}
\in \mathbb{R}^{2n}.
```

A conductor is free unless a voltage source fixes its phasor or the data
declare it perfectly grounded (``V=0``). An ungrounded neutral is therefore a
state, not an assumption. Conductors joined by a closed switch, or by a line
whose impedance is below the exporter's alias threshold, share one entry.
When a customer path needs its own current, ``x`` also holds the real and
imaginary parts of that current, in amperes, after the voltages;
`injection_state_indices` returns their positions.

## Network equations

The passive network relates the current that each conductor node sends into
lines, transformers and shunts to the node voltages:

```math
I = Y V,
```

where ``V`` stacks free and fixed conductor voltages and ``Y`` is the SI
admittance matrix that BMOPFTools assembles. Kirchhoff's current law at a
free node ``k`` then reads

```math
(Y V)_k + I^{\mathrm{dev}}_k(V) - (A\,I^{\mathrm{cust}})_k = 0,
```

with three kinds of current:

- ``I^{\mathrm{dev}}_k`` is the current drawn by an exact device law (constant
  power, constant current or ZIP), positive into the device.
- ``I^{\mathrm{cust}}`` are unknown customer currents, positive into the
  network, and ``A`` is their incidence: ``+1`` at the customer's terminal and
  ``-1`` at its return terminal.
- Everything else at the node is zero.

Only some of these equations are imposed exactly. A conductor declared
`zero_injection` has no customer current, so its equation constrains the
voltages. A customer between a phase and an ungrounded neutral adds an unknown
current that balances the phase equation, but the sum of its phase and neutral
equations is still exact: whatever enters at the phase leaves at the neutral.
The compiled estimator either keeps ``I^{\mathrm{cust}}`` as states or
eliminates them and imposes those summed equations directly
(`formulation=:current` or `:voltage`; `:auto` chooses). Together these exact
equations are written

```math
c(x) = 0, \qquad c:\mathbb{R}^{N}\to\mathbb{R}^{q},
```

in amperes. They are linear in ``x`` for passive networks and nonlinear only
through exact device laws.

## Measurement functions

Each reading ``z_i`` has a standard deviation ``\sigma_i`` and a measurement
function ``h_i(x)``. Write ``U = V_t - V_{\mathrm{ref}}`` for the voltage of
terminal ``t`` against the reading's reference terminal (a neutral, another
phase, or earth when `reference=nothing`).

| Reading | Function ``h_i(x)`` | Unit |
|:--|:--|:--|
| `:vr`, `:vi` | ``\operatorname{Re} U``, ``\operatorname{Im} U`` | V |
| `:vmag` | ``\lvert U\rvert``, or ``\sqrt{\lvert U\rvert^2+\epsilon^2}`` with `magnitude_epsilon` | V |
| `:pinj`, `:qinj` | ``\operatorname{Re}``, ``\operatorname{Im}`` of ``U\,\overline{I^{\mathrm{cust}}}``, injection into the network | W, var |
| Branch `:ire`, `:iim`, `:imag` | components or magnitude of ``(Y^{\mathrm{prim}} V)_j``, current entering the element | A |
| Branch `:pflow`, `:qflow` | ``\operatorname{Re}``, ``\operatorname{Im}`` of ``U\,\overline{(Y^{\mathrm{prim}} V)_j}`` | W, var |
| `FunctionalMeasurement` | a user function of selected conductor voltages | user |

``Y^{\mathrm{prim}}`` is the primitive admittance of one line, transformer or
shunt, taken from the same BMOPFTools primitives as ``Y``. The
[compatibility page](compatibility.md) lists every measurement type and its
sign convention.

The whitened residual of reading ``i`` is

```math
r_i(x) = \frac{h_i(x) - z_i}{\sigma_i},
```

and a state prior adds rows ``(x_j - \mu_j)/s_j`` for selected state entries
``j`` with prior mean ``\mu_j`` and standard deviation ``s_j``.

## The optimization problem

The estimate solves an equality-constrained nonlinear least-squares problem:

```math
\hat x \in \arg\min_{x}\; \tfrac12 \lVert r(x)\rVert_2^2
\qquad\text{subject to}\qquad c(x) = 0 .
```

Uncertain information enters ``r``; physics known without uncertainty enters
``c``. A reading with a very small ``\sigma`` is still a residual: it can be
outweighed, and it makes the problem badly scaled. An exact equation cannot be
outweighed, and a conflict between exact equations makes the problem
infeasible, which the solvers report.

| Information | Where it goes | Examples |
|:--|:--|:--|
| Network identity | compiled into `SEStructure` | ``Y``, conductor incidence, closed-switch aliases |
| Exact equation | ``c(x)=0`` | true zero injection, an exact device law |
| Uncertain information | whitened residual ``r(x)`` | meters, forecasts, nominal loads, state priors |

Write ``H = \partial r/\partial x`` for the whitened residual Jacobian and
``C = \partial c/\partial x`` for the constraint Jacobian. A local solution
satisfies the first-order (Karush–Kuhn–Tucker) conditions

```math
H^\top r + C^\top \lambda = 0, \qquad c = 0,
```

with multipliers ``\lambda`` in units of the residual per ampere. Let ``Z``
be an orthonormal basis of the null space of ``C``. Then the first condition
is equivalent to ``Z^\top H^\top r = 0``: the residual has no component that a
feasible step could reduce. The problem is nonconvex whenever a measurement
function is nonlinear (magnitudes and powers are), so these conditions
identify a stationary point, not a global minimum. The solvers also reject a
stationary point with detected negative curvature on the tangent space.

## Statistical meaning

If the reading errors are independent, zero mean and Gaussian with the stated
``\sigma_i``, the objective is the negative log-likelihood up to a constant,
and ``\hat x`` is a constrained maximum-likelihood estimate. With a state
prior it is a maximum a posteriori estimate.
[Likelihood, loss, and priors](maximum_likelihood.md) gives the derivation and
what changes under other error models.

Linearizing at ``\hat x`` gives the local (Gauss–Newton) covariance of the
estimate on the feasible tangent space:

```math
\operatorname{Cov}(\hat x) \approx Z\,(Z^\top H^\top H Z)^{-1} Z^\top ,
```

in squared volts, because ``H`` is already whitened. For a derived quantity
``g(x)`` with gradient ``G``, the variance is ``G \operatorname{Cov}(\hat x)
G^\top``. This is what `selected_state_covariance` and `derived_covariance`
return. When ``HZ`` has rank-deficient directions, the routines return a
covariance only for quantities whose gradient is orthogonal to every
unobservable direction, and throw otherwise. The covariance includes the
information in any prior rows present in `SEParameters`.

The minimized objective is reported as

```math
J = \sum_i r_i(\hat x)^2,
```

without the factor one half. Under the linearized Gaussian model, ``J`` has
approximately a ``\chi^2`` distribution with

```math
\mathrm{dof} = m - \operatorname{rank}(HZ) - n_{\mathrm{nuisance}}
```

degrees of freedom, where ``m`` counts residual rows (measurements and prior
rows) and ``n_{\mathrm{nuisance}}`` counts individual customer powers that the
optional voltage formulation profiles out. `solve_diagnostics` reports ``J``,
its measurement and prior parts, and `dof`. Neither estimator runs a
``\chi^2`` test or bad-data identification; [observability](observability.md)
shows the residual covariance such tests would need.

## Observability

The measurements identify the state locally when ``HZ`` has full column
rank: every feasible direction changes some residual. The smallest singular
value of ``HZ`` is the inverse of the largest local standard deviation, so it
measures how well, not only whether, the state is determined.
[Observability and under-observed estimates](observability.md) develops this,
with worked examples.

![Exact equations fix the directions normal to their surface; measurements must determine the rest. Observability is the rank of H restricted to the tangent space.](../assets/estimation/tangent-space.svg)

## Domain of the model

The model is a single-frequency, steady-state phasor model of a passive
network with known topology, impedances and fixed transformer taps. It does
not estimate parameters or switch states; see
[parameter calibration](../problems/parameter_estimation.md) for shared line
lengths and taps. Ideal transformers, automatic tap control and voltage
sources with a floating common mode are outside the compiled model; the
[compatibility page](compatibility.md) lists the electrical contract.

## References

- Schweppe, F. C. and Wildes, J., "Power system static-state estimation,
  Part I: Exact model", *IEEE Trans. Power Apparatus and Systems*,
  PAS-89(1):120–125, Jan. 1970. DOI: 10.1109/TPAS.1970.292678.
- Abur, A. and Gómez Expósito, A., *Power System State Estimation: Theory and
  Implementation*, Marcel Dekker, 2004. DOI: 10.1201/9780203913673.
- Nocedal, J. and Wright, S. J., *Numerical Optimization*, 2nd ed., Springer,
  2006, chapters 10 (least squares) and 18 (sequential quadratic programming).
  DOI: 10.1007/978-0-387-40065-5.
- Seber, G. A. F. and Wild, C. J., *Nonlinear Regression*, Wiley, 1989,
  for the asymptotic covariance and ``\chi^2`` properties of nonlinear least
  squares. DOI: 10.1002/0471725315.
- Ciric, R. M., Feltrin, A. P. and Ochoa, L. F., "Power flow in four-wire
  distribution networks — general approach", *IEEE Trans. Power Systems*,
  18(4):1283–1290, Nov. 2003. DOI: 10.1109/TPWRS.2003.818597.
- Claeys, S., Geth, F. and Deconinck, G., "Optimal power flow in four-wire
  distribution networks: Formulation and benchmarking", *Electric Power
  Systems Research*, 213:108522, Dec. 2022. DOI: 10.1016/j.epsr.2022.108522.
