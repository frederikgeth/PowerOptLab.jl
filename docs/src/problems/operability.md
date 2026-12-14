# Post-OPF voltage operability

> **Kind:** Problem specification · **Maturity:** research prototype ·
> **Direction:** forward · **Temporal:** single-snapshot

This page is for a researcher who has a solved voltage profile, from a power
flow or an optimal power flow (OPF), and needs to say what that solution is
worth. It explains which questions [`check_opf_operability`](@ref) and the
continuation functions answer, the equations behind each answer, and where
the answers stop. To run the checks, start with the
[worked study](../tutorials/post_opf_operability_study.md). To look up an
option or a result field, use the
[operability reference](operability_reference.md).

"Operability" is this package's working term, not a standard one. A solved
point is called operable, for a declared model, when five separate claims
hold:

1. the voltages satisfy the network equations;
2. they respect the declared voltage and unbalance limits;
3. the equilibrium is regular, so the equations determine it locally;
4. it is the solution connected to the energized no-load network, not one of
   the other solutions of the same equations; and
5. it keeps a known margin along a declared loading direction.

The package reports these claims one by one and never merges them into a
single stability verdict. All of them are static. In the classification of
power system stability they concern the steady-state side of voltage
stability; they do not address the dynamic response to a disturbance
([Kundur et al., 2004](@ref operability-references);
[Hatziargyriou et al., 2021](@ref operability-references)).

## Why a converged solution is not enough

Two communities meet on this page, and each brings a part of the answer.

**From power engineering.** The power-flow equations are nonlinear and
usually have more than one solution. For a load supplied through an
impedance, the load voltage plotted against load power is the P–V or nose
curve of Figure 1. Below the maximum power there are two solutions. They
merge at the nose, a **fold** (saddle-node bifurcation), which is the static
model of voltage collapse
([Dobson and Chiang, 1989](@ref operability-references)). The Jacobian of the
equations is singular there
([Sauer and Pai, 1990](@ref operability-references)). Feeders are operated on
the high-voltage side. On the low-voltage side, the same power is drawn at a
large current.

![Load voltage against load power for a two-terminal feeder: the high- and low-voltage branches meet at the fold, a traced continuation path lies on the closed-form curve, and three audited points are marked](../assets/studies/operability-nose-curve.svg)

*Figure 1. The nose curve of the feeder in the
[worked study](../tutorials/post_opf_operability_study.md): a 230 V source, a
0.1 Ω loop and a constant-power load. The data come from the executed study
and the gray line is the closed form
``U^2 - EU + RP = 0``.*

**From optimization.** An OPF solver returns a point that satisfies its own
optimality conditions for its own model. Three gaps separate that from an
operating point.

- The model may be a relaxation or an approximation of the AC equations, and
  then its solution need not satisfy them
  ([Molzahn and Hiskens, 2019](@ref operability-references);
  [Venzke et al., 2020](@ref operability-references)).
- An exact nonconvex model can be satisfied by either branch of Figure 1. A
  local solver converges to whichever solution its starting point and its
  bounds lead to. Voltage bounds usually exclude the low branch, and the
  check here does not rely on that.
- Convergence is a statement about the Karush–Kuhn–Tucker (KKT) system of
  the optimization. The KKT matrix is not the power-flow Jacobian, and a
  regular KKT point says nothing about how close the network is to the fold.

The audit therefore starts from the voltages alone and evaluates them against
network equations assembled independently of the solve. The setting is the
unbalanced four-wire model of
[Claeys et al. (2022)](@ref operability-references), in which the neutral is
a conductor with its own voltage. Neutral displacement and unbalance are part
of the equilibrium, and a balanced single-phase equivalent would hide them.

## What is audited

The audited model is an AC network with prescribed voltage sources and static
loads. It is assembled from the admittance matrix and the load currents that
`BMOPFTools.ybus_linearized` provides.

| In scope | Out of scope: the result is `:not_applicable` |
|:--|:--|
| Voltage sources, with every terminal of a source bus held fixed | Networks with a `generator` or `ibr` entry |
| Lines, and transformers with a finite admittance model | Ideal or zero-leakage transformers that need extra current unknowns |
| Loads following a constant-power, constant-current, constant-impedance, ZIP (a weighted sum of the first three) or exponential law | Other load laws |
| Wye, single-phase and delta load connections | Other load configurations |

The name says "post-OPF", and the scope has a consequence that is easy to
miss: a network that contains a generator or an inverter-based resource (IBR)
is not audited at all. The checker returns `:not_applicable` with the reason.
It does not evaluate the rest of the network and ignore the device, because a
pass on a partial model would be read as a pass on the whole one.

The equilibrium is closed by **frozen dispatch**: every setpoint is held at
its solved value and no controller responds. A device with a fixed active and
reactive power setpoint has exactly this behavior, and it can be audited by
entering it as a constant-power load with negative power. The worked study
does this and checks the result against a closed form. A current limit, a
volt-var or volt-watt characteristic, a droop or a tap changer changes the
equations and is not represented. `closure=:frozen_dispatch` is the only
accepted value, and the result records it.

[`operability_scope_audit`](@ref) applies the scope rules to the network data
alone, before any solve.

## The claims and their evidence

![Flow from the inputs through the scope audit and the network equations to three groups of checks, which combine into one status; continuation to the first limit or fold is a separate step](../assets/operability/claim-flow.svg)

*Figure 2. The order of the audit. Steps 1 to 5 are one call to
`check_opf_operability`. Step 6 is a separate continuation call.*

Each check has one of four statuses. `:pass` and `:fail` are conclusions.
`:inconclusive` means the method could not decide, and `:not_applicable`
means the check was not requested or the model is out of scope. Neither of
the last two is evidence against the point.

| Claim | Check | What a `:pass` establishes | What it does not establish |
|:--|:--|:--|:--|
| Equations hold | `endpoint` | Current balance at every terminal of every bus without a voltage source, within the stated tolerance | Which solution this is, or that the source voltages equal their setpoints |
| Limits hold | `terminal_voltage_bounds`, `sequence_unbalance` | Every load-terminal voltage and every three-phase unbalance factor is inside the declared limits | Limits at buses without a load, or any limit you did not declare |
| Equilibrium is regular | `jacobian_regular` | The Jacobian is not numerically singular, so sensitivities exist | A distance to the fold, or which branch the point is on |
| Solution is identified | `helm_reachability` | The voltages agree with the solution that the holomorphic embedding method (HELM, below) continues from no load | Reachability under any other path or control sequence |
| Solution is unique in a region | `fixed_point_certificate`, `fixed_point_euclidean_region` | A region around the no-load voltages contains exactly one solution, and the audited point is in it | Anything outside the region |
| Margin along a path | continuation margin | The first voltage limit or fold met when all loads are scaled together | Margin in any other direction |

The overall status of a report is `:fail` if any check fails, otherwise
`:inconclusive` if any is inconclusive, otherwise `:pass` if a requested
claim about limits, solution identity or uniqueness passed. When no such
claim was requested the status is `:not_applicable`, even with a clean
residual: a point that only satisfies the equations has not been shown to be
operable. Two rules keep alternative evidence from lowering the status. The
candidate-centered region `fixed_point_local_region` is reported and never
counts. The two no-load-centered regions certify the same claim, so when one
passes, the other being inconclusive is ignored.

## Equilibrium equations

Collect the complex potentials of all terminals in a vector ``V`` (volts).
All terminals of a bus that hosts a voltage source are fixed, ``V_s``; the
others, ``V_f``, are unknown. The checker takes ``V_s`` from the solution you
supply. It does not compare them with the source's declared magnitude and
angle, so a solution computed for a different source setpoint passes the
endpoint check. Kirchhoff's current law at the free terminals reads

```math
F(V_f, \lambda) \;=\; \bigl[\,Y(\lambda)\,V - i(V, \lambda)\,\bigr]_f \;=\; 0 ,
```

where ``Y`` (siemens) is the nodal admittance matrix of lines, transformers
and the constant-impedance part of every load, and ``i(V)`` (amperes) is the
current injected by the remaining, nonlinear part of every load. The scalar
``\lambda`` multiplies the nominal active and reactive power of every load,
so ``\lambda = 1`` is the audited point and ``\lambda = 0`` is the energized
network without load. Constant-impedance loads scale through ``Y(\lambda)``.

A load is connected between two terminals. Its voltage is their potential
difference ``u = V_p - V_n``: phase to neutral for a wye or single-phase
connection and phase to phase for a delta connection. A load that draws
complex power ``s(\lvert u\rvert)`` carries the current
``\overline{s}/\overline{u}`` from ``p`` to ``n``. The load law fixes how
``s`` depends on ``\lvert u\rvert``: constant for a constant-power load,
proportional to ``\lvert u\rvert`` for constant current, and a power
``\lvert u\rvert^{\gamma}`` for an exponential load. Because the current is
written on the pair of terminals, a floating neutral and the coupling between
delta phases enter the equations without special cases.

The unknowns used in the calculations are real: ``z`` stacks the real parts
and then the imaginary parts of ``V_f``, and ``F`` is split the same way. For
``n_f`` free terminals the Jacobian ``J = \partial F/\partial z`` is a real
``2n_f \times 2n_f`` matrix.

### Coordinates and scaling

A residual of one microampere and a singular value of ten siemens have no
meaning without a unit. The checker therefore requires the scaling policy of
the audited solve. Residuals are divided by a current base and voltages by a
voltage base, both taken per bus from that policy. Under
`SIUnitsScaling` the bases are 1 A and 1 V.

Three properties follow.

- The physical conclusions of an audit in SI and in per unit agree: the
  voltages, the limits and the solution identity are the same.
- Singular values, the condition number and normalized residuals depend on
  the coordinates. Compare them only between audits with the same policy.
- The `endpoint` tolerance is `residual_atol + residual_rtol` in normalized
  current, ``1.01\times10^{-6}`` by default. The relative part is added; it
  is not multiplied by a current magnitude. Under `SIUnitsScaling` the
  tolerance is therefore about one microampere whatever the feeder size. For
  a feeder that carries kiloamperes, use a per-unit policy or set the
  tolerances for the network.

## Limits on voltage and unbalance

`voltage_min` and `voltage_max` are compared with the magnitude of every load
voltage ``\lvert u\rvert``. Two consequences deserve attention. A delta load
is compared on its phase-to-phase voltage, about ``\sqrt{3}`` times the
phase-to-neutral value, so one pair of limits cannot serve a network with
both wye and delta loads; audit them with separate specifications. A bus
without a load is not compared with any limit.

`vuf_max` bounds the voltage unbalance factor
``\lvert V_2\rvert/\lvert V_1\rvert`` at every bus with exactly three phase
terminals, where ``V_1`` and ``V_2`` are the positive- and negative-sequence
components of the three phase voltages. The bus neutral potential is
subtracted first when the bus has a neutral terminal, and the order of the
terminal names defines the phase sequence. Other unbalance definitions are in
use and give different numbers on the same voltages
([Girigoudar et al., 2019](@ref operability-references)). Sequence quantities
summarize three phases in one number and can hide a weak phase, so the report
keeps the per-terminal voltages beside them.

## Regularity and sensitivities

Regularity asks whether the equations pin down the voltages near the audited
point. They do when ``J`` is nonsingular. The check computes the singular
values of the scaled Jacobian and passes when the smallest exceeds
`jacobian_rank_rtol` (``10^{-8}``) times the largest.

This test detects a fold; it does not measure the distance to one. The
smallest singular value has long been used as a voltage stability index
([Löf et al., 1992](@ref operability-references)), but it falls steeply and
late: in panel b of Figure 1 it is still 62 % of its no-load value at 80 % of
maximum power on the high-voltage branch, and at the same power on the
low-voltage branch it is back at its no-load value. A point can pass this check on either branch.

When ``J`` is regular, the response to a small change in a parameter ``\mu``
follows from differentiating ``F = 0``:

```math
J\,\frac{dz}{d\mu} = -\frac{\partial F}{\partial \mu} .
```

The report gives this tangent for uniform load scaling (``\mu = \lambda``)
and for the nominal active and reactive power of every load connection
separately, in volts per watt and volts per var. Voltage magnitudes, angles
and sequence components are differentiated along the same tangents. At a
singular point the right singular vector of the smallest singular value shows
which terminals move, in the way modal analysis identifies weak buses
([Gao et al., 1992](@ref operability-references)); the report lists each
terminal's share of that vector and of the left one.

### The slope of power against voltage

Along uniform load scaling each load has a slope
``dP/d\lvert u\rvert``, the ratio of the change in its realized active power
to the change in its voltage magnitude. For the feeder of Figure 1 the closed
form is ``(E - 2U)/R``: negative on the high-voltage branch, zero at the
nose, positive on the low-voltage branch. The report classifies the sign for
each load connection.

Read the sign as an indicator for that load on that path. It is not a
stability criterion. Both the power and the voltage belong to one connection
and the path is uniform scaling of all loads. For a load whose power depends
on voltage, the maximum of realized power is not the fold, and whether the
low branch can be operated depends on the load characteristic
([Pal, 1992](@ref operability-references);
[Overbye, 1994](@ref operability-references)). When the voltage does not move
along the path, the slope is withheld and reported as
`near_zero_voltage_tangent`.

## Which solution: agreement with HELM

A residual check cannot tell the branches of Figure 1 apart. The
Holomorphic Embedding Load-flow Method (HELM) can
([Trias, 2012](@ref operability-references)). It expands the voltages as a
power series in the load scale, starting from the no-load network, and sums
the series by Padé approximants, ratios of polynomials that extend the
range in which the series can be evaluated. The result is the solution reached from no
load. The [HELM page](../algorithms/helm.md) describes the implementation.

`helm_reachability` compares that solution with the audited voltages.

- `:pass`: HELM converged and the two agree within `helm_endpoint_atol` and
  `helm_endpoint_rtol`.
- `:fail`: HELM converged to different voltages. The audited point solves the
  equations and is not the solution connected to no load.
- `:inconclusive`: HELM did not converge at order `helm_max_order`. This is
  not evidence that no solution exists. In the worked study, at the default
  order of 40, HELM stops converging between 90 % and 95 % of maximum power
  although a solution exists up to 100 %.

"Connected to no load" means connected along uniform load scaling with
controls frozen. Under unbalance and reverse power flow the voltages on this
branch need not be the highest at every terminal, which is why the checks are
named for the path and not for a "high-voltage solution".

## Uniqueness in a region: the fixed-point certificate

The certificate answers a stronger question than agreement with one method:
is there a region of voltages that contains exactly one solution, with the
audited point inside it?

Eliminate the sources and solve the linear part for the free voltages. The
equilibrium is then a fixed point of the map

```math
T(V_f) \;=\; w + Y_{ff}^{-1}\, i_f(V_f), \qquad
w = -\,Y_{ff}^{-1}\, Y_{fs}\, V_s ,
```

where ``w`` holds the no-load voltages. Let ``D`` be a closed region around
``w`` in which no load voltage reaches zero. If ``T`` maps ``D`` into itself
and shortens distances there by a factor ``q < 1``, the Banach fixed-point
theorem gives exactly one fixed point in ``D``, and the iteration
``V \leftarrow T(V)`` converges to it from ``w``. The Jacobian is also
nonsingular in the interior of ``D``, because ``I - \partial T`` is
invertible when the norm of ``\partial T`` is below one.

The implementation bounds the two quantities the theorem needs. For a load
connection ``j`` with terminal incidence vector ``a_j``, the product
``\lvert Y_{ff}^{-1} a_j\rvert`` bounds how its current moves each free
voltage. Over ``D``, each load law gives an upper bound on the current
magnitude and on the Lipschitz constant of the current (the largest change
in current per unit change in voltage): for a constant-power
load ``\lvert s\rvert/\lvert u\rvert_{\min}`` and
``\lvert s\rvert/\lvert u\rvert_{\min}^2``. Summing over connections gives an
invariance bound ``b`` and a contraction factor ``q``, and a one-dimensional
search finds the largest region with ``b`` inside the region and ``q < 1``.
Three regions are tried:

| Region | Shape | Check |
|:--|:--|:--|
| Componentwise | A disc per free terminal around ``w``, with one common radius or with radii proportional to the voltage shift the loads cause at each terminal | `fixed_point_certificate` |
| Euclidean | One ball around ``w`` in the 2-norm of all free voltages | `fixed_point_euclidean_region` |
| Candidate-centered | A disc per free terminal around the audited voltages | `fixed_point_local_region` |

The first two contain the no-load voltages, so a pass also says the audited
point is the solution connected to no load. The third only says that the
audited point is the one solution near itself; it is reported for
information and does not affect the overall status.

This argument belongs to a known family. Fixed-point conditions for the
existence of a power-flow solution in balanced networks go back to
[Bolognani and Zampieri (2016)](@ref operability-references) and
[Yu et al. (2015)](@ref operability-references).
[Wang et al. (2018)](@ref operability-references) give explicit conditions
for existence and uniqueness in a single-phase equivalent, and
[Bernstein et al. (2018)](@ref operability-references) extend them to
multiphase networks with wye and delta connections and add a condition for a
nonsingular Jacobian. The implementation follows their construction, the
fixed-point map ``T`` above, which that literature calls the Z-bus map
after the impedance matrix ``Y_{ff}^{-1}``, and applies the contraction argument numerically with
its own bounds. It does not evaluate the closed-form conditions of those
papers, and its bounds have not been published or reviewed outside this
repository. Two internal checks accompany each certificate: the analytic
Lipschitz bounds are sampled against finite differences
(`law_bound_validation`), and the map is iterated from ``w`` (`oracle`).

A certificate that was evaluated and does not pass is `:inconclusive`. The condition is
sufficient, not necessary, and how early it stops depends on the region. In
the worked study the componentwise region still holds at 99 % of maximum
power and the Euclidean ball holds up to 75 %. Those figures are measured on
a two-terminal feeder; the reach on larger and unbalanced networks has not
been quantified.

## Margin along a loading path

A snapshot does not say how far the point is from a boundary. Continuation
follows the solution of ``F(z, \lambda) = 0`` as ``\lambda`` grows from zero
and records where a declared voltage limit is first violated and where the
path folds. This is the continuation power flow of
[Ajjarapu and Christy (1992)](@ref operability-references), which has been
carried to unbalanced three-phase networks
([Zhang et al., 2005](@ref operability-references);
[Nirbhavane et al., 2021](@ref operability-references)). Here it runs on the
four-wire equations above.

Two tracers are provided.

- [`continue_opf_operability`](@ref) steps ``\lambda`` from 0 to 1 and
  corrects the voltages by Newton's method at each step. It cannot pass a
  fold, because ``J`` is singular there. Use it to confirm that the audited
  point is reached from no load.
- [`continue_opf_operability_pseudo_arclength`](@ref) treats ``\lambda`` as
  an unknown and adds one equation that fixes the step length along the
  curve ([Keller, 1977](@ref operability-references);
  [Allgower and Georg, 2003](@ref operability-references)). The augmented
  Jacobian stays regular at a fold, so the trace turns the nose and
  continues along the other branch.

When the ``\lambda`` component of the tangent changes sign, the tracer has
stepped over a fold. [`locate_opf_operability_fold`](@ref) then solves for
the fold itself with the extended system

```math
F(z, \lambda) = 0, \qquad J(z, \lambda)\, r = 0, \qquad \lVert r \rVert_2 = 1 ,
```

whose unknowns are the voltages, the load scale and a null vector ``r``
([Moore and Spence, 1980](@ref operability-references)). Power system
analysis knows it as the point-of-collapse method
([Cañizares and Alvarado, 1993](@ref operability-references)). In the worked
study the located fold matches the closed form ``E^2/(4RP)`` to better than
``10^{-8}`` in ``\lambda``.

[`operability_continuation_margin`](@ref) reports the first boundary on the
trace and its distance from ``\lambda = 1``. Read it with four facts in mind.

- A voltage limit usually comes first. In the worked study the limit is met
  at 19 % of the load at which the path folds.
- The two kinds of boundary are located differently. A fold is solved for. A
  voltage-limit event is the first accepted point beyond the limit, and the
  summary gives the bracket between it and the preceding point; the crossing
  is not solved for.
- The margin belongs to one direction, uniform scaling of all loads. Another
  direction can reach a boundary sooner. Neither the closest fold in
  parameter space nor the sensitivity of the margin to parameters
  ([Greene et al., 1997](@ref operability-references)) is computed.
- A trace without a boundary reports `:not_observed`. It ended, by reaching
  its target or its step budget; the margin is not unlimited.

The step length is measured with voltages normalized and ``\lambda`` as it
is. A trace toward a fold at ``\lambda = 60`` needs many steps of at most
0.1. Choose the base loading so that the range of interest is of order one,
or raise `max_step` and `max_steps`.

[`operability_stress_rows`](@ref) is a coarser alternative. It re-solves the
network with a solver you supply at chosen load scales along named
directions, and audits each solution. The rows are independent solves, not a
followed branch.

## What the checks do not establish

- **Dynamic voltage stability.** The model has no load recovery, motor
  dynamics, tap changer timing or controller dynamics, all of which shape
  voltage collapse in practice
  ([Hill, 1993](@ref operability-references);
  [Van Cutsem and Vournas, 1998](@ref operability-references)).
- **Behavior with controls and limits.** With frozen dispatch no device
  reaches a limit along the path. A limit that becomes active can end
  stability at once, without a fold
  ([Dobson and Lu, 1992](@ref operability-references)).
- **The complete solution set.** The checks identify one solution. They do
  not enumerate the others, which takes different methods, such as polynomial
  homotopy continuation
  ([Mehta et al., 2016](@ref operability-references)) or deflation
  ([Farrell et al., 2015](@ref operability-references)).
- **Proof that no solution exists.** A HELM run that does not converge, a
  certificate that does not pass and a trace that stops are inconclusive.
  Certifying insolvability needs a different kind of condition
  ([Molzahn et al., 2013](@ref operability-references)).
- **A set of operating points.** One point and one path are audited. Methods
  that certify a whole set of injections
  ([Nguyen et al., 2019](@ref operability-references);
  [Lee et al., 2019](@ref operability-references)) are not implemented, and
  neither contingencies nor
  [dynamic operating envelopes](operating_envelope.md) are covered by a
  snapshot audit.

## Numerical limits of the implementation

- The Jacobian of an audit is always a central finite difference. An
  analytic Jacobian of the same equations exists;
  `compute_analytic_jacobian_validation=true` compares the two. The
  continuation correctors use the analytic one when it is available at the
  audited point. The Newton matrix of the extended fold system is a finite
  difference in every case.
- The audit does not compare the source-bus voltages of the solution with the
  declared source setpoints.
- The default path builds a dense Jacobian and takes its full singular value
  decomposition, which costs ``O(n_f^3)`` time. The
  [reference](operability_reference.md#Cost-and-size) lists the cheaper
  modes and what they omit.
- With `jacobian_spectrum=:extremes` the two reported singular values are
  estimates from an iterative projection method. They equal the dense values when the state dimension is
  within the iteration budget of 256, and are converged estimates beyond it.
- The slope classification treats a magnitude below ``10^{-9}`` W/V as zero.
  The threshold is absolute and does not adapt to the size of the load.
- The pseudo-arclength tangent is obtained from a solve with ``J``, which is
  ill-conditioned within a step of a fold. The tracer steps over the fold,
  and the fold itself comes from the extended system.

## [References](@id operability-references)

Titles, authors, venues and identifiers were compared with the Crossref
record of each DOI when this page was written.

- V. Ajjarapu and C. Christy, "The continuation power flow: a tool for steady
  state voltage stability analysis," *IEEE Transactions on Power Systems*,
  7(1), 416–423, 1992. [doi:10.1109/59.141737](https://doi.org/10.1109/59.141737)
- E. L. Allgower and K. Georg, *Introduction to Numerical Continuation
  Methods*. SIAM, 2003.
  [doi:10.1137/1.9780898719154](https://doi.org/10.1137/1.9780898719154)
- A. Bernstein, C. Wang, E. Dall'Anese, J.-Y. Le Boudec and C. Zhao, "Load
  flow in multiphase distribution networks: existence, uniqueness,
  non-singularity and linear models," *IEEE Transactions on Power Systems*,
  33(6), 5832–5843, 2018.
  [doi:10.1109/TPWRS.2018.2823277](https://doi.org/10.1109/TPWRS.2018.2823277)
- S. Bolognani and S. Zampieri, "On the existence and linear approximation of
  the power flow solution in power distribution networks," *IEEE Transactions
  on Power Systems*, 31(1), 163–172, 2016.
  [doi:10.1109/TPWRS.2015.2395452](https://doi.org/10.1109/TPWRS.2015.2395452)
- C. A. Cañizares and F. L. Alvarado, "Point of collapse and continuation
  methods for large AC/DC systems," *IEEE Transactions on Power Systems*,
  8(1), 1–8, 1993. [doi:10.1109/59.221241](https://doi.org/10.1109/59.221241)
- S. Claeys, F. Geth and G. Deconinck, "Optimal power flow in four-wire
  distribution networks: formulation and benchmarking," *Electric Power
  Systems Research*, 213, 108522, 2022.
  [doi:10.1016/j.epsr.2022.108522](https://doi.org/10.1016/j.epsr.2022.108522)
- I. Dobson and H.-D. Chiang, "Towards a theory of voltage collapse in
  electric power systems," *Systems & Control Letters*, 13(3), 253–262, 1989.
  [doi:10.1016/0167-6911(89)90072-8](https://doi.org/10.1016/0167-6911(89)90072-8)
- I. Dobson and L. Lu, "Voltage collapse precipitated by the immediate change
  in stability when generator reactive power limits are encountered," *IEEE
  Transactions on Circuits and Systems I*, 39(9), 762–766, 1992.
  [doi:10.1109/81.250167](https://doi.org/10.1109/81.250167)
- P. E. Farrell, Á. Birkisson and S. W. Funke, "Deflation techniques for
  finding distinct solutions of nonlinear partial differential equations,"
  *SIAM Journal on Scientific Computing*, 37(4), A2026–A2045, 2015.
  [doi:10.1137/140984798](https://doi.org/10.1137/140984798)
- B. Gao, G. K. Morison and P. Kundur, "Voltage stability evaluation using
  modal analysis," *IEEE Transactions on Power Systems*, 7(4), 1529–1542,
  1992. [doi:10.1109/59.207377](https://doi.org/10.1109/59.207377)
- K. Girigoudar, D. K. Molzahn and L. A. Roald, "On the relationships among
  different voltage unbalance definitions," *North American Power Symposium
  (NAPS)*, 2019.
  [doi:10.1109/NAPS46351.2019.9000231](https://doi.org/10.1109/NAPS46351.2019.9000231)
- S. Greene, I. Dobson and F. L. Alvarado, "Sensitivity of the loading margin
  to voltage collapse with respect to arbitrary parameters," *IEEE
  Transactions on Power Systems*, 12(1), 262–272, 1997.
  [doi:10.1109/59.574947](https://doi.org/10.1109/59.574947)
- N. Hatziargyriou et al., "Definition and classification of power system
  stability – revisited & extended," *IEEE Transactions on Power Systems*,
  36(4), 3271–3281, 2021.
  [doi:10.1109/TPWRS.2020.3041774](https://doi.org/10.1109/TPWRS.2020.3041774)
- D. J. Hill, "Nonlinear dynamic load models with recovery for voltage
  stability studies," *IEEE Transactions on Power Systems*, 8(1), 166–176,
  1993. [doi:10.1109/59.221270](https://doi.org/10.1109/59.221270)
- H. B. Keller, "Numerical solution of bifurcation and nonlinear eigenvalue
  problems," in *Applications of Bifurcation Theory*, P. H. Rabinowitz, Ed.
  Academic Press, 1977, pp. 359–384. No DOI is registered for this chapter;
  the page range is taken from citing works.
- P. Kundur et al. (IEEE/CIGRE Joint Task Force on Stability Terms and
  Definitions), "Definition and classification of power system stability,"
  *IEEE Transactions on Power Systems*, 19(3), 1387–1401, 2004.
  [doi:10.1109/TPWRS.2004.825981](https://doi.org/10.1109/TPWRS.2004.825981)
- D. Lee, H. D. Nguyen, K. Dvijotham and K. Turitsyn, "Convex restriction of
  power flow feasibility sets," *IEEE Transactions on Control of Network
  Systems*, 6(3), 1235–1245, 2019.
  [doi:10.1109/TCNS.2019.2930896](https://doi.org/10.1109/TCNS.2019.2930896)
- P.-A. Löf, T. Smed, G. Andersson and D. J. Hill, "Fast calculation of a
  voltage stability index," *IEEE Transactions on Power Systems*, 7(1),
  54–64, 1992. [doi:10.1109/59.141687](https://doi.org/10.1109/59.141687)
- D. Mehta, H. D. Nguyen and K. Turitsyn, "Numerical polynomial homotopy
  continuation method to locate all the power flow solutions," *IET
  Generation, Transmission & Distribution*, 10(12), 2972–2980, 2016.
  [doi:10.1049/iet-gtd.2015.1546](https://doi.org/10.1049/iet-gtd.2015.1546)
- D. K. Molzahn and I. A. Hiskens, "A survey of relaxations and
  approximations of the power flow equations," *Foundations and Trends in
  Electric Energy Systems*, 4(1–2), 1–221, 2019.
  [doi:10.1561/3100000012](https://doi.org/10.1561/3100000012)
- D. K. Molzahn, B. C. Lesieutre and C. L. DeMarco, "A sufficient condition
  for power flow insolvability with applications to voltage stability
  margins," *IEEE Transactions on Power Systems*, 28(3), 2592–2601, 2013.
  [doi:10.1109/TPWRS.2012.2233765](https://doi.org/10.1109/TPWRS.2012.2233765)
- G. Moore and A. Spence, "The calculation of turning points of nonlinear
  equations," *SIAM Journal on Numerical Analysis*, 17(4), 567–576, 1980.
  [doi:10.1137/0717048](https://doi.org/10.1137/0717048)
- H. D. Nguyen, K. Dvijotham, S. Yu and K. Turitsyn, "A framework for robust
  long-term voltage stability of distribution systems," *IEEE Transactions on
  Smart Grid*, 10(5), 4827–4837, 2019.
  [doi:10.1109/TSG.2018.2869032](https://doi.org/10.1109/TSG.2018.2869032)
- P. S. Nirbhavane, L. Corson, S. M. H. Rizvi and A. K. Srivastava, "TPCPF:
  three-phase continuation power flow tool for voltage stability assessment
  of distribution networks with distributed energy resources," *IEEE
  Transactions on Industry Applications*, 57(5), 5425–5436, 2021.
  [doi:10.1109/TIA.2021.3088384](https://doi.org/10.1109/TIA.2021.3088384)
- T. J. Overbye, "Effects of load modelling on analysis of power system
  voltage stability," *International Journal of Electrical Power & Energy
  Systems*, 16(5), 329–338, 1994.
  [doi:10.1016/0142-0615(94)90037-X](https://doi.org/10.1016/0142-0615(94)90037-X)
- M. K. Pal, "Voltage stability conditions considering load characteristics,"
  *IEEE Transactions on Power Systems*, 7(1), 243–249, 1992.
  [doi:10.1109/59.141710](https://doi.org/10.1109/59.141710)
- P. W. Sauer and M. A. Pai, "Power system steady-state stability and the
  load-flow Jacobian," *IEEE Transactions on Power Systems*, 5(4), 1374–1383,
  1990. [doi:10.1109/59.99389](https://doi.org/10.1109/59.99389)
- A. Trias, "The holomorphic embedding load flow method," *IEEE Power and
  Energy Society General Meeting*, 2012.
  [doi:10.1109/PESGM.2012.6344759](https://doi.org/10.1109/PESGM.2012.6344759)
- T. Van Cutsem and C. Vournas, *Voltage Stability of Electric Power
  Systems*. Springer, 1998.
  [doi:10.1007/978-0-387-75536-6](https://doi.org/10.1007/978-0-387-75536-6)
- A. Venzke, S. Chatzivasileiadis and D. K. Molzahn, "Inexact convex
  relaxations for AC optimal power flow: towards AC feasibility," *Electric
  Power Systems Research*, 187, 106480, 2020.
  [doi:10.1016/j.epsr.2020.106480](https://doi.org/10.1016/j.epsr.2020.106480)
- C. Wang, A. Bernstein, J.-Y. Le Boudec and M. Paolone, "Explicit conditions
  on existence and uniqueness of load-flow solutions in distribution
  networks," *IEEE Transactions on Smart Grid*, 9(2), 953–962, 2018.
  [doi:10.1109/TSG.2016.2572060](https://doi.org/10.1109/TSG.2016.2572060)
- S. Yu, H. D. Nguyen and K. S. Turitsyn, "Simple certificate of solvability
  of power flow equations for distribution systems," *IEEE Power & Energy
  Society General Meeting*, 2015.
  [doi:10.1109/PESGM.2015.7286371](https://doi.org/10.1109/PESGM.2015.7286371)
- X.-P. Zhang, P. Ju and E. Handschin, "Continuation three-phase power flow:
  a tool for voltage stability analysis of unbalanced three-phase power
  systems," *IEEE Transactions on Power Systems*, 20(3), 1320–1329, 2005.
  [doi:10.1109/TPWRS.2005.851950](https://doi.org/10.1109/TPWRS.2005.851950)
