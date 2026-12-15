# [Phase-aware control modeling guide](@id inverter-control-api)

For a feasible-set formulation with a volt-var equality, volt-watt ceiling and
hard physical current limits, see [constraint-based inverter operation](inverter_operating_constraints.md).
That formulation selects dispatch through an explicit objective. This page
describes the forward controller with its existing current-limiter policies.

PowerOptLab implements an idealized reference law from the
[phase-aware control design](@ref ibr-phase-aware-control-laws) as a closed-form
controller around the existing [`AdvancedInverter`](@ref) plant. The
voltage-curve law uses only the local three-phase RMS voltage phasor; the final
plant-aware capability backoff additionally uses converter-terminal voltage and
both filter-arm currents, as described below. Neither stage solves an online
optimization problem.

> **Kind:** Component/control composition · **Maturity:** research prototype ·
> **Direction:** forward controlled power flow · **Temporal:** single snapshot

!!! warning "Validity boundary"
    This is a quasi-steady-state, fundamental-frequency equilibrium model with
    ideal instantaneous phasor and sequence extraction. It contains no PLL,
    measurement filtering or delay, ramp-rate dynamics, hysteresis,
    anti-windup, ride-through/cessation state machine, or dynamic-stability
    model. A solved equilibrium is not evidence that the physical closed loop
    is stable or meets a standardized response time.

The forward controller described on this page supports three-leg, three-wire inverters.
The Fortescue transform ensures `I0 = 0`, and a common algebraic scale enforces
the conductor-current limit after positive- and negative-sequence requests are
combined. A separate solver-based four-leg policy, [`PerPhaseVoltVarWatt`](@ref),
is described in the [allocation guide](inverter_operating_constraints.md#four-leg-phase-control).
Split-link control is not provided by either family.

## Construct a controller

Curve breakpoints retain SI units. Volt-watt values are fractions of available
or rated active power according to `volt_watt_basis`, Volt-var values are
fractions of `q_scale`, and the
negative-sequence curve returns admittance in A/V.

```@example phase_control
using PowerOptLab

volt_watt = PiecewiseLinearLaw(
    [230.0, 240.0, 250.0], [1.0, 1.0, 0.2];
    smoothing_epsilon=0.05)

volt_var = PiecewiseLinearLaw(
    [210.0, 220.0, 240.0, 250.0], [0.3, 0.0, 0.0, -0.3];
    smoothing_epsilon=0.05)

negative_gain = PiecewiseLinearLaw(
    [0.0, 0.01, 0.10], [0.0, 0.0, 0.08];
    smoothing_epsilon=1e-4)

controller = SequenceController(
    WorstPhaseVoltVarWatt(
        volt_watt=volt_watt,
        volt_var=volt_var,
        conflict_policy=:dominant),
    NegativeSequenceAdmittanceDroop(
        negative_gain;
        impedance_angle=0.0,
        ripple_blend=0.5,
        voltage_floor=1.0),
    CommonScaleLimiter(pq_priority=:var);
    current_target=:converter,
    power_voltage_floor=1.0)

typeof(controller)
```

Worst-phase Volt-watt observes the largest phase magnitude. Volt-var evaluates
the low-voltage request at the smallest magnitude and the high-voltage request
at the largest. This prevents an average phase voltage from hiding a phase that
is already in a different curve regime.

Three positive-sequence comparators are available:

| Policy | Volt-var input | Volt-watt input | Purpose |
| --- | --- | --- | --- |
| `AverageVoltageVoltVarWatt` | arithmetic mean of the three magnitudes | arithmetic mean | legacy comparator; can hide a phase in a different regime |
| `PositiveSequenceVoltVarWatt` | ``\lvert U_1\rvert `` | maximum phase magnitude by default | inexpensive sequence-coordinate comparator with a safety guard |
| `WorstPhaseVoltVarWatt` | minimum and maximum envelopes | maximum phase magnitude | direction-aware candidate for unbalanced LV systems |

`PositiveSequenceVoltVarWatt(worst_phase_watt_guard=false)` makes both curves
observe ``|U_1|``. That mode is useful as a scientific comparator, but the guard
should normally remain enabled because positive-sequence voltage can conceal one
high phase.

For every policy, result fields `voltage_min` and `voltage_max` mean the physical
minimum and maximum phase magnitudes: hard extrema in `evaluate_exact`, and the
same pairwise smooth extrema in `evaluate_smooth` and the stamped graph. They do
not change meaning to match a policy's curve input.

!!! note "Which reference the phase magnitudes are measured against"
    The measurement is the POC voltage referred to the plant's declared
    `neutral` terminal, and to the network's ground when the composed inverter
    is three-wire (`neutral=nothing`). A common-mode offset therefore leaves
    `PositiveSequenceVoltVarWatt` Volt-var and the negative-sequence droop
    unchanged — they see only ``U_1`` and ``U_2`` — while moving every
    phase-magnitude comparator, including the recommended
    `WorstPhaseVoltVarWatt`. A three-leg bridge cannot control the ``U_0`` it is
    then reacting to. Report `voltage_sequence[1]` with any study that uses a
    phase-magnitude comparator, and see
    [the design note](@ref ibr-phase-aware-control-laws) for why this is a
    sensor specification rather than a modeling detail.

### Simultaneous low- and high-voltage Volt-var requests

Under unbalance, the minimum phase can request positive reactive injection while
the maximum phase requests negative reactive absorption. A three-leg inverter
cannot independently satisfy those two scalar requests with balanced current, so
the conflict rule is part of the control law rather than a numerical detail:

| `conflict_policy` | Result | Intended interpretation |
| --- | --- | --- |
| `:dominant` | continuously blend using branch-normalized severity | recommended default; avoids cancellation and a discontinuous feedback switch |
| `:net` | add positive low-voltage response and negative high-voltage response | legacy/symmetric comparator; may cancel to zero even while two phases violate opposite limits |
| `:low_voltage` | retain the minimum-phase response | explicit undervoltage/service-continuity priority |
| `:high_voltage` | retain the maximum-phase response | explicit overvoltage/export-compliance priority |

For `:dominant`, let ``q_\ell\geq0`` and ``q_h\leq0`` be the two branch
ordinates and let ``q_+`` and ``q_-`` be their respective maximum magnitudes.
The deployed law and network model form normalized low/high severities
``a=q_\ell/q_+`` and ``b=-q_h/q_-``, then use

```math
d=a-b,\qquad
\rho={\min(a,b)\over\min(a,b)+\epsilon_c},\qquad
w={1\over2}\left(1+{d\over\sqrt{d^2+\epsilon_c^2\rho^2}}\right),\qquad
q=\bigl(wa-(1-w)b\bigr)\bigl(wq_+ +(1-w)q_-\bigr).
```

The conflict measure ``\rho`` vanishes when only one branch is active, so the
reference control law then reproduces the standard Volt-var curve exactly, including at
the deadband edge. Deep in a conflict (``\min(a,b)\gg\epsilon_c``) the transition
width approaches ``\epsilon_c``. The smooth model uses a zero-preserving smooth
minimum and adds a ``10^{-3}\epsilon_c`` floor inside the root.

The branch ordinates ``q_\ell=\max(f(V_{min}),0)`` and ``q_h=\min(f(V_{max}),0)``
are not formed with a smooth selector. A smooth ``\max_\epsilon(f,0)`` equals
``\epsilon/2`` at ``f=0`` and would inject reactive power across the whole
deadband. Instead the curve is split into its own injection and absorption
piecewise-linear laws, with any zero crossing inserted as a breakpoint, and
each part uses the curve's smoothing. Both parts are therefore zero in the
deadband, and their error elsewhere is the curve's ordinary corner error.

Thus a normalized-severity tie returns zero continuously rather than choosing
one side, including when the positive and negative curve ranges are
asymmetric. For symmetric curve ranges, the tie also coincides with `:net`;
away from it,
`:dominant` suppresses cancellation by moving rapidly toward the more severe
normalized branch. `conflict_epsilon` is dimensionless and sets a real firmware
transition width; it is not model-only smoothing. A winner-take-all rule is avoided because a discontinuous closed-loop map
may have no equilibrium near the tie surface. The priority rule never overrides physical limits:
converter-leg current, grid-side current, switching, and DC-link constraints
remain hard plant constraints.

`volt_watt_basis=:available` multiplies the curve ordinate by the AC-available
power. `:rated` multiplies by `request.p_rated` and then caps at the AC-available
power. The second convention is needed for rated-power curves at partial
irradiance; the first is retained as an explicit scientific comparator. The
rated basis requires `InverterControlRequest(p_rated=...)`; without it the
rated ceiling would silently equal `p_available`, so the solve throws an
`ArgumentError` instead.

The AC-available power is `request.p_available` minus the plant's DC power
offset. The offset is the DC power drawn beyond the commanded positive-sequence
power: semiconductor, filter and capacitor losses plus negative-sequence active
power ([`dc_power_offset`](@ref)). With this cap the plant never draws more than
`p_available` from the DC source. When the offset exceeds the availability (for
example at zero irradiance), the command becomes an import that covers exactly
the uncovered losses from the grid. The Volt-watt curve curtails only positive
availability; it never reduces that import. The smooth model reads the offset
from the solved plant, like the LCL shunt-current offset of the capability
backoff. [`evaluate_exact`](@ref) takes it as `dc_power_offset`; the default of
zero describes a lossless plant. The loss import is carried as an unscaled
offset through the apparent-power, target-current and plant-aware limiters, and
its magnitude is removed from their headroom. Current or ripple saturation
therefore curtails only the service command, and the DC draw never exceeds the
availability. The smooth model represents ``\min(A,0)`` with a selector of width
``10^{-3}`` of the rating. Its error is one-sided: near ``A=0`` it overstates the
import by at most half that width, about 3 W for a 6 kVA inverter.
The exact required import uses ``I_1^{import}=P_{import}U_1/(3|U_1|^2)`` so that
its physical power is exactly ``P_{import}``, independent of
`power_voltage_floor`. A nonzero import requires nonzero positive-sequence
voltage. Service-current regularization and capability backoff can reduce
export, but cannot reduce this required import.

`CommonScaleLimiter` uses rating-relative current and power smoothing fractions
by default (`current_epsilon_fraction=2.5\times10^{-5}` and
`power_epsilon_fraction=5\times10^{-8}`). Explicit `current_epsilon` or
`power_epsilon` values override the
corresponding relative width with an absolute SI width. Study exports should
retain these limiter settings because they affect only the smooth NLP graph,
not the exact firmware evaluator.

When PWM AC current reserves are declared, the exact evaluator's common current
rating is reduced by the corresponding RMS reserve before it allocates the
fundamental sequence command; the plant-level capability backoff remains the
final authority for simultaneous converter/grid constraints.

`CommonScaleLimiter(pq_priority=...)` declares the positive-sequence
capability allocation: `:watt` preserves active power, `:var` preserves reactive
power, and `:proportional` preserves the requested power factor. These names are
behavioral, not claims of compliance with a particular jurisdictional profile.
Watt and var priority retain the declared `priority_headroom_fraction` (default
``10^{-3}``) before the corresponding capability-circle axis. This 0.1% margin
keeps the remaining-component capacity well conditioned under sustained
saturation. It is an intentional protection margin used by both firmware and
network laws—not an epsilon inside a magnitude or square root.

The negative-sequence policy evaluates

```math
\eta=\frac{|U_2|}{\sqrt{|U_1|^2+U_{floor}^2}},\qquad
I_2^v=-\kappa(\eta)e^{-j\phi_2}U_2.
```

`ripple_blend=0` uses this voltage-oriented request. `ripple_blend=1` uses the
regularized ripple-canceling target; intermediate values expose the tradeoff
between voltage-unbalance actuation and twice-frequency DC-link stress.

With the RMS Fortescue convention

```math
U_0=(U_a+U_b+U_c)/3,\quad
U_1=(U_a+aU_b+a^2U_c)/3,\quad
U_2=(U_a+a^2U_b+aU_c)/3,
```

where ``a=e^{j2\pi/3}``, the reconstructed three-leg currents are

```math
(I_a,I_b,I_c)=(I_1+I_2,\ a^2I_1+aI_2,\ aI_1+a^2I_2).
```

Consequently ``I_a+I_b+I_c=0`` identically. The requested positive-sequence
service current, before adding the required loss import, uses

```math
I_1^{req}=\frac{(P-jQ)U_1}{3(|U_1|^2+U_{floor}^2)}.
```

`power_voltage_floor` is a declared low-voltage regularization, not a
curve-smoothing parameter. It makes the division well-defined without replacing
any physical magnitude by an epsilon-perturbed square root. Before other
limiters, the service command's relative positive-sequence power residual is exactly

```math
\frac{|S^{req}-S_1|}{|S^{req}|}
=\frac{U_{floor}^2}{|U_1|^2+U_{floor}^2}.
```

For the one-volt default this is approximately `0.0019%` at 230 V, `0.0076%` at
115 V, and `0.99%` at 10 V. Thus 1 V is acceptable for ordinary 230 V LV
steady-state studies, but it is not a physical ride-through law: results near
voltage collapse depend materially on the declared floor and should be excluded
or paired with an explicit undervoltage cessation/ride-through policy. The test
suite verifies the closed-form residual at 0.1 V, 1 V, and 10 V floors.

`NegativeSequenceAdmittanceDroop.voltage_floor` is separate. It regularizes the
unbalance index and ripple-canceling ratio; it does not control the ``P,Q`` to
``I_1`` conversion. For `ripple_blend=1`,

```math
I_2^{ripple}=-\frac{U_2U_1^*}{|U_1|^2+U_{floor}^2}I_1,
```

so the remaining ripple has the closed form

```math
\widetilde S=
3U_2I_1\frac{U_{floor}^2}{|U_1|^2+U_{floor}^2}.
```

This residual, rather than an assertion of exact zero, is the unit-test oracle.

## Exact and smooth evaluators

Use [`evaluate_exact`](@ref) as the exact reference evaluator:

```@example phase_control
measurement = InverterControlMeasurement(ComplexF64[
    245cis(0.05), 215cis(-2.15), 230cis(2.0)])
request = InverterControlRequest(
    p_available=12e3, p_rated=12e3, q_scale=8e3)
ratings = InverterControlRatings(s_max=20e3, i_max=40.0)

exact = evaluate_exact(controller, measurement, request, ratings)
smooth = evaluate_smooth(controller, measurement, request, ratings)

(p_exact=exact.p_request, q_exact=exact.q_request,
 max_exact_smooth_current_error=
     maximum(abs, exact.phase_current .- smooth.phase_current))
```

The exact path uses exact PWL corners, extrema, and saturation. The smooth path
uses the same fixed computation graph as the JuMP model, including the public
BMOPFTools smooth-PWL primitive. Both paths return [`InverterControlResult`](@ref)
with identical SI semantics. Comparing `phase_current` gives a direct
exact-versus-smooth residual without building an OPF model.

The smoothing and regularization parameters are:

| Parameter | Units | Default/example | Role and sensitivity test |
| --- | --- | ---: | --- |
| `smoothing_epsilon` | curve-input units | user supplied; 0.05 V in example | PWL corner bias/curvature; halve repeatedly and report observable convergence |
| `extrema_epsilon`, `guard_epsilon` | V | 0.05 | smooth phase min/max; sweep relative to voltage-data precision |
| `conflict_epsilon` | normalized severity | 0.01 | width of deployed dominant transition; sweep the equal-severity manifold |
| `current_epsilon_fraction` | 1 | ``2.5\times10^{-5}`` | rating-relative current-selector width; refine around binding legs |
| `power_epsilon_fraction` | 1 | ``5\times10^{-8}`` | rating-relative power-selector width; refine around the capability circle |
| `current_epsilon`, `power_epsilon` | A, VA | `nothing` | optional absolute-SI overrides for legacy/calibrated studies |
| `priority_headroom_fraction` | 1 | ``10^{-3}`` | converter-mode watt/var-priority axis reserve; unused in PCC mode |
| `power_voltage_floor` | V | 1 | regularizes standalone/converter ``P,Q\mapsto I_1``; PCC mode requires ``|U_1|`` at least this floor |
| `voltage_floor` | V | 1 | regularizes unbalance/ripple ratios; report balanced and low-voltage sensitivity |
| ``\kappa`` | A/V | study specific | size from expected negative-sequence impedance and required attenuation |
| ``\phi_2`` | rad | study specific | align with the negative-sequence network impedance; sweep angle uncertainty |
| ``\lambda`` (`ripple_blend`) | 1 | 0–1 | trades voltage actuation against 2ω ripple; publish a Pareto sweep |

The near-exact limiter defaults minimize controller bias but may be too sharp
for a difficult fleet solve. There is no universal setting: prescribe widths
from the physical error budget and verify independent starts at that fixed
formulation. Automatic continuation and retries are not performed.

The default `current_epsilon_fraction` and `power_epsilon_fraction` are
rating-relative, so a heterogeneous fleet shares one dimensionless controller
bias. `current_epsilon` and `power_epsilon` remain available as absolute SI
overrides when reproducing a legacy study or matching a calibrated firmware
width. Whichever convention is used must be retained in the study settings;
the widths affect only the smooth NLP graph, not the exact evaluator.

The documented Volt-watt knot has first-order smoothing bias. This executable
table makes its magnitude visible rather than treating smoothing as exact:

```@example phase_control
refinement = map((1.0, 0.5, 0.1, 0.05, 0.01)) do epsilon
    law = PiecewiseLinearLaw(
        [230.0, 240.0, 250.0], [1.0, 1.0, 0.2];
        smoothing_epsilon=epsilon)
    c = SequenceController(AverageVoltageVoltVarWatt(volt_watt=law))
    m = InverterControlMeasurement([
        240 + 0im, 240cis(-2pi/3), 240cis(2pi/3)])
    e = evaluate_exact(c, m, request, ratings)
    s = evaluate_smooth(c, m, request, ratings)
    (epsilon_V=epsilon, p_exact_W=e.p_request,
     p_smooth_W=s.p_request,
     relative_error=(e.p_request-s.p_request)/e.p_request)
end
refinement
```

### [Australia A curve corners](@id australia-a-curve-corners)

For the Australia A curves listed in [parameter selection](../ibr/parameter_selection.md),
the default softplus formulation rounds both sides of each corner. For an
isolated corner with a slope change ``\Delta m``, its signed ordinate error is
approximately ``\Delta m\,\epsilon\ln 2``; the other corners contribute
exponentially small tails when separated by many smoothing widths. Multiply
by `q_scale` for vars or `p_rated` for watts on the rated basis. This formula
is specific to softplus, not every supported smoothing formulation.

With `q_scale = p_rated = S` and `smoothing_epsilon=0.05` V:

| Curve and voltage | Smooth minus exact (% of S) |
| --- | ---: |
| Volt-var, 220 V | +0.1173% |
| Volt-var, 240 V | −0.1155% |
| Volt-var, 258 V | +0.1155% |
| Volt-watt, 253 V | −0.3961% |
| Volt-watt, 260 V | +0.3961% |

At 260 V the smooth volt-watt request is therefore about **20.3961% of rated
power**, compared with the original curve's 20%. The deviation is 0.3961
percentage points of rating, not 0.3961% of the curtailed output. The smooth
request is not a guaranteed upper bound on the original piecewise-linear
ceiling. Physical apparent-power and current limits remain separately enforced.
Saturation or limited DC availability can mask these request deviations in the
achieved terminal power.

This executable refinement table isolates the curve requests with a deliberately
nonbinding command rating. It does not evaluate composed PCC allocation:

```@example australia_a_corners
using PowerOptLab
corner_rows = []
for epsilon in (0.05, 0.025, 0.0125)
    vv = PiecewiseLinearLaw([207.,220.,240.,258.], [.44,0.,0.,-.60];
        smoothing_epsilon=epsilon)
    vw = PiecewiseLinearLaw([253.,260.], [1.,.2]; smoothing_epsilon=epsilon)
    request = InverterControlRequest(p_available=20_000., p_rated=10_000., q_scale=10_000.)
    ratings = InverterControlRatings(s_max=100_000.)
    for (quantity, policy, voltages) in (
            (:Q, AverageVoltageVoltVarWatt(volt_var=vv), (220.,240.,258.)),
            (:P, AverageVoltageVoltVarWatt(volt_watt=vw,volt_watt_basis=:rated), (253.,260.)))
        controller = SequenceController(policy)
        for v in voltages
            measurement = InverterControlMeasurement([v+0im,v*cis(-2pi/3),v*cis(2pi/3)])
            exact = evaluate_exact(controller,measurement,request,ratings)
            smooth = evaluate_smooth(controller,measurement,request,ratings)
            error = quantity === :Q ? smooth.q_request-exact.q_request :
                                     smooth.p_request-exact.p_request
            push!(corner_rows,(epsilon_V=epsilon,quantity=quantity,voltage_V=v,
                               error_percent_rating=100error/10_000))
        end
    end
end
corner_rows
```

Halving the width approximately halves these corner errors. Select the width
from the required power-error budget and verify refinement in the composed
network model. These are numerical model checks, not an assessment of
AS/NZS 4777.2 certification or dynamic response tolerances.

The equal-severity conflict is also an intentional smooth control transition:

```@example phase_control
conflict_only = SequenceController(WorstPhaseVoltVarWatt(
    volt_var=volt_var, conflict_policy=:dominant))
[(vmin_V=v, q_var=evaluate_exact(
    conflict_only,
    InverterControlMeasurement([
        245cis(0.05), v*cis(-2.15), 230cis(2.0)]),
    request, ratings).q_request) for v in (214.8, 215.0, 215.2)]
```

PowerOptLab converts these widths with the model bases inside the supported
per-unit formulation. The controller parameters and extracted results retain
SI semantics.

`solve_controlled_inverter` requires `per_unit=true`. Raw-SI stamping of this
coupled nonlinear controller is deliberately rejected because saturated cases
do not have sufficiently reliable Ipopt convergence for scientific use. This
restriction does not change the SI units of controller parameters or returned
results, and it does not restrict the uncoupled exact and smooth numeric
evaluators. The underlying `AdvancedInverter` retains its separate raw-SI
support.

### Differentiable magnitude representation

These controller expressions use the shared function-formulation primitives:
`AlgebraicFormulation` selectors and upper/lower `MagnitudeApproximation` norms.
PWL curves select their own family, with BMOPFTools softplus as the default.
See [the integration map](../formulations/controllers.md#Shared-controller-primitives)
for the shared operations, preserved settings and exact-root boundary.

The representation depends on the quantity's role:

| Quantity | Representation | Approximation |
|---|---|---|
| Provably zero offset | Literal zero | Exact; no auxiliary constraint |
| Phase and positive-sequence voltage magnitude | Scaled nonnegative squared root | Exact at a feasible point; intended for energized voltages |
| Current/power magnitude in a capability denominator | ``\sqrt{x+\epsilon_n^2}`` | Upper norm; excess at most ``\epsilon_n`` |
| Negative-sequence voltage magnitude | BMOPFTools shifted `smooth_norm` | Underestimate by at most its declared voltage width; zero at balance |
| Min/max selectors | Direct ``\sqrt{(a-b)^2+\epsilon^2}`` expressions | Selector deviation at most ``\epsilon/2`` |
| Watt/var-priority remaining capacity | Scaled nonnegative squared root | Retains the capability-circle domain and declared priority headroom |

For capability norms, ``\epsilon_n=\epsilon_I/4`` or ``\epsilon_S/4`` in the
appropriate working units. Upper norms cannot enlarge a current command by
underestimating its denominator. Hard current, apparent-power and ripple limits
remain exact squared inequalities.

Repeated nonlinear expressions are stored through normalized definitions
``y=f(x)/s`` and used as ``s y``. Their defining row has derivative one with
respect to ``y`` even at zero. These definitions keep the expression graph
compact without the zero-gradient defect of ``y^2=0``. They do not introduce a
new physical constraint or approximate ``f`` further.

For negative-sequence droop, the shifted voltage width is
``0.1\epsilon_\eta U_{floor}``, where ``\epsilon_\eta`` is the gain curve's
`smoothing_epsilon`. Thus the error in ``\eta`` is bounded by
``0.1\epsilon_\eta`` even at the voltage floor. This is a bound on the measured
unbalance input, not an equilibrium-error bound.

The plant-aware allocator approximates positive headroom with
``(h+\sqrt{h^2+\epsilon^2})/2``. This can exceed ``\max(h,0)`` by at most
``\epsilon/2``; the exact physical inequalities therefore remain necessary.
Nonnegative scale factors are combined with

```math
c_\delta(a,b)=\frac{ab}{\operatorname{smax}_\delta(a,b)},\qquad a,b\ge0.
```

It satisfies ``0\le c_\delta(a,b)\le\min(a,b)`` and has deficit at most
``\delta/2``. Unlike ordinary smooth minimum, it cannot reverse the command at
zero headroom. Its dimensionless width is ``\epsilon_I/I_{max}`` for current
checks and ``\epsilon_S/S_{max}`` for apparent/ripple-power checks. These ratios,
and all physical smoothing widths, are independent of the arbitrary OPF power
base. Per-operator bounds accumulate through the controller; they are not an
end-to-end network-equilibrium certificate.

Each solve uses the requested fixed smoothing parameters. There is no automatic
continuation, retry or exact-law re-solve. Regression checks cover original
constraint residuals, SI capability limits, exact-versus-smooth commands at the
solved point, perturbed starts and alternative per-unit bases. See
[the design note](@ref ibr-phase-aware-control-laws).

## Compose with the physical inverter

```@example phase_control
using BMOPFTools: parse_bmopf

network = parse_bmopf("""
{"bus":{
  "grid":{"terminal_names":["a","b","c","n"],"perfectly_grounded_terminals":["n"]},
  "poc":{"terminal_names":["a","b","c","n"],"perfectly_grounded_terminals":["n"],
         "v_min":[180,180,180],"v_max":[270,270,270]}},
 "voltage_source":{"vs":{"bus":"grid","terminal_map":["a","b","c"],
   "v_magnitude":[245,215,230],"v_angle":[0.05,-2.15,2.0]}},
 "linecode":{"lc":{"R_series_1_1":0.05,"R_series_2_2":0.05,
   "R_series_3_3":0.05,"R_series_4_4":0.05}},
 "line":{"l1":{"bus_from":"grid","bus_to":"poc",
   "terminal_map_from":["a","b","c","n"],
   "terminal_map_to":["a","b","c","n"],"linecode":"lc","length":1}}}
"""; from_string=true)

inverter = AdvancedInverter(
    id="pv", bus="poc", phase_terminals=["a", "b", "c"], neutral="n",
    topology=:THREE_LEG, s_max=20e3, i_max=40.0,
    v_dc=700.0, c_dc=1.1e-3,
    r_filter=0.05, x_filter=0.15)

device = ControlledDevice(inverter, controller)
result = solve_controlled_inverter(
    network, device, request;
    solver_options=("max_iter" => 500, "tol" => 1e-8))

(status=result.termination_status,
 poc_power=result.plant.p_poc,
 converter_apparent_power=abs(result.converter_terminal.total_power),
 current_scale=result.control.current_scale,
 exact_smooth_current_error=result.exact_smooth_current_residual)
```

The converter-referred capability backoff remains publishable through PV
oversizing. The following table is regenerated by Documenter:

```@example phase_control
saturation_controller = SequenceController(AverageVoltageVoltVarWatt())
map((18e3, 22e3, 30e3)) do available
    r = solve_controlled_inverter(
        network, ControlledDevice(inverter, saturation_controller),
        InverterControlRequest(
            p_available=available, p_rated=available, q_scale=0.0);
        solver_options=("max_iter" => 500, "tol" => 1e-8))
    (p_available_W=available, status=r.termination_status,
     converter_apparent_power_VA=
         round(abs(r.converter_terminal.total_power); digits=2),
     current_scale=round(r.control.current_scale; digits=6))
end
```

`current_target=:converter` constrains the converter-side leg-current handles;
`current_target=:grid` constrains the grid-side current after the output filter.
The former most directly controls semiconductor current. The latter most
directly realizes the current seen by the network and is meaningful for LCL
filters, where shunt current separates the two locations.

The limiter reconstructs all three target currents and applies per-leg ratings,
never a positive-sequence or aggregate-current proxy. Its final plant-aware
backoff checks converter and grid currents separately, including LCL shunt
current, and checks apparent power at `plant.power_limit_location`: converter
terminals by default, or net PCC exchange for `:poc`. PCC protection uses the
physical device voltage reference and includes the separate PCC shunt even if
the controller senses a different reference. If `dv2_max` is declared,
it also backs off against the corresponding 2ω-power allowance
``2\omega C_{dc}V_{dc}\Delta V_{2,max}``. This prevents ordinary saturation
from becoming an infeasible command equality; the exact plant inequalities
remain authoritative backstops.

`i_max` and `i_grid_max` can both be omitted. The target-current limiter is
then bypassed; the selected apparent-power backoff and other declared plant
limits remain active. With only one arm rating, that arm is still checked.
`InverterControlRatings.i_scale` supplies finite numerical scaling and smoothing
widths independently of the optional `i_max`; it never imposes a hidden current
bound. Existing finite current ratings retain their previous scaling defaults.
In converter mode, the preliminary positive-sequence P/Q allocation retains
its `s_max` command budget and priority policy; command-space power is not a
second converter-terminal capability circle. Current target and power-limit location are
independent choices. Exact replay applies the same physical boundary and shunt
offset as the smooth plant-aware backoff.

In default converter mode, the plant-aware step retains its conservative
triangle-bound scalar allocation. In `power_limit_location=:poc` mode, a
**terminal P/Q saturation policy** replaces both the preliminary command-space
power/current caps and the final triangle backoff:

1. Interpret the voltage-curve outputs as requests for net terminal P and Q.
   DC availability uses `p_dc - p_poc`, so filter and converter losses are
   accounted for once. Unavoidable loss imports remain unscaled.
2. Construct the zero-service grid-current anchor that imports those losses
   and compensates the separate PCC shunt. For a three-leg LCL plant,
   `I0_grid = -I0_filter_capacitor`; the positive-sequence compensation also
   accounts for that zero-sequence power. Net anchor Q is zero.
3. Allocate services along affine current directions. `pq_priority=:var`
   allocates Q first, then P without changing the retained Q; `:watt` allocates
   P first, then Q without changing retained P. `:proportional` scales requested
   service P and Q together. Each stage takes the largest fraction in `[0,1]`
   satisfying the actual complex PCC circle, every supplied converter/grid
   phase-current rating (including configured PWM reserves), and `dv2_max`.
4. Negative-sequence support is defined on the grid side in PCC mode. Its
   accompanying positive-sequence compensation keeps total terminal P/Q
   unchanged. `SequencePriorityLimiter(priority=:balance)` allocates this
   service first; `:power` allocates it after P/Q. `CommonScaleLimiter` with
   proportional P/Q scales all three services together; with watt/var priority
   it allocates negative-sequence support last.
5. Translate grid commands to converter commands using
   `I_converter = I_grid + I_filter_capacitor`. The choice of `current_target`
   changes the commanded arm, not the terminal P/Q policy. Compensation is
   never included in the scalable service request.

The per-stage law is the largest `t` such that `|a+t*b|² <= limit²`, including
its complex cross term. It admits inward motion from a saturated anchor and
therefore retains cancellation that a triangle-inequality bound would discard. This is
an explicitly staged priority policy, not global optimization over all P/Q
and sequence choices: a higher-priority service is allocated with later
services initially zero. It does not invent additional reactive service to
increase the achievable active power.

The smooth stamp approximates that scalar law in dimensionless coordinates.
With `h=1-|a/limit|²`, `c=Re(a*conj(b))/limit²`, and `d=|b/limit|²`,
it takes the nonnegative outer root of
`(d+delta)*t² + 2*(c+delta)*t = h`, where `delta=epsilon²`, and smoothly
clips it to one. Increasing the two coefficients makes the approximation
conservative for nonnegative `t`; retaining the signed cross term allows
inward motion. Exact replay uses the unperturbed quadratic boundary directly.
Controller current equalities are normalized to a device current scale so
changing the network power base does not dilute their physical accuracy.


**Operating domain:** the compensated zero-service anchor must itself satisfy
the declared current/ripple limits, and `|U1| >= power_voltage_floor`. Otherwise
the controlled snapshot is infeasible (exact replay raises an error). A
compensating dispatch elsewhere in the full physical capability region can
still exist; use `ConstrainedInverter` to optimize that region. The controller
does not allocate modulation, capacitor-thermal or switching-voltage headroom;
those hard plant limits may also make a snapshot infeasible.

`priority_headroom_fraction` remains a converter-mode setting; PCC mode
uses the physical intersections without that fixed reserve. Its smoothing
widths control only the interior approximation.

In PCC mode, `p_request` and `q_request` are the pre-saturation net terminal
requests. `power_scale` and the compatibility field `current_scale` both report
the retained service-P/Q magnitude divided by its requested magnitude, excluding
loss import and filter compensation. They are not a common multiplier on the
actual phase currents. Fleet rows identify `control_power_basis=:net_poc` and
`pq_priority`; their negative-sequence scale uses grid current, excluding LCL
compensation. Command-space `sequence_power`/`total_power` remain diagnostics at
the selected current target; `plant.p_poc`/`q_poc` are authoritative net powers.

In converter mode, final physical backoff can still curtail both P and Q after
the preliminary P/Q priority allocation.

The plant remains responsible for filter KVL, internal voltage, modulation,
apparent power, conductor currents, losses, negative-sequence limits, 2ω ripple,
and DC-capacitor constraints. No parallel current-injection plant is introduced.

For simultaneous network snapshots with many controlled devices, use
[`ControlledInverterFleetSpec`](@ref) and
[`solve_controlled_inverter_fleet`](@ref). The [network-scale study
contract](../ibr/network_control_studies.md) explains native-IBR replacement,
objective semantics, tidy extraction, and verification obligations.

[`ControlledInverterResult`](@ref) contains:

- `plant`: the usual advanced-inverter result tuple;
- `control`: the solved smooth command and local measurements;
- `converter_terminal`: actual converter-terminal phase/sequence phasors and
  powers derived from the plant solution;
- `grid_phase_current`: actual post-filter grid-current phasors;
- `exact_control`: the exact law reevaluated at the solved phasor;
- `exact_smooth_current_residual`: maximum phase-current command difference;
  outside the publication gate unless `exact_smooth_current_tolerance` (A) is
  passed to the solver, which adds it as an `exact_smooth_current_residual`
  check;
- `bus` and `solve`: the network result and structured solve status.

Result extraction reads the stamped JuMP graph directly. `exact_control`
reevaluates the idealized reference law at the solved phasor, including the
selected terminal allocation or converter backoff. Agreement checks the
implementation and smoothing; it is not validation against manufacturer firmware.

!!! warning "What the exact/smooth residual does and does not bound"
    Both laws are evaluated at the **smooth model's own solved operating
    point**, and the exact law reuses that solve's converter voltage, converter
    current, and grid current. `exact_smooth_current_residual` therefore bounds
    the smoothing error of the controller algebra — PWL corners, smooth
    selectors, lifted magnitudes — given the plant solution. It does not bound
    the distance between the exact-law network equilibrium and the smooth-law
    network equilibrium, because a firmware controller iterating against the
    real network would settle at a different voltage.

    For a separate network equilibrium calculation, use
    [`solve_inverter_control_network_fixed_point`](@ref), or
    [`solve_controlled_inverter_fleet_network_fixed_point`](@ref) for several
    inverters. These routines evaluate the exact law, fix its current targets
    and solve the physical network repeatedly. Compare the returned voltage and
    current differences only after checking convergence, cycling and plant-solve
    status. The [equilibrium comparison guide](../ibr/closed_loop_evidence.md)
    describes the inputs and results. This is a quasi-static calculation; it
    does not establish dynamic stability or uniqueness. Local
    Volt-var droop is known to have equilibrium existence, uniqueness, and
    convergence conditions of its own; see Farivar, Chen, and Low and Zhu and
    Liu in [IBR references](@ref ibr-references).

`converter_terminal` is the authoritative power record. It computes

```math
S_{conv}=\sum_\phi U_{conv,\phi}I_{conv,\phi}^*,\qquad
S_k=3U_{conv,k}I_{conv,k}^*.
```

Its zero-, positive-, and negative-sequence powers sum to total converter power.
The `control.sequence_power`, `control.total_power`, and `control.ripple_power`
fields instead describe the commanded current together with the measured POC
voltage. They are useful controller diagnostics, but are not converter powers
when an L or LCL filter introduces voltage drop, loss, or shunt current.

## Verification and validation

The canonical claim-to-test matrix, tolerances, OpenDSS scope, topology
reduction boundary, and publication gate live in
[Verification and benchmark cases](@ref ibr-verification). The controller tests
include dominant-conflict continuity, PWL-width refinement, all P/Q priorities,
rated-versus-available Volt-watt at partial irradiance, binding converter
apparent power, binding DC ripple, full stamped current phasors at converter and
grid targets, loss-versus-zero objective invariance, common-mode
(zero-sequence) invariance of the sequence-referred law, and sign safety of the
capability backoff when a per-leg limit is already exhausted. The P/Q-priority
regression sweeps the exact and smooth local laws over DC/AC ratios from 0.9
through 1.4, including a non-zero var request and the exact 1.0 transition. A
stamped saturated ratio of 1.1 is then solved for every priority in the
supported per-unit formulation. This crosses the capability boundary without
making the lightweight unit suite a broad Ipopt stress test. Raw-SI controller
stamping is outside the supported scope and is covered by a fail-fast API test.

### What OpenDSS does and does not validate

The OpenDSS case is intentionally balanced. Under balance, worst-phase,
average-voltage, and positive-sequence Volt-watt references coincide, while
`I2=0`. It therefore validates PWL convention, units, sign, available-power
scaling, rated-power scaling at partial irradiance, network/controller
fixed-point coupling, and the slope-to-saturation transition against an
independent implementation. It does not validate the
new negative-sequence law or three-leg feasibility under unbalance because
OpenDSS `InvControl` does not implement that law.

The BMOPFTools suite already validates its conventional single-phase, per-phase
four-leg, and averaged three-phase droop models against OpenDSS across deadband,
slope, and saturation regimes. PowerOptLab reuses that established oracle
pattern rather than duplicating the full upstream matrix.

Likewise, the four-leg/three-single-phase reduction is valid only for the
balanced fundamental-frequency AC case with identical phase plants and a slack
neutral. Three independent DC links do not reproduce a shared four-leg DC bus,
carrier-current correlation, capacitor heating, or neutral-leg loss. Under
unbalance, a four-leg inverter can exchange zero-sequence current and the simple
reduction is not a valid reference.

### Publication gate

Before drawing control or hardware conclusions, each selected law must pass:

1. exact/smooth residual sweeps at every PWL knot and on both sides of each
   limiter transition;
2. balanced, pure-negative-sequence, mixed-sequence, and phase-regime-conflict
   cases;
3. global-angle, cyclic-phase, and common-mode metamorphic checks, plus the
   supported-unit boundary check;
4. conductor KCL, sequence-power, filter-power, switching, and capacitor
   residual checks from the physical plant;
5. multiple physically sensible Ipopt starts for claimed boundary points;
6. smoothing-width refinement demonstrating convergence of scientific
   observables; and
7. an averaged or switched time-domain comparison for representative
   current-limited and ripple-limited points.

OpenDSS is a fundamental-frequency network/control oracle, not an EMT or
DC-capacitor oracle. DC-link sizing claims still require the higher-fidelity
validation described in [Verification and benchmark cases](@ref
ibr-verification).

## Study boundary

`InverterControlRequest.p_available` currently represents non-negative PV active-
power availability at the DC terminals; device rows report `p_dc_W` and
`dc_availability_margin_W = p_available - p_dc`. Battery operation is outside the scope of the present
control-law program. Fleet-level replacement of native BMOPFTools IBRs is
handled by [`solve_controlled_inverter_fleet`](@ref), described in
[Fleet and hardware studies](@ref ibr-network-control-studies); dataset fields
do not belong in the local law.

For hardware comparisons, retain at least converter/grid phase currents,
converter-terminal total and sequence powers, `current_scale`, `power_scale`,
`i_positive`, `i_negative`, `ripple`, `dv2`, `i_cap`, capacitor loss, switching
margin, curtailment, and the exact/smooth residual. Compare controls first with
fixed hardware, then perform outer sweeps over `i_max`, `c_dc`, and capacitor
ripple-current rating.

## API reference

The [phase-aware control API](../api/inverter_controls.md) lists the public types, functions and result fields
for this guide.

The voltage-only `evaluate_exact(controller, measurement, request, ratings)`
remains the standalone current-target reference law. It lacks the filter and
loss measurements required for composed PCC allocation. Likewise, standalone
voltage-only Jacobians are not Jacobians of the PCC controller. The fleet
loop-gain helper rejects PCC devices until plant-measurement sensitivities are
provided; plant-backed fixed-point replay supports the composed PCC policy.
