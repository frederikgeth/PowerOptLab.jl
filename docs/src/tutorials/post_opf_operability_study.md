# Post-OPF operability study

<!-- study-executable -->

> **Audience:** power-system and optimization researchers · **Scope:** one
> solved static equilibrium of a network with a voltage source and static
> loads, and the loading path through it.

This tutorial is for a reader who has a solved power-flow or OPF voltage
profile and wants to know what can be claimed about it. You audit three
operating points of one small feeder: one that passes, one that violates a
voltage limit, and one that satisfies the network equations on the low-voltage
side of the nose curve. You then trace the loading path to the point of maximum
loading and compare every result with a closed-form answer.

The feeder has a closed-form solution, so each number on this page can be
checked by hand. The [operability guide](../problems/operability.md) explains
the model and the literature behind each check, and the
[operability reference](../problems/operability_reference.md) lists every
option and result field.

!!! note "Prerequisites"
    A checkout with the [pinned dependencies installed](../getting_started.md).
    The page solves about 40 small power flows and runs in under a minute
    after compilation. Run it with
    `julia --project=. scripts/run_study_tutorials.jl`, or paste the Julia
    blocks into a fresh session in order. CI executes the published blocks on
    Julia 1.10 and the current stable release.

## Build the teaching feeder

The data are synthetic. A 230 V source supplies one constant-power load
through a phase conductor and a neutral conductor of 0.05 Ω each. Only the
source neutral is grounded, so the neutral at the load floats and its
potential is part of the solution.

```julia
using PowerOptLab
using BMOPFTools: parse_bmopf, solve_pf, SIUnitsScaling

function resistive_feeder(; power_w=2000.0, model="constant_power")
    parse_bmopf("""
    {"bus": {
       "grid": {"terminal_names": ["1", "n"],
                "perfectly_grounded_terminals": ["n"]},
       "loadbus": {"terminal_names": ["1", "n"]}},
     "voltage_source": {
       "supply": {"bus": "grid", "terminal_map": ["1"],
                  "v_magnitude": [230.0], "v_angle": [0.0]}},
     "linecode": {"cable": {"R_series_1_1": 0.05, "R_series_2_2": 0.05}},
     "line": {"service": {"bus_from": "grid", "bus_to": "loadbus",
               "terminal_map_from": ["1", "n"], "terminal_map_to": ["1", "n"],
               "linecode": "cable", "length": 1.0}},
     "load": {"demand": {"bus": "loadbus", "terminal_map": ["1", "n"],
               "configuration": "SINGLE_PHASE", "model": "$model",
               "p_nom": [$power_w], "q_nom": [0.0], "v_nom": [230.0]}}}
    """; from_string=true)
end

source_voltage = 230.0      # V
loop_resistance = 0.10      # Ω, phase plus neutral
```

Write ``E`` for the source voltage, ``R`` for the loop resistance, ``P`` for
the load power and ``U`` for the voltage across the load, between its phase
and neutral terminals. The load current is ``P/U``, so Kirchhoff's voltage law
around the loop gives a quadratic in ``U``:

```math
U^2 - EU + RP = 0, \qquad
U_\pm = \tfrac{1}{2}\bigl(E \pm \sqrt{E^2 - 4RP}\bigr).
```

Three consequences follow, and the rest of the page checks the software
against them.

- For ``P < E^2/(4R)`` there are two solutions. ``U_+`` is the high-voltage
  solution a feeder normally operates at; ``U_-`` is a low-voltage solution of
  the same equations.
- The two solutions meet at the **fold** (the nose of the P–V curve, also
  called the saddle-node or point of maximum loading), at
  ``P_\text{max} = E^2/(4R) = 132.25`` kW and ``U = E/2 = 115`` V. No solution
  exists above it.
- A lower voltage limit ``U \ge uE`` is met at ``P = u(1-u)E^2/R``. For
  ``u = 0.95`` this is 25.13 kW, far below the fold.

```julia
high_voltage(power_w) = (source_voltage +
    sqrt(source_voltage^2 - 4loop_resistance * power_w)) / 2
low_voltage(power_w) = source_voltage - high_voltage(power_w)
maximum_power = source_voltage^2 / (4loop_resistance)
limit_power = 0.95 * 0.05 * source_voltage^2 / loop_resistance

@assert maximum_power ≈ 132_250.0
@assert limit_power ≈ 25_127.5
```

## 1. Confirm that the network is in scope

The checker evaluates networks whose only sources are voltage sources and
whose loads follow a static law. Run the scope audit before solving. It reads
the network data only, and it reports a generator, an inverter-based resource
(IBR), an unsupported load law or a missing source as a reason instead of
evaluating part of the model.

```julia
light_net = resistive_feeder(power_w=2000.0)

scope = operability_scope_audit(light_net)
@assert scope["status"] == :supported
@assert isempty(scope["unsupported_reasons"])
scope["model_inventory"]
```

## 2. Audit a point that passes

Solve the 2 kW case and state the claims you want checked. Here the load
voltage must stay within ±5 % of 230 V, the solution must agree with the
branch that HELM (the Holomorphic Embedding Load-flow Method) constructs from
the no-load state, and the fixed-point certificate must contain it.

The solution dictionary holds SI values, so the specification names
`SIUnitsScaling`. The residual tolerance is then in amperes and singular
values are in siemens. The [guide](../problems/operability.md#Coordinates-and-scaling)
describes what changes under a per-unit policy.

```julia
light_pf = solve_pf(light_net; per_unit=false)
@assert light_pf["termination_status"] in ("LOCALLY_SOLVED", "OPTIMAL")

spec = OperabilitySpec(
    scaling_policy = SIUnitsScaling(),
    voltage_min = 0.95 * source_voltage,
    voltage_max = 1.05 * source_voltage,
    compute_helm = true,
    compute_fixed_point_certificate = true,
)

light = check_opf_operability(light_net, light_pf; spec)
@assert light.status == :pass
```

The report keeps one [`OperabilityCheck`](@ref) per claim. Print the ones
that were requested:

```julia
function print_checks(report)
    for name in sort!(collect(keys(report.checks)))
        check = report.checks[name]
        check.status == :not_applicable && continue
        println(rpad(name, 30), check.status)
    end
end

print_checks(light)
```

Each line answers a different question. `endpoint` says the voltages satisfy
Kirchhoff's current law at every non-source terminal. `jacobian_regular` says
the equations determine the voltages uniquely nearby. `helm_reachability` and
the `fixed_point_*` checks say which solution this is. The overall status is
`:pass` only because a requested claim passed and none failed or was
inconclusive.

Compare the audited voltage and the P–V slope with the closed form. Along
uniform load scaling, ``dP/dU = (E - 2U)/R``, which is negative on the
high-voltage side.

```julia
light_record = light.load_connections["demand/1"]
light_slope = light.branch_evidence["dP_dV"]["connections"]["demand/1"]

# Solved voltage against the closed form, in volts.
@assert abs(light_record["magnitude"] - high_voltage(2000.0)) < 1e-6
# Slope in W/V against (E - 2U)/R.
expected_slope = (source_voltage - 2high_voltage(2000.0)) / loop_resistance
@assert isapprox(light_slope["path_dP_dV"], expected_slope; rtol=1e-6)
@assert light_slope["classification"] == "negative_high_side_indicator"

println("load voltage  = ", round(light_record["magnitude"]; digits=3), " V")
println("dP/dU on path = ", round(light_slope["path_dP_dV"]; digits=1), " W/V")
```

The load voltage is 229.127 V and the slope is −2282.5 W/V, as the closed
form gives.

## 3. Audit a point that violates a limit

Raise the load to 40 kW. The power flow still converges, and the high-voltage
solution is 211.05 V, below the 218.5 V limit.

```julia
heavy_power = 40_000.0
heavy_net = resistive_feeder(power_w=heavy_power)
heavy_pf = solve_pf(heavy_net; per_unit=false)
@assert heavy_pf["termination_status"] in ("LOCALLY_SOLVED", "OPTIMAL")

heavy = check_opf_operability(heavy_net, heavy_pf; spec)
@assert heavy.status == :fail
@assert heavy.checks["terminal_voltage_bounds"].status == :fail
@assert heavy.checks["endpoint"].status == :pass
@assert heavy.checks["helm_reachability"].status == :pass
@assert heavy.checks["fixed_point_certificate"].status == :pass
@assert abs(heavy.load_connections["demand/1"]["magnitude"] -
            high_voltage(heavy_power)) < 1e-6

print_checks(heavy)
```

The status is `:fail`, and the check that failed is named. The point is still
a valid, regular equilibrium on the branch connected to no load; it is outside
the declared voltage range. A study table should keep that distinction, which
is why the report does not collapse the checks into one flag.

## 4. Audit the low-voltage solution

The 40 kW network has a second solution at ``U_- = 18.95`` V. Build it from
the closed form and audit it. The loop is resistive, so the voltages are real
and the two conductors share the drop equally.

```julia
function with_load_voltage(solution, load_voltage)
    point = deepcopy(solution)
    neutral = (source_voltage - load_voltage) / 2
    point["bus"]["loadbus"]["1"]["vr"] = source_voltage - neutral
    point["bus"]["loadbus"]["n"]["vr"] = neutral
    point["bus"]["loadbus"]["1"]["vi"] = 0.0
    point["bus"]["loadbus"]["n"]["vi"] = 0.0
    point
end

low_pf = with_load_voltage(heavy_pf, low_voltage(heavy_power))
branch_spec = OperabilitySpec(
    scaling_policy = SIUnitsScaling(),
    compute_helm = true,
    compute_fixed_point_certificate = true,
)
low = check_opf_operability(heavy_net, low_pf; spec=branch_spec)

@assert low.checks["endpoint"].status == :pass
@assert low.checks["jacobian_regular"].status == :pass
@assert low.checks["helm_reachability"].status == :fail
@assert low.checks["fixed_point_certificate"].status == :inconclusive
@assert low.status == :fail

low_slope = low.branch_evidence["dP_dV"]["connections"]["demand/1"]
@assert low_slope["classification"] == "positive_low_side_indicator"
@assert isapprox(low_slope["path_dP_dV"],
    (source_voltage - 2low_voltage(heavy_power)) / loop_resistance; rtol=1e-6)

print_checks(low)
```

No voltage limit was declared here, so the outcome rests on branch evidence
alone. The residual check passes and the Jacobian is regular: a residual test
cannot tell the two solutions apart. Two other checks do.

- `helm_reachability` fails. HELM converges, but to the 211.05 V solution, so
  the audited voltages are not on the branch connected to no load.
- The slope ``dP/dU`` is positive, +1920.9 W/V: along this path, more load
  power goes with a higher voltage.

The fixed-point certificate is `:inconclusive`, not `:fail`. It is a
sufficient condition, so a candidate outside its region has not been shown to
be wrong.

## 5. Trace the loading path to the fold

A snapshot says nothing about how far the point is from a limit. Continuation
answers that for one declared direction: scale every load by ``\lambda``, with
``\lambda = 0`` the no-load network and ``\lambda = 1`` the audited point, and
follow the solution as ``\lambda`` changes.

`continue_opf_operability_pseudo_arclength` treats ``\lambda`` as an unknown,
so the trace passes through the fold and returns along the low-voltage branch.
With `stop_at_target=false` it continues past ``\lambda = 1``. In ``\lambda``
the closed-form limit crossing is at ``25.13/40 = 0.628`` and the fold at
``132.25/40 = 3.306``.

```julia
trace = continue_opf_operability_pseudo_arclength(heavy_net, heavy_pf;
    spec,
    continuation = OperabilityPseudoArclengthSpec(max_steps=400),
    stop_at_target = false)

fold_lambda = maximum_power / heavy_power       # 3.30625
limit_lambda = limit_power / heavy_power        # 0.6281875

fold_event = only(event for event in trace.events
                  if event["kind"] == "fold_candidate")
localized = fold_event["fold_localization"]
@assert localized["status"] == :pass
# The bordered fold equations are solved to 1e-8; λ is dimensionless.
@assert abs(localized["lambda"] - fold_lambda) < 1e-8

margin = operability_continuation_margin(trace)
@assert margin["mechanism"] == :voltage_limit
@assert margin["pre_reference"]
@assert margin["lambda_bracket"][1] < limit_lambda <= margin["lambda_bracket"][2]

println("fold: λ = ", round(localized["lambda"]; digits=6),
        " (closed form ", fold_lambda, ")")
println("first boundary: ", margin["mechanism"], " in λ ∈ ",
        round.(margin["lambda_bracket"]; digits=3),
        " (closed form ", round(limit_lambda; digits=4), ")")
```

The margin summary reports the first boundary met on the trace. Here that is
the voltage limit, and it lies before the audited point (`pre_reference`),
which agrees with the failed check in step 3. The fold is five times further
along the path, so on this feeder the voltage limit, not loss of solvability,
is what restricts loading.

The two boundaries are located with different precision. The fold is solved
for, and matches the closed form to better than ``10^{-8}``. A voltage-limit
event is the first accepted trace point beyond the limit, so the summary gives
a bracket: here ``\lambda \in (0.598, 0.698)``, which contains the closed-form
0.628. Reduce `max_step` to narrow it.

![Load voltage against load power for the teaching feeder, with the traced path on the closed-form nose curve, the three audited points, the voltage limit and the fold; a second panel shows the smallest singular value of the Jacobian falling to zero at the fold](../assets/studies/operability-nose-curve.svg)

*Figure 1. Top: the traced path (dots) lies on the closed-form curve (line).
The 2 kW point is inside the voltage range, the 40 kW point is below it, and
the 18.95 V point is the second solution of the 40 kW network. Bottom: the
smallest singular value of the Jacobian reaches zero at the fold and is far
from zero on both branches away from it.*

```julia
load_voltage_at(voltages) =
    abs(voltages[("loadbus", "1")] - voltages[("loadbus", "n")])
trace_power_w = heavy_power .* trace.lambdas
trace_voltage_v = load_voltage_at.(trace.node_voltages)
trace_sigma_min = trace.singular_values

# Every traced point satisfies the closed-form quadratic, in volts squared.
@assert all(abs(u^2 - source_voltage * u + loop_resistance * p) < 1e-4
            for (u, p) in zip(trace_voltage_v, trace_power_w))
@assert minimum(trace_voltage_v) < 115.0 < maximum(trace_voltage_v)
```

## 6. Compare the evidence as loading approaches the fold

The checks do not all stay conclusive up to the fold. Repeat the audit on the
high-voltage solution from 5 % to 99 % of ``P_\text{max}``, without voltage
limits, and record each status.

```julia
loading_fractions = vcat(collect(0.05:0.05:0.95), 0.99)
evidence_names = ["endpoint", "jacobian_regular", "helm_reachability",
                  "fixed_point_certificate", "fixed_point_euclidean_region"]
evidence_status = Dict(name => Symbol[] for name in evidence_names)
for fraction in loading_fractions
    net = resistive_feeder(power_w=fraction * maximum_power)
    pf = solve_pf(net; per_unit=false)
    @assert pf["termination_status"] in ("LOCALLY_SOLVED", "OPTIMAL")
    report = check_opf_operability(net, pf; spec=branch_spec)
    for name in evidence_names
        push!(evidence_status[name], report.checks[name].status)
    end
end

last_pass(name) = loading_fractions[findlast(==(:pass), evidence_status[name])]
@assert all(==(:pass), evidence_status["endpoint"])
@assert all(==(:pass), evidence_status["jacobian_regular"])
@assert all(==(:pass), evidence_status["fixed_point_certificate"])
@assert all(status in (:pass, :inconclusive)
            for name in evidence_names for status in evidence_status[name])
@assert last_pass("fixed_point_euclidean_region") < last_pass("helm_reachability") < 0.99

for name in evidence_names
    println(rpad(name, 30), "passes up to ", last_pass(name), " of maximum power")
end
```

![Status of five checks on the high-voltage solution at loadings from 5 to 99 percent of maximum power: the endpoint, Jacobian and componentwise certificate checks pass throughout, HELM at order 40 and the Euclidean-ball certificate become inconclusive before the fold](../assets/studies/operability-evidence-coverage.svg)

*Figure 2. Checks on the high-voltage solution of the teaching feeder. An open
square is `:inconclusive`: the check could not conclude, which is not evidence
against the point.*

Every one of these points is a valid high-voltage solution, so each
`:inconclusive` marks the reach of a method, not a problem with the point.
On this feeder the componentwise certificate holds at 99 % of maximum power,
HELM at the default order of 40 converges up to 90 %, and the Euclidean-ball
certificate holds up to 75 %. These reaches are measured on this two-terminal
feeder with the sampled loadings above; they have not been characterized on
larger networks.

The Jacobian check passes at 99 % of maximum power. It tests whether the
smallest singular value is numerically zero, so it detects a fold and does not
measure the distance to one. Use the continuation margin for distance.

## 7. Produce one row per case

`operability_snapshot_row` projects a report onto a flat record for a study
table. Label each row yourself; the checker evaluates one network and one
solution at a time and attaches no contingency or time index.

```julia
rows = [
    operability_snapshot_row(light; snapshot_id="light_2kW"),
    operability_snapshot_row(heavy; snapshot_id="heavy_40kW"),
    operability_snapshot_row(low; snapshot_id="heavy_40kW_low_voltage"),
]

@assert [row.status for row in rows] == [:pass, :fail, :fail]
@assert rows[1].maximum_vuf_status == :not_applicable   # no three-phase bus
@assert rows[3].low_side_indicator_count == 1
@assert all(row.claim_scope == "one_solved_equilibrium_only" for row in rows)

for row in rows
    println(rpad(row.snapshot_id, 24), rpad(row.status, 6),
            " U = ", round(row.minimum_terminal_voltage; digits=2), " V",
            "  limits: ", row.terminal_voltage_bounds_status,
            "  HELM: ", row.helm_reachability_status)
end
```

Keep the upstream record with the rows. It names the BMOPFTools version and
the functions that supplied the network equations.

```julia
upstream = operability_upstream_audit()
@assert upstream["compatibility_status"] == :supported
@assert rows[1].upstream_adapter_fingerprint == upstream["adapter_fingerprint"]
```

## 8. Compare finite stress directions and load models

A stress campaign re-solves the network at chosen load scales along named
directions and audits each solution. You supply the solver. The first
direction scales active and reactive power together; the second removes the
reactive part, which here is zero, so the two agree.

```julia
directions = [
    OperabilityStressDirection(:uniform),
    OperabilityStressDirection(:reactive_removed; p_scale=1.0, q_scale=0.0),
]
stress_spec = OperabilitySpec(scaling_policy=SIUnitsScaling(),
                              compute_fixed_point_certificate=true)
solve = network -> solve_pf(network; per_unit=false)

stress_rows = operability_stress_rows(light_net, light_pf;
    spec=stress_spec, directions, lambdas=[0.0, 0.5, 1.0], solve)

stress_summary = operability_stress_summary(stress_rows)
@assert length(stress_rows) == 6
@assert all(row.status == :pass for row in stress_rows)
@assert all(row.boundary_status == :not_observed for row in stress_summary)
```

`:not_observed` means none of the six solved points failed or was
inconclusive. It does not mean
the margin is unlimited: the grid stops at ``\lambda = 1``.

The load law changes the answer, so run the same campaign under an
alternative law and keep the model label. A constant-current load draws less
power as its voltage falls and gives a different equilibrium.

```julia
current_net = resistive_feeder(model="constant_current")
current_pf = solve(current_net)
current_rows = operability_stress_rows(current_net, current_pf;
    spec=stress_spec, directions, lambdas=[0.0, 0.5, 1.0], solve)

ensemble = operability_stress_ensemble_rows(Dict(
    "constant_power" => stress_rows,
    "constant_current" => current_rows,
))
@assert all(row.status == :pass for row in ensemble)
@assert length(ensemble) == 4
```

The ensemble is a comparison of the declared models. It is not a guarantee
over a set of uncertain load models.

## 9. Handle a network that is out of scope

A network without a voltage source has no prescribed voltage reference, so
the equations the checker audits are not defined. The result is
`:not_applicable` with the reason.

```julia
unsupported_net = deepcopy(light_net)
delete!(unsupported_net, "voltage_source")
unsupported = check_opf_operability(unsupported_net, light_pf; spec)

@assert unsupported.status == :not_applicable
@assert !isempty(unsupported.unsupported)
unsupported.unsupported
```

`:not_applicable` is neither a pass nor a failed solve. It means no claim was
evaluated. A network with a `generator` or `ibr` entry gets the same status,
because their equations are not part of the audited model.

A fixed injection can still be audited when a constant-power source is an
acceptable model of it. Enter it as a load with negative power; the loop
equation then gives ``U = \tfrac12\bigl(E + \sqrt{E^2 + 4R\lvert P\rvert}\bigr)``.

```julia
export_net = resistive_feeder(power_w=-5000.0)
export_report = check_opf_operability(export_net, solve(export_net); spec)
export_voltage = (source_voltage +
    sqrt(source_voltage^2 + 4loop_resistance * 5000.0)) / 2

@assert export_report.status == :pass
@assert abs(export_report.load_connections["demand/1"]["magnitude"] -
            export_voltage) < 1e-6
```

This audits a 5 kW injection at a fixed setpoint. It does not represent a
current limit or a volt-var or volt-watt response, which change the
equilibrium equations.

## What to record

For each audited point, keep:

1. the network identifier and where the solution came from;
2. the scaling policy, and the voltage and current bases for a per-unit
   policy;
3. the residual tolerance and the voltage and unbalance limits that were
   declared;
4. the snapshot row, and the detailed check records for any check that did
   not pass;
5. for a continuation, the stress direction, step limits and the margin
   summary with its bracket; and
6. the upstream record.

## Next steps

- [Operability guide](../problems/operability.md): the equations, what each
  check establishes, and the literature.
- [Operability reference](../problems/operability_reference.md): options,
  check names, result fields and cost.
- [HELM versus nonlinear power flow](helm_vs_nonlinear_power_flow.md): the
  method behind `helm_reachability`, on the same feeder.
