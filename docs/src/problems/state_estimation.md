# Legacy WLS state estimation

> **Kind:** Problem specification · **Maturity:** prototype · **Direction:** inverse · **Temporal:** single-snapshot

This page is the reference for [`solve_state_estimation`](@ref), the JuMP and
Ipopt weighted-least-squares (WLS) estimator. Read it if you want an estimator
whose model you can extend in JuMP. For branch measurements, exact device laws,
covariance or time series, use the
[compiled constrained estimator](constrained_state_estimation.md);
[Choosing an estimator](../estimation/comparison.md) compares the two.

Given noisy measurements of an energized network, the estimator finds the
terminal voltages that minimize ``\sum_i (z_i - h_i(x))^2/\sigma_i^2``. This is
the maximum-likelihood estimate under independent, zero-mean Gaussian
measurement errors with standard deviations ``\sigma_i``
([Schweppe and Wildes, 1970](#Literature)).

The estimator reuses the BMOPFTools device model with three changes, all made
through public hooks:

1. **No operational bounds.** The estimation network is a *physics-only* model —
   buses, lines, transformers, shunts, and a voltage source. It carries no loads,
   generators, IBRs, or operational limits.
2. **Free injections instead of fixed loads.** A `model_hook!` adds a free
   injection current at each measured bus (so KCL closes with the voltages free to
   fit the data).
3. **A residual objective instead of generation cost.** The hook sets the WLS
   objective ``\sum_i (z_i - h_i(\text{state}))^2 / \sigma_i^2``.

## The estimation network

An operational net biases the estimate: a retained load adds its fixed injection
*on top of* the estimated one, and a retained voltage/thermal limit constrains
the state to a feasible region that has nothing to do with the measurements. On
the worked example below, retaining the loads moves the estimate by ~20 V and
inflates the objective from ≈0 to ≈355; a 950 V bus limit pins the estimate to
950 V — both while still reporting `LOCALLY_SOLVED`.

`solve_state_estimation` therefore **rejects** a net that carries injecting
devices (`load`, `generator`, `ibr`, `dc_source`) or operational limits
(`v_min`/`v_max`/…, line `i_max`/`s_max`/`s_rating`). Pass
`allow_operational=true` to override with a warning when you deliberately want to
estimate against such a model.

Native source neutrals must be explicitly grounded. The wrapper rejects an
ungrounded source neutral because the native engine would otherwise silently
fix it to earth. Use the shared compiled Ipopt backend for finite electrode or
floating source-neutral states. Both APIs run the finite-electrical preflight;
[compatibility](../estimation/compatibility.md) lists the transformer boundaries.

Individual customer power at a source-fixed conductor or its aliases is also
rejected: the free source reaction prevents identifying it from passive-network
current. Use the compiled API with `NetInjectionMeasurement` for net source
telemetry. Coverage follows fixed electrical conductors, including aliases;
unlisted free conductors on a source bus still require explicit coverage.

## Injection coverage is explicit

Absence of telemetry is **not** evidence of zero injection. Every non-source
phase terminal must be *either* a measured injection *or* explicitly declared
zero-injection:

- A measured injection needs **both** `:pinj` and `:qinj` (an injection is a
  complex quantity; a lone `P` or `Q` is ill-posed). That pair gives the bus a
  free injection current.
- Everything else must be listed in `zero_injection` (a bus id, expanded over its
  phase terminals, or a `(bus, terminal)` pair) — imposed as an exact KCL equation.

An un-declared, un-measured bus is an **error**, not a silent zero injection.

## Measurements and reference convention

Each [`Measurement`](@ref) is an SI scalar with a standard deviation `sigma`
(WLS weight ``1/\sigma^2``), validated at construction (finite value, `sigma>0`,
supported `kind`):

- `:vr` / `:vi` — rectangular voltage components across the chosen reference, volts.
- `:vmag` — voltage magnitude across `(bus, terminal)` → `reference`, in volts.
- `:pinj` — active power injected into the network at that terminal pair, watts.
- `:qinj` — reactive power injection, vars.

All five use a reference terminal per measurement (`reference`,
defaulting to the solve's `neutral`): a smart-meter reading is phase-to-neutral
for voltage and power. Pass `reference=nothing` to reference a terminal to
ground, or an explicit terminal name for another return path.

Injection-current warm starts use the complex phase-to-reference voltage start,
including its angle and any neutral displacement: ``I_0=\overline{S_0/V_0}``.
Voltage and power bases are applied in the model's units, so the same physical
start is used in SI and per-unit solves.

## Observability

The WLS fit is **nonconvex**: the squared `P`/`Q` residuals are quartic and the
voltage-magnitude equality is nonconvex, so Ipopt returns a *local* stationary
point (and low-voltage solutions exist). A converged solve does **not** prove the
state is unique.

The result carries an `observability` diagnostic. Its Jacobian reproduces the
equation set the *solver* imposes, not a convenient approximation of it:

* `enforce_kcl!` constrains every non-source node, and the model hook adds one
  free complex injection per measured `(bus, terminal)`, entering at the
  terminal and leaving at its reference terminal.
* A KCL row that a free injection can balance therefore constrains nothing.
  The equations that do constrain the voltage state are the combinations in
  which every injection cancels — the **left null space of the injection
  incidence**, one complex row per direction.

`observable = rank == n_states`, where `rank` combines the exact-constraint
rank with the measurement rank on the resulting tangent space. `redundancy`
counts stochastic measurement rows beyond that tangent-space measurement rank
and the fitted individual-customer powers at merged nodes;
exact constraints do not create residual redundancy. The result also reports
the smallest reduced singular value and condition number, and
`solve_state_estimation` warns on rank deficiency.

!!! note "This is a local check"
    It detects local rank deficiency and critically weak measurement sets. It
    is not a global uniqueness proof, and solver convergence never establishes
    one. See [current-magnitude measurements](../estimation/current_magnitude.md)
    for two states that both fit the same data exactly.

The diagnostic derives the tangent space from all exact KCL combinations, so
the KCL rows of explicitly modeled neutrals and ungrounded return terminals
count. Its rank threshold uses round-off floors only; the compiled diagnostics
add a relative threshold (see [observability](../estimation/observability.md#Numerical-and-topological-observability)).

Source boundaries, measurement locations, and returned voltages are resolved
through the Ybus alias index. Terminals merged by ideal switches or negligible
line impedances therefore share one voltage state even when their original
bus names differ from the chosen representative.
Distinct original injection terminals retain distinct customer powers whose
sum enters merged-node KCL. Repeated readings of one original terminal share
one power. The voltage observability diagnostic profiles out individual
customer allocations, so a pair of customer meters is not mistaken for
redundant observations of the net power. Conflicting P/Q return references for
one customer are rejected before building the model; electrically identical
grounded references are accepted. Distinct customers may use different returns
at one merged positive node, and delta/wye injection paths may overlap. The
native model keeps a separate current for each original customer.

Native KCL imposes zero injection on every non-source conductor without an
injection variable, including undeclared neutrals. Preflight warns about these
conductors. Declare physical zero injections explicitly when comparing with
the compiled API, which leaves undeclared currents free; see the
[compatibility guide](../estimation/compatibility.md).

!!! warning "Local optimum"
    This is a nonconvex problem solved to a local stationary point. The
    package does not provide multistart or global validation. Check `observability.observable` and `solve_status(se).publishable` before trusting a
    result. Switching local algorithms does not establish global uniqueness.

## Residuals

`residuals[i].residual` is `measured − estimated`. The compiled estimator uses
the opposite sign. `residuals[i].standardized = residual/σ` is the **σ-normalized raw residual** — a
scale-free residual, *not* the classical leverage-adjusted normalized residual
``r^N_i = r_i/\sqrt{\Omega_{ii}}`` (with ``\Omega`` the residual covariance)
used for bad-data identification. A separate global objective test has an
approximate χ² law under the linearized Gaussian model. Neither that test nor
largest-normalized-residual processing is implemented.

## Worked example

```julia
using PowerOptLab
using BMOPFTools: parse_bmopf

# A physics-only net: buses, lines, source; no loads or operational limits.
net = parse_bmopf("""
{"bus":{
    "src": {"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "bus1":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "bus2":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]}},
 "voltage_source":{"vs":{"bus":"src","terminal_map":["1"],
     "v_magnitude":[1000.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":0.5}},
 "line":{
    "l1":{"bus_from":"src","bus_to":"bus1","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0},
    "l2":{"bus_from":"bus1","bus_to":"bus2","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}}}
"""; from_string=true)

# Both load buses are measured (a :pinj+:qinj pair each), so both get a free
# injection; no bus is left to a silent zero-injection assumption.
meas = [
    Measurement(kind=:vmag, bus="bus1", value=979.5,     sigma=2.0),
    Measurement(kind=:pinj, bus="bus1", value=-20_000.0, sigma=400.0),
    Measurement(kind=:qinj, bus="bus1", value=0.0,       sigma=400.0),
    Measurement(kind=:vmag, bus="bus2", value=969.2,     sigma=2.0),
    Measurement(kind=:pinj, bus="bus2", value=-20_000.0, sigma=400.0),
    Measurement(kind=:qinj, bus="bus2", value=0.0,       sigma=400.0),
]

se = solve_state_estimation(net, meas)

solve_status(se).publishable # checks termination and primal feasibility
se.bus["bus1"]["1"]["vm"]   # estimated |V| at bus1 (V); NaN if not publishable
se.residuals                # per-measurement measured/estimated/residual/standardized
se.observability            # (observable, n_states, rank, redundancy, nuisance_dimension,
                            #  min_singular, cond, tangent_dimension)
se.objective                # optimal weighted-residual sum
```

Here the six measurements exceed the four voltage components, and they are
placed so the state is observable (`se.observability.observable == true`,
`redundancy == 2`), so the estimate averages measurement noise. Redundancy
alone is not observability: *placement* and Jacobian rank decide whether the
state is determined.

## Not supported

Branch-flow, branch-current, current-phasor and source measurements (voltage
phasors are supported through `:vr` and `:vi`); bad-data detection and
identification; multistart or global search. Non-source ungrounded neutrals are
explicit voltage states. This
formulation states zero injection per phase against a return terminal, so
`zero_injection` expands a bare bus id over its *phase* terminals only.
The [constrained NLLS estimator](constrained_state_estimation.md) additionally
supports explicit injection connections independent of power telemetry,
branch readings, exact device laws, and covariance queries.

Measurements whose return terminal does not exist on their bus are rejected up
front, naming whether the terminal came from the solve's `neutral` default or
from the measurement's own `reference`.

Transformer preflight delegates leakage referral, tap scaling and
singular-mode checks to BMOPFTools. A refusal is reported as
`:invalid_transformer` with its element path, through `SEUnsupportedNetwork`.
Ideal and bordered transformers are outside the estimator domain; finite
referred impedances are accepted.

## Literature

- Schweppe, F. C., and Wildes, J. (1970). Power system static-state estimation,
  Part I: Exact model. *IEEE Transactions on Power Apparatus and Systems*,
  PAS-89(1), 120–125.
  [doi:10.1109/TPAS.1970.292678](https://doi.org/10.1109/TPAS.1970.292678)
- Handschin, E., Schweppe, F. C., Kohlas, J., and Fiechter, A. (1975). Bad data
  analysis for power system state estimation. *IEEE Transactions on Power
  Apparatus and Systems*, PAS-94(2), 329–337.
  [doi:10.1109/T-PAS.1975.31858](https://doi.org/10.1109/T-PAS.1975.31858)
- Monticelli, A., and Garcia, A. (1983). Reliable bad data processing for
  real-time state estimation. *IEEE Transactions on Power Apparatus and
  Systems*, PAS-102(5), 1126–1139.
  [doi:10.1109/TPAS.1983.318053](https://doi.org/10.1109/TPAS.1983.318053)
- Baran, M. E., and Kelley, A. W. (1994). State estimation for real-time
  monitoring of distribution systems. *IEEE Transactions on Power Systems*,
  9(3), 1601–1609. [doi:10.1109/59.336098](https://doi.org/10.1109/59.336098)
- Dehghanpour, K., Wang, Z., Wang, J., Yuan, Y., and Bu, F. (2019). A survey on
  state estimation techniques and challenges in smart distribution systems.
  *IEEE Transactions on Smart Grid*, 10(2), 2312–2322.
  [doi:10.1109/TSG.2018.2870600](https://doi.org/10.1109/TSG.2018.2870600)

The [state estimation API](../api/state_estimation.md) lists
[`Measurement`](@ref), [`solve_state_estimation`](@ref) and
[`StateEstimationResult`](@ref).
