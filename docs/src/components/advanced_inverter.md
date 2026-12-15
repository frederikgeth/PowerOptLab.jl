# Advanced inverter

> **Kind:** Component model · **Maturity:** experimental · **Direction:** forward · **Temporal:** single-snapshot

[`AdvancedInverter`](@ref) is a more detailed inverter-based-resource (IBR) than
the BMOPFTools engine's built-in current-injection IBR. The engine models an IBR
as a bounded current source at the point of connection (POC). This model adds
an explicit internal AC node behind the converter, following Heidari and Geth
(see [IBR references](@ref ibr-references)), and the circuit and DC-link
constraints layered on it. See the dedicated [IBR chapter](@ref
ibr-scientific-foundations) for the first-principles derivation and the
[maintained bibliography](@ref ibr-references).

```text
converter internal node -- Zc -- filter midpoint -- Zg -- POC bus
                                  |
                               Rd + Cf
                                  |
                               neutral
```

The midpoint and grid-side arm are optional. Without them the circuit reduces
exactly to the original internal node behind one series primitive.

On top of that structure it carries sampled three-phase feasible-region models
— 3-leg (3-wire), 4-leg, and 3-leg split-DC-link converters — whose
DC-utilization limit is an outer approximation of the continuous-time switching
polytope, coupled to a first-order 2ω bus-ripple derating and neutral-current
limits (see
[Three-phase topology models](@ref three-phase-topology-models) below).

It is built entirely on the BMOPFTools staged API through a `model_hook!`; it
does not modify the engine. Device parameters are SI; the solve runs in SI
(`per_unit=false`) or per-unit (`per_unit=true`), scaling every parameter to model
units via `opf_bases(ctx)` — the DC-side quantities (`v_dc`, `c_dc`, `In_max`) stay SI
and the AC↔DC coupling scales through the POC bus's `v_base`/`i_base`/`s_base`.
Results are returned in SI in both modes.

Use [constraint-based inverter operation](inverter_operating_constraints.md)
for free/fixed Q, fixed PF, voltage-law constraints and explicit source/current
allocation in an OPF. Its comparison table separates these formulations from
the forward controller and lists supported versus planned features.

## The five phases

| Phase | Feature | Model |
|---|---|---|
| 0 | Output filter | reduced one-arm primitive, or explicit LCL with independent converter/grid primitive matrices, damped midpoint capacitor, distinct arm currents, and an optional POC shunt |
| 1 | Internal EMF / DC utilization | `abs(V_int)` box; an ideal full- or half-bridge `:SINGLE_PHASE` voltage cap; or a three-phase topology's sampled switching polytope (below) |
| 2 | Grid-forming | balanced 120° internal EMF with a bounded magnitude decision variable; no droop, virtual impedance, or limiter dynamics |
| 3 | Converter losses | non-branching `P_dc = P_conv + P_loss + P_cap_loss`; fitted per-leg fixed/linear/quadratic terms include the fourth-leg neutral current for `:FOUR_LEG` |
| 4 | Double-frequency ripple | single-phase ripple-amplitude cap; three-phase topologies form a small-ripple 2ω bus-voltage phasor that derates the sampled DC rails (below) |

`p_poc` and `q_poc` are the total grid-side exchange. In particular, `q_poc`
and `q_set` include the optional grid-side shunt; `q_conv` is the converter-side
quantity before the filter and shunt.

Every feature is opt-in: with only `id`, `bus`, and `s_max` the device is a plain
grid-following converter, and the internal node collapses onto the POC when the
filter is zero.

!!! note "`:SINGLE_PHASE` voltage and ripple limits"
    With `modulation_max` and `v_dc`, the internal EMF is capped at the ideal
    fundamental voltage of the bridge named by `single_phase_bridge`:
    `modulation_max·v_dc/√2` for `:full_bridge` (the default) and
    `modulation_max·v_dc/(2√2)` for `:half_bridge`. These are linear-modulation
    limits of an ideal bridge, without dead time or device drops. With several
    phase terminals only `:half_bridge` is accepted, because full bridges on
    one DC link cannot share a neutral.

    Declaring `c_dc` as well makes the cap account for 2ω bus droop. With
    constant source power, the bridge's 2ω power ``S̃ = ΣU I`` gives the bus
    ``v(θ) = V_{dc} + \Re(D e^{j2θ})`` with ``D = jS̃/(2ωC V_{dc})``, and the
    bridge is limited instantaneously to ``|u(θ)| ≤ s·m·v(θ)`` (``s = 1`` full,
    ``1/2`` half bridge). The stamp samples `n_samples` angles over half a cycle
    and the rail refinement adds the worst angle found by the audit's
    full-cycle enclosure (check `single_phase_dc_droop_modulation`). At unity
    power factor the droop is zero at the voltage peak, so it binds mainly with
    reactive power or a small capacitor. The half-bridge form uses the total-bus
    droop only; the fundamental midpoint swing of a half bridge is not modeled.
    Without `c_dc` the bus is stiff. For one sinusoidal phase `|V I| = |S|`; consequently
    `p_ripple_max` is only an oscillating-power amplitude bound and largely
    duplicates an apparent-power cap. It does not calculate capacitor voltage or
    RMS current without `v_dc`, `c_dc`, and a DC-source model.

## Key modeling choices

- **Apparent-power boundary.** `power_limit_location=:converter` (default)
  applies `s_max` to total converter-terminal power. `:poc` applies it to total
  PCC exchange after both filter arms and all declared shunts. Only the selected
  circle is enforced; converter power may exceed `s_max` in PCC mode.
- **Optional current ratings.** `i_max` bounds each converter-arm phase current;
  `i_grid_max` bounds each grid-arm phase current, before the separate PCC shunt.
  `In_max` and DC capacitor current ratings are also optional, including on
  four-leg and split-link plants. Omitting a rating leaves its stress calculated
  without enforcing a thermal bound. Explicit PWM reserves still require their
  corresponding ratings. Under unbalance, neither aggregate apparent-power
  circle bounds phase-redistribution currents. Use an explicit current allocation
  or suitable current/sequence ratings when that freedom is unwanted.
- **Non-branching losses.** With AC power positive = injected to grid and DC power
  positive = drawn from the DC source, the single equation
  `P_dc = P_conv + P_loss + P_cap_loss` (both losses `≥ 0`; `P_cap_loss` is zero
  unless a capacitor ESR is declared) holds for both discharge and charge — no direction `if`-branch.
- **Grid-forming ≠ slack.** A grid-forming inverter holds a balanced, bounded
  internal EMF *behind the filter*, but does not replace the network's reference;
  the surrounding grid still needs a slack source.

### Enforce the rating at the PCC

```julia
plant = AdvancedInverter(
    id="pv", bus="poc", phase_terminals=["a", "b", "c"], neutral="n",
    topology=:THREE_LEG, v_dc=800., c_dc=2e-3,
    s_max=10_000., power_limit_location=:poc,
    r_filter=.2, x_filter=.5,
    i_max=nothing, i_grid_max=nothing)
```

The PCC circle uses `p_poc^2 + q_poc^2 <= s_max^2`, including the
`b_filter_shunt` contribution. It is a fundamental-frequency aggregate circle
`abs(sum(S_phase))`, not a per-phase or harmonic-inclusive rating. It is local
to this device's connection bus, not an upstream shared connection point.
Internal voltage/modulation, ripple, losses, KCL and KVL remain active.
`ConstrainedInverter(...; current_allocation=:balanced_grid)` provides one
explicit allocation for a study without phase-current ratings. Free allocation
can leave large or undetermined internal currents despite bounded PCC power.

With a `SequenceController`, PCC mode also selects a net-terminal P/Q
saturation policy. Filter compensation is unscaled, P/Q priority is retained
through supplied arm-current limits, and the commanded arm is selected only
after terminal allocation. See [terminal controller allocation](inverter_controls.md).
This is an idealized staged controller, not a claim about certified firmware.

Results report `power_limit_location`, `apparent_power_rating_VA` and
`apparent_power_margin_VA`. Named plant/operation results and `solve_diagnostics`
also expose `converter_apparent_power_margin_VA` and
`poc_apparent_power_margin_VA`; the inactive location has margin `nothing`.
Both converter and PCC powers remain available for sizing and loss accounting.

### Declare both filter-arm current ratings

`i_max` and `i_grid_max` protect different currents. Since
``I_\mathrm{converter}=I_\mathrm{grid}+I_\mathrm{capacitor}``, the grid-arm
magnitude can exceed the converter-arm magnitude when their reactive components
partly cancel. Neither arm rating implies the other. The grid-arm rating is
also measured before any separate PCC shunt; it is not a limit on the total
external conductor current including that shunt.

The following example compares converter-only and dual-arm protection. The
20 kVA terminal limit is deliberately loose so that current saturation is
visible. The filter and 8 A / 7.5 A ratings are illustrative assumptions,
not manufacturer data or recommended hardware sizes.

```@example pcc_arm_ratings
using PowerOptLab
using BMOPFTools: parse_bmopf
net = parse_bmopf("""
{"bus":{"poc":{"terminal_names":["a","b","c","n"],
 "perfectly_grounded_terminals":["n"],"v_min":[170,170,170],"v_max":[280,280,280]}},
 "voltage_source":{"vs":{"bus":"poc","terminal_map":["a","b","c"],
 "v_magnitude":[207,207,207],"v_angle":[0,-2.0943951023931953,2.0943951023931953]}}}
"""; from_string=true)
vv = PiecewiseLinearLaw([207.,220.,240.,258.],[.44,0.,0.,-.60];smoothing_epsilon=.05)
controller = SequenceController(
    AverageVoltageVoltVarWatt(volt_var=vv,volt_watt_basis=:rated),
    NoUnbalanceControl(), CommonScaleLimiter(pq_priority=:var);
    current_target=:converter,sensing_reference="n")
# priority_headroom_fraction is unused with power_limit_location=:poc.
request = InverterControlRequest(p_available=24_000.,p_rated=20_000.,q_scale=10_000.)
rows = map((nothing,7.5)) do grid_rating
    plant = AdvancedInverter(id="pv",bus="poc",phase_terminals=["a","b","c"],neutral="n",
        topology=:THREE_LEG,v_dc=800.,c_dc=2e-3,
        s_max=20_000.,power_limit_location=:poc,
        r_filter=.2,x_filter=.5,r_filter_grid=.1,x_filter_grid=.2,c_filter_mid=30e-6,
        p_loss_fixed=20.,i_max=8.,i_grid_max=grid_rating)
    result = solve_controlled_inverter(net,ControlledDevice(plant,controller),request;
        solver_options=("tol"=>1e-10,"bound_relax_factor"=>0.,"max_iter"=>1000))
    @assert result.solve.publishable
    p = result.plant
    (grid_rating_A=grid_rating,converter_current_A=maximum(p.i_mag),
     grid_current_A=maximum(p.i_grid_mag),p_poc_W=p.p_poc,q_poc_var=p.q_poc,
     converter_VA=hypot(p.p_conv,p.q_conv),poc_VA=hypot(p.p_poc,p.q_poc))
end
rows
```

Without `i_grid_max`, the grid arm can exceed 8 A even though the converter arm
respects `i_max=8`. Adding the grid rating reduces active output while retaining
the feasible reactive request. Var priority cannot preserve the full Q request
if Q alone exceeds a declared limit; it allocates the feasible Q first.

In PCC mode, converter apparent power is not constrained by `s_max` and
can exceed it. Likewise, omitting an arm rating removes that arm's explicit
thermal bound. This does not remove the filter equations, voltage/modulation
constraints or other supplied limits. Any percentage excess depends on the
filter, voltage and operating point; it is not a universal allowance.

## Reduced series filter versus explicit LCL

The `r_filter`/`x_filter` parameters describe the converter-side
arm. The reduced model remains active when every grid-side parameter and
`c_filter_mid` are zero. Supplying a grid-side arm or midpoint capacitance
creates the explicit circuit:

```julia
lcl = AdvancedInverter(
    id = "inv",
    bus = "poc",
    s_max = 5_000.0,
    r_filter = 0.05,
    x_filter = 0.10,
    r_filter_grid = 0.05,
    x_filter_grid = 0.10,
    c_filter_mid = 20e-6,
    r_filter_damping = 1.0,
    i_max = 25.0,
    i_grid_max = 25.0,
)
```

Each series arm may instead use its own primitive matrices, with conductor order
`phase_terminals` followed by `neutral`. The capacitor is a per-phase
phase-to-neutral branch and `r_filter_damping` is in series with it. Inspect
`v_filter_mag`, `i_mag`, `i_grid_mag`, `i_filter_shunt_mag`,
`p_filter_loss`, and `filter_resonance_hz` together.

!!! note "The capacitor star point is always tied to the neutral"
    The midpoint capacitors are referenced to `neutral` (or to ground when
    `neutral=nothing`). A `:THREE_LEG` bridge still enforces zero-sequence
    current at its own terminals, but its filter capacitors can exchange
    zero-sequence current with the grid neutral. A floating capacitor star, the
    usual arrangement for a three-wire filter, is not represented.

`filter_resonance_hz` is the undamped scalar estimate derived from the two
positive arm reactances and `c_filter_mid`. It returns `NaN` for matrix-valued
filters because those require modal analysis. The optimization still evaluates
only the specified fundamental `f`; it does not solve a frequency sweep or
establish closed-loop stability.

## Worked example

```julia
using PowerOptLab
using BMOPFTools: parse_bmopf

# A stiff grid: slack at "grid", short line to the inverter POC.
net = parse_bmopf("""
{"bus":{
    "grid":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "poc": {"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"],"v_min":[200.0],"v_max":[250.0]}},
 "voltage_source":{"vs":{"bus":"grid","terminal_map":["1"],"v_magnitude":[230.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":0.05}},
 "line":{"l1":{"bus_from":"grid","bus_to":"poc","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}}}
"""; from_string=true)

# A converter with an output filter and a three-term loss curve; minimise loss
# while delivering 3 kW to the grid.
inv = AdvancedInverter(id="inv", bus="poc", s_max=5000.0,
                       r_filter=0.2, x_filter=0.5,
                       p_loss_fixed=20.0, a_loss=0.3, c_loss=0.02)

r = solve_advanced_inverter(net, inv; objective=:min_loss, p_set=3000.0)

r.p_poc     # ≈ 3000 W delivered at the POC
r.q_poc     # total POC reactive exchange, including any grid-side shunt
r.p_conv    # converter-side active power (> p_poc: filter losses)
r.p_loss    # 20 + 0.3·|I| + 0.02·|I|²
r.p_cap_loss # optional frequency-weighted capacitor ESR loss
r.p_dc      # = p_conv + p_loss + p_cap_loss (non-branching DC-link balance)
r.v_int_mag # internal EMF magnitude per phase (V)
r.p_filter_loss # passive filter/damping loss between converter and POC (W)
```

Switch `objective=:max_export` to maximize POC active power and watch the
converter rating, filter, EMF/modulation, or ripple limits bind. For a
four-wire `grid_forming=true` inverter the solved internal EMF magnitudes are
equal across phases (balanced 120°). A `:THREE_LEG` grid-forming inverter has no
zero-sequence path: its internal negative-sequence EMF is zero and its
positive-sequence magnitude is bounded, but the zero-sequence EMF follows the
network, so the reported phase-to-neutral `v_int_mag` values differ whenever
the POC voltage has a zero-sequence component.

### Choosing a three-phase topology

Set `topology` to one of `:THREE_LEG`, `:FOUR_LEG`, or `:SPLIT_DC` (with `v_dc`,
`c_dc`, and an appropriate neutral limit for the 4-wire ones) to use the sampled
switching-polytope model. The three-phase examples on this page share one
four-wire network, `net3`:

```julia
net3 = parse_bmopf("""
{"bus":{
   "grid":{"terminal_names":["a","b","c","n"],"perfectly_grounded_terminals":["n"]},
   "poc":{"terminal_names":["a","b","c","n"],"perfectly_grounded_terminals":["n"],
          "v_min":[180.0,180.0,180.0],"v_max":[270.0,270.0,270.0]}},
 "voltage_source":{"vs":{"bus":"grid","terminal_map":["a","b","c"],
   "v_magnitude":[245.0,215.0,230.0],"v_angle":[0.05,-2.15,2.0]}},
 "linecode":{"lc":{"R_series_1_1":0.05,"R_series_2_2":0.05,
   "R_series_3_3":0.05,"R_series_4_4":0.05}},
 "line":{"l1":{"bus_from":"grid","bus_to":"poc",
   "terminal_map_from":["a","b","c","n"],"terminal_map_to":["a","b","c","n"],
   "linecode":"lc","length":1.0}}}
"""; from_string=true)

inv = AdvancedInverter(id="inv", bus="poc", phase_terminals=["a","b","c"], neutral="n",
                       topology=:FOUR_LEG, s_max=20e3, i_max=40.0,
                       v_dc=700.0, c_dc=1.1e-3, In_max=40.0, m_max=0.96,
                       r_filter=0.05, x_filter=0.15)
r = solve_advanced_inverter(net3, inv)
r.i_neutral   # neutral current (A) — non-zero only under unbalance
r.i_zero      # zero-sequence current (A); i_neutral ≈ 3*i_zero
r.i_negative  # negative-sequence current (A)
r.dv2         # 2ω bus-ripple amplitude (V) that derated the DC rails
r.dv_mid      # split-link midpoint ripple RMS (V; zero for this 4-leg example)
r.i_cap       # physical capacitor RMS ripple current (A)
r.i_cap_thermal # thermally weighted current (A) — compare against the rating
```

On a balanced grid, away from a modulation boundary, all three can produce the
same fundamental operating point (no neutral current and no 2ω ripple). Under
unbalance the 4-leg and split-DC draw neutral current (bounded by `In_max` and/or
the split-link capacitor budget),
and the split-DC needs a higher `v_dc` for the same per-phase voltage — the
half-bus utilization penalty of the split-capacitor structure.

See the API reference for [`AdvancedInverter`](@ref),
[`solve_advanced_inverter`](@ref), and [`InverterResult`](@ref).

## Scope

This is an experimental circuit-aware model, not a vendor-validated engine
feature. It
adds the internal node, filter, sequence limits, losses, DC-link ripple and the
three-phase topology models as a hook-stamped device. Local control laws and P/Q priority are not part of the
plant itself; they are provided by the wrappers described in the
[control guide](inverter_controls.md) and the
[operating-constraint guide](inverter_operating_constraints.md).
Grid-forming-as-reference capability and dynamic control/fault models are not
included. If a piece of this matures, it can be folded back into the engine.

The model is a fundamental-frequency steady-state capability model with derived
line-frequency midpoint and double-line-frequency DC-link quantities. An
optional carrier-level audit reconstructs ideal PWM switch states from the
solved fundamental phasors; it is not a switched network solver, harmonic power
flow, averaged dynamic model, impedance scan, or EMT model.

### Literature map and fidelity boundary

| Source result | Mapping in `AdvancedInverter` | Important boundary |
|---|---|---|
| Heidari and Geth, [improved algebraic inverter modeling](https://doi.org/10.1016/j.epsr.2024.110825), Eqs. (2)–(20), (36)–(37) | internal voltage, primitive four-conductor filter KVL, POC/internal power, 3-leg zero-sequence restriction, sequence-current limits, and balanced GFM voltage | the extension adds a passive LCL midpoint, but not controller dynamics or a modal impedance scan |
| Same paper, Tables 1–3 | topology and GFM/GFL concepts | Volt-var/Watt, constant-PF and sequence-current laws are not part of the plant; `SequenceController` and `ConstrainedInverter` add them around it. Droop and power sharing are not implemented |
| Deakin, Heidari, and Deng, [DC-link ripple in OPF](https://arxiv.org/abs/2512.18293), Eqs. (5), (11), and (18) | unconjugated `S̃ = Σ U_x I_x`, bus-ripple phasor, and capacitor-current conversion | assumes fundamental sinusoidal phasors, a stiff mean `V_dc`, small ripple, and a DC source that contributes negligibly at 2ω |
| Deakin et al., [capacitor ripple constraints](https://arxiv.org/abs/2606.21934), Eqs. (4)–(9) | simultaneous allocation of midpoint neutral current, 2ω current, and `i_sw`, generalized here to unequal half-banks and ESR-ratio weights | the paper's hybrid 4-leg plus split-link return path and reconfigurable leg allocation are not represented |
| Liang et al., [split-link voltage utilization](https://doi.org/10.1109/TPEL.2009.2013351) | half-bus limit and the familiar split-link utilization penalty | bounded mean charge correction is algebraic; dynamic active balancing, third-harmonic offset injection, common-mode/EMC effects, dead time, and overmodulation are omitted |
| Mandrioli et al., [four-leg DC-link switching ripple](https://doi.org/10.3390/en14051434), especially Eqs. (40) and (42) | shared-carrier switching reconstruction, DC-link switching-current RMS, voltage ripple, and balanced SPWM/centered-PWM regression formulas | currents and references are frozen over each ideal carrier period; dead time, device drops, sampling delay, overmodulation, and thermal dynamics are omitted |
| Vujacic et al., [three-leg DC-link switching ripple](https://doi.org/10.3390/en11020471) | optional series R–L DC-source branch in parallel with the link capacitor, harmonic KCL, source-current/loss diagnostics, and the high-source-impedance limit | the implementation generalizes the paper's balanced centered-PWM setting but uses a constant R–L spectrum rather than a measured battery/DC-stage impedance |
| Hammami et al., [split-capacitor input-voltage ripple](https://doi.org/10.3390/en13195076) | split-link series-equivalent capacitance, finite-source current sharing, and individual upper/lower switching-voltage ripple | the implemented split-link audit admits sinusoidal PWM only and is a numerical reconstruction, not the paper's closed-form result |
| Mandrioli et al., [split-capacitor phase and neutral current ripple](https://doi.org/10.3390/electronics10091016), Eqs. (15), (27) | phase/neutral AC-ripple regression formulas and the `1/(Lf_sw)` scaling oracle | formulas assume balanced voltage references, SPWM, independent phase inductors, and negligible high-frequency resistance |
| Viatkin et al., [four-leg AC ripple with a neutral inductor](https://doi.org/10.3390/en14051430), generalized in [Energies 16, 1710](https://doi.org/10.3390/en16041710) | phase/neutral switching ripple, arbitrary neutral-to-phase inductance ratio, and carrier common-mode effects; generalized here by solving each harmonic through the primitive L/LCL circuit | frozen-duty local spectra omit asynchronous long-record sidebands, dead time, frequency-dependent magnetics, common-mode earth paths, and a non-stiff high-frequency grid |

These boundaries matter when interpreting parameters:

- `:SPLIT_DC` means a three-leg, four-wire split-capacitor bridge. It does not
  mean the four-leg-plus-split-link hybrid in the 2026 paper.
- Both LCL series arms retain conductor mutual coupling and the midpoint branch
  includes physical series damping. The optimization is fundamental-frequency;
  the optional PWM audit re-evaluates the same constant R/L/C primitives at
  carrier harmonics. Frequency-dependent winding/core loss, capacitor ESR/ESL,
  controller impedance, and broadband modal conditions remain outside it.
- `grid_forming=true` means a balanced positive-sequence internal voltage in one
  steady-state snapshot. It does not claim black-start, synchronization,
  fault-ride-through, or current-limited transient behavior.
- The fitted loss curve includes the neutral leg for `:FOUR_LEG`, but applies the
  same linear/quadratic coefficients to every included leg. The loss is averaged
  and does not add a time-varying loss component to `S̃` or the DC-link ripple.
- `i_sw` remains an independent fixed RMS reserve. With `pwm_strategy=:SPWM` or
  `:CENTERED`, an ideal shared-carrier audit additionally predicts switching RMS
  current and closes a conservative operating-point-dependent reserve around
  the smooth NLP. The capacitor weights and ESR parameters estimate thermal loading and mean loss;
  ESR/ESL are not stamped as frequency-dependent electrical impedances and no
  capacitor temperature is solved. Dead time, semiconductor voltage drops,
  junction temperature, discontinuous/overmodulation strategies, and detailed
  impedance spectra require separate data or a higher-frequency model.

### Further literature for the next model layer

The maintained bibliography is [IBR references](@ref ibr-references).

- Ziyat, Wang, and Palmer, [voltage ripple and capacitor sizing for power
  redistribution](https://doi.org/10.1109/JESTPE.2023.3289485): split-link
  midpoint dynamics and capacitor sizing remain the primary independent source
  for validating unequal operating cases and extending the present quasi-static
  charge model to time-domain balancing dynamics.
- Mandrioli, Hammami, and Viatkin's DC-link, split-link, and neutral-inductor
  papers anchor both implemented carrier audits. The 2023
  [generalized arbitrary-PWM formulation](https://doi.org/10.3390/en16041710)
  identifies discontinuous PWM, third-harmonic injection, and broader
  experimental sweeps as the next modulation layer.
- Liserre, Blaabjerg, and Hansen, [LCL filter design and
  control](https://doi.org/10.1109/TIA.2005.853373): required before calling a
  two-element fundamental model an LCL filter or making resonance claims.
- Sun, [impedance-based inverter-grid stability](https://doi.org/10.1109/TPEL.2011.2136439),
  and Rygg et al., [frequency-coupled sequence impedance](https://doi.org/10.1109/JESTPE.2016.2588733):
  the natural starting point for a genuinely frequency-domain, control-aware
  representation beyond the fundamental phasor.
- The NREL-led [grid-forming inverter research roadmap](https://doi.org/10.2172/1721727):
  use its voltage control, protection, fault ride-through, and validation gaps
  to keep the steady-state `grid_forming` flag distinct from dynamic GFM claims.

## [Three-phase topology models](@id three-phase-topology-models)

For the three-phase topologies (`:THREE_LEG`, `:FOUR_LEG`, `:SPLIT_DC`) the
crude scalar modulation cap is replaced by time-sampled switching-polytope
feasibility (fundamental-frequency RMS phasors). The continuous-time switching
hull is exact for an ideal two-level bridge; enforcing it only at `n_samples`
angles is an outer approximation, and coupling the rail to `D` additionally uses
the small-ripple DC-link approximation below.
All constraints apply to the converter output `U_x = V_int_x` (the internal
node), so the filter, losses, grid-forming, and `s_max` circle all compose. The
equations below are what the code stamps (shown in SI; per-unit is the same after
base scaling).

**Oscillating (2ω) power.** The unconjugated phase sum

```math
\tilde S = \sum_{x\in\{a,b,c\}} U_x\, I_x,\qquad
\tilde S_{re} = \textstyle\sum_x (U^{re}_x I^{re}_x - U^{im}_x I^{im}_x),\;\;
\tilde S_{im} = \textstyle\sum_x (U^{re}_x I^{im}_x + U^{im}_x I^{re}_x)
```

is the sinusoidal amplitude of the double-frequency power pulsation the DC-link
capacitance absorbs. This is an unconjugated product; ordinary complex power uses
the conjugated product `U_x I_x^*`. The ripple link is bilinear, and other optional
features add further nonlinear/nonconvex constraints.

**Bus-ripple phasor.** With DC capacitance `C_eq` (monolithic link
`C_eq = C_dc`; split half-banks give `C_eq = C_u C_l/(C_u+C_l)`), the 2ω bus voltage
ripple is a phasor `D = j\,\tilde S/(2\omega C_{eq} V_{dc})`, i.e.

```math
D_{re} = -\tilde S_{im}/(2\omega C_{eq} V_{dc}),\qquad
D_{im} =  \tilde S_{re}/(2\omega C_{eq} V_{dc}),
```

giving the instantaneous DC rail `v_{dc}(\theta) = V_{dc} + D_{re}\cos2\theta -
D_{im}\sin2\theta`. An optional `dv2_max` caps `\sqrt{D_{re}^2+D_{im}^2}`.
The derivation neglects the DC-source 2ω response and higher-order products, so
it should not be treated as exact at large `|D|/V_dc`.

**Sampled voltage feasibility.** Over a uniform grid `θ_k = 2π(k-1)/N`
(`N = n_samples`, default 36), both signs, with `m = m_max ∈ (0,1]` as a
utilization factor on the ideal switching hull:

- **3-leg (3-wire)** — pairwise line-to-line references must fit the bus, and no
  zero-sequence current flows:

```math
\pm\sqrt2\big[(U^{re}_x-U^{re}_y)\cos\theta_k - (U^{im}_x-U^{im}_y)\sin\theta_k\big]
   \le m\,v_{dc}(\theta_k),\quad (x,y)\in\{ab,bc,ca\};\qquad \textstyle\sum_x I_x = 0.
```

- **4-leg** — the fourth leg is a movable reference, so the pairwise conditions
  hold plus each phase against the neutral leg, and the neutral current is
  limited by the 4th-leg rating:

```math
\pm\sqrt2\big[U^{re}_x\cos\theta_k - U^{im}_x\sin\theta_k\big] \le m\,v_{dc}(\theta_k);
\qquad |I_n| = \Big|\textstyle\sum_x I_x\Big| \le I_{n,\max}.
```

- **split-DC (4-wire)** — each phase is an independent half-bridge against the
  capacitor midpoint. Let `I_ret = Σ_x I_x = -I_n` be the current returning into
  the midpoint. It displaces the midpoint from the center of the bus by a
  fundamental phasor `N`, and unequal half-banks add a mean offset `N̄`, a
  fundamental total-bus ripple `B` and a 2ω midpoint term. For **equal
  half-banks** (`C_u = C_l`, `CΣ = C_u + C_l`) only the first is non-zero,
  `N = I_{ret}/(j\omega CΣ)`, and the stamped constraint is

```math
\pm\left(\sqrt2\big[(U^{re}_x+N_{re})\cos\theta_k - (U^{im}_x+N_{im})\sin\theta_k\big]+\bar N\right)
   \le \tfrac{m}{2}\,v_{dc}(\theta_k);\qquad
   \underbrace{|I_n| \le I_{n,\max}}_{\text{optional — see below}},
```

with `N_{re} = -I^{im}_n/(\omega C_\Sigma)`, `N_{im} = I^{re}_n/(\omega C_\Sigma)`
and `N̄ = 0`.

For unequal half-banks the coefficients depend on the line-frequency DC
source declared by `dc_source_r` / `dc_source_l`. The general inequality is

```math
\pm\left(\sqrt2\,\Re\{(U_x+N)e^{j\theta_k}\}+r_2\,d(\theta_k)+\bar N\right)
   \le \tfrac{m}{2}\left(v_{dc}(\theta_k)+\sqrt2\,\Re\{B e^{j\theta_k}\}\right),
\qquad r_2=\frac{C_u-C_l}{2C_\Sigma},
```

where `d(θ) = D_re cos2θ − D_im sin2θ` is the 2ω bus ripple. `N` and `B` are
linear in `I_ret`:

| line-frequency source | neutral-current shares `α_u, α_l` | `|N|` | `|B|` |
| --- | --- | --- | --- |
| open (default, `dc_source_r=nothing`) | `½, ½` | `|I_n|(1/C_u+1/C_l)/(4ω)` | `|I_n||1/C_l−1/C_u|/(2ω)` |
| ideal stiff (`dc_source_r=0`, `dc_source_l=0`) | `C_u/CΣ, C_l/CΣ` | `|I_n|/(ωCΣ)` | 0 |

A finite source impedance lies between these two rows; the
[split-link derivation](@ref ibr-scientific-foundations) gives the general
expressions. `result.dv_mid` reports `|N|` and `result.dv_bus_fundamental`
reports `|B|`.

Here the standalone neutral-current bound and capacitor thermal ratings are
independently optional. For the split link, a supplied `i_cap_max` also bounds
neutral current through its simultaneous thermal budget. With neither rating,
neutral current and capacitor ripple are still calculated, but no thermal
capability is asserted. For `:FOUR_LEG`, capacitor ratings do not constrain the
fourth semiconductor leg; supply `In_max` separately to enforce that rating.

`midpoint_mean_model` sets the mean midpoint offset `N̄_nat` before any
balancing charge. The default `:balanced` gives `N̄_nat = 0`: bleeder resistors
or a balancing loop hold the mean midpoint at half the bus whatever the
capacitance mismatch. `:equal_charge` gives
`N̄_nat = V_dc(C_u-C_l)/(2C_\Sigma)`, the offset of two series banks that have
only ever carried the same charge. Optional charge transfer gives
`N̄=N̄_nat+2q_mid_balance/C_\Sigma`, subject to `q_mid_balance_max` and
`v_mid_mean_max`.

!!! warning "The equal-charge offset can dominate the rail headroom"
    Under `:equal_charge` the offset is large for ordinary tolerances: 2.5 mF
    and 3.5 mF half-banks on an 800 V link give `N̄_nat ≈ −67 V`, and a ±10 %
    mismatch gives 40 V. Select it only for a link with no balancing path.

The factor of two on the rail is the half-bus constraint. For a balanced set, the pairwise switching
hull limits the 3-leg/4-leg bridge first, so the split link needs `2/√3 ≈ 1.155`
times their total DC voltage, not twice as much.

![Asymmetric split-link charge, current, and thermal pathways](../assets/ibr/generated-split-link-asymmetry.svg)

!!! warning "`In_max` does not replace the split-link capacitor budget"
    The split link's half-banks carry the fundamental neutral current and the
    2ω bus current. They are at different frequencies, so they combine in RMS and
    must be allocated *simultaneously* — the bank rating is not all available for
    neutral current:

    ```math
    \alpha_h^2|I_n|^2 + I_{2\omega,rms}^2 + I_{sw,rms}^2 \le I_{h,rated}^2,
    \qquad I_{2\omega,rms} = \frac{|\tilde S|}{\sqrt2\,V_{dc}}
    ```

    where `α_u` and `α_l` are the neutral-current shares from the table above
    (one half each for the default open line-frequency source), and the
    expression for `I_2ω,rms` is the open-source value. For equal banks,
    `In_max = 2·√(I_half_rated² − I_2ω,rms² − I_sw,rms²)`. Passing the raw bank rating
    double-counts the capacitors. Example: equal 12 A half-banks at `|S̃|` = 6.6 kVA and
    `V_dc` = 800 V gives `I_2ω,rms` = 5.8 A, hence `In_max ≈ 21 A`, not 24 A.

    The exact heating statement is `Σ_k ESR(f_k,T)·I_k² ≤ P_diss,max`.
    `cap_thermal_weights=(w_n,w_2ω,w_sw)` implements ESR ratios relative to a
    selected rating/reference frequency. The default `(1,1,1)` is the original
    unweighted RMS approximation. Use manufacturer frequency and temperature
    data; do not treat the weights as universal capacitor constants.

### Capacitor ripple current: endogenous allocation (`i_cap_max`)

Rather than pre-computing `In_max` by hand, supply the bank's thermally equivalent
current rating as `i_cap_max` (per half-bank for `:SPLIT_DC`, the whole DC-link
bank otherwise) and let the solve make the allocation at the operating point.
For equal banks and default weights:

```math
\underbrace{\Big(\tfrac{|I_n|}{2}\Big)^2}_{\texttt{:SPLIT\_DC}\ \text{only}}
 + \; I_{2\omega,rms}^2 \; + \; i_{sw}^2 \;\le\; i_{cap,max}^2 ,
\qquad I_{2\omega,rms} = k\,|D|,
\quad k = \frac{2\omega C_{eq}}{\sqrt2}
```

With the default open line-frequency source `k|D| = |\tilde S|/(\sqrt2 V_{dc})`;
a declared `dc_source_r` branch shares the 2ω current and reduces it. For
unequal banks with a non-open source, replace `|I_n|/2` by `α_u|I_n|` and
`α_l|I_n|` from the table above and enforce both inequalities. `i_cap_upper_max` and `i_cap_lower_max` can represent unequal
ratings and compose with the common `i_cap_max`.

Note that the open-source `I_{2ω,rms} = |\tilde S|/(\sqrt2 V_{dc})` is independent of `C`: capacitance
sets the ripple *voltage*, not the ripple *current*. `result.i_cap` reports the
larger physical RMS current. `result.i_cap_thermal` applies
`cap_thermal_weights` and is the quantity that compares directly against the
rating. Upper/lower physical and thermal currents are available separately.

Some papers report the 2ω current phasor amplitude `|\tilde S|/V_dc` and then
compare Fourier magnitudes. PowerOptLab's `i_cap` is a time-domain physical RMS
quantity, hence the explicit division by `√2`; `i_cap_thermal` is a weighted
rating proxy. Convert conventions before comparing a paper table or datasheet.

The neutral term appears only for the split link, whose half-banks sit in the
neutral path; the 4-leg's neutral current flows through its fourth leg, so its
bank has no low-frequency neutral-current term. Writing `I_{2ω,rms}` through the ripple
phasor `D` (rather than the bilinear `\tilde S`) keeps the constraint quadratic
in variables the model already has. `i_sw` optionally reserves an independent
constant allowance, for unmodeled spectral content or a conservative design
margin.

Set `dc_energy_model=:nonlinear` for a monolithic three/four-leg link with
constant DC input power and fixed mean converter loss. It preserves the declared
cycle-mean `v_dc`, constrains the actual Fourier 2ω voltage using `dv2_max`, and
uses total low-frequency capacitor RMS. Optional `v_dc_min` and `v_dc_max`
bound the complete low-frequency voltage waveform. Full-cycle modulation is
checked in squared energy coordinates. Finite small-signal DC sources and
split banks require separate dynamics and are rejected by this option.

The nonlinear stamp keeps its lifted square roots in a safe domain with fixed
safeguards, in per unit of `v_dc` (voltages) or `v_dc²` (energy): energy center
in [0.5, 3], sampled and PWM bus voltages ≥ 0.01, energy radius ≥ 0.01, and,
with embedded PWM thermal allocation, 2ω ripple ≤ 0.99. These are not device
ratings. The sampled mean constraint forces the center to at least 1, so its
lower bound never binds. A solution on any other safeguard is optimal only in
the narrower domain; `dc_energy_active_safeguards` in the plant result and in
`solve_diagnostics` names those that bind, and is empty in normal operation.
`dc_link_energy_diagnostics` independently reconstructs these quantities from
converter phasors. See the [energy derivation](../ibr/foundations.md).

For dispatch and service studies, centered PWM also embeds switching stress
directly in `ConstrainedInverter` and the three/four-leg service allocators.
The constrained keyword `pwm_thermal_headroom=0.10` declares a model validation
allowance; physical ratings remain unchanged. Independent carrier-dwell checks
gate acceptance. Nonlinear energy and PWM compose in these allocators and in
voltage-aware mixed fleets. Fixed-structure implicit controller stamping does
not support nonlinear energy. These capabilities and their source/topology
restrictions are described under [embedded thermal allocation](../ibr/foundations.md).

The embedded thermal model includes DC current generated by AC switching
ripple, using an all-duty inductive carrier bound and a passive-damping
residual. It therefore retains a thermal reserve at zero fundamental current.
Without it, the frozen-current model predicts about 0.012 A at night where
independent switched circuits give 0.276–0.316 A. The 10% allowance applies to the frozen-current component;
it is not the source of this bound. The bound assumes a centered monolithic
bridge, an open carrier-frequency source and proportional passive R/L. It can
be conservative and does not establish transient or semiconductor behavior.
See the [thermal derivation](../ibr/foundations.md).

### Carrier-level PWM closure

Set `pwm_strategy=:SPWM` or `:CENTERED` and provide `f_sw` to reconstruct all
leg switch states against one shared triangular carrier. The audit subtracts
the carrier-period average from the instantaneous DC current, so correlation
between legs is retained. A sequential outer loop updates a current-norm
majorant until the capacitor reserve covers that operating point:

```julia
pwm_inv = AdvancedInverter(; id="inv", bus="poc",
    phase_terminals=["a", "b", "c"], neutral="n",
    topology=:FOUR_LEG, s_max=20e3, i_max=40.0, v_dc=800.0, c_dc=3e-3,
    r_filter=0.05, x_filter=0.15,
    i_cap_max=12.0, f_sw=10e3, pwm_strategy=:CENTERED)
r = solve_advanced_inverter(net3, pwm_inv; per_unit=true, s_base=20e3)
@assert solve_status(r).publishable

@show r.i_cap_switching r.i_cap_switching_reserved r.pwm_reserve_margin
@show r.dv_switching_rms r.dv_switching_pp r.pwm_modulation_margin
@show r.pwm_iterations
```

`i_cap_switching` is the post-solve carrier prediction;
`i_cap_switching_reserved` is the conservative current actually present in the
smooth capacitor constraint. Require a non-negative `pwm_reserve_margin` before
publishing the point. `dv_switching_rms` and `dv_switching_pp` use the physical
bank capacitance and `f_sw`; `pwm_modulation_margin` is the minimum duty-cycle
headroom. The manual `i_sw` term remains separate and combines in quadrature.

Two things are worth knowing before copying this example. First, the coupled
reserve equations are best conditioned in per-unit coordinates, as used here.
A raw-SI solve (`per_unit=false`) of a plant with no filter and no current
rating can stall at the iteration limit; `solve_advanced_inverter` then repeats
the solve once in per-unit coordinates on `s_base = s_max` and warns that it
did so (`per_unit_fallback=false` disables the retry). Second, the 12 A bank
rating is deliberately small. The switching-frequency capacitor current of a
two-level bridge is roughly 0.6 times the phase RMS current at this modulation
depth, so on a 230 V grid this plant is capacitor-limited to about 13.5 kW of
its 20 kVA rating.

When the upstream DC system is not effectively open at carrier frequencies,
supply its local series R–L approximation and a Fourier bandwidth:

```julia
finite_dc = AdvancedInverter(; id="inv", bus="poc",
    phase_terminals=["a", "b", "c"], neutral="n",
    topology=:SPLIT_DC, s_max=20e3, v_dc=800.0, c_dc=3e-3,
    c_dc_upper=2.5e-3, c_dc_lower=3.5e-3, i_cap_max=15.0,
    f_sw=10e3, pwm_strategy=:SPWM,
    pwm_dc_source_r=0.08, pwm_dc_source_l=80e-6,
    pwm_dc_harmonics=96, pwm_carrier_samples=256)
r = solve_advanced_inverter(net3, finite_dc; per_unit=true, s_base=20e3)

@show r.i_dc_bridge_switching_rms r.i_cap_switching
@show r.i_dc_source_switching_rms r.p_dc_source_switching_loss
@show r.dv_switching_upper_rms r.dv_switching_lower_rms
@show r.pwm_dc_network_margin
```

The reported harmonic currents satisfy DC-node KCL frequency by frequency.
Unretained bridge-current energy is assigned to the capacitor for conservative
thermal closure; source current and switching voltage contain the retained
series. Require a finite positive `pwm_dc_network_margin` and demonstrate
convergence in `pwm_dc_harmonics`/`pwm_carrier_samples`. A value near zero flags
parallel cancellation between source inductance and link capacitance, not a
certified small-signal stability margin. Source resistance loss belongs to the
upstream DC network and is therefore reported separately from `p_dc`.

![DC-source and capacitor current sharing at carrier harmonics](../assets/ibr/generated-dc-source-sharing.svg)

`:SPLIT_DC` currently supports `:SPWM` because the physical capacitor midpoint
fixes its zero reference. The 3-leg and 4-leg models also support centered
continuous PWM through common-mode injection. Direct hook stamping deliberately
does not run the outer iteration: either use this convenience solver or supply
an audited `pwm_current_factor` with `pwm_strategy=:NONE`.

![Carrier-level PWM audit and conservative reserve closure](../assets/ibr/generated-pwm-ripple-closure.svg)

### Analytical switching envelopes and peak-current limits

The options in this section are alternatives to the sequential audit above for
monolithic three/four-leg bridges with centered PWM and an L filter.

`pwm_current_envelope=true` enables an all-duty analytical AC-current
reserve in the shared plant constraints. It requires a declared `v_dc_max`,
nonlinear DC energy and a monolithic three/four-leg L filter with proportional
passive R/L. The maximum bus voltage is used in the carrier approximation.
Both phase arms and the physical neutral receive total RMS bounds. This option
is separate from the truncated harmonic audit `pwm_ac_ripple`; they cannot be
enabled together. Additional manual RMS reserves are added conservatively.

`i_peak_max`, `i_grid_peak_max` and `In_peak_max` optionally declare peak-current
limits in amperes. No peak rating is inferred from an RMS rating. With PWM,
these limits require the current envelope and include its peak bound plus the
fundamental sinusoidal peak. With PWM disabled they constrain the fundamental
waveform. An expert RMS reserve alone does not specify a peak waveform and
cannot be combined with a declared peak limit. Extracted plant records expose
`i_total_rms_bound`, `i_grid_total_rms_bound`, `i_total_peak_bound` and
`i_grid_total_peak_bound`; these are bounds, not predicted switched waveforms.
Unavailable bounds are `nothing`; an RMS reserve does not imply a known peak.

The analytical reserve assumes periodic carrier ripple and frozen slow
quantities. Its conservative inequalities within that approximation are
distinct from the coupled DC thermal bound and its frozen-current allowance. Coupled circuit/feeder
transients still require time-domain validation.

`pwm_dc_voltage_envelope=true` combines that AC-current envelope with nonlinear
DC energy. It requires both absolute DC-voltage limits, an open carrier-frequency
source and waveform-resolved current bounds. RMS-only manual AC/DC allowances
are rejected because they cannot establish a voltage peak. The reserve includes
frozen fundamental gate current and the mean-subtracted gate/AC-ripple-current
product. `v_dc_min` / `v_dc_max` then constrain the complete LF-plus-carrier
envelope; `dv2_max` retains its low-frequency Fourier meaning. The same reserve
reduces full-cycle modulation headroom and widens the thermal model's bus
denominator bounds. Sizing and hardware tolerances do not change.

`dc_link_energy_diagnostics` exposes `switching_voltage_bound_V`,
`combined_minimum_V` and `combined_maximum_V`. Plant/operation results also
report combined bounds and margins. Positive voltage lifts and one-sided
0.01 V energy-norm / 1 mA current-norm padding keep the numerical model smooth
and conservative; independent SI checks use exact current magnitudes.
Combined-voltage service allocation defaults to monotone Ipopt barrier
continuation, with caller options preserved. This remains a periodic carrier
approximation with the declared constant-input-power, fixed mean-loss model;
it does not bound arbitrary transients or cumulative mean-voltage drift.

### AC switching ripple through L and LCL filters

Enable `pwm_ac_ripple=true` when the supplied filter inductances are meaningful
at the switching frequency:

```julia
ac_pwm = AdvancedInverter(; id="inv", bus="poc",
    phase_terminals=["a", "b", "c"], neutral="n",
    topology=:FOUR_LEG, s_max=20e3, i_max=35.0, In_max=25.0,
    v_dc=800.0, c_dc=3e-3, i_cap_max=20.0,
    r_filter=0.04, x_filter=0.47, x_filter_neutral=0.47,   # 1.5 mH at 50 Hz
    r_filter_grid=0.03, x_filter_grid=0.16,                # 0.5 mH
    c_filter_mid=10e-6, r_filter_damping=1.0, i_grid_max=35.0,
    f_sw=10e3, pwm_strategy=:CENTERED, pwm_ac_ripple=true)
r = solve_advanced_inverter(net3, ac_pwm)
@assert solve_status(r).publishable

@show r.i_ac_switching_rms r.i_grid_switching_rms
@show r.i_filter_shunt_switching_rms r.i_neutral_switching_rms
@show r.i_ac_total_rms r.i_grid_total_rms r.i_neutral_total_rms
```

The audit Fourier-expands the correlated pole-voltage error and solves every
retained carrier harmonic through the full conductor primitive. Consequently,
neutral inductance and mutual coupling affect all phase currents, while an
explicit LCL model distinguishes converter-arm, midpoint-capacitor, and
grid-arm stress. The sequential solve reserves the predicted switching RMS
inside `i_max`, `i_grid_max`, and `In_max`; corresponding `*_reserved` results
must cover the predicted values within tolerance.

The filter values matter. Ripple scales as `1/(L f_sw)`, and a four-leg bridge
without a neutral inductor returns the carrier common-mode ripple of all three
phases through the fourth leg. With 0.25 mH phase inductors and no neutral
inductor, this 800 V, 10 kHz plant would carry about 30 A RMS of neutral
switching ripple, more than its 25 A `In_max`, and no operating point would be
feasible. The 1.5 mH phase and neutral inductors above give about 1.2 A.

`pwm_ac_harmonics` controls Fourier truncation. Increase it together with
`pwm_carrier_samples` and demonstrate convergence for boundary studies. The
reported `*_pp` values reconstruct the retained carrier series and are therefore
especially sensitive to truncation. The current audit does not include the
separate POC shunt `b_filter_shunt`, which is a fundamental-frequency
compatibility element rather than a specified physical high-frequency branch.

![AC carrier harmonics through the reduced-L and LCL networks](../assets/ibr/generated-ac-ripple-network.svg)

`i_cap_max` composes with `In_max`; whichever binds, binds. For `:SPLIT_DC` it
may also be supplied *instead of* `In_max` — the bank rating bounds `|I_n|` on
its own. For `:FOUR_LEG`, capacitor ratings do not protect the fourth leg:
its optional `In_max` rating must be supplied separately when that protection
is needed. The solved bank currents and thermal equivalents are reported,
including when no thermal rating is enforced:

```julia
r = solve_advanced_inverter(net3, AdvancedInverter(; id="inv", bus="poc",
        phase_terminals=["a","b","c"], neutral="n", s_max=20e3,
        topology=:SPLIT_DC, v_dc=800.0, c_dc=2.8e-3, i_cap_max=12.0))
r.i_cap        # capacitor RMS ripple current (A) vs the 12 A rating
r.i_cap_thermal # thermally equivalent current used by the rating constraint
r.i_neutral    # what was left for neutral current after the 2ω share
```

This is the model-side statement of the sizing rule above: tightening
`i_cap_max` on a split link visibly trades away neutral capability, while on a
4-leg it only reduces the bus ripple.

**Current limits** are per-phase `|I_x| \le i_{max}` and the neutral limits above.
With AC PWM closure enabled, each becomes a total-RMS constraint such as
``|I_x|^2+I_{x,sw}^2\le i_{max}^2``; the fundamental-only interpretation is
retained when `pwm_ac_ripple=false`.
Optional `i_zero_max`, `i_positive_max`, and `i_negative_max` independently bound
the Fortescue RMS components. For a four-wire connection the reported values
satisfy `i_neutral ≈ 3*i_zero`; a 3-wire topology enforces `i_zero = 0` through
KCL. `dv_mid_max` can additionally cap the split-link RMS midpoint ripple
`|N|` (`|I_n|/(ω(C_u+C_l))` for equal banks); `v_mid_mean_max` separately limits the unequal-bank mean
offset after any bounded `q_mid_balance_max` correction.
The sampling makes these outer approximations and converges as `N→∞`.
A finite sample count alone gives no a priori uniform feasibility guarantee
with endogenous ripple; use the point-specific enclosure below. `result.switching_margin` is the
minimum rail headroom in volts on a separate post-solve grid of at least 3600
angles. A negative value is a concrete between-sample violation and should reject
the point; a positive value is a dense numerical audit, not a formal global
certificate. Every per-sample voltage constraint is linear in the phasor
variables and ripple auxiliary `D`, while the ripple link and other optional
device features make the full model a smooth NLP (Ipopt).

`physical_feasibility(r).rail` additionally encloses the minimum headroom over
the full electrical cycle, using an adaptive Taylor bound for the declared
fundamental/2ω waveform. Standalone solvers add violating angles and re-solve
by default. `rail_refinement=false` keeps the original sampled formulation for
research, while the independent physical gate still rejects missed violations.
Use `solve_status(r).publishable`, rather than the termination string, to select
accepted results. See [verification](../ibr/verification.md) for scope and
tolerances.

For active PWM closure, publication also requires finite carrier predictions,
validated reserve convergence and actual predicted thermal/total RMS limits.
`physical_feasibility(r).checks` exposes the `pwm_actual_*` values and margins.
Reaching `pwm_max_iterations` with an unclosed reserve never publishes the last
fundamental optimum. An actual bound violation triggers further reserve updates
even when the numerical closure tolerance has been met.

## API reference

The [advanced inverter API](../api/advanced_inverter.md) lists the public types, functions and result fields
for this guide.
