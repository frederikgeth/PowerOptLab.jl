# Multi-period OPF

> **Kind:** Problem specification · **Maturity:** promotion candidate · **Direction:** forward · **Temporal:** inter-temporal

[`solve_multiperiod_opf`](@ref) co-optimizes a sequence of network snapshots in
one JuMP model, with storage/EV devices whose state of charge links each period
to the next. This is the formulation the single-snapshot `solve_opf` cannot
express, because state of charge couples time steps.

The optimisation contains the network equations for each operating point,
energy balances between intervals and a total energy-cost objective. Each
snapshot's generation-cost rate is multiplied by its duration, specified by
[`TimeGrid`](@ref). KCL is enforced at every snapshot. Use `dt_h` when all
intervals have the same duration.

## Worked example: battery arbitrage

Two periods with a time-varying slack import price (set via each snapshot's
`voltage_source` `cost`). A cyclic battery discharges into the expensive period
and recharges in the cheap one:

```julia
using PowerOptLab
using BMOPFTools: parse_bmopf

net(price) = parse_bmopf("""
{"bus":{
    "sourcebus":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "bus1":     {"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"],
                 "v_min":[900.0],"v_max":[1100.0]}},
 "voltage_source":{"vs":{"bus":"sourcebus","terminal_map":["1"],
     "v_magnitude":[1000.0],"v_angle":[0.0],"cost":[$price]}},
 "linecode":{"lc":{"R_series_1_1":0.1}},
 "line":{"l1":{"bus_from":"sourcebus","bus_to":"bus1",
     "terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}},
 "load":{"ld1":{"bus":"bus1","terminal_map":["1","n"],
     "configuration":"SINGLE_PHASE","p_nom":[100000.0],"q_nom":[0.0]}}}
"""; from_string=true)

nets = [net(0.20), net(0.05)]      # expensive, then cheap
bat  = StorageDevice(id="bat", bus="bus1",
                     p_charge_max=40e3, p_discharge_max=40e3,
                     energy_max=100e3, energy_init=40e3, cyclic=true)

res = solve_multiperiod_opf(nets, [bat]; dt_h=1.0)

res.dispatch["bat"].p_net   # ≈ [ +40e3, −40e3 ]  discharge then charge (W)
res.dispatch["bat"].energy_wh   # ≈ [ 40e3, 0.0, 40e3 ]  (Wh, cyclic)
```

For nonuniform telemetry or tariff intervals, supply one positive duration per
snapshot. The same duration weights both the objective rate and state update:

```julia
grid = TimeGrid([0.25, 0.75])
res = solve_multiperiod_opf(nets, [bat]; time_grid=grid)
```

## Multiple devices

Pass a mix of [`StorageDevice`](@ref), [`EVDevice`](@ref),
[`ChargingSession`](@ref) and [`IVQBattery`](@ref); each gets its own
state-of-charge trajectory and constraints, all co-optimized in the same model:

```julia
res = solve_multiperiod_opf(nets, [bat, ev1, ev2]; dt_h=0.5)
```

For equipment-aware charging, pass `ChargingSession` objects. Their associated
`EV` and `EVSE` describe vehicle and outlet capabilities; they are not standalone
devices passed directly to this solver. See the [session guide](../ev/sessions.md).

Per-period economics come from the snapshots themselves — a time-varying import
price, differing loads, or any other per-snapshot data the BMOPFTools objective
sees.

## Result

[`solve_multiperiod_opf`](@ref) returns a [`MultiperiodResult`](@ref): the
per-period BMOPFTools result dicts (`res.snapshots`) plus each device's SI
`p_charge`, `p_discharge`, `p_net`, `q` and `energy_wh` trajectories in
`res.dispatch`, with physical residuals in `res.dispatch[id].diagnostics`.
`soc` is a compatibility alias of `energy_wh` in Wh. An
[`IVQBattery`](@ref) reports the fields listed in [`MultiperiodIVQResult`](@ref). See the API reference for [`solve_multiperiod_opf`](@ref) and
[`MultiperiodResult`](@ref).

Numerical values are published only when the shared solve reaches `OPTIMAL` or
`LOCALLY_SOLVED` with a feasible primal point. Iteration-limited, infeasible, or
relaxed-tolerance outcomes retain their termination status and return `NaN`
objective/trajectory values rather than presenting a candidate iterate as an
optimum.

## API reference

The [scheduling API](../api/multiperiod.md) lists the public types, functions and result fields
for this guide.
