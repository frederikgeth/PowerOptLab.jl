# Power-energy battery storage

> **Kind:** Component model · **Maturity:** promotion candidate · **Direction:** forward · **Temporal:** inter-temporal (state of charge)

This page gives the equations of [`StorageDevice`](@ref), the power-energy (PE)
battery model, for readers who need to know what a PE schedule assumes. It
covers the AC port, the energy balance, the operating-mode options and the
results. To choose between PE and IVQ storage, start with the
[battery storage overview](battery_storage.md).

## The AC port

The battery connects to the network through a converter port at one bus. Each
phase terminal ``k`` injects a complex current ``I_k`` (A) into the network
and the same current returns through the `neutral` terminal, so the port is
wye-connected; phase-to-phase (delta) ports are not supported. With
``V_k`` the voltage of phase ``k`` relative to the neutral (V), the port's
complex power per phase and in total is

```math
S_k = P_k + jQ_k = V_k I_k^*, \qquad P = \sum_k P_k, \qquad Q = \sum_k Q_k .
```

These currents are added to Kirchhoff's current law at the bus, so the battery
draws or supplies real current and its effect on voltages and losses follows
from the network model.

The net active power splits into nonnegative charge and discharge powers
``p^\text{c}`` and ``p^\text{d}`` (W), with discharge positive:

```math
P = p^\text{d} - p^\text{c}, \qquad
0 \le p^\text{c} \le p^\text{c}_\text{max}, \qquad
0 \le p^\text{d} \le p^\text{d}_\text{max}, \qquad
q_\text{min} \le Q \le q_\text{max}.
```

The optional ratings add a circular apparent-power limit, a current limit per
phase and a limit on the returned neutral current:

```math
P^2 + Q^2 \le s_\text{max}^2, \qquad
\lvert I_k \rvert \le i_\text{max}, \qquad
\Bigl\lvert \sum_k I_k \Bigr\rvert \le i_{\text{n},\text{max}} .
```

Multi-phase ports require `i_max`, because a limit on total power does not
bound the current of an individual conductor. `phase_policy=:equal_power` sets
``P_k`` and ``Q_k`` equal on every phase; `:independent` lets the optimizer
redistribute power between phases within the current limits.

The reactive bounds default to zero (unity power factor). If you widen them
without `s_max` or `i_max`, active and reactive power are limited separately
and the capability region is a rectangle: the device can deliver its full
active and full reactive power at the same time. Supply `s_max` (or `i_max`) to
obtain the circular capability of a converter.

## Energy balance

The stored energy changes by the charge power times the charging efficiency,
minus the discharge power divided by the discharging efficiency. For period
``t`` of duration ``\Delta t_t`` (h), with stored energy ``E_t`` (Wh) at its start,

```math
E_{t+1} = E_t + \left(\eta^\text{c}\, p^\text{c}_t - \frac{p^\text{d}_t}{\eta^\text{d}}\right)\Delta t_t,
\qquad E_\text{min} \le E_t \le E_\text{max} \text{ for every } t .
```

The powers are constant within a period, so the energy is linear in time and
bounds at the period boundaries hold throughout. ``E_1`` is `energy_init`. The
terminal energy equals ``E_1`` when `cyclic=true` (the default) or
`energy_final` when that is supplied.

The model has no self-discharge, no degradation cost and no state-dependent
power derating: the charge and discharge limits apply at every stored energy.
Use the [IVQ model](ivq_battery.md) when power limits depend on cell voltage.

## Simultaneous charging and discharging

Efficiencies below one do not prevent the optimizer from charging and
discharging in the same period. Raising both ``p^\text{c}`` and ``p^\text{d}``
by ``x`` leaves the net power ``P`` unchanged but removes
``x\,(1/\eta^\text{d} - \eta^\text{c})\,\Delta t`` of stored energy: the battery
becomes a controllable dump load. An optimizer uses that whenever wasting
energy lowers the objective: at a negative price, or when the battery is full
and absorbing surplus generation would relieve a voltage or thermal limit. The schedule
is then not one a real battery can follow.

The `operation` keyword selects how this is handled for a bidirectional device.
With normalized powers ``a = p^\text{c}/p^\text{c}_\text{max}`` and
``b = p^\text{d}/p^\text{d}_\text{max}``:

| `operation` | Constraint | Solver |
|:--|:--|:--|
| `:relaxed` (default) | ``a\,b \le \varepsilon``, with `complementarity_tolerance` ``\varepsilon = 10^{-8}`` | any NLP solver, such as Ipopt |
| `:complementarity` | ``0 \le a \perp b \ge 0`` | an MPCC solver such as CCOpt, through `configure!` |
| `:independent` | none | any; for research comparisons only |

`:relaxed` is a smooth approximation, not exact exclusion: it still permits
``\min(a, b)`` up to ``\sqrt{\varepsilon} = 10^{-4}``, which is 4 W on a 40 kW
rating. Check `diagnostics.simultaneous_power_w` in the result. A direction with
a zero rating is fixed to zero. The
[operating-mode guide](../ev/modes.md) gives a counterexample and compares the
solvers.

## Usage

```julia
using PowerOptLab
bat = StorageDevice(
    id              = "bat",
    bus             = "bus1",
    p_charge_max    = 40e3,     # W
    p_discharge_max = 40e3,     # W
    s_max           = 40e3,     # VA, circular capability
    q_min           = -20e3,    # var
    q_max           = 20e3,     # var
    energy_max      = 100e3,    # Wh
    energy_init     = 40e3,     # Wh
    eff_charge      = 0.95,
    eff_discharge   = 0.95,
    cyclic          = true,     # terminal energy == initial energy
)
```

Pass the device to [`solve_multiperiod_opf`](@ref) with one network snapshot per
period; the [multi-period OPF guide](../problems/multiperiod.md) has a complete
example. Before building the model, the solve checks that power limits are
finite and nonnegative, energy bounds are ordered, efficiencies lie in
``(0, 1]``, and the bus and terminals exist in every snapshot.

## Results

`res.dispatch[id]` holds, in SI units, `p_charge`, `p_discharge`, `p_net` and
`q` per period, and `energy_wh` (Wh) at each of the ``T + 1`` period
boundaries. Phase powers, conductor currents and the neutral current are
reported per period. The `soc` field is a compatibility alias of `energy_wh`
with the same Wh values.

`diagnostics` holds residuals recomputed from the reported values in physical
units: energy balance (Wh), terminal energy error, AC power balance (W),
simultaneous power (W), and power, energy, current, neutral-current and
apparent-power limit violations. Check [`solve_status`](@ref) and these
residuals before using a schedule. The [battery storage API](battery_storage_api.md)
lists the result types.

[Electric vehicles](../ev/index.md) reuse this energy balance and port model,
with availability and departure requirements added.
