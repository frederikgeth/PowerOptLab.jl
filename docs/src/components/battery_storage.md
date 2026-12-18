# Battery storage models

This page is for readers choosing how to represent a battery in a multi-period
study. It explains the two models PowerOptLab provides, what each one includes
and leaves out, and their sign conventions. Afterward you can choose a model and
know which data it needs.

## Two choices of stored state

A battery model must say what it stores and how the stored quantity changes
with the power exchanged at its terminals.

The **power-energy (PE)** model, [`StorageDevice`](@ref), stores energy in Wh.
Charging and discharging change it through fixed one-way efficiencies, and the
AC power at the point of connection is bounded by fixed ratings. It needs only
a usable energy, power ratings and two efficiencies, which is the data a
datasheet or a planning study usually supplies.

The **current-voltage-charge (IVQ)** model, [`IVQBattery`](@ref), stores charge,
as a fraction of cell capacity. The cell terminal voltage follows an
equivalent circuit, an open-circuit voltage (OCV) behind a resistance, so the
energy exchanged per ampere-hour depends on the state of charge and on the
current. Voltage and current limits apply to the cell, and the AC side is an
[`AdvancedInverter`](@ref) with its own losses and ratings. It needs an OCV
curve, a resistance, a capacity and cell limits.

Both models conserve their stored quantity exactly between periods for the
power or current held constant over a period. They differ in what that
quantity is: the PE model's `energy_wh` is energy, the IVQ model's `soc` is
charge. The PE result also has a field named `soc`, a compatibility alias of
`energy_wh` in Wh; it is not a state of charge.

## Sign conventions

Discharge is positive in both models.

| Quantity | Model | Positive when | Unit |
|:--|:--|:--|:--|
| `p_net` = ``p^\text{d} - p^\text{c}`` | PE | the battery delivers power to the network | W |
| `p_charge`, `p_discharge` | PE | always nonnegative | W |
| `p_poc` | IVQ | the inverter delivers power to the network | W |
| `p_dc` | IVQ | the pack delivers power to the DC link | W |
| `i_cell`, `i_pack` | IVQ | the cell discharges | A |

## What each model includes

| Effect | PE `StorageDevice` | IVQ `IVQBattery` |
|:--|:--|:--|
| Stored state | energy (Wh) | charge, as SoC fraction |
| Conversion loss | fixed one-way efficiencies | cell ``i^2 R``, plus the inverter's loss model |
| Power limits | fixed AC charge and discharge ratings; optional VA, phase and neutral current limits | cell current and voltage limits, and the inverter's ratings |
| Limits that depend on state of charge | none | through OCV(soc) and R(soc) |
| Reactive power | box bounds, circle with `s_max` | the inverter's capability |
| Phase connection | wye (phase to neutral), one or more phases | the inverter's topology |
| Simultaneous charge and discharge | possible; controlled by `operation` | not applicable: one signed current |
| Self-discharge, degradation, temperature | not modeled | not modeled |
| Polarization, relaxation, hysteresis | not applicable | not modeled (Rint circuit) |

## Choosing a model

Use the PE model when declared ratings and efficiencies are the evidence you
have, or when the study is about scheduling against prices and network limits
rather than about the battery. It is the simpler problem: the energy balance is
linear, although the coupled AC network problem remains nonconvex.

Use the IVQ model when the deliverable power depends on the state of charge,
for example near an empty battery where cell voltage, not the inverter rating,
limits discharge, or when you want resistive loss to grow with current. Its
results are only as good as the cell parameters, and the illustrative presets
are not calibrated.

Both models can be scheduled together in one horizon with
[`solve_multiperiod_opf`](@ref).

## Pages in this section

| Page | Type | Use it to |
|:--|:--|:--|
| [PE versus IVQ](../tutorials/battery_storage_models.md) | tutorial | match the two models on a small case, then see where they differ |
| [Power-energy model](pe_storage.md) | explanation | read the PE equations, limits and operating modes |
| [Current-voltage-charge model](ivq_battery.md) | explanation | read the IVQ equations, time discretization and converter coupling |
| [Cell chemistry data](battery_chemistry_data.md) | how-to | build a `BatteryChemistry` from data, and see what the presets are |
| [Battery storage API](battery_storage_api.md) | reference | look up constructors and result fields |

[Electric vehicles](../ev/index.md) reuse the PE energy account with vehicle,
equipment and departure requirements. The
[multi-period OPF guide](../problems/multiperiod.md) describes the scheduling
problem both models enter.
