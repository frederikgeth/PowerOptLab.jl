# [Inverter-based resources](@id ibr-index)

This chapter models inverter-based resources (IBRs), such as PV and battery
inverters, inside four-wire distribution-network optimization. It answers two
kinds of question:

- **Hardware.** Which operating points can a given converter reach, once its
  filter, bridge topology, neutral path and DC link are taken into account?
- **Control.** Which steady state does a network of locally controlled
  inverters settle at, and how do Volt-var and Volt-watt laws behave when the
  three phase voltages differ?

Both questions are posed as constrained nonlinear programs (NLPs) over the
fundamental-frequency phasors of an unbalanced network, with an explicit
neutral conductor. Every solved point is rechecked against the exact equations
before it is reported.

## Position in the literature

Distribution OPF usually treats an inverter as a bounded P–Q or current
injection at its point of connection (POC). Dall'Anese, Dhople, and Giannakis
(2014) is an early example. This chapter adds the converter's internal circuit,
following Heidari and Geth (2024). It also adds the line-frequency DC-link
ripple that Deakin, Heidari, and Deng (2025) showed can become an active OPF
constraint under unbalance.

On the control side, the equilibrium of local Volt-var control is well
understood for balanced or single-phase models. Farivar, Chen, and Low (2013)
and Zhou et al. (2021) cover existence and uniqueness; Eggli et al. (2021) and
Braslavsky, Collins, and Ward (2019) cover stability. Embedding piecewise
control curves in OPF also has precedent (Inaolaji, Savasci, and Paudyal 2021).

What is new here is the combination of three things:

- phase-aware control laws for three-phase inverters on unbalanced four-wire
  feeders;
- a circuit-level plant that limits what those laws can deliver; and
- an independent audit that separates solver success from physical
  acceptance.

The [references](@ref ibr-references) list the open questions. One of them is
which voltage the licensed AS/NZS 4777.2 and IEEE 1547 clauses require a
multi-phase inverter to sense.

## How to read this chapter

![Map of the chapter: learn, understand, apply, check](../assets/ibr/chapter-map.svg)

Read the four columns from left to right. Where you start depends on your
background:

- **Optimization researchers** may know the solvers but not the hardware.
  Start with the
  [controller-to-equilibrium workbook](../tutorials/controller_program_to_equilibrium.md),
  then read [From current limits to operating rules](../tutorials/inverter_constraints_and_control.md).
  The glossary below defines the power-engineering terms.
- **Power engineers** may know the hardware but not how a control loop becomes
  a constraint. Start with [Scientific foundations](@ref ibr-scientific-foundations)
  for the plant, then the workbook for how a control loop becomes a constraint.
- **Readers planning a study** can go straight to
  [Run a full network OPF](full_network_opf.md). It solves three inverters on a
  seven-bus feeder and replays the result independently.

## Two inverter models

The BMOPFTools engine provides an ordinary IBR: a controlled, bounded current
injection at the POC. PowerOptLab adds [`AdvancedInverter`](@ref), a
circuit-aware fundamental-frequency model. It is needed when the converter's
internal voltage, output filter, bridge topology, neutral path or DC-link
stress changes the feasible operating set. Use the ordinary IBR when the
study is stated in terms of terminal power and current limits.
[When the POC IBR is not enough](@ref advanced-inverter-modelling) shows how
to choose.

![Fidelity ladder from POC injection through EMT](../assets/ibr/fidelity-ladder.svg)

`AdvancedInverter` represents RMS fundamental phasors and derives selected
line-frequency DC quantities from them. It includes:

- an internal converter node behind either a reduced series primitive or an
  explicit LCL filter (two arms, a damped midpoint capacitor, optional POC
  shunt);
- converter or PCC apparent-power limits and optional conductor-current
  limits;
- a switching-feasibility region for each topology;
- zero-, positive- and negative-sequence current limits;
- neutral current, split-link midpoint motion and balancing charge, 2ω power
  pulsation, DC-bus voltage ripple, and frequency-weighted capacitor heating
  budgets;
- an optional ideal-PWM carrier audit, with finite DC-source R–L sharing and
  carrier harmonics through the L or LCL filter;
- fixed, current-linear and current-quadratic converter losses, and capacitor
  ESR losses; and
- a bounded balanced internal voltage for steady-state grid-forming studies.

![Comparison of the three implemented three-phase converter topologies](../assets/ibr/topology-comparison.svg)

| `topology` | AC conductors | Neutral return | DC structure | Distinct limiting mechanism |
| --- | ---: | --- | --- | --- |
| `:THREE_LEG` | 3 | none; `ΣIₓ = 0` | monolithic link | line-to-line switching hull |
| `:SPLIT_DC` | 4 | capacitor midpoint | two possibly unequal half-banks in series | half-bus utilization, midpoint motion, individual-bank heating |
| `:FOUR_LEG` | 4 | fourth semiconductor leg | monolithic link | fourth-leg current and loss |

`:SPLIT_DC` is a three-leg bridge with a split capacitor link. It is not the
reconfigurable four-leg-plus-split-link hybrid studied by Deakin, Deng,
Odhano, and Heidari (2026).

## Control laws as constraints

![A control law in forward simulation and in optimization](../assets/ibr/simulation-vs-optimization.svg)

A forward simulator applies a control law as a step in an iteration: measure
the voltage, evaluate the law, solve the network, and repeat. Here the same law
is a constraint, solved together with the network and hardware limits. The two
describe the same steady state when it exists and is unique. When it is not
unique, the objective selects among the equilibria. Neither view shows that
the steady state is stable;
[closed-loop evidence diagnostics](closed_loop_evidence.md) screens for that
separately. The [reproduction cases](formulation_reproductions.md) test when
the two views select the same operating point.

Piecewise-linear laws have kinks, which an interior-point solver cannot handle
directly. They are therefore replaced by smooth approximations with stated
error bounds. [Phase-aware local control laws](@ref ibr-phase-aware-control-laws)
derives those bounds.

## From a solve to a result

![Build, solve, extract, audit, publish](../assets/ibr/solve-audit-publish.svg)

The solver works with scaled variables and a small bound relaxation, so its
success is not evidence that every hardware limit holds. Each result is
therefore re-evaluated in SI units against the exact equations, and
`solve_status(result).publishable` is `true` only if that audit passes too.
A rejected point keeps its values for diagnosis.
[Verification and benchmark cases](@ref ibr-verification) maps each claim to
its test.

## Study tutorials

Four tutorials turn the equations into comparative studies. Each starts from a
complete BMOPF network and includes numerical assertions:

- [Choosing an IBR topology under unbalance](@ref ibr-topology-under-unbalance)
  compares three-leg, four-leg and split-DC capability on the same balanced
  and sequence-rich grids.
- [DC-source impedance and split-link carrier stress](@ref ibr-dc-source-and-split-link)
  covers harmonic current sharing, source loss, antiresonance screening and
  unequal rail ripple.
- [Carrier harmonics through L and LCL filters](@ref ibr-ac-harmonics-lcl)
  separates converter, grid, capacitor and neutral ripple.
- [A mixed-controller Australian feeder](../tutorials/ibr_mixed_controller_fleet.md)
  runs a fleet with different local laws on a prepared 55-bus Australian
  low-voltage feeder.

Run them from the repository root with
`julia --project=. scripts/run_study_tutorials.jl`. CI runs them on Julia 1.10
and the current stable release.

## Glossary

| Term | Meaning |
| --- | --- |
| POC, PCC | Point of connection (common coupling): the network bus where the inverter connects. |
| Phasor | Complex number for the amplitude and phase of a sinusoid at the fundamental frequency; RMS-scaled here. |
| Fortescue sequences | Zero-, positive- and negative-sequence components ``I_0, I_1, I_2`` of three phase quantities. A balanced set has only ``I_1``. |
| Unbalance factor | Magnitude of ``U_2`` divided by magnitude of ``U_1``. |
| 2ω ripple | Power oscillating at twice the line frequency under unbalance. It makes the DC-link voltage ripple. |
| Switching hull | The set of AC voltages a bridge can synthesize from its DC voltage, under linear modulation. |
| Split link | Two series capacitor banks whose midpoint carries the neutral current. |
| LCL filter | Converter-side inductor, shunt capacitor, grid-side inductor. |
| Volt-var, Volt-watt | Piecewise-linear laws that set reactive power, or cap active power, as a function of measured voltage. |
| Equilibrium | A network state at which every local law is satisfied simultaneously: a fixed point of the closed loop. |
| Smoothing | Replacing a kinked function, such as a max, by a differentiable approximation with a width parameter. |
| Publishable | Solver status acceptable and the independent physical audit passed. |

## Scope

This is not a harmonic power flow, a sequence-impedance scan, an averaged
control model or a switched EMT model. `grid_forming=true` is a steady-state
internal-voltage constraint. It is not evidence of synchronization, fault
ride-through, black start, stable current limiting or power sharing. The
carrier audit is an ideal PWM reconstruction around a frozen fundamental
operating point, not a switched network solution. Going further right on the
fidelity ladder needs controller transfer functions, filter parasitics,
semiconductor and capacitor data, and a different validation oracle.

## Figure sources

Files named `generated-*` are produced by `docs/scripts/generate_ibr_figures.jl`
from the model equations, so numerical labels cannot drift from the
derivation. The exceptions are:

- `generated-current-projection.svg`, produced by
  `scripts/formulations/plot_current_projection.py`;
- `pq-operating-choices.svg` and `pq-voltage-closeup.svg`, produced by
  `scripts/formulations/ibr_pq_geometry.py`.

The remaining diagrams are hand-drawn schematics with no numerical content.
