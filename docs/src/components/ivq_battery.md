# Current-voltage-charge (IVQ) battery

> **Kind:** Component model · **Maturity:** prototype · **Direction:** forward · **Temporal:** single-snapshot + multi-period

This page gives the equations of [`IVQBattery`](@ref), the current-voltage-charge
battery model, for readers who need limits that depend on the state of charge.
It covers the cell voltage law, the coupling to the converter, the time
discretization of a schedule and how to check a result. To choose between IVQ
and PE storage, start with the [battery storage overview](battery_storage.md);
to build a cell model from data, see [cell chemistry data](battery_chemistry_data.md).

The model tracks charge rather than energy and represents the cell terminal
voltage explicitly, so voltage and current limits apply to the cell. It
follows the charge-based formulation of

> P. Aaslid, F. Geth, M. Korpås, M. M. Belsnes, O. B. Fosso,
> *Non-linear charge-based battery storage optimization model with bi-variate
> cubic spline constraints*, Journal of Energy Storage 32 (2020) 101979.
> [doi:10.1016/j.est.2020.101979](https://doi.org/10.1016/j.est.2020.101979)

with a different voltage model, described below.

## Cell terminal voltage

The terminal voltage of a cell is its open-circuit voltage minus the drop
across an internal resistance. With state of charge ``\mathrm{soc}`` (fraction
of capacity) and cell current ``i`` (A, positive on discharge),

```math
v(\mathrm{soc}, i) = \mathrm{OCV}(\mathrm{soc}) - i\, R(\mathrm{soc}),
```

where OCV (V) is non-decreasing in SoC and ``R \ge 0`` (Ω). This is the
zeroth-order equivalent circuit, often called Rint. With positive resistance the
voltage sags on discharge and rises on charge. The only cell loss is
``i^2 R``; the model has no coulombic (charge) inefficiency and no
self-discharge. It omits polarization dynamics, relaxation, rate dependence
and hysteresis, which matter especially for LFP cells.

A pack of ``n_\text{s}`` cells in series and ``n_\text{p}`` strings in parallel
has terminal voltage ``n_\text{s} v``, current ``n_\text{p} i`` and DC power
``n_\text{s} n_\text{p} v i``. Each cell must satisfy

```math
v_\text{min} \le v \le v_\text{max}, \qquad
-i_\text{ch,max} \le i \le i_\text{dch,max}, \qquad
\mathrm{soc}_\text{min} \le \mathrm{soc} \le \mathrm{soc}_\text{max}.
```

Because loss grows with current, the cell has a current-dependent efficiency
rather than fixed parameters. At a fixed SoC and equal current magnitudes,
``\eta = v(\mathrm{soc}, i) / v(\mathrm{soc}, -i)``, which falls as current rises.
This is an instantaneous cell ratio, not a round-trip energy efficiency over a
cycle, and it excludes converter losses.

With constant OCV and ``R = 0``, cell power is proportional to current and
stored energy to charge, and the model reduces to a lossless PE account at the
cell. The [PE versus IVQ tutorial](../tutorials/battery_storage_models.md)
shows this case and what else must match for the two models to agree.

## Coupling to the converter

The battery attaches to the DC port of an [`AdvancedInverter`](@ref), which
models the connection to the network, the output filter, converter losses and
the apparent-power and topology limits. The two are coupled through power:

```math
n_\text{s} n_\text{p}\, v\, i = P_\text{dc} \quad (\text{W}),
```

with ``P_\text{dc}`` the inverter's DC-link power. The inverter's DC-link
voltage `v_dc` is a fixed parameter, not the pack voltage. For a single-phase
inverter `v_dc` enters only an optional modulation cap. For three-phase
topologies the switching limits use the fixed `v_dc`, so they do not follow the
pack voltage as the SoC changes; set `v_dc` to the nominal pack voltage.

## A single operating point

[`solve_ivq_battery`](@ref) solves one snapshot with the SoC fixed at
`soc_init`. It computes the power the battery can deliver or absorb under the
cell and converter limits.

```julia
using PowerOptLab

chem = illustrative_lfp()
inv  = AdvancedInverter(id="bat", bus="poc", s_max=5000.0)
bat  = IVQBattery(id="bat", bus="poc", chemistry=chem,
                  n_series=100, n_parallel=1, soc_init=0.6, inverter=inv)

r = solve_ivq_battery(net, bat; objective=:max_export)
r.p_poc      # power delivered to the network (W)
r.v_cell     # cell terminal voltage (V); below OCV when discharging
r.i_cell     # cell current (A, positive on discharge)
r.p_dc       # DC-link power (W)
```

`objective` is `:max_export` (discharge until a cell or converter limit binds),
`:max_charge`, or `:min_loss` with a `p_set` delivery target.

## A schedule over several periods

[`solve_multiperiod_ivq`](@ref) co-optimizes a chronological sequence of
snapshots with the SoC linking the periods. The SoC is a decision variable, so
OCV enters the model as a function of it: an affine expression for constant and
linear chemistries, and a registered nonlinear operator for tabulated ones.

```julia
nets = [net_expensive, net_cheap]            # e.g. differing voltage_source `cost`
bat  = IVQBattery(id="bat", bus="poc", chemistry=illustrative_lfp(),
                  n_series=300, n_parallel=1, soc_init=0.5, inverter=inv, cyclic=true)
res  = solve_multiperiod_ivq(nets, [bat]; dt_h=1.0)
res.dispatch["bat"].soc      # SoC at the T+1 period boundaries
res.dispatch["bat"].i_cell   # cell current per period
```

## Time discretization

Each period ``t`` of length ``\Delta t_t`` (h) has one cell current ``i_t``
(A, positive on discharge), held constant over the period. The state of charge
therefore moves linearly from ``\mathrm{soc}_t`` to ``\mathrm{soc}_{t+1}``, and
three quantities follow from that path.

The charge balance removes ``i_t \Delta t_t`` ampere-hours from a cell of
capacity ``q_\text{cell}`` (Ah). It is exact for a constant current, so a cyclic
horizon enforces ``\sum_t i_t \Delta t_t = 0``:

```math
\mathrm{soc}_{t+1} = \mathrm{soc}_t - \frac{i_t\,\Delta t_t}{q_\text{cell}}.
```

The DC energy of a period is the integral of terminal voltage times current
along that path. The charge balance gives ``i_t \Delta t_t = q_\text{cell}
(\mathrm{soc}_t - \mathrm{soc}_{t+1})``, so the integral can be written with
``U`` and ``W``, the antiderivatives of OCV (V) and ``R`` (Ω) with respect to
SoC. The pack power coupled to the inverter is

```math
P_{\text{dc},t} = \frac{n_\text{s} n_\text{p}\, q_\text{cell}}{\Delta t_t}
\Bigl[\bigl(U(\mathrm{soc}_t) - U(\mathrm{soc}_{t+1})\bigr)
 - i_t \bigl(W(\mathrm{soc}_t) - W(\mathrm{soc}_{t+1})\bigr)\Bigr].
```

This is the exact energy of the Rint model for a constant current, for every
chemistry built by [`thevenin_chemistry`](@ref), [`linear_chemistry`](@ref)
and [`tabulated_chemistry`](@ref): their OCV and resistance are constant,
affine or PCHIP, and the PCHIP antiderivative is a piecewise quartic. A
`BatteryChemistry` built directly from arbitrary functions has no closed-form
antiderivative; it uses Simpson's rule for the mean OCV and resistance over the
period, which is exact for a cubic in SoC. `v_cell` and `v_pack` in the
results are the period-mean voltage, so `p_dc = v_pack · i_pack`.

The terminal voltage ``\mathrm{OCV}(s) - i_t R(s)`` must stay within
`v_cell_min` and `v_cell_max` over the whole period. The model enforces the
limits at both period boundaries and reports those voltages as
`v_cell_start` and `v_cell_end`. For monotone OCV and constant resistance the
voltage is monotone along the path, so the boundary checks cover the period.
With a tabulated `R(soc)` the interior is not checked.

A model that evaluates OCV only at ``\mathrm{soc}_t`` credits a discharge
at the higher starting voltage and charges at the lower one. Every cycle then
gains about ``\mathrm{OCV}' \, Q \, \Delta\mathrm{soc}^2`` of energy, which an
optimizer uses even at constant prices. The test suite checks for this
directly: at equal prices, a lossless battery with OCV rising 1.2 V across its
window must not lower the supply cost.

The terminal state is set by `cyclic=true` (return to `soc_init`) or
`soc_final`. The objective is the horizon energy cost: each snapshot's cost rate
times ``\Delta t_t``.

## Scheduling with other devices and checking the result

`IVQBattery` implements the same device lifecycle as [`StorageDevice`](@ref),
so [`solve_multiperiod_opf`](@ref) schedules IVQ batteries, PE storage and EV
charging in one horizon. [`solve_multiperiod_ivq`](@ref) is that solve
restricted to IVQ batteries.

Each battery's `dispatch[id].diagnostics` holds residuals recomputed from the
chemistry functions in physical units: the charge balance (Ah), terminal SoC
error, SoC, current and voltage limit violations, and `dc_energy_error_wh`, the
DC energy delivered to the inverter minus an independent 200-interval
quadrature of the Rint model. The voltage check samples 201 points along each
period's SoC path, so it also covers a tabulated `R(soc)`. Check
[`solve_status`](@ref) and these residuals before using a schedule.

## Numerical behavior

The coupled cell and converter model is nonconvex: the DC power is a product of
voltage and current on top of the nonconvex AC power flow. Ipopt returns a local
optimum and does not converge for every configuration. A status other than
`LOCALLY_SOLVED` or `OPTIMAL` returns `NaN` trajectories rather than an
unconverged point. No warm start from a PE schedule is provided.

The pack current and voltage are scaled per unit on the battery's own bases,
the nominal pack voltage and the maximum pack discharge current, so they are of
order one whatever the network's `s_base`. Results are SI in both engine modes
(`per_unit=true`, the default, and `per_unit=false`), and the two modes agree
on the single-snapshot test case. The multi-period tests run in per-unit; the
convergence of raw-SI multi-period solves has not been characterized.

Tabulated OCV uses PCHIP interpolation, which is continuously differentiable
but not twice so at interior knots, and is held flat outside the table, which
can make the derivative jump at an outer knot. Choose `soc_min` and `soc_max`
strictly inside the table when that jump matters to the solve.

## Relation to Aaslid et al. (2020)

The paper represents the cell voltage as a bivariate cubic spline
``v = f_v(\mathrm{soc}, i)`` fitted to discharge data at several C-rates. This
package uses the OCV-and-resistance decomposition instead, for four reasons.

- **Data.** A voltage surface needs data at several currents and matched SoC.
  An OCV curve and a resistance are published for far more cells, but they do
  not capture the surface's rate dependence, polarization or hysteresis.
- **Extrapolation in an optimizer.** A cubic spline can overshoot and
  extrapolate to nonphysical voltages (the paper's Fig. 2). In a simulation that
  is a local error; an optimizer can move the state to where the fit gives away
  energy. The monotone, clamped PCHIP interpolant avoids overshoot.
- **Converter.** The paper assumes a stable AC voltage and converter losses on
  the DC side only. In an unbalanced four-wire feeder neither holds; the
  [`AdvancedInverter`](@ref) has an internal AC node and current-dependent
  losses.
- **Nonconvexity.** With either voltage model, ``v\,i`` with ``v`` depending on
  SoC makes the problem nonconvex. The PE model's energy balance is linear, but
  its coupled AC scheduling problem is nonconvex too.

Temperature and degradation, which change OCV and especially ``R``, are not
modeled.

## API

[`IVQBattery`](@ref), [`solve_ivq_battery`](@ref), [`IVQBatteryResult`](@ref),
[`solve_multiperiod_ivq`](@ref), [`MultiperiodIVQResult`](@ref) and the chemistry
constructors are listed in the [battery storage API](battery_storage_api.md).
