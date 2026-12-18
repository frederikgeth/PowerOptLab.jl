# Current–voltage (IVQ) battery storage device.
#
# The IVQ counterpart to the energy/power `StorageDevice` (`components/devices.jl`),
# using a voltage–current–charge formulation motivated by Aaslid, Geth, Korpås,
# Belsnes & Fosso, "Non-linear charge-based battery storage optimization model
# with bi-variate cubic spline constraints", Journal of Energy Storage 32 (2020)
# 101979. Where the PE-model tracks energy with fixed one-way efficiencies,
# the IVQ device tracks charge and models the cell terminal voltage explicitly:
#
#     v(soc, i) = OCV(soc) − i · R(soc)            (i > 0 discharge, per cell)
#
# The optimization constrains voltage/current in the supplied Rint cell model.
# Real equipment limits need calibration; illustrative presets and the omitted
# thermal, polarization and aging mechanisms do not establish physical safety.
# The equal-current, fixed-SoC cell proxy eta = f_v(soc, i)/f_v(soc, -i) excludes
# converter losses and is not a cycle round-trip energy efficiency.
#
# The AC-side converter is NOT re-implemented here: an [`AdvancedInverter`](@ref)
# owns the point-of-connection coupling, output filter, converter losses and
# apparent-power/topology limits, exactly as for a standalone inverter. The
# battery attaches to that inverter's DC port. In this first version the two are
# coupled at the DC power level,
#
#     v_cell · i_cell · n_series · n_parallel  =  P_dc (inverter)      [W],
#
# which is exact for the (default) single-phase inverter, whose DC-link voltage
# `v_dc` only enters an optional modulation cap. Making `v_dc` a shared decision
# variable equal to the battery terminal voltage (so the switching-polytope of
# the three-phase topologies sees the true, SoC-dependent DC rail) is a planned
# follow-up; set the inverter's `v_dc` to the nominal pack voltage until then.
#
# Signs and units: cell current `i` is signed with i > 0 on discharge (matching
# the paper); `p_dc > 0` means the pack delivers power to the DC link. Device
# parameters are SI; the inverter handles per-unit conditioning through
# `opf_bases(ctx)`.

"""
    IVQBattery(; id, bus, chemistry, n_series, n_parallel, soc_init, inverter, kwargs...)

A current–voltage battery: `n_series × n_parallel` cells of a
[`BatteryChemistry`](@ref), coupled to the grid through an
[`AdvancedInverter`](@ref) at the DC port. The pack terminal voltage is
`n_series · v_cell` and the pack current `n_parallel · i_cell`.

# Required
- `id::String`, `bus::String` — identifier and point-of-connection bus (must
  match the `inverter`'s `bus`).
- `chemistry::BatteryChemistry` — the cell model.
- `n_series::Int`, `n_parallel::Int` — pack configuration.
- `soc_init::Float64` — state of charge (0–1) at the operating point / horizon start.
- `inverter::AdvancedInverter` — the AC↔DC converter (reused as-is).

# Optional (reserved for multi-period use; ignored in the single-snapshot solve)
- `cyclic::Bool=true` — require terminal SoC to return to `soc_init`.
- `soc_final::Union{Float64,Nothing}=nothing` — pin terminal SoC (overrides `cyclic`).

In [`solve_multiperiod_ivq`](@ref) each period has one constant cell current;
the charge balance `soc[t+1] = soc[t] − i[t]·Δt/q` is exact for it.
"""
Base.@kwdef struct IVQBattery <: AbstractDevice
    id::String
    bus::String
    chemistry::BatteryChemistry
    n_series::Int
    n_parallel::Int
    soc_init::Float64
    inverter::AdvancedInverter
    cyclic::Bool = true
    soc_final::Union{Float64,Nothing} = nothing
end

# Physical / domain validation, run at solve entry (the chemistry itself is
# validated at construction). Catches configurations that would otherwise produce
# NaNs, division by zero, or a nonphysical model.
function _validate_battery(b::IVQBattery)
    chem = b.chemistry
    isempty(b.id) && throw(ArgumentError("battery id must not be empty"))
    _validate_inverter(b.inverter)
    b.inverter.bus == b.bus || throw(ArgumentError(
        "battery '$(b.id)' bus '$(b.bus)' must match its inverter bus '$(b.inverter.bus)'"))
    b.n_series >= 1 || throw(ArgumentError("battery '$(b.id)': n_series must be ≥ 1"))
    b.n_parallel >= 1 || throw(ArgumentError("battery '$(b.id)': n_parallel must be ≥ 1"))
    isfinite(b.soc_init) && chem.soc_min <= b.soc_init <= chem.soc_max || throw(ArgumentError(
        "battery '$(b.id)': soc_init=$(b.soc_init) must be finite and within the " *
        "chemistry window [$(chem.soc_min), $(chem.soc_max)]"))
    if b.soc_final !== nothing
        isfinite(b.soc_final) && chem.soc_min <= b.soc_final <= chem.soc_max || throw(ArgumentError(
            "battery '$(b.id)': soc_final=$(b.soc_final) must be finite and within the " *
            "chemistry window [$(chem.soc_min), $(chem.soc_max)]"))
    end
    return nothing
end

function validate_device(battery::IVQBattery, nets=(); periods::Integer=length(nets))
    periods == length(nets) || throw(ArgumentError(
        "period count $periods does not match $(length(nets)) network snapshots"))
    _validate_battery(battery)
    isempty(nets) || _validate_inverter(battery.inverter, nets)
    return nothing
end

# DC per-unit bases tied to the battery's OWN rating — pack nominal voltage and
# pack max discharge current — so the pack current/voltage variables are ≈ O(1)
# independent of the engine's system `s_base`. This is what keeps the coupled
# battery+inverter solve well conditioned (the battery's ~3.5 V cell scale and
# the network's ~kV/~kW scales otherwise span 5 orders of magnitude and make
# Ipopt return infeasible points). Works in both SI and per-unit engine modes:
# the DC↔AC coupling carries the s_base factor explicitly.
function _dc_bases(chem::BatteryChemistry, ns::Int, np::Int)
    vbase = ns * chem.ocv(0.5 * (chem.soc_min + chem.soc_max))   # pack nominal V
    ibase = np * chem.i_discharge_max                            # pack max discharge A
    return vbase, ibase
end

# Handle published by `_stamp_battery!` for reporting. `ipu`/`vpu` are per-unit
# on the battery's own DC bases (`vbase`, `ibase`); multiply back for SI.
struct _BatHandles
    ipu           # signed per-unit pack current variable (> 0 discharge)
    vpu           # per-unit pack terminal-voltage expression
    vbase::Float64
    ibase::Float64
    soc           # state of charge at the operating point (Float64, fixed here)
    n_series::Int
    n_parallel::Int
end

"""
    _stamp_battery!(ctx, battery, inv_handles) -> _BatHandles

Stamp the battery cell physics into `ctx` and couple its DC power to the
inverter's DC link (`inv_handles` from `_stamp_inverter!`). SoC is fixed at
`battery.soc_init` (single snapshot): the terminal voltage is affine in the cell
current and the pack DC power is quadratic in it, so no nonlinear-operator
registration is needed at this fidelity.
"""
function _stamp_battery!(ctx, battery::IVQBattery, inv_handles)
    m = _opf_model(ctx)
    sb = inv_handles.sb                       # VA base (1.0 in SI mode)
    chem = battery.chemistry
    ns = battery.n_series; np = battery.n_parallel
    soc = battery.soc_init

    chem.soc_min <= soc <= chem.soc_max || throw(ArgumentError(
        "IVQBattery '$(battery.id)': soc_init=$soc outside the chemistry's usable " *
        "window [$(chem.soc_min), $(chem.soc_max)]"))

    ocv = chem.ocv(soc)                        # V, evaluated at the fixed SoC
    r   = chem.r_internal(soc)                 # Ω

    # The battery is modelled in PACK quantities, per-unit on its own DC bases
    # (`_dc_bases`), so the current/voltage variables are ≈ O(1) and the coupled
    # solve is well conditioned. Cell relations: V_pack = n_series·v_cell,
    # I_pack = n_parallel·i_cell; per-unit: Ip = ipu·ibase, Vp = vpu·vbase.
    vbase, ibase = _dc_bases(chem, ns, np); pbase = vbase * ibase
    ipu = JuMP.@variable(m, base_name = "ipu_$(battery.id)", start = 0.0)   # > 0 discharge
    JuMP.@constraint(m, ipu >= -np * chem.i_charge_max / ibase)
    JuMP.@constraint(m, ipu <=  np * chem.i_discharge_max / ibase)

    # Pack terminal voltage (per-unit): vpu = [n_series·(OCV − i_cell·R)] / vbase.
    vpu = JuMP.@expression(m, (ns * ocv - ipu * ibase * (ns * r / np)) / vbase)
    JuMP.@constraint(m, vpu >= ns * chem.v_cell_min / vbase)
    JuMP.@constraint(m, vpu <= ns * chem.v_cell_max / vbase)

    # Pack DC power = vpu·ipu·pbase (SI) coupled to the inverter DC-link power.
    JuMP.@constraint(m, vpu * ipu * pbase == inv_handles.p_dc * sb)

    return _BatHandles(ipu, vpu, vbase, ibase, soc, ns, np)
end

# Stamp `battery` and its inverter into one snapshot. Without `period` the SoC is
# fixed at `soc_init` (one operating point, as in `solve_ivq_battery`). With
# `period=t` the SoC at the two boundaries of period t are decision variables
# shared with the neighboring periods, and `link_device!` adds the charge
# balance; this is the form `solve_multiperiod_opf` uses.
function stamp_device!(ctx, battery::IVQBattery;
                       period::Union{Nothing,Integer}=nothing, kwargs...)
    inverter = stamp_device!(ctx, battery.inverter)
    if period === nothing
        pack = _stamp_battery!(ctx, battery, inverter)
        return (inverter=inverter, pack=pack)
    end
    m = _opf_model(ctx)
    state = _ivq_model_state!(m, battery)
    soc_start = _ivq_soc_node!(m, battery, state, period)
    soc_end = _ivq_soc_node!(m, battery, state, period + 1)
    return _stamp_battery_mp!(ctx, battery, soc_start, soc_end, inverter, state)
end

# Per-period handles of a battery in a multi-period model. The current and
# voltages are per-unit on the battery's DC bases; `soc_*` are the shared SoC
# nodes. `vpu_mean` is the Simpson period-mean voltage, used for the DC power
# only when the chemistry has no closed-form antiderivative.
struct _IVQPeriodHandles
    inverter
    ipu
    vpu_start
    vpu_end
    vpu_mean
    vbase::Float64
    ibase::Float64
    soc_start
    soc_end
    state
end

# Model-level state shared by all periods of one battery: its chemistry
# functions and their antiderivatives as model expressions (operators are
# registered once), and its SoC node variables, created on first use so that
# consecutive periods share the boundary between them.
function _ivq_model_state!(m::JuMP.Model, battery::IVQBattery)
    store = get!(m.ext, :poweroptlab_ivq_batteries, Dict{String,Any}())
    get!(store, battery.id) do
        chem = battery.chemistry; id = battery.id
        op(f, name) = JuMP.add_nonlinear_operator(m, 1, f; name=Symbol(name, "_", id))
        ocv, ocv_integral = if chem.ocv_affine !== nothing
            a, b = chem.ocv_affine
            (s -> JuMP.@expression(m, a + b * s), s -> JuMP.@expression(m, a * s + b * s^2 / 2))
        else
            F = _antiderivative(chem.ocv)
            (op(chem.ocv, :ocv), F === nothing ? nothing : op(F, :ocv_integral))
        end
        r, r_integral = if chem.r_constant !== nothing
            R = chem.r_constant
            (_ -> R, s -> R * s)
        else
            F = _antiderivative(chem.r_internal)
            (op(chem.r_internal, :rint), F === nothing ? nothing : op(F, :rint_integral))
        end
        (ocv=ocv, ocv_integral=ocv_integral, r=r, r_integral=r_integral,
         nodes=Dict{Int,JuMP.VariableRef}())
    end
end

function _ivq_soc_node!(m, battery::IVQBattery, state, k::Integer)
    get!(state.nodes, k) do
        chem = battery.chemistry
        JuMP.@variable(m, base_name="soc_$(battery.id)[$k]",
            lower_bound=chem.soc_min, upper_bound=chem.soc_max,
            start=battery.soc_init)
    end
end

function extract_device(battery::IVQBattery, handles::NamedTuple,
                        status::SolveStatus)
    ih = handles.inverter
    bh = handles.pack
    solved = status.publishable
    i_pack = solved ? JuMP.value(bh.ipu) * bh.ibase : NaN
    v_pack = solved ? JuMP.value(bh.vpu) * bh.vbase : NaN
    return (
        p_poc=solved ? JuMP.value(ih.p_poc) * ih.sb : NaN,
        q_poc=solved ? JuMP.value(ih.q_poc) * ih.sb : NaN,
        p_conv=solved ? JuMP.value(ih.p_conv) * ih.sb : NaN,
        p_dc=solved ? v_pack * i_pack : NaN,
        p_loss=solved ? JuMP.value(ih.p_loss) * ih.sb : NaN,
        soc=solved ? bh.soc : NaN,
        v_cell=v_pack / bh.n_series,
        i_cell=i_pack / bh.n_parallel,
        v_pack=v_pack,
        i_pack=i_pack,
    )
end

"""
    IVQBatteryResult

Result of [`solve_ivq_battery`](@ref). SI units throughout.

# Fields
- `termination_status::String`
- `p_poc`, `q_poc` — active/reactive power at the grid POC (from the inverter).
- `p_conv` — converter-side active power at the internal node (W).
- `p_dc` — DC-link power (W; = pack discharge power, `p_dc = p_conv + p_loss`).
- `p_loss` — converter loss (W).
- `soc` — state of charge at the operating point (0–1).
- `v_cell`, `i_cell` — cell terminal voltage (V) and signed current (A; > 0 discharge).
- `v_pack`, `i_pack` — pack terminal voltage (V) and current (A).
- `bus::Dict{String,Any}` — the BMOPFTools `result["bus"]`.
- `solve::SolveStatus` — normalized status and publication decision.
"""
struct IVQBatteryResult <: AbstractSolveResult
    termination_status::String
    p_poc::Float64
    q_poc::Float64
    p_conv::Float64
    p_dc::Float64
    p_loss::Float64
    soc::Float64
    v_cell::Float64
    i_cell::Float64
    v_pack::Float64
    i_pack::Float64
    bus::Dict{String,Any}
    solve::SolveStatus
end

solve_status(result::IVQBatteryResult) = result.solve

solve_diagnostics(result::IVQBatteryResult) =
    (p_loss=result.p_loss, soc=result.soc, v_cell=result.v_cell,
     i_cell=result.i_cell)

"""
    solve_ivq_battery(net, battery; objective=:max_export, kwargs...) -> IVQBatteryResult

Stamp `battery` (and its [`AdvancedInverter`](@ref)) into `net` and solve at a
single operating point (SoC fixed at `battery.soc_init`), demonstrating the
coupled cell + converter feasible region. The network supplies the surrounding
grid (a voltage source, lines); the battery exchanges power at its POC bus
through the inverter.

# Objective
- `:max_export` — maximise active power delivered to the grid (battery discharges
  until a cell voltage/current limit or the converter rating binds).
- `:max_charge` — maximise power drawn from the grid into the battery.
- `:min_loss` — minimise converter loss subject to a `p_set` (W) POC delivery.

# Keywords
- `p_set=nothing` — required active-power target (W) for `:min_loss`.
- `q_set=nothing` — optional reactive-power constraint at the POC (var).
- `per_unit=true`, `s_base=1e6`, `optimizer=Ipopt.Optimizer`, `verbose=false`,
  `solver_options=()`. Results are returned in SI regardless of `per_unit`.
  Per-unit conditions the voltage–current bilinear coupling and is markedly more
  robust for this nonconvex solve; pass `per_unit=false` only to reproduce a raw
  SI solve.
"""
function solve_ivq_battery(net::Dict{String,Any}, battery::IVQBattery;
                           objective::Symbol=:max_export,
                           p_set::Union{Float64,Nothing}=nothing,
                           q_set::Union{Float64,Nothing}=nothing,
                           per_unit::Bool=true,
                           s_base::Float64=1e6,
                           optimizer=Ipopt.Optimizer,
                           verbose::Bool=false,
                           solver_options=())
    objective in (:max_export, :max_charge, :min_loss) ||
        throw(ArgumentError("objective must be :max_export, :max_charge or :min_loss, got :$objective"))
    objective == :min_loss && p_set === nothing &&
        throw(ArgumentError(":min_loss requires a p_set (W) active-power target"))
    validate_device(battery, (net,); periods=1)
    p_set === nothing || isfinite(p_set) || throw(ArgumentError("p_set must be finite"))
    q_set === nothing || isfinite(q_set) || throw(ArgumentError("q_set must be finite"))
    isfinite(s_base) && s_base > 0 || throw(ArgumentError("s_base must be finite and > 0"))

    inv_h = Ref{Any}(); bat_h = Ref{Any}()
    hook! = ctx -> begin
        handles = stamp_device!(ctx, battery)
        ih = handles.inverter
        bh = handles.pack
        inv_h[] = ih; bat_h[] = bh
        q_set === nothing || JuMP.@constraint(_opf_model(ctx), ih.q_poc == q_set / ih.sb)
        if objective == :max_export
            JuMP.@objective(_opf_model(ctx), Max, ih.p_poc)
        elseif objective == :max_charge
            JuMP.@objective(_opf_model(ctx), Min, ih.p_poc)
        else
            JuMP.@constraint(_opf_model(ctx), ih.p_poc == p_set / ih.sb)
            JuMP.@objective(_opf_model(ctx), Min, ih.p_loss)
        end
    end

    ctx = build_opf_model(net; per_unit=per_unit, s_base=s_base,
                          add_objective=false, model_hook! = hook!,
                          optimizer=optimizer, verbose=verbose)
    _set_solver_options!(_opf_model(ctx), solver_options)
    BMOPFTools.optimize_opf!(ctx)

    outcome = _solve_outcome(_opf_model(ctx))
    status = string(outcome.termination_status)
    ih = inv_h[]; bh = bat_h[]
    device_result = extract_device(battery, (inverter=ih, pack=bh),
                                   SolveStatus(outcome))

    result = _extract_result(ctx, outcome)
    return IVQBatteryResult(status,
                            device_result.p_poc, device_result.q_poc,
                            device_result.p_conv, device_result.p_dc,
                            device_result.p_loss, device_result.soc,
                            device_result.v_cell, device_result.i_cell,
                            device_result.v_pack, device_result.i_pack,
                            result["bus"], SolveStatus(outcome))
end

# ── Multi-period ─────────────────────────────────────────────────────────────
#
# Several snapshots co-optimized in one model, with each battery's state of
# charge linking the periods: the IVQ analogue of `solve_multiperiod_opf`. The
# SoC is a decision variable, so OCV(soc) is a function of a variable. For an
# affine OCV (`linear`/`thevenin`) it is a plain expression; for a `tabulated`
# chemistry the PCHIP OCV(soc), and any R(soc), is registered once as a JuMP
# nonlinear operator and reused across snapshots.
#
# Time discretization. Each period has one cell current i, held constant over
# the period, so the SoC moves linearly from soc[t] to soc[t+1]:
#
#   * charge:  soc[t+1] = soc[t] − i·Δt / q        (exact for constant i)
#   * energy:  ∫ v·i dt = q·[(U(s₀) − U(s₁)) − i·(W(s₀) − W(s₁))]
#              with U, W the antiderivatives of OCV and R in SoC
#   * voltage: v(s) = OCV(s) − i·R(s) must lie in [v_min, v_max] for every s on the path
#
# The energy form follows from i·Δt = q·(s₀ − s₁) and is exact for every
# chemistry built by the constructors here (affine, constant, or PCHIP, whose
# antiderivative is a piecewise quartic). A `BatteryChemistry` built from an
# arbitrary function falls back to Simpson's rule for the path means.
# Evaluating OCV only at soc[t] instead credits a discharge at the higher start
# voltage and charges at the lower one: a cycle then gains about OCV′·Q·Δsoc² of
# energy that the optimizer can use. With monotone OCV and constant R the
# terminal voltage is monotone along the path, so its bounds at the two period
# boundaries bound the whole period.
"""
    MultiperiodIVQResult

Result of [`solve_multiperiod_ivq`](@ref). SI units throughout.

# Fields
- `termination_status::String`, `objective::Float64`.
- `snapshots::Vector{Dict{String,Any}}` — the per-period BMOPFTools result dict.
- `dispatch::Dict{String,NamedTuple}` — per battery id, each of length `T`:
  `i_cell`, `i_pack` (A, > 0 discharge); `v_cell`, `v_pack`, the period-mean
  terminal voltage (V), so that `p_dc = v_pack·i_pack` is the period-mean DC
  power (W); `v_cell_start`, `v_cell_end`, the cell terminal voltage (V) at the
  two period boundaries, where the voltage limits are enforced; `p_poc`, `q_poc`
  (W, var); `p_conv`, `p_loss`, the inverter's converter-side power and loss
  (W). `soc` has length `T+1` (0–1, `soc[1]` the initial state).
  `diagnostics` holds physical residuals recomputed from the chemistry
  functions: `charge_balance_ah`, `terminal_soc_error`, `soc_bound_violation`,
  `current_limit_violation_a`, `voltage_limit_violation_v` (the Rint voltage
  sampled at 201 points along each period's SoC path), and
  `dc_energy_error_wh` (the DC energy delivered to the inverter minus
  the integral of pack voltage times current over the period, evaluated from
  the chemistry functions by a 200-interval Simpson rule).
- `solve::SolveStatus` — normalized status and publication decision.

The coupled cell + inverter model is nonconvex, so `solve_multiperiod_ivq` finds
a local optimum and may not converge for every configuration; a non-`LOCALLY_SOLVED`
/`OPTIMAL` status returns `NaN` trajectories rather than an unconverged point.
"""
struct MultiperiodIVQResult <: AbstractSolveResult
    termination_status::String
    objective::Float64
    snapshots::Vector{Dict{String,Any}}
    dispatch::Dict{String,NamedTuple}
    solve::SolveStatus
end

solve_status(result::MultiperiodIVQResult) = result.solve

solve_diagnostics(result::MultiperiodIVQResult) =
    (objective=result.objective, periods=length(result.snapshots),
     devices=length(result.dispatch),
     device_diagnostics=Dict(id => d.diagnostics for (id, d) in result.dispatch))

# Stamp one battery into snapshot `ctx` for the period from SoC `soc_start` to
# `soc_end`: the cell current and its limits, and the terminal-voltage limits at
# both period boundaries. The DC coupling to the inverter needs the period
# length and is added by `link_device!`.
function _stamp_battery_mp!(ctx, battery::IVQBattery, soc_start, soc_end, ih, state)
    m = _opf_model(ctx)
    chem = battery.chemistry
    ns = battery.n_series; np = battery.n_parallel
    vbase, ibase = _dc_bases(chem, ns, np)

    ipu = JuMP.@variable(m, base_name = "ipu_$(battery.id)", start = 0.0)   # > 0 discharge
    JuMP.@constraint(m, ipu >= -np * chem.i_charge_max / ibase)
    JuMP.@constraint(m, ipu <=  np * chem.i_discharge_max / ibase)
    i_cell = JuMP.@expression(m, ipu * ibase / np)                         # A

    # With monotone OCV and constant R the terminal voltage is monotone along
    # the period's SoC path, so its bounds at the boundaries bound the period.
    vpu_bounds = map((soc_start, soc_end)) do s
        v = JuMP.@expression(m, ns * (state.ocv(s) - i_cell * state.r(s)) / vbase)
        JuMP.@constraint(m, v >= ns * chem.v_cell_min / vbase)
        JuMP.@constraint(m, v <= ns * chem.v_cell_max / vbase)
        v
    end

    vpu_mean = if state.ocv_integral === nothing || state.r_integral === nothing
        mid = JuMP.@expression(m, 0.5 * (soc_start + soc_end))
        mean(f) = (f(soc_start) + 4 * f(mid) + f(soc_end)) / 6
        JuMP.@expression(m, ns * (mean(state.ocv) - i_cell * mean(state.r)) / vbase)
    else
        nothing
    end
    return _IVQPeriodHandles(ih, ipu, vpu_bounds[1], vpu_bounds[2], vpu_mean,
                             vbase, ibase, soc_start, soc_end, state)
end

function link_device!(model, battery::IVQBattery, handles::AbstractVector, sb,
                      grid::TimeGrid)
    T = length(grid)
    chem = battery.chemistry
    ns = battery.n_series; np = battery.n_parallel
    soc = [handles[1].soc_start; [h.soc_end for h in handles]]
    capacity_ah = chem.q_cell * np
    JuMP.@constraint(model, soc[1] == battery.soc_init)
    for t in 1:T
        h = handles[t]
        JuMP.@constraint(model,
            soc[t+1] == soc[t] - grid[t] * h.ipu * h.ibase / capacity_ah)
        # DC coupling. With the charge balance, i·Δt = q·(s₀ − s₁) per cell, so
        # the period's DC energy is ns·np·q·[(U(s₀) − U(s₁)) − i·(W(s₀) − W(s₁))],
        # with U and W the antiderivatives of OCV and R: exact for any period.
        pbase = h.vbase * h.ibase
        inverter_pu = JuMP.@expression(model, h.inverter.p_dc * h.inverter.sb / pbase)
        if h.vpu_mean === nothing
            U = h.state.ocv_integral; W = h.state.r_integral
            i_cell = JuMP.@expression(model, h.ipu * h.ibase / np)
            JuMP.@constraint(model,
                ns * np * chem.q_cell * ((U(soc[t]) - U(soc[t+1])) -
                    i_cell * (W(soc[t]) - W(soc[t+1]))) / (grid[t] * pbase) == inverter_pu)
        else
            JuMP.@constraint(model, h.vpu_mean * h.ipu == inverter_pu)
        end
    end
    if battery.soc_final !== nothing
        JuMP.@constraint(model, soc[T+1] == battery.soc_final)
    elseif battery.cyclic
        JuMP.@constraint(model, soc[T+1] == soc[1])
    end
    return (soc=soc, durations_h=copy(grid.durations_h))
end

# Mean of f over the straight SoC path from a to b, by composite Simpson's rule
# on `n` (even) subintervals. Independent of the model's three-point rule.
function _ivq_path_mean(f, a, b; n::Int=200)
    abs(b - a) <= eps(Float64) && return float(f(a))
    h = (b - a) / n
    acc = f(a) + f(b)
    for k in 1:n-1
        acc += (isodd(k) ? 4 : 2) * f(a + k * h)
    end
    return acc * h / 3 / (b - a)
end

function extract_device(battery::IVQBattery, handles::AbstractVector, state, sb,
                        status::SolveStatus)
    chem = battery.chemistry
    ns = battery.n_series; np = battery.n_parallel
    T = length(handles)
    dt = state.durations_h
    solved = status.publishable
    val(x) = solved ? JuMP.value(x) : NaN
    soc = [val(x) for x in state.soc]
    i_pack = [val(h.ipu) * h.ibase for h in handles]
    i_cell = i_pack ./ np
    ih(t) = handles[t].inverter
    p_dc = [val(ih(t).p_dc) * ih(t).sb for t in 1:T]
    # Period-mean pack voltage, so that p_dc = v_pack·i_pack. An idle period has
    # no current; report its open-circuit voltage.
    v_pack = [abs(i_pack[t]) > 1e-9 * handles[t].ibase ? p_dc[t] / i_pack[t] :
              ns * chem.ocv(soc[t]) for t in 1:T]

    # Physical residuals recomputed from the chemistry functions and the
    # reported SoC and current, not from the model's own expressions.
    capacity_ah = chem.q_cell * np
    v_path(t, s) = chem.ocv(s) - i_cell[t] * chem.r_internal(s)
    path(t) = range(soc[t], soc[t+1]; length=201)
    voltage_violation = [solved ? maximum(max(chem.v_cell_min - v_path(t, s),
                                              v_path(t, s) - chem.v_cell_max, 0.0)
                                          for s in path(t)) : NaN for t in 1:T]
    dc_energy_ref = [solved ? ns * np * i_cell[t] * dt[t] *
        (_ivq_path_mean(chem.ocv, soc[t], soc[t+1]) -
         i_cell[t] * _ivq_path_mean(chem.r_internal, soc[t], soc[t+1])) : NaN
        for t in 1:T]
    target = battery.soc_final !== nothing ? battery.soc_final :
        battery.cyclic ? battery.soc_init : nothing
    diagnostics = (
        charge_balance_ah = diff(soc) .* capacity_ah .+ dt .* i_pack,
        terminal_soc_error = target === nothing ? nothing : soc[end] - target,
        soc_bound_violation = max.(chem.soc_min .- soc, soc .- chem.soc_max, 0.0),
        current_limit_violation_a = max.(i_cell .- chem.i_discharge_max,
                                         .-i_cell .- chem.i_charge_max, 0.0),
        voltage_limit_violation_v = voltage_violation,
        dc_energy_error_wh = p_dc .* dt .- dc_energy_ref,
    )
    return (
        i_cell = i_cell,
        v_cell = v_pack ./ ns,
        v_cell_start = [val(h.vpu_start) * h.vbase / ns for h in handles],
        v_cell_end = [val(h.vpu_end) * h.vbase / ns for h in handles],
        i_pack = i_pack,
        v_pack = v_pack,
        p_poc = [val(ih(t).p_poc) * ih(t).sb for t in 1:T],
        q_poc = [val(ih(t).q_poc) * ih(t).sb for t in 1:T],
        p_conv = [val(ih(t).p_conv) * ih(t).sb for t in 1:T],
        p_loss = [val(ih(t).p_loss) * ih(t).sb for t in 1:T],
        p_dc = p_dc,
        soc = soc,
        diagnostics = diagnostics,
    )
end

_snapshot_device_injection(::IVQBattery, h::_IVQPeriodHandles, status::SolveStatus) =
    (p=status.publishable ? JuMP.value(h.inverter.p_poc) * h.inverter.sb : NaN,
     q=status.publishable ? JuMP.value(h.inverter.q_poc) * h.inverter.sb : NaN)

"""
    solve_multiperiod_ivq(nets, batteries; kwargs...) -> MultiperiodIVQResult

Co-optimize a chronological sequence of network snapshots `nets` with a set of
[`IVQBattery`](@ref) devices whose state of charge couples the periods. Each
battery arbitrages across time subject to its cell voltage/current limits, SoC
window, and terminal/cyclic condition, exchanging power through its
[`AdvancedInverter`](@ref). The snapshots share one model and one objective (the
total generation cost across the horizon); period economics come from the
snapshots (e.g. a time-varying slack import price via each net's `voltage_source`
`cost`).

# Arguments
- `nets::Vector` — `T` network dicts (`parse_bmopf` output), one per period.
- `batteries::Vector{IVQBattery}` — each battery's `bus`/inverter must exist in
  every snapshot. `soc_init` sets the horizon start; `cyclic`/`soc_final` the
  terminal condition.

Each period has one constant cell current. The charge balance is exact for that
current. The DC energy of a period is the integral of terminal voltage times
current along its SoC path, written with the antiderivatives of OCV and R; it is
exact for the chemistries built by [`thevenin_chemistry`](@ref),
[`linear_chemistry`](@ref) and [`tabulated_chemistry`](@ref). The cell voltage
limits are enforced at both period boundaries.

# Keywords
- `dt_h=1.0` — uniform period duration in hours (compatibility shorthand).
- `time_grid=nothing` — a [`TimeGrid`](@ref) for nonuniform durations; when
  supplied it takes precedence over `dt_h`.
- `per_unit=true`, `s_base=1e6`, `optimizer=Ipopt.Optimizer`, `verbose=false`,
  `solver_options=()`, `configure! = identity`. Results are SI regardless of
  `per_unit`. The test suite solves its IVQ cases in per-unit;
  `per_unit=false` gives a raw SI solve.

This is [`solve_multiperiod_opf`](@ref) restricted to `IVQBattery` devices, with
the result wrapped as a `MultiperiodIVQResult`. To schedule IVQ batteries
together with [`StorageDevice`](@ref) or EV devices, pass them all to
`solve_multiperiod_opf`.
"""
function solve_multiperiod_ivq(nets::AbstractVector, batteries::AbstractVector;
                               dt_h::Real=1.0,
                               time_grid::Union{Nothing,TimeGrid}=nothing,
                               per_unit::Bool=true,
                               s_base::Float64=1e6,
                               optimizer=Ipopt.Optimizer,
                               verbose::Bool=false,
                               solver_options=(),
                               configure!::Function=identity)
    all(b -> b isa IVQBattery, batteries) || throw(ArgumentError(
        "batteries must contain only IVQBattery values"))
    result = solve_multiperiod_opf(nets, batteries; dt_h, time_grid, per_unit,
                                   s_base, optimizer, verbose, solver_options,
                                   configure!)
    return MultiperiodIVQResult(result.termination_status, result.objective,
                                result.snapshots, result.dispatch, result.solve)
end
