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

function stamp_device!(ctx, battery::IVQBattery; kwargs...)
    inverter = stamp_device!(ctx, battery.inverter)
    pack = _stamp_battery!(ctx, battery, inverter)
    return (inverter=inverter, pack=pack)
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
#   * energy:  ∫ v·i dt = i·Δt·(⟨OCV⟩ − i·⟨R⟩),     ⟨f⟩ = mean of f over the SoC path
#   * voltage: v(s) = OCV(s) − i·R(s) must lie in [v_min, v_max] for every s on the path
#
# ⟨f⟩ uses Simpson's rule on [soc[t], soc[t+1]]. It is exact for a cubic in
# SoC, so it is exact for affine OCV and for PCHIP OCV while the period stays
# inside one knot interval. Evaluating OCV only at soc[t] instead credits a
# discharge at the higher start voltage and charges at the lower one: a cycle
# then gains about OCV′·Q·Δsoc² of energy that the optimizer can use. With
# monotone OCV and constant R the terminal voltage is monotone along the path,
# so its bounds at the two period boundaries bound the whole period.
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
  (W, var). `soc` has length `T+1` (0–1, `soc[1]` the initial state).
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
     devices=length(result.dispatch))

# Stamp one battery into snapshot `ctx` for the period from SoC `soc_start` to
# `soc_end`, coupling its DC power to the inverter `ih`. Pack quantities are
# per-unit on the battery's own DC bases (see `_stamp_battery!`). `ocv_op` and
# `r_op` are the registered operators, or `nothing` when OCV is affine or R is
# constant. Returns the per-unit pack current, the period-mean pack voltage
# (`p_dc = v_mean·i`) and the pack voltages at the two period boundaries.
function _stamp_battery_mp!(ctx, battery::IVQBattery, soc_start, soc_end, ih,
                            ocv_op, r_op)
    m = _opf_model(ctx)
    chem = battery.chemistry
    ns = battery.n_series; np = battery.n_parallel
    vbase, ibase = _dc_bases(chem, ns, np); pbase = vbase * ibase

    ipu = JuMP.@variable(m, base_name = "ipu_$(battery.id)", start = 0.0)   # > 0 discharge
    JuMP.@constraint(m, ipu >= -np * chem.i_charge_max / ibase)
    JuMP.@constraint(m, ipu <=  np * chem.i_discharge_max / ibase)
    i_cell = JuMP.@expression(m, ipu * ibase / np)                         # A

    ocv(s) = chem.ocv_affine === nothing ? ocv_op(s) :
        JuMP.@expression(m, chem.ocv_affine[1] + chem.ocv_affine[2] * s)
    res(s) = chem.r_constant === nothing ? r_op(s) : chem.r_constant
    soc_mid = JuMP.@expression(m, 0.5 * (soc_start + soc_end))

    # Path means by Simpson's rule; the midpoint value alone is exact when the
    # function is affine in SoC, and avoids two extra operator evaluations.
    ocv_mean = chem.ocv_affine !== nothing ? ocv(soc_mid) :
        (ocv(soc_start) + 4 * ocv(soc_mid) + ocv(soc_end)) / 6
    r_mean = chem.r_constant !== nothing ? chem.r_constant :
        (res(soc_start) + 4 * res(soc_mid) + res(soc_end)) / 6

    # Terminal-voltage bounds at both period boundaries (per-unit pack voltage).
    vpu_bounds = map((soc_start, soc_end)) do s
        v = JuMP.@expression(m, ns * (ocv(s) - i_cell * res(s)) / vbase)
        JuMP.@constraint(m, v >= ns * chem.v_cell_min / vbase)
        JuMP.@constraint(m, v <= ns * chem.v_cell_max / vbase)
        v
    end

    # Period-mean pack voltage; p_dc = v_mean·i is the exact period-mean DC power.
    vpu = JuMP.@expression(m, ns * (ocv_mean - i_cell * r_mean) / vbase)
    JuMP.@constraint(m, vpu * ipu * pbase == ih.p_dc * ih.sb)
    return ipu, vpu, vpu_bounds[1], vpu_bounds[2], vbase, ibase
end

function link_device!(model, battery::IVQBattery, handles::NamedTuple, sb,
                      grid::TimeGrid)
    soc = handles.soc
    current = handles.current
    ibase = handles.ibase
    capacity_ah = battery.chemistry.q_cell * battery.n_parallel
    for t in 1:length(grid)
        JuMP.@constraint(model,
            soc[t+1] == soc[t] - grid[t] * current[t] * ibase / capacity_ah)
    end
    if battery.soc_final !== nothing
        JuMP.@constraint(model, soc[length(grid)+1] == battery.soc_final)
    elseif battery.cyclic
        JuMP.@constraint(model, soc[length(grid)+1] == soc[1])
    end
    return soc
end

"""
    solve_multiperiod_ivq(nets, batteries; kwargs...) -> MultiperiodIVQResult

Co-optimise a chronological sequence of network snapshots `nets` with a set of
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
current. The DC power uses the mean terminal voltage over the period's SoC path
(Simpson's rule, exact for affine OCV and for PCHIP OCV within one knot
interval), and the cell voltage limits are enforced at both period boundaries.

# Keywords
- `dt_h=1.0` — uniform period duration in hours (compatibility shorthand).
- `time_grid=nothing` — a [`TimeGrid`](@ref) for nonuniform durations; when
  supplied it takes precedence over `dt_h`.
- `per_unit=true`, `s_base=1e6`, `optimizer=Ipopt.Optimizer`, `verbose=false`,
  `solver_options=()`. Results are SI regardless of `per_unit`. Per-unit
  conditions the coupled nonconvex solve and converges far more reliably across
  platforms/Ipopt builds; `per_unit=false` reproduces a raw SI solve.
"""
function solve_multiperiod_ivq(nets::AbstractVector, batteries::AbstractVector;
                               dt_h::Real=1.0,
                               time_grid::Union{Nothing,TimeGrid}=nothing,
                               per_unit::Bool=true,
                               s_base::Float64=1e6,
                               optimizer=Ipopt.Optimizer,
                               verbose::Bool=false,
                               solver_options=())
    T = length(nets)
    T >= 1 || throw(ArgumentError("need at least one snapshot"))
    grid = _resolve_time_grid(T, dt_h, time_grid)
    all(b -> b isa IVQBattery, batteries) || throw(ArgumentError(
        "batteries must contain only IVQBattery values"))
    ids = [b.id for b in batteries]
    allunique(ids) || throw(ArgumentError("battery ids must be unique: $ids"))
    foreach(b -> validate_device(b, nets; periods=T), batteries)
    isfinite(s_base) && s_base > 0 || throw(ArgumentError("s_base must be finite and > 0"))

    model = JuMP.Model(optimizer)
    verbose || JuMP.set_silent(model)
    _set_solver_options!(model, solver_options)

    # Per battery: register smooth OCV/R operators once (tabulated only), and the
    # SoC trajectory bounded to the chemistry's usable window.
    ocv_ops = Dict{String,Any}(); r_ops = Dict{String,Any}()
    socs = Dict{String,Any}()
    for b in batteries
        chem = b.chemistry
        if chem.ocv_affine === nothing
            ocv_ops[b.id] = JuMP.add_nonlinear_operator(model, 1, chem.ocv;
                                name = Symbol("ocv_$(b.id)"))
        end
        if chem.r_constant === nothing
            r_ops[b.id] = JuMP.add_nonlinear_operator(model, 1, chem.r_internal;
                              name = Symbol("rint_$(b.id)"))
        end
        soc = JuMP.@variable(model, [1:T+1], base_name = "soc_$(b.id)",
                             lower_bound = chem.soc_min, upper_bound = chem.soc_max,
                             start = b.soc_init)
        JuMP.@constraint(model, soc[1] == b.soc_init)
        socs[b.id] = soc
    end

    ipack = Dict(id => Vector{Any}(undef, T) for id in ids)   # per-unit pack current
    vpack = Dict(id => Vector{Any}(undef, T) for id in ids)   # per-unit period-mean voltage
    vstart = Dict(id => Vector{Any}(undef, T) for id in ids)  # per-unit voltage at soc[t]
    vend  = Dict(id => Vector{Any}(undef, T) for id in ids)   # per-unit voltage at soc[t+1]
    ppoc  = Dict(id => Vector{Any}(undef, T) for id in ids)
    qpoc  = Dict(id => Vector{Any}(undef, T) for id in ids)

    dcbases = Dict(b.id => _dc_bases(b.chemistry, b.n_series, b.n_parallel) for b in batteries)

    stamp_all(t) = ctx -> begin
        for b in batteries
            ih = stamp_device!(ctx, b.inverter)
            ipu, vpu, v0, v1, _, _ = _stamp_battery_mp!(ctx, b, socs[b.id][t],
                socs[b.id][t+1], ih, get(ocv_ops, b.id, nothing),
                get(r_ops, b.id, nothing))
            ipack[b.id][t] = ipu; vpack[b.id][t] = vpu
            vstart[b.id][t] = v0; vend[b.id][t] = v1
            ppoc[b.id][t] = ih.p_poc; qpoc[b.id][t] = ih.q_poc
        end
    end

    # `build_multi_context` passes `t_index=t`, so a time-series net yields its
    # period-t snapshot.
    multi = build_multi_context(nets; model, hook_factory=stamp_all, per_unit,
                                s_base, optimizer, verbose, solver_options)
    ctxs = multi.contexts
    bases = _opf_bases(ctxs[1])
    sb = bases === nothing ? 1.0 : bases.s_base

    # Charge balance soc[t+1] = soc[t] − i[t]·Δt/q_pack, then the terminal state.
    # With one constant current per period this is the exact charge balance, so a
    # cyclic horizon enforces Σ i[t]·Δt = 0. The per-unit pack current ipu maps
    # to amperes as ipu·ibase.
    for b in batteries
        _, ibase = dcbases[b.id]
        link_device!(model, b,
            (soc=socs[b.id], current=ipack[b.id], ibase=ibase), nothing, grid)
    end

    # Weight each snapshot's cost rate by the period length so the objective is a
    # horizon energy cost (generation_cost is a per-snapshot rate).
    JuMP.@objective(model, Min,
        sum(grid[t] * generation_cost(ctxs[t]) for t in 1:T))
    BMOPFTools.optimize_opf!(ctxs...)

    outcome = _solve_outcome(model)
    status = string(outcome.termination_status)
    solved = _publishable(outcome)
    obj = solved ? JuMP.objective_value(model) : NaN
    snapshots = [_extract_result(ctxs[t], outcome) for t in 1:T]

    dispatch = Dict{String,NamedTuple}()
    for b in batteries
        id = b.id; ns = b.n_series; np = b.n_parallel
        vbase, ibase = dcbases[id]
        val(x) = solved ? JuMP.value(x) : NaN
        ipk = [val(ipack[id][t]) * ibase for t in 1:T]   # per-unit → SI
        vpk = [val(vpack[id][t]) * vbase for t in 1:T]
        dispatch[id] = (
            i_cell = ipk ./ np,                           # cell = pack / n
            v_cell = vpk ./ ns,
            v_cell_start = [val(vstart[id][t]) * vbase / ns for t in 1:T],
            v_cell_end   = [val(vend[id][t]) * vbase / ns for t in 1:T],
            i_pack = ipk,
            v_pack = vpk,
            p_poc  = [val(ppoc[id][t]) * sb for t in 1:T],
            q_poc  = [val(qpoc[id][t]) * sb for t in 1:T],
            p_dc   = ipk .* vpk,
            soc    = [val(socs[id][k]) for k in 1:T+1],
        )
    end

    return MultiperiodIVQResult(status, obj, snapshots, dispatch,
                                SolveStatus(outcome))
end
