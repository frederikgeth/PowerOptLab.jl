# Storage-class devices (battery, EV) and the low-level machinery that stamps
# their inverter port into one network snapshot via a BMOPFTools `model_hook!`.
#
# A device contributes, per snapshot:
#   - a current injection (cr, ci) on each phase terminal, added to the engine's
#     KCL accumulators so the device draws/supplies real physical current;
#   - nonnegative charge/discharge power split (pc, pd) with the AC injection
#     P = pd − pc (discharge positive), so an efficiency-aware state-of-charge
#     can be linked across snapshots (see `multiperiod.jl`);
#   - reactive-power box bounds on the aggregate device Q.
#
# All model quantities are per-unit when the engine builds per-unit (the default);
# device parameters are SI (watts, vars, watt-hours) and are scaled by the
# snapshot's `s_base` at stamp time. A device with `s_base = nothing` (SI solve)
# uses a scale of 1.

"""
    StorageDevice(; id, bus, kwargs...)

A grid-connected battery (or generic energy-storage) inverter with an
inter-temporal state of charge. Powers are SI watts, energies SI watt-hours.

# Required
- `id::String` — unique device id.
- `bus::String` — connection bus.
- `p_charge_max`, `p_discharge_max` — charge / discharge power limits (W ≥ 0).
- `energy_max` — usable energy capacity (Wh).
- `energy_init` — energy at the start of the horizon (Wh).

# Optional
- `phase_terminals=["1"]`, `neutral="n"` — the inverter's phase conductor(s) and
  the return terminal (`nothing` if referenced directly to ground). Each phase
  injects between its terminal and `neutral` (wye connection); phase-to-phase
  (delta) ports are not supported.
- `energy_min=0.0` — lower energy bound (Wh).
- `q_min=0.0`, `q_max=0.0` — reactive-power box (var); default is unity power
  factor. Without `s_max` or `i_max`, P and Q are limited independently, so the
  capability is a rectangle rather than a circle; supply `s_max` (or `i_max`)
  when you allow reactive power.
- `eff_charge=1.0`, `eff_discharge=1.0` — one-way efficiencies (0,1].
- `cyclic=true` — require the terminal state of charge to equal `energy_init`.
- `energy_final=nothing` — if set, pin the terminal energy to this value (Wh),
  overriding `cyclic`.
- `s_max=nothing`, `i_max=nothing`, `neutral_current_max=nothing` — optional
  aggregate VA, per-phase A and neutral A limits. Multi-phase devices require
  `i_max`; legacy single-phase devices may retain a power-only abstraction.
- `phase_policy=:equal_power` — equal P and Q on each phase; `:independent`
  explicitly permits phase redistribution within the conductor limits.
- `operation=:relaxed`, `complementarity_tolerance=1e-8` — normalized product
  bound on bidirectional operation. `:complementarity` requires an MPCC solver;
  `:independent` is an explicitly unphysical outer relaxation in general.

The model has no self-discharge, no degradation cost and no state-dependent
power derating: the power limits apply at every stored energy.
"""
Base.@kwdef struct StorageDevice <: AbstractDevice
    id::String
    bus::String
    phase_terminals::Vector{String} = ["1"]
    neutral::Union{String,Nothing} = "n"
    p_charge_max::Float64
    p_discharge_max::Float64
    # AC capability and numerical operating-mode policy.
    s_max::Union{Float64,Nothing} = nothing
    i_max::Union{Float64,Nothing} = nothing
    neutral_current_max::Union{Float64,Nothing} = nothing
    phase_policy::Symbol = :equal_power
    operation::Symbol = :relaxed
    complementarity_tolerance::Float64 = 1e-8
    q_min::Float64 = 0.0
    q_max::Float64 = 0.0
    energy_max::Float64
    energy_init::Float64
    energy_min::Float64 = 0.0
    eff_charge::Float64 = 1.0
    eff_discharge::Float64 = 1.0
    cyclic::Bool = true
    energy_final::Union{Float64,Nothing} = nothing
end

"""
    EVDevice(; id, bus, available, departure_energy, kwargs...)

An electric-vehicle charger: a storage device that is only controllable while
plugged in and must reach a target energy by departure. Set `p_discharge_max > 0`
for bidirectional (V2G) charging; the default `0.0` gives unidirectional (V1G).

# Required
- `id`, `bus` — as [`StorageDevice`](@ref).
- `p_charge_max` — charge power limit (W).
- `energy_max`, `energy_init` — battery capacity and plug-in energy (Wh).
- `available::Vector{Bool}` — per period, whether the vehicle is plugged in.
  While unavailable the charger is idle and the state of charge is held.
- `departure_energy` — energy (Wh) required by `departure_period`.

# Optional
- `p_discharge_max=0.0` — V2G discharge limit (W); `0.0` ⇒ charge-only.
- `departure_period=nothing` — period index by whose end `departure_energy` must
  be met; `nothing` ⇒ the end of the horizon.
- `phase_terminals`, `neutral`, `energy_min`, `q_min`, `q_max`,
  `eff_charge`, `eff_discharge`, `s_max`, `i_max`, `neutral_current_max`,
  `phase_policy`, `operation`, `complementarity_tolerance` — as [`StorageDevice`](@ref).
- `energy_final=nothing` — optional equality on the horizon-end stored energy.

For equipment capability intersections and assignment validation, use
[`ChargingSession`](@ref), [`EV`](@ref), and [`EVSE`](@ref). The legacy availability
mask remains independent of its energy deadline; it does not represent trips.
"""
Base.@kwdef struct EVDevice <: AbstractDevice
    id::String
    bus::String
    phase_terminals::Vector{String} = ["1"]
    neutral::Union{String,Nothing} = "n"
    p_charge_max::Float64
    p_discharge_max::Float64 = 0.0
    # AC capability and numerical operating-mode policy.
    s_max::Union{Float64,Nothing} = nothing
    i_max::Union{Float64,Nothing} = nothing
    neutral_current_max::Union{Float64,Nothing} = nothing
    phase_policy::Symbol = :equal_power
    operation::Symbol = :relaxed
    complementarity_tolerance::Float64 = 1e-8
    q_min::Float64 = 0.0
    q_max::Float64 = 0.0
    energy_max::Float64
    energy_init::Float64
    energy_min::Float64 = 0.0
    eff_charge::Float64 = 1.0
    eff_discharge::Float64 = 1.0
    available::Vector{Bool}
    departure_energy::Float64
    departure_period::Union{Int,Nothing} = nothing
    energy_final::Union{Float64,Nothing} = nothing
end

# Uniform view over the fields the port-stamping and SOC-linking code needs, so
# StorageDevice and EVDevice share one implementation.
_dev_id(d) = d.id
_dev_bus(d) = d.bus
_dev_phases(d) = d.phase_terminals
_dev_neutral(d) = d.neutral
_dev_pcmax(d) = d.p_charge_max
_dev_pdmax(d) = d.p_discharge_max
_dev_qmin(d) = d.q_min
_dev_qmax(d) = d.q_max
_dev_emax(d) = d.energy_max
_dev_emin(d) = d.energy_min
_dev_einit(d) = d.energy_init
_dev_effc(d) = d.eff_charge
_dev_effd(d) = d.eff_discharge

function _validate_connection(id, bus, phases, neutral, nets)
    isempty(id) && throw(ArgumentError("device id must not be empty"))
    isempty(bus) && throw(ArgumentError("device '$id' bus must not be empty"))
    isempty(phases) && throw(ArgumentError("device '$id' needs at least one phase terminal"))
    allunique(phases) || throw(ArgumentError("device '$id' phase terminals must be unique"))
    neutral in phases && throw(ArgumentError(
        "device '$id' neutral cannot also be a phase terminal"))
    for (t, net) in enumerate(nets)
        buses = get(net, "bus", Dict())
        haskey(buses, bus) || throw(ArgumentError(
            "snapshot $t: device '$id' bus '$bus' not found"))
        terminals = Set(String.(get(buses[bus], "terminal_names", String[])))
        for phase in phases
            phase in terminals || throw(ArgumentError(
                "snapshot $t: device '$id' phase terminal '$phase' not found at bus '$bus'"))
        end
        neutral === nothing || neutral in terminals || throw(ArgumentError(
            "snapshot $t: device '$id' neutral '$neutral' not found at bus '$bus'"))
    end
    return nothing
end

function _validate_storage_values(d)
    values = (("p_charge_max", d.p_charge_max),
              ("p_discharge_max", d.p_discharge_max),
              ("energy_min", d.energy_min),
              ("energy_max", d.energy_max),
              ("energy_init", d.energy_init),
              ("q_min", d.q_min), ("q_max", d.q_max),
              ("eff_charge", d.eff_charge), ("eff_discharge", d.eff_discharge))
    all(isfinite(value) for (_, value) in values) || throw(ArgumentError(
        "device '$(d.id)' power, energy, reactive-power, and efficiency values must be finite"))
    d.p_charge_max >= 0 || throw(ArgumentError(
        "device '$(d.id)' p_charge_max must be >= 0"))
    d.p_discharge_max >= 0 || throw(ArgumentError(
        "device '$(d.id)' p_discharge_max must be >= 0"))
    d.q_min <= d.q_max || throw(ArgumentError(
        "device '$(d.id)' requires q_min <= q_max"))
    0 <= d.energy_min <= d.energy_init <= d.energy_max || throw(ArgumentError(
        "device '$(d.id)' requires 0 <= energy_min <= energy_init <= energy_max"))
    0 < d.eff_charge <= 1 || throw(ArgumentError(
        "device '$(d.id)' eff_charge must lie in (0, 1]"))
    0 < d.eff_discharge <= 1 || throw(ArgumentError(
        "device '$(d.id)' eff_discharge must lie in (0, 1]"))
    for field in (:s_max, :i_max, :neutral_current_max)
        value = getfield(d, field)
        value === nothing || (isfinite(value) && value > 0) || throw(ArgumentError(
            "device '$(d.id)' $field must be finite and positive when supplied"))
    end
    d.phase_policy in (:equal_power, :independent) || throw(ArgumentError(
        "phase_policy must be :equal_power or :independent"))
    length(d.phase_terminals) == 1 || d.i_max !== nothing || throw(ArgumentError(
        "multi-phase device '$(d.id)' requires i_max (aggregate power does not bound conductor currents)"))
    d.neutral !== nothing || d.neutral_current_max === nothing || throw(ArgumentError(
        "neutral_current_max requires a neutral terminal"))
    d.operation in (:relaxed, :complementarity, :independent) || throw(ArgumentError(
        "operation must be :relaxed, :complementarity, or :independent"))
    isfinite(d.complementarity_tolerance) && d.complementarity_tolerance > 0 ||
        throw(ArgumentError("complementarity_tolerance must be finite and positive; use :complementarity for exact exclusion"))
    return nothing
end

function validate_device(d::StorageDevice, nets; periods::Integer=length(nets))
    periods == length(nets) || throw(ArgumentError(
        "period count $periods does not match $(length(nets)) network snapshots"))
    _validate_connection(d.id, d.bus, d.phase_terminals, d.neutral, nets)
    _validate_storage_values(d)
    if d.energy_final !== nothing
        isfinite(d.energy_final) && d.energy_min <= d.energy_final <= d.energy_max ||
            throw(ArgumentError(
                "device '$(d.id)' energy_final must be finite and within its energy bounds"))
    end
    return nothing
end

function validate_device(d::EVDevice, nets; periods::Integer=length(nets))
    periods == length(nets) || throw(ArgumentError(
        "period count $periods does not match $(length(nets)) network snapshots"))
    _validate_connection(d.id, d.bus, d.phase_terminals, d.neutral, nets)
    _validate_storage_values(d)
    length(d.available) == periods || throw(ArgumentError(
        "EV '$(d.id)' availability must contain exactly $periods entries"))
    isfinite(d.departure_energy) && d.energy_min <= d.departure_energy <= d.energy_max ||
        throw(ArgumentError(
            "EV '$(d.id)' departure_energy must be finite and within its energy bounds"))
    if d.energy_final !== nothing
        isfinite(d.energy_final) && d.energy_min <= d.energy_final <= d.energy_max ||
            throw(ArgumentError("EV '$(d.id)' energy_final must lie within energy bounds"))
    end
    dp = d.departure_period === nothing ? periods : d.departure_period
    1 <= dp <= periods || throw(ArgumentError(
        "EV '$(d.id)': departure_period=$(d.departure_period) out of range 1:$periods"))
    return nothing
end

_validate_device(d::Union{StorageDevice,EVDevice}, periods, nets) =
    validate_device(d, nets; periods)

# Per-period availability: batteries are always controllable; EVs follow their mask.
_dev_available(d::StorageDevice, t::Int) = true
_dev_available(d::EVDevice, t::Int) = t <= length(d.available) ? d.available[t] : false
_device_active(d::AbstractDevice, t::Int) = true
_device_active(d::EVDevice, t::Int) = _dev_available(d, t)

# Handle returned by `_stamp_port!`: the JuMP variables/expressions a snapshot
# exposes for state-of-charge linking and result extraction. Powers are in the
# model's units (per-unit unless the solve is SI).
struct PortHandle
    pc            # charge power variable (≥ 0)
    pd            # discharge power variable (≥ 0)
    p             # net AC injection expression = pd − pc (discharge positive)
    q             # net AC reactive injection expression
    currents      # vector of (real, imaginary) phase currents in model units
    phase_p
    phase_q
    sb::Float64
    ib::Float64
    active::Bool
end

# s_base for a context (VA), or 1.0 for an SI solve.
_sbase(ctx) = (_opf_bases(ctx) === nothing ? 1.0 : _opf_bases(ctx).s_base)

# Phase-to-neutral voltage difference (VariableRef or AffExpr) at (bus, phase).
function _dv(ctx, bus, ph, neutral)
    vr = _opf_voltage(ctx, bus, ph)
    vi = _opf_voltage(ctx, bus, ph; component=:imag)
    if neutral === nothing
        return vr, vi
    end
    m = _opf_model(ctx)
    vrn = _opf_voltage(ctx, bus, neutral)
    vin = _opf_voltage(ctx, bus, neutral; component=:imag)
    return JuMP.@expression(m, vr - vrn), JuMP.@expression(m, vi - vin)
end

"""
    _stamp_port!(ctx, dev; active=true) -> PortHandle

Stamp `dev`'s inverter port into snapshot `ctx`: declare per-phase current
injections and add them to KCL, declare the charge/discharge power split, and
bound the aggregate device P (through the split) and Q. Returns the [`PortHandle`]
used by the SOC linker and result extraction. `active=false` pins the port to
zero (an unplugged EV): no current, no power.
"""
function _stamp_port!(ctx, dev; active::Bool=true)
    m   = _opf_model(ctx)
    sb  = _sbase(ctx)
    bus = _dev_bus(dev)
    phases = _dev_phases(dev)
    neutral = _dev_neutral(dev)
    id  = _dev_id(dev)
    bases = _opf_bases(ctx)
    ib = bases === nothing ? 1.0 : bases.i_base[bus]
    currents = Tuple{JuMP.VariableRef,JuMP.VariableRef}[]
    phase_p = JuMP.QuadExpr[]
    phase_q = JuMP.QuadExpr[]

    # Per-phase current injections summed into the aggregate device power.
    P = zero(JuMP.QuadExpr)
    Q = zero(JuMP.QuadExpr)
    for (k, ph) in enumerate(phases)
        cr = JuMP.@variable(m, base_name = "cr_$(id)_$(ph)")
        ci = JuMP.@variable(m, base_name = "ci_$(id)_$(ph)")
        dvr, dvi = _dv(ctx, bus, ph, neutral)
        push!(currents, (cr, ci))
        push!(phase_p, JuMP.@expression(m, dvr*cr + dvi*ci))
        push!(phase_q, JuMP.@expression(m, dvi*cr - dvr*ci))
        P += phase_p[end]
        Q += phase_q[end]
        if !active
            JuMP.fix(cr, 0.0; force=true)
            JuMP.fix(ci, 0.0; force=true)
        elseif dev.i_max !== nothing
            JuMP.@constraint(m, (cr*ib/dev.i_max)^2 + (ci*ib/dev.i_max)^2 <= 1.0)
        end
        BMOPFTools.add_terminal_injection!(ctx, bus, ph, cr, ci)
        if neutral !== nothing
            BMOPFTools.add_terminal_injection!(ctx, bus, neutral, -cr, -ci)
        end
    end

    # Efficiencies do not guarantee exclusive modes. A normalized product
    # relaxation is explicit; exact exclusion uses native MOI complementarity.
    pc = JuMP.@variable(m, base_name = "pc_$(id)", lower_bound = 0.0)
    pd = JuMP.@variable(m, base_name = "pd_$(id)", lower_bound = 0.0)
    if active
        if _dev_pcmax(dev) == 0
            JuMP.fix(pc, 0.0; force=true)
        else
            JuMP.@constraint(m, pc <= _dev_pcmax(dev) / sb)
        end
        if _dev_pdmax(dev) == 0
            JuMP.fix(pd, 0.0; force=true)
        else
            JuMP.@constraint(m, pd <= _dev_pdmax(dev) / sb)
        end
        JuMP.@constraint(m, P == pd - pc)
        JuMP.@constraint(m, Q >= _dev_qmin(dev) / sb)
        JuMP.@constraint(m, Q <= _dev_qmax(dev) / sb)
        if dev.s_max !== nothing
            JuMP.@constraint(m, (P*sb/dev.s_max)^2 + (Q*sb/dev.s_max)^2 <= 1.0)
        end
        if dev.neutral_current_max !== nothing
            nr = sum(c[1] for c in currents)
            ni = sum(c[2] for c in currents)
            JuMP.@constraint(m, (nr*ib/dev.neutral_current_max)^2 + (ni*ib/dev.neutral_current_max)^2 <= 1.0)
        end
        if dev.phase_policy == :equal_power
            for k in 2:length(phases)
                JuMP.@constraint(m, phase_p[k] == phase_p[1])
                JuMP.@constraint(m, phase_q[k] == phase_q[1])
            end
        end
        if dev.p_charge_max > 0 && dev.p_discharge_max > 0
            a = JuMP.@expression(m, pc * sb / dev.p_charge_max)
            b = JuMP.@expression(m, pd * sb / dev.p_discharge_max)
            if dev.operation == :relaxed
                JuMP.@constraint(m, a * b <= dev.complementarity_tolerance)
            elseif dev.operation == :complementarity
                # MathOptComplements requires variable pairs on this path.
                # Explicit normalized variables also decouple the MPCC scale
                # from the network power base in both SI and per-unit solves.
                ac = JuMP.@variable(m, lower_bound=0.0, base_name="mode_charge_$(id)")
                bd = JuMP.@variable(m, lower_bound=0.0, base_name="mode_discharge_$(id)")
                JuMP.@constraint(m, ac == a)
                JuMP.@constraint(m, bd == b)
                JuMP.@constraint(m, [ac, bd] in JuMP.MOI.Complements(2))
            end
        end
    else
        # Unplugged: no exchange with the grid this period.
        JuMP.fix(pc, 0.0; force=true)
        JuMP.fix(pd, 0.0; force=true)
        JuMP.@constraint(m, P == 0.0)
        JuMP.@constraint(m, Q == 0.0)
    end

    return PortHandle(pc, pd, P, Q, currents, phase_p, phase_q, sb, ib, active)
end

stamp_device!(ctx, device::Union{StorageDevice,EVDevice}; period::Integer=1,
              active::Bool=_device_active(device, period)) =
    _stamp_port!(ctx, device; active)
