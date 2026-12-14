# Local, phase-aware inverter control laws.
#
# The numeric evaluator is an idealised reference law: exact PWL corners, exact
# min/max phase selection, and an algebraic common-scale limiter. The JuMP
# evaluator stamps the same fixed computation graph with selectable PWL
# smoothing (BMOPFTools softplus by default) and shared algebraic selectors.
# Purpose-specific shared norms preserve their physical error direction. Neither path
# solves a controller-side optimization problem.

"""Supertype for local inverter controllers composed with a physical device."""
abstract type AbstractInverterControlLaw end

"""Supertype for policies that form a positive-sequence power request."""
abstract type AbstractPositiveSequencePolicy end

"""Supertype for policies that form a negative-sequence current request."""
abstract type AbstractUnbalancePolicy end

"""Supertype for algebraic controller-output limiters."""
abstract type AbstractLimiterPolicy end

"""Supertype for the physical current location commanded by a controller."""
abstract type AbstractCurrentTarget end

"""Command the phase-leg current at the converter terminals."""
struct ConverterCurrentTarget <: AbstractCurrentTarget end

"""Command the grid-side current after the output filter."""
struct GridCurrentTarget <: AbstractCurrentTarget end

# Read-only vector facade preserves the vector API expected by BMOPFTools while
# preventing curve edits from invalidating prepared coefficients or replay.
struct _LawCoordinates <: AbstractVector{Float64}
    data::Tuple{Vararg{Float64}}
end
Base.size(x::_LawCoordinates) = (length(x.data),)
Base.getindex(x::_LawCoordinates,i::Int) = x.data[i]
Base.IndexStyle(::Type{_LawCoordinates}) = IndexLinear()

"""
    PiecewiseLinearLaw(breakpoints, values; smoothing_epsilon=nothing, formulation=nothing)

A continuous, flat-clamped piecewise-linear scalar law. `smoothing_epsilon` is
an absolute width in the same units as `breakpoints`; it is used only by the
smooth representation. Alternatively supply an `AbstractPWLSmoothing` instance via
`formulation`, e.g. `LocalC2Formulation(0.1)`. If both keywords are supplied their
widths must agree. The default remains BMOPFTools softplus. Numeric smooth
assessment and JuMP stamping use the same family and flat tails. Curve coordinates
are copied and read-only; construct a new law to change them. Prepared canonical
data are reused across numeric evaluation and model stamps.
[`evaluate_exact`](@ref) retains exact corners.
"""
struct PiecewiseLinearLaw
    breakpoints::_LawCoordinates
    values::_LawCoordinates
    smoothing_epsilon::Float64
    formulation::AbstractPWLSmoothing
    curve::PWLFunction
    function PiecewiseLinearLaw(breakpoints::AbstractVector{<:Real},
                                values::AbstractVector{<:Real};
                                smoothing_epsilon::Union{Nothing,Real}=nothing,
                                formulation::Union{Nothing,AbstractPWLSmoothing}=nothing)
        xs = Float64.(breakpoints)
        ys = Float64.(values)
        length(xs) == length(ys) || throw(ArgumentError(
            "piecewise-linear breakpoints and values must have equal length"))
        length(xs) >= 2 || throw(ArgumentError(
            "a piecewise-linear law needs at least two points"))
        all(isfinite, xs) || throw(ArgumentError("breakpoints must be finite"))
        all(isfinite, ys) || throw(ArgumentError("values must be finite"))
        all(diff(xs) .> 0) || throw(ArgumentError(
            "breakpoints must be strictly increasing"))
        if formulation === nothing
            smoothing_epsilon === nothing && throw(ArgumentError("Specify smoothing_epsilon or formulation"))
            formulation = SoftplusFormulation(smoothing_epsilon)
        end
        eps = Float64(hinge_contract(formulation).width)
        smoothing_epsilon === nothing || Float64(smoothing_epsilon)==eps ||
            throw(ArgumentError("smoothing_epsilon and formulation width disagree"))
        isfinite(eps) && eps > 0 || throw(ArgumentError(
            "smoothing_epsilon must be finite and > 0"))
        curve = PWLFunction(xs,ys)
        new(_LawCoordinates(curve.breakpoints),_LawCoordinates(curve.values),eps,formulation,curve)
    end
end

"""
    WorstPhaseVoltVarWatt(; volt_watt=nothing, volt_var=nothing,
                           conflict_policy=:dominant, extrema_epsilon=0.05,
                           conflict_epsilon=0.01,
                           volt_watt_basis=:available)

Direction-aware positive-sequence policy for three-phase local voltage control.
Volt-watt observes the largest phase-voltage magnitude. Volt-var observes both
the smallest and largest phase: low-voltage injection and high-voltage
absorption are retained. When both occur, `conflict_policy=:net` adds the two
opposing requests, `:dominant` continuously blends toward the branch with the
larger normalized response, `:low_voltage` prioritizes injection, and
`:high_voltage` prioritizes absorption.

Volt-watt ordinates are fractions in `[0, 1]`; Volt-var ordinates are fractions
of `InverterControlRequest.q_scale`. Both curves must be non-increasing.
`extrema_epsilon` is an SI voltage width for smooth phase extrema;
`conflict_epsilon` is the dimensionless transition width in normalized branch
severity and is part of both the firmware and JuMP laws. `volt_watt_basis` is
`:available` or `:rated`.

Both curve inputs are phase magnitudes and therefore move with the local
zero-sequence voltage — a component without an independent three-leg current actuator, and one
whose measured value depends on the sensing reference documented in
[`SequenceController`](@ref).
"""
struct WorstPhaseVoltVarWatt <: AbstractPositiveSequencePolicy
    volt_watt::Union{Nothing,PiecewiseLinearLaw}
    volt_var::Union{Nothing,PiecewiseLinearLaw}
    conflict_policy::Symbol
    extrema_epsilon::Float64
    conflict_epsilon::Float64
    volt_watt_basis::Symbol
end

function WorstPhaseVoltVarWatt(; volt_watt=nothing, volt_var=nothing,
                               conflict_policy::Symbol=:dominant,
                               extrema_epsilon::Real=0.05,
                               conflict_epsilon::Real=0.01,
                               volt_watt_basis::Symbol=:available)
    volt_watt isa Union{Nothing,PiecewiseLinearLaw} || throw(ArgumentError(
        "volt_watt must be a PiecewiseLinearLaw or nothing"))
    volt_var isa Union{Nothing,PiecewiseLinearLaw} || throw(ArgumentError(
        "volt_var must be a PiecewiseLinearLaw or nothing"))
    conflict_policy in (:dominant, :net, :low_voltage, :high_voltage) ||
        throw(ArgumentError("conflict_policy must be :dominant, :net, " *
                            ":low_voltage, or :high_voltage"))
    volt_watt_basis in (:available, :rated) || throw(ArgumentError(
        "volt_watt_basis must be :available or :rated"))
    veps = Float64(extrema_epsilon)
    qeps = Float64(conflict_epsilon)
    isfinite(veps) && veps > 0 || throw(ArgumentError(
        "extrema_epsilon must be finite and > 0"))
    isfinite(qeps) && qeps > 0 || throw(ArgumentError(
        "conflict_epsilon must be finite and > 0"))
    for (name, law) in (("volt_watt", volt_watt), ("volt_var", volt_var))
        law === nothing && continue
        all(diff(law.values) .<= 0) || throw(ArgumentError(
            "$name values must be non-increasing for worst-phase selection"))
    end
    if volt_watt !== nothing
        all(v -> 0 <= v <= 1, volt_watt.values) || throw(ArgumentError(
            "volt_watt values must lie in [0, 1]"))
    end
    return WorstPhaseVoltVarWatt(
        volt_watt, volt_var, conflict_policy, veps, qeps, volt_watt_basis)
end

"""
    AverageVoltageVoltVarWatt(; volt_watt=nothing, volt_var=nothing,
                                extrema_epsilon=0.05,
                                volt_watt_basis=:available)

Legacy balanced-current comparator. Both PWL laws observe the arithmetic mean
of the three local phase-voltage magnitudes. Like
[`WorstPhaseVoltVarWatt`](@ref), that input moves with the local zero-sequence
voltage and with the sensing reference documented in
[`SequenceController`](@ref).
"""
struct AverageVoltageVoltVarWatt <: AbstractPositiveSequencePolicy
    volt_watt::Union{Nothing,PiecewiseLinearLaw}
    volt_var::Union{Nothing,PiecewiseLinearLaw}
    extrema_epsilon::Float64
    volt_watt_basis::Symbol
end

"""
    PositiveSequenceVoltVarWatt(; volt_watt=nothing, volt_var=nothing,
                                  worst_phase_watt_guard=true,
                                  guard_epsilon=0.05,
                                  volt_watt_basis=:available)

Balanced-current sequence comparator. Volt-var observes `|U1|`. Volt-watt
observes the largest phase magnitude when `worst_phase_watt_guard=true`, so an
overvoltage phase cannot be hidden by the positive-sequence magnitude.
"""
struct PositiveSequenceVoltVarWatt <: AbstractPositiveSequencePolicy
    volt_watt::Union{Nothing,PiecewiseLinearLaw}
    volt_var::Union{Nothing,PiecewiseLinearLaw}
    worst_phase_watt_guard::Bool
    guard_epsilon::Float64
    volt_watt_basis::Symbol
end

function _validate_positive_curves(volt_watt, volt_var)
    volt_watt isa Union{Nothing,PiecewiseLinearLaw} || throw(ArgumentError(
        "volt_watt must be a PiecewiseLinearLaw or nothing"))
    volt_var isa Union{Nothing,PiecewiseLinearLaw} || throw(ArgumentError(
        "volt_var must be a PiecewiseLinearLaw or nothing"))
    for (name, law) in (("volt_watt", volt_watt), ("volt_var", volt_var))
        law === nothing && continue
        all(diff(law.values) .<= 0) || throw(ArgumentError(
            "$name values must be non-increasing"))
    end
    if volt_watt !== nothing
        all(v -> 0 <= v <= 1, volt_watt.values) || throw(ArgumentError(
            "volt_watt values must lie in [0, 1]"))
    end
    return nothing
end

function _validate_volt_watt_basis(basis::Symbol)
    basis in (:available, :rated) || throw(ArgumentError(
        "volt_watt_basis must be :available or :rated"))
    return basis
end

function AverageVoltageVoltVarWatt(; volt_watt=nothing, volt_var=nothing,
        extrema_epsilon::Real=0.05,
        volt_watt_basis::Symbol=:available)
    _validate_positive_curves(volt_watt, volt_var)
    eps = Float64(extrema_epsilon)
    isfinite(eps) && eps > 0 || throw(ArgumentError(
        "extrema_epsilon must be finite and > 0"))
    AverageVoltageVoltVarWatt(
        volt_watt, volt_var, eps, _validate_volt_watt_basis(volt_watt_basis))
end

function PositiveSequenceVoltVarWatt(; volt_watt=nothing, volt_var=nothing,
        worst_phase_watt_guard::Bool=true, guard_epsilon::Real=0.05,
        volt_watt_basis::Symbol=:available)
    _validate_positive_curves(volt_watt, volt_var)
    eps = Float64(guard_epsilon)
    isfinite(eps) && eps > 0 || throw(ArgumentError(
        "guard_epsilon must be finite and > 0"))
    PositiveSequenceVoltVarWatt(
        volt_watt, volt_var, worst_phase_watt_guard, eps,
        _validate_volt_watt_basis(volt_watt_basis))
end

"""Balanced-current baseline: request no negative-sequence current."""
struct NoUnbalanceControl <: AbstractUnbalancePolicy end

"""
    NegativeSequenceAdmittanceDroop(gain; impedance_angle=0,
        ripple_blend=0, voltage_floor=1)

Request negative-sequence current from local voltage only. `gain` maps
`eta = |U2| / sqrt(|U1|^2 + voltage_floor^2)` to an admittance magnitude in
A/V. `impedance_angle` fixes the configured negative-sequence actuation angle,
and `ripple_blend` blends the voltage-oriented request with the analytical
double-frequency-ripple-cancelling target.
"""
struct NegativeSequenceAdmittanceDroop <: AbstractUnbalancePolicy
    gain::PiecewiseLinearLaw
    impedance_angle::Float64
    ripple_blend::Float64
    voltage_floor::Float64
end

function NegativeSequenceAdmittanceDroop(gain::PiecewiseLinearLaw;
        impedance_angle::Real=0.0, ripple_blend::Real=0.0,
        voltage_floor::Real=1.0)
    all(gain.values .>= 0) || throw(ArgumentError(
        "negative-sequence admittance gains must be non-negative"))
    phi = Float64(impedance_angle)
    blend = Float64(ripple_blend)
    floor = Float64(voltage_floor)
    isfinite(phi) || throw(ArgumentError("impedance_angle must be finite"))
    isfinite(blend) && 0 <= blend <= 1 || throw(ArgumentError(
        "ripple_blend must lie in [0, 1]"))
    isfinite(floor) && floor > 0 || throw(ArgumentError(
        "voltage_floor must be finite and > 0"))
    NegativeSequenceAdmittanceDroop(gain, phi, blend, floor)
end

"""
    negative_sequence_virtual_impedance(r, x; ripple_blend=0, voltage_floor=1,
                                        smoothing_epsilon=1e-4)

Negative-sequence policy of a voltage source with a balanced internal EMF
behind the virtual impedance `Z_v = r + jx` (Ω). With no internal
negative-sequence voltage, KVL across `Z_v` gives `I2 = -U2/Z_v`, a constant
admittance `1/|Z_v|` (A/V) at the angle `arg Z_v`. This is the steady-state
negative-sequence behaviour of a grid-forming converter that regulates a
balanced voltage, and the passive comparator for the negative-sequence
admittance droop. It returns a
[`NegativeSequenceAdmittanceDroop`](@ref) with a flat gain, so current
limiting, priorities and DC availability apply unchanged. The plant's own
`grid_forming=true` reproduces this law with `Z_v` equal to the series filter.
Its synchronisation, droop and current-limit transients are not represented.
"""
function negative_sequence_virtual_impedance(r::Real, x::Real;
        ripple_blend::Real=0.0, voltage_floor::Real=1.0,
        smoothing_epsilon::Real=1e-4)
    z = complex(Float64(r), Float64(x))
    isfinite(z) && real(z) >= 0 && abs(z) > 0 || throw(ArgumentError(
        "virtual impedance must be finite, nonzero and have r >= 0"))
    admittance = 1/abs(z)
    gain = PiecewiseLinearLaw([0.0, 1.0], [admittance, admittance];
                              smoothing_epsilon=smoothing_epsilon)
    return NegativeSequenceAdmittanceDroop(gain; impedance_angle=angle(z),
        ripple_blend=ripple_blend, voltage_floor=voltage_floor)
end

"""
    CommonScaleLimiter(; current_epsilon=nothing, power_epsilon=nothing,
                         current_epsilon_fraction=2.5e-5,
                         power_epsilon_fraction=5e-8,
                         pq_priority=:proportional,
                         priority_headroom_fraction=1e-3)

Apply a common scalar to positive- and negative-sequence current commands so
the reconstructed currents at the configured current target respect its
declared per-leg limit. The physical plant independently retains every
converter- and grid-side current constraint.
In converter mode the positive-sequence `P,Q` request is first allocated
within the `s_max` command budget. The final plant-aware backoff enforces
converter-terminal apparent power independently of the current target. The exact
evaluator uses hard maxima. The smooth model represents
capability magnitudes by smooth upper norms with excess at most one quarter
of the stated SI width. Min/max selectors use that full width. Hard physical
capability inequalities remain exact. `pq_priority` is `:proportional`,
`:watt`, or `:var` for the positive-sequence apparent-power allocation.
By default, smoothing widths are rating-relative fractions, so heterogeneous
fleets receive the same dimensionless regularization. Supplying
`current_epsilon` or `power_epsilon` explicitly opts into an absolute SI width
for that quantity. In converter mode, `priority_headroom_fraction` reserves a
small declared fraction of `s_max`
before a watt- or var-priority component reaches the axis of the capability
circle. It is a control/protection margin, not a square-root regularization.
In PCC mode the composed controller instead allocates net terminal services
with the chosen P/Q priority, actual complex capability intersections, and
unscaled filter compensation; `priority_headroom_fraction` is unused there.
"""
struct CommonScaleLimiter <: AbstractLimiterPolicy
    current_epsilon::Union{Nothing,Float64}
    power_epsilon::Union{Nothing,Float64}
    current_epsilon_fraction::Float64
    power_epsilon_fraction::Float64
    pq_priority::Symbol
    priority_headroom_fraction::Float64
end

function CommonScaleLimiter(;
                            current_epsilon::Union{Nothing,Real}=nothing,
                            power_epsilon::Union{Nothing,Real}=nothing,
                            current_epsilon_fraction::Real=2.5e-5,
                            # Calibrated to the former 1e-3 VA width at 20 kVA;
                            # retained as a physical approximation budget,
                            # independently of the solver's convergence tolerance.
                            power_epsilon_fraction::Real=5e-8,
                            pq_priority::Symbol=:proportional,
                            priority_headroom_fraction::Real=1e-3)
    ieps = current_epsilon === nothing ? nothing : Float64(current_epsilon)
    seps = power_epsilon === nothing ? nothing : Float64(power_epsilon)
    ieps === nothing || (isfinite(ieps) && ieps > 0) || throw(ArgumentError(
        "current_epsilon must be nothing or finite and > 0"))
    seps === nothing || (isfinite(seps) && seps > 0) || throw(ArgumentError(
        "power_epsilon must be nothing or finite and > 0"))
    ief = Float64(current_epsilon_fraction)
    sef = Float64(power_epsilon_fraction)
    isfinite(ief) && ief > 0 || throw(ArgumentError(
        "current_epsilon_fraction must be finite and > 0"))
    isfinite(sef) && sef > 0 || throw(ArgumentError(
        "power_epsilon_fraction must be finite and > 0"))
    pq_priority in (:proportional, :watt, :var) || throw(ArgumentError(
        "pq_priority must be :proportional, :watt, or :var"))
    headroom = Float64(priority_headroom_fraction)
    isfinite(headroom) && 0 < headroom < 1 || throw(ArgumentError(
        "priority_headroom_fraction must be finite and lie in (0, 1)"))
    CommonScaleLimiter(ieps, seps, ief, sef, pq_priority, headroom)
end

"""
    SequencePriorityLimiter(; priority=:power, kwargs...)

Sequence-priority alternative to [`CommonScaleLimiter`](@ref). The reserved
sequence current is limited on its own to `(1 - priority_headroom_fraction)`
times the target per-leg rating. The other sequence then receives the largest
scale `t ∈ [0, 1]` for which every reconstructed phase satisfies
`|a_x + t b_x| <= i_max`, where `a_x` is the reserved and `b_x` the requested
phase contribution.

- `priority=:power` reserves the positive-sequence (Volt-var/Volt-watt) current,
  so negative-sequence support uses only the remaining phase-current headroom
  and never curtails active power.
- `priority=:balance` reserves the negative-sequence current and curtails the
  positive-sequence request when necessary.

The exact law uses the rationalised root of the per-phase quadratic,
`t = n/(c + sqrt(c^2 + |b|^2 n))` with `n = i_max^2 - |a|^2` and
`c = Re(a conj(b))`. The smooth model overestimates the square root and the
selector denominators, so its scale never exceeds the exact one. All other
keywords and their defaults are those of [`CommonScaleLimiter`](@ref).
The plant-aware protection (selected-location apparent power, both
filter-side ratings, `dv2_max` and `i_cap_max`) honours the same priority. It first scales
only the lower-priority sequence, holding the reserved one as an offset, and
scales the reserved sequence only if that alone still violates a limit.

`InverterControlResult.current_scale` reports the scale applied to the
positive-sequence request, as it does for the common-scale limiter. The
negative-sequence scale is `abs(i2)/abs(i2_request)`; study rows report it as
`negative_sequence_scale`.
"""
struct SequencePriorityLimiter <: AbstractLimiterPolicy
    priority::Symbol
    current_epsilon::Union{Nothing,Float64}
    power_epsilon::Union{Nothing,Float64}
    current_epsilon_fraction::Float64
    power_epsilon_fraction::Float64
    pq_priority::Symbol
    priority_headroom_fraction::Float64
end

function SequencePriorityLimiter(; priority::Symbol=:power, kwargs...)
    priority in (:power, :balance) || throw(ArgumentError(
        "priority must be :power or :balance"))
    base = CommonScaleLimiter(; kwargs...)
    SequencePriorityLimiter(
        priority, base.current_epsilon, base.power_epsilon,
        base.current_epsilon_fraction, base.power_epsilon_fraction,
        base.pq_priority, base.priority_headroom_fraction)
end

const _AlgebraicLimiter = Union{CommonScaleLimiter,SequencePriorityLimiter}

_current_epsilon(limiter::_AlgebraicLimiter, ratings) =
    something(limiter.current_epsilon,
              limiter.current_epsilon_fraction*ratings.i_scale)

_power_epsilon(limiter::_AlgebraicLimiter, ratings) =
    something(limiter.power_epsilon,
              limiter.power_epsilon_fraction*ratings.s_max)

"""
    SequenceController(positive, unbalance, limiter;
                       current_target=ConverterCurrentTarget(),
                       power_voltage_floor=1,
                       sensing_reference=:device)

Closed-form three-leg controller combining a positive-sequence Volt-var/Watt
policy, a negative-sequence policy, and an algebraic feasibility limiter.
`current_target` selects converter-leg or post-filter grid current.
`power_voltage_floor` is the strictly positive SI voltage floor in the
regularized standalone/converter `P,Q`-to-`I1` conversion; it is not a
magnitude-smoothing epsilon. Composed PCC mode instead requires `|U1|` to be
at least this floor and uses the unattenuated inverse for terminal delivery
and filter compensation.

`sensing_reference` declares the conductor the voltage sensors are referred
to; it is part of the law, not of the power connection. The default `:device`
uses the plant's declared `neutral` terminal. When the composed
[`AdvancedInverter`](@ref) has `neutral=nothing` — the three-wire case, and the
only one accepted for a native `THREE_LEG` fleet record — that reference is the
network's ground, not a neutral conductor, so the measured phasors carry the
local zero-sequence displacement. `:ground` always senses phase-to-ground. A
terminal name such as `"n"` senses phase-to-neutral against that terminal of
the inverter bus even when the power stage is three-wire, as in a three-wire
product with a neutral sensing lead. `|U_1|` and `|U_2|` are invariant to that choice, so
[`PositiveSequenceVoltVarWatt`](@ref) Volt-var and
[`NegativeSequenceAdmittanceDroop`](@ref) are unaffected; the phase-magnitude
policies are not. Neither is the default maximum-phase Volt-watt guard of
`PositiveSequenceVoltVarWatt` (`worst_phase_watt_guard=true`). See the sensing-reference discussion in the
[phase-aware control design](@ref ibr-phase-aware-control-laws).

The controller equalities themselves use only these voltage phasors, but the
composed allocation in [`stamp_smooth_control!`](@ref) additionally reads
converter-terminal internal voltage and both filter-arm currents. It is a protection surrogate, not part of the voltage-curve law.
"""
struct SequenceController{P<:AbstractPositiveSequencePolicy,
                          U<:AbstractUnbalancePolicy,
                          L<:AbstractLimiterPolicy,
                          T<:AbstractCurrentTarget} <: AbstractInverterControlLaw
    positive::P
    unbalance::U
    limiter::L
    current_target::T
    power_voltage_floor::Float64
    sensing_reference::Union{Symbol,String}
end

function _sensing_reference(reference::Symbol)
    reference in (:device, :ground) || throw(ArgumentError(
        "sensing_reference must be :device, :ground, or a terminal name"))
    return reference
end
function _sensing_reference(reference::AbstractString)
    isempty(reference) && throw(ArgumentError(
        "sensing_reference terminal name must not be empty"))
    return String(reference)
end

"""
    sensing_terminal(controller, inverter) -> Union{Nothing,String}

Terminal of the inverter bus that the controller's voltage sensors are
referred to, or `nothing` for phase-to-ground sensing.
"""
sensing_terminal(controller::SequenceController, inverter::AdvancedInverter) =
    controller.sensing_reference === :device ? inverter.neutral :
    controller.sensing_reference === :ground ? nothing :
    controller.sensing_reference

_current_target(target::Union{ConverterCurrentTarget,GridCurrentTarget}) = target
_current_target(::AbstractCurrentTarget) = throw(ArgumentError(
    "only ConverterCurrentTarget and GridCurrentTarget are currently supported"))
_current_target(target::Symbol) = target === :converter ? ConverterCurrentTarget() :
    target === :grid ? GridCurrentTarget() : throw(ArgumentError(
        "current_target must be :converter, :grid, or an AbstractCurrentTarget"))

function SequenceController(
        positive::AbstractPositiveSequencePolicy,
        unbalance::AbstractUnbalancePolicy,
        limiter::AbstractLimiterPolicy;
        current_target=ConverterCurrentTarget(),
        power_voltage_floor::Real=1.0,
        sensing_reference::Union{Symbol,AbstractString}=:device)
    floor = Float64(power_voltage_floor)
    isfinite(floor) && floor > 0 || throw(ArgumentError(
        "power_voltage_floor must be finite and > 0"))
    SequenceController(
        positive, unbalance, limiter, _current_target(current_target), floor,
        _sensing_reference(sensing_reference))
end

SequenceController(positive::AbstractPositiveSequencePolicy;
                   unbalance::AbstractUnbalancePolicy=NoUnbalanceControl(),
                   limiter::AbstractLimiterPolicy=CommonScaleLimiter(),
                   current_target=ConverterCurrentTarget(),
                   power_voltage_floor::Real=1.0,
                   sensing_reference::Union{Symbol,AbstractString}=:device) =
    SequenceController(
        positive, unbalance, limiter;
        current_target=current_target,
        power_voltage_floor=power_voltage_floor,
        sensing_reference=sensing_reference)

"""Local three-phase RMS voltage phasors in the declared a-b-c terminal order."""
struct InverterControlMeasurement
    phase_voltage::NTuple{3,ComplexF64}
    function InverterControlMeasurement(
            phase_voltage::NTuple{3,<:Complex})
        values = ComplexF64.(phase_voltage)
        all(v -> isfinite(real(v)) && isfinite(imag(v)), values) ||
            throw(ArgumentError("phase-voltage phasors must be finite"))
        new(values)
    end
end

function InverterControlMeasurement(phase_voltage::AbstractVector{<:Complex})
    length(phase_voltage) == 3 || throw(ArgumentError(
        "inverter control measurement requires exactly three phase phasors"))
    InverterControlMeasurement(Tuple(phase_voltage))
end

"""Per-point DC-link input availability, rated active power and reactive-power base, in SI.

`p_available` applies at the regulated DC-link input, including modeled converter
and capacitor ESR loss. It is not lossless POC power or upstream PV/DC–DC input.
Source-path mean and harmonic dissipation outside that boundary is excluded;
see [`dc_source_line_frequency_diagnostics`](@ref).

`p_rated` is the Volt-watt rating for `volt_watt_basis=:rated`. When it is
omitted, `p_rated_declared` is `false` and a rated-basis policy throws an
`ArgumentError`, since the placeholder value `p_available` would make the rated
ceiling equal to the available one.
"""
struct InverterControlRequest
    p_available::Float64
    p_rated::Float64
    q_scale::Float64
    p_rated_declared::Bool
    function InverterControlRequest(p_available::Real, p_rated::Real,
                                    q_scale::Real, p_rated_declared::Bool=true)
        p = Float64(p_available)
        pr = Float64(p_rated)
        q = Float64(q_scale)
        isfinite(p) && p >= 0 || throw(ArgumentError(
            "p_available must be finite and non-negative"))
        isfinite(pr) && pr > 0 || throw(ArgumentError(
            "p_rated must be finite and positive"))
        isfinite(q) && q >= 0 || throw(ArgumentError(
            "q_scale must be finite and non-negative"))
        new(p, pr, q, p_rated_declared)
    end
end

InverterControlRequest(p_available::Real, q_scale::Real) =
    InverterControlRequest(p_available, max(Float64(p_available), eps()), q_scale, false)

function InverterControlRequest(; p_available::Real,
        p_rated::Union{Nothing,Real}=nothing, q_scale::Real)
    p_rated === nothing ?
        InverterControlRequest(p_available, q_scale) :
        InverterControlRequest(p_available, p_rated, q_scale)
end

# Rated power for a `volt_watt_basis=:rated` ceiling. Without a declared rating
# the placeholder equals `p_available`, which would silently turn the rated
# basis into the available basis, so the rated basis requires a declaration.
function _rated_power(request::InverterControlRequest)
    request.p_rated_declared || throw(ArgumentError(
        "volt_watt_basis=:rated needs InverterControlRequest(p_rated=...); " *
        "without it the rated ceiling would equal p_available"))
    return request.p_rated
end

"""
    InverterControlRatings(; s_max, i_max=nothing, i_scale=something(i_max, 1.0))

Fundamental apparent-power command budget (VA) and optional per-phase current
limit (A). With `i_max=nothing` the target-current limiter is bypassed.
`i_scale` is a positive numerical current scale, not a capability bound; it
sets rating-relative smoothing widths and starts. Plant-derived ratings use
nominal power/voltage to choose it when no current rating is declared.
"""
struct InverterControlRatings
    s_max::Float64
    i_max::Union{Nothing,Float64}
    i_scale::Float64
    function InverterControlRatings(s_max::Real, i_max::Union{Nothing,Real};
                                    i_scale::Real=something(i_max, 1.0))
        s = Float64(s_max)
        i = i_max === nothing ? nothing : Float64(i_max)
        scale = Float64(i_scale)
        isfinite(s) && s > 0 || throw(ArgumentError(
            "s_max must be finite and > 0"))
        i === nothing || (isfinite(i) && i > 0) || throw(ArgumentError(
            "i_max must be finite and > 0 when supplied"))
        isfinite(scale) && scale > 0 || throw(ArgumentError(
            "i_scale must be finite and > 0"))
        new(s, i, scale)
    end
end

InverterControlRatings(; s_max::Real, i_max::Union{Nothing,Real}=nothing,
                        i_scale::Real=something(i_max, 1.0)) =
    InverterControlRatings(s_max, i_max; i_scale)

_effective_control_current(limit, reserve) = limit === nothing ? nothing :
    minimum(sqrt(max(limit^2 - r^2, 0.0)) for r in reserve)

function _control_ratings(inverter, limit)
    # This reference only scales numerics. It never adds a current constraint.
    vscale = something(_inverter_voltage_scale(inverter, ()), 230.0)
    scale = limit === nothing ?
        inverter.s_max / (length(inverter.phase_terminals)*vscale) : limit
    return InverterControlRatings(inverter.s_max, limit; i_scale=scale)
end

InverterControlRatings(inverter::AdvancedInverter) = _control_ratings(inverter,
    _effective_control_current(inverter.i_max, inverter.pwm_ac_converter_reserve))

InverterControlRatings(inverter::AdvancedInverter, ::ConverterCurrentTarget) =
    InverterControlRatings(inverter)

function InverterControlRatings(inverter::AdvancedInverter, ::GridCurrentTarget)
    converter = _effective_control_current(inverter.i_max, inverter.pwm_ac_converter_reserve)
    grid = _effective_control_current(inverter.i_grid_max, inverter.pwm_ac_grid_reserve)
    # Preserve the established conservative target allocation when ratings exist.
    limits = filter(!isnothing, (converter, grid))
    return _control_ratings(inverter, isempty(limits) ? nothing : minimum(limits))
end

"""
Numeric controller record shared by exact evaluation and smooth-model
extraction. `sequence_power`, `total_power`, and `ripple_power` are command-space
diagnostics formed from the POC voltage measurement and commanded current at the
configured current target. They are not converter-terminal powers when an
output filter separates those locations. Complex powers use the injection sign
convention. In composed PCC mode, `p_request`/`q_request` are net terminal
requests before saturation. `power_scale` and the compatibility field
`current_scale` both measure retained service-P/Q magnitude, excluding filter
compensation and loss imports; they do not scale the full phase currents.
"""
struct InverterControlResult
    phase_voltage::NTuple{3,ComplexF64}
    voltage_sequence::NTuple{3,ComplexF64}
    voltage_min::Float64
    voltage_max::Float64
    eta::Float64
    p_request::Float64
    q_request::Float64
    power_scale::Float64
    i1_request::ComplexF64
    i2_voltage::ComplexF64
    i2_ripple::ComplexF64
    i2_request::ComplexF64
    current_scale::Float64
    i1::ComplexF64
    i2::ComplexF64
    phase_current::NTuple{3,ComplexF64}
    sequence_power::ComplexF64
    total_power::ComplexF64
    ripple_power::ComplexF64
end

"""
Converter-terminal phasors and powers derived from the physical plant solution.
All phasors are RMS and powers follow the injection sign convention. The
authoritative total converter power is `sum(phase_power)`. Sequence powers use
`S_k = 3U_k*conj(I_k)`, and `ripple_power` is the complex twice-fundamental
coefficient `sum(U_phase*I_phase)`.
"""
struct ConverterTerminalResult
    phase_voltage::NTuple{3,ComplexF64}
    phase_current::NTuple{3,ComplexF64}
    voltage_sequence::NTuple{3,ComplexF64}
    current_sequence::NTuple{3,ComplexF64}
    phase_power::NTuple{3,ComplexF64}
    zero_sequence_power::ComplexF64
    positive_sequence_power::ComplexF64
    negative_sequence_power::ComplexF64
    total_power::ComplexF64
    ripple_power::ComplexF64
end

function _converter_terminal_result(
        phase_voltage::NTuple{3,ComplexF64},
        phase_current::NTuple{3,ComplexF64})
    voltage_sequence = _phasor_sequences(phase_voltage)
    current_sequence = _phasor_sequences(phase_current)
    phase_power = ntuple(
        k -> phase_voltage[k]*conj(phase_current[k]), 3)
    sequence_power = ntuple(
        k -> 3voltage_sequence[k]*conj(current_sequence[k]), 3)
    total_power = sum(phase_power)
    ripple_power = sum(
        phase_voltage[k]*phase_current[k] for k in 1:3)
    return ConverterTerminalResult(
        phase_voltage, phase_current, voltage_sequence, current_sequence,
        phase_power, sequence_power[1], sequence_power[2], sequence_power[3],
        total_power, ripple_power)
end

_pwl_exact(law::PiecewiseLinearLaw, input::Real) =
    BMOPFTools.piecewise_linear_value(input, law.breakpoints, law.values)

function _phasor_sequences(values::NTuple{3,ComplexF64})
    seq = _sequence_components(real.(values), imag.(values))
    return ntuple(k -> ComplexF64(seq[k][1], seq[k][2]), 3)
end

_volt_watt_basis(policy::AbstractPositiveSequencePolicy) =
    policy.volt_watt_basis

# Width of the smooth loss-import selector min(A, 0) as a fraction of the
# rating. A lossless plant at zero irradiance sits exactly at its kink, so it
# needs more width than the generic power selectors. The error is one-sided: the
# import is overstated by at most half the width, so p_dc <= p_available holds.
const _IMPORT_WIDTH_FRACTION = 1e-3

# Positive-sequence active-power command from the Volt-watt fraction and the
# AC-available power `A = p_available - dc_power_offset`. The offset is the DC
# power drawn beyond the commanded positive-sequence power (losses plus
# negative-sequence active power), so a command no larger than `A` keeps
# `p_dc <= p_available`. On the `:available` basis the fraction curtails only
# positive availability: `A - (1-f)max(A,0)` equals `fA` by day and imports
# exactly the uncovered losses when `A < 0`. On the `:rated` basis the curve
# ordinate is capped by `A`.
function _active_power_exact(policy::AbstractPositiveSequencePolicy,
                             request::InverterControlRequest,
                             fraction, dc_power_offset)
    available = request.p_available - dc_power_offset
    return _volt_watt_basis(policy) === :available ?
        available - (1-fraction)*max(available, 0.0) :
        min(_rated_power(request)*fraction, available)
end

function _active_power_numeric_smooth(policy::AbstractPositiveSequencePolicy,
                                      request::InverterControlRequest,
                                      fraction, dc_power_offset, epsilon)
    available = request.p_available - dc_power_offset
    return _volt_watt_basis(policy) === :available ?
        available - (1-fraction)*_smooth_positive(available, epsilon) :
        _smooth_min(_rated_power(request)*fraction, available, epsilon)
end

function _validated_dc_power_offset(offset::Real)
    value = Float64(offset)
    isfinite(value) || throw(ArgumentError("dc_power_offset must be finite"))
    return value
end

"""
    dc_power_offset(p_dc, phase_voltage, target_current)

DC power drawn by the plant beyond the commanded positive-sequence power
`3Re(U1 conj(I1))`, in the units of `p_dc`. `phase_voltage` is the controller's
sensed three-phase voltage and `target_current` the solved current at the
controller's current target. The offset contains semiconductor, filter and
capacitor losses and negative-sequence active power. Passing it to
[`evaluate_exact`](@ref) reproduces the DC-availability limit stamped by
[`stamp_smooth_control!`](@ref).
"""
function dc_power_offset(p_dc::Real, phase_voltage, target_current)
    u1 = _phasor_sequences(Tuple(ComplexF64.(collect(phase_voltage))))[2]
    i1 = _phasor_sequences(Tuple(ComplexF64.(collect(target_current))))[2]
    return Float64(p_dc) - 3real(u1*conj(i1))
end

# Required loss import is a physical power balance, not a service request.
# Regularizing this denominator would import only |U1|²/(|U1|² + floor²) of
# the shortfall and leave the remainder on the unavailable DC source.
function _loss_import_current(p_import::Real, u1::Complex)
    iszero(p_import) && return zero(u1)
    iszero(u1) && throw(ArgumentError(
        "a nonzero loss import requires nonzero positive-sequence voltage"))
    return p_import*u1/(3abs2(u1))
end

function _phase_from_sequences(i1, i2)
    a = cis(2pi / 3)
    return (i1 + i2, a^2*i1 + a*i2, a*i1 + a^2*i2)
end

function _volt_var_branch_scales(policy::WorstPhaseVoltVarWatt)
    values = policy.volt_var.values
    return max(maximum(values), eps()), max(-minimum(values), eps())
end

# Split a non-increasing Volt-var curve into its injection (``max(f,0)``) and
# absorption (``min(f,0)``) parts as piecewise-linear laws of their own. A zero
# crossing inside a segment becomes a breakpoint, so each part is exactly the
# clipped curve and inherits the curve's smoothing and its error bound. In
# particular both parts are zero across the deadband, which a smooth selector
# ``max_ε(f,0)`` is not: it returns ``ε/2`` at ``f=0``.
function _volt_var_branch_law(law::PiecewiseLinearLaw, sign::Int)
    xs = collect(Float64, law.breakpoints)
    ys = collect(Float64, law.values)
    bx = Float64[xs[1]]
    by = Float64[ys[1]]
    for k in 1:length(xs)-1
        y0, y1 = ys[k], ys[k+1]
        if y0*y1 < 0
            push!(bx, xs[k] + (xs[k+1]-xs[k])*y0/(y0-y1))
            push!(by, 0.0)
        end
        push!(bx, xs[k+1])
        push!(by, y1)
    end
    clipped = sign > 0 ? max.(by, 0.0) : min.(by, 0.0)
    return PiecewiseLinearLaw(bx, clipped; formulation=law.formulation)
end

# Continuous dominant-severity blend. The transition width epsilon*rho scales
# with the conflict measure rho = m/(m + epsilon), where m is the smaller
# normalized severity: rho = 0 when only one branch is active, so the firmware
# law then reproduces the standard Volt-var curve exactly, and rho -> 1 deep in
# a conflict. The smooth paths use a zero-preserving smooth minimum and a
# 1e-3*epsilon floor that keeps the root differentiable.
const _DOMINANT_ROOT_FLOOR = 1e-3

function _dominant_blend_numeric(low, high, policy::WorstPhaseVoltVarWatt;
                                 exact::Bool=false)
    positive_scale, negative_scale = _volt_var_branch_scales(policy)
    low_severity = low/positive_scale
    high_severity = -high/negative_scale
    severity_difference = low_severity - high_severity
    epsilon = policy.conflict_epsilon
    weaker = exact ? min(low_severity, high_severity) :
        selector_value(low_severity, high_severity,
                       AlgebraicFormulation(epsilon); kind=:nonnegative_min)
    rho = weaker/(weaker + epsilon)
    root = exact ? hypot(severity_difference, epsilon*rho) :
        magnitude_value((severity_difference, epsilon*rho),
            MagnitudeApproximation(_DOMINANT_ROOT_FLOOR*epsilon;direction=:upper))
    iszero(root) && return 0.0
    weight = (1 + severity_difference/root)/2
    normalized_command = weight*low_severity - (1-weight)*high_severity
    selected_scale = weight*positive_scale + (1-weight)*negative_scale
    return normalized_command*selected_scale
end

function _volt_var_conflict_exact(policy::WorstPhaseVoltVarWatt, low, high)
    qlo = max(low, 0.0)
    qhi = min(high, 0.0)
    return policy.conflict_policy === :low_voltage ? qlo :
           policy.conflict_policy === :high_voltage ? qhi :
           policy.conflict_policy === :dominant ?
               _dominant_blend_numeric(qlo, qhi, policy; exact=true) : qlo + qhi
end

function _worst_phase_exact(policy::WorstPhaseVoltVarWatt,
                            magnitudes, request)
    vmin, vmax = extrema(magnitudes)
    p_fraction = policy.volt_watt === nothing ? 1.0 :
        _pwl_exact(policy.volt_watt, vmax)
    q_fraction = if policy.volt_var === nothing
        0.0
    else
        _volt_var_conflict_exact(
            policy, _pwl_exact(policy.volt_var, vmin),
            _pwl_exact(policy.volt_var, vmax))
    end
    return p_fraction,
           request.q_scale*q_fraction,
           vmin, vmax
end

function _average_voltage_exact(policy::AverageVoltageVoltVarWatt,
                                magnitudes, request)
    voltage = sum(magnitudes)/3
    p_fraction = policy.volt_watt === nothing ? 1.0 :
        _pwl_exact(policy.volt_watt, voltage)
    q_fraction = policy.volt_var === nothing ? 0.0 :
        _pwl_exact(policy.volt_var, voltage)
    return p_fraction,
           request.q_scale*q_fraction,
           minimum(magnitudes), maximum(magnitudes)
end

function _positive_sequence_exact(policy::PositiveSequenceVoltVarWatt,
                                  u1, magnitudes, request)
    voltage = abs(u1)
    watt_voltage = policy.worst_phase_watt_guard ? maximum(magnitudes) : voltage
    p_fraction = policy.volt_watt === nothing ? 1.0 :
        _pwl_exact(policy.volt_watt, watt_voltage)
    q_fraction = policy.volt_var === nothing ? 0.0 :
        _pwl_exact(policy.volt_var, voltage)
    return p_fraction,
           request.q_scale*q_fraction,
           minimum(magnitudes), maximum(magnitudes)
end

_positive_exact(policy::WorstPhaseVoltVarWatt, u1, magnitudes, request) =
    _worst_phase_exact(policy, magnitudes, request)
_positive_exact(policy::AverageVoltageVoltVarWatt, u1, magnitudes, request) =
    _average_voltage_exact(policy, magnitudes, request)
_positive_exact(policy::PositiveSequenceVoltVarWatt, u1, magnitudes, request) =
    _positive_sequence_exact(policy, u1, magnitudes, request)

function _unbalance_exact(::NoUnbalanceControl, u1, u2, i1)
    return 0.0im, 0.0im, 0.0im, 0.0
end

_pwl_numeric_smooth(law::PiecewiseLinearLaw, input::Real) =
    law.formulation isa SoftplusFormulation ?
        BMOPFTools.piecewise_linear_value(input,law.breakpoints,law.values;epsilon=law.formulation.width) :
        primitive_value(law.curve,input,law.formulation;domain_policy=:flat_extension)

"""Extract a bounded canonical curve from a control law; supply physical unit labels explicitly when needed."""
PWLFunction(law::PiecewiseLinearLaw;input_unit::Symbol=:unitless,output_unit::Symbol=:unitless) =
    (input_unit,output_unit)==(:unitless,:unitless) ? law.curve :
        PWLFunction(law.breakpoints,law.values;input_unit,output_unit)

function _numeric_smooth_extrema(magnitudes, epsilon)
    vmin = _smooth_min(_smooth_min(magnitudes[1], magnitudes[2], epsilon),
                       magnitudes[3], epsilon)
    vmax = _smooth_max(_smooth_max(magnitudes[1], magnitudes[2], epsilon),
                       magnitudes[3], epsilon)
    return vmin, vmax
end

function _worst_phase_numeric_smooth(policy::WorstPhaseVoltVarWatt,
                                     magnitudes, request)
    eps_v = policy.extrema_epsilon
    vmin, vmax = _numeric_smooth_extrema(magnitudes, eps_v)
    p_fraction = policy.volt_watt === nothing ? 1.0 :
        _pwl_numeric_smooth(policy.volt_watt, vmax)
    q_fraction = if policy.volt_var === nothing
        0.0
    else
        qlo = _pwl_numeric_smooth(_volt_var_branch_law(policy.volt_var, 1), vmin)
        qhi = _pwl_numeric_smooth(_volt_var_branch_law(policy.volt_var, -1), vmax)
        policy.conflict_policy === :low_voltage ? qlo :
        policy.conflict_policy === :high_voltage ? qhi :
        policy.conflict_policy === :dominant ?
            _dominant_blend_numeric(qlo, qhi, policy) : qlo + qhi
    end
    return p_fraction,
           request.q_scale*q_fraction,
           vmin, vmax
end

function _average_voltage_numeric_smooth(
        policy::AverageVoltageVoltVarWatt, magnitudes, request)
    voltage = sum(magnitudes)/3
    vmin, vmax = _numeric_smooth_extrema(
        magnitudes, policy.extrema_epsilon)
    p_fraction = policy.volt_watt === nothing ? 1.0 :
        _pwl_numeric_smooth(policy.volt_watt, voltage)
    q_fraction = policy.volt_var === nothing ? 0.0 :
        _pwl_numeric_smooth(policy.volt_var, voltage)
    return p_fraction,
           request.q_scale*q_fraction,
           vmin, vmax
end

function _positive_sequence_numeric_smooth(
        policy::PositiveSequenceVoltVarWatt, u1, magnitudes, request)
    voltage = abs(u1)
    vmin, vmax = _numeric_smooth_extrema(magnitudes, policy.guard_epsilon)
    watt_voltage = policy.worst_phase_watt_guard ? vmax : voltage
    p_fraction = policy.volt_watt === nothing ? 1.0 :
        _pwl_numeric_smooth(policy.volt_watt, watt_voltage)
    q_fraction = policy.volt_var === nothing ? 0.0 :
        _pwl_numeric_smooth(policy.volt_var, voltage)
    return p_fraction,
           request.q_scale*q_fraction,
           vmin, vmax
end

_positive_numeric_smooth(
    policy::WorstPhaseVoltVarWatt, u1, magnitudes, request) =
    _worst_phase_numeric_smooth(policy, magnitudes, request)
_positive_numeric_smooth(
    policy::AverageVoltageVoltVarWatt, u1, magnitudes, request) =
    _average_voltage_numeric_smooth(policy, magnitudes, request)
_positive_numeric_smooth(
    policy::PositiveSequenceVoltVarWatt, u1, magnitudes, request) =
    _positive_sequence_numeric_smooth(policy, u1, magnitudes, request)

function _unbalance_numeric_smooth(::NoUnbalanceControl, u1, u2, i1)
    return 0.0im, 0.0im, 0.0im, 0.0
end


function _unbalance_numeric_smooth(policy::NegativeSequenceAdmittanceDroop,
                                   u1, u2, i1)
    denominator = abs2(u1) + policy.voltage_floor^2
    epsilon = _unbalance_norm_epsilon(policy)
    eta = magnitude_value((real(u2),imag(u2)), MagnitudeApproximation(epsilon;unit=:V)) / sqrt(denominator)
    gain = _pwl_numeric_smooth(policy.gain, eta)
    i2v = -gain * cis(-policy.impedance_angle) * u2
    i2r = -(u2 * conj(u1) / denominator) * i1
    blend = policy.ripple_blend
    return i2v, i2r, (1-blend)*i2v + blend*i2r, eta
end

function _limit_positive_power_exact(p, q, smax, priority, headroom_fraction)
    raw_magnitude = hypot(p, q)
    if priority === :proportional
        scale = raw_magnitude > smax ? smax/raw_magnitude : 1.0
        return scale*p, scale*q, scale
    elseif priority === :watt
        p_limited = min(p, (1-headroom_fraction)*smax)
        q_capacity = sqrt(max(smax^2-p_limited^2, 0.0))
        q_limited = clamp(q, -q_capacity, q_capacity)
    else
        priority_limit = (1-headroom_fraction)*smax
        q_limited = clamp(q, -priority_limit, priority_limit)
        p_capacity = sqrt(max(smax^2-q_limited^2, 0.0))
        p_limited = min(p, p_capacity)
    end
    scale = iszero(raw_magnitude) ? 1.0 :
        hypot(p_limited, q_limited)/raw_magnitude
    return p_limited, q_limited, scale
end

function _limit_positive_power_numeric_smooth(
        p, q, smax, epsilon, priority, headroom_fraction)
    raw_magnitude = magnitude_value((p,q), MagnitudeApproximation(epsilon/4;direction=:upper,unit=:VA))
    if priority === :proportional
        scale = smax/_smooth_max(smax, raw_magnitude, epsilon)
        return scale*p, scale*q, scale
    elseif priority === :watt
        p_limited = _smooth_min(
            p, (1-headroom_fraction)*smax, epsilon)
        q_capacity = sqrt(max(smax^2-p_limited^2, 0.0))
        q_limited = _smooth_symmetric_clip(
            q, q_capacity, epsilon)
    else
        priority_limit = (1-headroom_fraction)*smax
        q_limited = _smooth_symmetric_clip(
            q, priority_limit, epsilon)
        p_capacity = sqrt(max(smax^2-q_limited^2, 0.0))
        p_limited = _smooth_min(p, p_capacity, epsilon)
    end
    scale = magnitude_value((p_limited,q_limited), MagnitudeApproximation(epsilon/4;direction=:upper,unit=:VA)) /
        _smooth_max(raw_magnitude, epsilon, epsilon)
    return p_limited, q_limited, scale
end


# ── Target-current limit: common scale or sequence priority ──────────────────
# Each method returns the limited positive- and negative-sequence currents and
# the scale applied to the positive-sequence (power) request.

function _target_limit_exact(::CommonScaleLimiter, i1, i2, imax)
    peak = maximum(abs, _phase_from_sequences(i1, i2))
    scale = peak > imax ? imax/peak : 1.0
    return scale*i1, scale*i2, scale
end

# Largest t in [0, 1] with |a + t b| <= limit, given |a| <= limit. The
# rationalised root avoids dividing by |b|^2, which vanishes at balance.
function _priority_fill_exact(a, b, limit)
    headroom = limit^2 - abs2(a)
    headroom <= 0 && return 0.0
    c = real(a*conj(b))
    denominator = c + sqrt(c^2 + abs2(b)*headroom)
    return denominator <= headroom ? 1.0 : headroom/denominator
end

# Reserved and other per-phase contributions for a sequence-priority limiter.
function _priority_split(limiter::SequencePriorityLimiter, i1, i2)
    power = limiter.priority === :power
    reserved, other = power ? (i1, i2) : (i2, i1)
    phase_of(z, reserved_side) = (power == reserved_side) ?
        _phase_from_sequences(z, zero(z)) : _phase_from_sequences(zero(z), z)
    return power, reserved, other, phase_of
end

function _target_limit_exact(limiter::SequencePriorityLimiter, i1, i2, imax)
    power, reserved, other, phase_of = _priority_split(limiter, i1, i2)
    reserve_limit = (1 - limiter.priority_headroom_fraction)*imax
    magnitude = abs(reserved)
    s = magnitude > reserve_limit ? reserve_limit/magnitude : 1.0
    reserved_phase = phase_of(s*reserved, true)
    other_phase = phase_of(other, false)
    t = minimum(_priority_fill_exact(reserved_phase[k], other_phase[k], imax)
                for k in 1:3)
    return power ? (s*i1, t*i2, s) : (t*i1, s*i2, t)
end

function _target_limit_numeric_smooth(::CommonScaleLimiter, i1, i2, imax, ieps)
    imags = [magnitude_value((real(i),imag(i)),
                 MagnitudeApproximation(ieps/4;direction=:upper,unit=:A))
             for i in _phase_from_sequences(i1, i2)]
    denominator = foldl((a, b) -> _smooth_max(a, b, ieps), imags; init=imax)
    scale = imax/denominator
    return scale*i1, scale*i2, scale
end

# Smooth counterpart of `_priority_fill_exact`. The root is overestimated by at
# most width/4 and the selector denominator never underestimates, so the
# smooth fill never exceeds the exact one.
function _priority_fill_numeric_smooth(a, b, limit, width)
    headroom = limit^2 - abs2(a)
    c = real(a*conj(b))
    denominator = c + sqrt(c^2 + abs2(b)*headroom + (width/4)^2)
    return headroom/_smooth_max(headroom, denominator, width)
end

function _target_limit_numeric_smooth(
        limiter::SequencePriorityLimiter, i1, i2, imax, ieps)
    power, reserved, other, phase_of = _priority_split(limiter, i1, i2)
    reserve_limit = (1 - limiter.priority_headroom_fraction)*imax
    magnitude = magnitude_value((real(reserved), imag(reserved)),
        MagnitudeApproximation(ieps/4;direction=:upper,unit=:A))
    s = reserve_limit/_smooth_max(reserve_limit, magnitude, ieps)
    reserved_phase = phase_of(s*reserved, true)
    other_phase = phase_of(other, false)
    t = 1.0
    for k in 1:3
        fill = _priority_fill_numeric_smooth(
            reserved_phase[k], other_phase[k], imax, ieps*imax)
        t = selector_value(t, fill, AlgebraicFormulation(ieps/imax);
                           kind=:nonnegative_min)
    end
    return power ? (s*i1, t*i2, s) : (t*i1, s*i2, t)
end

"""
    evaluate_smooth(controller, measurement, request, ratings;
                    dc_power_offset=0)

Numerically evaluate the same differentiable computation graph stamped by
[`stamp_smooth_control!`](@ref). This is intended for inexpensive SI-valued
extraction and comparison with [`evaluate_exact`](@ref); it does not solve an
optimization problem. `dc_power_offset` has the meaning documented for
[`evaluate_exact`](@ref).
"""
function evaluate_smooth(controller::SequenceController,
                         measurement::InverterControlMeasurement,
                         request::InverterControlRequest,
                         ratings::InverterControlRatings;
                         dc_power_offset::Real=0.0)
    phase_voltage = measurement.phase_voltage
    u0, u1, u2 = _phasor_sequences(phase_voltage)
    magnitudes = abs.(phase_voltage)
    p_fraction, q_raw, vmin, vmax = _positive_numeric_smooth(
        controller.positive, u1, magnitudes, request)
    power_epsilon = _power_epsilon(controller.limiter, ratings)
    offset = _validated_dc_power_offset(dc_power_offset)
    p_raw = _active_power_numeric_smooth(
        controller.positive, request, p_fraction, offset, power_epsilon)
    # The loss import (negative AC-available power) is a plant measurement that
    # no capability limiter may scale; only the service part is limited.
    p_import = _smooth_negative(request.p_available - offset,
                                _IMPORT_WIDTH_FRACTION*ratings.s_max)

    p, q, power_scale = _limit_positive_power_numeric_smooth(
        p_raw - p_import, q_raw, ratings.s_max, power_epsilon,
        controller.limiter.pq_priority,
        controller.limiter.priority_headroom_fraction)

    floor = controller.power_voltage_floor
    denominator = 3(abs2(u1) + floor^2)
    i1_import = _loss_import_current(p_import, u1)
    i1_request = conj(complex(p, q)) * u1 / denominator
    i2v, i2r, i2_request, eta = _unbalance_numeric_smooth(
        controller.unbalance, u1, u2, i1_request)
    i1, i2, current_scale = if ratings.i_max === nothing
        # Omission bypasses the whole current limiter, including its numerical
        # norms. An unused current scale must not affect this standalone law.
        (i1_request, i2_request, 1.0)
    else
        ieps = _current_epsilon(controller.limiter, ratings)
        import_magnitude = magnitude_value((real(i1_import), imag(i1_import)),
            MagnitudeApproximation(ieps/4;direction=:upper,unit=:A))
        _target_limit_numeric_smooth(controller.limiter, i1_request, i2_request,
            max(ratings.i_max - import_magnitude, 0.0), ieps)
    end
    i1 += i1_import
    p += p_import
    phase_current = _phase_from_sequences(i1, i2)
    sequence_power = 3u1*conj(i1)
    total_power = 3(u1*conj(i1) + u2*conj(i2))
    ripple = 3(u1*i2 + u2*i1)
    return InverterControlResult(
        phase_voltage, (u0, u1, u2), vmin, vmax, eta,
        p, q, power_scale, i1_request, i2v, i2r, i2_request,
        current_scale, i1, i2, phase_current, sequence_power,
        total_power, ripple)
end

function _unbalance_exact(policy::NegativeSequenceAdmittanceDroop,
                          u1, u2, i1)
    denom = abs2(u1) + policy.voltage_floor^2
    eta = abs(u2) / sqrt(denom)
    gain = _pwl_exact(policy.gain, eta)
    i2v = -gain * cis(-policy.impedance_angle) * u2
    i2r = -(u2 * conj(u1) / denom) * i1
    blend = policy.ripple_blend
    return i2v, i2r, (1-blend)*i2v + blend*i2r, eta
end

"""
    evaluate_exact(controller, measurement, request, ratings;
                   dc_power_offset=0)

Evaluate the exact standalone local controller without JuMP. This is an
idealised reference law, not validated manufacturer firmware. Composed PCC
control additionally requires plant measurements and uses terminal allocation;
`evaluate_exact` alone does not include that allocation. It uses only local RMS
phasors and fixed controller/rating data.

The positive-sequence active-power command never exceeds the AC-available
power `p_available - dc_power_offset` (W). The offset is the DC power drawn
beyond the commanded positive-sequence power, i.e. converter, filter and
capacitor losses plus negative-sequence active power; see
[`dc_power_offset`](@ref). Its default of zero describes a lossless plant. When
the offset exceeds the available power the command becomes an import that
covers exactly the shortfall; the Volt-watt curve does not curtail that import.
The loss import uses the physical voltage denominator without
`power_voltage_floor`, which continues to regularize only the service command.
A nonzero loss import requires nonzero positive-sequence voltage.
"""
function evaluate_exact(controller::SequenceController,
                        measurement::InverterControlMeasurement,
                        request::InverterControlRequest,
                        ratings::InverterControlRatings;
                        dc_power_offset::Real=0.0)
    phase_voltage = measurement.phase_voltage
    u0, u1, u2 = _phasor_sequences(phase_voltage)
    magnitudes = abs.(phase_voltage)
    p_fraction, q_raw, vmin, vmax = _positive_exact(
        controller.positive, u1, magnitudes, request)
    offset = _validated_dc_power_offset(dc_power_offset)
    p_raw = _active_power_exact(controller.positive, request, p_fraction, offset)
    # The loss import is never scaled by a capability limiter; see
    # `_loss_import_current`.
    p_import = min(request.p_available - offset, 0.0)

    p, q, power_scale = _limit_positive_power_exact(
        p_raw - p_import, q_raw, ratings.s_max, controller.limiter.pq_priority,
        controller.limiter.priority_headroom_fraction)

    floor = controller.power_voltage_floor
    denominator = 3(abs2(u1) + floor^2)
    i1_import = _loss_import_current(p_import, u1)
    i1_request = conj(complex(p, q)) * u1 / denominator
    i2v, i2r, i2_request, eta = _unbalance_exact(
        controller.unbalance, u1, u2, i1_request)
    i1, i2, current_scale = ratings.i_max === nothing ?
        (i1_request, i2_request, 1.0) : _target_limit_exact(
            controller.limiter, i1_request, i2_request,
            max(ratings.i_max - abs(i1_import), 0.0))
    i1 += i1_import
    p += p_import
    phase_current = _phase_from_sequences(i1, i2)
    sequence_power = 3u1*conj(i1)
    total_power = 3(u1*conj(i1) + u2*conj(i2))
    ripple = 3(u1*i2 + u2*i1)
    return InverterControlResult(
        phase_voltage, (u0, u1, u2), vmin, vmax, eta,
        p, q, power_scale, i1_request, i2v, i2r, i2_request,
        current_scale, i1, i2, phase_current, sequence_power,
        total_power, ripple)
end

"""
    ControlledDevice(device, controller)

Typed composition of a physical inverter plant and a local control law. The
first supported plant is [`AdvancedInverter`](@ref).
"""
struct ControlledDevice{D<:AbstractDevice,C<:AbstractInverterControlLaw} <:
       AbstractDevice
    device::D
    controller::C
end

device_id(device::ControlledDevice) = device_id(device.device)
"""Return the physical [`AdvancedInverter`](@ref) owned by a control wrapper."""
inverter_spec(device::ControlledDevice{<:AdvancedInverter}) = device.device

"""Return stamped advanced-inverter handles through a control wrapper."""
inverter_handles(::ControlledDevice{<:AdvancedInverter},
                 handles::_InvHandles) = handles

function validate_device(controlled::ControlledDevice{<:AdvancedInverter}, nets=();
                         periods::Int=length(nets))
    inv = controlled.device
    validate_device(inv, nets; periods=periods)
    inv.topology == :THREE_LEG || throw(ArgumentError(
        "the initial SequenceController implementation requires topology=:THREE_LEG"))
    length(inv.phase_terminals) == 3 || throw(ArgumentError(
        "a SequenceController requires exactly three ordered phase terminals"))
    reference = sensing_terminal(controlled.controller, inv)
    if reference !== nothing
        reference in inv.phase_terminals && throw(ArgumentError(
            "sensing reference '$reference' must not be a phase terminal"))
        for net in nets
            bus = get(get(net, "bus", Dict()), inv.bus, nothing)
            bus === nothing && continue
            reference in String.(get(bus, "terminal_names", String[])) ||
                throw(ArgumentError("sensing reference '$reference' is not a " *
                                    "terminal of bus '$(inv.bus)'"))
        end
    end
    InverterControlRatings(inv)
    return controlled
end

# Thin controller adapters preserve existing widths and operation ordering. The
# shared layer owns the formulas and contracts for both numeric and JuMP paths.
_smooth_max(a, b, epsilon) = selector_value(a,b,AlgebraicFormulation(epsilon);kind=:max)
_smooth_min(a, b, epsilon) = selector_value(a,b,AlgebraicFormulation(epsilon);kind=:min)
_smooth_positive(a, epsilon) = selector_value(a,0.,AlgebraicFormulation(epsilon);kind=:max)
_smooth_negative(a, epsilon) = selector_value(a,0.,AlgebraicFormulation(epsilon);kind=:min)
_smooth_symmetric_clip(a, limit, epsilon) = symmetric_clip_value(a,limit,AlgebraicFormulation(epsilon))

# Cut repeated nonlinear subexpressions without squaring the auxiliary: the
# defining row has derivative 1 with respect to its normalized output, even
# when the physical quantity is zero. This also avoids exponential expression
# expansion when a scale is reused in successive capability checks.
function _control_expression_start(expression,fallback)
    value=try
        JuMP.value(v->something(JuMP.start_value(v),0.),expression)
    catch
        fallback
    end
    isfinite(value) ? Float64(value) : Float64(fallback)
end

function _defined_control_expression!(m, expression; scale=1.0, start=scale,initialize::Bool=false)
    expression isa Real && return expression
    initial=initialize ? _control_expression_start(expression,start) : start
    output = JuMP.@variable(m, start=Float64(initial/scale))
    JuMP.@constraint(m, output == expression/scale)
    return scale*output
end

function _control_upper_magnitude!(m, components, epsilon; scale, start=scale)
    expression = magnitude_expression(m,components,MagnitudeApproximation(epsilon;direction=:upper))
    return _defined_control_expression!(m, expression;
        scale=scale, start=start)
end

# Preserve zero at balanced U2. The eta error is at most one tenth of the
# admittance curve's declared input smoothing width, even at the voltage floor.
_unbalance_norm_epsilon(policy::NegativeSequenceAdmittanceDroop) =
    0.1 * policy.gain.smoothing_epsilon * policy.voltage_floor

function _implicit_sqrt!(m, radicand; start::Real=1.0, scale::Real=start)
    _is_identically_zero(radicand) && return 0.0
    initial = max(Float64(start), 0.0)
    normalization = max(abs(Float64(scale)), eps(Float64))
    root = JuMP.@variable(m, lower_bound=0.0, start=initial)
    JuMP.@constraint(
        m, (root/normalization)^2 == radicand/normalization^2)
    return root
end

function _smooth_max_expression!(m, a, b, epsilon; start::Real=1.0)
    return selector_expression(m,a,b,AlgebraicFormulation(epsilon);kind=:max)
end

function _smooth_min_expression!(m, a, b, epsilon; start::Real=1.0)
    return selector_expression(m,a,b,AlgebraicFormulation(epsilon);kind=:min)
end

function _smooth_symmetric_clip_expression!(
        m, value, limit, epsilon; start::Real=1.0)
    return symmetric_clip_expression(m,value,limit,AlgebraicFormulation(epsilon))
end

function _smooth_positive_expression!(m, a, epsilon; start::Real=epsilon)
    return selector_expression(m,a,0.,AlgebraicFormulation(epsilon);kind=:max)
end

function _smooth_negative_expression!(m, a, epsilon; start::Real=epsilon)
    return selector_expression(m,a,0.,AlgebraicFormulation(epsilon);kind=:min)
end

function _smooth_dominant_expression!(
        m, low, high, policy::WorstPhaseVoltVarWatt)
    positive_scale, negative_scale = _volt_var_branch_scales(policy)
    low_severity = low/positive_scale
    high_severity = -high/negative_scale
    difference = low_severity - high_severity
    epsilon = policy.conflict_epsilon
    weaker = selector_expression(m, low_severity, high_severity,
        AlgebraicFormulation(epsilon); kind=:nonnegative_min)
    rho = weaker/(weaker + epsilon)
    root = magnitude_expression(m, (difference, epsilon*rho),
        MagnitudeApproximation(_DOMINANT_ROOT_FLOOR*epsilon;direction=:upper))
    weight = (1 + difference/root)/2
    normalized_command = weight*low_severity - (1-weight)*high_severity
    selected_scale = weight*positive_scale + (1-weight)*negative_scale
    return normalized_command*selected_scale
end

function _pwl_smooth(ctx, law::PiecewiseLinearLaw, input, input_scale)
    smooth_pwl_expression(ctx,law.curve,input,law.formulation;input_scale)
end

function _sequence_pair(values_re, values_im)
    return _sequence_components(values_re, values_im)
end

_cmul(ar, ai, br, bi) = (ar*br - ai*bi, ar*bi + ai*br)

function _phase_pairs(i1, i2)
    i1r, i1i = i1; i2r, i2i = i2
    h = _HALF_SQRT3
    return ((i1r+i2r, i1i+i2i),
            (-0.5i1r + h*i1i - 0.5i2r - h*i2i,
             -h*i1r - 0.5i1i + h*i2r - 0.5i2i),
            (-0.5i1r - h*i1i - 0.5i2r + h*i2i,
              h*i1r - 0.5i1i - h*i2r - 0.5i2i))
end

struct _ControlHandles
    phase_voltage
    voltage_sequence
    voltage_min
    voltage_max
    eta
    p_request
    q_request
    power_scale
    i1_request
    i2_voltage
    i2_ripple
    i2_request
    current_scale
    i1
    i2
    phase_current
    sequence_power
    total_power
    ripple_power
    sb::Float64
    vb::Float64
    ib::Float64
    controller::SequenceController
    request::InverterControlRequest
    ratings::InverterControlRatings
end

_policy_laws(policy::WorstPhaseVoltVarWatt) =
    (policy.volt_watt, policy.volt_var)
_policy_laws(policy::AverageVoltageVoltVarWatt) =
    (policy.volt_watt, policy.volt_var)
_policy_laws(policy::PositiveSequenceVoltVarWatt) =
    (policy.volt_watt, policy.volt_var)

function _control_voltage_start(policy::AbstractPositiveSequencePolicy, vb)
    voltage_points = Float64[]
    for law in _policy_laws(policy)
        law === nothing || append!(voltage_points, law.breakpoints)
    end
    # A curve-free policy starts at the local nominal voltage, represented by
    # one per unit. A fixed 230 V anchor would mis-scale other voltage levels.
    # Configured curves supply their own physical operating-voltage anchor.
    return isempty(voltage_points) ? 1.0 :
        (minimum(voltage_points) + maximum(voltage_points))/(2vb)
end

function _smooth_extrema_expression!(
        m, magnitudes, epsilon; voltage_start)
    spread_start = max(0.05voltage_start, epsilon)
    vmin12 = _smooth_min_expression!(
        m, magnitudes[1], magnitudes[2], epsilon; start=spread_start)
    vmax12 = _smooth_max_expression!(
        m, magnitudes[1], magnitudes[2], epsilon; start=spread_start)
    vmin = _smooth_min_expression!(
        m, vmin12, magnitudes[3], epsilon; start=spread_start)
    vmax = _smooth_max_expression!(
        m, vmax12, magnitudes[3], epsilon; start=spread_start)
    return vmin, vmax
end

# True when a stamped offset component is provably zero at every feasible point:
# a literal zero, or an expression whose constant and every coefficient are zero.
# Zero coefficients survive JuMP arithmetic (`variable*0.0` keeps its term), so a
# filter without an explicit LCL midpoint reaches the capability allocator as an
# identically-zero AffExpr rather than as a number.
_is_identically_zero(x::Real) = iszero(x)
_is_identically_zero(x::JuMP.GenericAffExpr) = iszero(x)
_is_identically_zero(x::JuMP.GenericQuadExpr) = iszero(x)
_is_identically_zero(::Any) = false

function _safe_direction_scale_implicit!(
        m, offset, direction, limit, epsilon; magnitude_start, scale)
    offset_magnitude = all(_is_identically_zero, offset) ? 0.0 :
        _control_upper_magnitude!(m, offset, epsilon/4;
            scale=scale, start=magnitude_start)
    direction_magnitude = _control_upper_magnitude!(m, direction, epsilon/4;
        scale=scale, start=magnitude_start)
    # Exact zeros need no auxiliary norm. Nonzero offsets use an upper norm,
    # so the smoothing cannot create headroom by underestimating the offset.
    # The positive headroom approximation below can exceed max(headroom, 0)
    # by epsilon/2; physical squared capability constraints remain exact.
    headroom = limit - offset_magnitude
    available = all(_is_identically_zero, offset) ? headroom :
        selector_expression(m,headroom,0.,AlgebraicFormulation(epsilon);kind=:max)
    denominator = _smooth_max_expression!(
        m, available, direction_magnitude, epsilon;
        start=max(Float64(limit), epsilon))
    return available / denominator
end

function _limit_positive_power_smooth!(
        m, p_raw, q_raw, smax, epsilon, priority, headroom_fraction)
    raw_magnitude = _control_upper_magnitude!(m, (p_raw,q_raw), epsilon/4;
        scale=smax)
    if priority === :proportional
        denominator = _smooth_max_expression!(
            m, smax, raw_magnitude, epsilon; start=smax)
        scale = smax/denominator
        return scale*p_raw, scale*q_raw, scale
    elseif priority === :watt
        priority_limit = (1-headroom_fraction)*smax
        p_limited = _smooth_min_expression!(
            m, p_raw, priority_limit, epsilon; start=priority_limit)
        capacity_start = smax*sqrt(
            2headroom_fraction-headroom_fraction^2)
        q_capacity = _implicit_sqrt!(
            m, smax^2-p_limited^2;
            start=capacity_start, scale=capacity_start)
        q_limited = _smooth_symmetric_clip_expression!(
            m, q_raw, q_capacity, epsilon; start=smax)
    else
        priority_limit = (1-headroom_fraction)*smax
        q_limited = _smooth_symmetric_clip_expression!(
            m, q_raw, priority_limit, epsilon; start=priority_limit)
        capacity_start = smax*sqrt(
            2headroom_fraction-headroom_fraction^2)
        p_capacity = _implicit_sqrt!(
            m, smax^2-q_limited^2;
            start=capacity_start, scale=capacity_start)
        p_limited = _smooth_min_expression!(
            m, p_raw, p_capacity, epsilon; start=smax)
    end
    limited_magnitude = _control_upper_magnitude!(m, (p_limited,q_limited), epsilon/4; scale=smax)
    raw_denominator = _smooth_max_expression!(
        m, raw_magnitude, epsilon, epsilon; start=smax)
    scale = limited_magnitude / raw_denominator
    return p_limited, q_limited, scale
end

function _combine_safe_scale_implicit!(m, scale, candidate, epsilon;initialize::Bool=false)
    # For nonnegative inputs this stays in [0, min(scale, candidate)], including
    # at zero. The ordinary smooth minimum can be negative there. Its deficit
    # from the hard minimum is <= epsilon/2; epsilon is dimensionless.
    return _defined_control_expression!(m,
        selector_expression(m,scale,candidate,AlgebraicFormulation(epsilon);kind=:nonnegative_min);
        initialize=initialize)
end

function _worst_phase_smooth(ctx, policy::WorstPhaseVoltVarWatt,
                             magnitudes, request, sb, vb)
    m = _opf_model(ctx)
    eps_v = policy.extrema_epsilon / vb
    voltage_start = _control_voltage_start(policy, vb)
    vmin, vmax = _smooth_extrema_expression!(
        m, magnitudes, eps_v; voltage_start=voltage_start)
    p_fraction = policy.volt_watt === nothing ? 1.0 :
        _pwl_smooth(ctx, policy.volt_watt, vmax, vb)
    q_fraction = if policy.volt_var === nothing
        0.0
    else
        qlo = _pwl_smooth(ctx, _volt_var_branch_law(policy.volt_var, 1), vmin, vb)
        qhi = _pwl_smooth(ctx, _volt_var_branch_law(policy.volt_var, -1), vmax, vb)
        policy.conflict_policy === :low_voltage ? qlo :
        policy.conflict_policy === :high_voltage ? qhi :
        policy.conflict_policy === :dominant ? _smooth_dominant_expression!(
            m, qlo, qhi, policy) : qlo + qhi
    end
    return p_fraction,
           request.q_scale/sb*q_fraction, vmin, vmax
end


function _average_voltage_smooth(
        ctx, policy::AverageVoltageVoltVarWatt,
        magnitudes, u1, request, sb, vb)
    voltage = sum(magnitudes)/3
    m = _opf_model(ctx)
    voltage_start = _control_voltage_start(policy, vb)
    vmin, vmax = _smooth_extrema_expression!(
        m, magnitudes, policy.extrema_epsilon/vb;
        voltage_start=voltage_start)
    p_fraction = policy.volt_watt === nothing ? 1.0 :
        _pwl_smooth(ctx, policy.volt_watt, voltage, vb)
    q_fraction = policy.volt_var === nothing ? 0.0 :
        _pwl_smooth(ctx, policy.volt_var, voltage, vb)
    return p_fraction,
           request.q_scale/sb*q_fraction, vmin, vmax
end


function _positive_sequence_smooth(
        ctx, policy::PositiveSequenceVoltVarWatt,
        magnitudes, u1, request, sb, vb)
    m = _opf_model(ctx)
    voltage_start = _control_voltage_start(policy, vb)
    voltage = _implicit_sqrt!(
        m, u1[1]^2 + u1[2]^2;
        start=voltage_start, scale=voltage_start)
    eps_v = policy.guard_epsilon/vb
    vmin, vmax = _smooth_extrema_expression!(
        m, magnitudes, eps_v; voltage_start=voltage_start)
    watt_voltage = policy.worst_phase_watt_guard ? vmax : voltage
    p_fraction = policy.volt_watt === nothing ? 1.0 :
        _pwl_smooth(ctx, policy.volt_watt, watt_voltage, vb)
    q_fraction = policy.volt_var === nothing ? 0.0 :
        _pwl_smooth(ctx, policy.volt_var, voltage, vb)
    return p_fraction,
           request.q_scale/sb*q_fraction, vmin, vmax
end


_positive_smooth(ctx, policy::WorstPhaseVoltVarWatt,
                 magnitudes, u1, request, sb, vb) =
    _worst_phase_smooth(ctx, policy, magnitudes, request, sb, vb)
_positive_smooth(ctx, policy::AverageVoltageVoltVarWatt,
                 magnitudes, u1, request, sb, vb) =
    _average_voltage_smooth(ctx, policy, magnitudes, u1, request, sb, vb)
_positive_smooth(ctx, policy::PositiveSequenceVoltVarWatt,
                 magnitudes, u1, request, sb, vb) =
    _positive_sequence_smooth(ctx, policy, magnitudes, u1, request, sb, vb)

function _unbalance_smooth(
        ctx, ::NoUnbalanceControl, u1, u2, i1, vb, ib, voltage_start)
    zero_pair = (0.0, 0.0)
    return zero_pair, zero_pair, zero_pair, 0.0
end

function _unbalance_smooth(ctx, policy::NegativeSequenceAdmittanceDroop,
                           u1, u2, i1, vb, ib, voltage_start)
    u1r, u1i = u1; u2r, u2i = u2
    m = _opf_model(ctx)
    floor = policy.voltage_floor / vb
    denom = u1r^2 + u1i^2 + floor^2
    u2mag = magnitude_expression(ctx,(u2r,u2i),
        MagnitudeApproximation(_unbalance_norm_epsilon(policy);unit=:V,scale=policy.voltage_floor);
        component_scale=vb,output_scale=vb,name="controller_negative_sequence",
        eps_rel=_unbalance_norm_epsilon(policy)/policy.voltage_floor)
    u1denom = sqrt(denom)
    eta = u2mag / u1denom
    gain = _pwl_smooth(ctx, policy.gain, eta, 1.0) * vb / ib
    c = cos(policy.impedance_angle); s = sin(policy.impedance_angle)
    rotated = _cmul(c, -s, u2r, u2i)
    i2v = (-gain*rotated[1], -gain*rotated[2])
    ratio = _cmul(u2r, u2i, u1r, -u1i)
    ratio = (ratio[1]/denom, ratio[2]/denom)
    product = _cmul(ratio[1], ratio[2], i1[1], i1[2])
    i2r = (-product[1], -product[2])
    blend = policy.ripple_blend
    i2 = iszero(blend) ? i2v : blend == 1 ? i2r :
        ((1-blend)*i2v[1] + blend*i2r[1], (1-blend)*i2v[2] + blend*i2r[2])
    return i2v, i2r, i2, eta
end

_scale_pair(scale, pair) = (scale*pair[1], scale*pair[2])

# `imax` is the numeric rating used for scaling and start values; `limit` is
# the (possibly expression-valued) headroom left after any unscaled offset.
function _target_limit_smooth!(m, ::CommonScaleLimiter, i1, i2, imax, ieps;
                               limit=imax)
    imags = [_control_upper_magnitude!(m, pair, ieps/4;
                scale=imax, start=0.5imax)
        for pair in _phase_pairs(i1, i2)]
    denominator = limit
    for imag in imags
        denominator = _smooth_max_expression!(
            m, denominator, imag, ieps; start=imax)
    end
    scale = limit / denominator
    return _scale_pair(scale, i1), _scale_pair(scale, i2), scale
end

# JuMP counterpart of `_target_limit_numeric_smooth` for sequence priority.
function _target_limit_smooth!(
        m, limiter::SequencePriorityLimiter, i1, i2, imax, ieps; limit=imax)
    power = limiter.priority === :power
    reserved, other = power ? (i1, i2) : (i2, i1)
    zero_pair = (0.0, 0.0)
    phase_of(pair, reserved_side) = (power == reserved_side) ?
        _phase_pairs(pair, zero_pair) : _phase_pairs(zero_pair, pair)
    reserve_limit = (1 - limiter.priority_headroom_fraction)*limit
    magnitude = _control_upper_magnitude!(m, reserved, ieps/4;
        scale=imax, start=0.5imax)
    s = _defined_control_expression!(m,
        reserve_limit / _smooth_max_expression!(
            m, reserve_limit, magnitude, ieps; start=imax);
        scale=1.0, start=1.0)
    reserved_phase = phase_of(_scale_pair(s, reserved), true)
    other_phase = phase_of(other, false)
    width = ieps*imax
    t = 1.0
    for k in 1:3
        a = reserved_phase[k]
        b = other_phase[k]
        headroom = limit^2 - (a[1]^2 + a[2]^2)
        c = a[1]*b[1] + a[2]*b[2]
        root = _implicit_sqrt!(
            m, c^2 + (b[1]^2 + b[2]^2)*headroom + (width/4)^2;
            start=0.1imax^2, scale=imax^2)
        fill = headroom / _smooth_max_expression!(
            m, headroom, c + root, width; start=imax^2)
        t = _combine_safe_scale_implicit!(m, t, fill, ieps/imax)
    end
    return power ?
        (_scale_pair(s, i1), _scale_pair(t, i2), s) :
        (_scale_pair(t, i1), _scale_pair(s, i2), t)
end

# A voltage-ripple bound can already imply a looser thermal bound when no
# carrier allowance is declared. Avoid duplicating the same controller
# intersection; the plant still enforces both physical inequalities.
function _control_needs_thermal_backoff(inv)
    inv.i_cap_max === nothing && return false
    inv.dv2_max === nothing && return true
    (inv.i_sw > 0 || inv.pwm_current_factor > 0) && return true
    _,w2,_ = inv.cap_thermal_weights
    implied = sqrt(w2)*2*(2pi*inv.f)*_dc_link_capacitance(inv)*inv.dv2_max/sqrt(2)
    return implied > inv.i_cap_max
end

_control_has_carrier_budget(inv) = inv.cap_thermal_weights[3] > 0 &&
    (inv.i_sw > 0 || inv.pwm_current_factor > 0)

_control_has_sequence_limits(inv) =
    inv.i_positive_max !== nothing || inv.i_negative_max !== nothing

# The plant's sequence ratings refer to converter current, including mandatory
# loss import and the LCL shunt offset. Limit the independent sequence services
# before applying coupled phase-current/power/ripple protection. A common-scale
# policy retains its ray; a sequence-priority policy clips each sequence alone.
function _sequence_service_scales_smooth!(m,inv,limiter,offset,i1,i2,ib,ieps)
    _,o1,o2=_sequence_pair([x[1] for x in offset],[x[2] for x in offset])
    scales=map(((o1,i1,inv.i_positive_max),(o2,i2,inv.i_negative_max))) do (a,b,rating)
        rating === nothing && return 1.0
        limit=rating/ib
        _pcc_segment_smooth!(m,a,b,limit,ieps/limit)
    end
    if limiter isa CommonScaleLimiter
        width=ieps/maximum(x/ib for x in (inv.i_positive_max,inv.i_negative_max) if x!==nothing)
        t=_combine_safe_scale_implicit!(m,scales[1],scales[2],width)
        return t,t
    end
    return scales
end

function _sequence_service_scales_exact(inv,limiter,offset,i1,i2)
    _,o1,o2=_phasor_sequences(offset)
    s1=inv.i_positive_max===nothing ? 1. :
        _pcc_segment_exact(reim(o1),reim(i1),inv.i_positive_max,0.)
    s2=inv.i_negative_max===nothing ? 1. :
        _pcc_segment_exact(reim(o2),reim(i2),inv.i_negative_max,0.)
    return limiter isa CommonScaleLimiter ? (min(s1,s2),min(s1,s2)) : (s1,s2)
end

# Three-leg capacitor thermal geometry in amperes. The 2ω and declared carrier
# allowances occupy orthogonal RMS channels, exactly as in the physical plant.
# Retain the fixed carrier allowance in the anchor so no limiter scales it away.
function _control_capacitor_geometry(inv, voltage, offset, direction;
                                     current_scale=1.0, power_scale=1.0)
    _, w2, wsw = inv.cap_thermal_weights
    factor = sqrt(w2)*2*(2pi*inv.f)*_dc_link_capacitance(inv)*
             abs(_dc_ripple_factor(inv))/(sqrt(2)*inv.v_dc)*power_scale
    ripple(i) = (sum(voltage[k][1]*i[k][1]-voltage[k][2]*i[k][2] for k in 1:3),
                 sum(voltage[k][1]*i[k][2]+voltage[k][2]*i[k][1] for k in 1:3))
    carrier = sqrt(wsw)*inv.pwm_current_factor*current_scale
    a = iszero(factor) ? Any[0.,0.] : Any[factor*x for x in ripple(offset)]
    b = iszero(factor) ? Any[0.,0.] : Any[factor*x for x in ripple(direction)]
    if !iszero(carrier)
        append!(a, [carrier*offset[k][j] for k in 1:3 for j in 1:2])
        append!(b, [carrier*direction[k][j] for k in 1:3 for j in 1:2])
    end
    if !iszero(wsw*inv.i_sw)
        push!(a, sqrt(wsw)*inv.i_sw); push!(b, 0.0)
    end
    return (offset=a, direction=b)
end

# Plant-aware capability scale for one command direction. `converter_offset`
# and `grid_offset` are per-phase currents that the scale must not touch (LCL
# shunt current, loss import, and under sequence priority the reserved
# sequence). Returns a scale in [0, 1] for `direction`.
function _plant_capability_scale!(m, inverter::AdvancedInverter, handles,
        converter_offset, grid_offset, direction, ib, ieps, imax, smax, seps, sb)
    capability_scale = 1.0
    # Selector widths on scale factors are ratios of physical quantities, not
    # per-unit current or power values. They must not depend on s_base.
    scale_eps = ieps / imax
    if inverter.i_max !== nothing
        for k in 1:3
            reserve = inverter.pwm_ac_converter_reserve[k] / ib
            limit = sqrt(max((inverter.i_max/ib)^2 - reserve^2, 0.0))
            candidate = _safe_direction_scale_implicit!(
                m, converter_offset[k], direction[k], limit, ieps;
                magnitude_start=max(0.25limit, ieps),
                scale=max(limit, ieps))
            capability_scale = _combine_safe_scale_implicit!(
                m, capability_scale, candidate, scale_eps)
        end
    end
    if inverter.i_grid_max !== nothing
        for k in 1:3
            reserve = inverter.pwm_ac_grid_reserve[k] / ib
            limit = sqrt(max((inverter.i_grid_max/ib)^2 - reserve^2, 0.0))
            candidate = _safe_direction_scale_implicit!(
                m, grid_offset[k], direction[k], limit, ieps;
                magnitude_start=max(0.25limit, ieps),
                scale=max(limit, ieps))
            capability_scale = _combine_safe_scale_implicit!(
                m, capability_scale, candidate, scale_eps)
        end
    end

    # PCC mode has its own terminal allocator; this is the legacy converter policy.
    power_offset = (0.0, 0.0)
    power_direction = (0.0, 0.0)
    for k in 1:3
        vo = (handles.vrint[k], handles.viint[k])
        io = converter_offset[k]
        so = _cmul(vo[1], vo[2], io[1], -io[2])
        sd = _cmul(vo[1], vo[2], direction[k][1], -direction[k][2])
        power_offset = (power_offset[1] + so[1], power_offset[2] + so[2])
        power_direction = (power_direction[1] + sd[1], power_direction[2] + sd[2])
    end
    power_candidate = _safe_direction_scale_implicit!(
        m, power_offset, power_direction, smax, seps;
        magnitude_start=max(0.25smax, seps), scale=smax)
    capability_scale = _combine_safe_scale_implicit!(
        m, capability_scale, power_candidate, seps/smax)
    if inverter.dv2_max !== nothing && !iszero(_dc_ripple_factor(inverter))
        ripple_offset = (0.0, 0.0)
        ripple_direction = (0.0, 0.0)
        for k in 1:3
            vo = (handles.vrint[k], handles.viint[k])
            ro = _cmul(
                vo[1], vo[2], converter_offset[k][1], converter_offset[k][2])
            rd = _cmul(
                vo[1], vo[2], direction[k][1],
                direction[k][2])
            ripple_offset = (
                ripple_offset[1] + ro[1], ripple_offset[2] + ro[2])
            ripple_direction = (
                ripple_direction[1] + rd[1], ripple_direction[2] + rd[2])
        end
        # |D| = |S̃|·|k|/V_dc with the line-frequency source factor k.
        ripple_limit = inverter.dv2_max*inverter.v_dc /
                       abs(_dc_ripple_factor(inverter)) / sb
        ripple_candidate = _safe_direction_scale_implicit!(
            m, ripple_offset, ripple_direction, ripple_limit, seps;
            magnitude_start=max(0.25ripple_limit, seps),
            scale=max(ripple_limit, seps))
        capability_scale = _combine_safe_scale_implicit!(
            m, capability_scale, ripple_candidate,
            seps/smax)
    end

    if _control_needs_thermal_backoff(inverter)
        voltage = ntuple(k -> (handles.vrint[k], handles.viint[k]), 3)
        geometry = _control_capacitor_geometry(inverter, voltage,
            converter_offset, direction; current_scale=ib, power_scale=sb)
        width = ieps*ib
        # Joint carrier/ripple budgets need the RMS sphere: adding orthogonal
        # channels as magnitudes would unnecessarily curtail reserved power.
        candidate = if _control_has_carrier_budget(inverter)
            _pcc_segment_smooth!(m, geometry.offset, geometry.direction,
                inverter.i_cap_max, width/inverter.i_cap_max)
        else
            # A pure 2ω current cap is the same protection geometry as dv2_max.
            # Reuse its conservative scale instead of adding a second quadratic
            # segment graph even when this extra protection is inactive.
            _safe_direction_scale_implicit!(m,geometry.offset,geometry.direction,
                inverter.i_cap_max,width;magnitude_start=inverter.i_cap_max/2,
                scale=inverter.i_cap_max)
        end
        capability_scale = _combine_safe_scale_implicit!(
            m, capability_scale, candidate, width/inverter.i_cap_max)
    end
    return capability_scale
end

"""
    stamp_smooth_control!(ctx, controller, request, inverter, handles)

Constrain an already-stamped [`AdvancedInverter`](@ref) to the smooth,
fixed-structure counterpart of [`evaluate_exact`](@ref). The voltage-curve law
uses local POC phasors referred to the plant's declared neutral (see
[`SequenceController`](@ref)) and commands the configured converter- or
grid-side phase currents.

In PCC mode the composed law interprets curve outputs as net terminal P/Q,
allocates watt/var/proportional priority against the actual complex power circle
and optional arm-current/ripple limits, then compensates the filter when
translating to converter current. It uses the PCC-terminal loss offset
`p_dc-p_poc`; the standalone evaluator does not perform this plant-aware stage.

In converter mode the subsequent capability backoff is deliberately wider than
[`evaluate_exact`](@ref): it also reads converter-terminal internal voltage and
physical POC voltage and both filter-arm currents so that a declared per-leg,
selected-location apparent-power, `dv2_max`, or capacitor thermal-current limit
saturates the command instead of making the controller equality infeasible.
[`solve_controlled_inverter`](@ref) applies the same backoff to the exact law at
the solved point, which is why the two commands are comparable.
The three-leg capacitor budget includes the source-dependent 2ω current,
frequency weights, fixed `i_sw` and current-dependent `pwm_current_factor`
allowances. It does not infer a thermal rating from capacitance. An infeasible
mandatory loss-import or fixed-ripple anchor still lies outside the controller domain.
"""
function stamp_smooth_control!(ctx, controller::SequenceController,
                               request::InverterControlRequest,
                               inverter::AdvancedInverter,
                               handles::_InvHandles)
    inverter.dc_energy_model===:linearized || throw(ArgumentError("nonlinear capacitor energy uses the voltage-aware allocator; implicit controller backoff is linearized"))
    inverter.topology == :THREE_LEG || throw(ArgumentError(
        "smooth SequenceController stamping currently supports THREE_LEG only"))
    if inverter.power_limit_location === :poc
        return _stamp_pcc_control!(ctx, controller, request, inverter, handles)
    end
    ratings = InverterControlRatings(inverter, controller.current_target)
    m = _opf_model(ctx)
    sb, vb, ib = handles.sb, handles.vb, handles.ib
    phase_voltage = ntuple(3) do k
        ph = inverter.phase_terminals[k]
        _dv(ctx, inverter.bus, ph, sensing_terminal(controller, inverter))
    end
    vre = [phase_voltage[k][1] for k in 1:3]
    vim = [phase_voltage[k][2] for k in 1:3]
    voltage_start = _control_voltage_start(controller.positive, vb)
    magnitudes = [
        _implicit_sqrt!(
            m, vre[k]^2 + vim[k]^2;
            start=voltage_start, scale=voltage_start) for k in 1:3]
    u0, u1, u2 = _sequence_pair(vre, vim)

    p_fraction, q_raw, vmin, vmax = _positive_smooth(
        ctx, controller.positive, magnitudes, u1, request, sb, vb)
    smax = ratings.s_max / sb
    if controller.positive isa WorstPhaseVoltVarWatt &&
            get(m.ext,:PowerOptLabCompactController,false)
        # Fleet export otherwise copies the conflict-selection tree into every
        # current and capability expression. One equality preserves the law.
        q_raw = _defined_control_expression!(m,q_raw;scale=smax,start=0.)
    end
    power_epsilon = _power_epsilon(controller.limiter, ratings)
    seps = power_epsilon / sb

    # DC availability: the plant may not draw more than p_available from the
    # DC source. The offset is the solved plant's DC power beyond the
    # positive-sequence power delivered at the current target (losses plus
    # negative-sequence active power), held as a local plant measurement in the
    # same way as the LCL shunt offset below.
    offset_re, offset_im = controller.current_target isa ConverterCurrentTarget ?
        (handles.cri, handles.cii) : (handles.gri, handles.gii)
    _, target_i1, target_i2 = _sequence_pair(collect(offset_re), collect(offset_im))
    offset = _defined_control_expression!(m,
        handles.p_dc - 3(u1[1]*target_i1[1] + u1[2]*target_i1[2]);
        scale=smax, start=0.0)
    available = request.p_available/sb - offset
    p_raw = _volt_watt_basis(controller.positive) === :available ?
        available - (1 - p_fraction)*_smooth_positive_expression!(
            m, available, seps; start=request.p_available/sb) :
        _smooth_min_expression!(
            m, _rated_power(request)/sb*p_fraction, available, seps;
            start=request.p_available/sb)
    # The loss import (negative AC-available power) is kept out of every
    # capability limiter, like the LCL shunt offset below: scaling it down would
    # make the DC source supply the remainder at zero irradiance.
    p_import = _defined_control_expression!(m, _smooth_negative_expression!(
        m, available, _IMPORT_WIDTH_FRACTION*smax; start=0.0);
        scale=smax, start=0.0)
    p_service, q, power_scale = _limit_positive_power_smooth!(
        m, p_raw - p_import, q_raw, smax, seps, controller.limiter.pq_priority,
        controller.limiter.priority_headroom_fraction)
    p = p_service + p_import

    floor = controller.power_voltage_floor / vb
    denominator = 3(u1[1]^2 + u1[2]^2 + floor^2)
    import_denominator = 3(u1[1]^2 + u1[2]^2)
    i1_import = (p_import*u1[1]/import_denominator,
                 p_import*u1[2]/import_denominator)
    i1_request = ((p_service*u1[1] + q*u1[2]) / denominator,
                  (p_service*u1[2] - q*u1[1]) / denominator)
    i2v, i2r, i2_request, eta = _unbalance_smooth(
        ctx, controller.unbalance, u1, u2, i1_request, vb, ib, voltage_start)
    ieps = _current_epsilon(controller.limiter, ratings) / ib
    imax = ratings.i_scale / ib
    i1_pre, i2_pre, target_scale = if ratings.i_max === nothing
        (i1_request, i2_request, 1.0)
    else
        import_magnitude = _control_upper_magnitude!(m, i1_import, ieps/4;
            scale=imax, start=ieps/4)
        target_limit = _smooth_positive_expression!(
            m, ratings.i_max/ib - import_magnitude, ieps; start=imax)
        _target_limit_smooth!(m, controller.limiter, i1_request, i2_request,
            imax, ieps; limit=target_limit)
    end
    phase_pre = _phase_pairs(i1_pre, i2_pre)
    import_phase = _phase_pairs(i1_import, (0.0, 0.0))

    # The current command is finally backed off against the physical currents at
    # both filter locations and apparent power at the selected boundary. For an LCL
    # filter, I_conv = I_grid + I_shunt. Holding the solved local shunt phasor
    # fixed makes both currents affine in one scalar command. The triangle-bound
    # allocator below is conservative, continuous, and fixed-structure; it
    # prevents a protection limit from turning ordinary saturation into an
    # infeasible controller equality.
    zero_pair = (0.0, 0.0)
    shunt = ntuple(k -> handles.cri[k] === handles.gri[k] ? zero_pair : (
        handles.cri[k] - handles.gri[k],
        handles.cii[k] - handles.gii[k]), 3)
    converter_offset = controller.current_target isa ConverterCurrentTarget ?
        import_phase :
        ntuple(k -> (shunt[k][1] + import_phase[k][1],
                     shunt[k][2] + import_phase[k][2]), 3)
    grid_offset = controller.current_target isa ConverterCurrentTarget ?
        ntuple(k -> (import_phase[k][1] - shunt[k][1],
                     import_phase[k][2] - shunt[k][2]), 3) :
        import_phase

    if _control_has_sequence_limits(inverter)
        sequence_s1,sequence_s2=_sequence_service_scales_smooth!(m,inverter,
            controller.limiter,converter_offset,i1_pre,i2_pre,ib,ieps)
        i1_pre=_scale_pair(sequence_s1,i1_pre)
        i2_pre=_scale_pair(sequence_s2,i2_pre)
        phase_pre=_phase_pairs(i1_pre,i2_pre)
        target_scale=sequence_s1*target_scale
    end

    plant_scale(offset_c, offset_g, dir) = _plant_capability_scale!(m, inverter,
        handles, offset_c, offset_g, dir, ib, ieps, imax, smax, seps, sb)
    add_phase(a, b) = ntuple(k -> (a[k][1] + b[k][1], a[k][2] + b[k][2]), 3)
    scale_phase(t, a) = ntuple(k -> (t*a[k][1], t*a[k][2]), 3)
    if controller.limiter isa SequencePriorityLimiter
        # The plant-aware protection honours the same priority: first scale only
        # the lower-priority sequence with the reserved one held as an offset,
        # then scale the combination only if the reserved sequence alone still
        # violates a limit.
        power = controller.limiter.priority === :power
        reserved = power ? _phase_pairs(i1_pre, (0.0, 0.0)) :
                           _phase_pairs((0.0, 0.0), i2_pre)
        other = power ? _phase_pairs((0.0, 0.0), i2_pre) :
                        _phase_pairs(i1_pre, (0.0, 0.0))
        thermal_reserved_scale = 1.0
        if _control_needs_thermal_backoff(inverter) && _control_has_carrier_budget(inverter)
            voltage = ntuple(k -> (handles.vrint[k],handles.viint[k]),3)
            geometry = _control_capacitor_geometry(inverter,voltage,
                converter_offset,reserved;current_scale=ib,power_scale=sb)
            thermal_reserved_scale = _pcc_segment_smooth!(m,geometry.offset,
                geometry.direction,inverter.i_cap_max,ieps*ib/inverter.i_cap_max)
            reserved = scale_phase(thermal_reserved_scale,reserved)
        end
        other_scale = plant_scale(add_phase(converter_offset, reserved),
            add_phase(grid_offset, reserved), other)
        capability_scale = plant_scale(converter_offset, grid_offset,
            add_phase(reserved, scale_phase(other_scale, other)))
        s1, s2 = power ? (capability_scale*thermal_reserved_scale, capability_scale*other_scale) :
                         (capability_scale*other_scale, capability_scale*thermal_reserved_scale)
    else
        capability_scale = plant_scale(converter_offset, grid_offset, phase_pre)
        s1 = s2 = capability_scale
    end

    current_scale = target_scale*s1
    i1 = (s1*i1_pre[1] + i1_import[1], s1*i1_pre[2] + i1_import[2])
    i2 = (s2*i2_pre[1], s2*i2_pre[2])
    phase_current = _phase_pairs(i1, i2)
    target_re, target_im = controller.current_target isa ConverterCurrentTarget ?
        (handles.cri, handles.cii) : (handles.gri, handles.gii)
    if controller.current_target isa ConverterCurrentTarget || !_lcl_active(inverter)
        # The three-leg plant already enforces I0=0 at this target. Six phase
        # equalities would repeat those two rows and make the Jacobian rank
        # deficient, especially at zero dispatch. Command only I1 and I2.
        for (target, command) in ((target_i1, i1), (target_i2, i2)), j in 1:2
            JuMP.@constraint(m, (target[j] - command[j])/(ratings.i_scale/ib) == 0)
        end
    else
        # An LCL shunt can carry zero sequence, so a grid-current target must
        # also enforce the controller's zero grid-current sum explicitly.
        target_i0,_,_=_sequence_pair(collect(target_re),collect(target_im))
        for (target,command) in ((target_i1,i1),(target_i2,i2)),j in 1:2
            JuMP.@constraint(m,(target[j]-command[j])/(ratings.i_scale/ib)==0)
        end
        for j in 1:2
            JuMP.@constraint(m,target_i0[j]/(ratings.i_scale/ib)==0)
        end
    end

    u1_conj_i1 = _cmul(u1[1], u1[2], i1[1], -i1[2])
    u2_conj_i2 = _cmul(u2[1], u2[2], i2[1], -i2[2])
    sequence_power = (3u1_conj_i1[1], 3u1_conj_i1[2])
    total_power = (3(u1_conj_i1[1] + u2_conj_i2[1]),
                   3(u1_conj_i1[2] + u2_conj_i2[2]))
    u1_i2 = _cmul(u1[1], u1[2], i2[1], i2[2])
    u2_i1 = _cmul(u2[1], u2[2], i1[1], i1[2])
    ripple = (3(u1_i2[1] + u2_i1[1]), 3(u1_i2[2] + u2_i1[2]))
    return _ControlHandles(
        phase_voltage, (u0, u1, u2), vmin, vmax, eta, p, q, power_scale,
        i1_request, i2v, i2r, i2_request, current_scale, i1, i2,
        phase_current, sequence_power, total_power, ripple, sb, vb, ib,
        controller, request, ratings)
end

struct _ControlledHandles
    plant::_InvHandles
    control::_ControlHandles
end

inverter_handles(::ControlledDevice{<:AdvancedInverter}, handles::_ControlledHandles) =
    handles.plant

function stamp_device!(ctx, controlled::ControlledDevice{<:AdvancedInverter};
                       request::InverterControlRequest)
    inverter = inverter_spec(controlled)
    # With four independent current commands, unused magnitude epigraphs add
    # free barrier directions at zero dispatch. Keep the legacy auxiliaries for
    # LCL grid targets, which also prescribe a separate zero-sequence channel.
    retain_epigraph = inverter.power_limit_location !== :poc &&
                      controlled.controller.current_target isa GridCurrentTarget &&
                      _lcl_active(inverter)
    plant = stamp_device!(ctx, inverter;
        retain_lossless_magnitude_epigraph=retain_epigraph)
    control = stamp_smooth_control!(ctx, controlled.controller, request,
                                    inverter,
                                    inverter_handles(controlled, plant))
    _ControlledHandles(plant, control)
end

function _extract_control(handles::_ControlHandles, status::SolveStatus)
    status.publishable || return InverterControlResult(
        ntuple(_ -> ComplexF64(NaN, NaN), 3),
        ntuple(_ -> ComplexF64(NaN, NaN), 3),
        NaN, NaN, NaN, NaN, NaN, NaN,
        ComplexF64(NaN, NaN), ComplexF64(NaN, NaN),
        ComplexF64(NaN, NaN), ComplexF64(NaN, NaN), NaN,
        ComplexF64(NaN, NaN), ComplexF64(NaN, NaN),
        ntuple(_ -> ComplexF64(NaN, NaN), 3),
        ComplexF64(NaN, NaN), ComplexF64(NaN, NaN),
        ComplexF64(NaN, NaN))
    scalar(x) = Float64(JuMP.value(x))
    voltage_pair(pair) = ComplexF64(
        scalar(pair[1])*handles.vb, scalar(pair[2])*handles.vb)
    current_pair(pair) = ComplexF64(
        scalar(pair[1])*handles.ib, scalar(pair[2])*handles.ib)
    power_pair(pair) = ComplexF64(
        scalar(pair[1])*handles.sb, scalar(pair[2])*handles.sb)
    phase_voltage = ntuple(k -> voltage_pair(handles.phase_voltage[k]), 3)
    voltage_sequence = ntuple(
        k -> voltage_pair(handles.voltage_sequence[k]), 3)
    phase_current = ntuple(k -> current_pair(handles.phase_current[k]), 3)
    return InverterControlResult(
        phase_voltage, voltage_sequence,
        scalar(handles.voltage_min)*handles.vb,
        scalar(handles.voltage_max)*handles.vb,
        scalar(handles.eta),
        scalar(handles.p_request)*handles.sb,
        scalar(handles.q_request)*handles.sb,
        scalar(handles.power_scale),
        current_pair(handles.i1_request),
        current_pair(handles.i2_voltage),
        current_pair(handles.i2_ripple),
        current_pair(handles.i2_request),
        scalar(handles.current_scale),
        current_pair(handles.i1), current_pair(handles.i2), phase_current,
        power_pair(handles.sequence_power), power_pair(handles.total_power),
        power_pair(handles.ripple_power))
end

function _extract_converter_terminal(
        handles::_InvHandles, status::SolveStatus)
    nan_phasors = ntuple(_ -> ComplexF64(NaN, NaN), 3)
    status.publishable || return ConverterTerminalResult(
        nan_phasors, nan_phasors, nan_phasors, nan_phasors, nan_phasors,
        ComplexF64(NaN, NaN), ComplexF64(NaN, NaN),
        ComplexF64(NaN, NaN), ComplexF64(NaN, NaN),
        ComplexF64(NaN, NaN))
    phase_voltage = ntuple(k -> ComplexF64(
        JuMP.value(handles.vrint[k])*handles.vb,
        JuMP.value(handles.viint[k])*handles.vb), 3)
    phase_current = ntuple(k -> ComplexF64(
        JuMP.value(handles.cri[k])*handles.ib,
        JuMP.value(handles.cii[k])*handles.ib), 3)
    return _converter_terminal_result(phase_voltage, phase_current)
end

function _extract_grid_current(handles::_InvHandles, status::SolveStatus)
    status.publishable || return ntuple(_ -> ComplexF64(NaN, NaN), 3)
    return ntuple(k -> ComplexF64(
        JuMP.value(handles.gri[k])*handles.ib,
        JuMP.value(handles.gii[k])*handles.ib), 3)
end

function _safe_direction_scale_exact(offset, direction, limit)
    available = limit - abs(offset)
    available <= 0 && return 0.0
    magnitude = abs(direction)
    return iszero(magnitude) ? 1.0 : min(1.0, available/magnitude)
end

function _plant_scale_exact(converter_voltage, converter_offset, grid_offset,
                            direction, inverter::AdvancedInverter)
    scale = 1.0
    if inverter.i_max !== nothing
        for k in 1:3
            reserve = inverter.pwm_ac_converter_reserve[k]
            limit = sqrt(max(inverter.i_max^2-reserve^2, 0.0))
            scale = min(scale, _safe_direction_scale_exact(
                converter_offset[k], direction[k], limit))
        end
    end
    if inverter.i_grid_max !== nothing
        for k in 1:3
            reserve = inverter.pwm_ac_grid_reserve[k]
            limit = sqrt(max(inverter.i_grid_max^2-reserve^2, 0.0))
            scale = min(scale, _safe_direction_scale_exact(
                grid_offset[k], direction[k], limit))
        end
    end
    voltage = converter_voltage
    power_offset = sum(voltage[k]*conj(converter_offset[k]) for k in 1:3)
    power_direction = sum(voltage[k]*conj(direction[k]) for k in 1:3)
    scale = min(scale, _safe_direction_scale_exact(
        power_offset, power_direction, inverter.s_max))
    if inverter.dv2_max !== nothing && !iszero(_dc_ripple_factor(inverter))
        ripple_offset = sum(
            converter_voltage[k]*converter_offset[k] for k in 1:3)
        ripple_direction = sum(
            converter_voltage[k]*direction[k] for k in 1:3)
        ripple_limit = inverter.dv2_max*inverter.v_dc /
                       abs(_dc_ripple_factor(inverter))
        scale = min(scale, _safe_direction_scale_exact(
            ripple_offset, ripple_direction, ripple_limit))
    end
    if _control_needs_thermal_backoff(inverter)
        geometry = _control_capacitor_geometry(inverter,
            reim.(converter_voltage), reim.(converter_offset), reim.(direction))
        candidate = if _control_has_carrier_budget(inverter)
            _pcc_segment_exact(geometry.offset,geometry.direction,inverter.i_cap_max,0.0)
        else
            _safe_direction_scale_exact(complex(geometry.offset...),
                complex(geometry.direction...),inverter.i_cap_max)
        end
        scale = min(scale,candidate)
    end
    return scale
end

function _apply_plant_capability_exact(
        result::InverterControlResult,
        converter_voltage::NTuple{3,ComplexF64},
        converter_current::NTuple{3,ComplexF64},
        grid_current::NTuple{3,ComplexF64},
        inverter::AdvancedInverter,
        target::AbstractCurrentTarget;
        i1_import::ComplexF64=0.0im,
        limiter::AbstractLimiterPolicy=CommonScaleLimiter())
    shunt = converter_current .- grid_current
    # The loss import is an unscaled offset at the target, like the stamp.
    imported = _phase_from_sequences(i1_import, 0.0im)
    converter_offset = target isa ConverterCurrentTarget ? imported :
        shunt .+ imported
    grid_offset = target isa ConverterCurrentTarget ? imported .- shunt : imported
    i1_service = result.i1 - i1_import
    i2_service = result.i2
    sequence_s1=1.0
    if _control_has_sequence_limits(inverter)
        sequence_s1,sequence_s2=_sequence_service_scales_exact(inverter,limiter,
            converter_offset,i1_service,i2_service)
        i1_service=sequence_s1*i1_service
        i2_service=sequence_s2*i2_service
    end
    plant_scale(offset_c, offset_g, direction) = _plant_scale_exact(
        converter_voltage, offset_c, offset_g, direction, inverter)
    if limiter isa SequencePriorityLimiter
        power = limiter.priority === :power
        reserved = power ? _phase_from_sequences(i1_service, 0.0im) :
                           _phase_from_sequences(0.0im, i2_service)
        other = power ? _phase_from_sequences(0.0im, i2_service) :
                        _phase_from_sequences(i1_service, 0.0im)
        thermal_reserved_scale = 1.0
        if _control_needs_thermal_backoff(inverter) && _control_has_carrier_budget(inverter)
            geometry = _control_capacitor_geometry(inverter,reim.(converter_voltage),
                reim.(converter_offset),reim.(reserved))
            thermal_reserved_scale = _pcc_segment_exact(geometry.offset,
                geometry.direction,inverter.i_cap_max,0.0)
            reserved = thermal_reserved_scale .* reserved
        end
        other_scale = plant_scale(converter_offset .+ reserved,
                                  grid_offset .+ reserved, other)
        scale = plant_scale(converter_offset, grid_offset,
                            reserved .+ other_scale .* other)
        s1, s2 = power ? (scale*thermal_reserved_scale, scale*other_scale) :
                         (scale*other_scale, scale*thermal_reserved_scale)
    else
        scale = plant_scale(converter_offset, grid_offset,
                            _phase_from_sequences(i1_service,i2_service))
        s1 = s2 = scale
    end

    i1 = s1*i1_service + i1_import
    i2 = s2*i2_service
    u1, u2 = result.voltage_sequence[2], result.voltage_sequence[3]
    return InverterControlResult(
        result.phase_voltage, result.voltage_sequence,
        result.voltage_min, result.voltage_max, result.eta,
        result.p_request, result.q_request, result.power_scale,
        result.i1_request, result.i2_voltage, result.i2_ripple,
        result.i2_request, result.current_scale*sequence_s1*s1,
        i1, i2, _phase_from_sequences(i1, i2),
        3u1*conj(i1), 3(u1*conj(i1) + u2*conj(i2)), 3(u1*i2 + u2*i1))
end

# Exact firmware law at a solved smooth operating point. The local plant
# measurements used by the smooth stamp (DC power offset, LCL shunt current,
# converter-terminal voltage) are taken from the same solution, so the
# exact-versus-smooth residual isolates the controller approximation.
function _exact_control_at_solution(
        controlled::ControlledDevice{<:AdvancedInverter},
        request::InverterControlRequest, extracted, grid_current)
    if controlled.device.power_limit_location === :poc
        return _evaluate_pcc_control_exact(controlled.controller, request, controlled.device,
            extracted.control.phase_voltage, extracted.plant.poc_phase_voltage,
            extracted.converter_terminal.phase_voltage,
            extracted.converter_terminal.phase_current .- grid_current,
            extracted.plant.p_dc - extracted.plant.p_poc)
    end
    target = controlled.controller.current_target
    sensed = extracted.control.phase_voltage
    target_current = target isa ConverterCurrentTarget ?
        extracted.converter_terminal.phase_current : grid_current
    offset = dc_power_offset(extracted.plant.p_dc, sensed, target_current)
    exact = evaluate_exact(
        controlled.controller, InverterControlMeasurement(collect(sensed)),
        request, InverterControlRatings(controlled.device, target);
        dc_power_offset=offset)
    u1 = exact.voltage_sequence[2]
    i1_import = _loss_import_current(min(request.p_available - offset, 0.0), u1)
    return _apply_plant_capability_exact(
        exact, extracted.converter_terminal.phase_voltage,
        extracted.converter_terminal.phase_current, grid_current,
        controlled.device, target; i1_import=ComplexF64(i1_import),
        limiter=controlled.controller.limiter)
end

function extract_device(controlled::ControlledDevice{<:AdvancedInverter},
                        handles::_ControlledHandles, status::SolveStatus)
    plant=extract_device(controlled.device,handles.plant,status;
        dc_max=handles.control.request.p_available)
    if status.has_primal
        h=handles.plant
        re,im=controlled.controller.current_target isa ConverterCurrentTarget ?
            (h.cri,h.cii) : (h.gri,h.gii)
        # Evaluate the hard target equality in amperes, independently of its
        # model-unit residual. Failed candidates remain diagnostic evidence.
        value_or_nan(e)=try Float64(JuMP.value(e)) catch; NaN end
        tracking=[_inverter_limit_check("command_current_$k",:A,
            hypot(value_or_nan(re[k]-handles.control.phase_current[k][1]),
                  value_or_nan(im[k]-handles.control.phase_current[k][2]))*h.ib,0.,0.) for k in 1:3]
        plant=merge(plant,(physical_feasibility=
            _extend_inverter_feasibility(plant.physical_feasibility,tracking),))
    end
    return (plant=plant,control=_extract_control(handles.control,status),
        converter_terminal=_extract_converter_terminal(handles.plant,status))
end

_validate_exact_smooth_tolerance(t)=!isnan(t) && t>=0 || throw(ArgumentError(
    "exact_smooth_current_tolerance must be >= 0 (Inf leaves it out of the gate)"))

# Opt-in publication gate on the exact-vs-smooth controller current residual. A
# NaN residual means the solve was already unpublishable; the report is unchanged.
function _gate_exact_smooth_residual(report,residual,tolerance)
    isfinite(tolerance) && isfinite(residual) || return report
    _extend_inverter_feasibility(report,[_inverter_limit_check(
        "exact_smooth_current_residual",:A,residual,0.,Float64(tolerance))])
end

"""Result of [`solve_controlled_inverter`](@ref)."""
struct ControlledInverterResult <: AbstractSolveResult
    termination_status::String
    plant::NamedTuple
    control::InverterControlResult
    converter_terminal::ConverterTerminalResult
    grid_phase_current::NTuple{3,ComplexF64}
    exact_control::InverterControlResult
    exact_smooth_current_residual::Float64
    bus::Dict{String,Any}
    solve::SolveStatus
end

solve_status(result::ControlledInverterResult) = result.solve
physical_feasibility(result::ControlledInverterResult) = result.plant.physical_feasibility
solve_diagnostics(result::ControlledInverterResult) = (
    current_scale=result.control.current_scale,
    power_scale=result.control.power_scale,
    power_limit_location=result.plant.power_limit_location,
    control_power_basis=result.plant.power_limit_location === :poc ? :net_poc : :current_target,
    apparent_power_rating_VA=result.plant.apparent_power_rating_VA,
    apparent_power_margin_VA=result.plant.apparent_power_margin_VA,
    converter_apparent_power_margin_VA=result.plant.converter_apparent_power_margin_VA,
    poc_apparent_power_margin_VA=result.plant.poc_apparent_power_margin_VA,
    converter_total_power=result.converter_terminal.total_power,
    converter_positive_sequence_power=
        result.converter_terminal.positive_sequence_power,
    exact_smooth_current_residual=result.exact_smooth_current_residual,
    physical_feasible=result.plant.physical_feasibility.passed,
    physical_failed_checks=[c.name for c in result.plant.physical_feasibility.checks if !c.passed],
    numerical_attempts=get(result.plant,:numerical_attempts,()),
    continuous_rail_margin_lower_V=result.plant.physical_feasibility.rail.lower_V,
    continuous_rail_margin_upper_V=result.plant.physical_feasibility.rail.upper_V,
)

"""
    solve_controlled_inverter(net, controlled, request; kwargs...)
        -> ControlledInverterResult

Solve one network snapshot with a local phase-aware controller composed around
an [`AdvancedInverter`](@ref). The voltage-curve law uses only the inverter's
own POC voltage phasors (see [`SequenceController`](@ref) for the sensing
reference); the subsequent capability backoff also uses converter-terminal
voltage and both filter-arm currents. The nonlinear controller formulation
requires `per_unit=true`; controller configuration and returned results remain
SI. This is a controlled power flow: the controller equalities determine the
command, while `selection_objective` only selects remaining plant allocation
freedom (`:loss`, the default, or `:zero` for an objective-invariance check).

`initialization=:automatic` permits one cold rebuild after a numerical
termination. `:spread` selects one start policy; `:consistent` selects the
fallback directly. The fallback uses consistent graph starts and tries Ipopt
gradient scaling unless the caller explicitly sets a scaling option. For a
zero objective, it instead uses spread starts for a loss-objective seed and
transfers only a raw-successful, physically accepted seed into the final zero
objective. At most three objective stages are recorded, each with the supplied
iteration budget. Zero-iteration and time-limit outcomes are not retried.
Failed primals/duals never transfer between cold models. Stages, objectives,
scaling and raw outcomes are retained in
`solve_diagnostics(result).numerical_attempts`. Final raw and physical gates
remain unchanged.

`exact_smooth_current_residual` compares the exact law with the stamped smooth
law **at the smooth model's own solved operating point**, using the same solved
plant phasors for both. It therefore bounds the smoothing error of the
controller algebra, not the distance between the exact-law and smooth-law
network equilibria; [`solve_inverter_control_network_fixed_point`](@ref) is
the plant-backed exact-law equilibrium comparison.

`exact_smooth_current_tolerance` (A, default `Inf`) adds that residual to the
publication gate: a finite value appends an `exact_smooth_current_residual`
check to the physical report, and a residual above it makes the result
unpublishable. The default leaves it out of the gate because the smooth law is
the modeled controller, and its acceptable distance from the nonsmooth law is a
study choice that scales with the smoothing widths and the device current.
"""
function solve_controlled_inverter(
        net::Dict{String,Any},
        controlled::ControlledDevice{<:AdvancedInverter},
        request::InverterControlRequest;
        per_unit::Bool=true,
        s_base::Real=1e6,
        optimizer=Ipopt.Optimizer,
        verbose::Bool=false,
        selection_objective::Symbol=:loss,
        solver_options=(),rail_refinement::Bool=true,initialization::Symbol=:automatic,
        exact_smooth_current_tolerance::Real=Inf)
    _validate_inverter_initialization(initialization)
    _validate_exact_smooth_tolerance(exact_smooth_current_tolerance)
    selection_objective in (:loss, :zero) || throw(ArgumentError(
        "selection_objective must be :loss or :zero"))
    per_unit || throw(ArgumentError(
        "solve_controlled_inverter requires per_unit=true; raw-SI scaling is " *
        "not supported for the nonlinear controller formulation"))
    validate_device(controlled, (net,); periods=1)
    handles = Ref{_ControlledHandles}()
    hook! = ctx -> begin
        _opf_model(ctx).ext[:PowerOptLabConsistentControllerStart]=
            initialization===:consistent && selection_objective!==:zero
        handles[] = stamp_device!(ctx, controlled; request=request)
        if selection_objective === :loss
            JuMP.@objective(_opf_model(ctx), Min,
                handles[].plant.p_loss + handles[].plant.p_cap_loss)
        else
            JuMP.@objective(_opf_model(ctx), Min, 0.0)
        end
    end
    ctx = build_opf_model(net; per_unit=per_unit, s_base=Float64(s_base),
                          add_objective=false, model_hook! = hook!,
                          optimizer=optimizer, verbose=verbose)
    m=_opf_model(ctx);plants=((controlled.device,handles[].plant),)
    _set_inverter_solver_options!(m,solver_options;controller_graph=true,
        controller_scaling=initialization===:consistent ? "gradient-based" : "none")
    seed=(attempts=(),continue_final=true)
    if initialization===:consistent && selection_objective===:zero &&
            _inverter_positive_iteration_budget(solver_options)
        seed=_inverter_zero_objective_seed!(ctx,plants,
            handles[].plant.p_loss+handles[].plant.p_cap_loss,
            s->extract_device(controlled,handles[],s).plant.physical_feasibility.passed;rail_refinement)
    end
    seed.continue_final && _optimize_inverter_rails!(ctx,plants;enabled=rail_refinement)
    outcome = _solve_outcome(_opf_model(ctx))
    status = SolveStatus(outcome)
    extracted = extract_device(controlled, handles[], status)
    result = _extract_result(ctx, outcome)
    grid_current = _extract_grid_current(handles[].plant, status)
    exact_control = status.publishable ? _exact_control_at_solution(
        controlled, request, extracted, grid_current) : extracted.control
    residual = status.publishable ? maximum(abs,
        exact_control.phase_current .- extracted.control.phase_current) : NaN
    attempt=_inverter_numerical_attempt(m,status,initialization,selection_objective,
        extracted.plant.physical_feasibility.passed)
    attempts=seed.continue_final ? (seed.attempts...,attempt) : seed.attempts
    report=_gate_exact_smooth_residual(extracted.plant.physical_feasibility,
        residual,exact_smooth_current_tolerance)
    plant=merge(extracted.plant,(numerical_attempts=attempts,physical_feasibility=report))
    solved=ControlledInverterResult(string(outcome.termination_status),
                                    plant, extracted.control,
                                    extracted.converter_terminal,
                                    grid_current,
                                    exact_control, residual, result["bus"],
                                    _physical_solve_status(status,report))
    if initialization===:automatic && _inverter_numerical_restart(status,solver_options)
        # Rebuild cold: failed primals/duals never become continuation starts.
        retry=solve_controlled_inverter(net,controlled,request;per_unit,s_base,optimizer,verbose,
            selection_objective,solver_options,rail_refinement,initialization=:consistent,
            exact_smooth_current_tolerance)
        retry_plant=merge(retry.plant,(numerical_attempts=(attempts...,retry.plant.numerical_attempts...),))
        return ControlledInverterResult(retry.termination_status,retry_plant,retry.control,
            retry.converter_terminal,retry.grid_phase_current,retry.exact_control,
            retry.exact_smooth_current_residual,retry.bus,retry.solve)
    end
    solved
end
