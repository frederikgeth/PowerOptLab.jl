# Compiled four-wire voltage/current evaluation for the constrained-NLLS estimator.
#
# This is deliberately separate from the legacy JuMP/Ipopt WLS prototype in
# `state_estimation.jl`.  It owns only immutable topology/equation structure and
# mutable numerical parameters, with dense composite-step and sparse Hachtel
# solvers layered on top.

const TerminalID = Tuple{String,String}

"""
    ExactInjectionSpecification

Marker hierarchy for information which is genuinely exact.  Meter readings and
forecasts are intentionally absent: they belong in the stochastic residual
model, not in this hierarchy.
"""
abstract type ExactInjectionSpecification end
struct NoExactInjection <: ExactInjectionSpecification end
struct ExactZeroInjection <: ExactInjectionSpecification end
"""
    ExactDeviceEquation(model)

Wrap an exact device model so its terminal KCL equations enter
`c(x)=0`.  Use only for a device law known exactly; uncertain load/generation
information belongs in measurements or priors.
"""
struct ExactDeviceEquation{M} <: ExactInjectionSpecification
    model::M
end

"""
One oriented device branch: current is positive from `positive` to `negative`.
Also declares an unknown injection's physical path through
`compile_state_estimator(...; injection_connections=[...])`, without stipulating
a current or power law. `negative=nothing` denotes earth.
"""
struct TerminalConnection
    positive::TerminalID
    negative::Union{TerminalID,Nothing}
end

abstract type ExactDeviceModel end

"""Exact constant-power branches; positive power denotes consumption."""
struct ConstantPowerDevice <: ExactDeviceModel
    connections::Vector{TerminalConnection}
    powers::Vector{ComplexF64}
    function ConstantPowerDevice(connections::AbstractVector{TerminalConnection},
                                 powers::AbstractVector{<:Complex})
        length(connections) == length(powers) ||
            throw(ArgumentError("constant-power device needs one power per connection"))
        isempty(connections) && throw(ArgumentError("constant-power device needs at least one connection"))
        values = ComplexF64.(powers)
        all(isfinite, values) || throw(ArgumentError("constant-power device powers must be finite"))
        new(collect(connections), values)
    end
end

"""
    ConstantCurrentDevice(connections, currents; angle_reference=:earth)

Exact current branches; positive current flows into the device. `:earth` fixes
an absolute phasor. `:voltage` fixes magnitude and power factor relative to the
connection voltage: `I=currents[k]*V/abs(V)`. Its angle is undefined at zero V
unless the current coefficient is zero.
"""
struct ConstantCurrentDevice <: ExactDeviceModel
    connections::Vector{TerminalConnection}
    currents::Vector{ComplexF64}
    angle_reference::Symbol
    function ConstantCurrentDevice(connections::AbstractVector{TerminalConnection},
                                   currents::AbstractVector{<:Complex};angle_reference::Symbol=:earth)
        angle_reference in (:earth,:voltage) || throw(ArgumentError("angle_reference must be :earth or :voltage"))
        length(connections) == length(currents) ||
            throw(ArgumentError("constant-current device needs one current per connection"))
        isempty(connections) && throw(ArgumentError("constant-current device needs at least one connection"))
        values = ComplexF64.(currents)
        all(isfinite, values) || throw(ArgumentError("constant-current device currents must be finite"))
        new(collect(connections), values, angle_reference)
    end
end

"""Exact ZIP branches: `conj(S/V) + I + YV`, all in SI branch quantities."""
struct ZIPDevice <: ExactDeviceModel
    connections::Vector{TerminalConnection}
    powers::Vector{ComplexF64}
    currents::Vector{ComplexF64}
    admittances::Vector{ComplexF64}
    function ZIPDevice(connections::AbstractVector{TerminalConnection},
                       powers::AbstractVector{<:Complex}, currents::AbstractVector{<:Complex},
                       admittances::AbstractVector{<:Complex})
        n = length(connections)
        length(powers) == n && length(currents) == n && length(admittances) == n ||
            throw(ArgumentError("ZIP device needs one S, I, and Y value per connection"))
        n > 0 || throw(ArgumentError("ZIP device needs at least one connection"))
        ps, cs, ys = ComplexF64.(powers), ComplexF64.(currents), ComplexF64.(admittances)
        all(isfinite, ps) && all(isfinite, cs) && all(isfinite, ys) ||
            throw(ArgumentError("ZIP device powers, currents, and admittances must be finite"))
        new(collect(connections), ps, cs, ys)
    end
end

struct _SEMeasurementSpec{Ti<:Integer}
    kind::Symbol
    terminal::Ti
    reference::Ti                  # 0 denotes the earth reference
end

# Original customer identities survive electrical node aliasing. Each vector
# contains repeated readings of one customer's power component; different
# customers contribute additively to the merged node's total power.
struct _SEPowerGroup
    customers::Vector{Vector{Int}}
end

"""
    BranchMeasurement(; kind, line, side=:from, terminal, value, sigma, reference=nothing)

A scalar telemetry reading on one end and conductor of a named BMOPF line.
`kind` is `:ire`, `:iim`, `:imag` (current into the line at `side`, amperes) or
`:pflow`, `:qflow` (power into the line, watts/vars). `side` is `:from` or `:to`.
Power uses the conductor-to-earth voltage unless `reference` names a return
terminal on the same bus, e.g. `reference="n"` for phase-to-neutral power.
`sigma` must be finite and positive.
"""
struct BranchMeasurement <: AbstractMeasurement
    kind::Symbol
    line::String
    side::Symbol
    terminal::String
    value::Float64
    sigma::Float64
    reference::Union{String,Nothing}
    function BranchMeasurement(; kind::Symbol, line::String, side::Symbol=:from,
                               terminal::String, value::Real, sigma::Real,
                               reference::Union{String,Nothing}=nothing)
        kind in _BRANCH_MEASUREMENT_KINDS ||
            throw(ArgumentError("unknown branch measurement kind :$kind"))
        side in (:from, :to) || throw(ArgumentError("branch measurement side must be :from or :to"))
        isempty(line) && throw(ArgumentError("branch measurement line must be non-empty"))
        isempty(terminal) && throw(ArgumentError("branch measurement terminal must be non-empty"))
        _validate_measurement_scalar(kind, value, sigma)
        reference isa String && isempty(reference) && throw(ArgumentError("reference must be non-empty"))
        new(kind, line, side, terminal, Float64(value), Float64(sigma), reference)
    end
end

# Values and uncertainties may change between snapshots; measurement identity
# and row order are part of the compiled model. Keep branch locations too,
# since their primitive rows alone do not identify the original line and side.
_se_measurement_key(m::Measurement) = (:terminal, m.kind, m.bus, m.terminal, m.reference)
_se_measurement_key(m::BranchMeasurement) = (:branch, m.kind, m.line, m.side, m.terminal, m.reference)

struct _SEBranchMeasurementSpec{Ti<:Integer}
    kind::Symbol
    nodes::Vector{Ti}              # 0 denotes earth
    conductor::Ti
    reference::Ti
    yrow::Vector{ComplexF64}
end

include("state_estimation_measurements.jl")

struct _SEExactDeviceSpec{Ti<:Integer}
    kind::Symbol
    positive::Vector{Ti}
    negative::Vector{Ti}           # 0 denotes earth
    parameter_range::UnitRange{Int}
end

"""
    SEStructure{Ti}

Compiled structure for the voltage/current four-wire state-estimation
formulation.  It imports BMOPFTools' passive, conductor-to-earth Ybus exactly
once.  `free_state_map` maps a free conductor to its position in the rectangular
state's leading `[real(V_free); imag(V_free)]` entries; explicit unknown-current
entries follow when needed, indexed by `injection_state_indices`. Ideal-source
conductors are held in the parameter vector instead.  Closed ideal switches are already represented by the
node aliases in `ybus_passive`.

The evaluator supports terminal voltage components/magnitudes and terminal
active/reactive injection measurements, net-injection, line, transformer-port
and shunt telemetry, functional measurements, exact zero-injection equations,
and connection-aware exact constant-power, constant-current, and ZIP devices.
Explicit `injection_connections` (or power-measurement references by default)
declare injection return paths: the sum of
terminal currents on each connected, non-source, non-earth return component
is exactly zero, independently of the noisy power readings.
Distinct original terminals that alias to one node retain separate customer
powers. The default uses explicit currents when customer powers cannot safely
be eliminated; `formulation=:voltage` retains the optimized power profile for
eligible connections. Repeated readings of one original terminal share its power.
Only numerical solver-proof caches are mutable; topology and patterns are fixed.
Line telemetry is compiled from the same passive primitives.
"""
struct SEStructure{Ti<:Integer}
    preflight::SEPreflightReport
    nominal_state::Vector{Float64}
    nodes::Vector{TerminalID}
    node_index::Dict{TerminalID,Ti}
    passive_pattern::SparseMatrixCSC{ComplexF64,Ti}
    measurement_pattern::Vector{Any}
    measurement_keys::Vector{Tuple}
    injection_connections::Vector{TerminalConnection}
    power_groups::Vector{_SEPowerGroup}
    constraint_pattern::Vector{Ti}
    return_current_pattern::SparseMatrixCSC{Float64,Ti}
    device_pattern::Vector{_SEExactDeviceSpec{Ti}}
    free_state_map::Dict{TerminalID,Ti}
    reference_map::Dict{TerminalID,ComplexF64}
    voltage_state_jacobian::SparseMatrixCSC{Float64,Ti}
    current_state_jacobian::SparseMatrixCSC{Float64,Ti}
    voltage_state_rows::SparseMatrixCSC{Float64,Ti}
    current_state_rows::SparseMatrixCSC{Float64,Ti}
    fixed_voltage_state::Vector{Float64}
    fixed_current_state::Vector{Float64}
    injection_incidence::SparseMatrixCSC{Float64,Ti}
    injection_state_map::Dict{TerminalID,Ti}
    constraint_basis_cache::Dict{Any,Any}
    constraint_basis_lock::ReentrantLock
end

"""
    SEParameters

Mutable numerical data paired with an [`SEStructure`](@ref).  Updating the
measurement values, standard deviations, or fixed source phasors does not alter
terminal ordering or symbolic sparsity.  Standard deviations are the diagonal
whitening factors for this first implementation.

Construct parameter updates with the same measurement kinds, locations,
references, and row order used at compilation. Exact device kinds and oriented
connections must also match. Only their numerical readings, uncertainties, and
device values may change; a changed pattern requires recompilation.

`magnitude_epsilon` (volts) and `current_epsilon` (amperes) smooth `:vmag` and
`:imag` residuals respectively.  They are deliberately separate scalars: a
magnitude derivative is undefined at zero for both, but the two are different
physical quantities and a mixed `:vmag`/`:imag` dataset has no single
meaningful smoothing value.  Size each below the resolution of the instrument
it applies to.

`voltage_min_model` (volts) bounds the domain of physical constant-power laws
and merged-customer power profiling. At zero connection voltage individual
customer powers cannot be recovered from their sum using finite currents.

# Constructor

    SEParameters(structure, measurements=Measurement[]; exact_devices=[],
                 magnitude_epsilon=0, current_epsilon=0, voltage_min_model=1e-3,
                 regularization_voltage=nothing, continuation_alpha=1, prior=nothing)

`exact_devices` must repeat the devices used at compilation (values may differ).
`prior` is an optional [`StatePrior`](@ref). `continuation_alpha` in `[0, 1]`
blends the internal constant-power law (`0`) with the physical one (`1`); only
`1` yields a publishable estimate. `regularization_voltage` (volts) sets the
voltage scale of that internal law, `conj(S)*V/(abs2(V) + vreg^2)`, and has no
effect at `continuation_alpha=1`. It defaults to the largest nominal conductor
voltage of the compiled network, so [`solve_with_continuation`](@ref) starts
from a lightly loaded model; a value far below the operating voltage makes all
continuation stages coincide.
"""
mutable struct SEParameters
    fixed_voltages::Vector{ComplexF64}
    measurement_values::Vector{Float64}
    covariance_values::Vector{Float64}
    magnitude_epsilon::Float64
    current_epsilon::Float64
    device_powers::Vector{ComplexF64}
    device_currents::Vector{ComplexF64}
    device_admittances::Vector{ComplexF64}
    voltage_min_model::Float64
    regularization_voltage::Float64
    continuation_alpha::Float64
    prior_indices::Vector{Int}
    prior_values::Vector{Float64}
    prior_sigmas::Vector{Float64}
end

"""A stochastic prior on selected SI voltage or branch-current state entries."""
struct StatePrior
    indices::Vector{Int}
    values::Vector{Float64}
    sigmas::Vector{Float64}
    function StatePrior(indices::AbstractVector{<:Integer}, values::AbstractVector{<:Real},
                        sigmas::AbstractVector{<:Real})
        length(indices) == length(values) == length(sigmas) ||
            throw(ArgumentError("state prior indices, values, and sigmas must have equal length"))
        all(i -> i > 0, indices) || throw(ArgumentError("state prior indices must be positive"))
        all(isfinite, values) || throw(ArgumentError("state prior values must be finite"))
        all(σ -> isfinite(σ) && σ > 0, sigmas) ||
            throw(ArgumentError("state prior sigmas must be finite and > 0"))
        new(Int.(indices), Float64.(values), Float64.(sigmas))
    end
end

"""Values of the compiled residual/constraint model at one voltage/current state."""
struct SEEvaluation
    voltage::Vector{ComplexF64}
    current::Vector{ComplexF64}
    device_current::Vector{ComplexF64}
    predicted::Vector{Float64}
    residual::Vector{Float64}
    prior_residual::Vector{Float64}
    constraints::Vector{Float64}
end

"""
    ConstrainedStateEstimationResult

Result from the dense composite-step reference solver.  `status` distinguishes a
numerically converged but underobserved estimate from failure to establish the
exact equations.  `history` records the scaled trust-region radius, merit value,
measurement objective, and exact-constraint norm at accepted iterates.
"""
struct ConstrainedStateEstimationResult <: AbstractSolveResult
    status::Symbol
    state::Vector{Float64}
    evaluation::SEEvaluation
    iterations::Int
    constraint_rank::Int
    tangent_dimension::Int
    observable_dimension::Int
    history::Vector{NamedTuple}
    statistics::NamedTuple
end

function solve_status(result::ConstrainedStateEstimationResult)
    ok = result.status in (:converged_unique, :converged_underobserved)
    _result_solve_status(string(result.status), ok; primal_status="NOT_APPLICABLE")
end

solve_diagnostics(result::ConstrainedStateEstimationResult) =
    merge(result.statistics, (iterations=result.iterations, constraint_rank=result.constraint_rank,
     tangent_dimension=result.tangent_dimension,
     observable_dimension=result.observable_dimension))

"""Result and per-stage diagnostics from constant-power continuation."""
struct ContinuationStateEstimationResult <: AbstractSolveResult
    status::Symbol
    result::ConstrainedStateEstimationResult
    alphas::Vector{Float64}
    stages::Vector{ConstrainedStateEstimationResult}
end

solve_status(result::ContinuationStateEstimationResult) = solve_status(result.result)
solve_diagnostics(result::ContinuationStateEstimationResult) =
    (stages=length(result.stages), alphas=copy(result.alphas),
     final=solve_diagnostics(result.result))

_se_node_index(s::SEStructure, node::TerminalID) = get(s.node_index, node, 0)

function _source_phasors(net::Dict{String,Any}, node_index)
    fixed = Dict{Int,ComplexF64}()
    for (_, source) in get(net, "voltage_source", Dict())
        bus = String(get(source, "bus", ""))
        terminals = String.(get(source, "terminal_map", String[]))
        magnitudes = Float64.(get(source, "v_magnitude", Float64[]))
        angles = Float64.(get(source, "v_angle", zeros(length(terminals))))
        length(magnitudes) == length(terminals) ||
            throw(ArgumentError("voltage source at bus '$bus' must provide one v_magnitude per terminal"))
        for k in eachindex(terminals)
            i = get(node_index, (bus, terminals[k]), 0)
            v = magnitudes[k] * cis(k <= length(angles) ? angles[k] : 0.0)
            # An explicitly listed grounded neutral at zero volts adds no
            # boundary state. Distinguish it from an absent terminal and from
            # an inconsistent nonzero source imposed on ideal earth.
            i == 0 && haskey(node_index, (bus, terminals[k])) && iszero(v) && continue
            i == 0 && throw(ArgumentError("voltage source terminal ($bus, $(terminals[k])) is absent or imposes a nonzero phasor on earth"))
            if haskey(fixed, i) && !isapprox(fixed[i], v; rtol=1e-10, atol=1e-10)
                throw(ArgumentError("conflicting ideal source phasors at aliased Ybus node ($bus, $(terminals[k]))"))
            end
            fixed[i] = v
        end
    end
    fixed
end

function _compile_measurements(net, measurements, node_index, neutral)
    specs = Any[]
    for m in measurements
        if m isa _SEPassiveTelemetry
            push!(specs, _se_compile_passive_measurement(m, net, node_index))
            continue
        elseif m isa FunctionalMeasurement
            all(node -> haskey(node_index, node), m.nodes) || throw(ArgumentError("functional measurement $(m.name) names an absent terminal"))
            push!(specs, _SEFunctionalSpec(:functional, Int[node_index[node] for node in m.nodes], m.prediction, m.gradient))
            continue
        end
        m isa Union{Measurement,NetInjectionMeasurement} || throw(ArgumentError("unsupported measurement type $(typeof(m))"))
        haskey(node_index, (m.bus, m.terminal)) || throw(ArgumentError("measurement terminal ($(m.bus), $(m.terminal)) is absent"))
        i = get(node_index, (m.bus, m.terminal), 0)
        ref = _resolve_ref(m, neutral)
        j = ref === nothing ? 0 : get(node_index, (m.bus, ref), 0)
        ref !== nothing && !haskey(node_index, (m.bus, ref)) &&
            throw(ArgumentError("measurement reference terminal ($(m.bus), $ref) is absent from Ybus"))
        i == 0 && m.kind in (:ire, :iim, :imag) && throw(ArgumentError("net current at an ideal ground is not recoverable from reduced Ybus; meter a line, transformer port, or finite grounding shunt"))
        i == 0 && j != 0 && m.kind in (:pinj, :qinj) && throw(ArgumentError("grounded-terminal net power requires an earth reference; use element telemetry for another voltage reference"))
        m.kind in (:vr, :vi, :vmag, :pinj, :qinj, :ire, :iim, :imag) ||
            throw(ArgumentError("compiled state estimator does not support measurement kind :$(m.kind)"))
        push!(specs, _SEMeasurementSpec(m.kind, i, j))
    end
    specs
end

function _se_injection_layout(measurements, neutral, node_index; injection_connections=nothing, voltage_only=true, known_connections=Set())
    connections = TerminalConnection[]
    by_customer = Dict{TerminalID,TerminalConnection}()
    index(node) = node === nothing ? 0 : get(node_index, node, 0)
    function add_connection(c)
        c isa TerminalConnection || throw(ArgumentError("injection_connections must contain TerminalConnection values"))
        haskey(node_index, c.positive) && index(c.positive) != 0 ||
            throw(ArgumentError("injection terminal $(c.positive) is absent or grounded"))
        c.negative === nothing || haskey(node_index, c.negative) ||
            throw(ArgumentError("injection return $(c.negative) is absent"))
        index(c.positive) != index(c.negative) || throw(ArgumentError("injection endpoints are electrically identical"))
        if haskey(by_customer, c.positive)
            index(by_customer[c.positive].negative) == index(c.negative) ||
                throw(ArgumentError("power measurements at $(c.positive) must use one electrical return; conflicting references would make KCL depend on row order"))
        else
            by_customer[c.positive] = c
            push!(connections, c)
        end
    end
    if injection_connections !== nothing
        for c in injection_connections; add_connection(c); end
    end
    for m in measurements
        m isa Measurement && m.kind in (:pinj, :qinj) || continue
        ref = _resolve_ref(m, neutral)
        c = TerminalConnection((m.bus, m.terminal), ref === nothing ? nothing : (m.bus, ref))
        if injection_connections !== nothing && !haskey(by_customer, c.positive) && !((c.positive,index(c.negative)) in known_connections)
            throw(ArgumentError("power measurement at $(c.positive) has no declared injection connection"))
        end
        add_connection(c)
    end
    # The voltage-only prediction uses total current at a positive terminal.
    # It cannot separate a current which is also another injection's return,
    # or powers with different voltage drops at a merged positive terminal.
    returns = Dict{Int,Int}()
    customers = Dict{Int,Vector{TerminalID}}()
    for c in connections
        i, j = index(c.positive), index(c.negative)
        voltage_only && haskey(returns, i) && returns[i] != j && throw(ArgumentError(
            "merged injection terminals must share one electrical return; distinct return paths require separate current states"))
        returns[i] = j
        push!(get!(customers, i, TerminalID[]), c.positive)
    end
    voltage_only && any(j -> j != 0 && haskey(returns, j), values(returns)) && throw(ArgumentError(
            "overlapping injection return paths require separate current states; select formulation=:auto or :current"))
    groups = _SEPowerGroup[]
    rows_by_customer = Dict{Tuple{Symbol,TerminalID},Vector{Int}}()
    for (k, m) in enumerate(measurements)
        m isa Measurement && m.kind in (:pinj, :qinj) || continue
        push!(get!(rows_by_customer, (m.kind, (m.bus, m.terminal)), Int[]), k)
    end
    for i in sort!(collect(keys(customers)))
        cs = sort!(customers[i])
        length(cs) > 1 || continue
        for kind in (:pinj, :qinj)
            rows = [get(rows_by_customer, (kind, c), Int[]) for c in cs]
            any(!isempty, rows) && push!(groups, _SEPowerGroup(rows))
        end
    end
    connections, groups
end

# Profile out individual customer powers in a common-voltage merged group.
# Repeats of one customer's reading are fused by precision; customer means
# add, and independent variances add. Keeping the original residual rows also
# preserves within-customer disagreement and its constant objective term.
function _se_power_profile(groups, values, sigmas)
    isempty(groups) && return nothing, nothing, 0
    offsets = zeros(length(values)); factors = ones(length(values)); nuisance = 0
    for group in groups
        means = zeros(length(group.customers)); noise = zeros(length(group.customers))
        observed = 0
        for (c, rows) in enumerate(group.customers)
            isempty(rows) && continue
            observed += 1
            smallest = minimum(sigmas[rows])
            w = (smallest ./ sigmas[rows]).^2
            means[c] = sum((w ./ sum(w)) .* values[rows])
            noise[c] = smallest / sqrt(sum(w))
        end
        complete = observed == length(group.customers)
        fractions = complete ? (noise ./ maximum(noise)).^2 : zeros(length(noise))
        complete && (fractions ./= sum(fractions))
        total = sum(means)
        nuisance += complete ? observed - 1 : observed
        for (c, rows) in enumerate(group.customers), row in rows
            factors[row] = fractions[c]
            offsets[row] = means[c] - fractions[c] * total
        end
    end
    offsets, factors, nuisance
end

# Eliminate unknown currents on declared terminal-to-reference injections.
# For an incidence matrix A, the surviving KCL equations are P'*(YV+Idev)=0,
# where P spans ker(A'). For a graph incidence, P has one component-indicator
# column per connected component without an earth or fixed-source endpoint.
# Build those indicators directly, preserving sparsity and summing a shared
# neutral only once. Voltage/branch telemetry alone declares no injection.
function _compile_return_currents(specs, fixed, n)
    parent = Dict{Int,Int}()
    function root(i)
        get!(parent, i, i)
        while parent[i] != i
            parent[i] = parent[parent[i]]
            i = parent[i]
        end
        i
    end
    for spec in specs
        spec isa _SEMeasurementSpec && spec.kind in (:pinj, :qinj) || continue
        a, b = root(spec.terminal), root(spec.reference)
        parent[max(a, b)] = min(a, b)
    end
    anchored = Set{Int}(root(i) for i in keys(parent) if i == 0 || haskey(fixed, i))
    groups = Dict{Int,Vector{Int}}()
    for i in sort!(collect(keys(parent)))
        r = root(i)
        r in anchored && continue
        push!(get!(groups, r, Int[]), i)
    end
    rows = Int[]; cols = Int[]
    for (row, r) in enumerate(sort!(collect(keys(groups))))
        for i in groups[r]
            push!(rows, row); push!(cols, i)
        end
    end
    sparse(rows, cols, ones(length(rows)), length(groups), n)
end

# A complete explicit winding has zero total terminal current by its coil
# incidence, regardless of leakage, turns ratio or excitation. Prove that
# identity from terminal connections BEFORE summing floating-point Ybus rows.
# Otherwise roundoff in phase + neutral currents becomes a tiny fictitious
# constraint, which row equilibration can amplify into an optimizer equation.
# Other touched element families conservatively retain the equation; notably
# even an arbitrarily weak electrode must prevent this structural reduction.
function _se_nwinding_return_identity(net, index, weights, devices)
    isempty(get(get(net,"transformer",Dict()),"n_winding",Dict())) && return false
    # New upstream electrical groups must never inherit this proof silently.
    recognized=Set(("bus","linecode","line","switch","shunt","capacitor","transformer",
                    "voltage_source","load","generator","ibr"))
    any(key->!(key in recognized) && net[key] isa AbstractDict,keys(net)) && return false
    weight(node) = (i=get(index,node,0); i==0 ? 0.0 : weights[i])
    touched(bus,ts) = any(t->!iszero(weight((bus,string(t)))),ts)
    for kind in ("line","shunt","capacitor"), el in values(get(net,kind,Dict()))
        if kind=="line"
            any(side->touched(el["bus_$side"],el["terminal_map_$side"]),("from","to")) && return false
        else
            touched(el["bus"],el["terminal_map"]) && return false
        end
    end
    hit=false
    for (kind,group) in get(net,"transformer",Dict()), el in values(group)
        if kind!="n_winding"
            any(side->touched(el["bus_$side"],el["terminal_map_$side"]),("from","to")) && return false
            continue
        end
        for w in BMOPFTools._nw_windings(el)
            hit |= touched(w.bus,w.terminal_map)
            phases,neutral=BMOPFTools._nw_phase_terminals(w.terminal_map)
            for k in eachindex(phases)
                reference=w.connection=="DELTA" ? phases[mod1(k+w.delta_roll,length(phases))] : neutral
                a=weight((w.bus,phases[k]))
                b=reference===nothing ? 0.0 : weight((w.bus,reference))
                a==b || return false
            end
        end
    end
    for d in devices, (a,b) in zip(d.positive,d.negative)
        (a==0 ? 0.0 : weights[a]) == (b==0 ? 0.0 : weights[b]) || return false
    end
    hit
end

_se_constraint_count(s::SEStructure) =
    2 * (length(s.constraint_pattern) + size(s.return_current_pattern, 1))

function _compile_exact_devices(exact_devices, node_index)
    specs = _SEExactDeviceSpec{Int}[]
    constrained = Int[]
    cursor = 1
    for wrapped in exact_devices
        wrapped isa ExactDeviceEquation ||
            throw(ArgumentError("exact_devices must contain ExactDeviceEquation(model) values"))
        model = wrapped.model
        model isa ExactDeviceModel ||
            throw(ArgumentError("unsupported exact device model $(typeof(model))"))
        kind = model isa ConstantPowerDevice ? :constant_power :
               model isa ConstantCurrentDevice ? (model.angle_reference===:earth ? :constant_current : :constant_magnitude_current) : :zip
        positive = Int[]; negative = Int[]
        for connection in model.connections
            i = get(node_index, connection.positive, 0)
            i == 0 && throw(ArgumentError("exact device positive terminal $(connection.positive) is earth-referenced or absent from Ybus"))
            j = connection.negative === nothing ? 0 : get(node_index, connection.negative, 0)
            connection.negative !== nothing && !haskey(node_index, connection.negative) &&
                throw(ArgumentError("exact device negative terminal $(connection.negative) is absent from Ybus"))
            i == j && throw(ArgumentError("exact device connection $(connection.positive) has identical endpoints"))
            push!(positive, i); push!(negative, j); push!(constrained, i)
            j != 0 && push!(constrained, j)
        end
        rng = cursor:(cursor + length(positive) - 1)
        cursor += length(positive)
        push!(specs, _SEExactDeviceSpec(kind, positive, negative, rng))
    end
    specs, constrained
end

# Voltage elimination prescribes the complete injection at each free conductor.
# Shared known/unknown customers need the explicit-current formulation instead.
# This guard is only used when the caller requests voltage elimination.
function _se_check_device_injections(connections, groups, measurements, exact_devices,
                                     node_index, fixed)
    isempty(exact_devices) && return nothing
    index(node) = node === nothing ? 0 : node_index[node]
    known = Set{Tuple{TerminalID,Int}}()
    constrained = Set{Int}()
    for wrapped in exact_devices, c in wrapped.model.connections
        push!(known, (c.positive, index(c.negative)))
        for i in (index(c.positive), index(c.negative))
            i == 0 || haskey(fixed, i) || push!(constrained, i)
        end
    end
    for c in connections
        if (c.positive, index(c.negative)) in known
            i = index(c.positive)
            j = index(c.negative)
            overlapping = any(
                other -> index(other.negative) == i ||
                    (index(other.positive) == i && index(other.negative) != j),
                (other for d in exact_devices for other in d.model.connections),
            )
            if overlapping
                throw(ArgumentError(
                    "a known customer's positive node also carries other device currents; use formulation=:current or :auto"))
            end
            continue
        end
        any(i -> i in constrained, (index(c.positive), index(c.negative))) &&
            throw(ArgumentError("unknown injection $(c.positive) to $(c.negative) shares a conductor with exact device equations; partially exact shared-node injections require separate current states"))
    end
    for group in groups, rows in group.customers
        isempty(rows) && continue
        m = measurements[first(rows)]
        index((m.bus, m.terminal)) in constrained && throw(ArgumentError(
            "merged customer power at $((m.bus, m.terminal)) cannot be combined with exact device equations on the same conductor"))
    end
    nothing
end

function _flatten_device_parameters(exact_devices)
    powers = ComplexF64[]
    currents = ComplexF64[]
    admittances = ComplexF64[]
    for wrapped in exact_devices
        model = wrapped.model
        if model isa ConstantPowerDevice
            append!(powers, model.powers)
            append!(currents, zeros(ComplexF64, length(model.connections)))
            append!(admittances, zeros(ComplexF64, length(model.connections)))
        elseif model isa ConstantCurrentDevice
            append!(powers, zeros(ComplexF64, length(model.connections)))
            append!(currents, model.currents)
            append!(admittances, zeros(ComplexF64, length(model.connections)))
        elseif model isa ZIPDevice
            append!(powers, model.powers)
            append!(currents, model.currents)
            append!(admittances, model.admittances)
        else
            throw(ArgumentError("unsupported exact device model $(typeof(model))"))
        end
    end
    powers, currents, admittances
end

"""
    compile_state_estimator(net, measurements=Measurement[];
                            neutral="n", zero_injection=String[], exact_devices=[],
                            injection_connections=nothing, formulation=:auto) -> SEStructure

Compile the voltage/current evaluator.  The network is represented by
BMOPFTools' passive `I = YV` relation in SI units.  Every source terminal with a
specified phasor is eliminated from the state; ungrounded neutrals and floating
conductors remain explicit states, so gauge/reference deficiencies are visible
to the later rank diagnostics rather than silently grounded.

`injection_connections` is a vector of `TerminalConnection`s for unknown
injections, independent of their telemetry; omit it to infer paths from P/Q
measurements. Preserve declarations when channels drop out. Each power meter
must match a declared original positive terminal and electrical return.
The default `formulation=:auto` adds explicit currents for merged customers,
overlapping paths and partially exact shared conductors. `:current` always uses
unknown current states; `:voltage` requires the narrower elimination contract.
"""
function compile_state_estimator(net::Dict{String,Any}, measurements::AbstractVector=Measurement[];
                                 neutral::Union{String,Nothing}="n",
                                 zero_injection=String[], exact_devices=Any[], injection_connections=nothing,
                                 formulation::Symbol=:auto)
    formulation in (:auto,:voltage,:current) || throw(ArgumentError("formulation must be :auto, :voltage or :current"))
    report, ybus = _se_preflight(net, measurements; neutral, zero_injection, exact_devices, injection_connections,
                               formulation)
    report.supported || throw(SEUnsupportedNetwork(report))
    nodes = TerminalID.(ybus.nodes)
    node_index = Dict{TerminalID,Int}(TerminalID(k) => Int(v) for (k, v) in ybus.index)
    fixed = _source_phasors(net, node_index)
    n = length(nodes)
    free_indices = [i for i in 1:n if !haskey(fixed, i)]
    free_state_map = Dict{TerminalID,Int}(nodes[i] => k for (k, i) in enumerate(free_indices))

    # Map a rectangular free-voltage state into all Ybus node voltages.
    nf = length(free_indices)
    I = Int[]; J = Int[]; V = Float64[]
    for (k, i) in enumerate(free_indices)
        push!(I, i);     push!(J, k);      push!(V, 1.0)
        push!(I, n + i); push!(J, nf + k); push!(V, 1.0)
    end
    E = sparse(I, J, V, 2n, 2nf)
    Yr = sparse(real(ybus.Y)); Yi = sparse(imag(ybus.Y))
    K = [Yr -Yi; Yi Yr]
    M = sparse(K * E)

    fixed_voltage = zeros(Float64, 2n)
    for (i, v) in fixed
        fixed_voltage[i] = real(v)
        fixed_voltage[n + i] = imag(v)
    end
    fixed_current = Vector{Float64}(K * fixed_voltage)

    specs = _compile_measurements(net, measurements, node_index, neutral)
    connections, groups = _se_injection_layout(measurements, neutral, node_index; injection_connections, voltage_only=false,
        known_connections=_se_known_connections(exact_devices,node_index))
    augmented = formulation===:current || (formulation===:auto &&
        ((injection_connections!==nothing && !isempty(exact_devices)) ||
         _se_requires_current_states(connections,groups,measurements,exact_devices,node_index,fixed)))
    if !augmented
        _se_injection_layout(measurements,neutral,node_index;injection_connections,known_connections=_se_known_connections(exact_devices,node_index))
        _se_check_device_injections(connections,groups,measurements,exact_devices,node_index,fixed)
        _se_check_explicit_device_unknowns(injection_connections,exact_devices,node_index,fixed)
    end
    connection_specs = [_SEMeasurementSpec(:pinj, node_index[c.positive],
        c.negative === nothing ? 0 : node_index[c.negative]) for c in connections]
    returns = _compile_return_currents(connection_specs, fixed, n)
    # Four-wire KCL is stated per conductor against earth, so a bare bus id in
    # `zero_injection` covers the neutral conductor too.
    zi = _zero_injection_set(net, zero_injection, neutral; include_neutral=true)
    constraint_nodes = Int[]
    for node in zi
        i = get(node_index, node, 0)
        i == 0 && throw(ArgumentError("zero-injection terminal $node is earth-referenced or absent from Ybus"))
        haskey(fixed, i) && throw(ArgumentError("zero-injection terminal $node is fixed by an ideal source"))
        push!(constraint_nodes, i)
    end
    unique!(constraint_nodes)
    devices, device_nodes = _compile_exact_devices(exact_devices, node_index)
    # Ideal-source currents are free boundary reactions. A known device at a
    # source contributes current, but must not impose zero net source current.
    append!(constraint_nodes, (i for i in device_nodes if !haskey(fixed, i)))
    unique!(constraint_nodes)
    sort!(constraint_nodes)
    # A component sum is exactly implied when every constituent conductor
    # already has its own KCL equation. Avoid redundant equalities in NLP
    # backends as well as in the dense/sparse constrained steps.
    covered = Set(constraint_nodes)
    keep = [r for r in axes(returns, 1) if any(i -> !(i in covered), findnz(returns[r, :])[1])]
    returns = returns[keep, :]
    keep = [r for r in axes(returns,1) if !_se_nwinding_return_identity(net,node_index,returns[r,:],devices)]
    returns = returns[keep,:]

    incidence=spzeros(Float64,n,0)
    injection_map=Dict{TerminalID,Int}()
    if augmented
        unknown=_se_unknown_connections(connections,exact_devices,node_index,injection_connections)
        incidence=spzeros(Float64,n,length(unknown))
        for (k,c) in enumerate(unknown)
            injection_map[c.positive]=k
            i=node_index[c.positive];j=c.negative===nothing ? 0 : node_index[c.negative]
            incidence[i,k]+=1.; j==0 || (incidence[j,k]-=1.)
            haskey(fixed,i) || push!(constraint_nodes,i)
            j==0 || haskey(fixed,j) || push!(constraint_nodes,j)
        end
        unique!(constraint_nodes);sort!(constraint_nodes)
        returns=spzeros(Float64,0,n)
        groups=_SEPowerGroup[]
        specs=_se_current_measurements(specs,measurements,neutral,injection_map,exact_devices,node_index,2nf,length(unknown))
    end

    # A load-free electrical initialisation respects transformer ratios and
    # phase shifts. It is not an estimated operating state or extra information.
    rows = vcat(free_indices, n .+ free_indices)
    nominal_state = isempty(rows) ? Float64[] : Vector{Float64}(qr(M[rows, :]) \ (-fixed_current[rows]))
    keys = Tuple[_se_measurement_key(m) for m in measurements]
    if augmented
        nu=size(incidence,2)
        nominal_state=vcat(nominal_state,zeros(2nu))
        E=hcat(E,spzeros(Float64,2n,2nu));M=hcat(M,spzeros(Float64,2n,2nu))
    end
    SEStructure(report, nominal_state, nodes, node_index, sparse(ybus.Y), specs, keys, connections, groups, constraint_nodes, returns, devices,
                free_state_map, Dict(nodes[i] => v for (i, v) in fixed),
                E, M, copy(transpose(E)), copy(transpose(M)), fixed_voltage, fixed_current, incidence, injection_map, Dict{Any,Any}(), ReentrantLock())
end

function SEParameters(s::SEStructure, measurements::AbstractVector=Measurement[];
                      exact_devices=Any[], magnitude_epsilon::Real=0.0,
                      current_epsilon::Real=0.0,
                      voltage_min_model::Real=1e-3,
                      regularization_voltage::Union{Real,Nothing}=nothing,
                      continuation_alpha::Real=1.0, prior::Union{StatePrior,Nothing}=nothing)
    length(measurements) == length(s.measurement_pattern) ||
        throw(ArgumentError("SEParameters needs the same number of measurements used for compilation"))
    all(m -> m isa _SESupportedMeasurement, measurements) ||
        throw(ArgumentError("unsupported measurement type"))
    isequal(Tuple[_se_measurement_key(m) for m in measurements], s.measurement_keys) ||
        throw(ArgumentError("measurement kinds, locations, references, and row order must match compilation; recompile for a different measurement pattern"))
    epsmag = Float64(magnitude_epsilon)
    epsmag >= 0 && isfinite(epsmag) ||
        throw(ArgumentError("magnitude_epsilon must be finite and non-negative"))
    epscur = Float64(current_epsilon)
    epscur >= 0 && isfinite(epscur) ||
        throw(ArgumentError("current_epsilon must be finite and non-negative"))
    vmin = Float64(voltage_min_model)
    vreg = Float64(something(regularization_voltage, _se_default_regularization_voltage(s)))
    α = Float64(continuation_alpha)
    vmin > 0 && isfinite(vmin) || throw(ArgumentError("voltage_min_model must be finite and > 0"))
    vreg > 0 && isfinite(vreg) || throw(ArgumentError("regularization_voltage must be finite and > 0"))
    0 <= α <= 1 && isfinite(α) || throw(ArgumentError("continuation_alpha must lie in [0, 1]"))
    length(exact_devices) == length(s.device_pattern) ||
        throw(ArgumentError("SEParameters needs the exact_devices used for compilation"))
    updated_devices, _ = _compile_exact_devices(exact_devices, s.node_index)
    all(zip(updated_devices, s.device_pattern)) do (updated, compiled)
        updated.kind == compiled.kind && updated.positive == compiled.positive &&
            updated.negative == compiled.negative
    end || throw(ArgumentError("exact device kinds, connections, and order must match compilation; recompile for a different device pattern"))
    # Store one phasor per fixed Ybus node in the deterministic node order.
    fixed_by_node = fill(ComplexF64(NaN, NaN), length(s.nodes))
    for (node, v) in s.reference_map
        fixed_by_node[s.node_index[node]] = v
    end
    all(m -> m isa AbstractMeasurement, measurements) || throw(ArgumentError(
        "measurements must contain AbstractMeasurement values"))
    values = Float64[measurement_value(m) for m in measurements]
    sigmas = Float64[measurement_sigma(m) for m in measurements]
    isempty(measurements) && (values = Float64[]; sigmas = Float64[])
    powers, currents, admittances = _flatten_device_parameters(exact_devices)
    prior_indices = isnothing(prior) ? Int[] : copy(prior.indices)
    prior_values = isnothing(prior) ? Float64[] : copy(prior.values)
    prior_sigmas = isnothing(prior) ? Float64[] : copy(prior.sigmas)
    p = SEParameters(fixed_by_node, values, sigmas, epsmag, epscur, powers, currents, admittances,
                     vmin, vreg, α, prior_indices, prior_values, prior_sigmas)
    _validate_parameters(s, p)
    p
end

# The continuation's internal law is `conj(S)*V/(abs2(V) + vreg^2)`. It differs
# from the physical law only where `abs(V)` is comparable with `vreg`, so a
# millivolt value makes every stage numerically identical to the last one and
# the homotopy does nothing. The largest nominal conductor voltage makes the
# `α=0` stage a smooth, lightly loaded model defined at zero volts on every
# voltage level; devices on lower-voltage buses simply start closer to no load.
function _se_default_regularization_voltage(s::SEStructure)
    level = maximum(abs, values(s.reference_map); init=0.0)
    nf = length(s.free_state_map)
    for k in 1:nf
        level = max(level, hypot(s.nominal_state[k], s.nominal_state[nf + k]))
    end
    isfinite(level) && level > 0 ? level : 1e-3
end

"""Replace the stochastic state prior without recompiling network structure."""
function set_state_prior!(p::SEParameters, prior::Union{StatePrior,Nothing})
    if isnothing(prior)
        empty!(p.prior_indices); empty!(p.prior_values); empty!(p.prior_sigmas)
    else
        p.prior_indices = copy(prior.indices)
        p.prior_values = copy(prior.values)
        p.prior_sigmas = copy(prior.sigmas)
    end
    p
end

function _validate_parameters(s::SEStructure, p::SEParameters)
    length(p.fixed_voltages) == length(s.nodes) ||
        throw(ArgumentError("fixed_voltages must contain one entry per compiled Ybus node"))
    length(p.measurement_values) == length(s.measurement_pattern) ||
        throw(ArgumentError("measurement_values length does not match compiled measurement pattern"))
    length(p.covariance_values) == length(s.measurement_pattern) ||
        throw(ArgumentError("covariance_values length does not match compiled measurement pattern"))
    all(isfinite, p.measurement_values) || throw(ArgumentError("measurement values must be finite"))
    all(x -> isfinite(x) && x > 0, p.covariance_values) ||
        throw(ArgumentError("all measurement standard deviations must be finite and > 0"))
    p.magnitude_epsilon >= 0 && isfinite(p.magnitude_epsilon) ||
        throw(ArgumentError("magnitude_epsilon must be finite and non-negative"))
    p.current_epsilon >= 0 && isfinite(p.current_epsilon) ||
        throw(ArgumentError("current_epsilon must be finite and non-negative"))
    ndevice = sum((length(d.positive) for d in s.device_pattern); init=0)
    length(p.device_powers) == ndevice || throw(ArgumentError("device_powers length does not match compiled device pattern"))
    length(p.device_currents) == ndevice || throw(ArgumentError("device_currents length does not match compiled device pattern"))
    length(p.device_admittances) == ndevice || throw(ArgumentError("device_admittances length does not match compiled device pattern"))
    all(isfinite, p.device_powers) && all(isfinite, p.device_currents) && all(isfinite, p.device_admittances) ||
        throw(ArgumentError("device powers, currents, and admittances must be finite"))
    p.voltage_min_model > 0 && isfinite(p.voltage_min_model) ||
        throw(ArgumentError("voltage_min_model must be finite and > 0"))
    p.regularization_voltage > 0 && isfinite(p.regularization_voltage) ||
        throw(ArgumentError("regularization_voltage must be finite and > 0"))
    0 <= p.continuation_alpha <= 1 && isfinite(p.continuation_alpha) ||
        throw(ArgumentError("continuation_alpha must lie in [0, 1]"))
    length(p.prior_indices) == length(p.prior_values) == length(p.prior_sigmas) ||
        throw(ArgumentError("state prior indices, values, and sigmas must have equal length"))
    nstate = size(s.voltage_state_jacobian, 2)
    all(i -> 1 <= i <= nstate, p.prior_indices) ||
        throw(ArgumentError("state prior index is outside the compiled state"))
    all(isfinite, p.prior_values) || throw(ArgumentError("state prior values must be finite"))
    all(σ -> isfinite(σ) && σ > 0, p.prior_sigmas) ||
        throw(ArgumentError("state prior sigmas must be finite and > 0"))
    return nothing
end

function _se_parts(s::SEStructure, p::SEParameters, x::AbstractVector{<:Real})
    length(x) == size(s.voltage_state_jacobian, 2) ||
        throw(DimensionMismatch("state has length $(length(x)); expected $(size(s.voltage_state_jacobian, 2))"))
    _validate_parameters(s, p)
    all(isfinite, x) || throw(ArgumentError("state entries must be finite"))
    # Fixed source values are deliberately read from parameters: time-series
    # source updates retain the compilation and all Jacobian sparsity.
    b = copy(s.fixed_voltage_state)
    for node in keys(s.reference_map)
        i = s.node_index[node]
        v = p.fixed_voltages[i]
        (isfinite(real(v)) && isfinite(imag(v))) ||
            throw(ArgumentError("fixed source phasor at node $node must be finite"))
        b[i] = real(v); b[length(s.nodes) + i] = imag(v)
    end
    u = b + s.voltage_state_jacobian * x
    n = length(s.nodes)
    # `fixed_current_state` was compiled from the original source phasors. Source
    # phasors are mutable parameters, so recompute their YV contribution here;
    # otherwise updated voltages and currents describe different network states.
    vfixed = ComplexF64.(b[1:n] .+ im .* b[n+1:end])
    ifixed = s.passive_pattern * vfixed
    q = Vector{Float64}(vcat(real(ifixed), imag(ifixed)) +
                        s.current_state_jacobian * x)
    u[1:n], u[n+1:end], q[1:n], q[n+1:end]
end

function _measurement_value(spec, vr, vi, ir, ii, epsmag)
    i, j = spec.terminal, spec.reference
    dvr = (i == 0 ? 0.0 : vr[i]) - (j == 0 ? 0.0 : vr[j])
    dvi = (i == 0 ? 0.0 : vi[i]) - (j == 0 ? 0.0 : vi[j])
    measurement_prediction(spec.kind, dvr, dvi; ir=i == 0 ? 0.0 : ir[i], ii=i == 0 ? 0.0 : ii[i],
                           magnitude_epsilon=epsmag)
end

function _branch_measurement_value(spec::_SEBranchMeasurementSpec, vr, vi, epsmag)
    br = 0.0; bi = 0.0
    for (k, node) in enumerate(spec.nodes)
        node == 0 && continue
        y = spec.yrow[k]
        br += real(y) * vr[node] - imag(y) * vi[node]
        bi += imag(y) * vr[node] + real(y) * vi[node]
    end
    vrr = spec.conductor == 0 ? 0.0 : vr[spec.conductor]
    vii = spec.conductor == 0 ? 0.0 : vi[spec.conductor]
    if spec.reference != 0
        vrr -= vr[spec.reference]; vii -= vi[spec.reference]
    end
    measurement_prediction(spec.kind, vrr, vii; ir=br, ii=bi,
                           magnitude_epsilon=epsmag)
end

function _branch_measurement_jacobian(spec::_SEBranchMeasurementSpec, s::SEStructure, vr, vi, epsmag)
    E = s.voltage_state_jacobian
    n = length(vr); ns = size(E, 2)
    jir = spzeros(Float64, ns); jii = spzeros(Float64, ns)
    br = 0.0; bi = 0.0
    for (k, node) in enumerate(spec.nodes)
        node == 0 && continue
        y = spec.yrow[k]; G, B = real(y), imag(y)
        br += G * vr[node] - B * vi[node]; bi += B * vr[node] + G * vi[node]
        jir .+= G .* s.voltage_state_rows[:, node] .- B .* s.voltage_state_rows[:, n + node]
        jii .+= B .* s.voltage_state_rows[:, node] .+ G .* s.voltage_state_rows[:, n + node]
    end
    spec.kind === :ire && return br, jir
    spec.kind === :iim && return bi, jii
    if spec.kind === :imag
        # `current_epsilon` smooths |I| the way `magnitude_epsilon` smooths |V|.
        # They are SEPARATE fields because they are separate physical
        # quantities: one is a voltage in volts, the other a current in amperes,
        # and no single number is meaningful for both on a mixed :vmag/:imag
        # dataset. The value and the derivative must use the same smoothed
        # magnitude, or the analytic Jacobian stops being the Jacobian of the
        # evaluated residual.
        mag = sqrt(br^2 + bi^2 + epsmag^2)
        mag == 0 && all(iszero, jir) && all(iszero, jii) && return mag, spzeros(Float64, ns)
        mag > 0 || throw(DomainError(mag,
            "branch-current magnitude derivative is undefined at zero current; " *
            "set `current_epsilon > 0` (in amperes; see SEParameters) to smooth it"))
        return mag, (br .* jir .+ bi .* jii) ./ mag
    end
    i, j = spec.conductor, spec.reference
    vrr = (i == 0 ? 0.0 : vr[i]) - (j == 0 ? 0.0 : vr[j])
    vii = (i == 0 ? 0.0 : vi[i]) - (j == 0 ? 0.0 : vi[j])
    jvr = i == 0 ? spzeros(Float64, ns) : s.voltage_state_rows[:, i]
    jvi = i == 0 ? spzeros(Float64, ns) : s.voltage_state_rows[:, n + i]
    if j != 0
        jvr -= s.voltage_state_rows[:, j]; jvi -= s.voltage_state_rows[:, n + j]
    end
    spec.kind === :pflow && return vrr * br + vii * bi,
        br .* jvr .+ bi .* jvi .+ vrr .* jir .+ vii .* jii
    spec.kind === :qflow && return vii * br - vrr * bi,
        br .* jvi .- bi .* jvr .+ vii .* jir .- vrr .* jii
    error("unsupported branch measurement kind $(spec.kind)")
end

function _power_current_and_derivative(S, vr, vi, p::SEParameters)
    iszero(S) && return (0.,0.,0.,0.,0.,0.)
    d = vr^2 + vi^2
    if p.continuation_alpha > 0 && sqrt(d) < p.voltage_min_model
        throw(DomainError(sqrt(d), "constant-power device voltage is below voltage_min_model"))
    end
    P, Q = real(S), imag(S)
    nr = P * vr + Q * vi
    ni = P * vi - Q * vr
    dreg = d + p.regularization_voltage^2
    α = p.continuation_alpha
    denom = α == 1 ? d : dreg
    jr = nr / denom; ji = ni / denom
    djr_dvr = (P * denom - 2vr * nr) / denom^2
    djr_dvi = (Q * denom - 2vi * nr) / denom^2
    dji_dvr = (-Q * denom - 2vr * ni) / denom^2
    dji_dvi = (P * denom - 2vi * ni) / denom^2
    if 0 < α < 1
        # Continuation blends a smooth internal law with the physical law.  A
        # caller must finish at α=1 before accepting the final estimate.
        er = nr / d; ei = ni / d
        der_vr = (P * d - 2vr * nr) / d^2
        der_vi = (Q * d - 2vi * nr) / d^2
        dei_vr = (-Q * d - 2vr * ni) / d^2
        dei_vi = (P * d - 2vi * ni) / d^2
        jr = (1 - α) * jr + α * er; ji = (1 - α) * ji + α * ei
        djr_dvr = (1 - α) * djr_dvr + α * der_vr
        djr_dvi = (1 - α) * djr_dvi + α * der_vi
        dji_dvr = (1 - α) * dji_dvr + α * dei_vr
        dji_dvi = (1 - α) * dji_dvi + α * dei_vi
    end
    jr, ji, djr_dvr, djr_dvi, dji_dvr, dji_dvi
end

function _device_parts(s::SEStructure, p::SEParameters, vr, vi; derivatives::Bool=true)
    n = length(s.nodes); ns = size(s.voltage_state_jacobian, 2)
    dr = zeros(Float64, n); di = zeros(Float64, n)
    Jdr = spzeros(Float64, n, ns); Jdi = spzeros(Float64, n, ns)
    E = s.voltage_state_jacobian
    for device in s.device_pattern
        for (branch_index, k) in enumerate(device.parameter_range)
            i, j = device.positive[branch_index], device.negative[branch_index]
            dvr = vr[i] - (j == 0 ? 0.0 : vr[j])
            dvi = vi[i] - (j == 0 ? 0.0 : vi[j])
            if derivatives
                jdvr = s.voltage_state_rows[:, i]; jdvi = s.voltage_state_rows[:, n + i]
                if j != 0
                    jdvr -= s.voltage_state_rows[:, j]; jdvi -= s.voltage_state_rows[:, n + j]
                end
            end
            jr = ji = djr_dvr = djr_dvi = dji_dvr = dji_dvi = 0.0
            if device.kind === :constant_power || device.kind === :zip
                jr, ji, djr_dvr, djr_dvi, dji_dvr, dji_dvi =
                    _power_current_and_derivative(p.device_powers[k], dvr, dvi, p)
            end
            if device.kind === :constant_magnitude_current
                cr,ci,ca,cb,da,db=_se_voltage_following_current(p.device_currents[k],dvr,dvi)
                jr+=cr;ji+=ci;djr_dvr+=ca;djr_dvi+=cb;dji_dvr+=da;dji_dvi+=db
            elseif device.kind === :constant_current || device.kind === :zip
                I = p.device_currents[k]
                jr += real(I); ji += imag(I)
            end
            if device.kind === :zip
                Y = p.device_admittances[k]
                G, B = real(Y), imag(Y)
                jr += G * dvr - B * dvi; ji += B * dvr + G * dvi
                djr_dvr += G; djr_dvi -= B; dji_dvr += B; dji_dvi += G
            end
            dr[i] += jr; di[i] += ji
            if derivatives
                gjr = djr_dvr .* jdvr .+ djr_dvi .* jdvi
                gji = dji_dvr .* jdvr .+ dji_dvi .* jdvi
                Jdr[i, :] += gjr; Jdi[i, :] += gji
            end
            if j != 0
                dr[j] -= jr; di[j] -= ji
                if derivatives
                    Jdr[j, :] -= gjr; Jdi[j, :] -= gji
                end
            end
        end
    end
    dr, di, Jdr, Jdi
end

function _se_check_profile_voltage(s, p, vr, vi)
    for group in s.power_groups
        row = first(group.customers[findfirst(!isempty, group.customers)])
        spec = s.measurement_pattern[row]
        i, j = spec.terminal, spec.reference
        dv = complex(vr[i], vi[i]) - (j == 0 ? 0im : complex(vr[j], vi[j]))
        abs(dv) >= p.voltage_min_model || throw(DomainError(abs(dv),
            "merged-customer power profiling voltage is below voltage_min_model"))
    end
    nothing
end

"""
    evaluate_state_estimator(structure, parameters, x) -> SEEvaluation

Evaluate SI phasors, whitened stochastic residuals `(h(x)-z)/σ`, and exact
zero-injection, device, and return-current KCL residuals. The constraint vector
is never whitened or otherwise softened.
"""
function evaluate_state_estimator(s::SEStructure, p::SEParameters, x::AbstractVector{<:Real})
    vr, vi, ir, ii = _se_parts(s, p, x)
    _se_check_profile_voltage(s, p, vr, vi)
    dir, dii, _, _ = _device_parts(s, p, vr, vi; derivatives=false)
    predicted = [spec isa _SECurrentPowerSpec ? _se_current_power(spec,vr,vi,x)[1] :
                 spec isa _SEKnownPowerSpec ? _se_known_power(spec,vr,vi,p)[1] :
                 _se_spec_value(spec, vr, vi, ir, ii, p) for spec in s.measurement_pattern]
    balance_real=ir+dir
    balance_imag=ii+dii
    if !isempty(s.injection_state_map)
        nv=2length(s.free_state_map);nu=size(s.injection_incidence,2)
        balance_real-=s.injection_incidence*x[nv+1:nv+nu]
        balance_imag-=s.injection_incidence*x[nv+nu+1:nv+2nu]
    end
    offsets, factors, _ = _se_power_profile(s.power_groups, p.measurement_values, p.covariance_values)
    offsets === nothing || (predicted = offsets + factors .* predicted)
    measurement_residual = (predicted .- p.measurement_values) ./ p.covariance_values
    prior_residual = (Float64.(x[p.prior_indices]) .- p.prior_values) ./ p.prior_sigmas
    residual = vcat(measurement_residual, prior_residual)
    constraints = Vector{Float64}(undef, _se_constraint_count(s))
    for (k, i) in enumerate(s.constraint_pattern)
        constraints[2k - 1] = balance_real[i]
        constraints[2k] = balance_imag[i]
    end
    if size(s.return_current_pattern, 1) > 0
        rr = s.return_current_pattern * balance_real
        ri = s.return_current_pattern * balance_imag
        offset = 2length(s.constraint_pattern)
        for k in eachindex(rr)
            constraints[offset + 2k - 1] = rr[k]
            constraints[offset + 2k] = ri[k]
        end
    end
    SEEvaluation(ComplexF64.(vr .+ im .* vi), ComplexF64.(ir .+ im .* ii),
                 ComplexF64.(dir .+ im .* dii),
                 predicted, residual, prior_residual, constraints)
end

function _se_append_row!(rows, cols, vals, row, values::SparseVector)
    indices, data = findnz(values)
    for (j, value) in zip(indices, data)
        iszero(value) && continue
        push!(rows, row); push!(cols, j); push!(vals, value)
    end
end

"""Sparse analytic Jacobian of whitened measurement and prior residuals.
Use `collect(Float64, H)` if a downstream routine requires a dense matrix.
"""
function residual_jacobian(s::SEStructure, p::SEParameters, x::AbstractVector{<:Real})
    vr, vi, ir, ii = _se_parts(s, p, x)
    _se_check_profile_voltage(s, p, vr, vi)
    n = length(s.nodes)
    E = s.voltage_state_jacobian
    M = s.current_state_jacobian
    nstate = size(E, 2)
    rows = Int[]; cols = Int[]; vals = Float64[]
    _, factors, _ = _se_power_profile(s.power_groups, p.measurement_values, p.covariance_values)
    for (row, spec) in enumerate(s.measurement_pattern)
        if spec isa Union{_SECurrentPowerSpec,_SEKnownPowerSpec}
            value,g=_se_power_state_jacobian(spec,s,p,x,vr,vi)
            _se_append_row!(rows,cols,vals,row,g./p.covariance_values[row])
            continue
        end
        if spec isa _SEFunctionalSpec
            Jrow = _se_functional_jacobian(spec, s, vr, vi)
            _se_append_row!(rows, cols, vals, row, Jrow ./ p.covariance_values[row])
            continue
        end
        if spec isa _SEBranchMeasurementSpec
            _, Jrow = _branch_measurement_jacobian(spec, s, vr, vi, p.current_epsilon)
            _se_append_row!(rows, cols, vals, row, Jrow ./ p.covariance_values[row])
            continue
        end
        i, j = spec.terminal, spec.reference
        jdvr = i == 0 ? spzeros(Float64, nstate) : s.voltage_state_rows[:, i]
        jdvi = i == 0 ? spzeros(Float64, nstate) : s.voltage_state_rows[:, n + i]
        if j != 0
            jdvr .-= s.voltage_state_rows[:, j]; jdvi .-= s.voltage_state_rows[:, n + j]
        end
        dvr = (i == 0 ? 0.0 : vr[i]) - (j == 0 ? 0.0 : vr[j])
        dvi = (i == 0 ? 0.0 : vi[i]) - (j == 0 ? 0.0 : vi[j])
        if spec.kind === :vr
            Jrow = jdvr
        elseif spec.kind === :vi
            Jrow = jdvi
        elseif spec.kind === :vmag
            mag = sqrt(dvr^2 + dvi^2 + p.magnitude_epsilon^2)
            if mag == 0 && all(iszero, jdvr) && all(iszero, jdvi)
                Jrow = spzeros(Float64, nstate)
            else
                mag > 0 || throw(DomainError(mag, "voltage-magnitude derivative is undefined at zero; set magnitude_epsilon > 0"))
                Jrow = (dvr .* jdvr .+ dvi .* jdvi) ./ mag
            end
        elseif spec.kind in (:ire, :iim, :imag)
            jr = s.current_state_rows[:, i]; ji = s.current_state_rows[:, n + i]
            if spec.kind === :imag
                mag = sqrt(ir[i]^2 + ii[i]^2 + p.current_epsilon^2)
                if mag == 0 && all(iszero, jr) && all(iszero, ji)
                    Jrow = spzeros(Float64, nstate)
                else
                    mag > 0 || throw(DomainError(mag, "net-current magnitude derivative is undefined at zero; set current_epsilon > 0"))
                    Jrow = (ir[i] .* jr .+ ii[i] .* ji) ./ mag
                end
            else
                Jrow = spec.kind === :ire ? jr : ji
            end
        elseif i == 0
            Jrow = spzeros(Float64, nstate)
        elseif spec.kind === :pinj
            Jrow = ir[i] .* jdvr .+ ii[i] .* jdvi .+
                         dvr .* s.current_state_rows[:, i] .+ dvi .* s.current_state_rows[:, n + i]
        elseif spec.kind === :qinj
            Jrow = ir[i] .* jdvi .- ii[i] .* jdvr .+
                         dvi .* s.current_state_rows[:, i] .- dvr .* s.current_state_rows[:, n + i]
        end
        factor = factors === nothing ? 1.0 : factors[row]
        _se_append_row!(rows, cols, vals, row, (factor / p.covariance_values[row]) .* Jrow)
    end
    for (offset, i) in enumerate(p.prior_indices)
        push!(rows, length(s.measurement_pattern) + offset)
        push!(cols, i); push!(vals, 1.0 / p.prior_sigmas[offset])
    end
    sparse(rows, cols, vals, length(s.measurement_pattern) + length(p.prior_indices), nstate)
end

"""Sparse analytic Jacobian of exact zero-injection, device, and return-current constraints."""
function constraint_jacobian(s::SEStructure, p::SEParameters, x::AbstractVector{<:Real})
    vr, vi, _, _ = _se_parts(s, p, x)
    _, _, Jdr, Jdi = _device_parts(s, p, vr, vi)
    n = length(s.nodes)
    if !isempty(s.injection_state_map)
        nv=2length(s.free_state_map);nu=size(s.injection_incidence,2)
        Jdr[:,nv+1:nv+nu]-=s.injection_incidence
        Jdi[:,nv+nu+1:nv+2nu]-=s.injection_incidence
    end
    rows = Int[]; cols = Int[]; vals = Float64[]
    for (k, i) in enumerate(s.constraint_pattern)
        _se_append_row!(rows, cols, vals, 2k - 1, s.current_state_rows[:, i] + Jdr[i, :])
        _se_append_row!(rows, cols, vals, 2k, s.current_state_rows[:, n + i] + Jdi[i, :])
    end
    if size(s.return_current_pattern, 1) > 0
        Jr = s.return_current_pattern * (s.current_state_jacobian[1:n, :] + Jdr)
        Ji = s.return_current_pattern * (s.current_state_jacobian[n+1:2n, :] + Jdi)
        offset = 2length(s.constraint_pattern)
        for k in axes(Jr, 1)
            _se_append_row!(rows, cols, vals, offset + 2k - 1, Jr[k, :])
            _se_append_row!(rows, cols, vals, offset + 2k, Ji[k, :])
        end
    end
    sparse(rows, cols, vals, _se_constraint_count(s), size(s.current_state_jacobian, 2))
end

# ── dense composite-step reference solver ───────────────────────────────────

# Invalid tolerances must fail before a convergence test can mistake an
# infeasible initial state for a result (notably norm(c) <= Inf). Both solver
# paths use the same Float64 numerical contracts.
function _se_validate_solver_options(; max_iterations, initial_radius, max_radius,
                                      penalty, acceptance_threshold, constraint_tolerance,
                                      constraint_rtol, optimality_tolerance, min_radius, rank_rtol)
    max_iterations > 0 || throw(ArgumentError("max_iterations must be positive"))
    for (name, value) in pairs((; initial_radius, max_radius, penalty, min_radius))
        v = Float64(value)
        isfinite(v) && v > 0 || throw(ArgumentError("$name must be finite and > 0"))
    end
    initial_radius <= max_radius || throw(ArgumentError("require initial_radius ≤ max_radius"))
    0 < acceptance_threshold < 1 || throw(ArgumentError("acceptance_threshold must lie in (0, 1)"))
    for (name, value) in pairs((; constraint_tolerance, constraint_rtol, optimality_tolerance, rank_rtol))
        v = Float64(value)
        isfinite(v) && v >= 0 || throw(ArgumentError("$name must be finite and non-negative"))
    end
    nothing
end

# Projection onto a computed null space introduces roundoff proportional to the
# ORIGINAL operator. If H*Z is mathematically zero, a threshold relative only to
# H*Z promotes that roundoff to information and invents gauge observability.
#
# `rtol` is a conditioning threshold: a direction counts as numerically
# unidentified once its singular value falls below `rtol * smax`. It is NOT
# multiplied by the matrix dimension. Only the round-off floors scale with
# dimension; scaling the conditioning threshold as well declared well-posed
# feeders rank deficient merely because they were large (a fully metered
# 200-bus four-wire chain has cond(H*Z) near 7e4).
function _se_rank_tolerance(A, smax, rtol, reference_scale)
    dimension = max(size(A)...)
    max(Float64(rtol) * smax, eps(Float64) * dimension * smax,
        8eps(Float64) * dimension * reference_scale, eps(Float64))
end

# Residual-orthogonality stationarity for nonlinear least squares. With `d`
# the Gauss--Newton change of the whitened residual on the feasible tangent
# space, `norm(d) / norm(r)` is the cosine of the angle between the residual
# and the range of the reduced Jacobian, and `norm(d)^2 / 2` is the objective
# reduction still predicted. Below `sqrt(8eps) * norm(r)` that reduction cannot
# be resolved in double precision, so a tighter request is floored there
# instead of letting the trust region collapse on round-off at the optimum.
_se_orthogonality_tolerance(tol) = max(Float64(tol), sqrt(8eps(Float64)))
_se_orthogonality(change, r) = norm(change) / max(1.0, norm(r))
_se_orthogonal(change, r, tol) =
    _se_orthogonality(change, r) <= _se_orthogonality_tolerance(tol)

# A trust region that collapses at a feasible point while the Gauss--Newton
# model predicts a relative objective reduction below `sqrt(eps)` has reached
# the evaluation noise of the residual (`Y*V` cancellation makes that noise far
# larger than `eps`). No further progress is measurable, so this is convergence
# in the MINPACK `ftol` sense rather than a failure. `norm(d)^2/2 <=
# sqrt(eps) * norm(r)^2/2` gives the bound on the orthogonality measure.
const _SE_STALL_ORTHOGONALITY = sqrt(sqrt(eps(Float64)))

function _se_rank_nullspace(A::AbstractMatrix{<:Real}; rtol::Real=sqrt(eps(Float64)), reference_scale::Real=0.0)
    n = size(A, 2)
    size(A, 1) == 0 && return (0, Matrix{Float64}(I, n, n))
    F = svd(collect(Float64, A); full=size(A, 1) < size(A, 2))
    smax = isempty(F.S) ? 0.0 : maximum(F.S)
    tol = _se_rank_tolerance(A, smax, rtol, reference_scale)
    rank = count(>(tol), F.S)
    # `collect` deliberately avoids `Matrix(...)`: OpenDSSDirect extends that
    # constructor for its parser enum, which makes the unparameterised call
    # ambiguous on supported Julia versions.
    rank, collect(F.V[:, rank+1:end])
end

# Once equations meet the requested numerical tolerance, roundoff in Y*V
# must not compete with the final objective improvement. The same deadband is
# used in predicted/actual reductions; convergence still checks norm(c) itself.
_se_violation(c, ctol) = max(norm(c) - ctol, 0.0)
_se_merit(e::SEEvaluation, μ, ctol=0.0) =
    0.5 * sum(abs2, e.residual) + μ * _se_violation(e.constraints, ctol)
function _se_merit_reduction(e::SEEvaluation, trial::SEEvaluation, μ, ctol)
    # Difference of squares without subtracting two nearly equal objectives.
    objective = 0.5 * dot(e.residual - trial.residual, e.residual + trial.residual)
    objective + μ * (_se_violation(e.constraints, ctol) - _se_violation(trial.constraints, ctol))
end

# A characteristic magnitude, in amperes, for the terms summed into an exact
# KCL equation.  The constraint residual is a difference of `Y*V` products, so
# the smallest value it can reach in double precision is about `eps` times this
# — a quantity that spans many orders of magnitude across real networks (a
# 230 V feeder with 20 S conductors sits near 5e3; a 132 kV feeder with short
# 20 kS segments near 3e9).  An absolute tolerance in SI amperes is therefore
# achievable on one network and unreachable on another that is electrically
# identical in per unit.
function _se_current_scale(s::SEStructure, p::SEParameters)
    ymax = isempty(nonzeros(s.passive_pattern)) ? 0.0 : maximum(abs, nonzeros(s.passive_pattern))
    finite = p.fixed_voltages[isfinite.(real.(p.fixed_voltages))]
    vmax = maximum(abs, finite; init=0.0)
    scale = ymax * vmax
    isfinite(scale) && scale > 0 ? scale : 1.0
end

# Effective feasibility tolerance: the absolute request acts as a floor, and the
# relative term takes over once round-off in `Y*V` alone exceeds it.
_se_constraint_tolerance(atol, rtol, scale) = max(Float64(atol), Float64(rtol) * scale)

# First-order stationarity on the feasible tangent space, in whitened-residual
# units. With `B = H*Z`, `B*(B\r)` is the Gauss--Newton change of the residual
# that a feasible step could still make, and `norm(B*(B\r))^2/2` is the
# objective reduction it predicts. Dividing by `max(1, norm(r))` gives the
# cosine of the angle between `r` and the range of `B` once the residual is
# large. The measure is invariant to the choice of tangent basis and is not
# loosened by one very precise measurement row: a test on `norm(Z'H'r)` divided
# by a global Jacobian norm stopped at non-optimal points whenever standard
# deviations spanned several orders of magnitude.
function _se_stationarity(H, Z, r; rtol=sqrt(eps(Float64)))
    size(Z, 2) == 0 && return 0.0
    B = H * Z
    _se_orthogonality(B * _se_least_squares(B, r; rtol), r)
end
_se_stationary(H, Z, r, tol; rtol=sqrt(eps(Float64))) =
    _se_stationarity(H, Z, r; rtol) <= _se_orthogonality_tolerance(tol)

# Jacobian assembly can legitimately hit an undefined magnitude derivative: a
# `:vmag` row at exactly zero volts, or an `:imag` row on a line carrying
# exactly zero current (the classic flat-start failure of ampere measurements).
# That is a property of the measurement set at this point, so a solver reports
# it as a status; it must not throw out of the caller's solve.
function _se_jacobians(s::SEStructure, p::SEParameters, x::AbstractVector{<:Real})
    try
        return (residual_jacobian(s, p, x), constraint_jacobian(s, p, x))
    catch err
        err isa DomainError || rethrow()
        return nothing
    end
end

# A truncated SVD handles square singular, rectangular, and empty systems with
# the same numerical-rank convention as the reported diagnostics.
function _se_least_squares(A, b; rtol=sqrt(eps(Float64)))
    F = svd(collect(Float64, A); full=false)
    smax = maximum(F.S; init=0.0)
    tol = max(rtol * smax, eps(Float64) * max(size(A)...) * smax, eps(Float64))
    keep = findall(>(tol), F.S)
    isempty(keep) && return zeros(Float64, size(A, 2))
    F.V[:, keep] * ((F.U[:, keep]' * b) ./ F.S[keep])
end

function _se_trial_evaluation(s, p, x)
    try
        evaluate_state_estimator(s, p, x)
    catch err
        err isa DomainError || rethrow()
        nothing
    end
end

# Invalid initial states have no physical evaluation. NaNs prevent accidentally
# using a fabricated zero residual or voltage as a valid result.
function _se_invalid_evaluation(s, p)
    n = length(s.nodes)
    SEEvaluation(fill(ComplexF64(NaN, NaN), n), fill(ComplexF64(NaN, NaN), n),
        fill(ComplexF64(NaN, NaN), n), fill(NaN, length(s.measurement_pattern)),
        fill(NaN, length(s.measurement_pattern) + length(p.prior_indices)),
        fill(NaN, length(p.prior_indices)), fill(NaN, _se_constraint_count(s)))
end

# A first-order stationary point can be a maximum when magnitude rows have
# zero derivative. Check the reduced Lagrangian Hessian by central differences
# at nonzero-residual nonlinear stationary points. This is a numerical rejection
# test for negative curvature, not a proof of a strict or global minimum.
function _se_checked_status(s, p, x, e, H, C, Z, status; rank_rtol=sqrt(eps(Float64)))
    regularized_constraint = any(d -> d.kind in (:constant_power,:zip) && any(!iszero,p.device_powers[d.parameter_range]),s.device_pattern)
    nonlinear_constraint = regularized_constraint || any(d -> d.kind===:constant_magnitude_current &&
        any(!iszero,p.device_currents[d.parameter_range]),s.device_pattern)
    # Convergence of the homotopy's internal device law is useful to advance a
    # stage, but cannot be published as an estimate of the physical network.
    if p.continuation_alpha < 1 && regularized_constraint
        status = :converged_regularized
    end
    tangent = size(Z, 2)
    tangent == 0 && return status
    nonlinear_measurement = any(spec -> spec.kind in (:vmag, :pinj, :qinj, :imag, :pflow, :qflow, :functional), s.measurement_pattern)
    (!nonlinear_measurement && !nonlinear_constraint) && return status
    norm(e.residual) <= 1e-7 && return status
    multipliers = _se_least_squares(C', -(H' * e.residual); rtol=rank_rtol)
    h = cbrt(eps(Float64)) * max(1.0, norm(x, Inf))
    # Reduced Lagrangian Hessian applied to one tangent vector, by a central
    # difference of the Lagrangian gradient. `nothing` reports a failed domain.
    function hessian_product(v)
        direction = Z * v
        gradients = Vector{Vector{Float64}}()
        for sign in (-1, 1)
            point = x + (sign * h) .* direction
            value = _se_trial_evaluation(s, p, point)
            value === nothing && return nothing
            jac = _se_jacobians(s, p, point)
            jac === nothing && return nothing
            push!(gradients, Vector{Float64}(jac[1]' * value.residual + jac[2]' * multipliers))
        end
        Z' * ((gradients[2] - gradients[1]) / (2h))
    end
    if tangent > _SE_CURVATURE_DENSE_LIMIT
        return _se_lanczos_curvature_status(hessian_product, tangent, status)
    end
    reduced_hessian = zeros(Float64, tangent, tangent)
    for j in 1:tangent
        unit = zeros(Float64, tangent); unit[j] = 1.0
        column = hessian_product(unit)
        column === nothing && return :curvature_check_failed
        reduced_hessian[:, j] = column
    end
    curvature = Symmetric((reduced_hessian + reduced_hessian') / 2)
    threshold = 1e-5 * max(1.0, opnorm(curvature, Inf))
    eigmin(curvature) < -threshold ? :stationary_not_minimum : status
end

# The exact check needs two Jacobian evaluations per tangent direction, which
# dominated every solver's runtime on feeders with thousands of states. Above
# this dimension use a fixed number of Lanczos steps instead. A Ritz value never
# lies below the smallest eigenvalue, so a clearly negative one still
# establishes negative curvature; failing to find one is weaker evidence than
# the exact small-case test, and remains a rejection test, never a proof.
const _SE_CURVATURE_DENSE_LIMIT = 64
const _SE_CURVATURE_LANCZOS_STEPS = 40

function _se_lanczos_curvature_status(hessian_product, tangent, status)
    steps = min(tangent, _SE_CURVATURE_LANCZOS_STEPS)
    basis = zeros(Float64, tangent, steps)
    # Deterministic, non-sparse start: no direction is favoured or excluded.
    v = [cos(0.7 + 1.3k) for k in 1:tangent]
    v ./= norm(v)
    alphas = Float64[]; betas = Float64[]
    for k in 1:steps
        basis[:, k] = v
        w = hessian_product(v)
        w === nothing && return :curvature_check_failed
        push!(alphas, dot(v, w))
        # Full reorthogonalisation: a finite-difference operator is only
        # approximately symmetric and the basis is small.
        w -= basis[:, 1:k] * (basis[:, 1:k]' * w)
        w -= basis[:, 1:k] * (basis[:, 1:k]' * w)
        beta = norm(w)
        (k == steps || beta <= 1e-12 * max(1.0, maximum(abs, alphas))) && break
        push!(betas, beta)
        v = w / beta
    end
    ritz = eigvals(SymTridiagonal(alphas, betas[1:length(alphas)-1]))
    threshold = 1e-5 * max(1.0, maximum(abs, ritz))
    minimum(ritz) < -threshold ? :stationary_not_minimum : status
end

function _se_scaled_normal_step(C, c, scale, radius; rank_rtol=sqrt(eps(Float64)))
    isempty(c) && return zeros(Float64, size(C, 2))
    Cs = C * Diagonal(1.0 ./ scale)
    y = -_se_least_squares(Cs, c; rtol=rank_rtol)
    ny = norm(y)
    ny > radius && ny > 0 && (y .*= radius / ny)
    y ./ scale
end

function _se_soc_step(C, defect, scale, radius; rank_rtol=sqrt(eps(Float64)))
    isempty(defect) && return zeros(Float64, size(C, 2))
    y = _se_least_squares(C * Diagonal(1.0 ./ scale), defect; rtol=rank_rtol)
    ny = norm(y)
    ny > radius && ny > 0 && (y .*= radius / ny)
    y ./ scale
end

function _se_history_entry(iteration, radius, merit, e; penalty)
    (iteration=iteration, radius=radius, merit=merit,
     measurement_objective=sum(abs2, view(e.residual, 1:length(e.predicted))),
     prior_objective=sum(abs2, e.prior_residual),
     penalty=penalty, constraint_norm=norm(e.constraints))
end

"""
    solve_compiled_state_estimator(structure, parameters, x0; kwargs...)
        -> ConstrainedStateEstimationResult

Dense reference implementation of the plan's equality-constrained
Gauss--Newton method.  It uses a scaled Byrd--Omojokun composite step: a normal
least-squares step for exact-equation violation, followed by a null-space
tangential measurement step.  An exact-penalty merit function globalises both
quantities; rejected nonlinear constraint steps receive one trust-region-limited
second-order correction before the radius contracts.

This intentionally transparent solver is for small-system verification.  It
uses dense SVD rank/null-space diagnostics; the compiled evaluator preserves the
sparsity used by [`solve_sparse_state_estimator`](@ref), the sparse
Hachtel-system implementation for larger networks.

# Keywords
- `max_iterations=100`.
- `optimality_tolerance=1e-6` — first-order stationarity. The Gauss--Newton
  change of the whitened residual on the feasible tangent space, divided by
  `max(1, norm(r))`, must fall below it; the threshold is floored at
  `sqrt(8eps)`. The test does not depend on the tangent basis or on how
  standard deviations differ between rows. A trust region that collapses
  at a feasible point where the model predicts a relative objective reduction
  below `sqrt(eps)` is also reported as converged: the residual evaluation has
  reached its round-off noise.
- `constraint_tolerance=1e-8` (amperes), `constraint_rtol=1e-11` — exact
  equations are satisfied when `norm(c) <= max(atol, rtol * current_scale)`.
- `rank_rtol=sqrt(eps())` — singular values below `rank_rtol * σmax` are
  treated as zero in steps and in the rank/observability status. The threshold
  is not multiplied by the matrix dimension.
- `initial_radius=0.25`, `max_radius=4.0`, `min_radius=1e-10` — scaled
  trust-region radii (`initial_radius ≤ max_radius`); one unit is one nominal
  voltage. `normal_fraction=0.8` is the share available to the normal step.
- `penalty=10.0` — initial exact-penalty weight; `acceptance_threshold=0.1`
  in `(0, 1)` is the actual/predicted reduction ratio required to accept.
"""
function _solve_compiled_state_estimator(s::SEStructure, p::SEParameters,
                                        x0::AbstractVector{<:Real};
                                        max_iterations::Integer=100,
                                        initial_radius::Real=0.25,
                                        max_radius::Real=4.0,
                                        normal_fraction::Real=0.8,
                                        penalty::Real=10.0,
                                        acceptance_threshold::Real=0.1,
                                        constraint_tolerance::Real=1e-8,
                                        constraint_rtol::Real=1e-11,
                                        optimality_tolerance::Real=1e-6,
                                        min_radius::Real=1e-10,
                                        rank_rtol::Real=sqrt(eps(Float64)))
    _se_validate_solver_options(; max_iterations, initial_radius, max_radius, penalty,
        acceptance_threshold, constraint_tolerance, constraint_rtol, optimality_tolerance,
        min_radius, rank_rtol)
    0 < normal_fraction < 1 || throw(ArgumentError("normal_fraction must lie in (0, 1)"))
    ctol = _se_constraint_tolerance(constraint_tolerance, constraint_rtol,
                                    _se_current_scale(s, p))

    x = Float64.(x0)
    e = _se_trial_evaluation(s, p, x)
    e === nothing && return ConstrainedStateEstimationResult(:invalid_initial_domain, x,
        _se_invalid_evaluation(s, p), 0, 0, 0, 0, NamedTuple[])
    # Local voltage levels keep transformer-separated buses comparable in the
    # trust-region norm, including initially zero imaginary/neutral components.
    # `scale` is the diagonal D in ||D*s|| ≤ Δ, hence it has inverse-voltage
    # units.  A unit scaled step is one nominal-voltage state increment.
    scale = _se_voltage_scale(s, p, x)
    radius = Float64(initial_radius)
    μ = Float64(penalty)
    history = [_se_history_entry(0, radius, _se_merit(e, μ, ctol), e; penalty=μ)]
    rejected = 0
    iterations = 0
    stall = Inf

    for iteration in 1:max_iterations
        iterations = iteration
        jac = _se_jacobians(s, p, x)
        if jac === nothing
            return ConstrainedStateEstimationResult(:undefined_derivative, x, e,
                                                    iteration - 1, 0, 0, 0, history)
        end
        H, C = jac
        rankC, Z = _se_rank_nullspace(C; rtol=rank_rtol)
        c = e.constraints
        r = e.residual
        # Continuation stages and externally supplied warm starts can already
        # satisfy both tests.  Do not manufacture a zero predicted-reduction
        # failure merely because there is no step left to take.
        stationary0 = _se_stationary(H, Z, r, optimality_tolerance; rtol=rank_rtol)
        converged() = begin
            observable, _ = _se_rank_nullspace(H * Z; rtol=rank_rtol, reference_scale=norm(H))
            status = observable == size(Z, 2) ? :converged_unique : :converged_underobserved
            status = _se_checked_status(s, p, x, e, H, C, Z, status; rank_rtol)
            ConstrainedStateEstimationResult(status, x, e, iteration - 1, rankC,
                                             size(Z, 2), observable, history)
        end
        norm(c) <= ctol && stationary0 && return converged()
        n = _se_scaled_normal_step(C, c, scale, normal_fraction * radius; rank_rtol)

        # The tangential component is an exact linearised-null-space step.  Its
        # own radius leaves room for the normal component already taken.
        reduced_radius = sqrt(max(radius^2 - norm(scale .* n)^2, 0.0))
        t = zeros(Float64, length(x))
        if size(Z, 2) > 0 && reduced_radius > 0
            B = H * Z
            q = -_se_least_squares(B, r + H * n; rtol=rank_rtol)
            # Second, scale-free stationarity test (see `_se_orthogonal`).
            stall = norm(c) <= ctol ? _se_orthogonality(B * q, r) : Inf
            stall <= _se_orthogonality_tolerance(optimality_tolerance) && return converged()
            nq = norm(scale .* (Z * q))
            nq > reduced_radius && nq > 0 && (q .*= reduced_radius / nq)
            t .= Z * q
        end
        step = n + t
        model_c = c + C * step
        # Ensure predicted feasibility improvement dominates any objective cost.
        # This is a model-based penalty update, not a feasibility certificate.
        feasibility_gain = _se_violation(c, ctol) - _se_violation(model_c, ctol)
        model_change = H * step
        objective_gain = -dot(r, model_change) - 0.5 * sum(abs2, model_change)
        # Raise the penalty whenever a step that improves feasibility would
        # otherwise be predicted to worsen the merit function. Without the
        # second condition a violation just above `ctol` (gain below the
        # deadband) left every step non-descending and the radius collapsed.
        if feasibility_gain > max(ctol * 0.01, eps(Float64) * norm(c)) ||
           (feasibility_gain > 0 && objective_gain + μ * feasibility_gain <= 0)
            μ = max(μ, 2 * max(0.0, -objective_gain) / feasibility_gain + 1.0)
        end
        predicted = objective_gain + μ * feasibility_gain

        # A zero/negative predicted reduction means the local model is no longer
        # useful; contract rather than accepting a coincidental raw decrease.
        if !(isfinite(predicted) && predicted > 0)
            radius *= 0.25
            rejected += 1
            radius < min_radius && break
            continue
        end

        trial_x = x + step
        trial = try
            evaluate_state_estimator(s, p, trial_x)
        catch err
            err isa DomainError || rethrow()
            nothing
        end
        accepted = false
        ρ = -Inf
        if trial !== nothing
            actual = _se_merit_reduction(e, trial, μ, ctol)
            ρ = actual / predicted
            accepted = isfinite(ρ) && ρ >= acceptance_threshold
        end

        # One second-order correction repairs nonlinear constraint curvature;
        # it is bounded and evaluated through the same merit acceptance test.
        if !accepted && trial !== nothing && !isempty(c)
            defect = -trial.constraints + c + C * step
            soc = _se_soc_step(C, defect, scale, 0.5 * reduced_radius; rank_rtol)
            if norm(scale .* (step + soc)) <= radius * (1 + 1e-12)
                soc_trial = _se_trial_evaluation(s, p, x + step + soc)
                actual = soc_trial === nothing ? -Inf : _se_merit_reduction(e, soc_trial, μ, ctol)
                ρsoc = actual / predicted
                if isfinite(ρsoc) && ρsoc >= acceptance_threshold
                    step .+= soc
                    trial = soc_trial
                    ρ = ρsoc
                    accepted = true
                end
            end
        end

        if accepted
            x .+= step
            e = trial
            rejected = 0
            stall = Inf
            radius = ρ > 0.75 ? min(2radius, Float64(max_radius)) : radius
            push!(history, _se_history_entry(iteration, radius, _se_merit(e, μ, ctol), e; penalty=μ))

            # Tangent-space first-order stationarity and exact-equation
            # feasibility are separate conditions; satisfying only one is not
            # convergence for a constrained estimator.
            jacnow = _se_jacobians(s, p, x)
            if jacnow === nothing
                return ConstrainedStateEstimationResult(:undefined_derivative, x, e,
                                                        iteration, 0, 0, 0, history)
            end
            Hnow, Cnow = jacnow
            rankC, Znow = _se_rank_nullspace(Cnow; rtol=rank_rtol)
            if norm(e.constraints) <= ctol &&
               _se_stationary(Hnow, Znow, e.residual, optimality_tolerance; rtol=rank_rtol)
                observable, _ = _se_rank_nullspace(Hnow * Znow; rtol=rank_rtol, reference_scale=norm(Hnow))
                status = observable == size(Znow, 2) ? :converged_unique : :converged_underobserved
                status = _se_checked_status(s, p, x, e, Hnow, Cnow, Znow, status; rank_rtol)
                return ConstrainedStateEstimationResult(status, x, e, iteration, rankC,
                                                        size(Znow, 2), observable, history)
            end
        else
            radius *= 0.25
            rejected += 1
            radius < min_radius && break
        end
    end

    jac = _se_jacobians(s, p, x)
    jac === nothing && return ConstrainedStateEstimationResult(:undefined_derivative, x, e,
                                                               iterations, 0, 0, 0, history)
    rankC, Z = _se_rank_nullspace(jac[2]; rtol=rank_rtol)
    if norm(e.constraints) <= ctol && radius < min_radius && stall <= _SE_STALL_ORTHOGONALITY
        observable, _ = _se_rank_nullspace(jac[1] * Z; rtol=rank_rtol, reference_scale=norm(jac[1]))
        status = observable == size(Z, 2) ? :converged_unique : :converged_underobserved
        status = _se_checked_status(s, p, x, e, jac[1], jac[2], Z, status; rank_rtol)
        return ConstrainedStateEstimationResult(status, x, e, iterations, rankC,
                                                size(Z, 2), observable, history)
    end
    status = norm(e.constraints) > ctol ?
        (rejected > 0 ? :constraint_restoration_failed : :constraint_not_satisfied) :
        (radius < min_radius ? :trust_region_stalled : :max_iterations)
    ConstrainedStateEstimationResult(status, x, e, iterations, rankC,
                                    size(Z, 2), 0, history)
end

"""
    solve_with_continuation(structure, parameters, x0; alphas=0:0.25:1, kwargs...)

Advance exact constant-power/ZIP constraints from the regularised internal model
(`α=0`) to their physical, unregularised equations (`α=1`).  Each stage warm
starts the dense constrained solver.  A returned `:power_flow_initialization_failed`
status means some stage did not converge, for any reason (infeasible exact
equations, a stalled trust region, the iteration limit, a failed curvature or
derivative check); inspect `result.result.status` and `result.stages` for the
cause. No final estimate is claimed unless the last stage is at α=1.
The homotopy only acts when `parameters.regularization_voltage` is comparable
with the operating voltage, which is the [`SEParameters`](@ref) default.
Intermediate converged stages report `:converged_regularized` and are not
publishable. Failure or an exception restores the caller's original alpha;
successful continuation leaves it at one.
"""
function solve_with_continuation(s::SEStructure, p::SEParameters,
                                 x0::AbstractVector{<:Real};
                                 alphas=collect(0.0:0.25:1.0), kwargs...)
    αs = Float64.(collect(alphas))
    !isempty(αs) || throw(ArgumentError("continuation needs at least one alpha"))
    all(α -> isfinite(α) && 0 <= α <= 1, αs) ||
        throw(ArgumentError("continuation alphas must lie in [0, 1]"))
    issorted(αs) || throw(ArgumentError("continuation alphas must be nondecreasing"))
    αs[end] == 1.0 || throw(ArgumentError("continuation must finish at α=1"))

    x = Float64.(x0)
    stages = ConstrainedStateEstimationResult[]
    original_alpha = p.continuation_alpha
    completed = false
    try
        for α in αs
            p.continuation_alpha = α
            result = solve_compiled_state_estimator(s, p, x; kwargs...)
            push!(stages, result)
            stage_ok = result.status in (:converged_unique, :converged_underobserved) ||
                       (α < 1 && result.status == :converged_regularized)
            if !stage_ok
                return ContinuationStateEstimationResult(:power_flow_initialization_failed,
                                                         result, αs, stages)
            end
            x = result.state
        end
        completed = true
    finally
        completed || (p.continuation_alpha = original_alpha)
    end
    ContinuationStateEstimationResult(stages[end].status, stages[end], αs, stages)
end

# ── sparse augmented-system solver ──────────────────────────────────────────

"""
    SparseConstrainedStateEstimationResult

Result from [`solve_sparse_state_estimator`](@ref).  `constraint_multipliers`
are recovered directly from the final Hachtel system, in the same row order as
`evaluation.constraints`; they are useful for ranking suspicious exact
zero-injection or device equations.
"""
struct SparseConstrainedStateEstimationResult <: AbstractSolveResult
    status::Symbol
    state::Vector{Float64}
    evaluation::SEEvaluation
    iterations::Int
    constraint_rank::Int
    tangent_dimension::Int
    observable_dimension::Int
    constraint_multipliers::Vector{Float64}
    history::Vector{NamedTuple}
    statistics::NamedTuple
end

function solve_status(result::SparseConstrainedStateEstimationResult)
    ok = result.status in (:converged_unique, :converged_underobserved)
    _result_solve_status(string(result.status), ok; primal_status="NOT_APPLICABLE")
end

solve_diagnostics(result::SparseConstrainedStateEstimationResult) =
    merge(result.statistics, (iterations=result.iterations, constraint_rank=result.constraint_rank,
     tangent_dimension=result.tangent_dimension,
     observable_dimension=result.observable_dimension,
     multipliers=copy(result.constraint_multipliers)))

function _se_hachtel_step(H, C, r, c, scale, damping)
    m, n, q = size(H, 1), size(H, 2), size(C, 1)
    invD = spdiagm(0 => 1.0 ./ scale)
    Hs = sparse(H * invD)
    Cs = sparse(C * invD)
    Im = spdiagm(0 => ones(Float64, m))
    In = spdiagm(0 => fill(-Float64(damping), n))
    Zmq = spzeros(Float64, m, q); Zqm = spzeros(Float64, q, m)
    Zqq = spzeros(Float64, q, q)
    # [I H 0; H' -γI C'; 0 C 0] is the Hachtel augmented system.  It
    # preserves the first-order residual operator and avoids H'H formation.
    K = [Im Hs Zmq;
         Hs' In Cs';
         Zqm Cs Zqq]
    rhs = vcat(-Float64.(r), zeros(Float64, n), -Float64.(c))
    solution = qr(K) \ rhs
    y = Vector{Float64}(solution[m+1:m+n])
    λ = Vector{Float64}(solution[m+n+1:end])
    y ./ scale, λ
end

function _se_status_from_linearisation(H, C; rank_rtol=sqrt(eps(Float64)))
    rankC, Z = _se_rank_nullspace(C; rtol=rank_rtol)
    observable, _ = _se_rank_nullspace(H * Z; rtol=rank_rtol, reference_scale=norm(H))
    status = observable == size(Z, 2) ? :converged_unique : :converged_underobserved
    status, rankC, size(Z, 2), observable
end

"""
    solve_sparse_state_estimator(structure, parameters, x0; kwargs...)
        -> SparseConstrainedStateEstimationResult

Sparse augmented-system implementation for larger compiled networks.  Each
iteration solves the scaled Hachtel system using SuiteSparse QR, retaining the
residual and constraint operators rather than explicitly forming `H' * H` or a
dense null-space basis.  The dense SVD helper is used only for the small final
rank diagnostic/status; it is not part of the linear step.

The trust-region acceptance uses the same exact-penalty merit function as the
dense reference solver.  `damping` is a small scaled primal regulariser used
only to select a stable representative in rank-deficient linear systems.

# Keywords
The convergence, tolerance, rank and trust-region keywords and their defaults
match [`solve_compiled_state_estimator`](@ref), except that there is no
`normal_fraction`. `damping=1e-10` is specific to this solver.

Exit diagnostics (constraint rank, observable dimension) still use dense
decompositions. The negative-curvature check is exact up to 64 tangent
dimensions and a 40-step Lanczos estimate above that.
"""
function _solve_sparse_state_estimator(s::SEStructure, p::SEParameters,
                                      x0::AbstractVector{<:Real};
                                      max_iterations::Integer=100,
                                      initial_radius::Real=0.25,
                                      max_radius::Real=4.0,
                                      penalty::Real=10.0,
                                      acceptance_threshold::Real=0.1,
                                      constraint_tolerance::Real=1e-8,
                                      constraint_rtol::Real=1e-11,
                                      optimality_tolerance::Real=1e-6,
                                      min_radius::Real=1e-10,
                                      damping::Real=1e-10,
                                      rank_rtol::Real=sqrt(eps(Float64)))
    _se_validate_solver_options(; max_iterations, initial_radius, max_radius, penalty,
        acceptance_threshold, constraint_tolerance, constraint_rtol, optimality_tolerance,
        min_radius, rank_rtol)
    isfinite(Float64(damping)) && damping >= 0 ||
        throw(ArgumentError("damping must be finite and non-negative"))
    ctol = _se_constraint_tolerance(constraint_tolerance, constraint_rtol,
                                    _se_current_scale(s, p))

    x = Float64.(x0)
    e = _se_trial_evaluation(s, p, x)
    e === nothing && return SparseConstrainedStateEstimationResult(:invalid_initial_domain, x,
        _se_invalid_evaluation(s, p), 0, 0, 0, 0, Float64[], NamedTuple[])
    scale = _se_voltage_scale(s, p, x)
    radius = Float64(initial_radius); μ = Float64(penalty)
    history = [_se_history_entry(0, radius, _se_merit(e, μ, ctol), e; penalty=μ)]
    λ = zeros(Float64, length(e.constraints))
    rejected = 0
    iterations = 0
    stall = Inf

    for iteration in 1:max_iterations
        iterations = iteration
        jac = _se_jacobians(s, p, x)
        if jac === nothing
            return SparseConstrainedStateEstimationResult(:undefined_derivative, x, e,
                                                          iteration - 1, 0, 0, 0, λ, history)
        end
        H = sparse(jac[1]); C = sparse(jac[2])
        r, c = e.residual, e.constraints

        step, λtrial = try
            _se_hachtel_step(H, C, r, c, scale, damping)
        catch err
            if err isa SingularException || err isa PosDefException
                _, rankC, tangent, observable = _se_status_from_linearisation(H, C; rank_rtol=rank_rtol)
                return SparseConstrainedStateEstimationResult(:numerical_failure, x, e, iteration - 1,
                                                              rankC, tangent, observable, λ, history)
            end
            rethrow()
        end

        # KKT stationarity is measured against the multiplier from THIS
        # linearisation, so it is meaningful on the first iteration and needs no
        # special case for a zero-dimensional tangent space.  The Hachtel block
        # row `Hs'w - γy + Cs'λ = 0` with `w = -r - Hs*y` gives `C'λ = H'r` at a
        # stationary point, so the residual is `H'r - C'λ`; the sign matters
        # once the tangent space is non-trivial.  The rank / observability
        # diagnostic is a DENSE SVD: it is a reporting quantity, not part of the
        # linear step, so it runs only on an exit path.  Computing it every
        # iteration made this solver cubic in the state dimension and dominated
        # its runtime.
        λ = λtrial
        stall = norm(c) <= ctol ? _se_orthogonality(H * step, r) : Inf
        if norm(c) <= ctol && stall <= _se_orthogonality_tolerance(optimality_tolerance)
            rankC, Z = _se_rank_nullspace(C; rtol=rank_rtol)
            observable, _ = _se_rank_nullspace(H * Z; rtol=rank_rtol, reference_scale=norm(H))
            tangent = size(Z, 2)
            status = observable == tangent ? :converged_unique : :converged_underobserved
            status = _se_checked_status(s, p, x, e, H, C, Z, status; rank_rtol)
            _, λ = _se_hachtel_step(H, C, r, zeros(Float64, length(c)), scale, damping)
            return SparseConstrainedStateEstimationResult(status, x, e, iteration - 1, rankC,
                                                          tangent, observable, λ, history)
        end
        scaled_norm = norm(scale .* step)
        scaled_norm > radius && scaled_norm > 0 && (step .*= radius / scaled_norm)
        model_c = c + C * step
        # Ensure predicted feasibility improvement dominates any objective cost.
        # This is a model-based penalty update, not a feasibility certificate.
        feasibility_gain = _se_violation(c, ctol) - _se_violation(model_c, ctol)
        model_change = H * step
        objective_gain = -dot(r, model_change) - 0.5 * sum(abs2, model_change)
        # Raise the penalty whenever a step that improves feasibility would
        # otherwise be predicted to worsen the merit function. Without the
        # second condition a violation just above `ctol` (gain below the
        # deadband) left every step non-descending and the radius collapsed.
        if feasibility_gain > max(ctol * 0.01, eps(Float64) * norm(c)) ||
           (feasibility_gain > 0 && objective_gain + μ * feasibility_gain <= 0)
            μ = max(μ, 2 * max(0.0, -objective_gain) / feasibility_gain + 1.0)
        end
        predicted = objective_gain + μ * feasibility_gain
        if !(isfinite(predicted) && predicted > 0)
            radius *= 0.25; rejected += 1
            radius < min_radius && break
            continue
        end
        trial = try
            evaluate_state_estimator(s, p, x + step)
        catch err
            err isa DomainError || rethrow()
            nothing
        end
        accepted = false; ρ = -Inf
        if trial !== nothing
            ρ = _se_merit_reduction(e, trial, μ, ctol) / predicted
            accepted = isfinite(ρ) && ρ >= acceptance_threshold
        end
        if accepted
            x .+= step; e = trial; λ = λtrial; rejected = 0; stall = Inf
            radius = ρ > 0.75 ? min(2radius, Float64(max_radius)) : radius
            push!(history, _se_history_entry(iteration, radius, _se_merit(e, μ, ctol), e; penalty=μ))
        else
            radius *= 0.25; rejected += 1
            radius < min_radius && break
        end
    end

    jac = _se_jacobians(s, p, x)
    jac === nothing && return SparseConstrainedStateEstimationResult(:undefined_derivative, x, e,
                                                                     iterations, 0, 0, 0, λ, history)
    converged, rankC, tangent, observable = _se_status_from_linearisation(sparse(jac[1]), sparse(jac[2]);
                                                                 rank_rtol=rank_rtol)
    if norm(e.constraints) <= ctol && radius < min_radius && stall <= _SE_STALL_ORTHOGONALITY
        H = sparse(jac[1]); C = sparse(jac[2])
        _, Z = _se_rank_nullspace(C; rtol=rank_rtol)
        status = _se_checked_status(s, p, x, e, H, C, Z, converged; rank_rtol)
        _, λ = _se_hachtel_step(H, C, e.residual, zeros(Float64, length(e.constraints)), scale, damping)
        return SparseConstrainedStateEstimationResult(status, x, e, iterations, rankC,
                                                      tangent, observable, λ, history)
    end
    status = norm(e.constraints) > ctol ?
        (rejected > 0 ? :constraint_restoration_failed : :constraint_not_satisfied) :
        (radius < min_radius ? :trust_region_stalled : :max_iterations)
    SparseConstrainedStateEstimationResult(status, x, e, iterations, rankC,
                                            tangent, observable, λ, history)
end

# ── tangent-space observability and selective uncertainty ───────────────────

"""Local tangent-space observability diagnostic for a compiled estimator."""
struct SEObservability
    constraint_rank::Int
    tangent_dimension::Int
    observable_dimension::Int
    unobservable_dimension::Int
    min_singular::Float64
    condition_number::Float64
end

function _se_reduced_jacobian(s::SEStructure, p::SEParameters, x;
                              rank_rtol=sqrt(eps(Float64)))
    H = residual_jacobian(s, p, x)
    C = constraint_jacobian(s, p, x)
    rankC, Z = _se_rank_nullspace(C; rtol=rank_rtol)
    H, C, Z, rankC, H * Z
end

function _se_svd_rank(A; rank_rtol=sqrt(eps(Float64)), reference_scale=0.0)
    F = svd(collect(Float64, A); full=size(A, 1) < size(A, 2))
    smax = isempty(F.S) ? 0.0 : maximum(F.S)
    tol = _se_rank_tolerance(A, smax, rank_rtol, reference_scale)
    count(>(tol), F.S), F
end

"""
    observability_diagnostics(structure, parameters, x) -> SEObservability

Report local identifiability on the feasible tangent space. `include_prior=true`
includes prior information; set it to `false` to report measurement-only rank.
`rank_rtol=sqrt(eps())` is the relative singular-value threshold.
Uses `H*Z` where
`C*Z = 0`.  This is deliberately not the rank of the unconstrained measurement
Jacobian.  The current dense diagnostic is intended for small/reference cases;
the sparse solver uses it only after convergence, not in its linear step.
With no feasible free direction, `min_singular=Inf` and `condition_number=1.0`
by convention.
"""
function observability_diagnostics(s::SEStructure, p::SEParameters,
                                   x::AbstractVector{<:Real};
                                   include_prior::Bool=true,
                                   rank_rtol::Real=sqrt(eps(Float64)))
    H, _, Z, rankC, Hred = _se_reduced_jacobian(s, p, x; rank_rtol=rank_rtol)
    if !include_prior
        H = H[1:length(s.measurement_pattern), :]
        Hred = H * Z
    end
    rankH, F = _se_svd_rank(Hred; rank_rtol=rank_rtol, reference_scale=norm(H))
    tangent = size(Z, 2)
    minsing = tangent == 0 ? Inf : (rankH == tangent ? F.S[tangent] : 0.0)
    smax = isempty(F.S) ? 0.0 : maximum(F.S)
    condn = tangent == 0 ? 1.0 : minsing > 0 ? smax / minsing : Inf
    SEObservability(rankC, tangent, rankH, tangent - rankH, minsing, condn)
end

"""
    unobservable_directions(structure, parameters, x; count=nothing)

Generate requested local unobservable state directions on demand.  No basis is
stored in `SEStructure`; callers that only need ranks should use
[`observability_diagnostics`](@ref) instead.
"""
function unobservable_directions(s::SEStructure, p::SEParameters,
                                 x::AbstractVector{<:Real};
                                 count::Union{Nothing,Integer}=nothing,
                                 rank_rtol::Real=sqrt(eps(Float64)))
    H, _, Z, _, Hred = _se_reduced_jacobian(s, p, x; rank_rtol=rank_rtol)
    rankH, F = _se_svd_rank(Hred; rank_rtol=rank_rtol, reference_scale=norm(H))
    available = size(Z, 2) - rankH
    requested = isnothing(count) ? available : Int(count)
    0 <= requested <= available ||
        throw(ArgumentError("requested $requested unobservable directions; only $available are available"))
    requested == 0 && return zeros(Float64, size(Z, 1), 0)
    Z * F.V[:, rankH+1:rankH+requested]
end

function _derived_covariance(s::SEStructure, p::SEParameters, x, Jderived;
                             rank_rtol=sqrt(eps(Float64)))
    H, _, Z, _, Hred = _se_reduced_jacobian(s, p, x; rank_rtol=rank_rtol)
    size(Jderived, 2) == size(Z, 1) ||
        throw(DimensionMismatch("derived Jacobian has $(size(Jderived, 2)) columns; expected $(size(Z, 1))"))
    rankH, F = _se_svd_rank(Hred; rank_rtol=rank_rtol, reference_scale=norm(H))
    # Unobservable state directions are harmless only when the requested
    # quantity has no first-order sensitivity to any of them.
    JZ = collect(Float64, Jderived) * Z
    U = F.V[:, rankH+1:end]
    for row in axes(JZ, 1)
        sensitivity = norm(JZ[row, :])
        leakage = norm(JZ[row, :]' * U)
        projection_floor = 8eps(Float64) * max(size(Z)...) * norm(Jderived[row, :])
        leakage <= max(rank_rtol * sensitivity, projection_floor) ||
            throw(ArgumentError("requested covariance is not finite: quantity $row depends on an unobservable tangent direction"))
    end
    size(Z, 2) == 0 && return zeros(Float64, size(Jderived, 1), size(Jderived, 1))
    W = collect(Float64, Jderived) * Z * F.V[:, 1:rankH]
    W * Diagonal(1.0 ./ (F.S[1:rankH] .^ 2)) * W'
end

"""
    selected_state_covariance(structure, parameters, x, indices)

Return only the requested covariance block of the state vector (rectangular
voltages, followed by explicit unknown-current entries when present).
The measurement residual Jacobian is already whitened, so this is the local
Gauss--Newton covariance under the diagonal covariance model.  It throws for a
quantity that depends on an unobservable tangent direction. Identifiable
quantities retain finite local covariance even when other state directions are
unobservable; this is a first-order statement, not global identifiability.

The information matrix includes every prior row configured on `parameters`
(see [`set_state_prior!`](@ref)). A quantity identified only through a prior
therefore reports the prior's uncertainty, not information from the meters.
`rank_rtol` is the relative singular-value threshold used to decide which
tangent directions are unobservable.
"""
function selected_state_covariance(s::SEStructure, p::SEParameters,
                                   x::AbstractVector{<:Real}, indices::AbstractVector{<:Integer};
                                   rank_rtol::Real=sqrt(eps(Float64)))
    n = length(x)
    all(i -> 1 <= i <= n, indices) || throw(BoundsError(x, indices))
    J = zeros(Float64, length(indices), n)
    for (row, i) in enumerate(indices)
        J[row, i] = 1.0
    end
    _derived_covariance(s, p, x, J; rank_rtol=rank_rtol)
end

"""
    derived_covariance(structure, parameters, x, jacobian)

Return the local covariance of selected derived quantities.  `jacobian` has one
row per requested quantity and one column per state variable. The covariance
model, prior handling and `rank_rtol` keyword are those of
[`selected_state_covariance`](@ref).
"""
derived_covariance(s::SEStructure, p::SEParameters, x::AbstractVector{<:Real}, jacobian::AbstractMatrix{<:Real}; kwargs...) =
    _derived_covariance(s, p, x, jacobian; kwargs...)

# ── time-series estimation ──────────────────────────────────────────────────

"""
    TimeSeriesStateEstimationResult

Outcome of [`solve_time_series_state_estimator`](@ref) over one unchanged
compiled topology. `status` is `:converged` or `:time_series_stalled`;
`snapshots` holds every attempted per-snapshot result; `completed_snapshots`
and `requested_snapshots` count successful and requested solves; `priors[t]`
is the [`StatePrior`](@ref) that snapshot `t` was solved with, or `nothing`.
"""
struct TimeSeriesStateEstimationResult <: AbstractSolveResult
    status::Symbol
    snapshots::Vector{Any}
    completed_snapshots::Int
    requested_snapshots::Int
    priors::Vector{Union{Nothing,StatePrior}}
end
TimeSeriesStateEstimationResult(status, snapshots, completed, requested) =
    TimeSeriesStateEstimationResult(status, snapshots, completed, requested,
                                    Union{Nothing,StatePrior}[])

function solve_status(result::TimeSeriesStateEstimationResult)
    ok = result.status == :converged
    _result_solve_status(string(result.status), ok; primal_status="NOT_APPLICABLE")
end

solve_diagnostics(result::TimeSeriesStateEstimationResult) =
    (completed_snapshots=result.completed_snapshots,
     requested_snapshots=result.requested_snapshots)

function _se_previous_state_prior(x, sigma; identified=trues(length(x)))
    n = length(x)
    sigmas = sigma isa Real ? fill(Float64(sigma), n) : Float64.(sigma)
    length(sigmas) == n || throw(ArgumentError("previous_state_sigma must be scalar or have one value per state"))
    keep = findall(identified)
    isempty(keep) && return nothing
    StatePrior(keep, Float64.(x[keep]), sigmas[keep])
end

# State entries that the previous snapshot identified locally. An entry with a
# component along an unobservable direction carries the initial guess, not
# information, so it must not become the mean of a confident prior.
function _se_identified_entries(s, p, result; rank_rtol=sqrt(eps(Float64)))
    n = length(result.state)
    result.status === :converged_underobserved || return trues(n)
    U = unobservable_directions(s, p, result.state; rank_rtol)
    [norm(U[j, :]) <= sqrt(rank_rtol) for j in 1:n]
end

# Snapshot the prior a caller built into an `SEParameters`, so the time-series
# driver can layer its previous-state prior on top of it instead of destroying
# it.  A prior is ordinary information the caller supplied; the driver owns only
# the rows it adds itself.
_se_capture_prior(p::SEParameters) =
    isempty(p.prior_indices) ? nothing :
    StatePrior(copy(p.prior_indices), copy(p.prior_values), copy(p.prior_sigmas))

# Concatenate two priors into the stacked whitened residual rows.  Duplicated
# indices are allowed and behave as independent observations of that state, so a
# caller prior and a previous-state prior compose the way two meters would.
function _se_merge_priors(a::Union{StatePrior,Nothing}, b::Union{StatePrior,Nothing})
    a === nothing && return b
    b === nothing && return a
    StatePrior(vcat(a.indices, b.indices), vcat(a.values, b.values),
               vcat(a.sigmas, b.sigmas))
end

"""
    solve_time_series_state_estimator(structure, parameters, x0;
                                      previous_state_sigma=nothing, solver=:sparse,
                                      solver_kwargs=(;), kwargs...)

Solve successive snapshots without rebuilding terminal maps, Ybus structure, or
measurement/device incidence.  `parameters` contains one mutable
[`SEParameters`](@ref) per snapshot; callers update its numerical measurements,
covariances, sources, and device values in place before calling.  Each snapshot
warm-starts from the preceding result.  When `previous_state_sigma` is supplied,
that preceding state becomes a whitened stochastic prior for the next snapshot,
not an exact equation. Supply a scalar or one standard deviation per state in
SI units (volts for voltage entries, amperes for explicit-current entries).

`solver` is `:sparse` (default), `:dense`, or `:ipopt`.  The result preserves every
per-snapshot result and stops at the first non-converged snapshot, reporting
`:time_series_stalled` without claiming later estimates.
Use `solver_kwargs=(dense=(...), sparse=(...), ipopt=(...))` for backend-specific
settings; shared `kwargs` must apply to the selected solver.

The previous-state prior covers every state entry that the preceding snapshot
identified locally. Entries with a component along an unobservable direction
of that snapshot are left out, because their value is the initial guess rather
than information. From the second snapshot on, `:converged_unique` and
`observable_dimension` describe measurements and prior together.

The driver restores each caller's own prior before returning, so a later call
to `observability_diagnostics` or `selected_state_covariance` on the same
`SEParameters` sees only the caller's prior. `result.priors[t]` holds the prior
that snapshot `t` was solved with (`nothing` when there was none); pass it to
[`set_state_prior!`](@ref) to reproduce that snapshot's diagnostics and
covariance. `previous_state_sigma` is a caller-chosen movement assumption; the
previous covariance is not propagated and there is no process model or
backward pass, so this is temporal regularization, not a filter or smoother.
"""
function solve_time_series_state_estimator(s::SEStructure,
                                            parameters::AbstractVector{<:SEParameters},
                                            x0::AbstractVector{<:Real};
                                            previous_state_sigma=nothing,
                                            solver::Symbol=:sparse, solver_kwargs::NamedTuple=NamedTuple(), kwargs...)
    isempty(parameters) && throw(ArgumentError("time-series estimation needs at least one parameter snapshot"))
    solve_one = solver === :sparse ? solve_sparse_state_estimator :
                solver === :dense ? solve_compiled_state_estimator :
                solver === :ipopt ? solve_ipopt_state_estimator :
                throw(ArgumentError("solver must be :sparse, :dense or :ipopt"))
    unknown_backends=setdiff(keys(solver_kwargs), (:dense, :sparse, :ipopt))
    isempty(unknown_backends) || throw(ArgumentError("unknown solver_kwargs backends $unknown_backends"))
    all(value->value isa NamedTuple, values(solver_kwargs)) ||
        throw(ArgumentError("each solver_kwargs entry must be a NamedTuple"))
    specific=get(solver_kwargs, solver, NamedTuple())
    options=merge((; kwargs...), specific)
    shared=(:max_iterations, :constraint_tolerance, :constraint_rtol,
        :optimality_tolerance, :rank_rtol)
    trust_region=(:initial_radius, :max_radius, :penalty, :acceptance_threshold, :min_radius)
    allowed=solver===:ipopt ? (shared..., :verbose, :solver_options) :
        solver===:dense ? (shared..., trust_region..., :normal_fraction) :
        (shared..., trust_region..., :damping)
    invalid=setdiff(keys(options), allowed)
    isempty(invalid) || throw(ArgumentError(
        "solver=$solver does not support options $invalid; put backend-specific options in solver_kwargs=(dense=(...), sparse=(...), ipopt=(...))"))
    x = Float64.(x0)
    snapshots = Any[]
    used_priors = Union{Nothing,StatePrior}[]
    identified = trues(length(x))
    # Capture caller priors BEFORE any snapshot runs, and restore them on the way
    # out. The driver has to write its previous-state prior into each
    # `SEParameters` to solve with it, but that row is driver-owned scratch, not
    # caller input. Leaving it behind would make a second call on the same
    # objects read it back as if the caller had supplied it, so the prior would
    # grow by one previous-state block per invocation and the same historical
    # estimate would be counted repeatedly — shrinking the reported uncertainty
    # a little more each time. Restoring makes repeated calls idempotent.
    caller_priors = [_se_capture_prior(p) for p in parameters]
    restore!() = foreach(((p, prior),) -> set_state_prior!(p, prior),
                         zip(parameters, caller_priors))
    try
        for (t, p) in enumerate(parameters)
            if t == 1 || isnothing(previous_state_sigma)
                set_state_prior!(p, caller_priors[t])
            else
                set_state_prior!(p, _se_merge_priors(caller_priors[t],
                    _se_previous_state_prior(x, previous_state_sigma; identified)))
            end
            push!(used_priors, _se_capture_prior(p))
            result = solve_one(s, p, x; options...)
            push!(snapshots, result)
            if !(result.status in (:converged_unique, :converged_underobserved))
                return TimeSeriesStateEstimationResult(:time_series_stalled, snapshots, t - 1,
                                                       length(parameters), used_priors)
            end
            x = result.state
            if !isnothing(previous_state_sigma) && t < length(parameters)
                identified = _se_identified_entries(s, p, result;
                    rank_rtol=get(options, :rank_rtol, sqrt(eps(Float64))))
            end
        end
    finally
        restore!()
    end
    TimeSeriesStateEstimationResult(:converged, snapshots, length(snapshots), length(parameters),
                                    used_priors)
end

"""
    initial_state_estimator(structure, parameters)

Return the load-free voltage state using current source phasors and compiled
finite admittances. This respects fixed transformer ratios and phase shifts.
When unknown-current states are present, seed them from precision-weighted
customer P/Q and the corresponding complex connection voltage.
It is an initial guess, not telemetry or a state estimate. Reference-deficient
networks may have arbitrary null-space components; callers should supply a
physical warm start when that matters. Throws if there is no nonzero reference.
"""
function initial_state_estimator(s::SEStructure, p::SEParameters)
    _validate_parameters(s,p)
    n = length(s.nodes)
    free = findall(i -> !haskey(s.reference_map,s.nodes[i]), 1:n)
    _, _, ir, ii = _se_parts(s,p,zeros(size(s.voltage_state_jacobian,2)))
    # Fixed voltages do not eliminate explicitly declared unknown currents.
    isempty(free) && return _se_initial_currents(s,p,copy(s.nominal_state))
    rows = vcat(free,n .+ free)
    # Reuse the compiled guess for unchanged source phasors; updated boundaries
    # need a new sparse solve, but measurement updates do not.
    x = all(p.fixed_voltages[s.node_index[node]] == value for (node,value) in s.reference_map) ?
        copy(s.nominal_state) :
        Vector{Float64}(qr(s.current_state_jacobian[rows,:]) \ (-vcat(ir[free],ii[free])))
    x=_se_initial_currents(s,p,x)
    all(isfinite,x) && norm(x,Inf) > 0 || throw(ArgumentError("No nonzero load-free initial state; supply a physical initial state explicitly."))
    x
end

function _se_voltage_scale(s,p,x)
    nf = length(s.free_state_map)
    # Use local load-free voltage levels. Neutral components inherit the local
    # phase magnitude; no neutral is grounded by this numerical scaling.
    levels = Dict{String,Float64}()
    for ((bus,_),k) in s.free_state_map
        levels[bus] = max(get(levels,bus,1.0), hypot(s.nominal_state[k],s.nominal_state[nf+k]))
    end
    scale = ones(Float64,size(s.voltage_state_jacobian,2))
    for ((bus,_),k) in s.free_state_map
        v = max(get(levels,bus,1.0),hypot(x[k],x[nf+k]),1.0)
        scale[k] = scale[nf+k] = 1/v
    end
    if !isempty(s.injection_state_map)
        nv=2nf;nu=size(s.injection_incidence,2)
        level=max(1.,norm(x[nv+1:end],Inf))
        scale[nv+1:end].=1/level
    end
    scale
end

include("state_estimation_injections.jl")

# The numerical objectives use one half for derivatives; the public statistic
# is consistently J=sum(r^2), including independently supplied prior readings.
ConstrainedStateEstimationResult(status,state,evaluation,iterations,rc,td,od,history) =
    ConstrainedStateEstimationResult(status,state,evaluation,iterations,rc,td,od,history,NamedTuple())
SparseConstrainedStateEstimationResult(status,state,evaluation,iterations,rc,td,od,multipliers,history) =
    SparseConstrainedStateEstimationResult(status,state,evaluation,iterations,rc,td,od,multipliers,history,NamedTuple())

function _se_statistics(s,p,r)
    _,_,nuisance=_se_power_profile(s.power_groups,p.measurement_values,p.covariance_values)
    m=length(r.evaluation.residual)
    valid=r.status in (:converged_unique,:converged_underobserved)
    (objective=sum(abs2,r.evaluation.residual),
     measurement_objective=sum(abs2,r.evaluation.residual[1:length(s.measurement_pattern)]),
     prior_objective=sum(abs2,r.evaluation.prior_residual),
     residual_count=m,nuisance_dimension=nuisance,
     dof=valid ? m-r.observable_dimension-nuisance : missing)
end
function solve_compiled_state_estimator(s::SEStructure,p::SEParameters,x0::AbstractVector{<:Real};kwargs...)
    r=_solve_compiled_state_estimator(s,p,x0;kwargs...)
    ConstrainedStateEstimationResult(r.status,r.state,r.evaluation,r.iterations,r.constraint_rank,
        r.tangent_dimension,r.observable_dimension,r.history,_se_statistics(s,p,r))
end
function solve_sparse_state_estimator(s::SEStructure,p::SEParameters,x0::AbstractVector{<:Real};kwargs...)
    r=_solve_sparse_state_estimator(s,p,x0;kwargs...)
    SparseConstrainedStateEstimationResult(r.status,r.state,r.evaluation,r.iterations,r.constraint_rank,
        r.tangent_dimension,r.observable_dimension,r.constraint_multipliers,r.history,_se_statistics(s,p,r))
end

@doc (@doc _solve_compiled_state_estimator) solve_compiled_state_estimator
@doc (@doc _solve_sparse_state_estimator) solve_sparse_state_estimator
