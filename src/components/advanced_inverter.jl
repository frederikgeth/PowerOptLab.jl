# Prototype advanced inverter model.
#
# A more detailed inverter-based-resource (IBR) than the BMOPFTools engine's
# built-in current-injection IBR. It combines the "IBR Model Extensions" design
# doc's internal-AC-node structure with sampled three-phase converter
# feasible-region models drawn from ongoing research (fundamental-frequency
# switching-polytope voltage feasibility with a 2ω bus-ripple derating):
#
#   converter ──[Zc]── filter midpoint ──[Zg]── POC bus
#                         │
#                      Rd + Cf
#                         │
#                      neutral
#   The midpoint/grid arm are optional; omitting them recovers the original
#   one-series-primitive internal-node model.
#
# Layered, opt-in features:
#   - Output filter (reduced series primitive or explicit damped LCL + POC shunt).
#   - Internal EMF magnitude box, or a sampled switching-polytope DC-utilisation
#     limit for a chosen three-phase topology (see below).
#   - Grid-forming balanced 120° internal EMF (bounded magnitude decision var).
#   - Converter losses: non-branching P_dc = P_conv + P_loss.
#   - Double-frequency (2ω) power ripple, either a standalone cap (single-phase)
#     or a bus-ripple phasor that endogenously derates the DC rails (three-phase).
#
# Three-phase topologies (`topology`), with time-sampled switching-polytope
# voltage feasibility on the converter output U_x = internal-node voltage V_int:
#   :THREE_LEG  3-leg 3-wire  — pairwise line-to-line rails, no neutral current.
#   :FOUR_LEG   4-leg 4-wire  — pairwise + per-phase rails, neutral via the 4th leg.
#   :SPLIT_DC   split-cap 4-wire — half-bus per-phase rails + midpoint ripple.
# `:SINGLE_PHASE` (default) keeps the simpler internal-EMF model.
#
# Built on the BMOPFTools staged API through a `model_hook!`; it does not modify
# the engine. Works in SI (per_unit=false) or per-unit (per_unit=true): device
# parameters are SI and scaled to model units via `opf_bases(ctx)` (Vdc/Cdc/In_max
# stay SI, the AC↔DC coupling scales through the POC bus's v_base/i_base/s_base).

const _SQRT3 = sqrt(3.0)
const _HALF_SQRT3 = _SQRT3 / 2
# Current-linear losses use BMOPFTools' shifted smooth_norm expression.
# Its one-sided magnitude error is at most epsilon per conducting leg, hence
# the physical loss deficit is at most a_loss * sum(epsilon_SI). Preserve the
# established rating-relative budget independently of solver tolerances.
# Smoothness removes the undefined derivative of an exact norm at zero; it
# does not guarantee good conditioning as epsilon shrinks (curvature at the
# origin is proportional to 1/epsilon).
const _MAGNITUDE_EPS_REL = 1e-9      # of the per-leg current rating
const _MAGNITUDE_EPS_FLOOR_SI = 1e-3 # A, used only when no rating is declared
const _LOSS_MAGNITUDE_POWER_BUDGET_W = 1e-4 # total one-sided loss bias per inverter
const _NEUTRAL_MAGNITUDE_EPS_MAX_SI = 1e-3 # A, also cap the neutral width at small loss coefficients

"""
    _magnitude_epsilon(rating, ib) -> ε in working units

Smoothing floor for a current-magnitude square root. `rating` is the per-leg
conductor rating in SI, `ib` the current base (1 in SI mode).
"""
_magnitude_epsilon(rating, ib) =
    (rating === nothing ? _MAGNITUDE_EPS_FLOOR_SI :
     _MAGNITUDE_EPS_REL * rating) / ib

"Accumulate a shared smooth loss norm with a physical, base-invariant budget."
function _push_magnitude(ctx, total, x, y, rating, ib; name,
        epsilon_SI=_magnitude_epsilon(rating,1.),scale_SI=something(rating,1.))
    approximation = MagnitudeApproximation(epsilon_SI;unit=:A,scale=scale_SI)
    magnitude = magnitude_expression(ctx,(x,y),approximation;
        component_scale=ib,output_scale=ib,name=name)
    return total === nothing ? magnitude : total + magnitude
end

# Divide the absolute watt error budget among all conducting semiconductor legs.
# Phase paths retain any smaller rating-relative width; the cancelling neutral
# channel uses its absolute watt share for conditioning near balanced operation.
function _loss_magnitude_epsilon(inv,rating;neutral::Bool=false)
    legs=inv.topology===:FOUR_LEG ? 4 : length(inv.phase_terminals)
    budget=inv.a_loss>0 ? (_LOSS_MAGNITUDE_POWER_BUDGET_W/legs)/inv.a_loss : Inf
    # The fourth-leg current commonly vanishes while all phase currents remain
    # nonzero. A rating-relative nanampere width then gives a needlessly stiff
    # Hessian on that cancelling channel. Allocate its absolute watt share,
    # retaining the same total loss-error guarantee and exact current limits.
    # A tight combined-voltage limit can put two phase currents at zero while
    # an unbalanced Q service remains active. Those phases need the same
    # absolute, explicitly watt-budgeted norm treatment as a cancelling neutral.
    (neutral || inv.pwm_dc_voltage_envelope) ? min(_NEUTRAL_MAGNITUDE_EPS_MAX_SI,budget) :
        min(_magnitude_epsilon(rating,1.),budget)
end

# A numerical current characteristic is not a hardware rating. In particular,
# the coordinate voltage base is unity in SI and must not stand in for a
# physical terminal voltage when no conductor rating was supplied.
function _inverter_current_characteristic(inv,voltage_SI)
    inv.i_max===nothing || return inv.i_max
    # The converter and grid arms can carry different LCL currents. A grid-arm
    # rating must not replace the omitted converter rating in this characteristic.
    voltage=maximum(abs,voltage_SI;init=0.)
    if !(isfinite(voltage) && voltage>0)
        voltage=something(_inverter_voltage_scale(inv,()),inv.v_int_max,inv.v_int_min,0.)
    end
    isfinite(voltage) && voltage>0 || throw(ArgumentError(
        "inverter '$(inv.id)' needs a physical voltage or current characteristic for numerical scaling"))
    inv.s_max/(length(inv.phase_terminals)*voltage)
end

function _inverter_current_characteristic_at_start(ctx,inv)
    vr,vi=_opf_voltage_maps(ctx)
    vb=BMOPFTools.opf_ac_coordinate_bases(ctx,inv.bus).voltage
    neutral=inv.neutral===nothing ? 0im :
        complex(_start_or(vr[(inv.bus,inv.neutral)],0.),_start_or(vi[(inv.bus,inv.neutral)],0.))
    voltage=[vb*(complex(_start_or(vr[(inv.bus,p)],0.),_start_or(vi[(inv.bus,p)],0.))-neutral)
        for p in inv.phase_terminals]
    _inverter_current_characteristic(inv,voltage)
end
const _PAIRS_IDX = ((1, 2), (2, 3), (3, 1))
# Relaxation weight on the previous PWM reserve in the outer closure below.
# The audited ripple depends only weakly on the reserve already allocated, so
# the fixed point is a near-constant map and heavy damping only buys extra NLP
# solves — each of which is another chance for the solver to stall on these
# nonconvex instances. Keep enough damping to absorb a genuine feedback term.
const _PWM_RELAX = 0.25
_sample_grid(N::Int) = [2pi * (k - 1) / N for k in 1:N]

# Components of the unconjugated phasor sum sum(V_x I_x). Kept as a small,
# numeric-generic helper so the source expression and literature-derived unit
# tests use the same sign/phase convention (RMS fundamental phasors).
function _ripple_components(vre, vim, ire, iim)
    idx = eachindex(vre, vim, ire, iim)
    return (sum(vre[k]*ire[k] - vim[k]*iim[k] for k in idx),
            sum(vre[k]*iim[k] + vim[k]*ire[k] for k in idx))
end

# Fortescue current components for the terminal order a-b-c. Each component is
# returned as a (real, imaginary) pair so the helper remains generic over JuMP
# expressions as well as ordinary numbers.
function _sequence_components(ire, iim)
    length(ire) == length(iim) == 3 || throw(ArgumentError(
        "symmetrical components require exactly three phase currents"))
    ar, br, cr = ire; ai, bi, ci = iim; h = _HALF_SQRT3
    i0 = ((ar + br + cr) / 3, (ai + bi + ci) / 3)
    i1 = ((ar - 0.5br - h*bi - 0.5cr + h*ci) / 3,
          (ai + h*br - 0.5bi - h*cr - 0.5ci) / 3)
    i2 = ((ar - 0.5br + h*bi - 0.5cr - h*ci) / 3,
          (ai - h*br - 0.5bi + h*cr - 0.5ci) / 3)
    return i0, i1, i2
end

# Primitive conductor-domain impedance. Conductor order is the phase-terminal
# order followed by the physical neutral, when present. The returned phase
# drops are phase-to-neutral drops, so the neutral-conductor primitive drop is
# subtracted after applying Z to [I_phase; I_neutral], with I_neutral=-sum(I_phase).
function _series_filter_matrices(inv, nph::Int, zb::Real; side::Symbol=:converter)
    side in (:converter, :grid) || throw(ArgumentError("unknown filter side :$side"))
    has_neutral = inv.neutral !== nothing
    ncond = nph + has_neutral
    if side == :converter
        rp, xp = inv.r_filter, inv.x_filter
        rn, xn = inv.r_filter_neutral, inv.x_filter_neutral
        rmat, xmat = inv.r_filter_matrix, inv.x_filter_matrix
    else
        rp, xp = inv.r_filter_grid, inv.x_filter_grid
        rn, xn = inv.r_filter_grid_neutral, inv.x_filter_grid_neutral
        rmat, xmat = inv.r_filter_grid_matrix, inv.x_filter_grid_matrix
    end
    matrix_mode = rmat !== nothing || xmat !== nothing
    if matrix_mode
        R = rmat === nothing ? zeros(ncond, ncond) : rmat
        X = xmat === nothing ? zeros(ncond, ncond) : xmat
        return R ./ zb, X ./ zb
    end
    R = zeros(ncond, ncond); X = zeros(ncond, ncond)
    for k in 1:nph
        R[k, k] = rp / zb
        X[k, k] = xp / zb
    end
    if has_neutral
        R[end, end] = rn / zb
        X[end, end] = xn / zb
    end
    return R, X
end

_lcl_active(inv) = inv.c_filter_mid != 0.0 || inv.r_filter_damping != 0.0 ||
    inv.r_filter_grid != 0.0 || inv.x_filter_grid != 0.0 ||
    inv.r_filter_grid_neutral != 0.0 || inv.x_filter_grid_neutral != 0.0 ||
    inv.r_filter_grid_matrix !== nothing || inv.x_filter_grid_matrix !== nothing

# Midpoint-bank admittance matrix (per-unit of `zb` when given): I_shunt = Y·V_mid.
# A floating star removes the zero sequence, Y·(I - 11ᵀ/n).
function _mid_filter_matrix(inv, n::Int; zb::Real=1.0)
    g, b = _mid_filter_admittance(inv)
    y = complex(g, b) * zb
    P = Matrix{ComplexF64}(I, n, n)
    inv.c_filter_star === :floating && (P .-= 1/n)
    y .* P
end

# Fundamental-frequency admittance of a capacitor C in series with damping R.
# Positive B means a capacitive shunt current I=(G+jB)V flowing phase-to-neutral.
function _mid_filter_admittance(inv)
    inv.c_filter_mid == 0.0 && return (0.0, 0.0)
    xc = 1 / (2pi * inv.f * inv.c_filter_mid)
    den = inv.r_filter_damping^2 + xc^2
    return inv.r_filter_damping / den, xc / den
end

# Undamped scalar LCL estimate. Matrix-valued or incomplete cases have no unique
# scalar resonance and deliberately report NaN rather than a misleading number.
function _filter_resonance_hz(inv)
    (!_lcl_active(inv) || inv.c_filter_mid <= 0 || inv.x_filter <= 0 ||
     inv.x_filter_grid <= 0 || inv.r_filter_matrix !== nothing ||
     inv.x_filter_matrix !== nothing || inv.r_filter_grid_matrix !== nothing ||
     inv.x_filter_grid_matrix !== nothing) && return NaN
    l1 = inv.x_filter / (2pi * inv.f)
    l2 = inv.x_filter_grid / (2pi * inv.f)
    return sqrt((l1 + l2) / (l1 * l2 * inv.c_filter_mid)) / (2pi)
end

function _filter_voltage_drops(R, X, ire, iim, nph::Int, has_neutral::Bool)
    ncond = nph + has_neutral
    length(ire) == length(iim) == nph || throw(DimensionMismatch(
        "phase-current vectors must have length $nph"))
    size(R) == size(X) == (ncond, ncond) || throw(DimensionMismatch(
        "filter matrices must both be $ncond×$ncond"))
    cre = has_neutral ? [ire; -sum(ire)] : collect(ire)
    cim = has_neutral ? [iim; -sum(iim)] : collect(iim)
    dr = [sum(R[k, j]*cre[j] - X[k, j]*cim[j] for j in 1:ncond)
          for k in 1:ncond]
    di = [sum(R[k, j]*cim[j] + X[k, j]*cre[j] for j in 1:ncond)
          for k in 1:ncond]
    if has_neutral
        return [dr[k] - dr[end] for k in 1:nph],
               [di[k] - di[end] for k in 1:nph]
    end
    return dr, di
end

# A dense post-solve audit of the continuous-time switching inequalities. This
# is deliberately separate from the NLP's sample grid: it detects between-grid
# violations but is not presented as an analytic global certificate.
# Per-phase rail rows. The ideal two-level hull, which centered PWM reaches,
# bounds only line-to-line voltages of a three-leg bridge and lets a four-leg
# bridge use the full rail per phase by moving its neutral leg. Sinusoidal PWM
# injects no common mode: each phase pole, and a four-leg neutral pole held at
# mid-rail, must stay within half the rail. These rows keep the NLP hull equal
# to the set the carrier audit accepts.
_spwm_half_rail_phases(inv) =
    inv.modulation === :sinusoidal && inv.topology in (:THREE_LEG, :FOUR_LEG)
_has_phase_rail_rows(inv) = inv.topology === :FOUR_LEG || _spwm_half_rail_phases(inv)
_phase_rail_fraction(inv) = _spwm_half_rail_phases(inv) ? 0.5 : 1.0
# Pole reference of phase k relative to the DC midpoint (or a four-leg neutral
# pole). A three-wire bridge with dq control commands no zero sequence: the
# internal EMF's zero-sequence part follows the network and floats the DC
# midpoint instead of using modulation headroom, so it is removed here.
# Works on numbers and on JuMP expressions.
_pole_re(inv, ure, k) = inv.topology === :THREE_LEG ? ure[k] - sum(ure)/3 : ure[k]
_pole_phasor(inv, u, k) = inv.topology === :THREE_LEG ? u[k] - sum(u)/3 : u[k]

# True when a three-leg EMF has the zero sequence of its POC voltage: neither
# filter arm drops zero-sequence voltage for the zero-sum currents a three-wire
# bridge carries, and no grounded midpoint capacitor lets the grid arm carry a
# zero-sequence current. The NLP then writes the pole offset with the POC
# voltage, which keeps each sampled phase row on its own phase; mean(u) is the
# same set but couples all three rows and degrades the sampled active set.
function _three_leg_zero_sequence_at_poc(inv)
    inv.topology === :THREE_LEG || return false
    inv.c_filter_mid != 0.0 && inv.c_filter_star !== :floating && return false
    for side in (:converter, :grid)
        for Z in _series_filter_matrices(inv, 3, 1.0; side)
            P = inv.neutral === nothing ? Z :
                [Z[k, j] - Z[end, j] for k in 1:3, j in 1:3]
            sums = vec(sum(P; dims=1))
            maximum(sums) - minimum(sums) <= 1e-12*max(1.0, maximum(abs, P)) || return false
        end
    end
    true
end
# NLP pole reference: `poc` holds the POC voltage components in the units of
# `ure` (phase-to-neutral, or to ground without a neutral).
_nlp_pole_re(inv, ure, poc, k) = _three_leg_zero_sequence_at_poc(inv) ?
    ure[k] - sum(poc)/3 : _pole_re(inv, ure, k)

function _switching_margin(inv, ure, uim, dre, dim, nre, nim, nmean=0.0;
                           n_eval::Int=max(3600, 100*inv.n_samples),
                           bre::Real=0.0, bim::Real=0.0)
    inv.topology in _THREE_PHASE_TOPOLOGIES || return 0.0
    length(ure) == length(uim) == 3 || throw(DimensionMismatch(
        "switching audit requires three voltage phasors"))
    n_eval >= 4 || throw(ArgumentError("switching audit requires n_eval >= 4"))
    dvr = dre === nothing ? 0.0 : dre
    dvi = dim === nothing ? 0.0 : dim
    nr = nre === nothing ? 0.0 : nre
    ni = nim === nothing ? 0.0 : nim
    n2ratio = _split_midpoint_2w_ratio(inv)
    margin = Inf
    for th in _sample_grid(n_eval)
        c1, s1 = cos(th), sin(th)
        c2, s2 = cos(2th), sin(2th)
        rail = inv.m_max * (inv.v_dc + dvr*c2 - dvi*s2)
        if inv.topology in (:THREE_LEG, :FOUR_LEG)
            for (a, b) in _PAIRS_IDX
                vll = sqrt(2)*((ure[a]-ure[b])*c1 - (uim[a]-uim[b])*s1)
                margin = min(margin, rail - abs(vll))
            end
        end
        if _has_phase_rail_rows(inv)
            for k in 1:3
                vpn = sqrt(2)*(_pole_re(inv, ure, k)*c1 - _pole_re(inv, uim, k)*s1)
                margin = min(margin, _phase_rail_fraction(inv)*rail - abs(vpn))
            end
        elseif inv.topology == :SPLIT_DC
            railh = (rail + inv.m_max*sqrt(2)*(bre*c1 - bim*s1)) / 2
            n2 = n2ratio*(dvr*c2 - dvi*s2)
            for k in 1:3
                vpn = sqrt(2)*((ure[k]+nr)*c1 - (uim[k]+ni)*s1) + n2 + nmean
                margin = min(margin, railh - abs(vpn))
            end
        end
    end
    return margin
end

# Post-solve carrier-level PWM audit. Fundamental voltages/currents are frozen
# over each switching period, as in Mandrioli et al. (Energies 2021, 14, 1434).
# The shared triangular carrier is integrated explicitly, which preserves the
# switching-function correlation that independent-leg RMS approximations lose.
function _dc_link_harmonic_response(i_bridge::Complex, omega::Real, ceq::Real,
                                    source_r, source_l::Real)
    yc = im * omega * ceq
    source_active = source_r !== nothing || source_l > 0
    if !source_active
        v = -i_bridge / yc
        return (voltage=v, cap_current=-i_bridge, source_current=0.0im,
                admittance_margin=1.0)
    end
    r = something(source_r, 0.0)
    zs = Complex(r, omega*source_l)
    ys = inv(zs)
    ysum = yc + ys
    scale = abs(yc) + abs(ys)
    margin = scale == 0 ? 0.0 : abs(ysum)/scale
    if margin <= 100eps(Float64)
        return (voltage=Complex(NaN, NaN), cap_current=Complex(NaN, NaN),
                source_current=Complex(NaN, NaN), admittance_margin=margin)
    end
    v = -i_bridge / ysum
    return (voltage=v, cap_current=yc*v, source_current=ys*v,
            admittance_margin=margin)
end

function _pwm_ripple_audit(inv, ure, uim, ire, iim, dre=0.0, dim=0.0,
                           nre=0.0, nim=0.0, nmean=0.0;
                           bre::Real=0.0, bim::Real=0.0)
    inv.pwm_strategy == :NONE && return (
        i_rms=0.0, i_bridge_rms=0.0, i_source_rms=0.0,
        dv_rms=0.0, dv_pp=0.0, dv_upper_rms=0.0, dv_lower_rms=0.0,
        dv_upper_pp=0.0, dv_lower_pp=0.0, source_loss=0.0,
        dc_network_margin=NaN, modulation_margin=NaN)
    length(ure) == length(uim) == length(ire) == length(iim) == 3 ||
        throw(DimensionMismatch("PWM ripple audit requires three voltage and current phasors"))

    nf = inv.pwm_fundamental_samples
    nc = inv.pwm_carrier_samples
    fsw = inv.f_sw
    ceq = if inv.topology == :SPLIT_DC
        cu, cl = _split_capacitances(inv)
        cu * cl / (cu + cl)
    else
        inv.c_dc
    end
    i_rms_sq = 0.0
    i_cap_rms_sq = 0.0
    i_source_rms_sq = 0.0
    dv_rms_sq = 0.0
    dv_pp = 0.0
    modulation_margin = Inf
    ihat = zeros(nc)
    vhat = zeros(nc)
    source_active = inv.pwm_dc_source_r !== nothing || inv.pwm_dc_source_l > 0
    dc_network_margin = source_active ? Inf : 1.0
    source_loss = 0.0

    for th in _sample_grid(nf)
        c1, s1 = cos(th), sin(th)
        c2, s2 = cos(2th), sin(2th)
        # Total bus including the split link's fundamental ripple (zero for
        # equal half-banks and monolithic links).
        rail = inv.v_dc + dre*c2 - dim*s2 + sqrt(2)*(bre*c1 - bim*s1)
        rail > 0 || return (i_rms=NaN, i_bridge_rms=NaN, i_source_rms=NaN,
                            dv_rms=NaN, dv_pp=NaN, dv_upper_rms=NaN,
                            dv_lower_rms=NaN, dv_upper_pp=NaN, dv_lower_pp=NaN,
                            source_loss=NaN, dc_network_margin=0.0,
                            modulation_margin=-Inf)
        uph = [sqrt(2)*(_pole_re(inv, ure, k)*c1 - _pole_re(inv, uim, k)*s1) for k in 1:3]
        iph = [sqrt(2)*(ire[k]*c1 - iim[k]*s1) for k in 1:3]

        commands, currents = if inv.topology == :SPLIT_DC
            nr = sqrt(2)*(nre*c1 - nim*s1) + nmean +
                 _split_midpoint_2w_ratio(inv)*(dre*c2 - dim*s2)
            uph .+ nr, iph
        elseif inv.topology == :FOUR_LEG
            base = [uph; 0.0]
            gamma = inv.pwm_strategy == :CENTERED ?
                -(maximum(base) + minimum(base))/2 : 0.0
            base .+ gamma, [iph; -sum(iph)]
        else # :THREE_LEG
            gamma = inv.pwm_strategy == :CENTERED ?
                -(maximum(uph) + minimum(uph))/2 : 0.0
            uph .+ gamma, iph
        end

        modulation_margin = min(modulation_margin,
            rail/2 - maximum(abs, commands))
        refs = commands ./ rail                 # carrier spans [-1/2, +1/2]
        duties = 0.5 .+ refs
        if minimum(duties) < -1e-9 || maximum(duties) > 1 + 1e-9
            return (i_rms=NaN, i_bridge_rms=NaN, i_source_rms=NaN,
                    dv_rms=NaN, dv_pp=NaN, dv_upper_rms=NaN,
                    dv_lower_rms=NaN, dv_upper_pp=NaN, dv_lower_pp=NaN,
                    source_loss=NaN, dc_network_margin=dc_network_margin,
                    modulation_margin=modulation_margin)
        end
        iavg = sum(duties .* currents)
        for j in 1:nc
            tau = (j - 0.5) / nc
            carrier = tau < 0.5 ? -0.5 + 2tau : 1.5 - 2tau
            ihat[j] = sum((refs[k] >= carrier ? 1.0 : 0.0) * currents[k]
                          for k in eachindex(refs)) - iavg
        end

        # Remove the finite-grid mean before integration. In the continuous
        # carrier limit this correction is zero; here it prevents numerical
        # charge drift from contaminating the voltage-ripple RMS.
        ihat .-= sum(ihat) / nc
        i_rms_sq += sum(abs2, ihat) / nc
        if source_active
            fill!(vhat, 0.0)
            cap_local_sq = 0.0
            source_local_sq = 0.0
            bridge_retained_sq = 0.0
            nh = min(inv.pwm_dc_harmonics, nc ÷ 2)
            for h in 1:nh
                ih = sum(ihat[j] * cis(-2pi*h*(j - 0.5)/nc)
                         for j in 1:nc) / nc * sinc(h/nc)
                harmonic_weight = h == nc ÷ 2 ? 1.0 : 2.0
                response = _dc_link_harmonic_response(
                    ih, 2pi*h*fsw, ceq,
                    inv.pwm_dc_source_r, inv.pwm_dc_source_l)
                dc_network_margin = min(dc_network_margin,
                                        response.admittance_margin)
                isfinite(response.voltage) || return (
                    i_rms=NaN, i_bridge_rms=sqrt(i_rms_sq), i_source_rms=NaN,
                    dv_rms=NaN, dv_pp=NaN, dv_upper_rms=NaN,
                    dv_lower_rms=NaN, dv_upper_pp=NaN, dv_lower_pp=NaN,
                    source_loss=NaN, dc_network_margin=dc_network_margin,
                    modulation_margin=modulation_margin)
                bridge_retained_sq += harmonic_weight * abs2(ih)
                cap_local_sq += harmonic_weight * abs2(response.cap_current)
                source_local_sq += harmonic_weight * abs2(response.source_current)
                source_loss += harmonic_weight *
                               something(inv.pwm_dc_source_r, 0.0) *
                               abs2(response.source_current)
                for j in 1:nc
                    vhat[j] += harmonic_weight * real(response.voltage *
                        cis(2pi*h*(j - 0.5)/nc))
                end
            end
            # The piecewise-constant bridge current also contains harmonics
            # above the retained network bandwidth. Assign their Parseval
            # residual to the capacitor: this preserves the exact open-source
            # limit and keeps the thermal reserve conservative when the source
            # impedance model is deliberately truncated.
            bridge_sample_sq = sum(abs2, ihat) / nc
            cap_local_sq += max(bridge_sample_sq - bridge_retained_sq, 0.0)
            i_cap_rms_sq += cap_local_sq
            i_source_rms_sq += source_local_sq
            dv_rms_sq += sum(abs2, vhat) / nc
            dv_pp = max(dv_pp, maximum(vhat) - minimum(vhat))
        else
            q = 0.0
            dt = 1 / (fsw * nc)
            for j in 1:nc
                q -= ihat[j] * dt
                vhat[j] = q / ceq
            end
            vhat .-= sum(vhat) / nc
            i_cap_rms_sq += sum(abs2, ihat) / nc
            dv_rms_sq += sum(abs2, vhat) / nc
            dv_pp = max(dv_pp, maximum(vhat) - minimum(vhat))
        end
    end
    dv_rms = sqrt(dv_rms_sq / nf)
    i_cap_rms = sqrt(i_cap_rms_sq / nf)
    i_source_rms = sqrt(i_source_rms_sq / nf)
    source_loss /= nf
    if inv.topology == :SPLIT_DC
        cu, cl = _split_capacitances(inv)
        upper_scale, lower_scale = ceq/cu, ceq/cl
        dvu, dvl = upper_scale*dv_rms, lower_scale*dv_rms
        dpu, dpl = upper_scale*dv_pp, lower_scale*dv_pp
    else
        dvu = dvl = dpu = dpl = 0.0
    end
    return (i_rms=i_cap_rms, i_bridge_rms=sqrt(i_rms_sq / nf),
            i_source_rms=i_source_rms, dv_rms=dv_rms, dv_pp=dv_pp,
            dv_upper_rms=dvu, dv_lower_rms=dvl,
            dv_upper_pp=dpu, dv_lower_pp=dpl, source_loss=source_loss,
            dc_network_margin=dc_network_margin,
            modulation_margin=modulation_margin)
end

# Switching-frequency AC-current audit. For each frozen fundamental angle, the
# ideal shared-carrier pole-voltage error is expanded into carrier harmonics and
# passed through the exact conductor-domain reduced-L or LCL network. This keeps
# mutual phase/neutral inductance, the grid-side arm, midpoint capacitance, and
# series damping in the frequency-domain calculation. Fundamental currents do
# not enter: the usual high-frequency approximation neglects resistive ripple
# voltage caused by the small switching-current perturbation itself.
function _pwm_ac_ripple_audit(inv, ure, uim, dre=0.0, dim=0.0,
                              nre=0.0, nim=0.0, nmean=0.0;
                              bre::Real=0.0, bim::Real=0.0)
    zero_result() = (
        converter_rms=zeros(3), converter_pp=zeros(3),
        grid_rms=zeros(3), grid_pp=zeros(3), shunt_rms=zeros(3),
        neutral_rms=0.0, neutral_pp=0.0)
    inv.pwm_ac_ripple || return zero_result()

    nf = inv.pwm_fundamental_samples
    nc = inv.pwm_carrier_samples
    nh = min(inv.pwm_ac_harmonics, nc ÷ 2)
    Rf, Xf = _series_filter_matrices(inv, 3, 1.0; side=:converter)
    Rg, Xg = _series_filter_matrices(inv, 3, 1.0; side=:grid)

    # THREE_LEG lives in the two-dimensional sum-zero subspace. Four-wire
    # topologies use phase currents as coordinates and reduce the primitive
    # conductor impedance with J=[ia,ib,ic,-ia-ib-ic].
    phase_map, Rcr, Xcr, Rgr, Xgr = if inv.topology == :THREE_LEG
        Q = [1/sqrt(2) 1/sqrt(6);
             -1/sqrt(2) 1/sqrt(6);
             0.0 -2/sqrt(6)]
        Q, Q' * Rf * Q, Q' * Xf * Q, Q' * Rg * Q, Q' * Xg * Q
    else
        size(Rf) == (4, 4) || throw(ArgumentError(
            "four-wire AC ripple audit requires a physical neutral conductor"))
        B = [Matrix{Float64}(I, 3, 3); -ones(1, 3)]
        Matrix{Float64}(I, 3, 3), B' * Rf * B, B' * Xf * B,
            B' * Rg * B, B' * Xg * B
    end
    Lcr = Xcr / (2pi * inv.f)
    Lgr = Xgr / (2pi * inv.f)
    has_lcl = _lcl_active(inv)

    conv_sq = zeros(3); grid_sq = zeros(3); shunt_sq = zeros(3)
    conv_pp = zeros(3); grid_pp = zeros(3)
    neutral_sq = 0.0; neutral_pp = 0.0
    pole_error = zeros(3, nc)
    iconv_h = zeros(ComplexF64, 3, nh)
    igrid_h = zeros(ComplexF64, 3, nh)
    ishunt_h = zeros(ComplexF64, 3, nh)

    for th in _sample_grid(nf)
        c1, s1 = cos(th), sin(th)
        c2, s2 = cos(2th), sin(2th)
        # Total bus including the split link's fundamental ripple (zero for
        # equal half-banks and monolithic links).
        rail = inv.v_dc + dre*c2 - dim*s2 + sqrt(2)*(bre*c1 - bim*s1)
        rail > 0 || return (
            converter_rms=fill(NaN, 3), converter_pp=fill(NaN, 3),
            grid_rms=fill(NaN, 3), grid_pp=fill(NaN, 3),
            shunt_rms=fill(NaN, 3), neutral_rms=NaN, neutral_pp=NaN)
        uph = [sqrt(2)*(_pole_re(inv, ure, k)*c1 - _pole_re(inv, uim, k)*s1) for k in 1:3]
        commands = if inv.topology == :SPLIT_DC
            nr = sqrt(2)*(nre*c1 - nim*s1) + nmean +
                 _split_midpoint_2w_ratio(inv)*(dre*c2 - dim*s2)
            uph .+ nr
        elseif inv.topology == :FOUR_LEG
            base = [uph; 0.0]
            gamma = inv.pwm_strategy == :CENTERED ?
                -(maximum(base) + minimum(base))/2 : 0.0
            base .+ gamma
        else
            gamma = inv.pwm_strategy == :CENTERED ?
                -(maximum(uph) + minimum(uph))/2 : 0.0
            uph .+ gamma
        end
        refs = commands ./ rail
        duties = 0.5 .+ refs
        (minimum(duties) >= -1e-9 && maximum(duties) <= 1 + 1e-9) ||
            return (converter_rms=fill(NaN, 3), converter_pp=fill(NaN, 3),
                    grid_rms=fill(NaN, 3), grid_pp=fill(NaN, 3),
                    shunt_rms=fill(NaN, 3), neutral_rms=NaN, neutral_pp=NaN)

        for j in 1:nc
            tau = (j - 0.5) / nc
            carrier = tau < 0.5 ? -0.5 + 2tau : 1.5 - 2tau
            leg_error = rail .* [
                (refs[k] >= carrier ? 1.0 : 0.0) - duties[k]
                for k in eachindex(refs)]
            if inv.topology == :FOUR_LEG
                pole_error[:, j] .= leg_error[1:3] .- leg_error[4]
            else
                pole_error[:, j] .= leg_error[1:3]
            end
        end

        fill!(iconv_h, 0); fill!(igrid_h, 0); fill!(ishunt_h, 0)
        for h in 1:nh
            # Midpoint quadrature plus the zero-order-hold sinc gives the exact
            # Fourier integral of the sampled piecewise-constant pole voltage.
            eh = ComplexF64[
                sum(pole_error[k, j] * cis(-2pi*h*(j - 0.5)/nc)
                    for j in 1:nc) / nc * sinc(h/nc)
                for k in 1:3]
            ecoord = phase_map' * eh
            wh = 2pi * h * inv.f_sw
            Zc = Rcr + im*wh*Lcr
            if has_lcl
                Zg = Rgr + im*wh*Lgr
                y = inv.c_filter_mid == 0.0 ? 0.0im :
                    1 / Complex(inv.r_filter_damping,
                                -1/(wh*inv.c_filter_mid))
                A = Zc * (I + y*Zg) + Zg
                igcoord = A \ ecoord
                vmcoord = Zg * igcoord
                ishcoord = y * vmcoord
                iccoord = igcoord + ishcoord
            else
                iccoord = Zc \ ecoord
                igcoord = iccoord
                ishcoord = zero(iccoord)
            end
            iconv_h[:, h] .= phase_map * iccoord
            igrid_h[:, h] .= phase_map * igcoord
            ishunt_h[:, h] .= phase_map * ishcoord
            conv_sq .+= 2 .* abs2.(iconv_h[:, h])
            grid_sq .+= 2 .* abs2.(igrid_h[:, h])
            shunt_sq .+= 2 .* abs2.(ishunt_h[:, h])
            neutral_sq += 2 * abs2(-sum(iconv_h[:, h]))
        end

        icwave = zeros(3, nc); igwave = zeros(3, nc)
        for j in 1:nc, h in 1:nh
            rot = cis(2pi*h*(j - 0.5)/nc)
            icwave[:, j] .+= 2 .* real.(iconv_h[:, h] .* rot)
            igwave[:, j] .+= 2 .* real.(igrid_h[:, h] .* rot)
        end
        for k in 1:3
            conv_pp[k] = max(conv_pp[k], maximum(icwave[k, :]) - minimum(icwave[k, :]))
            grid_pp[k] = max(grid_pp[k], maximum(igwave[k, :]) - minimum(igwave[k, :]))
        end
        inwave = -vec(sum(icwave; dims=1))
        neutral_pp = max(neutral_pp, maximum(inwave) - minimum(inwave))
    end
    return (converter_rms=sqrt.(conv_sq ./ nf), converter_pp=conv_pp,
            grid_rms=sqrt.(grid_sq ./ nf), grid_pp=grid_pp,
            shunt_rms=sqrt.(shunt_sq ./ nf),
            neutral_rms=sqrt(neutral_sq / nf), neutral_pp=neutral_pp)
end

"""
    AdvancedInverter(; id, bus, s_max, kwargs...)

An experimental inverter with an internal AC node behind an output filter. All
parameters are SI. Features are opt-in: with only `id`, `bus`, `s_max` (and a
zero filter) it is a plain grid-following converter at the POC.

# Required
- `id::String`, `bus::String` — identifier and point-of-connection bus.
- `s_max::Float64` — aggregate fundamental apparent-power rating (VA).
- `power_limit_location=:converter` — apply `s_max` at converter terminals
  (default), or `:poc` for net PCC exchange after the entire filter, including
  `b_filter_shunt`. Exactly one circle is enforced. It bounds `abs(sum(S_phase))`,
  not individual phase powers or harmonic apparent power. Filter and loss
  equations remain active; converter power may exceed `s_max` in `:poc` mode.

# Connection
- `phase_terminals=["1"]`, `neutral="n"` — phase conductor(s) and return terminal
  (`nothing` ⇒ referenced to ground). The three-phase topologies and grid-forming
  require three phases.

# Topology (three-phase switching-polytope DC-utilisation model)
- `topology=:SINGLE_PHASE` — one of `:SINGLE_PHASE` (internal-EMF model),
  `:THREE_LEG`, `:FOUR_LEG`, `:SPLIT_DC`. The three-phase topologies apply the
  time-sampled switching-polytope voltage feasibility on the internal-node
  voltage and require `v_dc` and `c_dc`. Current/thermal ratings are optional,
  including `In_max` and capacitor ratings on four-wire topologies. Omission
  removes the bound, not the neutral-path or capacitor-ripple equations.
  Aggregate power alone does not bound phase-redistribution currents.
- `v_dc` — DC-link voltage (V). `c_dc` — DC-link capacitance (F; per half for split).
- `dc_energy_model=:linearized` — retain the first-order ripple model by default.
  `:nonlinear` selects monolithic constant-input-power capacitor energy with
  exactly the declared cycle-mean `v_dc`; `dv2_max` bounds the actual Fourier
  coefficient. Optional `v_dc_min` / `v_dc_max` bound voltage extrema in this
  mode. Finite source branches, split links and implicit forward-controller
  backoff are outside the nonlinear option. Use constrained/voltage-aware
  allocation when combining it with embedded PWM thermal limits.
- `c_dc_upper`, `c_dc_lower` — optional split-link half-bank capacitances (F).
  Each defaults to `c_dc`; supplying either exposes unequal series capacitance,
  a mean midpoint offset when `midpoint_mean_model=:equal_charge`, and (for a finite or open line-frequency DC source,
  see `dc_source_r`) a 2ω midpoint ripple and a fundamental total-bus ripple.
  The neutral-current share of each bank follows the source model: one half
  each for an open source, `C_u/C_Σ` and `C_l/C_Σ` for an ideal stiff source.
- `m_max=1.0` — utilisation factor applied to the ideal two-level switching
  hull (dimensionless, `0 < m_max ≤ 1`).
- `In_max` — neutral current limit (A). For `:FOUR_LEG` this is the 4th leg's
  device (thermal) rating. For `:SPLIT_DC` it is the half-bank capacitor ripple
  rating **net of the 2ω allocation**: the same capacitors carry both the
  fundamental neutral current and the 2ω bus current, which sit at different
  frequencies and so combine in RMS. For a symmetric link,
  `In_max = 2·√(I_half_rated² − I_2ω,rms² − I_sw,rms²)` with
  `I_2ω,rms = |S̃|/(√2·v_dc)`. Passing the raw bank rating double-counts the
  capacitors and overstates neutral capability. Prefer `i_cap_max`, which makes
  that allocation endogenous instead of asking you to pre-compute it.
- `i_cap_max` — capacitor RMS ripple-current rating (A), three-phase topologies
  only: **per half-bank** for `:SPLIT_DC`, the whole DC-link bank otherwise.
  Supplying it stamps the simultaneous thermal allocation on both split
  half-banks. In the symmetric, equal-weight case this is
  `(|I_n|/2)² + I_2ω,rms² + i_sw² ≤ i_cap_max²`; unequal banks use their
  capacitance-proportional neutral shares. The neutral term is present only for
  `:SPLIT_DC`; the 4-leg's neutral flows through its 4th leg, not the caps. Thus
  the split between capacitor-rating and neutral-current limits is decided by the
  solve at the operating point rather than fixed as a nameplate. Composes with
  `In_max` — whichever binds, binds. For `:SPLIT_DC` it can also be supplied
  *instead of* `In_max`, since it bounds `|I_n|` on its own.
  **Rating convention:** because electrolytic ESR falls with frequency, the
  equal-weight sum above is only conservative if `i_cap_max` is referred to the
  *lowest* frequency in it — the 50/60 Hz neutral term. Refer the datasheet
  rating to that frequency using the capacitor manufacturer's own multiplier;
  passing a raw 100/120 Hz rating understates 50/60 Hz heating.
- `i_cap_upper_max`, `i_cap_lower_max` — optional per-half split-link thermal-
  equivalent current ratings (A). They compose with the common `i_cap_max`.
- `cap_thermal_weights=(1,1,1)` — squared-current weights for the fundamental
  neutral, 2ω, and switching components, respectively. Use ESR ratios referred
  to the rating frequency; the default reproduces the original RMS sum.
- `esr_dc` — monolithic-bank reference ESR (Ω). `esr_dc_upper` and
  `esr_dc_lower` are the split half-bank values. Together with
  `cap_thermal_weights`, these produce capacitor dissipation and add it to
  `p_dc`; zero defaults preserve the lossless-link model.
- `q_mid_balance_max` — optional split-link charge-transfer authority (C). The
  actuator can shift mean midpoint voltage by `2q/(C_upper+C_lower)`.
- `v_mid_mean_max` — optional magnitude limit on mean midpoint offset (V).
- `midpoint_mean_model=:balanced` — mean midpoint voltage before any balancing
  charge. `:balanced` holds it at half the bus, as bleeder resistors or a
  balancing loop do. `:equal_charge` uses `v_dc·(C_upper−C_lower)/(2(C_upper+C_lower))`,
  the offset of unequal series banks that carry equal charge.
- `i_sw` — optional constant switching-frequency RMS allowance (A) reserved out
  of a supplied common or half-bank capacitor rating (use when the
  electrolytics, not a parallel film cap, carry the `f_sw` component).
- `pwm_strategy=:NONE` — optional carrier-level DC-link ripple model. `:SPWM`
  uses zero common-mode injection; `:CENTERED` uses centered carrier PWM (the
  carrier-based SVM equivalent). The convenience solver closes the resulting
  capacitor-current reserve by conservative outer iteration; direct device
  stamping requires `pwm_strategy=:NONE` and an explicitly calibrated
  `pwm_current_factor` (plus any independent `i_sw` residual).
- `modulation` — the modulation the switching hull assumes, for
  `:THREE_LEG` and `:FOUR_LEG`. `:sinusoidal` (sinusoidal PWM with no
  common-mode, zero-sequence or third-harmonic injection) bounds each phase
  pole, measured from the DC midpoint or from a four-leg neutral pole held at
  mid-rail, by half the rail. `:svm` uses the ideal two-level hull, reached by
  space-vector or centered carrier PWM, which permits 2/√3 times more balanced
  voltage on a three-leg bridge. `pwm_strategy=:SPWM` requires `:sinusoidal`
  and `pwm_strategy=:CENTERED` requires `:svm`, so the solved point and the
  carrier audit agree. The default is `:svm` when `pwm_strategy=:CENTERED` and
  `:sinusoidal` otherwise. `:SPLIT_DC` fixes its midpoint and supports only
  `:sinusoidal`; `:SINGLE_PHASE` ignores the setting.
- `f_sw` — switching frequency (Hz), required when `pwm_strategy != :NONE`.
  `pwm_fundamental_samples` and `pwm_carrier_samples` set the two numerical
  quadrature grids used by the post-solve switching-state audit.
- `pwm_dc_source_r=nothing`, `pwm_dc_source_l=0` — optional series R–L
  impedance of the upstream DC source as seen from the link at carrier
  frequencies. With no branch the source is open to switching ripple and the
  capacitors carry all of it. `pwm_dc_harmonics` controls the finite-branch
  Fourier truncation.
- `dc_source_r=nothing`, `dc_source_l=0` — optional series R–L impedance of
  the DC source at line frequencies (ω and 2ω). With no branch the source is
  open there, as for an MPPT-regulated DC/DC stage whose control bandwidth lies
  below 100 Hz: the link capacitors carry all 2ω current and, in `:SPLIT_DC`,
  each half-bank carries half the neutral current whatever its capacitance. A
  branch shares 2ω current with the link and, for unequal half-banks, sets the
  fundamental neutral-current split and total-bus ripple; `dc_source_r=0`,
  `dc_source_l=0` is an ideal stiff source at both frequencies. Equal
  half-banks are unaffected at the fundamental for every source impedance. The
  carrier-frequency branch is configured separately by `pwm_dc_source_*`.
- `pwm_current_factor=0` — direct-stamping approximation
  `I_sw = pwm_current_factor*sqrt(sum(I_leg,rms^2))`. The convenience solver
  updates this factor from the carrier audit; set it explicitly only when
  composing a larger model around an externally calibrated operating region.
- `pwm_ac_ripple=false` — pass the ideal pole-voltage carrier harmonics through
  the conductor-domain reduced-L or LCL network. This reports converter/grid/
  shunt and neutral switching currents and closes them into any supplied
  `i_max`, `i_grid_max`, and `In_max` ratings. `pwm_ac_harmonics` truncates the
  carrier Fourier series and must not exceed half the carrier sample count.
- `pwm_ac_converter_reserve`, `pwm_ac_grid_reserve`, and
  `pwm_ac_neutral_reserve` are expert direct-stamping inputs (A RMS). The
  convenience solver calibrates them automatically; leave them zero otherwise.
- `pwm_current_envelope=false` — reserve an analytical all-duty AC switching
  current bound inside `i_max`, `i_grid_max` and `In_max`, in place of the
  truncated harmonic audit (`pwm_ac_ripple`; the two cannot be combined).
  Requires `v_dc_max`, `pwm_strategy=:CENTERED` or `:SPWM` and a monolithic
  three/four-leg bridge. An L filter needs proportional passive R and L. An
  LCL filter (wye bank, neutral or floating star) uses an exact lossless
  converter-arm enclosure plus a damped-LCL deviation bound, and bounds the
  grid arm separately.
- `pwm_dc_voltage_envelope=false` — additionally bound the carrier-frequency
  DC-link voltage excursion, so `v_dc_min`/`v_dc_max` constrain the combined
  low-frequency and carrier envelope. Requires `pwm_current_envelope=true`,
  `dc_energy_model=:nonlinear`, both DC voltage limits, an open
  carrier-frequency source, and no RMS-only allowances (`i_sw`,
  `pwm_current_factor`, manual AC reserves).
- `dv2_max` — optional cap on the 2ω bus-ripple amplitude (V).
- `dv_mid_max` — `:SPLIT_DC` only: optional cap on the RMS fundamental
  midpoint-to-ideal-midpoint voltage ripple (V).
- `i_zero_max`, `i_positive_max`, `i_negative_max` — optional RMS symmetrical-
  component current limits at the converter arm (A). These are useful for grid-code limits and for
  separating zero-sequence neutral stress from negative-sequence 2ω stress.
- `n_samples=36` — time-sampling grid for an outer approximation of continuous-
  time voltage feasibility. Standalone solvers refine violating angles using
  the independent continuous-time rail oracle.
- `f=50.0` — fundamental frequency (Hz).

# Output filter
- `r_filter=0.0`, `x_filter=0.0` — series filter impedance per phase (Ω).
- `r_filter_neutral=0.0`, `x_filter_neutral=0.0` — neutral-conductor series
  impedance (Ω). Its common voltage drop couples all phase-to-neutral KVL
  equations; it requires a physical `neutral` terminal.
- `r_filter_matrix=nothing`, `x_filter_matrix=nothing` — optional primitive
  conductor-domain series-impedance matrices (Ω), ordered as `phase_terminals`
  followed by `neutral` when present. They capture unequal conductors and mutual
  coupling. Supplying either matrix supersedes the scalar impedances; mixing the
  two parameterisations is rejected. Matrices must be finite and symmetric, and
  the resistance matrix must be positive semidefinite.
- `r_filter_grid`, `x_filter_grid` and their `_neutral` / `_matrix` variants —
  optional grid-side series arm. Supplying any grid-side arm or `c_filter_mid`
  activates an explicit LCL midpoint; the original filter becomes the
  converter-side arm.
- `c_filter_mid=0.0` — per-phase midpoint filter capacitance (F), connected in
  wye. `r_filter_damping=0.0` is its optional series damping resistance (Ω).
- `c_filter_star=:neutral` — the wye star point of the midpoint bank.
  `:neutral` ties it to `neutral` (or to ground when `neutral=nothing`).
  `:floating` leaves it unconnected, so the bank carries no zero-sequence
  current, as in a three-wire inverter; `:THREE_LEG` only. A delta bank is
  not represented.
- `i_grid_max=nothing` — optional grid-side arm current limit (A), distinct from
  converter-side `i_max` when the midpoint capacitor carries current.
- `b_filter_shunt=0.0` — additional grid-side (POC) shunt susceptance (S), kept
  separate from the LCL midpoint capacitor for backward compatibility.

# Internal EMF box / single-phase modulation
- `v_int_min`, `v_int_max` — per-phase EMF magnitude box (V; applies to all topologies).
- `modulation_max` — SINGLE_PHASE only (requires `v_dc`): utilisation factor on
  the ideal fundamental voltage of the bridge named by `single_phase_bridge`.
- `single_phase_bridge=:full_bridge` — `:full_bridge` gives
  `|V_int| ≤ modulation_max·v_dc/√2`; `:half_bridge` gives
  `|V_int| ≤ modulation_max·v_dc/(2√2)`. With several phase terminals only
  `:half_bridge` is accepted (half bridges against a shared DC midpoint).
  These are ideal linear-modulation limits without dead time or device drops.

# Grid-forming
- `grid_forming=false` — balanced positive-sequence internal EMF; the magnitude
  `v_gfm ∈ [v_int_min, v_int_max]` is a decision variable (composes with a topology).
  For `:THREE_LEG` the bridge has no zero-sequence path, so only the internal
  negative-sequence EMF is set to zero and `v_gfm` bounds the positive-sequence
  magnitude; the EMF's zero-sequence component follows the network. Other
  three-phase topologies hold the full balanced set relative to their reference.
  The negative-sequence current is then `-U2/Z_f`, the law also available to
  controllers as [`negative_sequence_virtual_impedance`](@ref).

# Converter losses
- `p_loss_fixed=0.0` (W), `a_loss=0.0` (W/A), `c_loss=0.0` (W/A²).

  The `a_loss` term needs the current MAGNITUDE, whose exact norm is
  non-differentiable at zero current. It is stamped as the shifted smooth norm
  `sqrt(|I|² + ε²) − ε`, which underestimates the exact norm by at most `ε`.
  The modelled loss is therefore biased LOW by at most `a_loss·ε` per
  conducting leg — a closed-form, one-sided budget, not a tuning knob. Phase `ε`
  is `1e-9` of the leg's own current rating, so the phase-relative bias is identical
  for every device in a heterogeneous fleet and identical in SI and per-unit.
  The fourth-leg norm instead uses its share of the absolute watt budget below,
  capped at 1 mA, because its current can vanish while all three phase currents
  remain nonzero. This avoids a needlessly stiff neutral-channel Hessian.
  If no rating is supplied the initial width is 1 mA. Every width is additionally
  capped so the sum of all conducting-leg linear-loss deficits is at most
  0.0001 W per inverter. That absolute watt budget is independent of solver
  tolerances and does not add an omitted current rating.
  With `a_loss == 0` no magnitude term is stamped at all. Reported currents
  are recomputed exactly after the solve and carry none of this bias.

!!! note "Engineering scaling and physical acceptance"
    Capability inequalities use their engineering ratings as scales by default,
    including the power/sequence linking rows and current-balance equations.
    `normalize_capability_constraints=false` is retained for numerical research;
    it does not bypass the independent physical publication gate. Single-phase
    ripple and scalar modulation limits are normalized as well.

    Standalone inverter solvers default `bound_relax_factor=0` before applying
    caller options. A caller can override that numerical setting, but the SI
    feasibility tolerances do not change. `physical_feasibility(result)` checks
    the solved phasors independently, including a full-cycle rail enclosure.
    `solve_status(result).publishable` requires both a successful solver outcome
    and a passing physical report. The original MOI statuses remain available.

# Double-frequency ripple / current
- `p_ripple_max` — SINGLE_PHASE only: bound on the 2ω power-ripple amplitude
  (VA); it does not by itself calculate capacitor voltage or RMS current.
- `i_max=nothing` — optional per-phase-conductor current limit (A). Strongly
  recommended for every three-phase topology: the aggregate `s_max` circle does
  not bound phase-redistribution currents whose per-phase powers cancel.
- `i_peak_max`, `i_grid_peak_max`, `In_peak_max` — optional peak-current limits
  (A) on the converter arm, grid arm and neutral. No peak rating is inferred
  from an RMS rating. With `pwm_strategy=:NONE` they bound the fundamental peak
  `√2·|I|`; with PWM they require `pwm_current_envelope=true` and include its
  carrier peak bound. They cannot be combined with manual RMS reserves, and
  `In_peak_max` requires a three-phase topology.
"""
Base.@kwdef struct AdvancedInverter <: AbstractDevice
    id::String
    bus::String
    phase_terminals::Vector{String} = ["1"]
    neutral::Union{String,Nothing} = "n"
    s_max::Float64
    power_limit_location::Symbol = :converter
    i_max::Union{Float64,Nothing} = nothing
    i_peak_max::Union{Float64,Nothing} = nothing
    i_grid_peak_max::Union{Float64,Nothing} = nothing
    In_peak_max::Union{Float64,Nothing} = nothing
    topology::Symbol = :SINGLE_PHASE
    v_dc::Union{Float64,Nothing} = nothing
    dc_energy_model::Symbol = :linearized
    v_dc_min::Union{Float64,Nothing} = nothing
    v_dc_max::Union{Float64,Nothing} = nothing
    c_dc::Union{Float64,Nothing} = nothing
    c_dc_upper::Union{Float64,Nothing} = nothing
    c_dc_lower::Union{Float64,Nothing} = nothing
    m_max::Float64 = 1.0
    In_max::Union{Float64,Nothing} = nothing
    i_cap_max::Union{Float64,Nothing} = nothing
    i_cap_upper_max::Union{Float64,Nothing} = nothing
    i_cap_lower_max::Union{Float64,Nothing} = nothing
    cap_thermal_weights::NTuple{3,Float64} = (1.0, 1.0, 1.0)
    esr_dc::Float64 = 0.0
    esr_dc_upper::Float64 = 0.0
    esr_dc_lower::Float64 = 0.0
    i_sw::Float64 = 0.0
    pwm_strategy::Symbol = :NONE
    modulation::Symbol = pwm_strategy === :CENTERED ? :svm : :sinusoidal
    f_sw::Union{Float64,Nothing} = nothing
    pwm_fundamental_samples::Int = 360
    pwm_carrier_samples::Int = 256
    pwm_dc_harmonics::Int = 64
    pwm_dc_source_r::Union{Float64,Nothing} = nothing
    pwm_dc_source_l::Float64 = 0.0
    dc_source_r::Union{Float64,Nothing} = nothing
    dc_source_l::Float64 = 0.0
    pwm_current_factor::Float64 = 0.0
    pwm_ac_ripple::Bool = false
    pwm_current_envelope::Bool = false
    pwm_dc_voltage_envelope::Bool = false
    pwm_ac_harmonics::Int = 64
    pwm_ac_converter_reserve::NTuple{3,Float64} = (0.0, 0.0, 0.0)
    pwm_ac_grid_reserve::NTuple{3,Float64} = (0.0, 0.0, 0.0)
    pwm_ac_neutral_reserve::Float64 = 0.0
    dv2_max::Union{Float64,Nothing} = nothing
    dv_mid_max::Union{Float64,Nothing} = nothing
    q_mid_balance_max::Union{Float64,Nothing} = nothing
    v_mid_mean_max::Union{Float64,Nothing} = nothing
    midpoint_mean_model::Symbol = :balanced
    i_zero_max::Union{Float64,Nothing} = nothing
    i_positive_max::Union{Float64,Nothing} = nothing
    i_negative_max::Union{Float64,Nothing} = nothing
    n_samples::Int = 36
    f::Float64 = 50.0
    r_filter::Float64 = 0.0
    x_filter::Float64 = 0.0
    r_filter_neutral::Float64 = 0.0
    x_filter_neutral::Float64 = 0.0
    r_filter_matrix::Union{Matrix{Float64},Nothing} = nothing
    x_filter_matrix::Union{Matrix{Float64},Nothing} = nothing
    r_filter_grid::Float64 = 0.0
    x_filter_grid::Float64 = 0.0
    r_filter_grid_neutral::Float64 = 0.0
    x_filter_grid_neutral::Float64 = 0.0
    r_filter_grid_matrix::Union{Matrix{Float64},Nothing} = nothing
    x_filter_grid_matrix::Union{Matrix{Float64},Nothing} = nothing
    c_filter_mid::Float64 = 0.0
    r_filter_damping::Float64 = 0.0
    c_filter_star::Symbol = :neutral
    i_grid_max::Union{Float64,Nothing} = nothing
    b_filter_shunt::Float64 = 0.0
    v_int_min::Union{Float64,Nothing} = nothing
    v_int_max::Union{Float64,Nothing} = nothing
    modulation_max::Union{Float64,Nothing} = nothing
    single_phase_bridge::Symbol = :full_bridge
    grid_forming::Bool = false
    p_loss_fixed::Float64 = 0.0
    a_loss::Float64 = 0.0
    c_loss::Float64 = 0.0
    p_ripple_max::Union{Float64,Nothing} = nothing
end

function _with_pwm_closure(inv::AdvancedInverter, factor::Float64,
                           converter_reserve::NTuple{3,Float64},
                           grid_reserve::NTuple{3,Float64},
                           neutral_reserve::Float64)
    names = fieldnames(AdvancedInverter)
    values = Tuple(getfield(inv, name) for name in names)
    parameters = NamedTuple{names}(values)
    return AdvancedInverter(; merge(parameters,
        (pwm_strategy=:NONE,
         pwm_dc_source_r=nothing, pwm_dc_source_l=0.0,
         pwm_current_factor=factor, pwm_ac_ripple=false,
         pwm_ac_converter_reserve=converter_reserve,
         pwm_ac_grid_reserve=grid_reserve,
         pwm_ac_neutral_reserve=neutral_reserve))...)
end

const _THREE_PHASE_TOPOLOGIES = (:THREE_LEG, :FOUR_LEG, :SPLIT_DC)

_split_capacitances(inv) =
    (something(inv.c_dc_upper, inv.c_dc), something(inv.c_dc_lower, inv.c_dc))

# Line-frequency DC-source impedance at angular frequency `omega`, or `nothing`
# for an open (high-impedance) source.
_dc_source_impedance(inv, omega) = inv.dc_source_r === nothing ? nothing :
    complex(inv.dc_source_r, omega*inv.dc_source_l)

_dc_link_capacitance(inv) = inv.topology == :SPLIT_DC ?
    (c -> c[1]*c[2]/(c[1] + c[2]))(_split_capacitances(inv)) : inv.c_dc

# Complex factor k with bus-ripple phasor D = -(S̃/V_dc)·k at 2ω: the bridge's
# 2ω current S̃/V_dc divides between the link capacitance and the source branch.
# The open source gives the classical k = 1/(j2ωC_eq).
function _dc_ripple_factor(inv)
    Omega = 2*(2pi*inv.f)
    ceq = _dc_link_capacitance(inv)
    zs = _dc_source_impedance(inv, Omega)
    return zs === nothing ? 1/(im*Omega*ceq) : zs/(1 + im*Omega*ceq*zs)
end

# Split-link fundamental response to the bridge return current J = ΣI_phase
# (SI phasor, flowing back into the midpoint). Averaged rail currents carry
# -J/2 each, so the source current is i_s = ρJ/2 with
# ρ = (C_l-C_u)/(C_Σ + jωC_uC_lZ_s); the half-bank currents are
# i_u = J(ρ-1)/2 and i_l = J(ρ+1)/2. Returns the coefficients mapping J to the
# midpoint displacement from the bus centre (κ_n), the total-bus ripple (κ_b),
# and the squared current-share weights of the two banks.
function _split_fundamental_coefficients(inv)
    cu, cl = _split_capacitances(inv)
    omega = 2pi*inv.f
    zs = _dc_source_impedance(inv, omega)
    csum = cu + cl
    rho = zs === nothing ? 0.0im : (cl - cu)/(csum + im*omega*cu*cl*zs)
    upper = (rho - 1)/2
    lower = (rho + 1)/2
    du = upper/(im*omega*cu)
    dl = lower/(im*omega*cl)
    return (midpoint=(dl - du)/2, bus=du + dl,
            upper_weight=abs2(upper), lower_weight=abs2(lower))
end

"""
    dc_source_line_frequency_diagnostics(inv; converter_voltage, converter_current)

Reconstruct source-branch current at ω and 2ω and its resistive dissipation
from three RMS converter-terminal voltage/current phasors. Fundamental source
current exists only for an unequal split link; the 2ω excitation is
`(sum(U .* I) + N*sum(I))/v_dc` (peak), where the split-link midpoint term
`N*sum(I)` is zero for a monolithic link. Returned source phasors explicitly distinguish RMS
at ω from peak at 2ω. `resolved=false` flags singular/ill-conditioned source
sharing; `network_margin` is a normalized cancellation screen, not stability.

`dc_source_r/l` describes the small-signal source impedance at these frequencies.
Its dissipation is **outside** the mean DC-link input boundary used by `p_dc`,
`InverterControlRequest.p_available` and `DCSourceBounds`. Those powers include
converter and modeled capacitor ESR loss, but no upstream source/DC–DC loss.
This diagnostic does not impose an upstream availability bound or model the DC
mean-current path, source regulator, switching-frequency loss or DC standby.
It is not a source-component thermal rating or dynamic-stability certificate.
"""
function dc_source_line_frequency_diagnostics(inv::AdvancedInverter;
        converter_voltage,converter_current)
    _validate_inverter(inv)
    inv.topology in _THREE_PHASE_TOPOLOGIES || throw(ArgumentError("requires a three-phase inverter"))
    length(converter_voltage)==length(converter_current)==3 || throw(DimensionMismatch("provide three converter RMS phasors"))
    u=ComplexF64.(collect(converter_voltage));i=ComplexF64.(collect(converter_current))
    all(isfinite,vcat(u,i)) || throw(ArgumentError("converter phasors must be finite"))
    omega=2pi*inv.f;excitation=(sum(u.*i)+_split_midpoint_excitation(inv,sum(i)))/inv.v_dc
    fundamental=0im;second=0im;margin=1.
    if inv.dc_source_r!==nothing
        term=im*2omega*_dc_link_capacitance(inv)*_dc_source_impedance(inv,2omega)
        margin=abs(1+term)/(1+abs(term))
        second=excitation/(1+term)
        if inv.topology===:SPLIT_DC
            cu,cl=_split_capacitances(inv)
            term=im*omega*cu*cl*_dc_source_impedance(inv,omega)
            margin=min(margin,abs(cu+cl+term)/(cu+cl+abs(term)))
            fundamental=(cl-cu)*sum(i)/(2*(cu+cl+term))
        end
    end
    fundamental_rms=abs(fundamental);second_rms=abs(second)/sqrt(2)
    loss=something(inv.dc_source_r,0.)*(fundamental_rms^2+second_rms^2)
    finite=all(isfinite,(fundamental,second,loss))
    (finite=finite,resolved=finite && margin>64eps(Float64),network_margin=margin,
        source_present=inv.dc_source_r!==nothing,
        frequency_Hz=inv.f,source_fundamental_current_A=fundamental,
        source_second_harmonic_peak_current_A=second,
        source_fundamental_current_rms_A=fundamental_rms,
        source_second_harmonic_current_rms_A=second_rms,source_line_frequency_loss_W=loss,
        mean_power_boundary=:dc_link,upstream_mean_path_loss_included=false)
end

# Extra 2ω DC-bus excitation of a split link, in VA (peak phasor convention of
# Σ U·I). Each half-bridge modulates its phase voltage relative to the moving
# midpoint, so its duty is ½ + (u_k + n)/v and the 2ω rail power is
# Σ U_k I_k + N·J, with N = κ_n J the fundamental midpoint phasor and J = Σ I.
# Equivalently, the midpoint capacitors store energy ∝ n², whose 2ω part the
# series bus must supply. Zero for monolithic links.
_split_midpoint_excitation(inv, j) =
    inv.topology === :SPLIT_DC ? _split_fundamental_coefficients(inv).midpoint*j^2 : zero(j)

# Ratio of the 2ω midpoint displacement to the 2ω bus ripple: the series
# 2ω charge divides the bus ripple between half-banks as C_eq/C_u and C_eq/C_l.
# Solved split-link fundamental total-bus ripple phasor (SI, RMS).
function _split_bus_ripple_value(inv, h)
    inv.topology == :SPLIT_DC || return 0.0, 0.0
    kb = _split_fundamental_coefficients(inv).bus
    j = sum(complex(JuMP.value(h.cri[k]), JuMP.value(h.cii[k])) for k in 1:3) * h.ib
    return reim(kb*j)
end

# Mean midpoint displacement from the centre of the bus before any declared
# balancing charge. `:balanced` is a link whose bleeder resistors or balancing
# loop hold the midpoint at half the bus; `:equal_charge` is two series
# capacitors that have only ever carried the same charge.
function _split_natural_mean(inv)
    inv.topology == :SPLIT_DC && inv.midpoint_mean_model === :equal_charge || return 0.0
    cu, cl = _split_capacitances(inv)
    return inv.v_dc * (cu - cl) / (2(cu + cl))
end

# Fundamental RMS voltage available from one ideal single-phase bridge:
# a full bridge swings its output over ±V_dc, a half bridge over ±V_dc/2.
function _single_phase_voltage_cap(inv)
    (inv.topology === :SINGLE_PHASE && inv.modulation_max !== nothing &&
     inv.v_dc !== nothing) || return nothing
    utilisation = inv.single_phase_bridge === :half_bridge ? 1/(2sqrt(2)) : 1/sqrt(2)
    return inv.modulation_max * inv.v_dc * utilisation
end

# A finite single-phase DC capacitor droops at 2ω. With constant source power the
# bridge's 2ω power S̃ = ΣU·I (RMS phasors, unconjugated) gives the bus voltage
# v(θ) = V_dc + Re(D e^{j2θ}), D = -S̃·k/V_dc with k = 1/(j2ωC). An ideal bridge
# synthesises only |u(θ)| ≤ s·m·v(θ), with s = 1 (full) or 1/2 (half bridge).
# Without `c_dc` the bus is stiff and the scalar RMS cap above is exact.
_single_phase_droop_active(inv) =
    _single_phase_voltage_cap(inv) !== nothing && inv.c_dc !== nothing
_single_phase_rail_scale(inv) =
    inv.modulation_max * (inv.single_phase_bridge === :half_bridge ? 0.5 : 1.0)
_single_phase_bus_ripple(inv, s2) = -s2 * _dc_ripple_factor(inv) / inv.v_dc

# One separating sample θ of the drooped single-phase rail, both signs, every
# phase terminal. `vrint`/`viint` and the ripple components are model units.
function _add_single_phase_droop_cut!(m, inv, vrint, viint, ripple_re, ripple_im,
                                      vb, sb, theta)
    kr, ki = reim(_dc_ripple_factor(inv))
    v = inv.v_dc
    s2r = ripple_re * sb; s2i = ripple_im * sb
    dre = -(kr * s2r - ki * s2i) / v
    dim = -(ki * s2r + kr * s2i) / v
    scale = _single_phase_rail_scale(inv)
    c1, s1 = cos(theta), sin(theta); c2, s2 = cos(2theta), sin(2theta)
    for k in eachindex(vrint), sg in (-1.0, 1.0)
        JuMP.@constraint(m, sg * sqrt(2) * (vrint[k] * c1 - viint[k] * s1) * vb / v <=
                            scale * (1 + (dre * c2 - dim * s2) / v))
    end
end

_split_midpoint_2w_ratio(inv) = inv.topology == :SPLIT_DC ?
    (c -> (c[1] - c[2])/(2(c[1] + c[2])))(_split_capacitances(inv)) : 0.0

function _validate_inverter(inv::AdvancedInverter, nets=())
    _validate_dc_energy_model(inv)
    _validate_connection(inv.id, inv.bus, inv.phase_terminals, inv.neutral, nets)
    inv.topology in (:SINGLE_PHASE, _THREE_PHASE_TOPOLOGIES...) ||
        throw(ArgumentError("unknown topology :$(inv.topology)"))
    inv.pwm_strategy in (:NONE, :SPWM, :CENTERED) || throw(ArgumentError(
        "inverter '$(inv.id)' pwm_strategy must be :NONE, :SPWM, or :CENTERED"))
    inv.modulation in (:sinusoidal, :svm) || throw(ArgumentError(
        "inverter '$(inv.id)' modulation must be :sinusoidal or :svm"))
    inv.pwm_strategy === :CENTERED && inv.modulation !== :svm && throw(ArgumentError(
        "inverter '$(inv.id)' pwm_strategy=:CENTERED is carrier-based SVM; " *
        "set modulation=:svm"))
    inv.pwm_strategy === :SPWM && inv.modulation !== :sinusoidal && throw(ArgumentError(
        "inverter '$(inv.id)' pwm_strategy=:SPWM requires modulation=:sinusoidal"))
    inv.topology === :SPLIT_DC && inv.modulation === :svm && throw(ArgumentError(
        "inverter '$(inv.id)' :SPLIT_DC fixes its midpoint and supports only " *
        "modulation=:sinusoidal"))

    inv.power_limit_location in (:converter, :poc) || throw(ArgumentError(
        "power_limit_location must be :converter or :poc"))
    inv.single_phase_bridge in (:full_bridge, :half_bridge) || throw(ArgumentError(
        "inverter '$(inv.id)' single_phase_bridge must be :full_bridge or :half_bridge"))
    inv.midpoint_mean_model in (:balanced, :equal_charge) || throw(ArgumentError(
        "inverter '$(inv.id)' midpoint_mean_model must be :balanced or :equal_charge"))
    inv.midpoint_mean_model === :balanced || inv.topology == :SPLIT_DC ||
        throw(ArgumentError("inverter '$(inv.id)' midpoint_mean_model applies only to :SPLIT_DC"))
    inv.single_phase_bridge === :full_bridge || inv.topology === :SINGLE_PHASE ||
        throw(ArgumentError("inverter '$(inv.id)' single_phase_bridge applies only to :SINGLE_PHASE"))
    # Full bridges on several phases of one DC link would short the link
    # through the shared neutral; only half bridges to a DC midpoint can share it.
    if inv.topology === :SINGLE_PHASE && inv.modulation_max !== nothing &&
       length(inv.phase_terminals) > 1 && inv.single_phase_bridge === :full_bridge
        throw(ArgumentError("inverter '$(inv.id)' modulation_max with several phase " *
            "terminals requires single_phase_bridge=:half_bridge or a three-phase topology"))
    end
    isfinite(inv.s_max) && inv.s_max > 0 || throw(ArgumentError(
        "inverter '$(inv.id)' s_max must be finite and > 0"))
    for (name, value) in (("r_filter", inv.r_filter), ("x_filter", inv.x_filter),
                          ("r_filter_neutral", inv.r_filter_neutral),
                          ("x_filter_neutral", inv.x_filter_neutral),
                          ("r_filter_grid", inv.r_filter_grid),
                          ("x_filter_grid", inv.x_filter_grid),
                          ("r_filter_grid_neutral", inv.r_filter_grid_neutral),
                          ("x_filter_grid_neutral", inv.x_filter_grid_neutral),
                          ("c_filter_mid", inv.c_filter_mid),
                          ("r_filter_damping", inv.r_filter_damping),
                          ("esr_dc", inv.esr_dc),
                          ("esr_dc_upper", inv.esr_dc_upper),
                          ("esr_dc_lower", inv.esr_dc_lower),
                          ("pwm_dc_source_l", inv.pwm_dc_source_l),
                          ("pwm_current_factor", inv.pwm_current_factor),
                          ("pwm_ac_neutral_reserve", inv.pwm_ac_neutral_reserve),
                          ("b_filter_shunt", inv.b_filter_shunt),
                          ("m_max", inv.m_max), ("f", inv.f),
                          ("p_loss_fixed", inv.p_loss_fixed),
                          ("a_loss", inv.a_loss), ("c_loss", inv.c_loss))
        isfinite(value) || throw(ArgumentError(
            "inverter '$(inv.id)' $name must be finite"))
    end
    inv.r_filter >= 0 || throw(ArgumentError(
        "inverter '$(inv.id)' r_filter must be >= 0"))
    inv.r_filter_neutral >= 0 || throw(ArgumentError(
        "inverter '$(inv.id)' r_filter_neutral must be >= 0"))
    inv.r_filter_grid >= 0 || throw(ArgumentError(
        "inverter '$(inv.id)' r_filter_grid must be >= 0"))
    inv.r_filter_grid_neutral >= 0 || throw(ArgumentError(
        "inverter '$(inv.id)' r_filter_grid_neutral must be >= 0"))
    inv.c_filter_mid >= 0 || throw(ArgumentError(
        "inverter '$(inv.id)' c_filter_mid must be >= 0"))
    inv.r_filter_damping >= 0 || throw(ArgumentError(
        "inverter '$(inv.id)' r_filter_damping must be >= 0"))
    inv.r_filter_damping > 0 && inv.c_filter_mid == 0 && throw(ArgumentError(
        "inverter '$(inv.id)' r_filter_damping requires c_filter_mid > 0"))
    inv.c_filter_star in (:neutral, :floating) || throw(ArgumentError(
        "inverter '$(inv.id)' c_filter_star must be :neutral or :floating"))
    inv.c_filter_star === :floating && inv.topology !== :THREE_LEG && throw(ArgumentError(
        "inverter '$(inv.id)' c_filter_star=:floating requires :THREE_LEG"))
    all(x -> x >= 0, (inv.esr_dc, inv.esr_dc_upper, inv.esr_dc_lower)) ||
        throw(ArgumentError("inverter '$(inv.id)' DC-link ESR values must be >= 0"))
    inv.pwm_dc_source_l >= 0 || throw(ArgumentError(
        "inverter '$(inv.id)' pwm_dc_source_l must be >= 0"))
    if inv.pwm_dc_source_r !== nothing
        isfinite(inv.pwm_dc_source_r) && inv.pwm_dc_source_r >= 0 ||
            throw(ArgumentError("inverter '$(inv.id)' pwm_dc_source_r must be " *
                                "finite and >= 0 when supplied"))
    end
    isfinite(inv.dc_source_l) && inv.dc_source_l >= 0 || throw(ArgumentError(
        "inverter '$(inv.id)' dc_source_l must be finite and >= 0"))
    if inv.dc_source_r !== nothing
        isfinite(inv.dc_source_r) && inv.dc_source_r >= 0 ||
            throw(ArgumentError("inverter '$(inv.id)' dc_source_r must be " *
                                "finite and >= 0 when supplied"))
    elseif inv.dc_source_l > 0
        throw(ArgumentError("inverter '$(inv.id)' dc_source_l requires " *
                            "dc_source_r (use 0 for a lossless branch)"))
    end
    inv.pwm_current_factor >= 0 || throw(ArgumentError(
        "inverter '$(inv.id)' pwm_current_factor must be >= 0"))
    all(isfinite, inv.pwm_ac_converter_reserve) &&
        all(x -> x >= 0, inv.pwm_ac_converter_reserve) || throw(ArgumentError(
            "inverter '$(inv.id)' pwm_ac_converter_reserve must be finite and >= 0"))
    all(isfinite, inv.pwm_ac_grid_reserve) &&
        all(x -> x >= 0, inv.pwm_ac_grid_reserve) || throw(ArgumentError(
            "inverter '$(inv.id)' pwm_ac_grid_reserve must be finite and >= 0"))
    all(isfinite, inv.cap_thermal_weights) && all(x -> x >= 0, inv.cap_thermal_weights) ||
        throw(ArgumentError("inverter '$(inv.id)' cap_thermal_weights must be finite and >= 0"))

    ncond = length(inv.phase_terminals) + (inv.neutral === nothing ? 0 : 1)
    function validate_primitive(label, rp, xp, rn, xn, rmat, xmat)
        matrix_mode = rmat !== nothing || xmat !== nothing
        matrix_mode || return
        any(x -> !iszero(x), (rp, xp, rn, xn)) && throw(ArgumentError(
            "inverter '$(inv.id)' $label matrix impedance cannot be mixed with " *
            "scalar phase/neutral impedances"))
        for (name, M) in (("r_$(label)_matrix", rmat), ("x_$(label)_matrix", xmat))
            M === nothing && continue
            size(M) == (ncond, ncond) || throw(ArgumentError(
                "inverter '$(inv.id)' $name must be $ncond×$ncond in conductor order"))
            all(isfinite, M) || throw(ArgumentError(
                "inverter '$(inv.id)' $name must contain only finite values"))
            isapprox(M, transpose(M); rtol=1e-10, atol=1e-12) || throw(ArgumentError(
                "inverter '$(inv.id)' $name must be symmetric"))
        end
        if rmat !== nothing
            R = Symmetric(rmat)
            tol = 1e-10 * max(1.0, opnorm(rmat, Inf))
            eigmin(R) >= -tol || throw(ArgumentError(
                "inverter '$(inv.id)' r_$(label)_matrix must be positive semidefinite"))
        end
    end
    validate_primitive("filter", inv.r_filter, inv.x_filter,
        inv.r_filter_neutral, inv.x_filter_neutral,
        inv.r_filter_matrix, inv.x_filter_matrix)
    validate_primitive("filter_grid", inv.r_filter_grid, inv.x_filter_grid,
        inv.r_filter_grid_neutral, inv.x_filter_grid_neutral,
        inv.r_filter_grid_matrix, inv.x_filter_grid_matrix)
    0 < inv.m_max <= 1 || throw(ArgumentError(
        "inverter '$(inv.id)' m_max must satisfy 0 < m_max <= 1"))
    inv.f > 0 || throw(ArgumentError(
        "inverter '$(inv.id)' f must be > 0"))
    all(x -> x >= 0, (inv.p_loss_fixed, inv.a_loss, inv.c_loss)) ||
        throw(ArgumentError("inverter '$(inv.id)' loss coefficients must be >= 0"))

    for (name, value) in (("i_max", inv.i_max), ("i_grid_max", inv.i_grid_max),
                          ("v_dc", inv.v_dc),
                          ("c_dc", inv.c_dc), ("c_dc_upper", inv.c_dc_upper),
                          ("c_dc_lower", inv.c_dc_lower), ("In_max", inv.In_max),
                          ("i_cap_max", inv.i_cap_max),
                          ("i_cap_upper_max", inv.i_cap_upper_max),
                          ("i_cap_lower_max", inv.i_cap_lower_max),
                          ("f_sw", inv.f_sw),
                          ("dv2_max", inv.dv2_max), ("dv_mid_max", inv.dv_mid_max),
                          ("q_mid_balance_max", inv.q_mid_balance_max),
                          ("v_mid_mean_max", inv.v_mid_mean_max),
                          ("i_zero_max", inv.i_zero_max),
                          ("i_positive_max", inv.i_positive_max),
                          ("i_negative_max", inv.i_negative_max),
                          ("v_int_max", inv.v_int_max),
                          ("modulation_max", inv.modulation_max),
                          ("p_ripple_max", inv.p_ripple_max))
        value === nothing || (isfinite(value) && value > 0) || throw(ArgumentError(
            "inverter '$(inv.id)' $name must be finite and > 0 when supplied"))
    end
    if inv.v_int_min !== nothing
        isfinite(inv.v_int_min) && inv.v_int_min >= 0 || throw(ArgumentError(
            "inverter '$(inv.id)' v_int_min must be finite and >= 0"))
    end
    inv.v_int_min !== nothing && inv.v_int_max !== nothing &&
        inv.v_int_min > inv.v_int_max && throw(ArgumentError(
            "inverter '$(inv.id)' requires v_int_min <= v_int_max"))

    is_3ph = inv.topology in _THREE_PHASE_TOPOLOGIES
    sequence_limits = (inv.i_zero_max, inv.i_positive_max, inv.i_negative_max)
    if is_3ph
        length(inv.phase_terminals) == 3 || throw(ArgumentError(
            "topology :$(inv.topology) requires 3 phase_terminals"))
        (inv.v_dc !== nothing && inv.c_dc !== nothing) || throw(ArgumentError(
            "topology :$(inv.topology) requires v_dc and c_dc"))
        inv.n_samples >= 4 || throw(ArgumentError(
            "topology :$(inv.topology) requires n_samples >= 4"))
        inv.modulation_max === nothing || throw(ArgumentError(
            "inverter '$(inv.id)' modulation_max applies only to :SINGLE_PHASE"))
        inv.p_ripple_max === nothing || throw(ArgumentError(
            "inverter '$(inv.id)' p_ripple_max applies only to :SINGLE_PHASE"))
        if inv.pwm_strategy != :NONE
            inv.f_sw !== nothing || throw(ArgumentError(
                "inverter '$(inv.id)' pwm_strategy requires f_sw"))
            all(x -> x === nothing,
                (inv.i_cap_max, inv.i_cap_upper_max, inv.i_cap_lower_max)) &&
                throw(ArgumentError("inverter '$(inv.id)' pwm_strategy requires " *
                                    "a capacitor-current rating for reserve closure"))
            inv.f_sw > inv.f || throw(ArgumentError(
                "inverter '$(inv.id)' f_sw must exceed fundamental frequency f"))
            inv.pwm_fundamental_samples >= 12 || throw(ArgumentError(
                "inverter '$(inv.id)' pwm_fundamental_samples must be >= 12"))
            inv.pwm_carrier_samples >= 16 && iseven(inv.pwm_carrier_samples) ||
                throw(ArgumentError("inverter '$(inv.id)' pwm_carrier_samples " *
                                    "must be even and >= 16"))
            if inv.pwm_dc_source_r !== nothing || inv.pwm_dc_source_l > 0
                1 <= inv.pwm_dc_harmonics <= inv.pwm_carrier_samples ÷ 2 ||
                    throw(ArgumentError("inverter '$(inv.id)' pwm_dc_harmonics must " *
                                        "be between 1 and pwm_carrier_samples/2"))
            end
            inv.topology == :SPLIT_DC && inv.pwm_strategy == :CENTERED &&
                throw(ArgumentError("inverter '$(inv.id)' :SPLIT_DC supports " *
                                    "pwm_strategy=:SPWM only; its midpoint is fixed"))
        end
        if inv.pwm_ac_ripple
            inv.pwm_strategy != :NONE || throw(ArgumentError(
                "inverter '$(inv.id)' pwm_ac_ripple requires an active pwm_strategy"))
            1 <= inv.pwm_ac_harmonics <= inv.pwm_carrier_samples ÷ 2 ||
                throw(ArgumentError("inverter '$(inv.id)' pwm_ac_harmonics must " *
                                    "be between 1 and pwm_carrier_samples/2"))
            if inv.topology != :THREE_LEG && inv.neutral === nothing
                throw(ArgumentError("inverter '$(inv.id)' four-wire AC ripple " *
                                    "audit requires a physical neutral terminal"))
            end
            _, Xf_si = _series_filter_matrices(inv, 3, 1.0; side=:converter)
            Xactive = if inv.topology == :THREE_LEG
                Q = [1/sqrt(2) 1/sqrt(6);
                     -1/sqrt(2) 1/sqrt(6);
                     0.0 -2/sqrt(6)]
                Q' * Xf_si * Q
            else
                B = [Matrix{Float64}(I, 3, 3); -ones(1, 3)]
                B' * Xf_si * B
            end
            minimum(eigvals(Symmetric((Xactive + Xactive')/2))) > 1e-12 ||
                throw(ArgumentError("inverter '$(inv.id)' pwm_ac_ripple requires " *
                                    "positive converter-side inductance in every active mode"))
        end
        # Neutral and capacitor thermal ratings are optional. Their omission
        # removes protection bounds, not the topology or ripple equations.
        if inv.topology == :SPLIT_DC && inv.v_mid_mean_max !== nothing &&
           inv.q_mid_balance_max === nothing
            natural_mean = _split_natural_mean(inv)
            abs(natural_mean) <= inv.v_mid_mean_max || throw(ArgumentError(
                "inverter '$(inv.id)' natural mean midpoint offset exceeds " *
                "v_mid_mean_max; supply q_mid_balance_max or relax the limit"))
        end
    elseif inv.modulation_max !== nothing && inv.v_dc === nothing
        throw(ArgumentError(
            "inverter '$(inv.id)' modulation_max requires v_dc"))
    end
    if !is_3ph && (inv.dv2_max!==nothing || inv.In_max!==nothing ||
                   inv.dc_source_r!==nothing || inv.dc_source_l!=0.)
        throw(ArgumentError("inverter '$(inv.id)' DC-bus voltage/source and neutral " *
            "ratings require a three-phase topology; :SINGLE_PHASE supports p_ripple_max"))
    end
    if !is_3ph && inv.pwm_strategy != :NONE
        throw(ArgumentError("inverter '$(inv.id)' pwm_strategy requires a " *
                            "three-phase topology"))
    end
    source_active = inv.pwm_dc_source_r !== nothing || inv.pwm_dc_source_l > 0
    source_active && inv.pwm_strategy == :NONE && throw(ArgumentError(
        "inverter '$(inv.id)' DC-source switching impedance requires an active " *
        "pwm_strategy"))
    inv.pwm_dc_source_r === 0.0 && inv.pwm_dc_source_l == 0.0 &&
        throw(ArgumentError("inverter '$(inv.id)' DC-source switching impedance " *
                            "cannot be an ideal short; supply positive R or L"))
    if !is_3ph && inv.pwm_current_factor != 0
        throw(ArgumentError("inverter '$(inv.id)' pwm_current_factor requires a " *
                            "three-phase topology"))
    end
    if !is_3ph && (inv.pwm_ac_ripple || any(!=(0.0), inv.pwm_ac_converter_reserve) ||
                   any(!=(0.0), inv.pwm_ac_grid_reserve) ||
                   inv.pwm_ac_neutral_reserve != 0.0)
        throw(ArgumentError("inverter '$(inv.id)' AC PWM ripple parameters require " *
                            "a three-phase topology"))
    end
    if !is_3ph && any(x -> x !== nothing, sequence_limits)
        throw(ArgumentError("inverter '$(inv.id)' symmetrical-component current " *
                            "limits require a three-phase topology"))
    end
    if inv.dv_mid_max !== nothing && inv.topology != :SPLIT_DC
        throw(ArgumentError("inverter '$(inv.id)' dv_mid_max applies only to :SPLIT_DC"))
    end
    split_only = (inv.c_dc_upper, inv.c_dc_lower, inv.i_cap_upper_max,
                  inv.i_cap_lower_max, inv.q_mid_balance_max, inv.v_mid_mean_max)
    if inv.topology != :SPLIT_DC && (any(x -> x !== nothing, split_only) ||
                                     inv.esr_dc_upper != 0.0 || inv.esr_dc_lower != 0.0)
        throw(ArgumentError("inverter '$(inv.id)' upper/lower DC-link parameters " *
                            "apply only to :SPLIT_DC"))
    end
    if inv.topology == :SPLIT_DC && inv.esr_dc != 0.0
        throw(ArgumentError("inverter '$(inv.id)' esr_dc is for a monolithic link; " *
                            "use esr_dc_upper/esr_dc_lower for :SPLIT_DC"))
    end
    if inv.neutral === nothing &&
       (inv.r_filter_neutral != 0.0 || inv.x_filter_neutral != 0.0 ||
        inv.r_filter_grid_neutral != 0.0 || inv.x_filter_grid_neutral != 0.0)
        throw(ArgumentError("inverter '$(inv.id)' neutral filter impedance requires " *
                            "a physical neutral terminal"))
    end
    if !is_3ph && (inv.i_cap_max !== nothing || inv.esr_dc != 0.0 ||
                   inv.cap_thermal_weights != (1.0, 1.0, 1.0))
        throw(ArgumentError("inverter '$(inv.id)' DC-bank thermal parameters apply " *
                            "only to the three-phase topologies"))
    end
    isfinite(inv.i_sw) && inv.i_sw >= 0 || throw(ArgumentError(
        "inverter '$(inv.id)' i_sw must be finite and >= 0"))
    cap_ratings = (inv.i_cap_max, inv.i_cap_upper_max, inv.i_cap_lower_max)
    if inv.pwm_current_factor > 0 && all(x -> x === nothing, cap_ratings)
        throw(ArgumentError("inverter '$(inv.id)' pwm_current_factor requires a " *
                            "capacitor-current rating"))
    end
    if inv.i_sw > 0 && all(x -> x === nothing, cap_ratings)
        throw(ArgumentError("inverter '$(inv.id)' i_sw is an allowance reserved out " *
                            "of a capacitor rating; supply one or leave i_sw = 0"))
    end
    any(!=(0.0), inv.pwm_ac_converter_reserve) && inv.i_max === nothing &&
        throw(ArgumentError("inverter '$(inv.id)' pwm_ac_converter_reserve requires i_max"))
    any(!=(0.0), inv.pwm_ac_grid_reserve) && inv.i_grid_max === nothing &&
        throw(ArgumentError("inverter '$(inv.id)' pwm_ac_grid_reserve requires i_grid_max"))
    inv.pwm_ac_neutral_reserve > 0 && inv.In_max === nothing &&
        throw(ArgumentError("inverter '$(inv.id)' pwm_ac_neutral_reserve requires In_max"))
    thermal_sw = sqrt(inv.cap_thermal_weights[3]) * inv.i_sw
    if any(rating -> rating !== nothing && thermal_sw >= rating, cap_ratings)
        throw(ArgumentError("inverter '$(inv.id)' weighted i_sw must be smaller than " *
                            "every supplied capacitor-current rating"))
    end
    inv.grid_forming && length(inv.phase_terminals) != 3 && throw(ArgumentError(
        "grid-forming inverter '$(inv.id)' requires 3 phase_terminals"))
    _warn_if_filter_negligible(inv, nets)
    _validate_switching_current_limits(inv)
    return nothing
end

# Below this per-unit magnitude a filter branch carries no meaningful voltage
# drop / shunt current at the fundamental: it is electrically absent, whatever
# the declared parameters say. Set well under any realistic LCL design (series
# arms are normally 1-10% pu, the capacitor 2-10% pu) so the check flags
# degenerate data, not merely a small filter.
const _FILTER_NEGLIGIBLE_PU = 1e-3

# Phase-to-neutral voltage scale for the inverter's own per-unit base, from
# public data only. Each fallback is a declared rating, so the result is an
# order-of-magnitude base for a negligibility test rather than a precise base.
function _inverter_voltage_scale(inv::AdvancedInverter, nets)
    nph = length(inv.phase_terminals)
    for net in nets
        bus = get(get(net, "bus", Dict()), inv.bus, nothing)
        bus === nothing && continue
        lo = get(bus, "v_min", nothing); hi = get(bus, "v_max", nothing)
        vals = Float64[]
        lo === nothing || append!(vals, Float64.(lo))
        hi === nothing || append!(vals, Float64.(hi))
        filter!(v -> isfinite(v) && v > 0, vals)
        isempty(vals) || return sum(vals) / length(vals)
    end
    # Converter ceiling: fundamental phase-to-neutral RMS at full modulation.
    inv.v_dc === nothing || return inv.m_max * inv.v_dc / (2 * sqrt(2))
    # Last resort: the voltage implied by the declared current rating.
    inv.i_max === nothing || return inv.s_max / (nph * inv.i_max)
    return nothing
end

# Flag filter data that is electrically absent. The solve stays well posed --
# a vanishing filter is not itself a convergence hazard -- but the reported
# filter quantities stop meaning anything, so say so rather than returning
# confident numbers for a branch that is not there.
function _warn_if_filter_negligible(inv::AdvancedInverter, nets)
    vscale = _inverter_voltage_scale(inv, nets)
    (vscale === nothing || !isfinite(vscale) || vscale <= 0) && return nothing
    nph = length(inv.phase_terminals)
    zbase = vscale^2 / (inv.s_max / nph)
    isfinite(zbase) && zbase > 0 || return nothing

    # Scalar arms only: a matrix-valued filter has no single representative
    # impedance, and _filter_resonance_hz already declines to summarise it.
    matrix_mode = inv.r_filter_matrix !== nothing || inv.x_filter_matrix !== nothing ||
        inv.r_filter_grid_matrix !== nothing || inv.x_filter_grid_matrix !== nothing
    matrix_mode && return nothing

    # Only declared-but-inert data is flagged. Declaring no filter at all is a
    # deliberate modelling choice (the reduced model is then exact), not an
    # accident, so a zero branch is left alone.
    z_series = hypot(inv.r_filter + inv.r_filter_grid, inv.x_filter + inv.x_filter_grid)
    if z_series > 0 && z_series / zbase < _FILTER_NEGLIGIBLE_PU
        @warn "inverter '$(inv.id)': series output filter is electrically negligible " *
              "($(round(z_series / zbase, sigdigits=2)) pu < $(_FILTER_NEGLIGIBLE_PU) pu). " *
              "The internal EMF collapses onto the terminal voltage; v_int_mag, " *
              "p_filter_loss and the reported filter currents are not meaningful."
    end
    if _lcl_active(inv) && inv.c_filter_mid != 0.0
        gmid, bmid = _mid_filter_admittance(inv)
        y_shunt = hypot(gmid, bmid)
        if y_shunt > 0 && y_shunt * zbase < _FILTER_NEGLIGIBLE_PU
            @warn "inverter '$(inv.id)': LCL midpoint branch is electrically negligible " *
                  "($(round(y_shunt * zbase, sigdigits=2)) pu < $(_FILTER_NEGLIGIBLE_PU) pu). " *
                  "The two series arms act as one; i_filter_shunt_mag ~ 0 and " *
                  "filter_resonance_hz does not describe this circuit."
        end
    end
    return nothing
end

function validate_device(inv::AdvancedInverter, nets=(); periods::Integer=length(nets))
    periods == length(nets) || throw(ArgumentError(
        "period count $periods does not match $(length(nets)) network snapshots"))
    _validate_inverter(inv, nets)
end

"""
    InverterResult

Result of [`solve_advanced_inverter`](@ref). Powers SI (W / var / VA), voltages V,
currents A.

# Fields
- `termination_status::String`, `topology::Symbol`
- `power_limit_location`, `apparent_power_rating_VA`, `apparent_power_margin_VA`
  identify the enforced circle and its signed headroom. `solve_diagnostics`
  also reports location-specific margins (`nothing` for the inactive location).
- `p_poc`, `q_poc` — active/reactive power injected at the POC (grid side).
- `p_conv`, `q_conv` — converter-side power (at the internal node).
- `p_loss`, `p_cap_loss`, `p_dc` — semiconductor loss, capacitor ESR loss,
  and DC-link power (`p_dc = p_conv + p_loss + p_cap_loss`).
- `p_filter_loss` — total real loss in both series arms and midpoint damping (W).
- `v_int_mag::Vector{Float64}` — internal EMF magnitude per phase.
- `v_filter_mag` — LCL midpoint phase-to-neutral voltage magnitudes (V); equals
  the POC voltage in the reduced single-series-arm model.
- `i_mag`, `i_grid_mag`, `i_filter_shunt_mag` — converter-side, grid-side, and
  midpoint shunt-branch RMS current magnitudes per phase (A).
- `i_neutral` — neutral current magnitude `|I_n|` (0 for 3-wire / single-phase).
- `i_zero`, `i_positive`, `i_negative` — RMS symmetrical-component current
  magnitudes (A; zero for `:SINGLE_PHASE`). For a four-wire connection,
  `i_neutral = 3i_zero` up to numerical tolerance.
- `ripple` — 2ω power-ripple magnitude `|Σ V_int·I|` (VA).
- `dv2` — 2ω bus-ripple amplitude (V; three-phase topologies, else 0).
- `dv_mid` — split-link midpoint fundamental-ripple RMS magnitude (V;
  `:SPLIT_DC`, else 0), measured from the centre of the total bus.
- `dv_bus_fundamental` — split-link total-bus fundamental-ripple RMS magnitude
  (V). It is zero for equal half-banks or an ideal stiff source; with unequal
  banks and a finite or open line-frequency source the neutral current also
  ripples the total bus.
- `v_mid_mean`, `q_mid_balance` — signed mean midpoint shift (V) used by the
  switching hull and balancing charge transfer (C; split link only).
- `i_cap` — **total** capacitor RMS ripple current (A; three-phase topologies,
  else 0): the 2ω component, neutral share, and `i_sw`. For an asymmetric split
  link it is the larger half-bank RMS current.
- `i_cap_thermal` — maximum thermally equivalent current after applying
  `cap_thermal_weights`; this is the quantity constrained by current ratings.
- `i_cap_upper`, `i_cap_lower`, `i_cap_thermal_upper`,
  `i_cap_thermal_lower` — split half-bank physical and thermal-equivalent
  currents (A; zero for monolithic links).
- `i_cap_switching`, `i_dc_bridge_switching_rms`, and
  `i_dc_source_switching_rms` — carrier-model RMS currents (A) in the DC-link
  capacitor, ideal bridge input, and optional upstream source branch.
  `i_cap_switching_reserved` is the conservative capacitor value allocated
  by the NLP's calibrated current-norm term. `pwm_reserve_margin` is allocated
  modeled ripple minus the carrier prediction; the user's residual `i_sw`
  allowance is added separately in quadrature.
- `p_dc_source_switching_loss` — dissipation (W) in `pwm_dc_source_r`; this is
  an upstream-network diagnostic and is deliberately not included in `p_dc`.
- `dv_switching_rms`, `dv_switching_pp` — carrier-model total DC-bus switching
  voltage ripple (V RMS and maximum local peak-to-peak). These are distinct from
  the low-frequency `dv2` amplitude.
- `dv_switching_upper_rms`, `dv_switching_lower_rms`,
  `dv_switching_upper_pp`, and `dv_switching_lower_pp` resolve that total ripple
  across the two half-banks of a split link (zero for monolithic links).
- `pwm_dc_network_margin` — minimum normalized magnitude of the parallel
  source-capacitor admittance. Values near zero flag a poorly damped carrier-
  harmonic parallel resonance; it is one for the default open-source model.
- `pwm_modulation_margin` — minimum carrier-reference headroom (V); a negative
  value or `NaN` means the selected PWM strategy cannot realize the solved
  fundamental reference. `pwm_iterations` reports outer reserve solves.
- `i_ac_switching_rms`, `i_grid_switching_rms`, and
  `i_filter_shunt_switching_rms` — carrier-harmonic RMS currents (A) on the
  converter arm, grid arm, and LCL midpoint branch. The corresponding phase
  peak-to-peak values are `i_ac_switching_pp` and `i_grid_switching_pp`.
- `i_neutral_switching_rms`, `i_neutral_switching_pp` — converter-side neutral
  switching ripple. `i_ac_switching_reserved`, `i_grid_switching_reserved`,
  and `i_neutral_switching_reserved` are the values allocated by the smooth
  current constraints. `i_ac_total_rms`, `i_grid_total_rms`, and
  `i_neutral_total_rms` combine orthogonal fundamental and switching RMS values.
- `switching_margin` — minimum rail headroom (V) on a dense, independent
  post-solve time grid. Positive values pass that audit; negative values reveal
  a between-sample violation accepted by the optimisation grid. This is a useful
  numerical audit, not a formal continuous-time certificate (0 for
  `:SINGLE_PHASE`).
- `filter_resonance_hz` — undamped scalar LCL resonance estimate (Hz), or `NaN`
  when the filter is reduced, matrix-valued, or lacks two positive inductive arms.
- `bus::Dict{String,Any}` — the BMOPFTools `result["bus"]` (POC voltages, …).
"""
struct InverterResult <: AbstractSolveResult
    termination_status::String
    topology::Symbol
    power_limit_location::Symbol
    apparent_power_rating_VA::Float64
    apparent_power_margin_VA::Float64
    p_poc::Float64
    q_poc::Float64
    p_conv::Float64
    q_conv::Float64
    p_loss::Float64
    p_cap_loss::Float64
    p_dc::Float64
    p_filter_loss::Float64
    v_int_mag::Vector{Float64}
    v_filter_mag::Vector{Float64}
    i_mag::Vector{Float64}
    i_grid_mag::Vector{Float64}
    i_filter_shunt_mag::Vector{Float64}
    i_neutral::Float64
    i_zero::Float64
    i_positive::Float64
    i_negative::Float64
    ripple::Float64
    dv2::Float64
    dv_mid::Float64
    dv_bus_fundamental::Float64
    v_mid_mean::Float64
    q_mid_balance::Float64
    i_cap::Float64
    i_cap_thermal::Float64
    i_cap_upper::Float64
    i_cap_lower::Float64
    i_cap_thermal_upper::Float64
    i_cap_thermal_lower::Float64
    i_cap_switching::Float64
    i_dc_bridge_switching_rms::Float64
    i_dc_source_switching_rms::Float64
    i_cap_switching_reserved::Float64
    pwm_reserve_margin::Float64
    p_dc_source_switching_loss::Float64
    dv_switching_rms::Float64
    dv_switching_pp::Float64
    dv_switching_upper_rms::Float64
    dv_switching_lower_rms::Float64
    dv_switching_upper_pp::Float64
    dv_switching_lower_pp::Float64
    pwm_dc_network_margin::Float64
    pwm_modulation_margin::Float64
    pwm_iterations::Int
    i_ac_switching_rms::Vector{Float64}
    i_ac_switching_pp::Vector{Float64}
    i_grid_switching_rms::Vector{Float64}
    i_grid_switching_pp::Vector{Float64}
    i_filter_shunt_switching_rms::Vector{Float64}
    i_neutral_switching_rms::Float64
    i_neutral_switching_pp::Float64
    i_ac_switching_reserved::Vector{Float64}
    i_grid_switching_reserved::Vector{Float64}
    i_neutral_switching_reserved::Float64
    i_ac_total_rms::Vector{Float64}
    i_grid_total_rms::Vector{Float64}
    i_neutral_total_rms::Float64
    switching_margin::Float64
    filter_resonance_hz::Float64
    dc_energy_active_safeguards::Vector{String}
    bus::Dict{String,Any}
    solve::SolveStatus
    physical::InverterFeasibilityReport
end

solve_status(result::InverterResult) = result.solve
physical_feasibility(result::InverterResult) = result.physical

solve_diagnostics(result::InverterResult) =
    (topology=result.topology, power_limit_location=result.power_limit_location,
     apparent_power_rating_VA=result.apparent_power_rating_VA,
     apparent_power_margin_VA=result.apparent_power_margin_VA,
     converter_apparent_power_margin_VA=result.power_limit_location === :converter ?
         result.apparent_power_margin_VA : nothing,
     poc_apparent_power_margin_VA=result.power_limit_location === :poc ?
         result.apparent_power_margin_VA : nothing,
     p_loss=result.p_loss,
     p_cap_loss=result.p_cap_loss,
     p_filter_loss=result.p_filter_loss, ripple=result.ripple,
     neutral_current=result.i_neutral, zero_sequence=result.i_zero,
     negative_sequence=result.i_negative, dc_ripple=result.dv2,
     midpoint_ripple=result.dv_mid, midpoint_mean=result.v_mid_mean,
     cap_current=result.i_cap, cap_thermal_current=result.i_cap_thermal,
     cap_switching_current=result.i_cap_switching,
     dc_bridge_switching_current=result.i_dc_bridge_switching_rms,
     dc_source_switching_current=result.i_dc_source_switching_rms,
     cap_switching_reserved=result.i_cap_switching_reserved,
     pwm_reserve_margin=result.pwm_reserve_margin,
     dc_source_switching_loss=result.p_dc_source_switching_loss,
     dc_switching_ripple_rms=result.dv_switching_rms,
     dc_switching_ripple_pp=result.dv_switching_pp,
     dc_switching_upper_ripple_rms=result.dv_switching_upper_rms,
     dc_switching_lower_ripple_rms=result.dv_switching_lower_rms,
     dc_switching_upper_ripple_pp=result.dv_switching_upper_pp,
     dc_switching_lower_ripple_pp=result.dv_switching_lower_pp,
     dc_network_margin=result.pwm_dc_network_margin,
     pwm_modulation_margin=result.pwm_modulation_margin,
     pwm_iterations=result.pwm_iterations,
     ac_switching_current=result.i_ac_switching_rms,
     grid_switching_current=result.i_grid_switching_rms,
     neutral_switching_current=result.i_neutral_switching_rms,
     ac_total_current=result.i_ac_total_rms,
     grid_total_current=result.i_grid_total_rms,
     neutral_total_current=result.i_neutral_total_rms,
     switching_margin=result.switching_margin,
     physical_feasible=result.physical.passed,
     physical_failed_checks=[c.name for c in result.physical.checks if !c.passed],
     continuous_rail_margin_lower_V=result.physical.rail.lower_V,
     continuous_rail_margin_upper_V=result.physical.rail.upper_V,
     filter_resonance_hz=result.filter_resonance_hz,
     dc_energy_active_safeguards=result.dc_energy_active_safeguards)

# Handles the hook publishes for post-solve reporting. Power/current/voltage
# expressions are in MODEL units; `sb`/`vb`/`ib` convert them back to SI.
struct _InvHandles
    p_poc; q_poc; p_conv; q_conv; p_loss; p_cap_loss; p_dc; p_filter_loss
    vrint::Vector{Any}; viint::Vector{Any}
    vrpoc::Vector{Any}; vipoc::Vector{Any}
    cri::Vector{Any}; cii::Vector{Any}
    vrmid::Vector{Any}; vimid::Vector{Any}
    gri::Vector{Any}; gii::Vector{Any}
    shre::Vector{Any}; shim::Vector{Any}
    ripple_re; ripple_im
    in_re; in_im          # SI neutral-current components (or nothing)
    seq                    # model-unit ((I0re,I0im), (I1...), (I2...)) or nothing
    dre; dim              # SI 2ω ripple-phasor components (or nothing)
    nre; nim              # SI split-link midpoint RMS phasor (or nothing)
    nmean; qbal           # SI mean midpoint shift (V) and balancing charge (C)
    icap_sq; icap_thermal_sq
    icap_upper_sq; icap_lower_sq
    icap_thermal_upper_sq; icap_thermal_lower_sq
    pwm_thermal_headroom::Union{Nothing,Float64}
    dc_energy
    sb::Float64; vb::Float64; ib::Float64
end

_start_or(v, default) = (s = JuMP.start_value(v); s === nothing ? default : s)

function _set_inverter_solver_options!(model,options;controller_graph::Bool=false,
        controller_scaling::String="none")
    # Other nonlinear optimizers retain their own option vocabulary.
    if JuMP.solver_name(model)=="Ipopt"
        JuMP.set_attribute(model,"bound_relax_factor",0.)
        # Device/controller rows already use declared physical coordinate
        # scales. Extra gradient scaling can distort sharp service/root rows.
        # Explicit caller options below still take precedence.
        controller_graph && JuMP.set_attribute(model,"nlp_scaling_method",controller_scaling)
    end
    _set_solver_options!(model,options)
end

"""Audit a stamped plant candidate without promoting unsuccessful solver outcomes."""
function inverter_physical_feasibility(inv::AdvancedInverter,h::_InvHandles,status::SolveStatus;
        tolerances=InverterFeasibilityTolerances(),dc_min=nothing,dc_max=nothing)
    status.has_primal || return _unchecked_inverter_feasibility()
    phasors(re,im,scale) = complex.(JuMP.value.(re),JuMP.value.(im)).*scale
    scalar(e,scale=1.) = e===nothing ? 0. : JuMP.value(e)*scale
    inverter_physical_feasibility(inv;
        converter_voltage=phasors(h.vrint,h.viint,h.vb),
        converter_current=phasors(h.cri,h.cii,h.ib),
        grid_voltage=phasors(h.vrpoc,h.vipoc,h.vb),
        grid_current=phasors(h.gri,h.gii,h.ib),
        filter_voltage=phasors(h.vrmid,h.vimid,h.vb),
        midpoint_charge=scalar(h.qbal),tolerances=tolerances,dc_min=dc_min,dc_max=dc_max,
        pwm_thermal_headroom=h.pwm_thermal_headroom,
        reported=(p_conv=scalar(h.p_conv,h.sb),q_conv=scalar(h.q_conv,h.sb),
            p_poc=scalar(h.p_poc,h.sb),q_poc=scalar(h.q_poc,h.sb),p_dc=scalar(h.p_dc,h.sb),
            dc_ripple=complex(scalar(h.dre),scalar(h.dim)),
            midpoint_ripple=complex(scalar(h.nre),scalar(h.nim)),midpoint_mean=scalar(h.nmean)))
end

# Add a separating sample of the same averaged switching hull. The independent
# numerical oracle above selects the angle; no current/PQ objective is changed.
function _add_inverter_rail_cut!(ctx,inv,h,theta)
    m=_opf_model(ctx)
    if inv.topology===:SINGLE_PHASE
        _single_phase_droop_active(inv) && _add_single_phase_droop_cut!(m,inv,
            h.vrint,h.viint,h.ripple_re,h.ripple_im,h.vb,h.sb,theta)
        return
    end
    inv.topology in _THREE_PHASE_TOPOLOGIES || return
    ure=h.vrint.*h.vb; uim=h.viint.*h.vb
    pre=h.vrpoc.*h.vb; pim=h.vipoc.*h.vb
    nr=h.nre===nothing ? 0. : h.nre; ni=h.nim===nothing ? 0. : h.nim
    mean=h.nmean===nothing ? 0. : h.nmean
    c1,s1=cos(theta),sin(theta); c2,s2=cos(2theta),sin(2theta)
    if h.dc_energy!==nothing
        _stamp_dc_energy_rail!(m,inv,ure,uim,h.dc_energy,theta;poc=(pre,pim))
        return
    end
    rail=inv.m_max*(inv.v_dc+h.dre*c2-h.dim*s2)
    if inv.topology in (:THREE_LEG,:FOUR_LEG)
        for (a,b) in _PAIRS_IDX,sg in (-1.,1.)
            JuMP.@constraint(m,sg*sqrt(2)*((ure[a]-ure[b])*c1-(uim[a]-uim[b])*s1)<=rail)
        end
    end
    if _has_phase_rail_rows(inv)
        fraction=_phase_rail_fraction(inv)
        for k in 1:3,sg in (-1.,1.)
            JuMP.@constraint(m,sg*sqrt(2)*(_nlp_pole_re(inv,ure,pre,k)*c1-_nlp_pole_re(inv,uim,pim,k)*s1)<=fraction*rail)
        end
    elseif inv.topology===:SPLIT_DC
        kb=_split_fundamental_coefficients(inv).bus
        jr=sum(h.cri)*h.ib; ji=sum(h.cii)*h.ib
        br=real(kb)*jr-imag(kb)*ji; bi=imag(kb)*jr+real(kb)*ji
        half=(rail+inv.m_max*sqrt(2)*(br*c1-bi*s1))/2
        n2=_split_midpoint_2w_ratio(inv)*(h.dre*c2-h.dim*s2)
        for k in 1:3,sg in (-1.,1.)
            JuMP.@constraint(m,sg*(sqrt(2)*((ure[k]+nr)*c1-(uim[k]+ni)*s1)+n2+mean)<=half)
        end
    end
end

# Exchange algorithm for the semi-infinite voltage constraints. A finite NLP
# cannot certify all angles; solve, separate by the full-cycle oracle, then add
# violating angles. A failed solve or exhausted refinement budget is retained
# and never overrides the independent physical publication gate.
function _optimize_inverter_rails!(ctx,plants;enabled=true,max_refinements=12)
    m=_opf_model(ctx)
    for refinement in 0:max_refinements
        BMOPFTools.optimize_opf!(ctx)
        status=SolveStatus(_solve_outcome(m))
        (!enabled || !status.publishable || refinement==max_refinements) && return
        violations=Tuple{Any,Any,Float64}[]
        for (inv,h) in plants
            inv.topology in _THREE_PHASE_TOPOLOGIES || _single_phase_droop_active(inv) || continue
            report=inverter_physical_feasibility(inv,h,status)
            if report.rail.converged && report.rail.lower_V < -InverterFeasibilityTolerances().voltage_V
                push!(violations,(inv,h,report.rail.angle_rad))
            end
        end
        isempty(violations) && return
        starts=[(v,JuMP.value(v)) for v in JuMP.all_variables(m)]
        for (inv,h,angle) in violations
            _add_inverter_rail_cut!(ctx,inv,h,angle)
        end
        for (v,value) in starts
            isfinite(value) && JuMP.set_start_value(v,value)
        end
    end
end

# True when the objective carries no decision variable, i.e. every feasible
# point is optimal. `p_loss_fixed` deliberately does not count: it is an additive
# constant and pins nothing.
_objective_is_constant(m::JuMP.Model) = begin
    f = JuMP.objective_function(m)
    f isa Number ? true :
    f isa JuMP.AffExpr ? isempty(JuMP.linear_terms(f)) :
    f isa JuMP.QuadExpr ?
        (isempty(JuMP.linear_terms(f)) && isempty(JuMP.quad_terms(f))) : false
end

# Fraction of the arm rating used to seed the converter/grid currents. Small
# enough that the arm starts well inside its current box, large enough that the
# |I|² rows below have a non-vanishing gradient at the start point.
const _ARM_CURRENT_SEED_FRACTION = 0.01

# Seed magnitude for one converter arm current, in the model's current units
# (amps in SI mode, per-unit otherwise). Rated current at the seed voltage,
# capped by whichever conductor limit is declared.
function _arm_current_seed(inv, nph::Int, vmagseed::Real, sb::Real, ib::Real)
    (vmagseed > 0 && isfinite(vmagseed)) || return 0.0
    irated = (inv.s_max / sb) / (nph * vmagseed)
    inv.i_max === nothing || (irated = min(irated, inv.i_max / ib))
    inv.i_grid_max === nothing || (irated = min(irated, inv.i_grid_max / ib))
    isfinite(irated) || return 0.0
    return _ARM_CURRENT_SEED_FRACTION * irated
end

# Stamp the inverter's internal-node model into `ctx`. Returns `_InvHandles`.
function _stamp_inverter!(ctx, inv::AdvancedInverter;
        retain_lossless_magnitude_epigraph::Bool=true,
        normalize_capability_constraints::Bool=true,pwm_thermal_headroom=nothing)
    m = _opf_model(ctx)
    vr, vi = _opf_voltage_maps(ctx)
    bus = inv.bus; phases = inv.phase_terminals; neutral = inv.neutral
    nph = length(phases)

    # Per-unit base factors (1.0 in SI mode), looked up per bus like the engine.
    bs = _opf_bases(ctx)
    sb = bs === nothing ? 1.0 : bs.s_base
    vb = bs === nothing ? 1.0 : get(bs.v_base, bus, 1.0)
    ib = bs === nothing ? 1.0 : get(bs.i_base, bus, 1.0)
    zb = bs === nothing ? 1.0 : get(bs.z_base, bus, 1.0)
    characteristic_current = _inverter_current_characteristic_at_start(ctx,inv)
    current_envelope = _inverter_current_envelope(inv)
    current_scale = normalize_capability_constraints ? characteristic_current/ib : 1.0

    Rf, Xf = _series_filter_matrices(inv, nph, zb; side=:converter)
    Rg, Xg = _series_filter_matrices(inv, nph, zb; side=:grid)
    has_lcl = _lcl_active(inv)
    gmid_si, bmid_si = _mid_filter_admittance(inv)
    gmid, bmid = gmid_si * zb, bmid_si * zb # S → per-unit admittance

    is_3ph_topo = inv.topology in _THREE_PHASE_TOPOLOGIES

    vrint = Vector{Any}(undef, nph); viint = Vector{Any}(undef, nph)
    cri   = Vector{Any}(undef, nph); cii   = Vector{Any}(undef, nph)
    vrmid = Vector{Any}(undef, nph); vimid = Vector{Any}(undef, nph)
    gri   = Vector{Any}(undef, nph); gii   = Vector{Any}(undef, nph)
    shre  = Vector{Any}(undef, nph); shim  = Vector{Any}(undef, nph)
    dvr   = Vector{Any}(undef, nph); dvi   = Vector{Any}(undef, nph)

    # Allocate all phase currents before writing KVL. A non-zero neutral
    # impedance creates the common term Z_n ΣI_x in every phase-to-neutral
    # equation, so each phase equation depends on all currents.
    for (k, ph) in enumerate(phases)
        if neutral === nothing
            dvr[k] = vr[(bus, ph)]; dvi[k] = vi[(bus, ph)]
            vseedr = _start_or(vr[(bus, ph)], 0.0)
            vseedi = _start_or(vi[(bus, ph)], 0.0)
        else
            dvr[k] = JuMP.@expression(m, vr[(bus, ph)] - vr[(bus, neutral)])
            dvi[k] = JuMP.@expression(m, vi[(bus, ph)] - vi[(bus, neutral)])
            vseedr = _start_or(vr[(bus, ph)], 0.0) -
                     _start_or(vr[(bus, neutral)], 0.0)
            vseedi = _start_or(vi[(bus, ph)], 0.0) -
                     _start_or(vi[(bus, neutral)], 0.0)
        end
        vrint[k] = JuMP.@variable(m, base_name = "vrint_$(inv.id)_$(ph)")
        viint[k] = JuMP.@variable(m, base_name = "viint_$(inv.id)_$(ph)")
        cri[k]   = JuMP.@variable(m, base_name = "cri_$(inv.id)_$(ph)")
        cii[k]   = JuMP.@variable(m, base_name = "cii_$(inv.id)_$(ph)")
        JuMP.set_start_value(vrint[k], vseedr)
        JuMP.set_start_value(viint[k], vseedi)
        if has_lcl
            vrmid[k] = JuMP.@variable(m, base_name = "vrmid_$(inv.id)_$(ph)")
            vimid[k] = JuMP.@variable(m, base_name = "vimid_$(inv.id)_$(ph)")
            gri[k] = JuMP.@variable(m, base_name = "gri_$(inv.id)_$(ph)")
            gii[k] = JuMP.@variable(m, base_name = "gii_$(inv.id)_$(ph)")
            JuMP.set_start_value(vrmid[k], vseedr)
            JuMP.set_start_value(vimid[k], vseedi)
        else
            vrmid[k] = dvr[k]; vimid[k] = dvi[k]
            gri[k] = cri[k]; gii[k] = cii[k]
        end

        # |I| = 0 is a rank-deficient point of the |I|² rows stamped below:
        # their gradient in (cri, cii) vanishes identically at the origin, and
        # Ipopt's default start for an unseeded variable sits exactly on it.
        # A voltage warm start that is itself consistent with zero current --
        # an exact source-phasor start, which BMOPFTools produces since #367 --
        # then leaves nothing to kick the arm off that point, and the solve
        # crawls for thousands of iterations before recovering (issue #37).
        # Seeding a light unity-PF export breaks the degeneracy without
        # pinning the arm near a bound.
        vmagseed = hypot(vseedr, vseedi)
        iseed = _arm_current_seed(inv, nph, vmagseed, sb, ib)
        if iseed > 0
            gseedr = iseed * vseedr / vmagseed
            gseedi = iseed * vseedi / vmagseed
            if has_lcl
                JuMP.set_start_value(gri[k], gseedr)
                JuMP.set_start_value(gii[k], gseedi)
                # The midpoint KCL below is cri == gri + shunt. Seeding both
                # arms equally would violate it by the whole capacitor current,
                # so the converter arm carries the shunt draw evaluated at the
                # midpoint voltage seed, leaving the start point consistent.
                JuMP.set_start_value(cri[k], gseedr + gmid*vseedr - bmid*vseedi)
                JuMP.set_start_value(cii[k], gseedi + bmid*vseedr + gmid*vseedi)
            else   # gri/gii alias cri/cii: one arm, one seed
                JuMP.set_start_value(cri[k], gseedr)
                JuMP.set_start_value(cii[k], gseedi)
            end
        end
    end
    # Initialize the full linear filter circuit consistently, including the
    # three-leg zero-sum condition. An all-real internal-voltage start or a
    # phasewise current seed on unbalanced voltages can send capability-root
    # graphs through very distant infeasible trial points.
    phase_matrix(R,X) = begin
        Z=complex.(R,X)
        neutral===nothing ? Z :
            [Z[k,j]-Z[end,j]-Z[k,end]+Z[end,end] for k in 1:nph,j in 1:nph]
    end
    Zc=phase_matrix(Rf,Xf); Zg=phase_matrix(Rg,Xg)
    value_start(e)=JuMP.value(v->something(JuMP.start_value(v),0.),e)
    vp=complex.(value_start.(dvr),value_start.(dvi))
    igseed=complex.(_start_or.(gri,0.),_start_or.(gii,0.))
    Y=_mid_filter_matrix(inv,nph;zb)
    M=Matrix{ComplexF64}(I,nph,nph)+Y*Zg
    if inv.topology===:THREE_LEG
        response=sum(M*ones(nph))
        if abs(response)>eps(Float64)
            igseed .-= sum(M*igseed+Y*vp)/response
        end
    end
    vmseed=vp+Zg*igseed
    icseed=igseed+Y*vmseed
    useed=vmseed+Zc*icseed
    for k in 1:nph
        JuMP.set_start_value(cri[k],real(icseed[k]))
        JuMP.set_start_value(cii[k],imag(icseed[k]))
        JuMP.set_start_value(vrint[k],real(useed[k]))
        JuMP.set_start_value(viint[k],imag(useed[k]))
        if has_lcl
            JuMP.set_start_value(gri[k],real(igseed[k]))
            JuMP.set_start_value(gii[k],imag(igseed[k]))
            JuMP.set_start_value(vrmid[k],real(vmseed[k]))
            JuMP.set_start_value(vimid[k],imag(vmseed[k]))
        end
    end
    floating_star = has_lcl && inv.c_filter_star === :floating
    star_re = floating_star ? JuMP.@expression(m, sum(vrmid)/nph) : 0.0
    star_im = floating_star ? JuMP.@expression(m, sum(vimid)/nph) : 0.0
    for k in 1:nph
        if has_lcl
            shre[k] = JuMP.@expression(m, gmid*(vrmid[k]-star_re) - bmid*(vimid[k]-star_im))
            shim[k] = JuMP.@expression(m, bmid*(vrmid[k]-star_re) + gmid*(vimid[k]-star_im))
        else
            shre[k] = 0.0; shim[k] = 0.0
        end
    end
    sumcr = JuMP.@expression(m, sum(cri[k] for k in 1:nph))
    sumci = JuMP.@expression(m, sum(cii[k] for k in 1:nph))
    filter_dr, filter_di = _filter_voltage_drops(
        Rf, Xf, cri, cii, nph, neutral !== nothing)
    grid_dr, grid_di = _filter_voltage_drops(
        Rg, Xg, gri, gii, nph, neutral !== nothing)

    Pconv = zero(JuMP.QuadExpr); Qconv = zero(JuMP.QuadExpr)
    Ppoc  = zero(JuMP.QuadExpr); Qpoc  = zero(JuMP.QuadExpr)
    isq_sum = zero(JuMP.QuadExpr)     # Σ |I|²  (for c_loss)
    # Σ |I| (for a_loss) is nonlinear, so it is accumulated as `nothing` until
    # the first term exists and is omitted from the loss expression entirely
    # when a_loss == 0.
    imag_terms = nothing

    for (k, ph) in enumerate(phases)
        # Reduced mode: Vint--Zf--POC. Explicit LCL mode inserts the midpoint,
        # grid-side primitive Zg, and the damped capacitor branch. KCL separates
        # converter current from grid current at the midpoint.
        if has_lcl
            JuMP.@constraint(m, vrint[k] - vrmid[k] == filter_dr[k])
            JuMP.@constraint(m, viint[k] - vimid[k] == filter_di[k])
            JuMP.@constraint(m, vrmid[k] - dvr[k] == grid_dr[k])
            JuMP.@constraint(m, vimid[k] - dvi[k] == grid_di[k])
            JuMP.@constraint(m, (cri[k] - gri[k] - shre[k])/current_scale == 0)
            JuMP.@constraint(m, (cii[k] - gii[k] - shim[k])/current_scale == 0)
        else
            JuMP.@constraint(m, vrint[k] - dvr[k] == filter_dr[k])
            JuMP.@constraint(m, viint[k] - dvi[k] == filter_di[k])
        end

        # Converter-side power uses converter current; POC power uses grid-arm
        # current. They differ when the midpoint branch carries current.
        Pconv += JuMP.@expression(m, vrint[k]*cri[k] + viint[k]*cii[k])
        Qconv += JuMP.@expression(m, viint[k]*cri[k] - vrint[k]*cii[k])
        Ppoc  += JuMP.@expression(m, dvr[k]*gri[k] + dvi[k]*gii[k])
        Qpoc  += JuMP.@expression(m, dvi[k]*gri[k] - dvr[k]*gii[k])

        # Only the grid-side arm reaches the POC bus KCL.
        BMOPFTools.add_terminal_injection!(ctx, bus, ph, gri[k], gii[k])
        if neutral !== nothing
            BMOPFTools.add_terminal_injection!(ctx, bus, neutral, -gri[k], -gii[k])
        end

        # |I|² feeds the quadratic loss term and the current cap. |I| itself is
        # needed only by the LINEAR loss term, so it is stamped as the shifted
        # smooth norm above and only when `a_loss` can act on it. An epigraph
        # would be inflatable by an unrelated charging/price objective; a
        # function cannot be.
        isq = JuMP.@expression(m, cri[k]^2 + cii[k]^2)
        isq_sum += isq
        if inv.i_max !== nothing
            squared_rating = (inv.i_max/ib)^2
            scale = normalize_capability_constraints ? squared_rating : 1.0
            JuMP.@constraint(m, (isq + (current_envelope.converter_rms[k]/ib)^2)/scale <=
                                squared_rating/scale)
        end
        if inv.i_grid_max !== nothing
            squared_rating = (inv.i_grid_max/ib)^2
            scale = normalize_capability_constraints ? squared_rating : 1.0
            JuMP.@constraint(m, (gri[k]^2 + gii[k]^2 +
                                (current_envelope.grid_rms[k]/ib)^2)/scale <=
                                squared_rating/scale)
        end
        if inv.i_peak_max!==nothing
            headroom=inv.i_peak_max-current_envelope.phase_peak[k]
            JuMP.@constraint(m,2isq/(headroom/ib)^2<=1.)
        end
        if inv.i_grid_peak_max!==nothing
            headroom=inv.i_grid_peak_max-current_envelope.grid_peak[k]
            JuMP.@constraint(m,2*(gri[k]^2+gii[k]^2)/(headroom/ib)^2<=1.)
        end
        if inv.a_loss != 0.0
            imag_terms = _push_magnitude(
                ctx, imag_terms, cri[k], cii[k], inv.i_max, ib;
                name="loss_$(inv.id)_$(ph)",epsilon_SI=_loss_magnitude_epsilon(inv,inv.i_max),
                scale_SI=characteristic_current)
        elseif retain_lossless_magnitude_epigraph
            # Kept even though a_loss == 0 multiplies the magnitude away:
            # removing this epigraph was measured to push otherwise healthy
            # solves (single-phase, no i_max) into ITERATION_LIMIT. This is an
            # empirical solver-path workaround, not a loss term or a
            # mathematically justified regularization. When a conductor rating
            # is present, it also bounds the auxiliary magnitude above.
            im = JuMP.@variable(m, base_name = "imag_$(inv.id)_$(ph)",
                                lower_bound = 0.0)
            if inv.i_max !== nothing
                JuMP.set_upper_bound(im, inv.i_max / ib)
                JuMP.set_start_value(im, inv.i_max / ib)
            end
            JuMP.@constraint(m, im^2 >= isq)
        end

        # Internal EMF magnitude bounds (skipped under grid-forming, which pins the
        # magnitude via v_gfm below). The v_int box applies to every topology; the
        # scalar modulation cap only to SINGLE_PHASE (three-phase topologies use the
        # sampled switching-polytope instead).
        if !inv.grid_forming
            vmag2 = JuMP.@expression(m, vrint[k]^2 + viint[k]^2)
            if inv.v_int_max !== nothing
                rating = (inv.v_int_max/vb)^2
                scale = normalize_capability_constraints ? rating : 1.0
                JuMP.@constraint(m, vmag2/scale <= rating/scale)
            end
            if inv.v_int_min !== nothing
                rating = (inv.v_int_min/vb)^2
                scale = normalize_capability_constraints && rating > 0 ? rating : 1.0
                JuMP.@constraint(m, vmag2/scale >= rating/scale)
            end
            if _single_phase_voltage_cap(inv) !== nothing
                cap = _single_phase_voltage_cap(inv)
                scale = normalize_capability_constraints ? (cap/vb)^2 : 1.0
                JuMP.@constraint(m, vmag2/scale <= (cap / vb)^2/scale)
            end
        end
    end

    # The neutral semiconductor leg of a four-leg bridge carries -ΣI_phase.
    # Include that fourth conducting path in the same fitted per-leg loss curve.
    # A split-link converter has no fourth leg; its neutral heating is accounted
    # for in the capacitor thermal allocation instead.
    if inv.topology == :FOUR_LEG
        isq_n = JuMP.@expression(m, sumcr^2 + sumci^2)
        isq_sum += isq_n
        if inv.a_loss != 0.0
            imag_terms = _push_magnitude(
                ctx, imag_terms, sumcr, sumci,
                inv.In_max === nothing ? inv.i_max : inv.In_max, ib;
                name="loss_$(inv.id)_neutral",
                epsilon_SI=_loss_magnitude_epsilon(inv,inv.In_max===nothing ? inv.i_max : inv.In_max;neutral=true),
                scale_SI=something(inv.In_max,inv.i_max,3characteristic_current))
        elseif retain_lossless_magnitude_epigraph
            # Same retained epigraph as the per-phase branch; the fourth leg is
            # boxed by its own rating.
            imn = JuMP.@variable(m, base_name = "imag_$(inv.id)_neutral",
                                 lower_bound = 0.0)
            if inv.In_max !== nothing
                JuMP.set_upper_bound(imn, inv.In_max / ib)
                JuMP.set_start_value(imn, inv.In_max / ib)
            end
            JuMP.@constraint(m, imn^2 >= isq_n)
        end
    end

    # Non-conjugated Σ V_int·I (converter side) — the 2ω oscillating-power
    # phasor. Its magnitude is a sinusoidal amplitude; capacitor thermal loading
    # below converts that amplitude to RMS with the explicit 1/sqrt(2) factor.
    rip_re, rip_im = _ripple_components(vrint, viint, cri, cii)
    if _single_phase_droop_active(inv)
        # Samples over half a cycle; both signs cover the other half. The
        # adaptive rail refinement adds separating angles between samples.
        for j in 0:inv.n_samples-1
            _add_single_phase_droop_cut!(m, inv, vrint, viint, rip_re, rip_im,
                                         vb, sb, pi * j / inv.n_samples)
        end
    end

    # Optional grid-side shunt susceptance at the POC (phase-to-neutral). Its
    # reactive injection is part of the total grid-side POC exchange.
    if inv.b_filter_shunt != 0.0
        b = inv.b_filter_shunt * zb          # S → per-unit susceptance
        for ph in phases
            if neutral === nothing
                vrp = vr[(bus, ph)]; vip = vi[(bus, ph)]
            else
                vrp = JuMP.@expression(m, vr[(bus, ph)] - vr[(bus, neutral)])
                vip = JuMP.@expression(m, vi[(bus, ph)] - vi[(bus, neutral)])
            end
            BMOPFTools.add_terminal_injection!(ctx, bus, ph, b * vip, -b * vrp)
            Qpoc += JuMP.@expression(m, b * (vrp^2 + vip^2))
            if neutral !== nothing
                BMOPFTools.add_terminal_injection!(ctx, bus, neutral, -b * vip, b * vrp)
            end
        end
    end

    # Grid-forming balanced 120° internal EMF (three-phase only), magnitude v_gfm.
    # A three-leg bridge has no return path (I0 = 0), so zero-sequence KVL fixes
    # its EMF's zero-sequence component to the POC value: the converter only
    # regulates the differential (positive/negative-sequence) voltage. Imposing
    # a ground-referred balanced set there would also force V0_poc = 0 and make
    # any zero-sequence network voltage infeasible.
    three_wire_gfm = inv.grid_forming && nph == 3 && inv.topology == :THREE_LEG
    if three_wire_gfm
        _, u1_int, u2_int = _sequence_components(vrint, viint)
        JuMP.@constraint(m, u2_int[1] == 0)
        JuMP.@constraint(m, u2_int[2] == 0)
    elseif inv.grid_forming && nph == 3
        h = _SQRT3 / 2                       # a = −½ + j√3/2 ; V_b=a²V_a, V_c=aV_a
        JuMP.@constraint(m, vrint[2] == -0.5*vrint[1] + h*viint[1])
        JuMP.@constraint(m, viint[2] == -h*vrint[1]  - 0.5*viint[1])
        JuMP.@constraint(m, vrint[3] == -0.5*vrint[1] - h*viint[1])
        JuMP.@constraint(m, viint[3] ==  h*vrint[1]  - 0.5*viint[1])
    end
    if inv.grid_forming
        vgfm = JuMP.@variable(m, base_name = "vgfm_$(inv.id)", lower_bound = 0.0)
        inv.v_int_min !== nothing && JuMP.@constraint(m, vgfm >= inv.v_int_min / vb)
        vmax_gfm = inv.v_int_max === nothing ? nothing : inv.v_int_max / vb
        if _single_phase_voltage_cap(inv) !== nothing
            cap = _single_phase_voltage_cap(inv) / vb
            vmax_gfm = vmax_gfm === nothing ? cap : min(vmax_gfm, cap)
        end
        vmax_gfm !== nothing && JuMP.@constraint(m, vgfm <= vmax_gfm)
        if three_wire_gfm
            JuMP.@constraint(m, u1_int[1]^2 + u1_int[2]^2 == vgfm^2)
        else
            JuMP.@constraint(m, vrint[1]^2 + viint[1]^2 == vgfm^2)
        end
        JuMP.set_start_value(vgfm, _start_or(vrint[1], 1.0))
    end

    # ── Three-phase switching-polytope feasibility (time-sampled) ─────────────
    in_re = nothing; in_im = nothing; seq = nothing
    dre = nothing; dim = nothing; nre = nothing; nim = nothing
    nmean = nothing; qbal = nothing
    icap_sq = nothing; icap_thermal_sq = nothing
    icap_upper_sq = nothing; icap_lower_sq = nothing
    icap_thermal_upper_sq = nothing; icap_thermal_lower_sq = nothing
    P_cap_loss = 0.0
    dc_energy=nothing
    if is_3ph_topo
        w = 2pi * inv.f
        v_dc = inv.v_dc; c_dc = inv.c_dc
        # Converter output (pole) voltages and 2ω oscillating power, in SI.
        UreSI = [JuMP.@expression(m, vrint[k]*vb) for k in 1:3]
        UimSI = [JuMP.@expression(m, viint[k]*vb) for k in 1:3]
        S2re_SI = JuMP.@expression(m, rip_re * sb)
        S2im_SI = JuMP.@expression(m, rip_im * sb)
        if inv.topology == :SPLIT_DC
            # Midpoint term N·J = κ_n J² of the 2ω bus excitation; see
            # `_split_midpoint_excitation`.
            knr, kni = reim(_split_fundamental_coefficients(inv).midpoint)
            jr2 = JuMP.@expression(m, sumcr*ib)
            ji2 = JuMP.@expression(m, sumci*ib)
            S2re_SI = JuMP.@expression(m, S2re_SI +
                knr*(jr2^2 - ji2^2) - kni*2*jr2*ji2)
            S2im_SI = JuMP.@expression(m, S2im_SI +
                knr*2*jr2*ji2 + kni*(jr2^2 - ji2^2))
        end

        # 2ω bus-ripple phasor D = -(S2/Vdc)·k. With an open line-frequency
        # source k = 1/(j2ωC_eq), i.e. D = j·S2/(2ω·C_eq·Vdc); a source branch
        # shares the 2ω current. Unequal split half-banks use their exact series
        # equivalent C_u C_l/(C_u+C_l).
        if inv.topology == :SPLIT_DC
            cu, cl = _split_capacitances(inv)
            csum = cu + cl
            ceq = cu * cl / csum
            denom = 2w * ceq * v_dc
        else
            cu = cl = csum = NaN
            denom = 2w * c_dc * v_dc
        end
        dre = JuMP.@variable(m, base_name = "dre_$(inv.id)")
        dim = JuMP.@variable(m, base_name = "dim_$(inv.id)")
        kr, ki = reim(_dc_ripple_factor(inv))
        er,ei=dre,dim
        if inv.dc_energy_model===:nonlinear
            er=JuMP.@variable(m,base_name="energy_re_$(inv.id)",start=0.)
            ei=JuMP.@variable(m,base_name="energy_im_$(inv.id)",start=0.)
            reserve=inv.pwm_dc_voltage_envelope ? _dc_switching_voltage_bound(inv,
                [cri[k]*ib for k in 1:3],[cii[k]*ib for k in 1:3];norm_epsilon=_PWM_DC_VOLTAGE_NORM_EPS).total : 0.
            dc_energy=_stamp_dc_energy!(m,inv,er,ei;switching_reserve=reserve)
            JuMP.@constraint(m,dre==dc_energy.real2)
            JuMP.@constraint(m,dim==dc_energy.imag2)
        end
        JuMP.@constraint(m, er == -(kr*S2re_SI - ki*S2im_SI) / v_dc)
        JuMP.@constraint(m, ei == -(ki*S2re_SI + kr*S2im_SI) / v_dc)
        if inv.dv2_max !== nothing
            scale = normalize_capability_constraints ? inv.dv2_max^2 : 1.0
            JuMP.@constraint(m, (dre^2 + dim^2)/scale <= inv.dv2_max^2/scale)
        end

        # Split-link midpoint fundamental ripple plus mean displacement. The
        # bridge return current J = ΣI divides between the half-banks and the
        # DC source according to the line-frequency source model (see
        # `_split_fundamental_coefficients`); unequal banks then also ripple
        # the total bus at ω. Optional balancing charge shifts the mean away
        # from the equal-charge value.
        bre = 0.0; bim = 0.0; n2ratio = 0.0
        if inv.topology == :SPLIT_DC
            split = _split_fundamental_coefficients(inv)
            jr = JuMP.@expression(m, sumcr*ib)
            ji = JuMP.@expression(m, sumci*ib)
            kn, kb = split.midpoint, split.bus
            nre = JuMP.@expression(m, real(kn)*jr - imag(kn)*ji)
            nim = JuMP.@expression(m, real(kn)*ji + imag(kn)*jr)
            if !iszero(kb)
                bre = JuMP.@expression(m, real(kb)*jr - imag(kb)*ji)
                bim = JuMP.@expression(m, real(kb)*ji + imag(kb)*jr)
            end
            n2ratio = _split_midpoint_2w_ratio(inv)
            if inv.dv_mid_max !== nothing
                scale = normalize_capability_constraints ? inv.dv_mid_max^2 : 1.0
                JuMP.@constraint(m, (nre^2 + nim^2)/scale <= inv.dv_mid_max^2/scale)
            end
            natural_mean = _split_natural_mean(inv)
            if inv.q_mid_balance_max === nothing
                nmean = natural_mean
            else
                qmax = inv.q_mid_balance_max
                qbal = JuMP.@variable(m, base_name = "qbal_$(inv.id)",
                    lower_bound = -qmax, upper_bound = qmax)
                nmean = JuMP.@variable(m, base_name = "nmean_$(inv.id)")
                JuMP.set_start_value(qbal, 0.0)
                JuMP.set_start_value(nmean, natural_mean)
                JuMP.@constraint(m, nmean == natural_mean + 2qbal/csum)
                if inv.v_mid_mean_max !== nothing
                    scale = normalize_capability_constraints ? inv.v_mid_mean_max^2 : 1.0
                    JuMP.@constraint(m, nmean^2/scale <= inv.v_mid_mean_max^2/scale)
                end
            end
        end

        # Sampled instantaneous rail constraints (linear per sample in dre/dim).
        for th in _sample_grid(inv.n_samples)
            if dc_energy!==nothing
                _stamp_dc_energy_rail!(m,inv,UreSI,UimSI,dc_energy,th;
                    poc=(dvr.*vb,dvi.*vb))
                continue
            end
            c1, s1 = cos(th), sin(th)
            c2, s2 = cos(2th), sin(2th)
            rail = JuMP.@expression(m, inv.m_max * (v_dc + dre*c2 - dim*s2))
            if inv.topology == :THREE_LEG || inv.topology == :FOUR_LEG
                for (a, b) in _PAIRS_IDX, sg in (1.0, -1.0)
                    JuMP.@constraint(m,
                        sg*sqrt(2)*((UreSI[a]-UreSI[b])*c1 - (UimSI[a]-UimSI[b])*s1) <= rail)
                end
            end
            if _has_phase_rail_rows(inv)
                fraction = _phase_rail_fraction(inv)
                for k in 1:3, sg in (1.0, -1.0)
                    JuMP.@constraint(m, sg*sqrt(2)*(_nlp_pole_re(inv, UreSI, dvr.*vb, k)*c1 -
                                                    _nlp_pole_re(inv, UimSI, dvi.*vb, k)*s1) <= fraction*rail)
                end
            end
            if inv.topology == :SPLIT_DC
                railh = JuMP.@expression(m, (inv.m_max/2) * (v_dc + dre*c2 - dim*s2 +
                    sqrt(2)*(bre*c1 - bim*s1)))
                n2 = JuMP.@expression(m, n2ratio*(dre*c2 - dim*s2))
                for k in 1:3, sg in (1.0, -1.0)
                    JuMP.@constraint(m,
                        sg*(sqrt(2)*((UreSI[k]+nre)*c1 - (UimSI[k]+nim)*s1) +
                            n2 + nmean) <= railh)
                end
            end
        end

        # Neutral current: 3-wire carries none; 4-wire limited by In_max.
        if inv.topology == :THREE_LEG
            JuMP.@constraint(m, sum(cri[k] for k in 1:3)/current_scale == 0)
            JuMP.@constraint(m, sum(cii[k] for k in 1:3)/current_scale == 0)
        elseif inv.In_max !== nothing
            # Standalone neutral rating. Optional for :SPLIT_DC, where i_cap_max
            # can bound |I_n| instead (via the capacitor thermal budget below).
            rating = (inv.In_max/ib)^2
            scale = normalize_capability_constraints ? rating : 1.0
            JuMP.@constraint(m, (sumcr^2 + sumci^2 +
                                (current_envelope.neutral_rms/ib)^2)/scale <=
                                rating/scale)
        end
        if inv.In_peak_max!==nothing
            headroom=inv.In_peak_max-current_envelope.neutral_peak
            JuMP.@constraint(m,2*(sumcr^2+sumci^2)/(headroom/ib)^2<=1.)
        end
        # Neutral current (SI), for reporting: I_n = −Σ I_phase.
        in_re = JuMP.@expression(m, -sum(cri[k] for k in 1:3) * ib)
        in_im = JuMP.@expression(m, -sum(cii[k] for k in 1:3) * ib)

        # Fortescue components expose the two physically different unbalance
        # channels: I0 sets neutral current, while I2 interacts with positive-
        # sequence voltage to produce the dominant 2ω DC-link power pulsation.
        seq = _sequence_components(cri, cii)
        for (name, comp, limit) in (("zero", seq[1], inv.i_zero_max),
                                    ("positive", seq[2], inv.i_positive_max),
                                    ("negative", seq[3], inv.i_negative_max))
            if limit !== nothing
                sre = JuMP.@variable(m, base_name = "i$(name)_re_$(inv.id)")
                sim = JuMP.@variable(m, base_name = "i$(name)_im_$(inv.id)")
                # Keep both the auxiliaries and their defining rows relative to
                # the engineering rating. Raw per-unit squared residuals can be
                # tiny despite a multi-amp violation at a large power base.
                JuMP.@constraint(m, sre == comp[1]/(limit/ib))
                JuMP.@constraint(m, sim == comp[2]/(limit/ib))
                JuMP.@constraint(m, sre^2 + sim^2 <= 1)
            end
        end

        # ── Capacitor RMS ripple current: SIMULTANEOUS thermal allocation ───────
        # The bank always carries the 2ω bus current, and in the split link the
        # fundamental neutral current as well. They sit at different frequencies,
        # so they combine in RMS and must be allocated together — charging the
        # whole bank rating to neutral current double-counts the capacitors.
        #
        #   I_2ω,rms = |j2ωC_eq·D|/√2 = k·|D|,   k = denom/(√2·Vdc)
        #
        # which equals |S̃|/(√2·Vdc) for an open source and is smaller when a
        # line-frequency source branch shares the 2ω current.
        #
        # Writing it through the ripple phasor D keeps this QUADRATIC in variables
        # that already exist, rather than quartic in the bilinear S̃.
        k2w = denom / (sqrt(2) * v_dc)
        i2w_sq = JuMP.@expression(m, k2w^2 * (dre^2 + dim^2))
        if dc_energy!==nothing
            i2w_sq=JuMP.@expression(m,(S2re_SI^2+S2im_SI^2)/
                (v_dc^2*(dc_energy.center+dc_energy.radius)))
        end
        wn, w2, wsw = inv.cap_thermal_weights
        pwm_model_sq = JuMP.@expression(m,
            inv.pwm_current_factor^2 * ib^2 * isq_sum)
        if pwm_thermal_headroom!==nothing
            _validate_allocation_pwm(inv,pwm_thermal_headroom)
            # A physical positive-bus domain is part of the embedded model.
            JuMP.@constraint(m,(dre^2+dim^2)/(inv.v_dc^2)<=_DC_ENERGY_SAFEGUARDS.pwm_ripple_max^2)
            extra=_allocation_pwm_variance(inv,UreSI,UimSI,
                [cri[k]*ib for k in 1:3],[cii[k]*ib for k in 1:3],
                dre,dim,Pconv*sb,S2re_SI,S2im_SI;headroom=pwm_thermal_headroom,
                voltage_bounds=dc_energy===nothing ? nothing : (v_dc*dc_energy.pwm_min,v_dc*dc_energy.pwm_max))
            pwm_model_sq=JuMP.@expression(m,pwm_model_sq+extra)
        end
        switching_sq = JuMP.@expression(m, inv.i_sw^2 + pwm_model_sq)
        if inv.topology == :SPLIT_DC
            neutral_sq = JuMP.@expression(m, in_re^2 + in_im^2)
            share = _split_fundamental_coefficients(inv)
            au2, al2 = share.upper_weight, share.lower_weight
            icap_upper_sq = JuMP.@expression(m,
                i2w_sq + au2*neutral_sq + switching_sq)
            icap_lower_sq = JuMP.@expression(m,
                i2w_sq + al2*neutral_sq + switching_sq)
            icap_thermal_upper_sq = JuMP.@expression(m,
                w2*i2w_sq + wn*au2*neutral_sq + wsw*switching_sq)
            icap_thermal_lower_sq = JuMP.@expression(m,
                w2*i2w_sq + wn*al2*neutral_sq + wsw*switching_sq)
            if inv.i_cap_max !== nothing
                scale = normalize_capability_constraints ? inv.i_cap_max^2 : 1.0
                JuMP.@constraint(m, icap_thermal_upper_sq/scale <= inv.i_cap_max^2/scale)
                if au2 != al2
                    JuMP.@constraint(m, icap_thermal_lower_sq/scale <= inv.i_cap_max^2/scale)
                end
            end
            if inv.i_cap_upper_max !== nothing
                scale = normalize_capability_constraints ? inv.i_cap_upper_max^2 : 1.0
                JuMP.@constraint(m, icap_thermal_upper_sq/scale <= inv.i_cap_upper_max^2/scale)
            end
            if inv.i_cap_lower_max !== nothing
                scale = normalize_capability_constraints ? inv.i_cap_lower_max^2 : 1.0
                JuMP.@constraint(m, icap_thermal_lower_sq/scale <= inv.i_cap_lower_max^2/scale)
            end
            P_cap_loss = JuMP.@expression(m,
                (inv.esr_dc_upper*icap_thermal_upper_sq +
                 inv.esr_dc_lower*icap_thermal_lower_sq) / sb)
        else
            icap_sq = JuMP.@expression(m, i2w_sq + switching_sq)
            icap_thermal_sq = JuMP.@expression(m, w2*i2w_sq + wsw*switching_sq)
            if inv.i_cap_max !== nothing
                scale = normalize_capability_constraints ? inv.i_cap_max^2 : 1.0
                JuMP.@constraint(m, icap_thermal_sq/scale <= inv.i_cap_max^2/scale)
            end
            P_cap_loss = JuMP.@expression(m, inv.esr_dc*icap_thermal_sq / sb)
        end
    end

    # Aggregate fundamental apparent power at the selected boundary. POC
    # expressions already include the separate POC shunt. Lifts keep rows quadratic.
    at_converter = inv.power_limit_location === :converter
    plimit, qlimit = at_converter ? (Pconv, Qconv) : (Ppoc, Qpoc)
    location_name = at_converter ? "conv" : "poc"
    pv = JuMP.@variable(m, base_name = "p$(location_name)_$(inv.id)")
    qv = JuMP.@variable(m, base_name = "q$(location_name)_$(inv.id)")
    # Normalize the linking rows as well as the circle: a small per-unit
    # linking residual must not hide VA. Retain model-unit lift coordinates
    # because the controller's larger nonlinear graphs are conditioned for them.
    power_scale = (normalize_capability_constraints || !at_converter) ? inv.s_max/sb : 1.0
    JuMP.@constraint(m, (pv-plimit)/power_scale == 0)
    JuMP.@constraint(m, (qv-qlimit)/power_scale == 0)
    squared_rating = (inv.s_max/sb)^2
    JuMP.@constraint(m, (pv^2 + qv^2)/power_scale^2 <= squared_rating/power_scale^2)
    at_start(v)=something(JuMP.start_value(v),0.)
    JuMP.set_start_value(pv,JuMP.value(at_start,plimit))
    JuMP.set_start_value(qv,JuMP.value(at_start,qlimit))

    # Converter loss and DC-link power (model units): each coeff scaled to per-unit.
    # The Σ|I| term is nonlinear and is omitted entirely when a_loss == 0, which
    # keeps the loss expression quadratic in the common case.
    P_loss = imag_terms === nothing ?
        JuMP.@expression(m,
            inv.p_loss_fixed/sb + (inv.c_loss*sb/vb^2)*isq_sum) :
        JuMP.@expression(m,
            inv.p_loss_fixed/sb + (inv.a_loss/vb)*imag_terms +
            (inv.c_loss*sb/vb^2)*isq_sum)
    P_dc = JuMP.@expression(m, Pconv + P_loss + P_cap_loss)
    P_filter_loss = JuMP.@expression(m, Pconv - Ppoc)

    # Single-phase standalone 2ω ripple magnitude bound (VA → per-unit power).
    if inv.p_ripple_max !== nothing && !is_3ph_topo
        rr = JuMP.@variable(m, base_name = "rip_re_$(inv.id)")
        ri = JuMP.@variable(m, base_name = "rip_im_$(inv.id)")
        ripple_scale = normalize_capability_constraints ? inv.p_ripple_max/sb : 1.0
        JuMP.@constraint(m, rr == rip_re/ripple_scale)
        JuMP.@constraint(m, ri == rip_im/ripple_scale)
        JuMP.@constraint(m, rr^2 + ri^2 <= (inv.p_ripple_max / sb/ripple_scale)^2)
    end

    return _InvHandles(Ppoc, Qpoc, Pconv, Qconv, P_loss, P_cap_loss, P_dc, P_filter_loss,
                       vrint, viint, dvr, dvi, cri, cii,
                       vrmid, vimid, gri, gii, shre, shim, rip_re, rip_im,
                       in_re, in_im, seq, dre, dim, nre, nim, nmean, qbal,
                       icap_sq, icap_thermal_sq,
                       icap_upper_sq, icap_lower_sq,
                       icap_thermal_upper_sq, icap_thermal_lower_sq,
                       pwm_thermal_headroom,
                       dc_energy,
                       sb, vb, ib)
end

function stamp_device!(ctx, inverter::AdvancedInverter;
        retain_lossless_magnitude_epigraph::Bool=true,
        normalize_capability_constraints::Bool=true, kwargs...)
    inverter.pwm_strategy == :NONE || throw(ArgumentError(
        "pwm_strategy=:$(inverter.pwm_strategy) uses the conservative outer " *
        "reserve iteration provided by solve_advanced_inverter; direct stamping " *
        "requires pwm_strategy=:NONE and explicitly calibrated DC/AC reserves"))
    return _stamp_inverter!(ctx, inverter;
        retain_lossless_magnitude_epigraph=retain_lossless_magnitude_epigraph,
        normalize_capability_constraints=normalize_capability_constraints)
end

link_device!(model, inverter::AdvancedInverter, handles, sb, grid::TimeGrid) = nothing

function extract_device(inverter::AdvancedInverter, h::_InvHandles,
                        status::SolveStatus; dc_min=nothing,dc_max=nothing)
    solved = status.publishable
    sb = h.sb; vb = h.vb; ib = h.ib
    scaled(e, scale) = solved ? JuMP.value(e) * scale : NaN
    mag(a, b, scale) = solved ? hypot(JuMP.value(a), JuMP.value(b)) * scale : NaN
    nph = length(inverter.phase_terminals)
    seqmag(k) = h.seq === nothing ? 0.0 : mag(h.seq[k][1], h.seq[k][2], ib)
    sqmag(e) = e === nothing ? 0.0 :
        (solved ? sqrt(max(JuMP.value(e), 0.0)) : NaN)
    icu = sqmag(h.icap_upper_sq); icl = sqmag(h.icap_lower_sq)
    ictu = sqmag(h.icap_thermal_upper_sq); ictl = sqmag(h.icap_thermal_lower_sq)
    icap = inverter.topology == :SPLIT_DC ? max(icu, icl) : sqmag(h.icap_sq)
    icap_thermal = inverter.topology == :SPLIT_DC ? max(ictu, ictl) :
        sqmag(h.icap_thermal_sq)
    physical_report=inverter_physical_feasibility(inverter,h,status;dc_min=dc_min,dc_max=dc_max)
    switching_margin = if !(inverter.topology in _THREE_PHASE_TOPOLOGIES)
        0.0
    elseif !solved
        NaN
    else
        ure = [JuMP.value(h.vrint[k]) * vb for k in 1:3]
        uim = [JuMP.value(h.viint[k]) * vb for k in 1:3]
        dr = JuMP.value(h.dre); di = JuMP.value(h.dim)
        nr = h.nre === nothing ? nothing : JuMP.value(h.nre)
        ni = h.nim === nothing ? nothing : JuMP.value(h.nim)
        nm = h.nmean === nothing ? 0.0 : JuMP.value(h.nmean)
        br, bi = _split_bus_ripple_value(inverter, h)
        if h.dc_energy===nothing
            _switching_margin(inverter, ure, uim, dr, di, nr, ni, nm; bre=br, bim=bi)
        else
            physical_report.rail.lower_V
        end
    end
    selected_p, selected_q = inverter.power_limit_location === :converter ?
        (h.p_conv, h.q_conv) : (h.p_poc, h.q_poc)
    apparent_margin = inverter.s_max - hypot(scaled(selected_p, sb), scaled(selected_q, sb))
    current_envelope=_inverter_current_envelope(inverter)
    check_value(name)=begin
        index=findfirst(c->c.name==name,physical_report.checks)
        index===nothing ? nothing : physical_report.checks[index].value
    end
    return (
        pwm_current_envelope=inverter.pwm_current_envelope,
        pwm_dc_voltage_envelope=inverter.pwm_dc_voltage_envelope,
        dc_switching_voltage_bound_V=check_value("dc_switching_voltage_bound"),
        dc_minimum_bound_V=check_value("dc_voltage_min"),
        dc_maximum_bound_V=check_value("dc_voltage_max"),
        i_converter_ripple_bound=current_envelope.rms_resolved ? current_envelope.converter_rms : nothing,
        i_grid_ripple_bound=current_envelope.rms_resolved ? current_envelope.grid_rms : nothing,
        i_neutral_ripple_bound=current_envelope.rms_resolved ? current_envelope.neutral_rms : nothing,
        i_total_rms_bound=current_envelope.rms_resolved ?
            [hypot(mag(h.cri[k],h.cii[k],ib),current_envelope.converter_rms[k]) for k in 1:nph] : nothing,
        i_grid_total_rms_bound=current_envelope.rms_resolved ?
            [hypot(mag(h.gri[k],h.gii[k],ib),current_envelope.grid_rms[k]) for k in 1:nph] : nothing,
        i_total_peak_bound=current_envelope.peak_resolved ?
            [sqrt(2)*mag(h.cri[k],h.cii[k],ib)+current_envelope.phase_peak[k] for k in 1:nph] : nothing,
        i_grid_total_peak_bound=current_envelope.peak_resolved ?
            [sqrt(2)*mag(h.gri[k],h.gii[k],ib)+current_envelope.grid_peak[k] for k in 1:nph] : nothing,
        physical_feasibility=physical_report,
        power_limit_location=inverter.power_limit_location,
        apparent_power_rating_VA=inverter.s_max,
        apparent_power_margin_VA=apparent_margin,
        converter_apparent_power_margin_VA=inverter.power_limit_location === :converter ?
            apparent_margin : nothing,
        poc_apparent_power_margin_VA=inverter.power_limit_location === :poc ?
            apparent_margin : nothing,
        poc_phase_voltage=Tuple(complex(scaled(h.vrpoc[k], vb), scaled(h.vipoc[k], vb))
            for k in 1:nph),
        p_poc=scaled(h.p_poc, sb), q_poc=scaled(h.q_poc, sb),
        p_conv=scaled(h.p_conv, sb), q_conv=scaled(h.q_conv, sb),
        p_loss=scaled(h.p_loss, sb), p_cap_loss=scaled(h.p_cap_loss, sb),
        p_dc=scaled(h.p_dc, sb),
        p_filter_loss=scaled(h.p_filter_loss, sb),
        v_int_mag=[mag(h.vrint[k], h.viint[k], vb) for k in 1:nph],
        v_filter_mag=[mag(h.vrmid[k], h.vimid[k], vb) for k in 1:nph],
        i_mag=[mag(h.cri[k], h.cii[k], ib) for k in 1:nph],
        i_grid_mag=[mag(h.gri[k], h.gii[k], ib) for k in 1:nph],
        i_filter_shunt_mag=[mag(h.shre[k], h.shim[k], ib) for k in 1:nph],
        i_neutral=h.in_re === nothing ? 0.0 :
            (solved ? hypot(JuMP.value(h.in_re), JuMP.value(h.in_im)) : NaN),
        i_zero=seqmag(1), i_positive=seqmag(2), i_negative=seqmag(3),
        ripple=mag(h.ripple_re, h.ripple_im, sb),
        dv2=h.dre === nothing ? 0.0 :
            (solved ? hypot(JuMP.value(h.dre), JuMP.value(h.dim)) : NaN),
        dv_mid=h.nre === nothing ? 0.0 :
            (solved ? hypot(JuMP.value(h.nre), JuMP.value(h.nim)) : NaN),
        dv_bus_fundamental=inverter.topology != :SPLIT_DC ? 0.0 :
            (solved ? hypot(_split_bus_ripple_value(inverter, h)...) : NaN),
        v_mid_mean=h.nmean === nothing ? 0.0 : scaled(h.nmean, 1.0),
        q_mid_balance=h.qbal === nothing ? 0.0 : scaled(h.qbal, 1.0),
        i_cap=icap, i_cap_thermal=icap_thermal,
        i_cap_upper=icu, i_cap_lower=icl,
        i_cap_thermal_upper=ictu, i_cap_thermal_lower=ictl,
        switching_margin=switching_margin,
        filter_resonance_hz=_filter_resonance_hz(inverter),
        dc_energy_active_safeguards=solved ? _dc_energy_active_safeguards(inverter,h) : String[],
    )
end

# Single smooth-NLP solve used by the public solver and its PWM outer iteration.
function _solve_advanced_inverter_once(net::Dict{String,Any}, inverter::AdvancedInverter;
                                       objective::Symbol=:max_export,
                                       p_set::Union{Float64,Nothing}=nothing,
                                       q_set::Union{Float64,Nothing}=nothing,
                                       per_unit::Bool=false,
                                       s_base::Float64=1e6,
                                       optimizer=Ipopt.Optimizer,
                                       verbose::Bool=false,
                                       solver_options=(),
                                       pwm_audit_inverter::AdvancedInverter=inverter,
                                       pwm_iterations::Int=0,
                                       rail_refinement::Bool=true)
    objective in (:max_export, :min_loss) ||
        throw(ArgumentError("objective must be :max_export or :min_loss, got :$objective"))
    objective == :min_loss && p_set === nothing &&
        throw(ArgumentError(":min_loss requires a p_set (W) active-power target"))
    p_set === nothing || isfinite(p_set) || throw(ArgumentError("p_set must be finite"))
    q_set === nothing || isfinite(q_set) || throw(ArgumentError("q_set must be finite"))
    isfinite(s_base) && s_base > 0 || throw(ArgumentError("s_base must be finite and > 0"))
    validate_device(inverter, (net,); periods=1)

    handles = Ref{_InvHandles}()
    hook! = ctx -> begin
        h = stamp_device!(ctx, inverter)
        handles[] = h
        power_scale=inverter.s_max/h.sb
        q_set === nothing || JuMP.@constraint(_opf_model(ctx), h.q_poc/power_scale == q_set/inverter.s_max)
        if objective == :max_export
            JuMP.@objective(_opf_model(ctx), Max, h.p_poc/power_scale)
        else
            JuMP.@constraint(_opf_model(ctx), h.p_poc/power_scale == p_set/inverter.s_max)
            # Loss is often orders of magnitude smaller than the VA rating.
            # Keep a base-invariant watt objective so its dispatch gradient is
            # not lost against the NLP stationarity tolerance.
            JuMP.@objective(_opf_model(ctx), Min, (h.p_loss + h.p_cap_loss)*h.sb)
        end
    end

    ctx = build_opf_model(net; per_unit=per_unit, s_base=s_base,
                          add_objective=false, model_hook! = hook!,
                          optimizer=optimizer, verbose=verbose)
    _set_inverter_solver_options!(_opf_model(ctx),solver_options)
    enforce_kcl!(ctx)
    # A pinned q_set already determines the operating point, so a constant
    # objective is harmless there; only a free reactive axis is a problem.
    if objective == :min_loss && q_set === nothing &&
            _objective_is_constant(_opf_model(ctx))
        @warn "inverter '$(inverter.id)': the :min_loss objective is identically " *
              "zero, because no a_loss, c_loss or capacitor ESR is declared " *
              "(p_loss_fixed is an additive constant and does not count). This " *
              "is then a pure feasibility problem: every operating point meeting " *
              "p_set is optimal and the reactive operating point is arbitrary, so " *
              "the result is not reproducible across platforms or solver " *
              "versions. Declare loss coefficients, or pin q_set."
    end
    _optimize_inverter_rails!(ctx,((inverter,handles[]),);enabled=rail_refinement)

    outcome = _solve_outcome(_opf_model(ctx))
    status = string(outcome.termination_status)
    h = handles[]
    device_result = extract_device(inverter, h, SolveStatus(outcome))

    pwm = if pwm_audit_inverter.pwm_strategy != :NONE && _publishable(outcome)
        ure = [JuMP.value(h.vrint[k]) * h.vb for k in 1:3]
        uim = [JuMP.value(h.viint[k]) * h.vb for k in 1:3]
        ire = [JuMP.value(h.cri[k]) * h.ib for k in 1:3]
        iim = [JuMP.value(h.cii[k]) * h.ib for k in 1:3]
        dr = h.dre === nothing ? 0.0 : JuMP.value(h.dre)
        di = h.dim === nothing ? 0.0 : JuMP.value(h.dim)
        nr = h.nre === nothing ? 0.0 : JuMP.value(h.nre)
        ni = h.nim === nothing ? 0.0 : JuMP.value(h.nim)
        nm = h.nmean === nothing ? 0.0 : JuMP.value(h.nmean)
        br, bi = _split_bus_ripple_value(pwm_audit_inverter, h)
        _pwm_ripple_audit(pwm_audit_inverter, ure, uim, ire, iim,
                          dr, di, nr, ni, nm; bre=br, bim=bi)
    elseif pwm_audit_inverter.pwm_strategy != :NONE
        (i_rms=NaN, i_bridge_rms=NaN, i_source_rms=NaN,
         dv_rms=NaN, dv_pp=NaN, dv_upper_rms=NaN, dv_lower_rms=NaN,
         dv_upper_pp=NaN, dv_lower_pp=NaN, source_loss=NaN,
         dc_network_margin=NaN, modulation_margin=NaN)
    else
        (i_rms=0.0, i_bridge_rms=0.0, i_source_rms=0.0,
         dv_rms=0.0, dv_pp=0.0, dv_upper_rms=0.0, dv_lower_rms=0.0,
         dv_upper_pp=0.0, dv_lower_pp=0.0, source_loss=0.0,
         dc_network_margin=NaN, modulation_margin=NaN)
    end
    leg_norm_sq = sum(abs2, device_result.i_mag) +
                  (inverter.topology == :FOUR_LEG ? device_result.i_neutral^2 : 0.0)
    pwm_allocated = inverter.pwm_current_factor * sqrt(max(leg_norm_sq, 0.0))
    pwm_reserve_margin = pwm_audit_inverter.pwm_strategy == :NONE ? NaN :
        pwm_allocated - pwm.i_rms

    acpwm = if pwm_audit_inverter.pwm_ac_ripple && _publishable(outcome)
        ure = [JuMP.value(h.vrint[k]) * h.vb for k in 1:3]
        uim = [JuMP.value(h.viint[k]) * h.vb for k in 1:3]
        dr = h.dre === nothing ? 0.0 : JuMP.value(h.dre)
        di = h.dim === nothing ? 0.0 : JuMP.value(h.dim)
        nr = h.nre === nothing ? 0.0 : JuMP.value(h.nre)
        ni = h.nim === nothing ? 0.0 : JuMP.value(h.nim)
        nm = h.nmean === nothing ? 0.0 : JuMP.value(h.nmean)
        br, bi = _split_bus_ripple_value(pwm_audit_inverter, h)
        _pwm_ac_ripple_audit(pwm_audit_inverter, ure, uim, dr, di, nr, ni, nm;
                             bre=br, bim=bi)
    elseif pwm_audit_inverter.pwm_ac_ripple
        (converter_rms=fill(NaN, 3), converter_pp=fill(NaN, 3),
         grid_rms=fill(NaN, 3), grid_pp=fill(NaN, 3),
         shunt_rms=fill(NaN, 3), neutral_rms=NaN, neutral_pp=NaN)
    else
        (converter_rms=zeros(3), converter_pp=zeros(3),
         grid_rms=zeros(3), grid_pp=zeros(3),
         shunt_rms=zeros(3), neutral_rms=0.0, neutral_pp=0.0)
    end
    current_envelope=_inverter_current_envelope(inverter)
    ac_converter_reserved = current_envelope.converter_rms
    ac_grid_reserved = current_envelope.grid_rms
    ac_neutral_reserved = current_envelope.neutral_rms
    ac_total = hypot.(device_result.i_mag, acpwm.converter_rms)
    grid_total = hypot.(device_result.i_grid_mag, acpwm.grid_rms)
    neutral_total = hypot(device_result.i_neutral, acpwm.neutral_rms)

    result = _extract_result(ctx, outcome)
    return InverterResult(status, inverter.topology,
                          inverter.power_limit_location, inverter.s_max,
                          device_result.apparent_power_margin_VA,
                          device_result.p_poc, device_result.q_poc,
                          device_result.p_conv, device_result.q_conv,
                          device_result.p_loss, device_result.p_cap_loss,
                          device_result.p_dc,
                          device_result.p_filter_loss,
                          device_result.v_int_mag, device_result.v_filter_mag,
                          device_result.i_mag, device_result.i_grid_mag,
                          device_result.i_filter_shunt_mag,
                          device_result.i_neutral, device_result.i_zero,
                          device_result.i_positive, device_result.i_negative,
                          device_result.ripple, device_result.dv2,
                          device_result.dv_mid, device_result.dv_bus_fundamental,
                          device_result.v_mid_mean,
                          device_result.q_mid_balance,
                          device_result.i_cap, device_result.i_cap_thermal,
                          device_result.i_cap_upper, device_result.i_cap_lower,
                          device_result.i_cap_thermal_upper,
                          device_result.i_cap_thermal_lower,
                          pwm.i_rms, pwm.i_bridge_rms, pwm.i_source_rms,
                          pwm_allocated, pwm_reserve_margin, pwm.source_loss,
                          pwm.dv_rms, pwm.dv_pp,
                          pwm.dv_upper_rms, pwm.dv_lower_rms,
                          pwm.dv_upper_pp, pwm.dv_lower_pp,
                          pwm.dc_network_margin, pwm.modulation_margin,
                          pwm_iterations,
                          acpwm.converter_rms, acpwm.converter_pp,
                          acpwm.grid_rms, acpwm.grid_pp, acpwm.shunt_rms,
                          acpwm.neutral_rms, acpwm.neutral_pp,
                          ac_converter_reserved, ac_grid_reserved,
                          ac_neutral_reserved, ac_total, grid_total,
                          neutral_total,
                          device_result.switching_margin,
                          device_result.filter_resonance_hz,
                          device_result.dc_energy_active_safeguards,
                          result["bus"],
                          _physical_solve_status(SolveStatus(outcome),device_result.physical_feasibility),
                          device_result.physical_feasibility)
end

# Final PWM acceptance uses the independently predicted carrier currents,
# rather than the allowance in the last fundamental NLP. Closure and the
# physical equipment bounds are separate checks, both required to publish.
function _pwm_physical_result(inv,result::InverterResult,closed::Bool)
    checks=InverterLimitCheck[
        InverterLimitCheck("pwm_reserve_closure",:bool,closed ? 1. : 0.,1.,1.,0.,
            closed ? 0. : -1.,closed),
        _inverter_limit_check("pwm_capacitor_prediction",:A,result.i_cap_switching,0.,Inf),
        _inverter_limit_check("pwm_modulation_headroom",:V,result.pwm_modulation_margin,0.,Inf),
    ]
    upper(name,value,rating)=rating===nothing ? nothing :
        push!(checks,_inverter_limit_check(name,:A,value,0.,rating))
    # Replace only the calibrated carrier channel. The fixed i_sw allowance,
    # source-dependent 2ω share and split-link fundamental shares remain.
    delta=inv.cap_thermal_weights[3]*(result.i_cap_switching^2-result.i_cap_switching_reserved^2)
    actual_thermal(allocated)=sqrt(max(allocated^2+delta,0.))
    if inv.topology===:SPLIT_DC
        upper_current=actual_thermal(result.i_cap_thermal_upper)
        lower_current=actual_thermal(result.i_cap_thermal_lower)
        upper("pwm_actual_upper_thermal_current",upper_current,inv.i_cap_max)
        upper("pwm_actual_lower_thermal_current",lower_current,inv.i_cap_max)
        upper("pwm_actual_upper_own_rating",upper_current,inv.i_cap_upper_max)
        upper("pwm_actual_lower_own_rating",lower_current,inv.i_cap_lower_max)
    else
        upper("pwm_actual_capacitor_thermal_current",actual_thermal(result.i_cap_thermal),inv.i_cap_max)
    end
    if inv.pwm_ac_ripple
        prediction=maximum([result.i_ac_total_rms;result.i_grid_total_rms;result.i_neutral_total_rms])
        push!(checks,_inverter_limit_check("pwm_ac_prediction",:A,prediction,0.,Inf))
        for k in 1:3
            upper("pwm_actual_converter_current_$k",result.i_ac_total_rms[k],inv.i_max)
            upper("pwm_actual_grid_current_$k",result.i_grid_total_rms[k],inv.i_grid_max)
        end
        upper("pwm_actual_neutral_current",result.i_neutral_total_rms,inv.In_max)
    end
    physical=_extend_inverter_feasibility(result.physical,checks)
    status=_physical_solve_status(result.solve,physical)
    # Keep raw MOI status and candidate diagnostics, including the final
    # iteration and predicted/reserved currents, when publication is rejected.
    InverterResult((name===:physical ? physical : name===:solve ? status : getfield(result,name)
        for name in fieldnames(InverterResult))...)
end

"""
    solve_advanced_inverter(net, inverter; objective=:max_export, kwargs...)
        -> InverterResult

Solve the experimental circuit-aware inverter model. When
`inverter.pwm_strategy != :NONE`, the solver alternates between the smooth NLP
and a carrier-level switching audit. A current-norm coefficient is updated until
its capacitor allocation covers the modeled carrier ripple; the residual manual
`i_sw` allowance then composes in quadrature. This is a conservative sequential
closure, not a mixed-integer switched-converter optimisation.

With `inverter.pwm_ac_ripple=true`, the same outer loop also updates per-path
RMS reserves until the carrier-harmonic converter, grid, and neutral currents
are covered by any supplied `i_max`, `i_grid_max`, and `In_max` ratings.

PWM closure keywords are `pwm_tolerance=1e-3` (relative current tolerance),
`pwm_max_iterations=16`, and `pwm_reserve_factor=1.01`. A cold start reaches
its fixed point in a handful of solves, so the cap sits well clear of it: a
closure that has not converged at the iteration limit is not publishable.
Nonfinite carrier predictions and actual capacitor/AC RMS bound violations
also prevent publication, even when the final fundamental NLP solved. Inspect
`result.pwm_reserve_margin`, `result.pwm_modulation_margin`, and
`result.pwm_iterations` for every publishable PWM-enabled solve.

# Objective
- `:max_export` — maximise active power delivered to the grid at the POC.
- `:min_loss` — minimise converter plus capacitor loss subject to `p_set`.

# Other keywords
- `p_set=nothing` — required active-power target (W) for `:min_loss`.
- `q_set=nothing` — optional reactive-power constraint at the POC (var).
- `per_unit=false`, `s_base=1e6`, `optimizer=Ipopt.Optimizer`, `verbose=false`,
  `solver_options=()`. Results are returned in SI regardless of formulation.
- `rail_refinement=true` — after each solve, enclose the minimum rail headroom
  over the full electrical cycle, add any violating angle as a constraint and
  re-solve (at most 12 times). `false` keeps the fixed `n_samples` grid; the
  physical acceptance check still rejects a missed violation.
- `per_unit_fallback=true` — when a raw-SI solve (`per_unit=false`) stalls
  (iteration limit, numerical error, slow progress), repeat it once in per-unit
  coordinates on `s_base = s_max` and return that solve if it is publishable.
  A warning reports the substitution. Infeasible outcomes are not retried.
"""
function solve_advanced_inverter(net::Dict{String,Any}, inverter::AdvancedInverter;
                                 objective::Symbol=:max_export,
                                 p_set::Union{Float64,Nothing}=nothing,
                                 q_set::Union{Float64,Nothing}=nothing,
                                 per_unit::Bool=false,
                                 s_base::Float64=1e6,
                                 optimizer=Ipopt.Optimizer,
                                 verbose::Bool=false,
                                 solver_options=(),
                                 pwm_tolerance::Float64=1e-3,
                                 pwm_max_iterations::Int=16,
                                 pwm_reserve_factor::Float64=1.01,
                                 rail_refinement::Bool=true,
                                 per_unit_fallback::Bool=true)
    solve(per_unit, s_base) = _solve_advanced_inverter_closed(net, inverter;
        objective, p_set, q_set, per_unit, s_base, optimizer, verbose,
        solver_options, pwm_tolerance, pwm_max_iterations, pwm_reserve_factor,
        rail_refinement)
    result = solve(per_unit, s_base)
    # An unrated plant (no `i_max`, no filter) can be poorly conditioned in raw
    # SI coordinates and stall without reaching a verdict. Results are SI in
    # both formulations, so repeat such a stall once on the plant's own base.
    stalled = !solve_status(result).publishable &&
        result.termination_status in _STALLED_TERMINATIONS
    (per_unit || !per_unit_fallback || !stalled) && return result
    retry = try
        solve(true, inverter.s_max)
    catch
        return result
    end
    solve_status(retry).publishable || return result
    @warn "inverter '$(inverter.id)': the raw-SI solve stopped at " *
          "$(result.termination_status); returning the publishable per-unit " *
          "solve on s_base = s_max instead. Pass per_unit=true, declare i_max, " *
          "or set per_unit_fallback=false to silence or disable this retry."
    return retry
end

const _STALLED_TERMINATIONS = ("ITERATION_LIMIT", "NUMERICAL_ERROR", "SLOW_PROGRESS")

function _solve_advanced_inverter_closed(net::Dict{String,Any}, inverter::AdvancedInverter;
                                 objective::Symbol=:max_export,
                                 p_set::Union{Float64,Nothing}=nothing,
                                 q_set::Union{Float64,Nothing}=nothing,
                                 per_unit::Bool=false,
                                 s_base::Float64=1e6,
                                 optimizer=Ipopt.Optimizer,
                                 verbose::Bool=false,
                                 solver_options=(),
                                 pwm_tolerance::Float64=1e-3,
                                 pwm_max_iterations::Int=16,
                                 pwm_reserve_factor::Float64=1.01,
                                 rail_refinement::Bool=true)
    validate_device(inverter, (net,); periods=1)
    inverter.dc_energy_model===:nonlinear && inverter.pwm_strategy!==:NONE &&
        throw(ArgumentError("nonlinear energy with PWM uses ConstrainedInverter or the voltage-aware allocator, not standalone reserve closure"))
    isfinite(pwm_tolerance) && pwm_tolerance >= 0 || throw(ArgumentError(
        "pwm_tolerance must be finite and >= 0"))
    pwm_max_iterations >= 1 || throw(ArgumentError(
        "pwm_max_iterations must be >= 1"))
    isfinite(pwm_reserve_factor) && pwm_reserve_factor >= 1 || throw(ArgumentError(
        "pwm_reserve_factor must be finite and >= 1"))

    common = (; objective, p_set, q_set, per_unit, s_base, optimizer,
               verbose, solver_options, rail_refinement)
    if inverter.pwm_strategy == :NONE
        return _solve_advanced_inverter_once(net, inverter; common...)
    end

    factor = inverter.pwm_current_factor
    converter_reserve = inverter.pwm_ac_converter_reserve
    grid_reserve = inverter.pwm_ac_grid_reserve
    neutral_reserve = inverter.pwm_ac_neutral_reserve
    last_result = nothing
    for iteration in 1:pwm_max_iterations
        working = _with_pwm_closure(inverter, factor, converter_reserve,
                                    grid_reserve, neutral_reserve)
        result = _solve_advanced_inverter_once(net, working; common...,
            pwm_audit_inverter=inverter, pwm_iterations=iteration)
        last_result = result
        solve_status(result).publishable || return result
        isfinite(result.i_cap_switching) || return _pwm_physical_result(inverter,result,false)
        target = result.i_cap_switching
        tolerance = pwm_tolerance * max(target, 1.0)
        excess = result.i_cap_switching_reserved - target
        closed(allocated, predicted) = begin
            tol = pwm_tolerance * max(predicted, 1.0)
            gap = allocated - predicted
            gap >= -tol &&
                gap <= max(tol, (pwm_reserve_factor - 1)*predicted + tol)
        end
        dc_closed = excess >= -tolerance &&
            excess <= max(tolerance, (pwm_reserve_factor - 1)*target + tolerance)
        ac_closed = !inverter.pwm_ac_ripple || (
            (inverter.i_max === nothing || all(closed.(
                result.i_ac_switching_reserved, result.i_ac_switching_rms))) &&
            (inverter.i_grid_max === nothing || all(closed.(
                result.i_grid_switching_reserved, result.i_grid_switching_rms))) &&
            (inverter.In_max === nothing || closed(
                result.i_neutral_switching_reserved,
                result.i_neutral_switching_rms)))
        if dc_closed && ac_closed
            candidate=_pwm_physical_result(inverter,result,true)
            solve_status(candidate).publishable && return candidate
            # The numerical closure tolerance cannot relax a hardware rating.
            # A small under-allocation at a binding limit needs another reserve
            # update even when the relative closure test has already passed.
            failed=[c.name for c in candidate.physical.checks if !c.passed]
            dc_bound(name)=any(prefix->startswith(name,prefix),
                ("pwm_actual_capacitor_","pwm_actual_upper_","pwm_actual_lower_"))
            ac_bound(name)=any(prefix->startswith(name,prefix),
                ("pwm_actual_converter_","pwm_actual_grid_","pwm_actual_neutral_"))
            all(name->dc_bound(name)||ac_bound(name),failed) || return candidate
            dc_closed=!any(dc_bound,failed)
            ac_closed=!any(ac_bound,failed)
        end
        blend(old_value, predicted) = _PWM_RELAX*old_value +
            (1 - _PWM_RELAX)*pwm_reserve_factor*predicted
        if !dc_closed
            leg_norm = sqrt(sum(abs2, result.i_mag) +
                (inverter.topology == :FOUR_LEG ? result.i_neutral^2 : 0.0))
            leg_norm > 1e-9 || return _pwm_physical_result(inverter,result,false)
            factor = max(inverter.pwm_current_factor,
                         blend(factor, target / leg_norm))
        end
        if inverter.pwm_ac_ripple
            all(isfinite, result.i_ac_switching_rms) &&
                all(isfinite, result.i_grid_switching_rms) &&
                isfinite(result.i_neutral_switching_rms) || return _pwm_physical_result(inverter,result,false)
            if inverter.i_max !== nothing
                converter_reserve = ntuple(k -> max(
                    inverter.pwm_ac_converter_reserve[k],
                    blend(converter_reserve[k],
                          result.i_ac_switching_rms[k])), 3)
            end
            if inverter.i_grid_max !== nothing
                grid_reserve = ntuple(k -> max(
                    inverter.pwm_ac_grid_reserve[k],
                    blend(grid_reserve[k],
                          result.i_grid_switching_rms[k])), 3)
            end
            if inverter.In_max !== nothing
                neutral_reserve = max(inverter.pwm_ac_neutral_reserve,
                    blend(neutral_reserve, result.i_neutral_switching_rms))
            end
        end
    end
    return _pwm_physical_result(inverter,last_result,false)
end
