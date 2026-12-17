# Carrier-period engineering envelopes for a monolithic, inductive bridge.
# These are separate from the calibrated DC thermal allocation allowance.
const _PWM_DC_VOLTAGE_NORM_EPS = 1e-3 # A; one-sided norm bias, not a voltage tolerance

function _switching_envelope_geometry(inv)
    inv.topology in (:THREE_LEG,:FOUR_LEG) || throw(ArgumentError(
        "switching engineering envelope requires a monolithic three/four-leg bridge"))
    inv.pwm_strategy in (:CENTERED,:SPWM) || throw(ArgumentError(
        "switching engineering envelope requires shared-carrier PWM (:CENTERED or :SPWM)"))
    inv.f_sw!==nothing && isfinite(inv.f_sw) && inv.f_sw>0 ||
        throw(ArgumentError("positive finite switching frequency required"))
    lcl=_lcl_active(inv)
    R,X=_series_filter_matrices(inv,3,1.;side=:converter)
    if inv.topology===:THREE_LEG
        Q=[1/sqrt(2) 1/sqrt(6);-1/sqrt(2) 1/sqrt(6);0. -2/sqrt(6)]
        # A declared terminal neutral is absent from the three-wire current
        # path, even when the primitive includes that conductor.
        Rr=Q'*R[1:3,1:3]*Q;Lr=Q'*X[1:3,1:3]*Q/(2pi*inv.f)
    else
        size(R)==(4,4) || throw(ArgumentError("four-leg envelope requires a physical neutral conductor"))
        B=[Matrix{Float64}(I,3,3);-ones(1,3)]
        Rr=B'*R*B;Lr=B'*X*B/(2pi*inv.f)
    end
    isapprox(Lr,Lr';atol=1e-12,rtol=1e-12) &&
        isapprox(Rr,Rr';atol=1e-12,rtol=1e-12) || throw(ArgumentError("symmetric filter matrices required"))
    Lr=(Lr+Lr')/2;Rr=(Rr+Rr')/2
    minimum(eigvals(Symmetric(Lr)))>1e-12 || throw(ArgumentError(
        "switching envelope requires positive inductance in every active mode"))
    gate_map=inv.topology===:THREE_LEG ? Q*(Lr\Q') :
        Lr\[Matrix{Float64}(I,3,3) -ones(3)]
    neutral=inv.topology===:THREE_LEG ? zeros(size(gate_map,2)) : -vec(sum(gate_map;dims=1))
    # An LCL filter, and any passive resistance it carries, enters through the
    # harmonic transfer below; the gate map is then the lossless converter arm
    # used as the reference of the thermal bound.
    lcl && return (gate_map=gate_map,neutral_gate_map=neutral,damping_rate=0.,lcl=true)
    # A scalar passive R/L makes every physical output satisfy the same
    # first-order equation. General damping matrices require a separate norm
    # enclosure; silently treating them as scalar would invalidate peak bounds.
    rate=sum(Rr.*Lr)/sum(abs2,Lr)
    rate>=-1e-10 && norm(Rr-rate*Lr)<=1e-10*max(1.,norm(Rr)) ||
        throw(ArgumentError("switching envelope requires proportional passive R and L matrices"))
    (gate_map=gate_map,neutral_gate_map=neutral,damping_rate=max(0.,rate),lcl=false)
end

# Reduced LCL circuit of the carrier envelope, in the coordinates of the
# harmonic audit: the zero-sum plane for three legs, phase currents with the
# neutral eliminated for four legs. `S` maps leg pole voltages to the reduced
# drive, `T` maps reduced currents back to phase currents.
function _lcl_envelope_circuit(inv)
    Rf,Xf=_series_filter_matrices(inv,3,1.;side=:converter)
    Rg,Xg=_series_filter_matrices(inv,3,1.;side=:grid)
    if inv.topology===:THREE_LEG
        Q=[1/sqrt(2) 1/sqrt(6);-1/sqrt(2) 1/sqrt(6);0. -2/sqrt(6)]
        Rc,Xc,Rgr,Xgr=Q'*Rf[1:3,1:3]*Q,Q'*Xf[1:3,1:3]*Q,Q'*Rg[1:3,1:3]*Q,Q'*Xg[1:3,1:3]*Q
        S=Matrix(Q');T=Q;snorm=1.
    else
        size(Rf)==(4,4) || throw(ArgumentError("four-leg envelope requires a physical neutral conductor"))
        B=[Matrix{Float64}(I,3,3);-ones(1,3)]
        Rc,Xc,Rgr,Xgr=B'*Rf*B,B'*Xf*B,B'*Rg*B,B'*Xg*B
        S=[Matrix{Float64}(I,3,3) -ones(3)];T=Matrix{Float64}(I,3,3);snorm=2.
    end
    w=2pi*inv.f
    sym(A)=(A+A')/2
    (S=S,T=T,snorm=snorm,Rc=sym(Rc),Lc=sym(Xc)/w,Rg=sym(Rgr),Lg=sym(Xgr)/w,
        c=inv.c_filter_mid,rd=inv.r_filter_damping,legs=size(S,2))
end

# Converter and grid phase currents per volt of leg pole voltage at angular
# frequency w: the exact reduced LCL network, as in the harmonic audit.
function _lcl_harmonic_gains(circuit,w)
    Zc=circuit.Rc+im*w*circuit.Lc;Zg=circuit.Rg+im*w*circuit.Lg
    y=circuit.c==0 ? 0im : 1/complex(circuit.rd,-1/(w*circuit.c))
    A=Zc*(I+y*Zg)+Zg
    ig=A\complex.(circuit.S);ic=ig+y*(Zg*ig)
    (converter=circuit.T*ic,grid=circuit.T*ig)
end

"""
    _lcl_harmonic_bound(circuit, gain, row_tail, ws; harmonics)

Peak-deviation and RMS bounds per volt of the periodic carrier response whose
leg-to-current transfer at harmonic `k` is `gain(k*ws)`. Each leg gate error of
a shared symmetric carrier has Fourier coefficients `(-1)^k sin(πkd)/(πk)`, so
`|E_k| <= 1/(πk)` for every duty and `|Y_ik| <= Σ_j |G_ij|/(πk)`. The peak
deviation from the mean is at most `2Σ_k|Y_ik|` and the RMS `sqrt(2Σ_k|Y_ik|²)`.
`row_tail[i]` bounds `Σ_j |G_ij(jω)|·ω/ws` for every `ω > harmonics·ws`.
"""
function _lcl_harmonic_bound(gain,row_tail,ws;harmonics::Int=4000)
    peak=zeros(length(row_tail));sq=zeros(length(row_tail))
    for k in 1:harmonics
        rows=vec(sum(abs,gain(k*ws);dims=2))
        peak.+=2rows./(pi*k);sq.+=2(rows./(pi*k)).^2
    end
    K=harmonics
    peak.+=(2/pi).*row_tail./K
    sq.+=(2/pi^2).*row_tail.^2 ./(3K^3)
    (peak=(1+1e-10).*peak,rms=(1+1e-10).*sqrt.(sq))
end

# Tail constants of the reduced LCL transfer above the truncation. With
# z_m=R_d+1/(ωC), the numerical range gives σ_min(Zc+Zp) >= ωλ_min(Lc)-‖Zp‖,
# ‖Zp‖ <= z_m(1+z_m/(ωλ_min(Lg)-1/(ωC))) and ‖Ig‖ <= z_m/(ωλ_min(Lg)-1/(ωC))‖Ic‖;
# all decrease with ω. Once ωλ_min(Lc) >= 2‖Zp‖, ‖Gc‖ <= 2‖S‖/(ωλ_min(Lc)).
function _lcl_tail_constants(circuit,ws,harmonics)
    w=harmonics*ws
    lc=minimum(eigvals(Symmetric(circuit.Lc)))
    lc>1e-12 || throw(ArgumentError("LCL envelope requires positive converter-arm inductance"))
    gridless=iszero(circuit.Lg) && iszero(circuit.Rg)
    beta,gamma=if gridless
        0.,0.
    elseif circuit.c==0
        lc+=minimum(eigvals(Symmetric(circuit.Lg)));0.,1.
    else
        lg=minimum(eigvals(Symmetric(circuit.Lg)))
        zm=circuit.rd+1/(w*circuit.c);margin=w*lg-1/(w*circuit.c)
        margin>0 || throw(ArgumentError("LCL envelope tail requires positive grid-arm inductance"))
        zm*(1+zm/margin),zm/margin
    end
    w*lc>=2beta || throw(ArgumentError("LCL envelope truncation too low; increase harmonics"))
    row=sqrt(circuit.legs)*circuit.snorm/(ws*lc)   # ‖S‖/(ωλ) row factor, times ω/ws
    (converter=2row,grid=2gamma*row,delta=3row)
end

# Deviation of the LCL converter currents from the lossless converter arm,
# per volt of leg voltage. Neutral (four legs) is the negative phase sum.
function _lcl_delta_gain(circuit)
    w->begin
        D=_lcl_harmonic_gains(circuit,w).converter-
            circuit.T*((im*w*circuit.Lc)\complex.(circuit.S))
        circuit.legs==4 ? [D;-sum(D;dims=1)] : D
    end
end

"""
    _lossless_carrier_extremes(inv; rtol=0.01)

Maximum over every reachable duty vector of the lossless converter-arm carrier
ripple (peak deviation and RMS per volt, per phase and neutral leg). A shared
symmetric carrier makes every gate error even about mid-period, so the current
primitive is odd about it and has zero mean: the peak is attained at a
first-half switching event and the mean square is twice the first-half
integral. For a fixed duty ordering these are polynomials of degree <=2
(event values) and <=5 (mean square) in each coordinate of the ordered duty
parametrization: the centered set of `_carrier_centered_duties`, or for
sinusoidal PWM the duty box of `_carrier_sinusoidal_duties` (a superset of the
three-leg sum-zero and four-leg fixed-neutral sets). Each polynomial is bounded
by its tensor Bernstein coefficients, subdivided until within `rtol` of the
sampled maximum. Coefficients are formed in Float64 with an explicit rounding
pad, so every returned value is an upper bound.
"""
function _lossless_carrier_extremes(inv;rtol::Float64=0.01,max_boxes::Int=20000)
    geometry=_switching_envelope_geometry(inv)
    rows=[geometry.gate_map;geometry.neutral_gate_map']
    nr,n=size(rows)
    sinusoidal=inv.modulation===:sinusoidal
    dims=sinusoidal ? n : n-1
    nodes=collect(0:5)./5
    Tm=Float64.(_carrier_bernstein_transform())
    shape=ntuple(_->6,dims)
    peak_arrays=[Array{Float64}[] for _ in 1:nr]
    rms_arrays=[Array{Float64}[] for _ in 1:nr]
    for order in _carrier_permutations(collect(1:n))
        R=rows[:,order]
        P=Array{Vector{Float64}}(undef,shape);S=Array{Vector{Float64}}(undef,shape)
        for index in CartesianIndices(P)
            x=nodes[collect(Tuple(index))]
            d=sinusoidal ? _carrier_sinusoidal_duties(x,n,inv.m_max) :
                (x[1]*=inv.m_max;_carrier_centered_duties(x,n))
            events=[0.;(1 .-d)./2;.5]
            value=zeros(nr);sq=zeros(nr);vals=Float64[]
            for j in 1:n+1
                gate=Float64.((1:n).<j)
                width=events[j+1]-events[j]
                next=value.+(R*(gate.-d)).*width
                sq.+=2width.*(value.^2 .+value.*next.+next.^2)./3
                value=next;append!(vals,value)
            end
            P[index]=vals;S[index]=sq
        end
        for i in 1:nr
            for e in 1:n+1,sg in (1.,-1.)
                push!(peak_arrays[i],map(v->sg*v[(e-1)*nr+i],P))
            end
            push!(rms_arrays[i],map(v->v[i],S))
        end
    end
    # Corner Bernstein coefficients are polynomial values, so the sampled
    # maximum (a lower bound) improves as boxes split; the target follows it.
    corners=vec([CartesianIndex(ntuple(k->c[k] ? 6 : 1,dims)) for c in
        Iterators.product(ntuple(_->(false,true),dims)...)])
    function bound(arrays)
        sample=maximum(maximum(A) for A in arrays)
        pad=1e-11*max(1.,maximum(maximum(abs,A) for A in arrays))
        coefficients=[_carrier_tensor_transform(A,Tm).+pad for A in arrays]
        boxes=[(C,0) for C in coefficients];uppers=[maximum(C) for C in coefficients]
        for _ in 1:max_boxes
            upper,index=findmax(uppers)
            upper<=(1+rtol)*max(sample,0.)+pad && break
            C,depth=boxes[index];axis=mod(depth,dims)+1
            left,right=_carrier_bernstein_split(C,axis)
            for B in (left,right)
                sample=max(sample,maximum(B[c] for c in corners)-pad)
            end
            boxes[index]=(left,depth+1);uppers[index]=maximum(left)
            push!(boxes,(right,depth+1));push!(uppers,maximum(right))
        end
        maximum(uppers)
    end
    T=1/inv.f_sw
    peaks=[T*max(0.,bound(peak_arrays[i])) for i in 1:nr]
    rms=[T*sqrt(max(0.,bound(rms_arrays[i]))) for i in 1:nr]
    (phase_peak=peaks[1:3],neutral_peak=nr==4 ? peaks[4] : 0.,
        phase_rms=rms[1:3],neutral_rms=nr==4 ? rms[4] : 0.)
end

const _LCL_ENVELOPE_CACHE=Dict{Any,Any}()
const _LCL_ENVELOPE_LOCK=ReentrantLock()

"""
    _lcl_current_bound_coefficients(inv; harmonics=4000)

Carrier-period ripple bounds per volt of DC voltage for an LCL filter. The
converter (and four-leg neutral) currents are the lossless converter-arm
response, bounded exactly over every reachable duty by
`_lossless_carrier_extremes`, plus the deviation of the LCL network from that
arm, bounded by `_lcl_harmonic_bound`; the two add by Minkowski. Grid currents
use `_lcl_harmonic_bound` on the full LCL transfer. Neutral bounds are for the
converter neutral leg. Frozen slow quantities, as in the inductive bound.
"""
function _lcl_current_bound_coefficients(inv;harmonics::Int=4000)
    key=(_lcl_cache_key(inv),inv.f_sw,inv.m_max,inv.modulation,inv.pwm_strategy,harmonics)
    lock(_LCL_ENVELOPE_LOCK) do
        get!(_LCL_ENVELOPE_CACHE,key) do
            circuit=_lcl_envelope_circuit(inv);ws=2pi*inv.f_sw
            tails=_lcl_tail_constants(circuit,ws,harmonics)
            lossless=_lossless_carrier_extremes(inv)
            nd=circuit.legs==4 ? 4 : 3
            delta=_lcl_harmonic_bound(_lcl_delta_gain(circuit),
                [fill(tails.delta,3);fill(3tails.delta,nd-3)],ws;harmonics)
            grid=_lcl_harmonic_bound(w->_lcl_harmonic_gains(circuit,w).grid,
                fill(tails.grid,3),ws;harmonics)
            dn_peak=nd==4 ? delta.peak[4] : 0.;dn_rms=nd==4 ? delta.rms[4] : 0.
            (phase_rms=lossless.phase_rms.+delta.rms[1:3],
                phase_peak=lossless.phase_peak.+delta.peak[1:3],
                grid_rms=grid.rms,grid_peak=grid.peak,
                neutral_rms=lossless.neutral_rms+dn_rms,
                neutral_peak=lossless.neutral_peak+dn_peak,
                residual_leg_rms=delta.rms)
        end
    end
end

_lcl_cache_key(inv)=(inv.topology,inv.r_filter,inv.x_filter,inv.r_filter_neutral,inv.x_filter_neutral,
    inv.r_filter_grid,inv.x_filter_grid,inv.r_filter_grid_neutral,inv.x_filter_grid_neutral,
    inv.r_filter_matrix,inv.x_filter_matrix,inv.r_filter_grid_matrix,inv.x_filter_grid_matrix,
    inv.c_filter_mid,inv.r_filter_damping,inv.c_filter_star,inv.f,inv.neutral===nothing)

# RMS per volt of the converter-leg deviation of the LCL network from its
# lossless converter arm, summed over legs and halved: the L2 residual of the
# DC gate current g'i=(g-1/2)'i, as for passive damping in the inductive case.
_lcl_thermal_residual(inv)=sum(_lcl_current_bound_coefficients(inv).residual_leg_rms)/2

"""
    _switching_current_bound_coefficients(inv)

Carrier-period phase/neutral ripple bounds per volt of maximum DC voltage.
For a periodic zero-mean forcing of range W, its primitive has range <= W*T/4.
Popoviciu's variance bound then gives RMS <= W*T/8. Proportional passive R/L
cannot increase that RMS; its peak is bounded by the primitive's whole range.
The bounds cover all gate states and duties, with no Fourier truncation or
empirical thermal factor. The carrier-period model freezes slow bus/reference
quantities; it is not a bound on transients or on errors in that separation.
"""
function _switching_current_bound_coefficients(inv)
    geometry=_switching_envelope_geometry(inv)
    geometry.lcl && return _lcl_current_bound_coefficients(inv)
    widths=vec(sum(abs,geometry.gate_map;dims=2))
    neutral=sum(abs,geometry.neutral_gate_map)
    phase_rms=widths/(8inv.f_sw);phase_peak=widths/(4inv.f_sw)
    (phase_rms=phase_rms,phase_peak=phase_peak,grid_rms=phase_rms,grid_peak=phase_peak,
        neutral_rms=neutral/(8inv.f_sw),neutral_peak=neutral/(4inv.f_sw))
end

function _inverter_current_envelope(inv)
    phase=zeros(3);grid=zeros(3);neutral=0.;peak=zeros(3);gpeak=zeros(3);npeak=0.
    if inv.pwm_current_envelope
        bounds=_switching_current_bound_coefficients(inv)
        phase=bounds.phase_rms.*inv.v_dc_max;neutral=bounds.neutral_rms*inv.v_dc_max
        grid=bounds.grid_rms.*inv.v_dc_max;gpeak=bounds.grid_peak.*inv.v_dc_max
        peak=bounds.phase_peak.*inv.v_dc_max;npeak=bounds.neutral_peak*inv.v_dc_max
    end
    # Expert reserves may occupy the same frequency band: sum their RMS
    # bounds by Minkowski, rather than assuming quadrature independence.
    (converter_rms=collect(inv.pwm_ac_converter_reserve).+phase,
        grid_rms=collect(inv.pwm_ac_grid_reserve).+grid,
        neutral_rms=inv.pwm_ac_neutral_reserve+neutral,
        phase_peak=peak,grid_peak=gpeak,neutral_peak=npeak,
        rms_resolved=inv.pwm_strategy===:NONE || inv.pwm_current_envelope,
        peak_resolved=(inv.pwm_strategy===:NONE || inv.pwm_current_envelope) &&
            all(iszero,[inv.pwm_ac_converter_reserve...;inv.pwm_ac_grid_reserve...;inv.pwm_ac_neutral_reserve]))
end

function _validate_switching_current_limits(inv)
    peaks=(inv.i_peak_max,inv.i_grid_peak_max,inv.In_peak_max)
    for limit in peaks
        limit===nothing || isfinite(limit) && limit>0 ||
            throw(ArgumentError("declared peak-current limits must be positive and finite"))
    end
    inv.topology===:SINGLE_PHASE && inv.In_peak_max!==nothing &&
        throw(ArgumentError("neutral peak-current limit requires a three-phase topology"))
    if any(!isnothing,peaks)
        if inv.pwm_strategy!==:NONE && !inv.pwm_current_envelope
            throw(ArgumentError("PWM peak-current limits require pwm_current_envelope=true"))
        end
        any(!iszero,[inv.pwm_ac_converter_reserve...;inv.pwm_ac_grid_reserve...;inv.pwm_ac_neutral_reserve]) &&
            throw(ArgumentError("manual RMS reserves do not specify a peak waveform; cannot certify a peak limit"))
    end
    if inv.pwm_current_envelope
        inv.v_dc_max!==nothing || throw(ArgumentError("current envelope requires a declared v_dc_max"))
        !inv.pwm_ac_ripple || throw(ArgumentError("choose current envelope or harmonic AC closure, not both"))
        _switching_envelope_geometry(inv)
    end
    reserve=_inverter_current_envelope(inv)
    for (limit,allowance) in ((inv.i_peak_max,maximum(reserve.phase_peak)),
            (inv.i_grid_peak_max,maximum(reserve.grid_peak)),(inv.In_peak_max,reserve.neutral_peak))
        limit===nothing || limit>allowance || throw(ArgumentError("carrier peak bound exhausts the declared peak-current limit"))
    end
    if inv.pwm_dc_voltage_envelope
        inv.pwm_current_envelope && inv.dc_energy_model===:nonlinear ||
            throw(ArgumentError("DC voltage envelope requires nonlinear energy and the AC current envelope"))
        inv.v_dc_min!==nothing && inv.v_dc_max!==nothing ||
            throw(ArgumentError("DC voltage envelope requires declared lower and upper DC voltage limits"))
        inv.pwm_dc_source_r===nothing && inv.pwm_dc_source_l==0 ||
            throw(ArgumentError("DC voltage envelope requires an open carrier-frequency source"))
        reserve.peak_resolved && iszero(inv.i_sw) && iszero(inv.pwm_current_factor) ||
            throw(ArgumentError("RMS-only AC/DC allowances cannot establish the carrier voltage peak"))
    end
    nothing
end

"""
    _dc_switching_voltage_bound(inv, ir, ii; norm_epsilon=0)

Uniform carrier-voltage reserve, independent of the thermal calibration factor.
All leg currents sum to zero, so the gate-current range for frozen fundamental
currents is half their absolute sum. The primitive range bound W*T/4 gives
`sqrt(2)*sum(abs(I_leg))/(8*f_sw*C)` over the line cycle. Bounded AC ripple adds
a gate-current variation range no greater than the sum of leg peak bounds,
giving a separate `sum(peak_leg)/(4*f_sw*C)` term. The latter also covers the
mean-subtracted part of the gate/ripple-current product without assuming that
product is frozen or orthogonal to the fundamental carrier term.

This is a periodic carrier approximation, not an all-time transient enclosure.
At constant nonnegative input power, the DC source's incremental voltage term
is dissipative. The waveform mean and slow energy balance remain those of the
declared mean-loss model. NLP norms use a positive, one-sided smoothing bias;
the independent SI reconstruction uses exact magnitudes.
"""
function _dc_switching_voltage_bound(inv,ir,ii;norm_epsilon=0.)
    magnitudes=[sqrt(ir[k]^2+ii[k]^2+norm_epsilon^2) for k in 1:3]
    inv.topology===:FOUR_LEG && push!(magnitudes,
        sqrt(sum(ir)^2+sum(ii)^2+norm_epsilon^2))
    bounds=_inverter_current_envelope(inv)
    frozen=sqrt(2)*sum(magnitudes)/(8inv.f_sw*inv.c_dc)
    ac_variation=(sum(bounds.phase_peak)+bounds.neutral_peak)/(4inv.f_sw*inv.c_dc)
    (frozen=frozen,ac_variation=ac_variation,total=frozen+ac_variation)
end

# Integrate exact centered-PWM events, not sampled gate states or harmonics.
# AC is the lossless inductive carrier response. DC uses frozen leg currents.
# Neither result is a complete coupled switched-circuit solution. Used as the
# event-level oracle in scripts/australian_pv/prepare_engineering_domain.jl.
function _carrier_event_ripple(duties,bus,leg_current,geometry,period,capacitance)
    length(duties)==length(leg_current)==size(geometry.gate_map,2) ||
        throw(DimensionMismatch("carrier leg dimensions differ"))
    all(isfinite,duties) && all(d->0<=d<=1,duties) ||
        throw(ArgumentError("carrier duties must lie in [0,1]; no clipping"))
    all(isfinite,leg_current) && isfinite(bus) && bus>0 &&
        isfinite(period) && period>0 && isfinite(capacitance) && capacitance>0 ||
        throw(ArgumentError("finite carrier data and positive bus, period and capacitance required"))
    abs(sum(leg_current))<=1e-10*max(1.,sum(abs,leg_current)) ||
        throw(ArgumentError("all bridge-leg currents must sum to zero"))
    rows=[geometry.gate_map;geometry.neutral_gate_map']
    x=zeros(5);first=zeros(5);second=zeros(5);lo=zeros(5);hi=zeros(5)
    events=sort!(unique!([0.;(1 .-duties)./2;(1 .+duties)./2;1.]))
    for j in 1:length(events)-1
        left,right=events[j:j+1];h=(right-left)*period
        middle=(right+left)/2
        gate=Float64.((middle .>= (1 .-duties)./2).&(middle .< (1 .+duties)./2))
        error=gate.-duties
        slope=[bus.*(rows*error);-sum(error.*leg_current)/capacitance]
        first .+= x .* h .+ slope .* (h^2/2)
        second .+= x.^2 .* h .+ x .* slope .* h^2 .+ slope.^2 .* (h^3/3)
        x .+= slope.*h
        lo=min.(lo,x);hi=max.(hi,x)
    end
    mean=first./period
    rms=sqrt.(max.(0.,second./period.-mean.^2))
    (phase_rms=rms[1:3],neutral_rms=rms[4],dc_rms=rms[5],
        phase_peak=max.(abs.(lo[1:3].-mean[1:3]),abs.(hi[1:3].-mean[1:3])),
        neutral_peak=max(abs(lo[4]-mean[4]),abs(hi[4]-mean[4])),
        dc_min=lo[5]-mean[5],dc_max=hi[5]-mean[5],
        phase_pp=hi[1:3].-lo[1:3],closure=x)
end
