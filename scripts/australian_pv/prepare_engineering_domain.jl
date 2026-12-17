# A predeclared carrier-domain experiment. Engineering-limit failures are kept;
# passing the carrier approximation checks does not make those points feasible.
include("switching_engineering.jl")
using LinearAlgebra

# CSIRO 10 kVA fixture: the earlier 6 kVA grid (P 0/600/5000 W, Q ±2000 var,
# I2 1 A, I0 0.1 A) scaled to the 10 kVA rating; the corner P=10 kW, |Q|=4 kvar
# deliberately exceeds the nameplate so engineering failures are retained. The
# DC comparison band is 10 mV (was 1 mV): the 40 µF link carries about 7.5x the
# 300 µF ripple, and midpoint gate sampling moves its peak by a few mV.
const ENGINEERING_DOMAIN=(p_W=(0.,1200.,10000.),q_var=(-4000.,0.,4000.),
    negative_sequence_A=(0.,1.5),sequence_angle_rad=(0.,2pi/3,4pi/3),
    modulation_fraction=(.3,.7,.98),carrier_line_angle_rad=(0.,pi/3,2pi/3),
    voltage_negative_sequence_fraction=.02,four_leg_zero_sequence_A=.15,
    sampled_steps=(8192,16384),reference_steps=16384,
    event_rms_tolerance_A=.005,event_dc_tolerance_V=.01)

const DOMAIN_SCOPE="frozen-bus, frozen-reference sinusoidal-PWM (shared triangular carrier) "*
    "LCL carrier response: periodic converter/grid currents and filter-capacitor voltages "*
    "over one carrier period with the bridge at v_dc_max, the fundamental removed, the "*
    "three-leg capacitor star floating and the four-leg star on the neutral; DC: periodic "*
    "mean-subtracted gate-current charge; not a transient or thermal-calibration certificate"

# Exact periodic LCL response to centred pulses with frozen duties, sampled on a
# uniform grid (event-exact propagation). Reduced coordinates are those of the
# carrier envelope (`_lcl_envelope_circuit`): S maps leg pole voltages to the
# reduced drive and T maps reduced currents to phase currents.
function lcl_carrier_reference(inv,duties,bus,period;steps=ENGINEERING_DOMAIN.reference_steps)
    c=PowerOptLab._lcl_envelope_circuit(inv);r=size(c.S,1);legs=size(c.S,2)
    length(duties)==legs && all(d->0<=d<=1,duties) || error("invalid carrier duties")
    Z=zeros(r,r);Id=Matrix{Float64}(I,r,r)
    A=[-(c.Lc\(c.Rc+c.rd*Id)) c.Lc\(c.rd*Id) -(c.Lc\Id);
        c.Lg\(c.rd*Id) -(c.Lg\(c.Rg+c.rd*Id)) c.Lg\Id;
        Id/c.c -Id/c.c Z]
    B=[c.Lc\c.S;zeros(2r,legs)]
    n=3r
    function flow(h)
        E=exp([A B;zeros(legs,n+legs)].*h)
        E[1:n,1:n],E[1:n,n+1:end]
    end
    # Gate on for carrier phase in [(1-d)/2,(1+d)/2), as in the event oracle.
    gate(t)=Float64.((t .>= (1 .- duties)./2) .& (t .< (1 .+ duties)./2))
    events=sort!(unique!(filter(t->0<t<1,[(1 .- duties)./2;(1 .+ duties)./2])))
    Phi,Gam=flow(period/steps)
    function sweep(x)
        samples=Matrix{Float64}(undef,n,steps);k=1
        for j in 1:steps
            samples[:,j]=x
            left=(j-1)/steps;right=j/steps
            inside=Float64[];while k<=length(events) && events[k]<right
                events[k]>left && push!(inside,events[k]);k+=1
            end
            if isempty(inside)
                x=Phi*x+Gam*(bus.*(gate((left+right)/2).-duties))
            else
                points=[left;inside;right]
                for s in 1:length(points)-1
                    P,G=flow((points[s+1]-points[s])*period)
                    x=P*x+G*(bus.*(gate((points[s]+points[s+1])/2).-duties))
                end
            end
        end
        x,samples
    end
    final,_=sweep(zeros(n))
    PhiT,_=flow(period)
    x0=(I-PhiT)\final
    closing,samples=sweep(x0)
    samples.-=sum(samples;dims=2)./steps
    conv=c.T*samples[1:r,:];grid=c.T*samples[r+1:2r,:]
    neutral=inv.topology===:FOUR_LEG ? vec(-sum(conv;dims=1)) : zeros(steps)
    rms(x)=sqrt(sum(abs2,x)/length(x))
    (converter_rms=[rms(conv[k,:]) for k in 1:3],converter_peak=vec(maximum(abs,conv;dims=2)),
        grid_rms=[rms(grid[k,:]) for k in 1:3],grid_peak=vec(maximum(abs,grid;dims=2)),
        neutral_rms=rms(neutral),neutral_peak=maximum(abs,neutral),
        closure=maximum(abs,closing-x0))
end

# Fundamental LCL operating point from the converter terminal: midpoint voltage,
# capacitor-bank current and the grid-side current and voltage.
function lcl_fundamental(inv,u,current)
    four=inv.topology===:FOUR_LEG
    R,X=PowerOptLab._series_filter_matrices(inv,3,1.;side=:converter)
    primitive=complex.(R,X)*(four ? [current;-sum(current)] : current)
    vm=u.-(four ? primitive[1:3].-primitive[4] : primitive)
    ig=current.-PowerOptLab._mid_filter_matrix(inv,3)*vm
    Rg,Xg=PowerOptLab._series_filter_matrices(inv,3,1.;side=:grid)
    gp=complex.(Rg,Xg)*(four ? [ig;-sum(ig)] : ig)
    vg=vm.-(four ? gp[1:3].-gp[4] : gp)
    (filter_voltage=vm,grid_current=ig,grid_voltage=vg)
end

function prepare_engineering_domain(output)
    ispath(output) && error("domain input already exists; preserve previous evidence")
    refs=Any[];a=cis(2pi/3);positive=ComplexF64[1,a^2,a];negative=conj.(positive)
    plants=Dict{String,Any}();envelopes=Dict{String,Any}()
    for four in (false,true)
        fixture=Dict{String,Any}("ibr"=>Dict{String,Any}("pv"=>Dict{String,Any}("bus"=>"poc")))
        base=four ? first(values(four_leg_fleet(fixture,1.).devices)).device :
            plant("pv","poc";settings=TERMINAL_CONTROL_SETTINGS)
        inv=engineering_plant(base)
        inv.pwm_strategy===:SPWM && PowerOptLab._lcl_active(inv) || error("domain expects an LCL SPWM plant")
        geometry=PowerOptLab._switching_envelope_geometry(inv)
        bounds=PowerOptLab._inverter_current_envelope(inv)
        name=String(inv.topology)
        plants[name]=Dict("v_dc_V"=>inv.v_dc,"v_dc_max_V"=>inv.v_dc_max,"f_sw_Hz"=>inv.f_sw,
            "c_dc_F"=>inv.c_dc,"m_max"=>inv.m_max,"modulation"=>String(inv.modulation),
            "c_filter_star"=>String(inv.c_filter_star),"i_max_A"=>inv.i_max)
        envelopes[name]=Dict("converter_rms_A"=>bounds.converter_rms,"phase_peak_A"=>bounds.phase_peak,
            "grid_rms_A"=>bounds.grid_rms,"grid_peak_A"=>bounds.grid_peak,
            "neutral_rms_A"=>bounds.neutral_rms,"neutral_peak_A"=>bounds.neutral_peak)
        for p in ENGINEERING_DOMAIN.p_W,q in ENGINEERING_DOMAIN.q_var,
                i2 in ENGINEERING_DOMAIN.negative_sequence_A,phi in ENGINEERING_DOMAIN.sequence_angle_rad,
                level in ENGINEERING_DOMAIN.modulation_fraction,theta in ENGINEERING_DOMAIN.carrier_line_angle_rad
            u=positive .+ ENGINEERING_DOMAIN.voltage_negative_sequence_fraction .* cis(phi) .* negative
            # Sinusoidal hull: each pole swings ±m*v_dc/2 about the midpoint;
            # three legs cannot hold a zero sequence, four legs reference n.
            pole=four ? u : u.-sum(u)/3
            needed=2sqrt(2)*maximum(abs,pole)
            u.*=level*inv.m_max*inv.v_dc/needed
            u1=sum(u.*conj.(positive))/3;u2=sum(u.*conj.(negative))/3
            neg=i2*cis(phi);zero=four ? ENGINEERING_DOMAIN.four_leg_zero_sequence_A*cis(phi+pi/6) : 0im
            # Correct I1 so the complete sequence combination has exactly the
            # stated total converter P/Q, including its negative-sequence power.
            pos=conj((complex(p,q)/3-u2*conj(neg))/u1)
            current=pos.*positive .+ neg.*negative .+ zero
            v=sqrt(2).*real.(u.*cis(theta));fund=sqrt(2).*real.(current.*cis(theta))
            duties=four ? [.5 .+ v./inv.v_dc;.5] : .5 .+ (v .- sum(v)/3)./inv.v_dc
            leg_current=four ? [fund;-sum(fund)] : fund
            # DC: frozen gate-current charge of the event oracle (independent of the AC filter).
            events=PowerOptLab._carrier_event_ripple(duties,inv.v_dc,leg_current,
                geometry,1/inv.f_sw,inv.c_dc)
            lcl=lcl_carrier_reference(inv,duties,inv.v_dc_max,1/inv.f_sw)
            dc=PowerOptLab._dc_switching_voltage_bound(inv,real.(current),imag.(current))
            op=lcl_fundamental(inv,u,current)
            report=inverter_physical_feasibility(inv;converter_voltage=u,converter_current=current,
                grid_voltage=op.grid_voltage,grid_current=op.grid_current,filter_voltage=op.filter_voltage,
                pwm_thermal_headroom=PowerOptLab._PWM_ALLOCATION_HEADROOM)
            pairs(x)=[[real(z),imag(z)] for z in x]
            push!(refs,Dict("id"=>length(refs)+1,"topology"=>name,
                "p_W"=>p,"q_var"=>q,"i2_A"=>i2,"sequence_angle_rad"=>phi,
                "modulation_fraction"=>level,"carrier_line_angle_rad"=>theta,
                "converter_voltage"=>pairs(u),"converter_current"=>pairs(current),
                "grid_current"=>pairs(op.grid_current),"grid_voltage"=>pairs(op.grid_voltage),
                "duties"=>duties,"frozen_leg_current_A"=>leg_current,
                "reference_converter_rms_A"=>lcl.converter_rms,"reference_converter_peak_A"=>lcl.converter_peak,
                "reference_grid_rms_A"=>lcl.grid_rms,"reference_grid_peak_A"=>lcl.grid_peak,
                "reference_neutral_rms_A"=>lcl.neutral_rms,"reference_neutral_peak_A"=>lcl.neutral_peak,
                "reference_closure"=>lcl.closure,
                "event_dc_min_V"=>events.dc_min,"event_dc_max_V"=>events.dc_max,
                "phase_rms_bound_A"=>bounds.converter_rms,"phase_peak_bound_A"=>bounds.phase_peak,
                "grid_rms_bound_A"=>bounds.grid_rms,"grid_peak_bound_A"=>bounds.grid_peak,
                "neutral_rms_bound_A"=>bounds.neutral_rms,"neutral_peak_bound_A"=>bounds.neutral_peak,
                "dc_voltage_bound_V"=>dc.total,"dc_frozen_bound_V"=>dc.frozen,
                "dc_ac_variation_bound_V"=>dc.ac_variation,
                "engineering_limits_passed"=>report.passed,
                "failed_engineering_checks"=>[c.name for c in report.checks if !c.passed]))
        end
    end
    repo=normpath(joinpath(ROOT,"..",".."));source=study_source_sha256()
    for file in ("switching_engineering.jl","thermal_energy.jl","four_leg.jl","voltage_aware.jl",
            "prepare_engineering_domain.jl")
        path=joinpath(@__DIR__,file);source[relpath(path,repo)]=bytes2hex(sha256(read(path)))
    end
    mkpath(dirname(output))
    writejson(output,Dict("domain"=>ENGINEERING_DOMAIN,"cases"=>refs,"source_sha256"=>source,
        "hardware"=>HARDWARE,"plants"=>plants,"envelopes"=>envelopes,
        "operating_limits"=>ENGINEERING_OPERATING_LIMITS,"fixture_limits"=>"declared","sizing_changed"=>false,
        "julia_version"=>string(VERSION),"git_revision"=>strip(read(Cmd(["git","-C",repo,"rev-parse","HEAD"]),String)),
        "git_status"=>read(Cmd(["git","-C",repo,"status","--porcelain"]),String),
        "Project_sha256"=>bytes2hex(sha256(read(joinpath(repo,"Project.toml")))),
        "Manifest_sha256"=>bytes2hex(sha256(read(joinpath(repo,"Manifest.toml")))),
        "scope"=>DOMAIN_SCOPE))
    println("Prepared ",length(refs)," carrier-domain references; engineering failures retained: ",
        count(r->!r["engineering_limits_passed"],refs))
end

if abspath(PROGRAM_FILE)==abspath(@__FILE__)
    length(ARGS)==1 || error("usage: prepare_engineering_domain.jl output.json")
    prepare_engineering_domain(ARGS[1])
end
