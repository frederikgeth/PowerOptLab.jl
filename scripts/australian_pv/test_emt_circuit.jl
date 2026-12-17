# Independent circuit oracles. This file does not load PowerOptLab or its lifts.
include("emt_circuit.jl")
using Test

function emt_fixture(;four=false)
    a=cis(2pi/3);i=4 .* ComplexF64[1,a^2,a];v=230 .* ComplexF64[1,a^2,a]
    pairs(v)=[[real(z),imag(z)] for z in v]
    Dict{String,Any}("case_id"=>"analytic","topology"=>four ? "FOUR_LEG" : "THREE_LEG",
        "grid_voltage"=>pairs(v),"converter_voltage"=>pairs(v.+(.2+im*2pi*50*.004).*i),"current"=>pairs(i),
        "phase_R_ohm"=>.2,"phase_L_H"=>.004,"neutral_R_ohm"=>.1,"neutral_L_H"=>.002,
        "frequency_Hz"=>50.,"dc_voltage_V"=>750.,"dc_capacitance_F"=>300e-6,
        "p_dc_W"=>3*230*4+3*.2*4^2,"mean_converter_loss_W"=>0.,"p_available_W"=>5000.,
        "phase_current_rating_A"=>10.,"neutral_current_rating_A"=>10.,
        "capacitor_current_rating_A"=>1.,"dc_2omega_peak_rating_V"=>7.5,"modulation_utilization"=>.96)
end

@testset "Independent EMT circuit: energy and neutral inductance" begin
    for four in (false,true)
        p=IBREMT.parameters(emt_fixture(;four));x=(4.,-1.,four ? -2. : -3.,750.);g=(1.,0.,1.,0.)
        dx,power=IBREMT.rhs(p,.001,x,g,:switched)
        grad=(ntuple(k->p.l*x[k]+(four ? p.ln*sum(x[1:3]) : 0.),3)...,p.capacitance*x[4])
        @test sum(grad[k]*dx[k] for k in 1:4) ≈ power atol=1e-9
        four || @test abs(sum(dx[1:3]))<1e-9
    end
    c=emt_fixture(four=true)
    c["grid_voltage"]=fill([0.,0.],3);c["p_dc_W"]=0.
    p=IBREMT.parameters(c)
    dx,_=IBREMT.rhs(p,0.,(0.,0.,0.,750.),(0.,0.,0.,1.),:switched)
    @test collect(dx[1:3]) ≈ fill(-750/(.004+3*.002),3) atol=1e-9
    @test dx[4]==0.
    p=IBREMT.parameters(emt_fixture())
    d=7.5+0im;initial=IBREMT.initial_dc_voltage(p,d)
    center=initial^2-2p.vdc*real(d)
    average=sum(sqrt(center+2p.vdc*abs(d)*cos(2pi*k/4096)) for k in 0:4095)/4096
    @test average ≈ p.vdc atol=1e-9
    @test_throws ErrorException IBREMT.initial_dc_voltage(p,p.vdc+0im)
end

@testset "Independent EMT circuit: analytic balanced averaged orbit" begin
    for four in (false,true)
        r=IBREMT.simulate(emt_fixture(;four);cycles=2,discard_cycles=1,steps_per_carrier=32,mode=:averaged)
        @test r.metrics["fundamental_current_max_error_A"]<1e-6
        @test r.metrics["dc_2omega_error_V"]<1e-6
        @test r.metrics["capacitor_total_rms_A"]<1e-6
        @test r.metrics["energy_relative_residual"]<1e-10
        @test r.metrics["v_dc_mean_V"] ≈ 750. atol=1e-6
        @test r.metrics["p_grid_mean_W"] ≈ 2760. atol=1e-5
        @test r.metrics["all_engineering_checks_passed"]
    end
    c=emt_fixture();c["dc_capacitance_F"]=-1.
    @test_throws ErrorException IBREMT.parameters(c)
    @test_throws ArgumentError IBREMT.simulate(emt_fixture();mode=:unknown)
    @test_throws ArgumentError IBREMT.simulate(emt_fixture();cycles=2,discard_cycles=2)
end

@testset "Independent EMT circuit: nonlinear voltage reference" begin
    c=emt_fixture();a=cis(2pi/3)
    i=4 .* ComplexF64[1,a^2,a].+1.5.*[1,a,a^2]
    u=230 .* ComplexF64[1,a^2,a].+(.2+im*2pi*50*.004).*i
    c["current"]=[[real(z),imag(z)] for z in i]
    c["converter_voltage"]=[[real(z),imag(z)] for z in u]
    c["p_dc_W"]=real(sum(u.*conj.(i)))
    c["dc_energy_model"]="nonlinear"
    r=IBREMT.simulate(c;cycles=2,discard_cycles=1,steps_per_carrier=64,mode=:averaged)
    @test r.metrics["fundamental_current_max_error_A"]<1e-6
    @test r.metrics["dc_2omega_error_V"]<1e-7
    @test r.metrics["v_dc_mean_V"] ≈ 750. atol=1e-6
    @test r.metrics["energy_relative_residual"]<1e-9
end

@testset "Independent EMT circuit: three-wire common-mode projection" begin
    c=emt_fixture();offset=0.9+.4im
    for key in ("grid_voltage","converter_voltage")
        voltage=[complex(p[1],p[2])+offset for p in c[key]]
        c[key]=[[real(z),imag(z)] for z in voltage]
    end
    r=IBREMT.simulate(c;cycles=2,discard_cycles=1,steps_per_carrier=64,mode=:averaged)
    @test r.metrics["fundamental_current_max_error_A"]<1e-6
    @test r.metrics["neutral_total_rms_A"]<1e-8
    @test r.metrics["energy_relative_residual"]<1e-9
    @test r.metrics["engineering_checks"]["three_wire_kcl"]
end

@testset "Independent EMT circuit: declared peaks, voltage extrema and witnesses" begin
    c=emt_fixture()
    merge!(c,Dict("phase_peak_rating_A"=>6.,"grid_peak_rating_A"=>6.,
        "neutral_peak_rating_A"=>.1,"dc_voltage_min_rating_V"=>749.,"dc_voltage_max_rating_V"=>751.))
    r=IBREMT.simulate(c;cycles=2,discard_cycles=1,steps_per_carrier=64,mode=:averaged).metrics
    for name in ("phase_peak","grid_peak","neutral_peak","dc_voltage_min","dc_voltage_max")
        @test r["engineering_checks"][name]
    end
    for k in 1:3
        w=r["extrema_witnesses"]["phase_current"][k]
        @test abs(w["state"][k])==r["current_peak_A"][k]
        @test r["current_peak_A"][k] ≈ sqrt(2)*4 atol=1e-5
        @test .02<=w["time_s"]<=.04+1e-12
    end
    @test r["extrema_witnesses"]["dc_min"]["state"][4]==r["v_dc_min_V"]
    @test r["extrema_witnesses"]["dc_max"]["state"][4]==r["v_dc_max_V"]
    a=cis(2pi/3);i=4 .* ComplexF64[1,a^2,a].+1.5.*[1,a,a^2]
    u=230 .* ComplexF64[1,a^2,a].+(.2+im*2pi*50*.004).*i
    c["current"]=[[real(z),imag(z)] for z in i]
    c["converter_voltage"]=[[real(z),imag(z)] for z in u]
    c["p_dc_W"]=real(sum(u.*conj.(i)));c["dc_energy_model"]="nonlinear"
    r=IBREMT.simulate(c;cycles=2,discard_cycles=1,steps_per_carrier=64,mode=:averaged).metrics
    @test r["engineering_checks"]["phase_rms"]
    @test !r["engineering_checks"]["phase_peak"]
    @test !r["engineering_checks"]["grid_peak"]
    @test !r["engineering_checks"]["dc_voltage_min"]
    @test !r["engineering_checks"]["dc_voltage_max"]
end

# CSIRO 10 kVA LCL design (L1 4.336 mH, L2 1.4 mH, Cf 9.945 µF + Rd 3.49 Ω),
# with the analytic balanced steady state as the reference.
function lcl_fixture(;four=false,modulation="sinusoidal")
    a=cis(2pi/3);w=2pi*50;seq=ComplexF64[1,a^2,a]
    vg=230 .* seq;ig=14.49 .* seq
    vm=vg.+(.05+im*w*1.4e-3).*ig
    ich=vm./(3.49+1/(im*w*9.945e-6));ic=ig.+ich
    u=vm.+(.155+im*w*4.336e-3).*ic
    pairs(v)=[[real(z),imag(z)] for z in v]
    Dict{String,Any}("case_id"=>"csiro_lcl","topology"=>four ? "FOUR_LEG" : "THREE_LEG",
        "modulation"=>modulation,"filter_star"=>four ? "neutral" : "floating",
        "grid_voltage"=>pairs(vg),"converter_voltage"=>pairs(u),"current"=>pairs(ic),
        "grid_current"=>pairs(ig),"filter_voltage"=>pairs(vm),
        "phase_R_ohm"=>.155,"phase_L_H"=>4.336e-3,"neutral_R_ohm"=>.064,"neutral_L_H"=>1.8e-3,
        "grid_phase_R_ohm"=>.05,"grid_phase_L_H"=>1.4e-3,
        "filter_capacitance_F"=>9.945e-6,"filter_damping_R_ohm"=>3.49,
        "frequency_Hz"=>50.,"dc_voltage_V"=>850.,"dc_capacitance_F"=>four ? 220e-6 : 40e-6,
        "p_dc_W"=>real(sum(u.*conj.(ic))),"mean_converter_loss_W"=>0.,"p_available_W"=>10200.,
        "phase_current_rating_A"=>15.94,"neutral_current_rating_A"=>15.94,
        "grid_current_rating_A"=>15.94,"phase_peak_rating_A"=>25.,"grid_peak_rating_A"=>25.,
        "capacitor_current_rating_A"=>30.,"dc_2omega_peak_rating_V"=>20.,"modulation_utilization"=>.96)
end

@testset "Independent EMT circuit: LCL energy identity and star elimination" begin
    for four in (false,true)
        c=lcl_fixture(;four);c["grid_neutral_R_ohm"]=.02;c["grid_neutral_L_H"]=.5e-3
        p=IBREMT.parameters_lcl(c)
        x=(4.,-1.,four ? -2. : -3.,100.,-40.,four ? -30. : -60.,3.,-.5,four ? -1. : -2.5,850.)
        dx,power=IBREMT.rhs_lcl(p,.001,x,(1.,0.,1.,0.),:switched)
        S=sum(x[1:3]);G=sum(x[7:9])
        grad=(ntuple(k->p.l*x[k]+(four ? p.ln*S : 0.),3)...,ntuple(k->p.cf*x[3+k],3)...,
            ntuple(k->p.l2*x[6+k]+(four ? p.ln2*G : 0.),3)...,p.capacitance*x[10])
        @test sum(grad[k]*dx[k] for k in 1:10) ≈ power atol=1e-8
        if !four
            # Floating star: both arms and the bank stay zero-sequence free.
            @test abs(sum(dx[1:3]))<1e-9 && abs(sum(dx[4:6]))<1e-6 && abs(sum(dx[7:9]))<1e-9
        end
    end
    c=lcl_fixture();c["filter_star"]="neutral"
    @test_throws ErrorException IBREMT.parameters_lcl(c)
    c=lcl_fixture();c["filter_capacitance_F"]=0.
    @test_throws ErrorException IBREMT.parameters_lcl(c)
    c=lcl_fixture();c["modulation"]="third_harmonic"
    @test_throws ErrorException IBREMT.parameters(c)
end

@testset "Independent EMT circuit: analytic LCL averaged orbit" begin
    for four in (false,true)
        r=IBREMT.simulate(lcl_fixture(;four);switching_Hz=8000.,cycles=2,discard_cycles=1,
            steps_per_carrier=32,mode=:averaged).metrics
        @test r["filter"]=="LCL" && r["modulation"]=="sinusoidal"
        @test r["converter_fundamental_current_max_error_A"]<1e-5
        @test r["grid_fundamental_current_max_error_A"]<1e-5
        @test r["energy_relative_residual"]<1e-9
        @test r["p_grid_mean_W"] ≈ 3*230*14.49 rtol=1e-6
        @test r["grid_current_total_rms_A"] ≈ fill(14.49,3) rtol=1e-6
        @test r["dc_2omega_error_V"]<1e-6
        @test r["minimum_modulation_margin"]>0
        @test r["all_engineering_checks_passed"]
        four || @test r["grid_neutral_total_rms_A"]<1e-8
    end
end

@testset "Independent EMT circuit: sinusoidal PWM duties and switched LCL orbit" begin
    for four in (false,true)
        c=lcl_fixture(;four);p=IBREMT.parameters(c)
        d,margin=IBREMT.duties(p,.0013,(0.,0.,0.,850.),1/8000)
        r=collect(d[1:3]).-.5
        @test abs(sum(r))<1e-12                      # no injected common mode
        four && @test d[4]==.5
        @test margin ≈ .48-maximum(abs,r) atol=1e-12
        s=deepcopy(c);s["modulation"]="svm";ps=IBREMT.parameters(s)
        ds,ms=IBREMT.duties(ps,.0013,(0.,0.,0.,850.),1/8000)
        @test ms>2margin                             # SVM headroom exceeds SPWM's
        out=IBREMT.simulate(c;switching_Hz=8000.,cycles=3,discard_cycles=2,
            steps_per_carrier=32,mode=:switched).metrics
        @test out["converter_fundamental_current_max_error_A"]<.3
        @test out["grid_fundamental_current_max_error_A"]<.3
        @test out["energy_relative_residual"]<1e-6
        @test maximum(out["current_peak_A"])>maximum(out["grid_current_peak_A"])  # Cf absorbs ripple
        @test out["all_engineering_checks_passed"]
        four || @test out["engineering_checks"]["three_wire_kcl"]
    end
end

@testset "Independent EMT circuit: carrier filter-loss compensation" begin
    c=lcl_fixture();c["mean_converter_loss_W"]=50.;c["p_dc_W"]+=50.
    run(mode,case=c)=IBREMT.simulate(case;switching_Hz=8000.,cycles=4,discard_cycles=2,
        steps_per_carrier=32,mode).metrics
    averaged=run(:averaged);switched=run(:switched)
    ripple=IBREMT.filter_loss(c,switched)-IBREMT.filter_loss(c,averaged)
    @test ripple>0                                   # carrier current heats Rd and the arms
    drift(r)=r["window_final_state"][end]-r["window_initial_state"][end]
    compensated=run(:switched,merge(c,Dict("p_dc_W"=>c["p_dc_W"]+ripple)))
    @test drift(switched)<0
    @test abs(drift(compensated))<abs(drift(switched))/3
    @test abs(IBREMT.filter_loss(c,compensated)-IBREMT.filter_loss(c,averaged)-ripple)<=.05+.05ripple
    # Hand-computed loss of the averaged record.
    hand=.155*sum(abs2,averaged["current_total_rms_A"])+.05*sum(abs2,averaged["grid_current_total_rms_A"])+
        3.49*sum(abs2,averaged["filter_capacitor_total_rms_A"])
    @test IBREMT.filter_loss(c,averaged)≈hand
end

@testset "Independent EMT circuit: L-filter records keep SVM and their schema" begin
    c=emt_fixture()
    @test !IBREMT.is_lcl(c) && !IBREMT.parameters(c).sinus
    r=IBREMT.simulate(c;cycles=2,discard_cycles=1,steps_per_carrier=32,mode=:averaged).metrics
    @test !haskey(r,"filter") && !haskey(r,"grid_current_peak_A")
    c["modulation"]="sinusoidal"
    r=IBREMT.simulate(c;cycles=2,discard_cycles=1,steps_per_carrier=32,mode=:averaged).metrics
    @test r["fundamental_current_max_error_A"]<1e-6 && r["minimum_modulation_margin"]>0
end
