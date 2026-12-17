using LinearAlgebra, Random

# CSIRO residential three-phase design (topology A: three-leg, three-wire,
# floating-star LCL; topology C: four-leg with a neutral inductor).
const _CSIRO_W = 2pi*50
const _CSIRO_COMMON = (bus="poc", phase_terminals=["a","b","c"], s_max=10e3,
    i_max=15.94, v_dc=850., v_dc_min=800., v_dc_max=900., f_sw=8e3,
    m_max=1-2*0.7e-6*8e3, pwm_strategy=:SPWM, pwm_current_envelope=true,
    i_cap_max=13., r_filter=0.155, x_filter=_CSIRO_W*4.336e-3,
    r_filter_grid=0.05, x_filter_grid=_CSIRO_W*1.4e-3,
    c_filter_mid=9.945e-6, r_filter_damping=3.49)
_csiro_a(; kwargs...) = AdvancedInverter(; id="a", _CSIRO_COMMON..., topology=:THREE_LEG,
    neutral=nothing, c_dc=40e-6, c_filter_star=:floating, kwargs...)
_csiro_c(; kwargs...) = AdvancedInverter(; id="c", _CSIRO_COMMON..., topology=:FOUR_LEG,
    neutral="n", c_dc=220e-6, In_max=15.94, r_filter_neutral=0.064,
    x_filter_neutral=_CSIRO_W*1.8e-3, kwargs...)

# Independent frozen-carrier reference for a three-wire floating-star LCL. With
# identical phases and no zero-sequence path, each phase is a single-phase LCL
# driven by its zero-sequence-free, mean-free pole voltage. Exact discretisation
# between the centred gate edges (each segment subdivided for peak sampling);
# periodic closure solves the initial state.
function _lcl_frozen_carrier(inv, duties, vdc; substeps=64)
    l1 = inv.x_filter/(2pi*inv.f); l2 = inv.x_filter_grid/(2pi*inv.f)
    r1, r2, rd, c = inv.r_filter, inv.r_filter_grid, inv.r_filter_damping, inv.c_filter_mid
    A = [-(r1+rd)/l1 rd/l1 -1/l1; rd/l2 -(r2+rd)/l2 1/l2; 1/c -1/c 0.]
    B = [1/l1, 0., 0.]
    T = 1/inv.f_sw
    edges = sort!(unique!([0.; T; [T*(1-d)/2 for d in duties]; [T*(1+d)/2 for d in duties]]))
    steps = Tuple{Float64,Vector{Float64}}[]
    for (left, right) in zip(edges[1:end-1], edges[2:end])
        right > left || continue
        mid = (left+right)/2
        gate = [abs(mid-T/2) <= T*d/2 ? 1. : 0. for d in duties]
        pole = vdc .* (gate .- duties); pole .-= sum(pole)/3
        for _ in 1:substeps
            push!(steps, ((right-left)/substeps, pole))
        end
    end
    maps = map(steps) do (h, _)
        E = exp([A B; zeros(1, 4)]*h); (E[1:3, 1:3], E[1:3, 4])
    end
    conv = zeros(3); convrms = zeros(3); grid = zeros(3); gridrms = zeros(3)
    for k in 1:3
        M = Matrix{Float64}(I, 3, 3); w = zeros(3)
        for ((Phi, Gam), (_, pole)) in zip(maps, steps)
            w = Phi*w + Gam*pole[k]; M = Phi*M
        end
        x = (I - M)\w
        for ((Phi, Gam), (h, pole)) in zip(maps, steps)
            y = Phi*x + Gam*pole[k]
            # Trapezoidal mean square; peaks at the subdivision points.
            convrms[k] += h*(x[1]^2+y[1]^2)/(2T); gridrms[k] += h*(x[2]^2+y[2]^2)/(2T)
            x = y
            conv[k] = max(conv[k], abs(x[1])); grid[k] = max(grid[k], abs(x[2]))
        end
    end
    (conv_peak=conv, conv_rms=sqrt.(convrms), grid_peak=grid, grid_rms=sqrt.(gridrms))
end

@testset "LCL carrier envelope: CSIRO three-leg encloses frozen-carrier waveforms" begin
    inv = _csiro_a()
    e = PowerOptLab._inverter_current_envelope(inv)
    @test all(e.grid_peak .< e.phase_peak./4)
    @test all(e.grid_rms .< e.converter_rms./4)
    rng = MersenneTwister(4777)
    worst = zeros(4)
    half = inv.m_max/2
    duties_set = [[.5, .5, .5], [.5+half, .5-half, .5], [.5+half, .5-half/2, .5-half/2]]
    append!(duties_set, [.5 .+ half.*(2rand(rng, 3) .- 1) for _ in 1:60])
    for duties in duties_set
        s = _lcl_frozen_carrier(inv, duties, inv.v_dc_max)
        @test all(s.conv_peak .<= e.phase_peak .+ 1e-9)
        @test all(s.conv_rms .<= e.converter_rms .+ 1e-9)
        @test all(s.grid_peak .<= e.grid_peak .+ 1e-9)
        @test all(s.grid_rms .<= e.grid_rms .+ 1e-9)
        worst .= max.(worst, [maximum(s.conv_peak)/maximum(e.phase_peak),
            maximum(s.conv_rms)/maximum(e.converter_rms),
            maximum(s.grid_peak)/maximum(e.grid_peak), maximum(s.grid_rms)/maximum(e.grid_rms)])
    end
    # Conservative but not vacuous: the converter peak bound is within 25 %.
    @test worst[1] > .75
    @test all(worst .> .3)
    # The 25 A module carries 1.1 pu with the carrier peak at the 900 V ceiling.
    @test sqrt(2)*15.94 + maximum(e.phase_peak) < 25.
end

@testset "LCL carrier envelope: lossless enclosure covers sampled event maxima" begin
    lossless = AdvancedInverter(; id="l", _CSIRO_COMMON..., topology=:THREE_LEG,
        neutral=nothing, c_dc=40e-6, r_filter=0., r_filter_grid=0., c_filter_mid=0.,
        r_filter_damping=0., x_filter_grid=0.)
    lcl = _csiro_a(c_filter_star=:neutral)
    bound = PowerOptLab._lossless_carrier_extremes(lcl)
    g = PowerOptLab._switching_envelope_geometry(lossless)
    T = 1/lossless.f_sw; half = lossless.m_max/2
    rng = MersenneTwister(1547)
    for _ in 1:2000
        d = .5 .+ half.*(2rand(rng, 3) .- 1)
        r = PowerOptLab._carrier_event_ripple(d, 1., zeros(3), g, T, 1.)
        @test all(r.phase_peak .<= bound.phase_peak .+ 1e-9)
        @test all(r.phase_rms .<= bound.phase_rms .+ 1e-9)
    end
end

@testset "LCL carrier envelope: four-leg bounds and L-filter grid identity" begin
    c = PowerOptLab._inverter_current_envelope(_csiro_c())
    a = PowerOptLab._inverter_current_envelope(_csiro_a())
    @test maximum(c.phase_peak) > maximum(a.phase_peak)
    @test c.neutral_peak > maximum(c.phase_peak)
    @test all(c.grid_peak .< c.phase_peak./4)
    # An L filter has one arm: grid and converter bounds coincide.
    lonly = AdvancedInverter(; id="l", bus="poc", phase_terminals=["a","b","c"], neutral=nothing,
        topology=:THREE_LEG, s_max=10e3, i_max=15.94, v_dc=850., v_dc_max=900., c_dc=40e-6,
        f_sw=8e3, pwm_strategy=:SPWM, pwm_current_envelope=true, i_cap_max=13.,
        r_filter=.155, x_filter=.155*(_CSIRO_W*4.336e-3/.155))
    l = PowerOptLab._inverter_current_envelope(lonly)
    @test l.grid_peak == l.phase_peak
    @test l.grid_rms == l.converter_rms
end

@testset "Floating-star LCL bank: no zero-sequence path, native three-wire solve" begin
    Y = PowerOptLab._mid_filter_matrix(_csiro_a(), 3)
    @test maximum(abs, sum(Y; dims=2)) < 1e-12
    @test maximum(abs, sum(Y; dims=1)) < 1e-12
    @test_throws ArgumentError validate_device(_csiro_c(c_filter_star=:floating))
    @test_throws ArgumentError validate_device(_csiro_a(c_filter_star=:delta))
    r = solve_advanced_inverter(inv_grid3_bal(), _csiro_a(pwm_strategy=:NONE,
        pwm_current_envelope=false, v_dc_min=nothing, v_dc_max=nothing);
        per_unit=true, s_base=1e4)
    @test solve_status(r).publishable
    @test physical_feasibility(r).passed
    @test r.i_neutral < 1e-6
    @test r.p_poc > 9000.
end
