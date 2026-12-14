# Relaxed plant-backed fixed points. A steep volt-watt law on a resistive
# feeder gives a loop gain below -1: plain Picard oscillates with growing
# amplitude, while x⁺ = x + α(G(x) - x) with α near 1/(1-λ) contracts.

_relaxation_feeder(r) = parse_bmopf("""
{"bus":{
    "grid":{"terminal_names":["a","b","c","n"],"perfectly_grounded_terminals":["n"]},
    "poc": {"terminal_names":["a","b","c","n"],"perfectly_grounded_terminals":["n"],"v_min":[180.0,180.0,180.0],"v_max":[270.0,270.0,270.0]}},
 "voltage_source":{"vs":{"bus":"grid","terminal_map":["a","b","c"],"v_magnitude":[238.0,238.0,238.0],"v_angle":[0.0,-2.0944,2.0944]}},
 "linecode":{"lc":{"R_series_1_1":$r,"R_series_2_2":$r,"R_series_3_3":$r,"R_series_4_4":$r}},
 "line":{"l1":{"bus_from":"grid","bus_to":"poc","terminal_map_from":["a","b","c","n"],"terminal_map_to":["a","b","c","n"],"linecode":"lc","length":1.0}}}
"""; from_string=true)

@testset "Relaxed fixed points" begin
    @testset "recommended_relaxation uses alpha_max" begin
        screen = screen_fixed_point_gain(x -> -2.0 .* x .+ 3.0, [1.0]; step=1e-6)
        @test screen.alpha_max ≈ 2/3 atol=1e-8
        alpha = recommended_relaxation(screen)
        @test alpha ≈ 1/3 atol=1e-8
        # The real mode λ = -2 is removed in one relaxed step.
        relaxed = fixed_point_oracle(x -> -2.0 .* x .+ 3.0, [5.0];
            relaxation=alpha, max_iterations=5, atol=1e-10, rtol=0.0)
        @test relaxed.converged
        @test relaxed.final_state ≈ [1.0] atol=1e-8
        @test !fixed_point_oracle(x -> -2.0 .* x .+ 3.0, [5.0];
            max_iterations=5, atol=1e-10, rtol=0.0).converged
        @test recommended_relaxation(screen_fixed_point_gain(
            x -> 0.2 .* x, [1.0]; step=1e-6)) == 1.0
        @test_throws ArgumentError recommended_relaxation(
            screen_fixed_point_gain(x -> 1.5 .* x, [1.0]; step=1e-6))
    end

    inverter = AdvancedInverter(id="pv", bus="poc", phase_terminals=["a", "b", "c"],
        neutral="n", topology=:THREE_LEG, s_max=20e3, i_max=40.0, v_dc=700.0,
        c_dc=1.1e-3, r_filter=0.05, x_filter=0.15, m_max=0.96)
    volt_watt = PiecewiseLinearLaw([200.0, 240.0, 244.0, 260.0], [1.0, 1.0, 0.0, 0.0];
        smoothing_epsilon=0.05)
    flat = PiecewiseLinearLaw([200.0, 260.0], [0.0, 0.0]; smoothing_epsilon=0.05)
    controlled = ControlledDevice(inverter, SequenceController(
        AverageVoltageVoltVarWatt(volt_watt=volt_watt, volt_var=flat)))
    request = InverterControlRequest(p_available=15e3, p_rated=15e3, q_scale=0.0)
    net = _relaxation_feeder(0.3)
    options = ("max_iter" => 2000, "tol" => 1e-8)

    @testset "single device" begin
        plain = solve_inverter_control_network_fixed_point(net, controlled, request;
            max_iterations=10, solver_options=options)
        @test plain.smooth.solve.publishable
        @test !plain.converged && !plain.cycled
        # Growing alternation around the equilibrium: the Picard loop gain is < -1.
        steps = diff(plain.voltage_trajectory[1, :])
        @test all(steps[2:end] .* steps[1:end-1] .< 0)
        @test abs(steps[end]) > abs(steps[2])

        relaxed = solve_inverter_control_network_fixed_point(net, controlled, request;
            smooth_result=plain.smooth, relaxation=0.4, max_iterations=20,
            solver_options=options)
        @test relaxed.converged
        @test relaxed.solve.publishable
        @test relaxed.residual_voltage_inf_V < 1e-5
        # The relaxed iterate is the blend of the previous state and the map.
        @test size(relaxed.voltage_trajectory, 2) == relaxed.iterations + 1
        @test relaxed.plant.p_poc ≈ plain.smooth.plant.p_poc atol=1.0
        @test_throws ArgumentError solve_inverter_control_network_fixed_point(
            net, controlled, request; smooth_result=plain.smooth, relaxation=0.0)
        @test_throws ArgumentError solve_inverter_control_network_fixed_point(
            net, controlled, request; smooth_result=plain.smooth, relaxation=1.5)
    end

    @testset "fleet" begin
        fleet_net = deepcopy(net)
        fleet_net["ibr"] = Dict("pv" => Dict{String,Any}(
            "bus" => "poc", "terminal_map" => ["a", "b", "c", "n"],
            "topology" => "FOUR_LEG", "prime_mover" => "PV",
            "s_max" => fill(20e3, 3), "p_min" => zeros(3),
            "p_max" => fill(20e3, 3), "q_min" => zeros(3), "q_max" => zeros(3)))
        spec = ControlledInverterFleetSpec(Dict("pv" => controlled), Dict("pv" => request))
        plain = solve_controlled_inverter_fleet_network_fixed_point(fleet_net, spec;
            max_iterations=10, solver_options=options)
        @test plain.smooth.solve.publishable
        @test !plain.converged
        relaxed = solve_controlled_inverter_fleet_network_fixed_point(fleet_net, spec;
            smooth_result=plain.smooth, relaxation=0.4, max_iterations=20,
            solver_options=options)
        @test relaxed.converged
        @test relaxed.solve.publishable
        @test relaxed.residual_voltage_inf_V < 1e-5
    end
end
