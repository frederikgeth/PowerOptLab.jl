# Opt-in publication gate on the exact-vs-smooth controller current residual.
@testset "Exact-smooth current residual gate" begin
    inverter = AdvancedInverter(id="gate", bus="poc", phase_terminals=["a", "b", "c"],
        neutral="n", topology=:THREE_LEG, s_max=20e3, i_max=40.0, v_dc=700.0,
        c_dc=1.1e-3, r_filter=0.05, x_filter=0.15, m_max=0.96)
    # Wide smoothing near a breakpoint makes the smooth law differ from the
    # exact law by a measurable current.
    volt_var = PiecewiseLinearLaw([200.0, 228.0, 232.0, 260.0], [0.4, 0.0, 0.0, -0.4];
        smoothing_epsilon=2.0)
    controlled = ControlledDevice(inverter, SequenceController(
        AverageVoltageVoltVarWatt(volt_var=volt_var)))
    request = InverterControlRequest(p_available=5e3, p_rated=5e3, q_scale=10e3)
    net = inv_grid3_bal(231.0)
    ungated = solve_controlled_inverter(net, controlled, request)
    @test solve_status(ungated).publishable
    residual = ungated.exact_smooth_current_residual
    @test residual > 1e-3
    @test !any(c.name == "exact_smooth_current_residual"
               for c in physical_feasibility(ungated).checks)

    loose = solve_controlled_inverter(net, controlled, request;
        exact_smooth_current_tolerance=2residual)
    @test solve_status(loose).publishable
    row = only(c for c in physical_feasibility(loose).checks
               if c.name == "exact_smooth_current_residual")
    @test row.passed
    @test row.value ≈ residual rtol=1e-4

    tight = solve_controlled_inverter(net, controlled, request;
        exact_smooth_current_tolerance=residual/2)
    @test !solve_status(tight).publishable
    @test tight.termination_status == ungated.termination_status
    @test "exact_smooth_current_residual" in
          solve_diagnostics(tight).physical_failed_checks

    @test_throws ArgumentError solve_controlled_inverter(net, controlled, request;
        exact_smooth_current_tolerance=-1.0)

    fleet_net = deepcopy(net)
    fleet_net["ibr"] = Dict("gate" => Dict{String,Any}(
        "bus" => "poc", "terminal_map" => ["a", "b", "c", "n"],
        "topology" => "FOUR_LEG", "prime_mover" => "PV",
        "s_max" => fill(20e3, 3), "p_min" => zeros(3),
        "p_max" => fill(20e3, 3), "q_min" => zeros(3), "q_max" => zeros(3)))
    spec = ControlledInverterFleetSpec(Dict("gate" => controlled), Dict("gate" => request))
    fleet = solve_controlled_inverter_fleet(fleet_net, spec)
    @test solve_status(fleet).publishable
    fleet_residual = fleet.devices["gate"].exact_smooth_current_residual
    gated = solve_controlled_inverter_fleet(fleet_net, spec;
        exact_smooth_current_tolerance=fleet_residual/2)
    @test !solve_status(gated).publishable
    @test !solve_status(gated.devices["gate"]).publishable
    @test solve_status(solve_controlled_inverter_fleet(fleet_net, spec;
        exact_smooth_current_tolerance=2fleet_residual)).publishable
end
