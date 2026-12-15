# Regressions for the December 2026 IBR review: deadband zero of the smooth
# worst-phase Volt-var law, the declared rated basis, and the fixed-point
# acceptance test under relaxation.

_deadband_phases(v) = ComplexF64[v, v*cis(-2pi/3), v*cis(2pi/3)]

@testset "Worst-phase smooth Volt-var is zero in the deadband" begin
    # AS/NZS 4777.2 Australia A shape: 207/220/240/258 V -> +0.44/0/0/-0.60.
    volt_var = PiecewiseLinearLaw([207.0, 220.0, 240.0, 258.0],
                                  [0.44, 0.0, 0.0, -0.60]; smoothing_epsilon=0.05)
    request = InverterControlRequest(p_available=1000.0, p_rated=6000.0, q_scale=6000.0)
    ratings = InverterControlRatings(s_max=6000.0)
    measurement = InverterControlMeasurement(_deadband_phases(230.0))
    for conflict in (:dominant, :net, :low_voltage, :high_voltage)
        controller = SequenceController(
            WorstPhaseVoltVarWatt(volt_var=volt_var, conflict_policy=conflict);
            limiter=CommonScaleLimiter(pq_priority=:var))
        smooth = evaluate_smooth(controller, measurement, request, ratings)
        exact = evaluate_exact(controller, measurement, request, ratings)
        # Expected zero from the curve definition; 1 µvar absolute.
        @test abs(exact.q_request) <= 1e-6
        @test abs(smooth.q_request) <= 1e-6
    end
    # An unbalanced conflict: the smooth law stays within the PWL smoothing
    # error of the exact law (0.05 V width on slopes of at most 0.6/18 per V,
    # times q_scale, gives well under 1 var).
    conflict_point = InverterControlMeasurement(
        ComplexF64[210, 250*cis(-2pi/3), 230*cis(2pi/3)])
    for conflict in (:dominant, :net, :low_voltage, :high_voltage)
        controller = SequenceController(
            WorstPhaseVoltVarWatt(volt_var=volt_var, conflict_policy=conflict);
            limiter=CommonScaleLimiter(pq_priority=:var))
        smooth = evaluate_smooth(controller, conflict_point, request, ratings)
        exact = evaluate_exact(controller, conflict_point, request, ratings)
        @test abs(smooth.q_request - exact.q_request) <= 1.0  # var
    end
    # A curve without a deadband crosses zero inside a segment. The branch
    # split puts a kink there, so the smooth law carries the ordinary softplus
    # corner error of at most slope*ε*ln2 per branch, in curve units, instead
    # of the selector's ε_c/2 offset (30 var here).
    no_deadband = PiecewiseLinearLaw([207.0, 258.0], [0.44, -0.60]; smoothing_epsilon=0.05)
    slope = 1.04/51.0
    crossing = 207.0 + 51.0*0.44/1.04
    corner_bound = 2*request.q_scale*slope*0.05*log(2)  # var, two branches
    for conflict in (:dominant, :net, :low_voltage, :high_voltage)
        controller = SequenceController(
            WorstPhaseVoltVarWatt(volt_var=no_deadband, conflict_policy=conflict))
        at_crossing = evaluate_smooth(controller,
            InverterControlMeasurement(_deadband_phases(crossing)), request, ratings)
        @test abs(at_crossing.q_request) <= corner_bound
    end
end

@testset "Rated Volt-watt basis needs a declared p_rated" begin
    volt_watt = PiecewiseLinearLaw([253.0, 260.0], [1.0, 0.2]; smoothing_epsilon=0.05)
    controller = SequenceController(
        WorstPhaseVoltVarWatt(volt_watt=volt_watt, volt_watt_basis=:rated))
    ratings = InverterControlRatings(s_max=6000.0)
    measurement = InverterControlMeasurement(_deadband_phases(258.0))
    undeclared = InverterControlRequest(p_available=1000.0, q_scale=6000.0)
    @test !undeclared.p_rated_declared
    @test_throws ArgumentError evaluate_exact(controller, measurement, undeclared, ratings)
    declared = InverterControlRequest(p_available=1000.0, p_rated=6000.0, q_scale=6000.0)
    # Rated ceiling 6000*(1 - 0.8*5/7) = 2571 W exceeds the 1000 W available.
    @test evaluate_exact(controller, measurement, declared, ratings).p_request ≈ 1000.0 atol=1e-6
    available = SequenceController(
        WorstPhaseVoltVarWatt(volt_watt=volt_watt, volt_watt_basis=:available))
    # The available basis needs no rating: 1000*(1 - 0.8*5/7) W.
    @test evaluate_exact(available, measurement, undeclared, ratings).p_request ≈
        1000.0*(1 - 0.8*5/7) atol=1e-6
end

@testset "Relaxed fixed-point oracle tests the unrelaxed defect" begin
    # Contraction x -> 0.5x + 1 with fixed point 2. With relaxation 0.01 the
    # relaxed step is 1 % of the defect, so a step test would accept early.
    result = fixed_point_oracle(x -> 0.5 .* x .+ 1.0, [0.0];
                                relaxation=0.01, atol=1e-6, rtol=0.0,
                                max_iterations=20_000)
    @test result.converged
    @test abs(result.final_state[1] - 2.0) <= 2.0*1e-6 + 1e-12
end
