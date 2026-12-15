# The NLP switching hull must match the modulation the carrier audit checks.
# Sinusoidal PWM has no common-mode injection, so a balanced three-leg bridge
# reaches |U| = m·Vdc/(2√2) phase RMS, not the ideal-hull m·Vdc/√6.

_hull_grid() = PowerOptLab.parse_bmopf("""
{"bus":{"poc":{"terminal_names":["a","b","c","n"],
 "perfectly_grounded_terminals":["n"],"v_min":[180,180,180],"v_max":[280,280,280]}},
 "voltage_source":{"vs":{"bus":"poc","terminal_map":["a","b","c"],
 "v_magnitude":[230,230,230],"v_angle":[0,-2.0943951023931953,2.0943951023931953]}}}
"""; from_string=true)

@testset "Sinusoidal-PWM modulation hull" begin
    vdc = 645.0
    common = (id="pv", bus="poc", phase_terminals=["a","b","c"], neutral="n",
              topology=:THREE_LEG, s_max=10e3, v_dc=vdc, c_dc=2e-3,
              r_filter=0.05, x_filter=0.5)
    # Closed-form balanced limits (phase RMS, m_max = 1).
    spwm_limit = vdc/(2sqrt(2))      # 228.0 V
    ideal_limit = vdc/sqrt(6)        # 263.3 V
    @testset "standalone SPWM solve is publishable on the SPWM hull" begin
        inv = AdvancedInverter(; common..., pwm_strategy=:SPWM, f_sw=10e3, i_cap_max=30.0)
        r = solve_advanced_inverter(_hull_grid(), inv; solver_options=("tol"=>1e-9,))
        @test PowerOptLab.solve_status(r).publishable
        # 1 mV above the closed-form limit absorbs solver tolerance.
        @test maximum(r.v_int_mag) <= spwm_limit + 1e-3
        @test r.pwm_modulation_margin >= -1e-6
    end
    @testset "explicit hull flag without a carrier audit" begin
        ideal = solve_advanced_inverter(_hull_grid(), AdvancedInverter(; common...);
                                        solver_options=("tol"=>1e-9,))
        sinus = solve_advanced_inverter(_hull_grid(),
            AdvancedInverter(; common..., sinusoidal_modulation_hull=true);
            solver_options=("tol"=>1e-9,))
        @test PowerOptLab.solve_status(ideal).publishable
        @test PowerOptLab.solve_status(sinus).publishable
        # The 230 V grid needs more than the SPWM limit at full export, so
        # the SPWM hull binds and costs export; the ideal hull does not bind.
        @test maximum(ideal.v_int_mag) > spwm_limit
        @test maximum(ideal.v_int_mag) <= ideal_limit + 1e-3
        @test maximum(sinus.v_int_mag) <= spwm_limit + 1e-3
        @test sinus.p_poc < ideal.p_poc
    end
    @testset "continuous rail margin uses half the rail per phase" begin
        a = cis(2pi/3)
        for (topology, fraction) in ((:THREE_LEG, 0.5), (:FOUR_LEG, 0.5))
            inv = AdvancedInverter(; common..., topology, sinusoidal_modulation_hull=true)
            for (scale, sign) in ((0.99, 1), (1.01, -1))
                U = scale*spwm_limit .* ComplexF64[1, a^2, a]
                rail = continuous_rail_margin(inv, U)
                # Closed form: Vdc/2 - √2|U|, in volts.
                @test rail.lower_V ≈ fraction*vdc - sqrt(2)*scale*spwm_limit atol=1e-5
                @test sign*rail.lower_V > 0
            end
        end
        # Without the flag a three-leg bridge only sees line-to-line rows.
        U = 1.01*spwm_limit .* ComplexF64[1, a^2, a]
        @test continuous_rail_margin(AdvancedInverter(; common...), U).lower_V > 0
    end
    @test_throws ArgumentError solve_advanced_inverter(_hull_grid(),
        AdvancedInverter(; common..., sinusoidal_modulation_hull=true,
                         dc_energy_model=:nonlinear))
end
