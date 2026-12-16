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
    @testset "modulation keyword without a carrier audit" begin
        ideal = solve_advanced_inverter(_hull_grid(), AdvancedInverter(; common..., modulation=:svm);
                                        solver_options=("tol"=>1e-9,))
        # Sinusoidal modulation is the default.
        sinus = solve_advanced_inverter(_hull_grid(), AdvancedInverter(; common...);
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
            inv = AdvancedInverter(; common..., topology)
            for (scale, sign) in ((0.99, 1), (1.01, -1))
                U = scale*spwm_limit .* ComplexF64[1, a^2, a]
                rail = continuous_rail_margin(inv, U)
                # Closed form: Vdc/2 - √2|U|, in volts.
                @test rail.lower_V ≈ fraction*vdc - sqrt(2)*scale*spwm_limit atol=1e-5
                @test sign*rail.lower_V > 0
            end
        end
        # With SVM a three-leg bridge only sees line-to-line rows.
        U = 1.01*spwm_limit .* ComplexF64[1, a^2, a]
        @test continuous_rail_margin(AdvancedInverter(; common..., modulation=:svm), U).lower_V > 0
    end
    @testset "three-wire pole reference excludes network zero sequence" begin
        a = cis(2pi/3)
        inv = AdvancedInverter(; common..., neutral=nothing)
        U = 0.9*spwm_limit .* ComplexF64[1, a^2, a]
        shifted = U .+ 40.0*cis(0.3)
        @test continuous_rail_margin(inv, shifted).lower_V ≈
              continuous_rail_margin(inv, U).lower_V atol=1e-6
        # A four-leg bridge drives its zero sequence, so it uses headroom.
        four = AdvancedInverter(; common..., topology=:FOUR_LEG)
        @test continuous_rail_margin(four, shifted).lower_V <
              continuous_rail_margin(four, U).lower_V - 1
    end
    @testset "nonlinear DC energy rails follow the sinusoidal hull" begin
        a = cis(2pi/3)
        inv = AdvancedInverter(; common..., dc_energy_model=:nonlinear)
        svm = AdvancedInverter(; common..., dc_energy_model=:nonlinear, modulation=:svm)
        U = 0.99*spwm_limit .* ComplexF64[1, a^2, a]
        I0 = zeros(ComplexF64, 3)
        for (device, expected) in ((inv, 0.5vdc - sqrt(2)*0.99spwm_limit),
                                   (svm, vdc - sqrt(6)*0.99spwm_limit))
            energy = dc_link_energy_diagnostics(device; converter_voltage=U,
                                                converter_current=I0)
            r = PowerOptLab._dc_energy_rail_margin(device, U, energy)
            @test r.lower_V ≈ expected atol=1e-4
            @test r.upper_V ≈ expected atol=1e-4
        end
    end
    @testset "modulation validation" begin
        @test_throws ArgumentError PowerOptLab.validate_device(
            AdvancedInverter(; common..., modulation=:third_harmonic))
        @test_throws ArgumentError PowerOptLab.validate_device(
            AdvancedInverter(; common..., pwm_strategy=:CENTERED, f_sw=8e3))
        @test_throws ArgumentError PowerOptLab.validate_device(
            AdvancedInverter(; common..., pwm_strategy=:SPWM, f_sw=8e3, modulation=:svm))
        @test_throws ArgumentError PowerOptLab.validate_device(
            AdvancedInverter(; common..., topology=:SPLIT_DC, modulation=:svm,
                             c_dc=nothing, c_dc_upper=4e-3, c_dc_lower=4e-3))
        @test PowerOptLab.validate_device(
            AdvancedInverter(; common..., pwm_strategy=:CENTERED, f_sw=8e3, modulation=:svm,
                             i_cap_max=30.0)) === nothing
    end
end
