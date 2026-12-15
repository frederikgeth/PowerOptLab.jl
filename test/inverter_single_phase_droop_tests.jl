# Single-phase modulation on a finite DC capacitor: the bus droops at 2ω, so the
# scalar RMS cap m·V_dc/√2 overstates the bridge's voltage reach.

# Independent oracle: integrate the linearized capacitor balance
# C·V_dc·dv/dt = P - u(t)i(t) over one cycle on a dense grid, then take the
# worst instantaneous headroom s·m·v(t) - |u(t)|.
function _droop_oracle_headroom(inv, u, i; n=20000)
    w = 2pi * inv.f
    theta = range(0, 2pi; length=n + 1)[1:n]
    ut = [sqrt(2) * real(u * cis(t)) for t in theta]
    it = [sqrt(2) * real(i * cis(t)) for t in theta]
    p = ut .* it
    deficit = sum(p)/n .- p
    # Trapezoidal running integral of dθ/ω, then remove the cycle mean.
    h = 2pi / n
    v = zeros(n)
    for k in 2:n
        v[k] = v[k-1] + h / w * (deficit[k-1] + deficit[k]) / 2 / (inv.c_dc * inv.v_dc)
    end
    v .+= inv.v_dc - sum(v)/n
    s = inv.single_phase_bridge === :half_bridge ? 0.5 : 1.0
    minimum(s * inv.modulation_max .* v .- abs.(ut))
end

@testset "Single-phase modulation cap includes 2ω DC-bus droop" begin
    common = (bus="poc", s_max=5000.0, r_filter=0.2, x_filter=0.5,
              modulation_max=1.0, v_dc=335.0)
    stiff = solve_advanced_inverter(inv_grid(), AdvancedInverter(; id="i", common...))
    @test solve_status(stiff).publishable

    # Audit formula against the time-domain oracle at a point near the cap.
    inv = AdvancedInverter(; id="i", c_dc=5e-4, common...)
    for (u, i) in ((236.0 + 0im, 21.0 + 0im), (230.0cis(0.1), 20.0cis(-0.6)),
                   (200.0cis(-0.2), 15.0cis(0.9)))
        report = inverter_physical_feasibility(inv; converter_voltage=[u],
            converter_current=[i], grid_voltage=[u])
        check = only(c for c in report.checks if c.name == "single_phase_dc_droop_modulation")
        @test check.value ≈ _droop_oracle_headroom(inv, u, i) atol=0.02
    end
    # The stiff cap admits 236 V RMS at 21 A; the drooping bus does not.
    report = inverter_physical_feasibility(inv; converter_voltage=[236.0 + 0im],
        converter_current=[21.0 + 0im], grid_voltage=[236.0 + 0im])
    @test "single_phase_dc_droop_modulation" in [c.name for c in report.checks if !c.passed]
    @test _droop_oracle_headroom(inv, 236.0 + 0im, 21.0 + 0im) < -1.0

    # Without c_dc the bus is stiff: no droop row, unchanged dispatch.
    @test !any(c.name == "single_phase_dc_droop_modulation"
               for c in physical_feasibility(stiff).checks)

    # A finite capacitor curtails export and the full-cycle audit closes.
    previous = stiff.p_poc
    for c_dc in (1e-3, 5e-4, 3e-4)
        r = solve_advanced_inverter(inv_grid(), AdvancedInverter(; id="i", c_dc=c_dc, common...))
        @test solve_status(r).publishable
        @test physical_feasibility(r).passed
        droop = only(c for c in physical_feasibility(r).checks
                     if c.name == "single_phase_dc_droop_modulation")
        @test droop.value >= -droop.tolerance
        @test r.p_poc <= previous + 1e-3
        previous = r.p_poc
    end
    @test previous < stiff.p_poc - 1000.0

    # The half-bridge rail is half the bus: the same droop applies at s = 1/2.
    half = AdvancedInverter(; id="i", common..., v_dc=670.0, c_dc=1e-3,
                            single_phase_bridge=:half_bridge)
    report = inverter_physical_feasibility(half; converter_voltage=[230.0 + 0im],
        converter_current=[20.0 + 0im], grid_voltage=[230.0 + 0im])
    check = only(c for c in report.checks if c.name == "single_phase_dc_droop_modulation")
    @test check.value ≈ _droop_oracle_headroom(half, 230.0 + 0im, 20.0 + 0im) atol=0.02
end
