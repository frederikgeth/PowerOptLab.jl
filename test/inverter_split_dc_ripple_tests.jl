# Independent time-domain oracle for the split-link 2ω bus ripple.
#
# An averaged switching model of a three-leg bridge on a split capacitor link,
# with the AC neutral tied to the midpoint and an open line-frequency source
# (constant DC current), is integrated over whole cycles. Each half-bridge
# duty d_k = (u_k + v_l)/(v_u + v_l) places the pole at the commanded
# phase-to-midpoint voltage u_k against the actual, moving rail voltages. The
# 2ω Fourier coefficient of the total bus voltage is then compared with the
# audit's `dc_voltage_ripple`. No package formula is used for the expected
# value.

function _split_bus_ripple_oracle(U, I; f, cu, cl, vdc, cycles=4, steps=20_000)
    ω = 2pi*f
    u(t) = [sqrt(2)*real(Uk*cis(ω*t)) for Uk in U]
    i(t) = [sqrt(2)*real(Ik*cis(ω*t)) for Ik in I]
    Is = real(sum(U .* conj.(I)))/vdc        # open source: mean power only
    function rhs(x, t)
        vu, vl = x; v = vu + vl
        d = (u(t) .+ vl) ./ v
        ip = sum(d .* i(t))                  # current drawn from the P rail
        J = sum(i(t))                        # neutral return into the midpoint
        icu = Is - ip                        # P node KCL
        icl = icu + J                        # midpoint KCL
        return [icu/cu, icl/cl]
    end
    T = 1/f; h = T/steps
    x = [vdc/2, vdc/2]
    ts = Float64[]; vs = Float64[]
    t = 0.0
    for _ in 1:cycles*steps
        k1 = rhs(x, t); k2 = rhs(x .+ h/2 .* k1, t + h/2)
        k3 = rhs(x .+ h/2 .* k2, t + h/2); k4 = rhs(x .+ h .* k3, t + h)
        x = x .+ h/6 .* (k1 .+ 2k2 .+ 2k3 .+ k4); t += h
        push!(ts, t); push!(vs, x[1] + x[2])
    end
    # Remove any linear drift of the mean, then take the 2ω coefficient over
    # the final whole cycle (peak phasor, e^{j2ωt} convention).
    last = (cycles-1)*steps+1:cycles*steps
    tt = ts[last]; vv = vs[last]
    slope = (vv[end] - vv[1])/(tt[end] - tt[1])
    vv = vv .- slope .* (tt .- tt[1])
    return 2*sum(vv .* cis.(-2ω .* tt))/length(tt)
end

@testset "Split-link 2ω bus ripple matches an averaged time-domain model" begin
    f = 50.0; vdc = 800.0
    a = cis(2pi/3)
    U = ComplexF64[230, 230*a^2, 230*a]
    for (label, I, cu, cl) in (
            ("single-phase load, equal banks", ComplexF64[20, 0, 0], 1e-3, 1e-3),
            ("zero-sequence current", ComplexF64[10, 10, 10], 1e-3, 1e-3),
            ("mixed unbalance, unequal banks", ComplexF64[15, 5*a^2, 2*a*cis(0.3)], 1.2e-3, 0.9e-3))
        inv = AdvancedInverter(; id="i", bus="poc", phase_terminals=["a","b","c"],
            neutral="n", topology=:SPLIT_DC, s_max=50e3, v_dc=vdc, c_dc=1e-3,
            c_dc_upper=cu, c_dc_lower=cl, m_max=1.0, dv2_max=1e3, f=f)
        report = inverter_physical_feasibility(inv; converter_voltage=U,
            converter_current=I, grid_voltage=U)
        check = only(c for c in report.checks if c.name == "dc_voltage_ripple")
        oracle = abs(_split_bus_ripple_oracle(U, I; f, cu, cl, vdc))
        # Same-phasor prediction without the midpoint term, for scale.
        ceq = cu*cl/(cu + cl)
        without_midpoint = abs(sum(U .* I))/(2*2pi*f*ceq*vdc)
        @testset "$label" begin
            # The model is first order in the ripple; the averaged simulation
            # keeps every product. 2 % covers that second-order remainder here
            # (|D|/Vdc is below 1 %).
            @test check.value ≈ oracle rtol=0.02
            if label == "zero-sequence current"
                # ΣU·I cancels for balanced voltage and pure I0, but the bus
                # still ripples because the midpoint oscillates.
                @test without_midpoint < 1e-9
                @test oracle > 0.1
            end
        end
    end
end
