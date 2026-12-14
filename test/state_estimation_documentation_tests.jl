# Numbers quoted in docs/src/estimation/observability.md and
# docs/src/estimation/current_magnitude.md, asserted at the precision the pages
# print them. A change that moves a quoted number must update the page too.

using Test
using LinearAlgebra
using PowerOptLab
using BMOPFTools: parse_bmopf, solve_pf

module SEDocNumbers
using PowerOptLab
using BMOPFTools: parse_bmopf

two_section(r=0.5) = parse_bmopf("""
{"bus":{"src":{"terminal_names":["1"]},"b":{"terminal_names":["1"]},"c":{"terminal_names":["1"]}},
 "voltage_source":{"s":{"bus":"src","terminal_map":["1"],"v_magnitude":[230.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":$r}},
 "line":{"l1":{"bus_from":"src","bus_to":"b","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0},
         "l2":{"bus_from":"b","bus_to":"c","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}}}
"""; from_string=true)

one_section() = parse_bmopf("""
{"bus":{"src":{"terminal_names":["1"]},"b":{"terminal_names":["1"]}},
 "voltage_source":{"s":{"bus":"src","terminal_map":["1"],"v_magnitude":[230.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":0.5}},
 "line":{"l":{"bus_from":"src","bus_to":"b","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}}}
"""; from_string=true)

four_wire(ground) = parse_bmopf("""
{"bus":{"src":{"terminal_names":["1","n"]$(ground ? ",\"perfectly_grounded_terminals\":[\"n\"]" : "")},
    "bus1":{"terminal_names":["1","n"]},
    "bus2":{"terminal_names":["1","n"]}},
 "voltage_source":{"vs":{"bus":"src","terminal_map":["1"],"v_magnitude":[1000.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":0.5,"R_series_2_2":0.5}},
 "line":{"l1":{"bus_from":"src","bus_to":"bus1","terminal_map_from":["1","n"],"terminal_map_to":["1","n"],"linecode":"lc","length":1.0},
         "l2":{"bus_from":"bus1","bus_to":"bus2","terminal_map_from":["1","n"],"terminal_map_to":["1","n"],"linecode":"lc","length":1.0}}}
"""; from_string=true)

const VB = 211.58 + 7.79im
const VC = 204.90 + 10.90im
state() = [real(VB), real(VC), imag(VB), imag(VC)]
meter(kind, bus, value; sigma=0.1) =
    Measurement(kind=kind, bus=bus, reference=nothing, value=value, sigma=sigma)
rectangular() = [meter(:vr, "b", real(VB)), meter(:vi, "b", imag(VB)),
                 meter(:vr, "c", real(VC)), meter(:vi, "c", imag(VC))]

function diagnose(ms; zero_injection=String[])
    s = compile_state_estimator(two_section(), ms; zero_injection)
    p = SEParameters(s, ms)
    s, p, observability_diagnostics(s, p, state())
end

# |V_b| and |I_l| with sigma 0.01 at the state produced by line current `Ic`.
function magnitude_pair(Ic)
    V = 230.0 - 0.5 * Ic
    ms = Any[Measurement(kind=:vmag, bus="b", reference=nothing, value=abs(V), sigma=0.01),
             BranchMeasurement(kind=:imag, line="l", side=:from, terminal="1",
                               value=abs(Ic), sigma=0.01)]
    s = compile_state_estimator(one_section(), ms)
    s, SEParameters(s, ms), [real(V), imag(V)]
end
end

using .SEDocNumbers: two_section, one_section, four_wire, VB, VC, state, meter,
    rectangular, diagnose, magnitude_pair

# Fixed and scientific formatting as printed on the pages, without Printf
# (not a test dependency). Values rounding to zero print without a sign.
function fmt(x, d)
    n = round(Int, abs(x) * 10^d)
    sign = (n != 0 && x < 0) ? "-" : ""
    whole, frac = divrem(n, 10^d)
    d == 0 ? "$sign$whole" : "$sign$whole." * lpad(frac, d, '0')
end
function sci(x, d=2)
    x == 0 && return fmt(0.0, d) * "e+00"
    e = floor(Int, log10(abs(x)))
    m = round(x / 10.0^e; digits=d)
    abs(m) >= 10 && (m /= 10; e += 1)
    fmt(m, d) * "e" * (e < 0 ? "-" : "+") * lpad(abs(e), 2, '0')
end
# Three significant figures in plain notation, for numbers from 1 to 999.
sig3(x) = fmt(x, max(0, 2 - floor(Int, log10(abs(round(x; sigdigits=3))))))

@testset "Docs numbers: observability page" begin
    # Redundancy is not observability.
    vb = meter(:vmag, "b", abs(VB))
    for (ms, expected) in (([vb, vb, vb], (4, 1, 3)),
                           ([vb, meter(:vmag, "c", abs(VC))], (4, 2, 2)),
                           (rectangular(), (4, 4, 0)))
        _, _, d = diagnose(ms)
        @test (d.tangent_dimension, d.observable_dimension, d.unobservable_dimension) == expected
    end
    @test diagnose(rectangular())[3].min_singular ≈ 10.0 rtol=1e-9

    # The unobservable directions of a magnitude-only set, printed to 4 decimals.
    s, p, _ = diagnose([vb, meter(:vmag, "c", abs(VC))])
    U = unobservable_directions(s, p, state())
    U = U .* sign.(U[3:4, :][[1, 4]])'                   # fix each column's sign
    @test fmt.(U[:, 1], 4) == ["-0.0368", "0.0000", "0.9993", "0.0000"]
    @test fmt.(U[:, 2], 4) == ["0.0000", "-0.0531", "0.0000", "0.9986"]
    @test norm(residual_jacobian(s, p, state()) * U) < 1e-16

    # An exact constraint can make a set sufficient.
    vrvi = [meter(:vr, "b", real(VB)), meter(:vi, "b", imag(VB))]
    @test (d -> (d.tangent_dimension, d.observable_dimension, d.unobservable_dimension))(
        diagnose(vrvi)[3]) == (4, 2, 2)
    @test (d -> (d.tangent_dimension, d.observable_dimension, d.unobservable_dimension))(
        diagnose(vrvi; zero_injection=["c"])[3]) == (2, 2, 0)

    # A critical measurement hides a 50-sigma error.
    s = compile_state_estimator(two_section(), rectangular())
    p = SEParameters(s, rectangular())
    x0 = [230.0, 230.0, 0.0, 0.0]
    clean = solve_compiled_state_estimator(s, p, x0; initial_radius=2.0)
    p.measurement_values[1] += 5.0
    bad = solve_compiled_state_estimator(s, p, x0; initial_radius=2.0)
    for r in (clean, bad)
        @test r.status == :converged_unique
        @test norm(r.evaluation.residual) < 1e-13
    end
    @test fmt(clean.state[1], 4) == "211.5800" && fmt(bad.state[1], 4) == "216.5800"
    redundant = vcat(rectangular(), [meter(:vmag, "b", abs(VB))])
    s2 = compile_state_estimator(two_section(), redundant)
    p2 = SEParameters(s2, redundant)
    p2.measurement_values[1] += 5.0
    exposed = solve_compiled_state_estimator(s2, p2, x0; initial_radius=2.0)
    @test fmt.(exposed.evaluation.residual, 2) == ["-24.97", "-0.90", "0.00", "0.00", "24.98"]

    # A prior restores rank; the covariance shows that bus c is the prior.
    s = compile_state_estimator(two_section(), vrvi)
    for prior_sigma in (1.0, 10.0, 100.0)
        pp = SEParameters(s, vrvi; prior=StatePrior([2, 4], [real(VC), imag(VC)],
                                                    [prior_sigma, prior_sigma]))
        sd = sqrt.(diag(selected_state_covariance(s, pp, state(), [1, 2])))
        @test fmt(sd[1], 4) == "0.1000"
        @test fmt(sd[2], 4) == fmt(prior_sigma, 4)
    end

    # Derived voltage-magnitude uncertainty, with and without a repeated |V_b|.
    for (ms, sds) in ((rectangular(), ("0.1000", "0.1000")),
                      (redundant, ("0.0707", "0.1000")))
        s = compile_state_estimator(two_section(), ms)
        p = SEParameters(s, ms)
        x = solve_compiled_state_estimator(s, p, x0; initial_radius=2.0).state
        J = zeros(2, 4)
        for (row, (re, im)) in enumerate(((1, 3), (2, 4)))
            v = hypot(x[re], x[im])
            J[row, re] = x[re] / v
            J[row, im] = x[im] / v
        end
        @test fmt(hypot(x[1], x[3]), 4) == "211.7234"
        @test fmt(hypot(x[2], x[4]), 4) == "205.1897"
        @test Tuple(fmt.(sqrt.(diag(derived_covariance(s, p, x, J))), 4)) == sds
    end

    # Four-wire gauge table (legacy diagnostic and compiled estimator).
    meas = Measurement[]
    for b in ("bus1", "bus2")
        push!(meas, Measurement(kind=:vmag, bus=b, value=980.0, sigma=2.0))
        push!(meas, Measurement(kind=:pinj, bus=b, value=-20_000.0, sigma=400.0))
        push!(meas, Measurement(kind=:qinj, bus=b, value=0.0, sigma=400.0))
    end
    none = Set{Tuple{String,String}}()
    bonded = four_wire(true)
    ob = PowerOptLab._observability(bonded, meas, "n", none,
                                    solve_pf(bonded; per_unit=false)["bus"])
    @test (ob.n_states, ob.rank, ob.tangent_dimension, ob.redundancy) == (8, 8, 4, 2)
    @test sci(ob.min_singular) == "1.35e+00"
    of = PowerOptLab._observability(four_wire(false), meas, "n", none, Dict{String,Any}())
    @test (of.n_states, of.rank, of.tangent_dimension, of.redundancy) == (10, 9, 4, 3)
    @test of.min_singular == 0.0
    for (net, expected, status) in ((bonded, (4, 4, 4, 0), :converged_unique),
                                    (four_wire(false), (4, 6, 5, 1), :converged_underobserved))
        s = compile_state_estimator(net, meas)
        p = SEParameters(s, meas)
        r = solve_sparse_state_estimator(s, p, initial_state_estimator(s, p))
        @test r.status == status
        d = observability_diagnostics(s, p, r.state)
        @test (d.constraint_rank, d.tangent_dimension, d.observable_dimension,
               d.unobservable_dimension) == expected
    end
end

@testset "Docs numbers: current-magnitude page" begin
    # Shrinking current at a fixed direction.
    for (amps, smin, cond) in ((60.0, "4.50e+01", "4.87"), (20.0, "4.13e+01", "5.32"),
                               (5.0, "4.00e+01", "5.50"), (1.0, "3.97e+01", "5.54"),
                               (1e-2, "3.96e+01", "5.56"), (1e-4, "3.96e+01", "5.56"))
        s, p, x = magnitude_pair(amps * cis(-0.451))
        sv = svdvals(collect(Float64, residual_jacobian(s, p, x)))
        @test sci(minimum(sv)) == smin
        @test fmt(maximum(sv) / minimum(sv), 2) == cond
    end

    # Rotating the current into phase with the voltage at 40 A.
    rows = ((-0.6, "0.6528", "5.61e+01", "3.86", "7.2e-05"),
            (-0.3, "0.3280", "2.91e+01", "7.63", "1.6e-04"),
            (-0.1, "0.1095", "9.78e+00", "22.8", "4.8e-04"),
            (-0.03, "0.0329", "2.94e+00", "76.1", "1.6e-03"),
            (-0.01, "0.0110", "9.80e-01", "228", "4.9e-03"),
            (-0.003, "0.0033", "2.94e-01", "761", "1.6e-02"))
    for (phi, gap, smin, cond, sd) in rows
        s, p, x = magnitude_pair(40.0 * cis(phi))
        V = x[1] + im * x[2]
        d = observability_diagnostics(s, p, x)
        @test fmt(abs(angle(V) - phi), 4) == gap
        @test sci(d.min_singular) == smin
        @test sig3(d.condition_number) == cond
        J = [-imag(V)/abs(V)^2 real(V)/abs(V)^2]
        @test sci(sqrt(derived_covariance(s, p, x, J)[1, 1]), 1) == sd
    end
    s, p, x = magnitude_pair(40.0 + 0.0im)
    @test observability_diagnostics(s, p, x).unobservable_dimension == 1

    # Zero current: an undefined derivative, then smoothed rows.
    imeas = BranchMeasurement(kind=:imag, line="l", side=:from, terminal="1",
                              value=1.0, sigma=0.01)
    s = compile_state_estimator(one_section(), [imeas])
    flat = [230.0, 0.0]
    for (epsilon, status) in ((0.0, :undefined_derivative),
                              (1e-3, :stationary_not_minimum),
                              (1.0, :converged_underobserved))
        pe = SEParameters(s, [imeas]; current_epsilon=epsilon)
        @test evaluate_state_estimator(s, pe, flat).predicted ≈ [epsilon]
        @test solve_compiled_state_estimator(s, pe, flat).status == status
        epsilon > 0 && @test norm(residual_jacobian(s, pe, flat)) == 0.0
    end

    # The mirror pair.
    vtrue = 220.0 * cis(-0.05)
    itrue = (230.0 - vtrue) / 0.5
    @test fmt(abs(itrue), 4) == "30.0981"
    ambiguous = Any[Measurement(kind=:vmag, bus="b", reference=nothing,
                                value=abs(vtrue), sigma=0.01),
                    BranchMeasurement(kind=:imag, line="l", side=:from, terminal="1",
                                      value=abs(itrue), sigma=0.01)]
    s = compile_state_estimator(one_section(), ambiguous)
    p = SEParameters(s, ambiguous)
    for (x0, angle_text) in (([219.0, -11.0], "-0.05000"), ([219.0, 11.0], "0.05000"))
        r = solve_compiled_state_estimator(s, p, x0; initial_radius=1.0)
        V = r.state[1] + im * r.state[2]
        @test r.status == :converged_unique
        @test fmt(abs(V), 4) == "220.0000"
        @test fmt(angle(V), 5) == angle_text
        @test norm(r.evaluation.residual) < 1e-10
    end
end
