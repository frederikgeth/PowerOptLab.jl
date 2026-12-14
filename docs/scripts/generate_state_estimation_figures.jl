#!/usr/bin/env julia

# Computed figures for the state-estimation explanation pages.
#
# Run from the repository root with
#
#     julia --project=. docs/scripts/generate_state_estimation_figures.jl
#
# Every plotted number comes from PowerOptLab on the two-bus feeder used in
# docs/src/estimation/current_magnitude.md; test/state_estimation_documentation_tests.jl
# asserts the same numbers that the pages quote. The SVG is written with the
# standard library only, so the figures need no plotting dependency.

using LinearAlgebra
using Printf
using PowerOptLab
using BMOPFTools: parse_bmopf

const OUT = normpath(joinpath(@__DIR__, "..", "src", "assets", "estimation"))
const BLUE, ORANGE, GREEN, GRAY, INK = "#0072B2", "#D55E00", "#009E73", "#6b7280", "#172033"

two_bus() = parse_bmopf("""
{"bus":{"src":{"terminal_names":["1"]},"b":{"terminal_names":["1"]}},
 "voltage_source":{"s":{"bus":"src","terminal_map":["1"],"v_magnitude":[230.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":0.5}},
 "line":{"l":{"bus_from":"src","bus_to":"b","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}}}
"""; from_string=true)

# |V_b| and |I_l| (sigma 0.01 in SI units) at the state reached by current `Ic`.
function magnitude_pair(Ic)
    V = 230.0 - 0.5 * Ic
    ms = Any[Measurement(kind=:vmag, bus="b", reference=nothing, value=abs(V), sigma=0.01),
             BranchMeasurement(kind=:imag, line="l", side=:from, terminal="1",
                               value=abs(Ic), sigma=0.01)]
    s = compile_state_estimator(two_bus(), ms)
    p = SEParameters(s, ms)
    x = [real(V), imag(V)]
    d = observability_diagnostics(s, p, x)
    J = [-imag(V)/abs(V)^2 real(V)/abs(V)^2]          # gradient of angle(V_b)
    sd = d.unobservable_dimension == 0 ? sqrt(derived_covariance(s, p, x, J)[1, 1]) : Inf
    (angle_gap=abs(angle(V) - angle(Ic)), min_singular=d.min_singular, sd_angle=sd)
end

pts(xs, ys) = join((@sprintf("%.2f,%.2f", x, y) for (x, y) in zip(xs, ys)), " ")

function svg_header(io, w, h, title, desc)
    println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="$w" height="$h" viewBox="0 0 $w $h" role="img" aria-labelledby="title desc">
  <title id="title">$title</title>
  <desc id="desc">$desc</desc>
  <rect width="$w" height="$h" fill="#ffffff"/>
  <style>.t{font:600 16px sans-serif;fill:$INK}.l{font:13px sans-serif;fill:$INK}.s{font:12px sans-serif;fill:#44506a}.g{stroke:#e5e7eb;stroke-width:1}</style>""")
end

# Two log-log panels: sigma_min(HZ) and the standard deviation of the estimated
# angle, against the angle between the receiving-end voltage and the current.
function conditioning_figure(path)
    phis = -exp10.(range(log10(0.6), log10(1e-3); length=60))
    data = magnitude_pair.(40.0 .* cis.(phis))
    gap = [d.angle_gap for d in data]
    smin = [d.min_singular for d in data]
    sd = [d.sd_angle for d in data]
    marks = magnitude_pair.(40.0 .* cis.([-0.6, -0.1, -0.01, -0.003]))

    W, H = 960, 400
    panels = ((80, "smallest singular value of HZ (whitened)", smin, BLUE, (1e-1, 1e2)),
              (560, "standard deviation of the estimated angle of V_b (rad)", sd, ORANGE, (1e-5, 1e-1)))
    io = IOBuffer()
    svg_header(io, W, H, "Conditioning of a voltage- and current-magnitude pair",
        "As the voltage-current angle at bus b falls from 0.65 to 0.001 rad at a constant 40 A, " *
        "the smallest singular value falls in proportion and the angle uncertainty rises in proportion.")
    println(io, """  <text x="480" y="28" text-anchor="middle" class="t">|V| and |I| lose information as the voltage and current come into phase</text>""")
    xlo, xhi = log10(1e-3), log10(1.0)
    for (x0, label, ys, color, (ylo, yhi)) in panels
        pw, ph, y0 = 340.0, 270.0, 60.0
        mx(v) = x0 + pw * (log10(v) - xlo) / (xhi - xlo)
        my(v) = y0 + ph * (1 - (log10(v) - log10(ylo)) / (log10(yhi) - log10(ylo)))
        for e in -3:0
            println(io, """  <line class="g" x1="$(mx(10.0^e))" y1="$y0" x2="$(mx(10.0^e))" y2="$(y0+ph)"/>""")
            println(io, """  <text x="$(mx(10.0^e))" y="$(y0+ph+18)" text-anchor="middle" class="s">1e$e</text>""")
        end
        for e in round(Int, log10(ylo)):round(Int, log10(yhi))
            println(io, """  <line class="g" x1="$x0" y1="$(my(10.0^e))" x2="$(x0+pw)" y2="$(my(10.0^e))"/>""")
            println(io, """  <text x="$(x0-8)" y="$(my(10.0^e)+4)" text-anchor="end" class="s">1e$e</text>""")
        end
        println(io, """  <rect x="$x0" y="$y0" width="$pw" height="$ph" fill="none" stroke="#9ca3af"/>""")
        println(io, """  <polyline fill="none" stroke="$color" stroke-width="2.5" points="$(pts(mx.(gap), my.(ys)))"/>""")
        for m in marks
            v = color == BLUE ? m.min_singular : m.sd_angle
            println(io, """  <circle cx="$(mx(m.angle_gap))" cy="$(my(v))" r="4" fill="$color"/>""")
        end
        println(io, """  <text x="$(x0+pw/2)" y="$(y0-10)" text-anchor="middle" class="l">$label</text>""")
        println(io, """  <text x="$(x0+pw/2)" y="$(y0+ph+38)" text-anchor="middle" class="s">angle between V_b and the line current (rad)</text>""")
    end
    println(io, """  <text x="480" y="390" text-anchor="middle" class="s">Two-bus resistive feeder, 40 A throughout, sigma = 0.01 V and 0.01 A. Dots mark rows of the table on this page.</text>""")
    println(io, "</svg>")
    write(path, take!(io))
end

# The two exact solutions of |V_b| = 220 V and |I_l| = |230 - V_b|/0.5 in the
# complex voltage plane, with the solver's converged points overlaid.
function mirror_figure(path)
    vtrue = 220.0 * cis(-0.05)
    itrue = (230.0 - vtrue) / 0.5
    ms = Any[Measurement(kind=:vmag, bus="b", reference=nothing, value=abs(vtrue), sigma=0.01),
             BranchMeasurement(kind=:imag, line="l", side=:from, terminal="1",
                               value=abs(itrue), sigma=0.01)]
    s = compile_state_estimator(two_bus(), ms)
    p = SEParameters(s, ms)
    solved = [solve_compiled_state_estimator(s, p, x0; initial_radius=1.0).state
              for x0 in ([219.0, -11.0], [219.0, 11.0])]

    W, H = 760, 470
    x0, y0, pw, ph = 90.0, 50.0, 560.0, 360.0
    re_lo, re_hi, im_lo, im_hi = 200.0, 240.0, -16.0, 16.0
    mx(v) = x0 + pw * (v - re_lo) / (re_hi - re_lo)
    my(v) = y0 + ph * (1 - (v - im_lo) / (im_hi - im_lo))
    io = IOBuffer()
    svg_header(io, W, H, "Two states fit a voltage magnitude and a current magnitude exactly",
        "The circle of constant voltage magnitude and the circle of constant current magnitude " *
        "around the source intersect at two complex-conjugate voltages; the solver reaches either, depending on its start.")
    println(io, """  <text x="380" y="28" text-anchor="middle" class="t">A magnitude pair defines two circles, and two circles meet twice</text>""")
    for v in 205:5:235
        println(io, """  <line class="g" x1="$(mx(v))" y1="$y0" x2="$(mx(v))" y2="$(y0+ph)"/><text x="$(mx(v))" y="$(y0+ph+18)" text-anchor="middle" class="s">$v</text>""")
    end
    for v in -15:5:15
        println(io, """  <line class="g" x1="$x0" y1="$(my(v))" x2="$(x0+pw)" y2="$(my(v))"/><text x="$(x0-8)" y="$(my(v)+4)" text-anchor="end" class="s">$v</text>""")
    end
    println(io, """  <rect x="$x0" y="$y0" width="$pw" height="$ph" fill="none" stroke="#9ca3af"/>""")
    θ = range(-0.08, 0.08; length=200)
    vcirc = 220.0 .* cis.(θ)
    println(io, """  <polyline fill="none" stroke="$BLUE" stroke-width="2.5" points="$(pts(mx.(real.(vcirc)), my.(imag.(vcirc))))"/>""")
    rI = 0.5 * abs(itrue)
    φ = range(pi - 1.7, pi + 1.7; length=300)
    icirc = 230.0 .+ rI .* cis.(φ)
    keep = [re_lo <= real(z) <= re_hi && im_lo <= imag(z) <= im_hi for z in icirc]
    println(io, """  <polyline fill="none" stroke="$ORANGE" stroke-width="2.5" points="$(pts(mx.(real.(icirc[keep])), my.(imag.(icirc[keep]))))"/>""")
    println(io, """  <circle cx="$(mx(230.0))" cy="$(my(0.0))" r="5" fill="$INK"/><text x="$(mx(230.0)+8)" y="$(my(0.0)-8)" class="l">source</text>""")
    for (k, x) in enumerate(solved)
        println(io, """  <circle cx="$(mx(x[1]))" cy="$(my(x[2]))" r="7" fill="none" stroke="$GREEN" stroke-width="3"/>""")
        label = @sprintf("%s start: %.2f %s j%.2f V", k == 1 ? "lagging" : "leading", x[1], x[2] < 0 ? "−" : "+", abs(x[2]))
        println(io, """  <text x="$(mx(x[1])-12)" y="$(my(x[2]) + (x[2] < 0 ? 26 : -16))" text-anchor="end" class="l">$label</text>""")
    end
    println(io, """  <text x="$(mx(220.6))" y="$(my(14.0))" class="l" fill="$BLUE">|V_b| = 220 V</text>""")
    println(io, """  <text x="$(mx(222.0))" y="$(my(-3.0))" class="l" fill="$ORANGE">|230 − V_b| = 0.5 Ω × $(@sprintf("%.2f", abs(itrue))) A = $(@sprintf("%.2f", rI)) V</text>""")
    println(io, """  <text x="$(x0+pw/2)" y="$(y0+ph+40)" text-anchor="middle" class="s">real part of V_b (V); vertical axis: imaginary part of V_b (V). Green rings: converged estimates.</text>""")
    println(io, "</svg>")
    write(path, take!(io))
end

mkpath(OUT)
conditioning_figure(joinpath(OUT, "magnitude-conditioning.svg"))
mirror_figure(joinpath(OUT, "magnitude-mirror.svg"))
println("wrote figures to $OUT")
