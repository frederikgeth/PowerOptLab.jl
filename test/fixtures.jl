# Shared test fixtures: tiny single-phase resistive feeders with a grounded
# neutral, whose solutions are easy to reason about.

using BMOPFTools: parse_bmopf

# source ──line── bus1 , unity-PF load at bus1. `src_cost` sets the slack import
# price used by the OPF objective; `pload` the load (W).
single_bus_net(; src_cost=0.0, pload=100000.0) = parse_bmopf("""
{"bus":{
    "sourcebus":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "bus1":     {"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"],
                 "v_min":[900.0],"v_max":[1100.0]}},
 "voltage_source":{"vs":{"bus":"sourcebus","terminal_map":["1"],
     "v_magnitude":[1000.0],"v_angle":[0.0],"cost":[$src_cost]}},
 "linecode":{"lc":{"R_series_1_1":0.1}},
 "line":{"l1":{"bus_from":"sourcebus","bus_to":"bus1",
     "terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}},
 "load":{"ld1":{"bus":"bus1","terminal_map":["1","n"],
     "configuration":"SINGLE_PHASE","p_nom":[$pload],"q_nom":[0.0]}}}
"""; from_string=true)

# source ──l1── bus1 ──l2── bus2 , unity-PF loads at bus1 and bus2. Physics net
# for state estimation (loads optional; pass load=false for a load-free net).
two_bus_net(; load=true) = parse_bmopf("""
{"bus":{
    "src": {"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "bus1":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "bus2":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]}},
 "voltage_source":{"vs":{"bus":"src","terminal_map":["1"],
     "v_magnitude":[1000.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":0.5}},
 "line":{
    "l1":{"bus_from":"src","bus_to":"bus1","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0},
    "l2":{"bus_from":"bus1","bus_to":"bus2","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}}
 $(load ? """,
 "load":{
    "d1":{"bus":"bus1","terminal_map":["1","n"],"configuration":"SINGLE_PHASE","p_nom":[20000.0],"q_nom":[0.0]},
    "d2":{"bus":"bus2","terminal_map":["1","n"],"configuration":"SINGLE_PHASE","p_nom":[20000.0],"q_nom":[0.0]}}""" : "")
}
"""; from_string=true)

# Stiff single-phase grid for advanced-inverter tests: slack at "grid", short line
# to the inverter POC bus, so the inverter's own limits (not the network) bind.
inv_grid(; vmax=250.0) = parse_bmopf("""
{"bus":{
    "grid":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "poc": {"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"],"v_min":[200.0],"v_max":[$vmax]}},
 "voltage_source":{"vs":{"bus":"grid","terminal_map":["1"],"v_magnitude":[230.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":0.05}},
 "line":{"l1":{"bus_from":"grid","bus_to":"poc","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}}}
"""; from_string=true)

# Single-phase grid with line REACTANCE (weaker), so a reactive grid-side shunt
# visibly moves the POC voltage.
inv_grid_x() = parse_bmopf("""
{"bus":{
    "grid":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "poc": {"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"],"v_min":[180.0],"v_max":[280.0]}},
 "voltage_source":{"vs":{"bus":"grid","terminal_map":["1"],"v_magnitude":[230.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":0.3,"X_series_1_1":1.0}},
 "line":{"l1":{"bus_from":"grid","bus_to":"poc","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}}}
"""; from_string=true)

# Balanced three-phase stiff grid (for grid-forming tests).
inv_grid3() = parse_bmopf("""
{"bus":{
    "grid":{"terminal_names":["a","b","c","n"],"perfectly_grounded_terminals":["n"]},
    "poc": {"terminal_names":["a","b","c","n"],"perfectly_grounded_terminals":["n"],"v_min":[200.0,200.0,200.0],"v_max":[250.0,250.0,250.0]}},
 "voltage_source":{"vs":{"bus":"grid","terminal_map":["a","b","c"],"v_magnitude":[230.0,230.0,230.0],"v_angle":[0.0,-2.0944,2.0944]}},
 "linecode":{"lc":{"R_series_1_1":0.05,"R_series_2_2":0.05,"R_series_3_3":0.05,"R_series_4_4":0.05}},
 "line":{"l1":{"bus_from":"grid","bus_to":"poc","terminal_map_from":["a","b","c","n"],"terminal_map_to":["a","b","c","n"],"linecode":"lc","length":1.0}}}
"""; from_string=true)

# Parametrised three-phase stiff grid for advanced-inverter topology tests:
# slack at "grid", short line to the POC. `mags`/`angs` are the per-phase source
# magnitude (V) / angle (rad); wide v_max so the inverter's own limits bind.
inv_grid3_src(; mags, angs, vmax=270.0) = parse_bmopf("""
{"bus":{
    "grid":{"terminal_names":["a","b","c","n"],"perfectly_grounded_terminals":["n"]},
    "poc": {"terminal_names":["a","b","c","n"],"perfectly_grounded_terminals":["n"],"v_min":[180.0,180.0,180.0],"v_max":[$vmax,$vmax,$vmax]}},
 "voltage_source":{"vs":{"bus":"grid","terminal_map":["a","b","c"],"v_magnitude":$(mags),"v_angle":$(angs)}},
 "linecode":{"lc":{"R_series_1_1":0.05,"R_series_2_2":0.05,"R_series_3_3":0.05,"R_series_4_4":0.05}},
 "line":{"l1":{"bus_from":"grid","bus_to":"poc","terminal_map_from":["a","b","c","n"],"terminal_map_to":["a","b","c","n"],"linecode":"lc","length":1.0}}}
"""; from_string=true)

# Balanced (230 V) and magnitude+angle-unbalanced three-phase grids.
inv_grid3_bal(v=230.0) = inv_grid3_src(mags=[v, v, v], angs=[0.0, -2pi/3, 2pi/3])
inv_grid3_unbal() = inv_grid3_src(mags=[245.0, 215.0, 230.0], angs=[0.05, -2.15, 2.0])

# Four-wire variant with a source-grounded neutral and an ungrounded POC
# neutral. The single-phase POC load creates a measurable neutral displacement,
# exercising the phase-to-neutral sensing reference used by the controller.
inv_grid3_floating_neutral() = parse_bmopf("""
{"bus":{
    "grid":{"terminal_names":["a","b","c","n"],"perfectly_grounded_terminals":["n"]},
    "poc": {"terminal_names":["a","b","c","n"],"v_min":[180.0,180.0,180.0],"v_max":[270.0,270.0,270.0]}},
 "voltage_source":{"vs":{"bus":"grid","terminal_map":["a","b","c"],"v_magnitude":[230.0,230.0,230.0],"v_angle":[0.0,-2.0944,2.0944]}},
 "linecode":{"lc":{"R_series_1_1":0.05,"R_series_2_2":0.05,"R_series_3_3":0.05,"R_series_4_4":0.2}},
 "line":{"l1":{"bus_from":"grid","bus_to":"poc","terminal_map_from":["a","b","c","n"],"terminal_map_to":["a","b","c","n"],"linecode":"lc","length":1.0}},
 "load":{"ld":{"bus":"poc","terminal_map":["a","n"],"configuration":"SINGLE_PHASE","p_nom":[6000.0],"q_nom":[0.0]}}}
"""; from_string=true)

# Two-bus unbalanced four-wire radial feeder with floating downstream neutrals.
# Distinct single-phase WYE connections at both buses exercise incidence
# assembly across multiple free neutral/phase states rather than only the
# single-bus floating-neutral fixture.
operability_four_wire_radial() = parse_bmopf("""
{"bus":{
    "grid":{"terminal_names":["a","b","c","n"],"perfectly_grounded_terminals":["n"]},
    "b1":{"terminal_names":["a","b","c","n"],"v_min":[180.0,180.0,180.0],"v_max":[280.0,280.0,280.0]},
    "b2":{"terminal_names":["a","b","c","n"],"v_min":[180.0,180.0,180.0],"v_max":[280.0,280.0,280.0]}},
 "voltage_source":{"vs":{"bus":"grid","terminal_map":["a","b","c"],
     "v_magnitude":[230.0,230.0,230.0],"v_angle":[0.0,-2.0944,2.0944]}},
 "linecode":{"lc":{"R_series_1_1":0.08,"R_series_2_2":0.08,"R_series_3_3":0.08,"R_series_4_4":0.25}},
 "line":{
    "l1":{"bus_from":"grid","bus_to":"b1","terminal_map_from":["a","b","c","n"],"terminal_map_to":["a","b","c","n"],"linecode":"lc","length":1.0},
    "l2":{"bus_from":"b1","bus_to":"b2","terminal_map_from":["a","b","c","n"],"terminal_map_to":["a","b","c","n"],"linecode":"lc","length":1.0}},
 "load":{
    "la":{"bus":"b1","terminal_map":["a","n"],"configuration":"SINGLE_PHASE","p_nom":[2500.0],"q_nom":[500.0]},
    "lb":{"bus":"b1","terminal_map":["b","n"],"configuration":"SINGLE_PHASE","p_nom":[1500.0],"q_nom":[250.0]},
    "lc":{"bus":"b2","terminal_map":["c","n"],"configuration":"SINGLE_PHASE","p_nom":[2000.0],"q_nom":[400.0]}}}
"""; from_string=true)

# LV radial feeder for operating-envelope tests: source ──l1── bus1 ──l2── bus2,
# with v_max on the DER buses so simultaneous export is voltage-limited. `p1`,`p2`
# set the baseline loads (W) that define the interval's headroom.
doe_feeder(; p1, p2, vmax=245.0) = parse_bmopf("""
{"bus":{
    "src": {"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "bus1":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"],"v_min":[216.0],"v_max":[$vmax]},
    "bus2":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"],"v_min":[216.0],"v_max":[$vmax]}},
 "voltage_source":{"vs":{"bus":"src","terminal_map":["1"],"v_magnitude":[230.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":0.4}},
 "line":{
    "l1":{"bus_from":"src","bus_to":"bus1","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0},
    "l2":{"bus_from":"bus1","bus_to":"bus2","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}},
 "load":{
    "d1":{"bus":"bus1","terminal_map":["1","n"],"configuration":"SINGLE_PHASE","p_nom":[$p1],"q_nom":[0.0]},
    "d2":{"bus":"bus2","terminal_map":["1","n"],"configuration":"SINGLE_PHASE","p_nom":[$p2],"q_nom":[0.0]}}}
"""; from_string=true)

# As above, but with line reactance so a shunt STATCOM has useful voltage
# authority. Used to compare active-power envelopes with and without the
# network device; the connection-point port itself remains active-power only.
doe_feeder_rx(; p1=200.0, p2=200.0, vmax=245.0) = parse_bmopf("""
{"bus":{
    "src": {"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "bus1":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"],"v_min":[216.0],"v_max":[$vmax]},
    "bus2":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"],"v_min":[216.0],"v_max":[$vmax]}},
 "voltage_source":{"vs":{"bus":"src","terminal_map":["1"],"v_magnitude":[230.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":0.30,"X_series_1_1":0.30}},
 "line":{
    "l1":{"bus_from":"src","bus_to":"bus1","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0},
    "l2":{"bus_from":"bus1","bus_to":"bus2","terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}},
 "load":{
    "d1":{"bus":"bus1","terminal_map":["1","n"],"configuration":"SINGLE_PHASE","p_nom":[$p1],"q_nom":[0.0]},
    "d2":{"bus":"bus2","terminal_map":["1","n"],"configuration":"SINGLE_PHASE","p_nom":[$p2],"q_nom":[0.0]}}}
"""; from_string=true)

# A PV represented by the engine's IBR model. With `volt_var=true`, reactive
# power is pinned to the mandatory Q-V curve; with false it is pinned to zero.
# The DOE binds to `ibr_id="pv1"` and controls active power only.
doe_ibr_feeder(; volt_var=true) = parse_bmopf("""
{"bus":{
    "src":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "b1":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"],
          "v_min":[216.0],"v_max":[255.0]}},
 "voltage_source":{"vs":{"bus":"src","terminal_map":["1"],
     "v_magnitude":[245.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":0.30,"X_series_1_1":0.25}},
 "line":{"l1":{"bus_from":"src","bus_to":"b1",
     "terminal_map_from":["1"],"terminal_map_to":["1"],"linecode":"lc","length":1.0}},
 "load":{"ld":{"bus":"b1","terminal_map":["1","n"],
     "configuration":"SINGLE_PHASE","p_nom":[500.0],"q_nom":[100.0]}},
 $(volt_var ? """"control_profile":{"vv":{"volt_var":{
     "voltage_reference":"PN_PER_PHASE",
     "breakpoints":[207.0,220.0,240.0,258.0],"q_limits":[-0.60,0.44],
     "q_unit":"VA_FRACTION","q_ref":"VAR_MAX"}}},""" : "")
 "ibr":{"pv1":{"bus":"b1","terminal_map":["1","n"],
     "topology":"SINGLE_PHASE","prime_mover":"PV","s_max":[12000.0],
     "p_min":[0.0],"p_max":[10000.0]
     $(volt_var ? ",\"q_min\":[-12000.0],\"q_max\":[12000.0],\"control_profile\":\"vv\"" : ",\"q_min\":[0.0],\"q_max\":[0.0]")}}}
"""; from_string=true)

# Stiff voltage and a tight line ampacity isolate thermal-envelope behaviour.
doe_thermal_feeder(; i_max=20.0) = parse_bmopf("""
{"bus":{
    "src":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"]},
    "b1":{"terminal_names":["1","n"],"perfectly_grounded_terminals":["n"],
          "v_min":[180.0],"v_max":[280.0]}},
 "voltage_source":{"vs":{"bus":"src","terminal_map":["1"],"v_magnitude":[230.0],"v_angle":[0.0]}},
 "linecode":{"lc":{"R_series_1_1":0.01,"i_max":[$i_max]}},
 "line":{"l1":{"bus_from":"src","bus_to":"b1","terminal_map_from":["1"],
     "terminal_map_to":["1"],"linecode":"lc","length":1.0}}}
"""; from_string=true)

# Balanced three-phase source with a single-phase active connection. The
# negative-sequence voltage bound is the relevant power-quality constraint.
doe_unbalanced_feeder(; vneg_max=20.0) = parse_bmopf("""
{"bus":{
    "src":{"terminal_names":["1","2","3","n"],"perfectly_grounded_terminals":["n"]},
    "b1":{"terminal_names":["1","2","3","n"],"perfectly_grounded_terminals":["n"],
          "v_min":[200.0,200.0,200.0],"v_max":[260.0,260.0,260.0],
          "vneg_max":$vneg_max}},
 "voltage_source":{"vs":{"bus":"src","terminal_map":["1","2","3"],
     "v_magnitude":[230.0,230.0,230.0],"v_angle":[0.0,-2.0943951024,2.0943951024]}},
 "linecode":{"lc":{"R_series_1_1":0.4,"R_series_2_2":0.4,
                       "R_series_3_3":0.4,"R_series_4_4":0.4}},
 "line":{"l1":{"bus_from":"src","bus_to":"b1",
     "terminal_map_from":["1","2","3","n"],"terminal_map_to":["1","2","3","n"],
     "linecode":"lc","length":1.0}}}
"""; from_string=true)

# Same topology as `doe_unbalanced_feeder`, but the neutral is declared through
# `terminal_conventions` under a non-"n" label. Resolving the neutral by the
# `"n"` naming fallback would misalign the per-phase voltage limits and drop
# the negative-sequence margin entirely on this case.
doe_unbalanced_feeder_numeric_neutral(; vneg_max=20.0) = parse_bmopf("""
{"terminal_conventions":{"phase":["1","2","3"],"neutral":["4"],"earth":[]},
 "bus":{
    "src":{"terminal_names":["1","2","3","4"],"perfectly_grounded_terminals":["4"]},
    "b1":{"terminal_names":["1","2","3","4"],
          "v_min":[200.0,200.0,200.0],"v_max":[260.0,260.0,260.0],
          "vneg_max":$vneg_max}},
 "voltage_source":{"vs":{"bus":"src","terminal_map":["1","2","3"],
     "v_magnitude":[230.0,230.0,230.0],"v_angle":[0.0,-2.0943951024,2.0943951024]}},
 "linecode":{"lc":{"R_series_1_1":0.4,"R_series_2_2":0.4,
                       "R_series_3_3":0.4,"R_series_4_4":0.4}},
 "line":{"l1":{"bus_from":"src","bus_to":"b1",
     "terminal_map_from":["1","2","3","4"],"terminal_map_to":["1","2","3","4"],
     "linecode":"lc","length":1.0}}}
"""; from_string=true)

# BMOPFTools rejects an ideal conductor whose two ends are both perfectly
# grounded (E.INT.IDEAL_LOOP): nothing determines its current. The network
# estimator built on the BMOPFTools OPF model therefore needs the case without
# that conductor. Both ends are at zero volts, so the removal is exact. The
# compiled estimators resolve the alias themselves and take the case unchanged.
function without_earthed_ideal_neutral(net, kind, id; phase_linecode=nothing)
    out = deepcopy(net)
    element = out[kind][id]
    element["terminal_map_from"] = ["1"]
    element["terminal_map_to"] = ["1"]
    if phase_linecode !== nothing
        out["linecode"]["phase_only"] = Dict{String,Any}(phase_linecode)
        element["linecode"] = "phase_only"
    end
    out
end

# Tests written for the ideal two-level hull pin it explicitly. The split link
# fixes its midpoint and supports only the sinusoidal (half-rail) hull.
ideal_hull(topology=:THREE_LEG) = topology === :SPLIT_DC ? :sinusoidal : :svm

# Constructor for suites written for the ideal hull: pins `modulation=:svm`
# unless the test sets it, asks for SPWM, or builds a split link.
function ideal_inverter(; kwargs...)
    haskey(kwargs, :modulation) && return AdvancedInverter(; kwargs...)
    topology = get(kwargs, :topology, :THREE_LEG)
    sinusoidal = topology === :SPLIT_DC || get(kwargs, :pwm_strategy, :NONE) === :SPWM
    AdvancedInverter(; kwargs..., modulation = sinusoidal ? :sinusoidal : :svm)
end
