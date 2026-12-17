# Fixed hardware, with the same explicitly declared operating ceilings for
# local control and coordinated dispatch. These are study assumptions, not
# manufacturer peak ratings or additional sizing optimisation variables.
include("thermal_energy.jl")
# CSIRO fixture limits. DC link: 850 V nominal, 900 V ceiling (75 % of the
# 1200 V module), 800 V floor (assumed, symmetric). Phase and neutral peak: the
# 25 A MIP25R12E1ATN module rating. The capacitor RMS rating follows the
# rated-capability rule (rated_capability.jl): the model's own requirement at
# the AS/NZS 4777.2 Australia A corners (207-258 V, -60 %/+44 % of rated S)
# with phase current limiting, +10 %, rounded up to whole amperes. Model
# requirement: 11.70 A (three-leg, 207 V/+44 %), so 13 A; the four-leg plant
# needs at most 10.92 A.
const CAPACITOR_RMS_A=13.
const ENGINEERING_OPERATING_LIMITS=(dc_min_V=HARDWARE.v_dc_min,dc_max_V=HARDWARE.v_dc_max,
    phase_peak_A=HARDWARE.phase_peak_A,neutral_peak_A=HARDWARE.phase_peak_A,capacitor_rms_A=CAPACITOR_RMS_A)
# The earlier 6 kVA fixture's budgets (1 A capacitor, 14 A peak), kept as a
# labelled sensitivity: they limit the CSIRO inverter far below its nameplate.
const ENGINEERING_LEGACY_LIMITS=(dc_min_V=HARDWARE.v_dc_min,dc_max_V=HARDWARE.v_dc_max,
    phase_peak_A=14.,neutral_peak_A=14.,capacitor_rms_A=1.)
const ENGINEERING_OPTIONS=merge(Dict(VA_OPTIONS),Dict("mu_strategy"=>"monotone"))

function engineering_plant(base;limits=ENGINEERING_OPERATING_LIMITS,dc_min=limits.dc_min_V,
        dc_max=limits.dc_max_V,dc_guard=true)
    fields=NamedTuple{fieldnames(AdvancedInverter)}(Tuple(getfield(base,k) for k in fieldnames(AdvancedInverter)))
    # The RMS rating carries the carrier ripple on top of the 1.1 pu limit.
    rated=with_current_rating(base)
    fields=NamedTuple{fieldnames(AdvancedInverter)}(Tuple(getfield(rated,k) for k in fieldnames(AdvancedInverter)))
    inv=AdvancedInverter(;merge(fields,(pwm_strategy=:SPWM,f_sw=HARDWARE.f_sw,dc_energy_model=:nonlinear,
        pwm_current_envelope=true,pwm_dc_voltage_envelope=dc_guard,v_dc_min=dc_min,v_dc_max=dc_max,
        i_cap_max=limits.capacitor_rms_A,
        i_peak_max=limits.phase_peak_A,i_grid_peak_max=limits.phase_peak_A,
        In_peak_max=base.topology===:FOUR_LEG ? limits.neutral_peak_A : nothing))...)
    allowed=Set((:pwm_strategy,:f_sw,:dc_energy_model,:pwm_current_envelope,:pwm_dc_voltage_envelope,
        :v_dc_min,:v_dc_max,:i_cap_max,:i_peak_max,:i_grid_peak_max,:In_peak_max,:i_max,:In_max))
    for key in fieldnames(AdvancedInverter)
        key in allowed || isequal(getfield(base,key),getfield(inv,key)) || error("hardware changed: $key")
    end
    validate_device(inv)
    inv
end

function engineering_fleet(net,case;limits=ENGINEERING_OPERATING_LIMITS)
    mixed=mixed_thermal_fleet(net,case)
    devices=Dict(id=>ControlledDevice(engineering_plant(c.device;limits),c.controller) for (id,c) in mixed.spec.devices)
    merge(mixed,(spec=ControlledInverterFleetSpec(devices,mixed.spec.requests),))
end
