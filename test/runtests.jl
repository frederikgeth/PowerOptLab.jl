using Test
using TOML
using Aqua
using PowerOptLab
using JuMP, Ipopt
import PiecewiseLinearOpt

# JuMP + Ipopt are hard dependencies here, so they are always available. The
# HELM OpenDSS-parity tests optionally use OpenDSSDirect and skip themselves
# when it is not installed (mirrors the guard in BMOPFTools' own suite).
const _HAS_JUMP_IPOPT = true

include("fixtures.jl")

@testset "Package quality" begin
    # On Julia 1.10, Aqua's persistent-task probe develops the package in a fresh
    # environment that cannot recover the source of the unregistered BMOPFTools
    # dependency. Keep that probe on newer Julia releases and retain every other
    # Aqua check on all supported versions.
    Aqua.test_all(PowerOptLab; persistent_tasks = VERSION >= v"1.11")
end

# OpenDSSDirect is a declared test dependency. Load it unconditionally for the
# oracle; unlike PowerOptLab's package runtime, the test target owns this dep.
using OpenDSSDirect
const _HAS_ODS = true

@testset "PowerOptLab" begin
    include("upstream_compatibility_tests.jl")
    include("function_formulation_tests.jl")
    include("function_comparison_tests.jl")
    include("formulation_research_tests.jl")
    include("control_lowering_tests.jl")
    include("relation_lowering_tests.jl")
    include("formulation_observation_tests.jl")
    include("formulation_review_tests.jl")
    include("selector_primitive_tests.jl")
    include("multiperiod_tests.jl")
    include("ev_tests.jl")
    include("evse_tests.jl")
    include("ev_workplace_tests.jl")
    include("state_estimation_tests.jl")
    include("constrained_state_estimation_tests.jl")
    include("state_estimation_regression_tests.jl")
    include("state_estimation_quality_tests.jl")
    include("state_estimation_injection_tests.jl")
    include("state_estimation_network_tests.jl")
    include("state_estimation_nwinding_preflight_tests.jl")
    include("state_estimation_compatibility_tests.jl")
    include("state_estimation_consistency_tests.jl")
    include("state_estimation_transformer_grounding_tests.jl")
    include("state_estimation_review_tests.jl")
    include("state_estimation_solver_regression_tests.jl")
    include("state_estimation_documentation_tests.jl")
    include("parameter_estimation_tests.jl")
    include("inverse_carson_tests.jl")
    include("inverse_carson_benchmark_tests.jl")
    include("operating_envelope_tests.jl")
    include("doe_evidence_tests.jl")
    include("doe_cleanup_tests.jl")
    include("bilevel_tests.jl")
    include("advanced_inverter_tests.jl")
    include("inverter_feasibility_tests.jl")
    include("inverter_pwm_acceptance_tests.jl")
    include("generalized_generator_tests.jl")
    include("generator_data_tests.jl")
    include("inverter_control_tests.jl")
    include("inverter_operating_constraints_tests.jl")
    include("inverter_current_projection_tests.jl")
    include("inverter_service_allocation_tests.jl")
    include("inverter_power_location_tests.jl")
    include("inverter_pcc_review_tests.jl")
    include("inverter_pcc_fleet_tests.jl")
    include("inverter_sequence_limit_tests.jl")
    include("inverter_formulation_variants_tests.jl")
    include("inverter_formulation_reproduction_tests.jl")
    include("inverter_network_opf_tests.jl")
    include("equilibrium_workbook_tests.jl")
    include("inverter_control_numerics_tests.jl")
    include("inverter_control_review_tests.jl")
    include("inverter_control_deadband_tests.jl")
    include("inverter_split_dc_ripple_tests.jl")
    include("inverter_modulation_hull_tests.jl")
    include("inverter_lcl_envelope_tests.jl")
    include("inverter_single_phase_droop_tests.jl")
    include("inverter_control_merge_review_tests.jl")
    include("inverter_control_study_tests.jl")
    include("inverter_control_experiment_tests.jl")
    include("inverter_control_sizing_tests.jl")
    include("closed_loop_evidence_tests.jl")
    include("fixed_point_relaxation_tests.jl")
    include("exact_smooth_gate_tests.jl")
    include("inverter_replay_acceptance_tests.jl")
    include("voltage_aware_inverter_fleet_tests.jl")
    include("inverter_engineering_audit_tests.jl")
    include("inverter_phase_allocation_tests.jl")
    include("inverter_pwm_allocation_tests.jl")
    include("inverter_solver_continuation_tests.jl")
    include("inverter_switching_envelope_tests.jl")
    include("inverter_current_envelope_tests.jl")
    include("inverter_dc_voltage_envelope_tests.jl")
    include("inverter_dc_energy_tests.jl")
    include("operability_tests.jl")
    include("battery_tests.jl")
    include("helm_tests.jl")
    include("kron_reduction_alias_tests.jl")
    include("upstream_adaptation_tests.jl")
end
