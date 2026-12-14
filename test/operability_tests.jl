using BMOPFTools
# The OPF scaling-policy types are public API but are not exported by
# BMOPFTools, so name them explicitly rather than relying on `using`.
using BMOPFTools: SIUnitsScaling, ClassicPerUnitScaling,
    ConsistentPerUnitScaling, ZonePerUnitScaling
using LinearAlgebra
using SparseArrays

@testset "post-OPF operability checker" begin
    net = single_bus_net(pload=100.0)
    pf = solve_pf(net; per_unit=false)

    upstream_audit = operability_upstream_audit()
    @test upstream_audit["upstream_package"] == "BMOPFTools"
    @test upstream_audit["upstream_version"] == "0.1.0"
    @test upstream_audit["adapter_fingerprint"] ==
          "BMOPFTools|0.1.0|bmopftools-0.1.0-public-load-components/v4|_Node,_neutral_terminal,_neutral_labels,_neutral_pos,_phase_positions,_DEFAULT_CONFIG"
    @test upstream_audit["public_equilibrium_seam"] == "BMOPFTools.ybus_linearized"
    @test upstream_audit["private_load_decomposition"] === false
    @test upstream_audit["public_load_decomposition"] == "BMOPFTools.load_components"
    @test upstream_audit["public_load_decomposition_available"] === true
    @test upstream_audit["generator_ibr_controller_residual_seam"] === false
    @test upstream_audit["public_equilibrium_seam_available"] === true
    @test upstream_audit["private_imports_available"] === true
    @test upstream_audit["private_imports_bound"] === true
    @test upstream_audit["private_imports_match_upstream"] === true
    @test all(isdefined(PowerOptLab, Symbol(name))
              for name in PowerOptLab._OPERABILITY_UPSTREAM_PRIVATE_IMPORTS)
    @test upstream_audit["compatibility_status"] == :supported

    scope_audit = operability_scope_audit(net)
    @test scope_audit["upstream"] == upstream_audit
    @test scope_audit["status"] == :supported
    @test scope_audit["closure"] == :frozen_dispatch
    @test scope_audit["control_closure"] == "frozen_dispatch_native_static"
    @test scope_audit["generator_count"] == 0
    @test scope_audit["ibr_count"] == 0
    @test scope_audit["topology"]["has_voltage_source"] === true
    @test scope_audit["topology"]["voltage_source_count"] == 1
    @test scope_audit["topology"]["source_buses"] == ["sourcebus"]
    @test isempty(scope_audit["topology"]["missing_source_buses"])

    no_source_net = deepcopy(net)
    delete!(no_source_net, "voltage_source")
    no_source_audit = operability_scope_audit(no_source_net)
    @test no_source_audit["status"] == :not_applicable
    @test no_source_audit["topology"]["has_voltage_source"] === false
    @test no_source_audit["topology"]["voltage_source_count"] == 0
    @test any(occursin("no voltage source", reason)
              for reason in no_source_audit["unsupported_reasons"])

    dangling_source_net = deepcopy(net)
    dangling_source_net["voltage_source"]["vs"]["bus"] = "missing_bus"
    dangling_source_audit = operability_scope_audit(dangling_source_net)
    @test dangling_source_audit["status"] == :not_applicable
    @test dangling_source_audit["topology"]["has_voltage_source"] === false
    @test dangling_source_audit["topology"]["missing_source_buses"] == ["missing_bus"]
    @test any(occursin("missing bus", reason)
              for reason in dangling_source_audit["unsupported_reasons"])
    dangling_source_report = check_opf_operability(dangling_source_net, pf; spec=OperabilitySpec(
        scaling_policy=SIUnitsScaling(), voltage_min=800.0, voltage_max=1100.0))
    @test dangling_source_report.status == :not_applicable
    @test !isempty(dangling_source_report.unsupported)
    @test dangling_source_report.provenance["operability"]["status"] == :not_applicable
    dangling_source_row = operability_snapshot_row(dangling_source_report;
                                                    snapshot_id="out_of_scope")
    @test dangling_source_row.status == :not_applicable
    @test dangling_source_row.check_not_applicable_count == dangling_source_row.check_count
    @test dangling_source_row.primary_check_count == dangling_source_row.check_count
    @test occursin("outside the first operability residual scope",
                   dangling_source_row.check_messages["scope"])
    dangling_continuation = continue_opf_operability(dangling_source_net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling()))
    @test dangling_continuation.status == :not_applicable
    @test any(get(event, "kind", "") == "unsupported_physics"
              for event in dangling_continuation.events)
    @test dangling_continuation.provenance["scope_audit"]["status"] == :not_applicable
    dangling_pseudo = continue_opf_operability_pseudo_arclength(dangling_source_net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling()))
    @test dangling_pseudo.status == :not_applicable
    @test dangling_pseudo.provenance["scope_audit"]["status"] == :not_applicable
    dangling_fold = locate_opf_operability_fold(dangling_source_net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling()))
    @test dangling_fold.status == :not_applicable
    @test dangling_fold.provenance["scope_audit"]["status"] == :not_applicable
    @test solve_status(dangling_fold).publishable === false

    blank_source_net = deepcopy(net)
    delete!(blank_source_net["voltage_source"]["vs"], "bus")
    blank_source_audit = operability_scope_audit(blank_source_net)
    @test blank_source_audit["status"] == :not_applicable
    @test blank_source_audit["topology"]["missing_source_buses"] == [""]
    @test blank_source_audit["topology"]["has_voltage_source"] === false

    @test_throws ArgumentError check_opf_operability(net, pf)

    spec = OperabilitySpec(
        scaling_policy=SIUnitsScaling(),
        voltage_min=800.0,
        voltage_max=1100.0,
    )
    report = check_opf_operability(net, pf; spec)
    @test report.status == :pass
    @test report.checks["endpoint"].status == :pass
    @test report.checks["endpoint"].value == report.endpoint_residual_normalized
    @test report.endpoint_residual < 1e-6
    @test report.checks["model_domain"].status == :pass
    zero_solution = deepcopy(pf)
    zero_solution["bus"]["bus1"]["1"]["vr"] = 0.0
    zero_solution["bus"]["bus1"]["1"]["vi"] = 0.0
    zero_report = check_opf_operability(net, zero_solution; spec)
    @test zero_report.checks["model_domain"].status == :inconclusive
    @test any(occursin("zero terminal voltage", reason)
              for reason in zero_report.checks["model_domain"].value)
    @test zero_report.status == :fail
    zero_row = operability_snapshot_row(zero_report; snapshot_id="zero_domain")
    @test zero_row.primary_check_inconclusive_count > 0
    @test zero_row.primary_check_fail_count > 0
    @test occursin("zero terminal voltage", zero_row.check_messages["model_domain"])
    @test zero_row.claim_statuses["endpoint"] == :fail
    @test report.checks["jacobian_regular"].status == :pass
    @test report.checks["jacobian_step_validation"].status == :not_applicable
    @test report.checks["analytic_jacobian_validation"].status == :not_applicable
    @test report.checks["analytic_load_scale_rhs_validation"].status == :not_applicable
    @test report.checks["load_scale_sensitivity"].status == :pass
    connection = report.load_connections["ld1/1"]
    @test connection["requested_power"] ≈ connection["realized_power"] atol=1e-8
    @test isfinite(connection["angle"])
    @test connection["realized_power_local_derivative_status"] == :pass
    @test connection["realized_power_local_derivative"] ≈
          connection["realized_power_local_derivative_analytic"] atol=1e-8
    load_scale_connection = report.sensitivities["load_scale"]["load_connections"]["ld1/1"]
    @test load_scale_connection["magnitude_derivative"] < 0.0
    @test isfinite(load_scale_connection["path_dP_dV"])
    @test load_scale_connection["path_dP_dV"] < 0.0
    @test load_scale_connection["path_dP_dV_status"] == :available
    @test isfinite(load_scale_connection["path_dQ_dV"])
    @test load_scale_connection["path_dQ_dV"] ≈ 0.0 atol=1e-10
    @test load_scale_connection["path_dP_dlambda"] ≈
          real(load_scale_connection["realized_power_derivative"])
    @test report.branch_evidence["dP_dV"]["connections"]["ld1/1"]["classification"] ==
          "negative_high_side_indicator"
    @test report.branch_evidence["dP_dV"]["status_counts"]["available"] == 1
    @test report.branch_evidence["dP_dV"]["near_zero_voltage_tangent_count"] == 0
    @test report.branch_evidence["dP_dV"]["connections"]["ld1/1"]["path_dQ_dV"] ≈ 0.0 atol=1e-10
    @test haskey(report.sensitivities["directions"], "P")
    @test haskey(report.sensitivities["directions"], "Q")
    p_direction = report.sensitivities["directions"]["P"]["ld1/1"]
    @test p_direction["units"] == "W"
    @test p_direction["load_connections"]["ld1/1"]["magnitude_derivative"] < 0.0
    @test isfinite(p_direction["load_connections"]["ld1/1"]["angle_derivative"])
    @test p_direction["load_connections"]["ld1/1"]["path_dP_dV_status"] == :not_available
    @test report.provenance["operability"]["scope"] == "static_ybus_linearized"
    @test report.provenance["operability"]["closure"] == "frozen_dispatch"
    @test report.provenance["operability"]["upstream"] == upstream_audit
    @test report.provenance["operability"]["model_inventory"]["load_models"] ==
          ["constant_power"]
    snapshot_row = operability_snapshot_row(report; snapshot_id="base")
    @test snapshot_row.snapshot_id == "base"
    @test snapshot_row.schema_version == "operability_snapshot_row/v2"
    @test snapshot_row.status == :pass
    @test snapshot_row.claim_statuses["endpoint"] == :pass
    @test snapshot_row.claim_statuses["voltage_quality"] == :pass
    @test snapshot_row.claim_statuses["local_regularity"] == :pass
    @test snapshot_row.claim_statuses["sensitivities"] == :pass
    @test snapshot_row.claim_statuses["reachability"] == :not_applicable
    @test snapshot_row.claim_statuses["certificates"] == :not_applicable
    @test snapshot_row.check_messages["helm_reachability"] ==
          "HELM cross-check was not requested"
    @test snapshot_row.check_messages["endpoint"] ==
          "max audited-policy-normalized current-balance mismatch on non-source nodes"
    @test snapshot_row.check_count == length(report.checks)
    @test snapshot_row.check_pass_count > 0
    @test snapshot_row.check_fail_count == 0
    @test snapshot_row.check_inconclusive_count == 0
    @test snapshot_row.check_not_applicable_count > 0
    @test snapshot_row.check_pass_count + snapshot_row.check_fail_count +
          snapshot_row.check_inconclusive_count + snapshot_row.check_not_applicable_count ==
          snapshot_row.check_count
    @test snapshot_row.primary_check_count == snapshot_row.check_count
    @test snapshot_row.primary_check_pass_count == snapshot_row.check_pass_count
    @test snapshot_row.primary_check_inconclusive_count == 0
    @test snapshot_row.endpoint_status == :pass
    @test snapshot_row.endpoint_residual_normalized_limit ≈ 1.01e-6
    @test snapshot_row.model_domain_status == :pass
    @test snapshot_row.claim_scope == "one_solved_equilibrium_only"
    @test snapshot_row.jacobian_regular_status == :pass
    @test snapshot_row.terminal_voltage_bounds_status == :pass
    @test snapshot_row.terminal_voltage_min_limit == 800.0
    @test snapshot_row.terminal_voltage_max_limit == 1100.0
    @test snapshot_row.sequence_unbalance_status == :not_applicable
    @test snapshot_row.sequence_unbalance_limit == Inf
    @test snapshot_row.load_scale_sensitivity_status == :pass
    @test snapshot_row.load_scale_sensitivity_validation_status == :not_applicable
    @test snapshot_row.directional_sensitivity_validation_status == :not_applicable
    @test snapshot_row.jacobian_step_validation_relative_error === missing
    @test snapshot_row.analytic_jacobian_validation_relative_error === missing
    @test snapshot_row.analytic_load_scale_rhs_validation_relative_error === missing
    @test snapshot_row.load_scale_sensitivity_validation_relative_error === missing
    @test snapshot_row.directional_sensitivity_validation_max_relative_error === missing
    @test snapshot_row.scope == "single_snapshot_static_ybus"
    @test snapshot_row.scope_status == :supported
    @test snapshot_row.equilibrium_scope == "static_ybus_linearized"
    @test snapshot_row.upstream_adapter_version ==
          "bmopftools-0.1.0-public-load-components/v4"
    @test snapshot_row.upstream_adapter_fingerprint == upstream_audit["adapter_fingerprint"]
    @test snapshot_row.upstream_public_equilibrium_seam ==
          "BMOPFTools.ybus_linearized"
    @test snapshot_row.closure == :frozen_dispatch
    @test snapshot_row.control_closure == "frozen_dispatch_native_static"
    @test snapshot_row.topology_has_voltage_source === true
    @test isempty(snapshot_row.topology_missing_source_buses)
    @test isempty(snapshot_row.unsupported_reasons)
    @test snapshot_row.minimum_terminal_voltage ≈ report.load_connections["ld1/1"]["magnitude"]
    @test snapshot_row.maximum_abs_terminal_angle_derivative >= 0.0
    @test snapshot_row.maximum_vuf === missing
    @test snapshot_row.maximum_vuf_status == :not_applicable
    @test snapshot_row.maximum_abs_vuf_derivative === missing
    @test snapshot_row.helm_endpoint_mismatch === missing
    @test snapshot_row.helm_endpoint_limit === missing
    @test snapshot_row.helm_common_node_count === missing
    @test snapshot_row.high_side_indicator_count == 1
    @test snapshot_row.near_zero_voltage_tangent_count == 0
    @test snapshot_row.fixed_point_certificate_status == :not_applicable
    @test snapshot_row.jacobian_spectrum_mode == "full"
    @test snapshot_row.jacobian_storage_mode == "dense"
    @test snapshot_row.jacobian_nonzero_count > 0
    @test snapshot_row.jacobian_storage_bytes_estimate > 0
    @test snapshot_row.zbus_storage_mode == "not_requested"
    # Scaling changes coordinates, not the physical snapshot conclusion.  The
    # checker receives the same SI-valued solution under both policies; the
    # normalized residual is expected to change with the declared current
    # base, while physical voltages, branch indicators, and claims must not.
    classic_spec = OperabilitySpec(
        scaling_policy=ClassicPerUnitScaling(1.0e6),
        scaling_bases=Dict(
            "sourcebus" => (voltage=1000.0, current=1000.0),
            "bus1" => (voltage=1000.0, current=1000.0)),
        voltage_min=800.0,
        voltage_max=1100.0,
        compute_fixed_point_certificate=true)
    classic_report = check_opf_operability(net, pf; spec=classic_spec)
    @test classic_report.status == report.status
    @test classic_report.checks["endpoint"].status == report.checks["endpoint"].status
    @test classic_report.checks["terminal_voltage_bounds"].status ==
          report.checks["terminal_voltage_bounds"].status
    @test classic_report.checks["fixed_point_certificate"].status ==
          :pass
    @test classic_report.load_connections["ld1/1"]["magnitude"] ≈
          report.load_connections["ld1/1"]["magnitude"] atol=1e-10
    @test classic_report.branch_evidence["dP_dV"]["connections"]["ld1/1"]["classification"] ==
          report.branch_evidence["dP_dV"]["connections"]["ld1/1"]["classification"]
    @test classic_report.branch_evidence["dP_dV"]["connections"]["ld1/1"]["path_dP_dV"] ≈
          report.branch_evidence["dP_dV"]["connections"]["ld1/1"]["path_dP_dV"] atol=1e-8
    @test classic_report.endpoint_residual_normalized ≈
          report.endpoint_residual_normalized / 1000.0 atol=1e-12
    @test_throws ArgumentError check_opf_operability(net, pf;
        spec=OperabilitySpec(scaling_policy=ClassicPerUnitScaling(1.0e6),
            scaling_bases=Dict("bus1" => (voltage=1000.0, current=1000.0))))

    for policy in (
            ConsistentPerUnitScaling(s_base=1.0e6,
                voltage_bases=Dict("sourcebus" => 1000.0, "bus1" => 1000.0)),
            ZonePerUnitScaling(
                voltage_bases=Dict("sourcebus" => 1000.0, "bus1" => 1000.0),
                power_bases=Dict("sourcebus" => 1.0e6, "bus1" => 1.0e6)))
        scaled = check_opf_operability(net, pf; spec=OperabilitySpec(
            scaling_policy=policy,
            scaling_bases=Dict(
                "sourcebus" => (voltage=1000.0, current=1000.0),
                "bus1" => (voltage=1000.0, current=1000.0)),
            voltage_min=800.0, voltage_max=1100.0,
            compute_fixed_point_certificate=true))
        @test scaled.status == report.status
        @test scaled.checks["terminal_voltage_bounds"].status ==
              report.checks["terminal_voltage_bounds"].status
        @test scaled.checks["fixed_point_certificate"].status == :pass
        @test scaled.load_connections["ld1/1"]["magnitude"] ≈
              report.load_connections["ld1/1"]["magnitude"] atol=1e-10
        @test scaled.branch_evidence["dP_dV"]["connections"]["ld1/1"]["classification"] ==
              report.branch_evidence["dP_dV"]["connections"]["ld1/1"]["classification"]
    end

    certificate_report = check_opf_operability(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_fixed_point_certificate=true))
    snapshot_rows = operability_snapshot_rows(Dict(
        "z_certificate" => certificate_report,
        "a_base" => report))
    @test [row.snapshot_id for row in snapshot_rows] == ["a_base", "z_certificate"]
    @test snapshot_rows[1].status == report.status
    @test snapshot_rows[2].fixed_point_certificate_status == :pass
    @test_throws ArgumentError operability_snapshot_rows([report])
    @test certificate_report.checks["fixed_point_certificate"].status == :pass
    @test certificate_report.checks["fixed_point_local_region"].status == :pass
    @test certificate_report.checks["fixed_point_euclidean_region"].status == :pass
    certificate = certificate_report.branch_evidence["fixed_point_certificate"]
    @test certificate["method"] == "bernstein_style_zbus_contraction"
    @test certificate["candidate_inside_region"] === true
    @test certificate["contraction_factor"] < 1.0
    @test certificate["max_condition_margin"] > certificate["condition_margin"]
    @test certificate["candidate_distance"] <= certificate["radius"]
    @test certificate["selected_region"] == "componentwise"
    @test length(certificate["region_radii"]) == length(report.state_nodes)
    @test haskey(certificate, "uniform_region")
    @test haskey(certificate, "componentwise_region")
    @test certificate["law_bound_validation"]["status"] == :pass
    @test maximum(certificate["law_bound_validation"]["connections"]["ld1/1"]["ratio"]) <= 1.001
    @test certificate["local_candidate_region"]["status"] == :pass
    @test certificate["local_candidate_region"]["condition_margin"] > 0.0
    @test certificate["euclidean_region"]["status"] == :pass
    @test certificate["euclidean_region"]["condition_margin"] > 0.0
    complexity = certificate_report.branch_evidence["complexity"]
    @test complexity["free_node_count"] == length(certificate_report.state_nodes)
    @test complexity["real_state_dimension"] == length(certificate_report.state)
    @test complexity["load_connection_count"] == 1
    @test complexity["sensitivity_direction_count"] == 3
    @test complexity["linear_solver_factorization_reused"] === true
    @test complexity["jacobian_storage_bytes_dense"] ==
          sizeof(Float64) * length(certificate_report.state)^2
    @test complexity["zbus_storage_bytes_dense"] > 0
    @test complexity["zbus_storage_mode"] in
          ("implicit_dense_factorization", "implicit_sparse_factorization")
    @test complexity["fixed_point_scan_points_per_geometry"] == 33
    @test complexity["fixed_point_refinement_iterations"] == 12
    @test complexity["fixed_point_scan_strategy"] == "coarse_grid_bisection"
    @test certificate_report.status == :pass

    reduced_spectrum_report = check_opf_operability(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            voltage_min=800.0, voltage_max=1100.0,
            jacobian_spectrum=:extremes))
    @test reduced_spectrum_report.status == :pass
    @test length(reduced_spectrum_report.singular_values) == 2
    @test reduced_spectrum_report.singular_values[1] >=
          reduced_spectrum_report.singular_values[2] > 0.0
    @test reduced_spectrum_report.branch_evidence["critical_mode"]["status"] ==
          :not_applicable
    @test reduced_spectrum_report.branch_evidence["complexity"]["jacobian_spectrum_mode"] ==
          "extremes"
    jacobian_validation_report = check_opf_operability(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_jacobian_validation=true))
    @test jacobian_validation_report.checks["jacobian_step_validation"].status == :pass
    @test jacobian_validation_report.branch_evidence["jacobian_step_validation"][
        "relative_error"] <= 1e-3
    analytic_validation_report = check_opf_operability(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_analytic_jacobian_validation=true))
    @test analytic_validation_report.checks["analytic_jacobian_validation"].status == :pass
    @test analytic_validation_report.branch_evidence["analytic_jacobian_validation"][
        "relative_error"] <= 1e-3
    analytic_validation_row = operability_snapshot_row(analytic_validation_report)
    @test analytic_validation_row.analytic_jacobian_validation_status == :pass
    @test analytic_validation_row.analytic_jacobian_validation_relative_error <= 1e-3
    analytic_rhs_report = check_opf_operability(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_analytic_sensitivity_validation=true))
    @test analytic_rhs_report.checks["analytic_load_scale_rhs_validation"].status == :pass
    @test analytic_rhs_report.branch_evidence["analytic_load_scale_rhs_validation"][
        "relative_error"] <= 1e-3
    analytic_rhs_row = operability_snapshot_row(analytic_rhs_report)
    @test analytic_rhs_row.analytic_load_scale_rhs_validation_status == :pass
    @test analytic_rhs_row.analytic_load_scale_rhs_validation_relative_error <= 1e-3
    sparse_spectrum_report = check_opf_operability(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            voltage_min=800.0, voltage_max=1100.0,
            compute_sensitivity=false,
            jacobian_spectrum=:extremes, jacobian_storage=:sparse,
            record_jacobian_pattern=true))
    @test sparse_spectrum_report.status == :pass
    @test issparse(sparse_spectrum_report.jacobian)
    @test sparse_spectrum_report.singular_values ≈
          reduced_spectrum_report.singular_values rtol=1e-6
    @test sparse_spectrum_report.branch_evidence["complexity"]["jacobian_storage_mode"] ==
          "sparse"
    @test sparse_spectrum_report.branch_evidence["complexity"]["jacobian_nonzero_count"] > 0
    sparse_pattern = sparse_spectrum_report.branch_evidence["complexity"]["jacobian_pattern"]
    @test length(sparse_pattern["rows"]) ==
          sparse_spectrum_report.branch_evidence["complexity"]["jacobian_nonzero_count"]
    @test length(sparse_pattern["columns"]) == length(sparse_pattern["rows"])
    sparse_unrecorded = check_opf_operability(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            voltage_min=800.0, voltage_max=1100.0,
            compute_sensitivity=false, jacobian_spectrum=:extremes,
            jacobian_storage=:sparse, record_jacobian_pattern=false))
    @test sparse_unrecorded.status == :pass
    @test sparse_unrecorded.branch_evidence["complexity"]["jacobian_pattern"] === nothing
    @test sparse_unrecorded.branch_evidence["complexity"]["jacobian_pattern_recorded"] === false
    @test OperabilitySpec(scaling_policy=SIUnitsScaling()).record_jacobian_pattern === false
    sparse_certificate_report = check_opf_operability(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            voltage_min=800.0, voltage_max=1100.0,
            compute_sensitivity=false,
            compute_fixed_point_certificate=true,
            jacobian_spectrum=:extremes, jacobian_storage=:sparse))
    @test sparse_certificate_report.status == :pass
    @test issparse(sparse_certificate_report.jacobian)
    @test sparse_certificate_report.checks["fixed_point_certificate"].status == :pass
    @test sparse_certificate_report.branch_evidence["fixed_point_certificate"]["zbus_storage_mode"] in
          ("implicit_sparse_factorization", "implicit_dense_factorization")
    certificate_row = operability_snapshot_row(certificate_report)
    @test certificate_row.fixed_point_certificate_status == :pass
    @test certificate_row.claim_statuses["certificates"] == :pass
    @test certificate_row.primary_check_count == certificate_row.check_count - 1
    @test certificate_row.primary_check_pass_count == certificate_row.check_pass_count - 1
    @test certificate_row.primary_check_inconclusive_count == certificate_row.check_inconclusive_count
    @test certificate_row.fixed_point_condition_margin > 0.0
    @test certificate_row.fixed_point_radius_condition_margin > 0.0
    @test certificate_row.fixed_point_condition_margin >
          certificate_row.fixed_point_radius_condition_margin
    @test certificate_row.fixed_point_max_condition_margin ==
          certificate_row.fixed_point_condition_margin
    @test certificate_row.fixed_point_local_region_status == :pass
    @test certificate_row.fixed_point_local_condition_margin > 0.0
    @test certificate_row.fixed_point_euclidean_region_status == :pass
    @test certificate_row.fixed_point_euclidean_condition_margin > 0.0
    # Every region reports the family-best margin under `*_condition_margin`
    # and its selected-radius margin under `*_radius_condition_margin`, so a
    # study table can compare the three regions on the same quantity.
    for (best, radius) in (
            (certificate_row.fixed_point_condition_margin,
             certificate_row.fixed_point_radius_condition_margin),
            (certificate_row.fixed_point_local_condition_margin,
             certificate_row.fixed_point_local_radius_condition_margin),
            (certificate_row.fixed_point_euclidean_condition_margin,
             certificate_row.fixed_point_euclidean_radius_condition_margin))
        @test best > 0.0
        @test radius > 0.0
        @test best >= radius
    end
    @test certificate_row.jacobian_spectrum_mode == "full"
    @test certificate_row.jacobian_storage_mode == "dense"
    @test certificate_row.jacobian_storage_bytes_estimate > 0
    @test certificate_row.zbus_storage_mode in
          ("implicit_dense_factorization", "implicit_sparse_factorization")
    direction = OperabilityStressDirection(:phase_selective;
        p_scale=1.0, q_scale=0.0, connection_weights=Dict("ld1" => [0.0]))
    stressed = operability_stress_network(net, 0.5, direction)
    @test stressed["load"]["ld1"]["p_nom"] == [0.0]
    @test stressed["load"]["ld1"]["q_nom"] == [0.0]
    stress_rows = operability_stress_rows(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_fixed_point_certificate=true),
        directions=[OperabilityStressDirection(:uniform),
            OperabilityStressDirection(:reactive_removed; p_scale=1.0, q_scale=0.0)],
        lambdas=[1.0, 0.0], solve=n -> solve_pf(n; per_unit=false))
    @test length(stress_rows) == 4
    @test [row.lambda for row in stress_rows] == [0.0, 1.0, 0.0, 1.0]
    @test all(row.status == :pass for row in stress_rows)
    @test all(row.endpoint_status == :pass for row in stress_rows)
    vararg_stress_rows = operability_stress_rows(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_fixed_point_certificate=true),
        directions=[OperabilityStressDirection(:vararg)], lambdas=[1.0],
        solve=(args...) -> solve_pf(args[1]; per_unit=false), solve_arity=1)
    @test only(vararg_stress_rows).status == :pass
    three_arg_stress_rows = operability_stress_rows(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_fixed_point_certificate=true),
        directions=[OperabilityStressDirection(:three_arg)], lambdas=[1.0],
        solve=(network, previous, direction) -> solve_pf(network; per_unit=false))
    @test only(three_arg_stress_rows).status == :pass
    int32_arity_rows = operability_stress_rows(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_fixed_point_certificate=true),
        directions=[OperabilityStressDirection(:int32_arity)], lambdas=[1.0],
        solve=(args...) -> solve_pf(args[1]; per_unit=false), solve_arity=Int32(1))
    @test only(int32_arity_rows).status == :pass
    bad_solution = deepcopy(pf)
    bad_solution["bus"]["bus1"]["1"]["vr"] = NaN
    model_error_rows = operability_stress_rows(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling()),
        directions=[OperabilityStressDirection(:bad_data)], lambdas=[1.0],
        solve=network -> bad_solution)
    @test only(model_error_rows).status == :inconclusive
    @test occursin("not finite", only(model_error_rows).error)
    @test_throws UndefVarError operability_stress_rows(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling()),
        directions=[OperabilityStressDirection(:broken)], lambdas=[1.0],
        solve=network -> definitely_missing_solver_name(network))
    @test_throws ArgumentError operability_stress_rows(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling()),
        directions=[OperabilityStressDirection(:bad_arity)], lambdas=[1.0],
        solve=network -> solve_pf(network; per_unit=false), solve_arity=5)
    stress_summary = operability_stress_summary(stress_rows)
    @test [row.direction for row in stress_summary] == [:reactive_removed, :uniform]
    @test all(row.status == :pass for row in stress_summary)
    @test all(row.boundary_status == :not_observed for row in stress_summary)
    @test all(isfinite(row.minimum_condition_margin) for row in stress_summary)
    failed_rows = [row.direction == :uniform && row.lambda == 1.0 ?
        merge(row, (status=:fail, endpoint_status=:fail,
                    message="declared voltage-limit boundary")) : row
        for row in stress_rows]
    failed_summary = operability_stress_summary(failed_rows)
    uniform_failed = only(filter(row -> row.direction == :uniform, failed_summary))
    @test uniform_failed.status == :fail
    @test uniform_failed.boundary_status == :fail
    @test uniform_failed.boundary_lambda == 1.0
    ensemble = operability_stress_ensemble_rows(
        Dict("base" => stress_rows, "failed" => failed_rows))
    @test length(ensemble) == 4
    @test ensemble[1].model == "base"
    @test any(row.model == "failed" && row.status == :fail for row in ensemble)
    @test isempty(operability_stress_summary(NamedTuple[]))
    @test_throws ArgumentError operability_stress_rows(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling()),
        directions=[OperabilityStressDirection(:duplicate),
            OperabilityStressDirection(:duplicate)], solve=n -> solve_pf(n; per_unit=false))
    @test_throws ArgumentError OperabilitySpec(
        scaling_policy=SIUnitsScaling(), jacobian_spectrum=:unknown)
    @test_throws ArgumentError OperabilitySpec(
        scaling_policy=SIUnitsScaling(), jacobian_storage=:sparse)
    critical = report.branch_evidence["critical_mode"]
    @test critical["status"] == :pass
    @test length(critical["left_vector"]) == 2 * length(report.state_nodes)
    @test length(critical["right_node_participation"]) == length(report.state_nodes)
    @test_throws ArgumentError OperabilitySpec(
        scaling_policy=SIUnitsScaling(), closure=:operational)

    validation_report = check_opf_operability(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_sensitivity_validation=true))
    @test validation_report.checks["load_scale_sensitivity_validation"].status == :pass
    validation = validation_report.sensitivities["validation"]["load_scale"]
    @test validation["absolute_error"] < validation["tolerance"]
    @test validation["plus_residual"] < 1e-6
    @test validation["minus_residual"] < 1e-6
    @test validation_report.checks["directional_sensitivity_validation"].status == :pass
    direction_validation = validation_report.sensitivities["validation"]["directions"]
    @test all(v["status"] == :pass for family in values(direction_validation)
              for v in values(family))
    validation_row = operability_snapshot_row(validation_report)
    @test validation_row.load_scale_sensitivity_validation_status == :pass
    @test validation_row.load_scale_sensitivity_validation_relative_error <= 1e-3
    @test validation_row.directional_sensitivity_validation_status == :pass
    @test validation_row.directional_sensitivity_validation_max_relative_error <= 1e-3

    bad = deepcopy(pf)
    bad["bus"]["bus1"]["1"]["vr"] += 10.0
    bad_report = check_opf_operability(net, bad; spec)
    @test bad_report.status == :fail
    @test bad_report.checks["endpoint"].status == :fail
    bad_row = operability_snapshot_row(bad_report; snapshot_id="bad_endpoint")
    @test bad_row.primary_check_fail_count > 0
    @test bad_row.primary_check_inconclusive_count == 0

    # The balanced fixture uses the phase ordering/convention shared with the
    # existing inverter symmetrical-component helper.
    net3 = inv_grid3_bal()
    pf3 = solve_pf(net3; per_unit=false)
    report3 = check_opf_operability(net3, pf3;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(), vuf_max=0.01))
    @test report3.status == :pass
    @test report3.checks["sequence_unbalance"].status == :pass
    @test report3.sequences["poc"]["vuf"] < 1e-4
    @test abs(report3.sequences["poc"]["v1"]) > 200.0
    sequence_sensitivity = report3.branch_evidence["sequence_sensitivity"]["buses"]["poc"]
    @test isfinite(sequence_sensitivity["positive_sequence_magnitude_derivative"])
    @test isfinite(sequence_sensitivity["vuf_derivative"])
    sequence_row = operability_snapshot_row(report3; snapshot_id="balanced")
    @test sequence_row.sequence_sensitivity_status == :available
    @test sequence_row.sequence_unbalance_limit == 0.01
    @test sequence_row.maximum_abs_positive_sequence_magnitude_derivative >= 0.0
    @test sequence_row.maximum_abs_negative_sequence_magnitude_derivative >= 0.0
    @test sequence_row.maximum_abs_vuf_derivative >= 0.0

    delta_net = inv_grid3_bal()
    delta_net["load"] = Dict("dΔ" => Dict{String,Any}(
        "bus" => "poc", "terminal_map" => ["a", "b", "c"],
        "configuration" => "DELTA", "p_nom" => [100.0, 100.0, 100.0],
        "q_nom" => [0.0, 0.0, 0.0]))
    delta_pf = solve_pf(delta_net; per_unit=false)
    delta_report = check_opf_operability(delta_net, delta_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling()))
    @test delta_report.status == :not_applicable
    @test length(delta_report.load_connections) == 3
    @test all(r["positive"] !== r["negative"] for r in values(delta_report.load_connections))
    delta_analytic = check_opf_operability(delta_net, delta_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_analytic_jacobian_validation=true))
    @test delta_analytic.checks["analytic_jacobian_validation"].status == :pass
    @test delta_analytic.branch_evidence["analytic_jacobian_validation"][
        "relative_error"] <= 1e-3
    delta_rhs_analytic = check_opf_operability(delta_net, delta_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_analytic_sensitivity_validation=true))
    @test delta_rhs_analytic.checks["analytic_load_scale_rhs_validation"].status == :pass
    @test delta_rhs_analytic.branch_evidence["analytic_load_scale_rhs_validation"][
        "relative_error"] <= 1e-3
    @test delta_report.provenance["operability"]["model_inventory"]["load_configurations"] ==
          ["DELTA"]
    delta_certificate = check_opf_operability(delta_net, delta_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_fixed_point_certificate=true))
    @test delta_certificate.checks["fixed_point_certificate"].status == :pass
    @test delta_certificate.branch_evidence["fixed_point_certificate"]["edge_count"] == 3
    @test length(delta_certificate.branch_evidence["fixed_point_certificate"]["region_radii"]) ==
          length(delta_certificate.state_nodes)
    unbalanced_delta_net = deepcopy(delta_net)
    unbalanced_delta_net["load"]["dΔ"]["p_nom"] = [100.0, 200.0, 300.0]
    unbalanced_delta_pf = solve_pf(unbalanced_delta_net; per_unit=false)
    unbalanced_delta_certificate = check_opf_operability(unbalanced_delta_net,
        unbalanced_delta_pf; spec=OperabilitySpec(
            scaling_policy=SIUnitsScaling(), compute_fixed_point_certificate=true))
    unbalanced_region = unbalanced_delta_certificate.branch_evidence[
        "fixed_point_certificate"]["region_radii"]
    @test unbalanced_delta_certificate.checks["fixed_point_certificate"].status == :pass
    @test length(unbalanced_region) == 3
    @test maximum(unbalanced_region) > minimum(unbalanced_region)

    # A floating-neutral WYE connection has one nonlinear edge mapped into
    # four free node states; exercise the Euclidean incidence bound without
    # assuming one edge per state.
    floating_net = inv_grid3_floating_neutral()
    floating_pf = solve_pf(floating_net; per_unit=false)
    floating_certificate = check_opf_operability(floating_net, floating_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_fixed_point_certificate=true))
    @test floating_certificate.checks["fixed_point_certificate"].status == :pass
    # The floating-neutral incidence has ||a||₂=√2; the assembly-level probe
    # below guards the corrected Euclidean bound for this multi-state edge.
    @test floating_certificate.checks["fixed_point_euclidean_region"].status == :pass
    @test length(floating_certificate.state_nodes) == 4
    floating_analytic = check_opf_operability(floating_net, floating_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_analytic_jacobian_validation=true))
    @test floating_analytic.checks["analytic_jacobian_validation"].status == :pass
    @test floating_analytic.branch_evidence["analytic_jacobian_validation"][
        "relative_error"] <= 1e-3
    floating_rhs_analytic = check_opf_operability(floating_net, floating_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_analytic_sensitivity_validation=true))
    @test floating_rhs_analytic.checks["analytic_load_scale_rhs_validation"].status == :pass
    @test floating_rhs_analytic.branch_evidence["analytic_load_scale_rhs_validation"][
        "relative_error"] <= 1e-3
    # A dedicated single-edge probe guards tightness of the Euclidean incidence
    # factor. Unlike the multi-edge four-wire smoke test below, this fixture
    # can align all nonlinear current variation with the one binding edge.
    floating_euclidean = floating_certificate.branch_evidence[
        "fixed_point_certificate"]["euclidean_region"]
    floating_lin = BMOPFTools.ybus_linearized(floating_net; fold=:constant_z)
    floating_vmap = PowerOptLab._operability_solution_map(floating_pf, floating_lin.nodes)
    floating_meta = PowerOptLab._operability_state_meta(floating_lin, floating_vmap,
        PowerOptLab._operability_source_buses(floating_net))
    floating_nf = length(floating_meta.free)
    floating_yll = ComplexF64.(floating_lin.Y[floating_meta.free, floating_meta.free])
    floating_yls = isempty(floating_meta.fixed) ? zeros(ComplexF64, floating_nf, 0) :
        ComplexF64.(floating_lin.Y[floating_meta.free, floating_meta.fixed])
    floating_factor = lu(floating_yll)
    floating_w = isempty(floating_meta.fixed) ? zeros(ComplexF64, floating_nf) :
        -(floating_factor \ (floating_yls * floating_meta.fixed_values))
    floating_map(vfree) = begin
        vfull = zeros(ComplexF64, length(floating_lin.nodes))
        vfull[floating_meta.fixed] = floating_meta.fixed_values
        vfull[floating_meta.free] = vfree
        floating_w + floating_factor \ ComplexF64.(floating_lin.i_comp(vfull)[floating_meta.free])
    end
    floating_sl = only(BMOPFTools.load_components(floating_net, "ld"))
    floating_free_index = Dict(gi => li for (li, gi) in enumerate(floating_meta.free))
    floating_pi = floating_lin.index[floating_sl.positive]
    floating_ni = floating_sl.negative === nothing ? 0 : floating_lin.index[floating_sl.negative]
    floating_a = zeros(Float64, floating_nf)
    haskey(floating_free_index, floating_pi) && (floating_a[floating_free_index[floating_pi]] += 1.0)
    haskey(floating_free_index, floating_ni) && (floating_a[floating_free_index[floating_ni]] -= 1.0)
    floating_dv0 = (floating_pi == 0 ? 0.0im : floating_w[floating_free_index[floating_pi]]) -
        (floating_ni == 0 ? 0.0im : floating_w[floating_free_index[floating_ni]])
    floating_phase = floating_dv0 / abs(floating_dv0)
    floating_pack(v) = vcat(real.(v), imag.(v))
    floating_unpack(z) = ComplexF64.(z[1:floating_nf] .+ im .* z[floating_nf+1:end])
    floating_probe_factors = (floating_phase, -floating_phase,
        im * floating_phase, -im * floating_phase)
    floating_probe_norms = Float64[]
    for factor in floating_probe_factors
        floating_probe = floating_w .+ (0.999 * floating_euclidean["radius"]) .*
            ComplexF64.(floating_a ./ norm(floating_a)) .* factor
        floating_probe_jacobian = finite_difference_jacobian(
            z -> floating_pack(floating_map(floating_unpack(z))),
            floating_pack(floating_probe); step=1e-6)
        push!(floating_probe_norms, opnorm(floating_probe_jacobian, 2))
    end
    @test maximum(floating_probe_norms) <=
          floating_euclidean["contraction_factor"] * (1.0 + 1e-3)
    @test maximum(floating_probe_norms) >= floating_euclidean["contraction_factor"] / 1.3

    four_wire_net = operability_four_wire_radial()
    four_wire_pf = solve_pf(four_wire_net; per_unit=false)
    four_wire_report = check_opf_operability(four_wire_net, four_wire_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            voltage_min=180.0, voltage_max=280.0,
            compute_fixed_point_certificate=true))
    @test four_wire_report.status == :pass
    @test four_wire_report.checks["fixed_point_certificate"].status == :pass
    @test length(four_wire_report.state_nodes) == 8
    @test four_wire_report.branch_evidence["fixed_point_certificate"]["edge_count"] == 3
    four_wire_extremes = check_opf_operability(four_wire_net, four_wire_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            voltage_min=180.0, voltage_max=280.0,
            compute_sensitivity=false, jacobian_spectrum=:extremes))
    @test four_wire_extremes.checks["jacobian_regular"].status == :pass
    @test four_wire_extremes.singular_values ≈
          [first(four_wire_report.singular_values), last(four_wire_report.singular_values)] rtol=1e-5
    @test four_wire_extremes.branch_evidence["complexity"]["jacobian_spectrum_effective_mode"] ==
          "extremes"

    # Assembly-level regression: on a lightly loaded copy of the multi-bus
    # four-wire fixture, probe several phase-rotated incidence directions near
    # the lower connection-voltage boundary and ensure the reported q bounds
    # the fixed-point map's real Jacobian. The non-zero source angles matter.
    four_wire_light_net = operability_stress_network(four_wire_net, 0.05,
        OperabilityStressDirection(:light))
    four_wire_light_pf = solve_pf(four_wire_light_net; per_unit=false)
    four_wire_light = check_opf_operability(four_wire_light_net, four_wire_light_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_fixed_point_certificate=true))
    euclidean = four_wire_light.branch_evidence["fixed_point_certificate"]["euclidean_region"]
    @test euclidean["status"] == :pass
    lin_light = BMOPFTools.ybus_linearized(four_wire_light_net; fold=:constant_z)
    vmap_light = PowerOptLab._operability_solution_map(four_wire_light_pf, lin_light.nodes)
    meta_light = PowerOptLab._operability_state_meta(lin_light, vmap_light,
        PowerOptLab._operability_source_buses(four_wire_light_net))
    nf_light = length(meta_light.free)
    yll_light = ComplexF64.(lin_light.Y[meta_light.free, meta_light.free])
    yls_light = ComplexF64.(lin_light.Y[meta_light.free, meta_light.fixed])
    yll_factor_light = lu(yll_light)
    w_light = -(yll_factor_light \ (yls_light * meta_light.fixed_values))
    map_light(vfree) = begin
        vfull = zeros(ComplexF64, length(lin_light.nodes))
        vfull[meta_light.fixed] = meta_light.fixed_values
        vfull[meta_light.free] = vfree
        w_light + yll_factor_light \ ComplexF64.(lin_light.i_comp(vfull)[meta_light.free])
    end
    sl_light = only(BMOPFTools.load_components(four_wire_light_net, "la"))
    a_light = zeros(Float64, nf_light)
    free_index_light = Dict(gi => li for (li, gi) in enumerate(meta_light.free))
    pi_light = lin_light.index[sl_light.positive]
    ni_light = lin_light.index[sl_light.negative]
    haskey(free_index_light, pi_light) && (a_light[free_index_light[pi_light]] += 1.0)
    haskey(free_index_light, ni_light) && (a_light[free_index_light[ni_light]] -= 1.0)
    dv0_light = (haskey(free_index_light, pi_light) ? w_light[free_index_light[pi_light]] : 0.0im) -
        (haskey(free_index_light, ni_light) ? w_light[free_index_light[ni_light]] : 0.0im)
    phase_light = dv0_light / abs(dv0_light)
    pack_light(v) = vcat(real.(v), imag.(v))
    unpack_light(z) = ComplexF64.(z[1:nf_light] .+ im .* z[nf_light+1:end])
    probe_factors = (phase_light, -phase_light, im * phase_light, -im * phase_light)
    probe_norms = Float64[]
    for factor in probe_factors
        probe = w_light .+ (0.999 * euclidean["radius"]) .*
            ComplexF64.(a_light ./ norm(a_light)) .* factor
        map_jacobian = finite_difference_jacobian(
            z -> pack_light(map_light(unpack_light(z))), pack_light(probe); step=1e-6)
        push!(probe_norms, opnorm(map_jacobian, 2))
    end
    @test maximum(probe_norms) <= euclidean["contraction_factor"] * (1.0 + 1e-3)

    helm_report = check_opf_operability(net, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(), compute_helm=true))
    @test helm_report.checks["helm_reachability"].status == :pass
    @test helm_report.branch_evidence["reachability"]["base"] == "energized_no_load_germ"
    @test helm_report.branch_evidence["reachability"]["endpoint_mismatch"] < 1e-4
    helm_row = operability_snapshot_row(helm_report; snapshot_id="helm")
    @test helm_row.helm_reachability_status == :pass
    @test helm_row.claim_statuses["reachability"] == :pass
    @test helm_row.helm_endpoint_mismatch < helm_row.helm_endpoint_limit
    @test helm_row.helm_common_node_count > 0

    current_net = single_bus_net(pload=100.0)
    current_net["load"]["ld1"]["model"] = "constant_current"
    current_net["load"]["ld1"]["v_nom"] = [1000.0]
    current_pf = solve_pf(current_net; per_unit=false)
    current_report = check_opf_operability(current_net, current_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(), compute_helm=true))
    # Constant-current laws are inside the HELM scope (reflected-modulus
    # recursion), so the reachability cross-check now runs and agrees.
    @test current_report.checks["helm_reachability"].status == :pass
    @test current_report.branch_evidence["reachability"]["endpoint_mismatch"] < 1e-4
    current_certificate = check_opf_operability(current_net, current_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_fixed_point_certificate=true))
    @test current_certificate.checks["fixed_point_certificate"].status == :pass
    @test current_certificate.branch_evidence["fixed_point_certificate"]["contraction_factor"] < 1.0
    @test current_certificate.branch_evidence["fixed_point_certificate"][
        "law_bound_validation"]["status"] == :pass

    for model in ("zip", "exponential")
        model_net = single_bus_net(pload=100.0)
        load = model_net["load"]["ld1"]
        load["model"] = model
        load["v_nom"] = [1000.0]
        if model == "zip"
            load["alpha_z"] = [0.0]; load["alpha_i"] = [0.0]
            load["alpha_p"] = [1.0]; load["beta_z"] = [0.0]
            load["beta_i"] = [0.0]; load["beta_p"] = [1.0]
        else
            load["gamma_p"] = [1.5]; load["gamma_q"] = [1.5]
        end
        model_pf = solve_pf(model_net; per_unit=false)
        model_certificate = check_opf_operability(model_net, model_pf;
            spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
                compute_fixed_point_certificate=true))
        @test model_certificate.checks["fixed_point_certificate"].status == :pass
        @test model_certificate.branch_evidence["fixed_point_certificate"]["edge_count"] == 1
        @test model_certificate.branch_evidence["fixed_point_certificate"][
            "law_bound_validation"]["status"] == :pass
    end

    for model in ("constant_current", "constant_impedance")
        model_net = single_bus_net(pload=100.0)
        model_net["load"]["ld1"]["model"] = model
        model_net["load"]["ld1"]["v_nom"] = [1000.0]
        model_pf = solve_pf(model_net; per_unit=false)
        model_report = check_opf_operability(model_net, model_pf;
            spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
                compute_sensitivity_validation=true,
                compute_analytic_sensitivity_validation=true))
        @test model_report.status == :not_applicable
        @test model_report.provenance["operability"]["model_inventory"]["load_models"] == [model]
        @test model_report.checks["load_scale_sensitivity_validation"].status == :pass
        @test model_report.checks["directional_sensitivity_validation"].status == :pass
        @test model_report.checks["analytic_load_scale_rhs_validation"].status == :pass
        model_trace = continue_opf_operability(model_net, model_pf;
            spec=OperabilitySpec(scaling_policy=SIUnitsScaling()),
            continuation=OperabilityContinuationSpec(initial_step=0.2))
        @test model_trace.status == :pass
        @test last(model_trace.lambdas) == 1.0
    end

    q_only_net = single_bus_net(pload=0.0)
    # The upstream load contract requires one P and Q entry per coil. A
    # reactive-only load declares zero active power rather than a missing coil.
    q_only_net["load"]["ld1"]["p_nom"] = [0.0]
    q_only_net["load"]["ld1"]["q_nom"] = [100.0]
    q_only_pf = solve_pf(q_only_net; per_unit=false)
    q_only_report = check_opf_operability(q_only_net, q_only_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            voltage_min=800.0, voltage_max=1100.0))
    @test haskey(q_only_report.sensitivities["directions"], "Q")
    @test haskey(q_only_report.sensitivities["directions"]["Q"], "ld1/1")

    trace = continue_opf_operability(net, pf;
        spec=spec,
        continuation=OperabilityContinuationSpec(initial_step=0.2, max_step=0.25))
    @test trace.status == :pass
    @test first(trace.lambdas) == 0.0
    @test last(trace.lambdas) == 1.0
    @test trace.endpoint_match === true
    @test trace.endpoint_distance < 1e-4
    @test maximum(trace.residuals) < 1e-5
    @test trace.provenance["continuation"]["pseudo_arclength"] === false
    @test trace.provenance["continuation"]["jacobian_method"] ==
          "analytic_native_static"
    @test trace.provenance["continuation"]["lambda_forcing_method"] ==
          "finite_difference"
    @test trace.provenance["continuation"]["analytic_jacobian_validation"]["status"] == :pass
    @test trace.provenance["continuation"]["analytic_load_scale_validation"]["status"] == :pass
    @test trace.provenance["continuation"]["analytic_load_scale_validation"]["relative_error"] <= 1e-3
    @test_throws ArgumentError OperabilityContinuationSpec(initial_step=0.01, min_step=0.1)

    pseudo_trace = continue_opf_operability_pseudo_arclength(net, pf;
        spec=spec,
        continuation=OperabilityPseudoArclengthSpec(
            initial_step=0.05, max_step=0.1, target_lambda_tol=0.01))
    @test pseudo_trace.status == :pass
    @test first(pseudo_trace.lambdas) == 0.0
    @test abs(last(pseudo_trace.lambdas) - 1.0) <= 0.01
    @test pseudo_trace.endpoint_match === true
    @test pseudo_trace.endpoint_distance < 1e-4
    @test maximum(pseudo_trace.residuals) < 1e-5
    @test pseudo_trace.provenance["continuation"]["pseudo_arclength"] === true
    @test pseudo_trace.provenance["continuation"]["lambda_forcing_method"] ==
          "analytic_native_static"
    @test pseudo_trace.provenance["continuation"]["jacobian_method"] ==
          "analytic_native_static"
    @test pseudo_trace.provenance["continuation"]["analytic_jacobian_validation"]["status"] == :pass
    @test pseudo_trace.provenance["continuation"]["analytic_load_scale_validation"]["status"] == :pass
    @test pseudo_trace.provenance["continuation"]["analytic_load_scale_validation"]["relative_error"] <= 1e-3
    @test all(>(0.0), pseudo_trace.provenance["continuation"]["arclength_state_scale"])
    @test !isempty(pseudo_trace.provenance["continuation"]["curvature_history"])
    @test all(isfinite, pseudo_trace.provenance["continuation"]["curvature_history"])
    @test length(pseudo_trace.provenance["continuation"]["curvature_history"]) ==
          length(pseudo_trace.provenance["continuation"]["arclength_steps"])
    @test pseudo_trace.provenance["continuation"]["curvature_control"] ==
          Dict("low" => 2.0, "high" => 5.0)
    pseudo_rows = operability_continuation_rows(pseudo_trace)
    @test length(pseudo_rows) == length(pseudo_trace.lambdas)
    @test pseudo_rows[1].index == 1
    @test pseudo_rows[1].lambda == 0.0
    @test pseudo_rows[1].jacobian_method == "analytic_native_static"
    @test pseudo_rows[1].lambda_forcing_method == "analytic_native_static"
    @test pseudo_rows[1].analytic_jacobian_validation_status == :pass
    @test pseudo_rows[1].analytic_jacobian_validation_relative_error <= 1e-3
    @test pseudo_rows[1].analytic_load_scale_validation_status == :pass
    @test pseudo_rows[1].analytic_load_scale_validation_relative_error <= 1e-3
    @test isnan(pseudo_rows[1].curvature)
    @test [row.lambda for row in pseudo_rows] == pseudo_trace.lambdas
    @test pseudo_trace.provenance["continuation"]["margin"]["status"] == :not_observed
    @test_throws ArgumentError OperabilityPseudoArclengthSpec(initial_step=0.01,
                                                               min_step=0.1)
    @test_throws ArgumentError OperabilityPseudoArclengthSpec(
        curvature_low=2.0, curvature_high=1.0)
    @test_throws ArgumentError OperabilityPseudoArclengthSpec(lambda_min=1.0)

    # Analytic two-bus resistive feeder: P = V(E - V) / R has a high branch
    # at 600 V and a low branch at 400 V for P = 2.4 MW.  Both are valid
    # equilibria, but only the high branch is connected to the energized germ
    # before the λ=1 target crossing.
    nose_net = single_bus_net(pload=2.4e6)
    nose_pf = solve_pf(nose_net; per_unit=false)
    @test nose_pf["bus"]["bus1"]["1"]["vr"] ≈ 600.0 atol=1e-6
    nose_trace = continue_opf_operability_pseudo_arclength(nose_net, nose_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling()),
        continuation=OperabilityPseudoArclengthSpec(
            initial_step=0.05, max_step=0.1, max_steps=40, target_lambda_tol=0.01))
    @test nose_trace.status == :pass
    @test nose_trace.endpoint_match === true
    @test any(get(event, "kind", "") == "target_crossing" for event in nose_trace.events)
    @test any(get(event, "kind", "") == "target_refinement" &&
              get(event, "status", nothing) == :pass for event in nose_trace.events)

    low_solution = deepcopy(nose_pf)
    low_solution["bus"]["bus1"]["1"]["vr"] = 400.0
    low_report = check_opf_operability(nose_net, low_solution;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling()))
    @test low_report.status == :not_applicable
    @test low_report.branch_evidence["dP_dV"]["connections"]["ld1/1"]["classification"] ==
          "positive_low_side_indicator"
    low_certificate_report = check_opf_operability(nose_net, low_solution;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
            compute_fixed_point_certificate=true))
    @test low_certificate_report.checks["fixed_point_certificate"].status == :inconclusive
    @test low_certificate_report.checks["fixed_point_local_region"].status == :inconclusive
    @test low_certificate_report.checks["fixed_point_euclidean_region"].status == :inconclusive
    @test low_certificate_report.branch_evidence["fixed_point_certificate"][
        "candidate_inside_region"] === false
    low_trace = continue_opf_operability_pseudo_arclength(nose_net, low_solution;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling()),
        continuation=OperabilityPseudoArclengthSpec(
            initial_step=0.05, max_step=0.1, max_steps=40, target_lambda_tol=0.01))
    @test low_trace.status == :fail
    @test low_trace.endpoint_match === false
    @test low_trace.endpoint_distance ≈ 200.0 atol=1e-6
    @test any(get(event, "kind", "") == "target_refinement" &&
              get(event, "status", nothing) == :pass for event in low_trace.events)

    stress_trace = continue_opf_operability_pseudo_arclength(nose_net, nose_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling()),
        continuation=OperabilityPseudoArclengthSpec(
            initial_step=0.05, max_step=0.1, max_steps=40),
        stop_at_target=false)
    @test stress_trace.status == :pass
    @test stress_trace.provenance["continuation"]["stop_at_target"] === false
    @test stress_trace.provenance["continuation"]["lambda_min"] == 0.0
    @test count(event -> get(event, "kind", "") == "target_crossing",
                stress_trace.events) == 2
    @test count(event -> get(event, "kind", "") == "target_refinement" &&
                         get(event, "status", nothing) == :pass,
                stress_trace.events) == 2
    @test any(get(event, "kind", "") == "model_domain_failure" &&
              get(event, "status", nothing) == :pass for event in stress_trace.events)
    @test last(stress_trace.lambdas) == 0.0
    fold_events = filter(event -> get(event, "kind", "") == "fold_candidate",
                         stress_trace.events)
    @test !isempty(fold_events)
    localized_fold = fold_events[1]["fold_localization"]
    @test localized_fold["status"] == :pass
    @test localized_fold["jacobian_method"] == "analytic_native_static"
    @test localized_fold["analytic_jacobian_validation"]["status"] == :pass
    @test localized_fold["lambda"] ≈ 25 / 24 atol=1e-6
    @test localized_fold["sigma_min"] < 1e-7
    @test stress_trace.provenance["continuation"]["margin"]["mechanism"] == :fold_candidate
    @test stress_trace.provenance["continuation"]["margin"]["lambda"] ≈ 25 / 24 atol=1e-6
    @test stress_trace.provenance["continuation"]["margin"]["parameter_margin"] ≈ 1 / 24 atol=1e-6
    @test operability_continuation_margin(stress_trace)["lambda"] ≈ 25 / 24 atol=1e-6
    @test solve_diagnostics(stress_trace).margin["mechanism"] == :fold_candidate
    stress_rows = operability_continuation_rows(stress_trace)
    @test any(:fold_candidate in row.event_kinds for row in stress_rows)
    @test count(:target_crossing in row.event_kinds for row in stress_rows) == 2
    @test_throws ArgumentError operability_continuation_margin(stress_trace;
                                                               reference_lambda=0.0)

    limit_trace = continue_opf_operability_pseudo_arclength(nose_net, nose_pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(), voltage_min=800.0),
        continuation=OperabilityPseudoArclengthSpec(
            initial_step=0.05, max_step=0.1, max_steps=40),
        stop_on_voltage_limit=true)
    @test limit_trace.status == :fail
    @test limit_trace.provenance["continuation"]["stop_on_voltage_limit"] === true
    @test any(get(event, "kind", "") == "voltage_limit" for event in limit_trace.events)
    @test last(limit_trace.lambdas) < 1.0
    @test limit_trace.provenance["continuation"]["margin"]["mechanism"] == :voltage_limit
    @test limit_trace.provenance["continuation"]["margin"]["pre_reference"] === true

    fold_guess = deepcopy(nose_pf)
    fold_guess["bus"]["bus1"]["1"]["vr"] = 500.0
    fold = locate_opf_operability_fold(nose_net, fold_guess;
        lambda=1.04, spec=OperabilitySpec(scaling_policy=SIUnitsScaling()))
    @test fold.status == :pass
    @test fold.lambda ≈ 25 / 24 atol=1e-7
    @test fold.node_voltages[("bus1", "1")] ≈ 500.0 + 0.0im atol=1e-5
    @test fold.residual_norm < 1e-8
    @test fold.sigma_min < 1e-8
    @test fold.critical_mode["coordinate_order"] == "[real(state_nodes); imag(state_nodes)]"
    @test fold.provenance["fold_localization"]["equations"] == "F=0,Jv=0,norm(v)=1"
    @test fold.provenance["fold_localization"]["jacobian_method"] ==
          "analytic_native_static"
    @test fold.provenance["fold_localization"]["analytic_jacobian_validation"]["status"] == :pass

    # Scope exclusions are explicit evidence rather than a silent partial pass.
    ibr_net = doe_ibr_feeder()
    # solve_pf requires a fixed IBR active-power setpoint. The candidate only
    # has to exist: the checks below stop at the scope audit.
    ibr_pf_net = deepcopy(ibr_net)
    ibr_pf_net["ibr"]["pv1"]["p_max"] = [0.0]
    ibr_pf = solve_pf(ibr_pf_net; per_unit=false)
    ibr_scope_audit = operability_scope_audit(ibr_net)
    @test ibr_scope_audit["status"] == :not_applicable
    @test ibr_scope_audit["ibr_count"] == 1
    @test ibr_scope_audit["control_closure"] == "outside_native_static_seam"
    @test any(occursin("IBR", reason) for reason in ibr_scope_audit["unsupported_reasons"])
    ibr_report = check_opf_operability(ibr_net, ibr_pf; spec)
    @test ibr_report.status == :not_applicable
    @test !isempty(ibr_report.unsupported)
    @test ibr_report.checks["scope"].status == :not_applicable
    @test ibr_report.provenance["operability"]["status"] == :not_applicable
    ibr_row = operability_snapshot_row(ibr_report; snapshot_id="ibr")
    @test ibr_row.scope_status == :not_applicable
    @test ibr_row.control_closure == "outside_native_static_seam"
    @test ibr_row.topology_has_voltage_source === true
    @test ibr_row.unsupported_reasons == ibr_report.unsupported
    @test any(occursin("IBR", reason) for reason in ibr_report.unsupported)
    ibr_trace = continue_opf_operability(ibr_net, ibr_pf; spec=spec)
    @test ibr_trace.status == :not_applicable
    @test ibr_trace.events[1]["kind"] == "unsupported_physics"
    ibr_pseudo_trace = continue_opf_operability_pseudo_arclength(
        ibr_net, ibr_pf; spec=spec)
    @test ibr_pseudo_trace.status == :not_applicable
    @test ibr_pseudo_trace.events[1]["kind"] == "unsupported_physics"
    ibr_fold = locate_opf_operability_fold(ibr_net, ibr_pf;
        spec=spec, lambda=1.0)
    @test ibr_fold.status == :not_applicable
    @test_throws ArgumentError locate_opf_operability_fold(
        net, pf; spec=spec, lambda=0.0)

    unsupported_config_net = deepcopy(net)
    unsupported_config_net["load"]["ld1"]["configuration"] = "BOGUS"
    unsupported_config_report = check_opf_operability(unsupported_config_net, pf; spec)
    @test unsupported_config_report.status == :not_applicable
    @test unsupported_config_report.checks["scope"].status == :not_applicable
    @test any(occursin("unsupported configuration", reason)
              for reason in unsupported_config_report.unsupported)
    @test unsupported_config_report.provenance["operability"]["model_inventory"][
        "load_configurations"] == ["BOGUS"]
end

# Closed-form two-terminal feeder: a constant-power load P between phase and a
# floating neutral, supplied from E through a loop resistance R. The load
# voltage U solves U^2 - E*U + R*P = 0, so the fold is at P = E^2/(4R) and a
# voltage limit U = u*E is met at P = u*(1-u)*E^2/R. None of the expected
# values below is produced by the code under test.
@testset "post-OPF operability closed-form two-terminal feeder" begin
    source_voltage = 230.0                      # V
    loop_resistance = 0.10                      # ohm, 0.05 phase + 0.05 neutral
    feeder(power_w) = parse_bmopf("""
    {"bus": {"grid": {"terminal_names": ["1", "n"],
                      "perfectly_grounded_terminals": ["n"]},
             "loadbus": {"terminal_names": ["1", "n"]}},
     "voltage_source": {"supply": {"bus": "grid", "terminal_map": ["1"],
         "v_magnitude": [$source_voltage], "v_angle": [0.0]}},
     "linecode": {"cable": {"R_series_1_1": 0.05, "R_series_2_2": 0.05}},
     "line": {"service": {"bus_from": "grid", "bus_to": "loadbus",
         "terminal_map_from": ["1", "n"], "terminal_map_to": ["1", "n"],
         "linecode": "cable", "length": 1.0}},
     "load": {"demand": {"bus": "loadbus", "terminal_map": ["1", "n"],
         "configuration": "SINGLE_PHASE", "model": "constant_power",
         "p_nom": [$power_w], "q_nom": [0.0]}}}
    """; from_string=true)
    si(; kwargs...) = OperabilitySpec(; scaling_policy=SIUnitsScaling(), kwargs...)
    high_root(power_w) = (source_voltage +
        sqrt(source_voltage^2 - 4loop_resistance * power_w)) / 2
    low_root(power_w) = source_voltage - high_root(power_w)
    # The state is one complex phase and one complex neutral potential. For a
    # purely resistive loop the candidate is real and splits the drop equally.
    candidate(solution, load_voltage) = begin
        point = deepcopy(solution)
        neutral = (source_voltage - load_voltage) / 2
        point["bus"]["loadbus"]["1"]["vr"] = source_voltage - neutral
        point["bus"]["loadbus"]["n"]["vr"] = neutral
        point["bus"]["loadbus"]["1"]["vi"] = 0.0
        point["bus"]["loadbus"]["n"]["vi"] = 0.0
        point
    end
    # Singular values are compared with the dense SVD of the same matrix; the
    # reduced estimator stops at a relative Ritz residual of 1e-7.
    estimator_rtol = 1e-6

    @testset "reduced spectrum matches the dense SVD" begin
        # A uniform Krylov start vector is orthogonal to the antisymmetric
        # singular vector of these matrices and returns 2 for both extremes.
        symmetric = [3.0 1.0; 1.0 3.0]
        @test PowerOptLab._operability_extreme_singular_values(
            symmetric, lu(symmetric)) ≈ [4.0, 2.0] rtol=estimator_rtol
        block = [2.0 0 0 0; 0 2 0 0; 0 0 3 -1; 0 0 -1 3]
        @test PowerOptLab._operability_extreme_singular_values(
            block, lu(block)) ≈ [4.0, 2.0] rtol=estimator_rtol
        # Beyond the iteration budget the result is a converged Ritz estimate.
        wide = Matrix(Diagonal(collect(range(1.0, 5.0; length=40))))
        @test PowerOptLab._operability_extreme_singular_values(
            wide, lu(wide); max_iterations=30) ≈ [5.0, 1.0] rtol=estimator_rtol
        for power_w in (2000.0, 40000.0, 100000.0)
            net = feeder(power_w)
            pf = solve_pf(net; per_unit=false)
            @test pf["termination_status"] in ("LOCALLY_SOLVED", "OPTIMAL")
            full = check_opf_operability(net, pf; spec=si())
            for storage in (:dense, :sparse)
                reduced = check_opf_operability(net, pf;
                    spec=si(jacobian_spectrum=:extremes, jacobian_storage=storage))
                @test reduced.singular_values ≈
                    [first(full.singular_values), last(full.singular_values)] rtol=estimator_rtol
                @test reduced.condition_number ≈ full.condition_number rtol=estimator_rtol
            end
        end
    end

    @testset "singular sparse Jacobian is inconclusive, not an exception" begin
        net = feeder(2000.0)
        pf = solve_pf(net; per_unit=false)
        # A bus with no branch gives the Jacobian exactly zero rows.
        net["bus"]["island"] = Dict{String,Any}("terminal_names" => ["1", "n"])
        pf["bus"]["island"] = Dict{String,Any}(
            terminal => Dict{String,Any}("vr" => 0.0, "vi" => 0.0)
            for terminal in ("1", "n"))
        report = check_opf_operability(net, pf;
            spec=si(jacobian_spectrum=:extremes, jacobian_storage=:sparse))
        @test report.status == :inconclusive
        @test report.checks["jacobian_regular"].status == :inconclusive
        @test isempty(report.singular_values)
        @test report.checks["load_scale_sensitivity"].status == :not_applicable
        @test report.branch_evidence["complexity"]["sensitivity_direction_count"] == 0
        dense = check_opf_operability(net, pf; spec=si())
        @test dense.checks["jacobian_regular"].status == :inconclusive
        @test last(dense.singular_values) == 0.0
    end

    @testset "voltage limit, fold and both branches" begin
        power_w = 40000.0
        fold_lambda = source_voltage^2 / (4loop_resistance * power_w)       # 3.30625
        limit_lambda = 0.95 * 0.05 * source_voltage^2 /
            (loop_resistance * power_w)                                     # 0.6281875
        net = feeder(power_w)
        pf = solve_pf(net; per_unit=false)
        @test pf["termination_status"] in ("LOCALLY_SOLVED", "OPTIMAL")
        limits = si(voltage_min=0.95source_voltage, voltage_max=1.05source_voltage,
                    compute_helm=true)

        # High-voltage root: 211.05 V is below the 218.5 V limit, so the
        # snapshot fails on the voltage claim while every other check passes.
        report = check_opf_operability(net, pf; spec=limits)
        @test report.status == :fail
        @test report.checks["terminal_voltage_bounds"].status == :fail
        @test report.checks["endpoint"].status == :pass
        @test report.checks["helm_reachability"].status == :pass
        # Solved voltage against the closed form: solver convergence, in volts.
        @test report.load_connections["demand/1"]["magnitude"] ≈
            high_root(power_w) atol=1e-6 rtol=0
        high = report.branch_evidence["dP_dV"]["connections"]["demand/1"]
        @test high["classification"] == "negative_high_side_indicator"
        # dP/dU = (E - 2U)/R in W/V; the tangent uses a finite-difference
        # load-scale forcing with a relative step of 1e-5.
        @test high["path_dP_dV"] ≈
            (source_voltage - 2high_root(power_w)) / loop_resistance rtol=1e-6

        # Low-voltage root of the same equations: a valid, regular equilibrium
        # that HELM does not reach from the energized no-load state.
        low_report = check_opf_operability(net, candidate(pf, low_root(power_w));
            spec=si(compute_helm=true, compute_fixed_point_certificate=true))
        @test low_report.checks["endpoint"].status == :pass
        @test low_report.checks["jacobian_regular"].status == :pass
        @test low_report.checks["helm_reachability"].status == :fail
        @test low_report.checks["fixed_point_certificate"].status == :inconclusive
        @test low_report.status == :fail
        low = low_report.branch_evidence["dP_dV"]["connections"]["demand/1"]
        @test low["classification"] == "positive_low_side_indicator"
        @test low["path_dP_dV"] ≈
            (source_voltage - 2low_root(power_w)) / loop_resistance rtol=1e-6

        # The limit event is the first accepted point beyond the limit; the
        # closed-form crossing lies inside the recorded bracket.
        natural = continue_opf_operability(net, pf; spec=limits)
        natural_margin = operability_continuation_margin(natural)
        @test natural_margin["mechanism"] == :voltage_limit
        @test natural_margin["lambda_bracket"][1] < limit_lambda <=
            natural_margin["lambda_bracket"][2]
        @test natural_margin["lambda_bracket"][2] == natural_margin["lambda"]
        @test natural_margin["pre_reference"]

        stress = continue_opf_operability_pseudo_arclength(net, pf; spec=limits,
            continuation=OperabilityPseudoArclengthSpec(max_steps=400),
            stop_at_target=false)
        stress_margin = operability_continuation_margin(stress)
        @test stress_margin["mechanism"] == :voltage_limit
        @test stress_margin["lambda_bracket"][1] < limit_lambda <=
            stress_margin["lambda_bracket"][2]
        folds = [event for event in stress.events if event["kind"] == "fold_candidate"]
        @test length(folds) == 1
        localized = only(folds)["fold_localization"]
        @test localized["status"] == :pass
        # Bordered equations are solved to 1e-8 in scaled residual; the fold
        # load scale is dimensionless.
        @test localized["lambda"] ≈ fold_lambda atol=1e-8 rtol=0
        @test maximum(stress.lambdas) <= fold_lambda + 1e-8
        # Without declared limits the first boundary on the trace is the fold.
        unlimited = continue_opf_operability_pseudo_arclength(net, pf; spec=si(),
            continuation=OperabilityPseudoArclengthSpec(max_steps=400),
            stop_at_target=false)
        fold_margin = operability_continuation_margin(unlimited)
        @test fold_margin["mechanism"] == :fold_candidate
        @test fold_margin["lambda"] ≈ fold_lambda atol=1e-8 rtol=0
        @test fold_margin["lambda_bracket"] == (fold_margin["lambda"], fold_margin["lambda"])
        @test fold_margin["relative_margin"] ≈ fold_lambda - 1 atol=1e-8 rtol=0
        @test operability_continuation_margin(
            continue_opf_operability(net, pf; spec=si()))["lambda_bracket"] === (NaN, NaN)
    end

    @testset "analytic Jacobian comparison uses the scaled coordinates" begin
        # With a 230 V voltage base and a 1 A current base the scaled and the
        # unscaled Jacobian differ by a factor of 230, so comparing one with
        # the other reports a relative error near 1 instead of the
        # finite-difference truncation error.
        net = feeder(40000.0)
        pf = solve_pf(net; per_unit=false)
        bases = Dict(bus => (voltage=230.0, current=1.0) for bus in ("grid", "loadbus"))
        for storage in (:dense, :sparse)
            report = check_opf_operability(net, pf; spec=OperabilitySpec(
                scaling_policy=ClassicPerUnitScaling(1.0e6), scaling_bases=bases,
                compute_analytic_jacobian_validation=true,
                jacobian_storage=storage,
                jacobian_spectrum=storage === :sparse ? :extremes : :full))
            validation = report.checks["analytic_jacobian_validation"]
            @test validation.status == :pass
            # Central differences at a relative step of 1e-6 on a residual
            # that is quadratic-rational in the voltage agree to far better
            # than the 1e-3 acceptance tolerance.
            @test validation.value <= 1e-6
        end
    end
end

# The two no-load-centered regions certify the same claim, so one passing is
# enough. At 80 % of maximum power (105.8 kW) on the closed-form feeder the
# componentwise region contains the solution and the Euclidean ball does not.
@testset "post-OPF operability alternative certificate regions" begin
    feeder = parse_bmopf("""
    {"bus": {"grid": {"terminal_names": ["1", "n"],
                      "perfectly_grounded_terminals": ["n"]},
             "loadbus": {"terminal_names": ["1", "n"]}},
     "voltage_source": {"supply": {"bus": "grid", "terminal_map": ["1"],
         "v_magnitude": [230.0], "v_angle": [0.0]}},
     "linecode": {"cable": {"R_series_1_1": 0.05, "R_series_2_2": 0.05}},
     "line": {"service": {"bus_from": "grid", "bus_to": "loadbus",
         "terminal_map_from": ["1", "n"], "terminal_map_to": ["1", "n"],
         "linecode": "cable", "length": 1.0}},
     "load": {"demand": {"bus": "loadbus", "terminal_map": ["1", "n"],
         "configuration": "SINGLE_PHASE", "model": "constant_power",
         "p_nom": [105800.0], "q_nom": [0.0]}}}
    """; from_string=true)
    pf = solve_pf(feeder; per_unit=false)
    @test pf["termination_status"] in ("LOCALLY_SOLVED", "OPTIMAL")
    report = check_opf_operability(feeder, pf;
        spec=OperabilitySpec(scaling_policy=SIUnitsScaling(),
                             compute_fixed_point_certificate=true))
    @test report.checks["fixed_point_certificate"].status == :pass
    @test report.checks["fixed_point_euclidean_region"].status == :inconclusive
    @test report.status == :pass
    row = operability_snapshot_row(report)
    @test row.claim_statuses["certificates"] == :pass
    @test row.fixed_point_euclidean_region_status == :inconclusive

    checks = Dict(
        "endpoint" => OperabilityCheck(:pass, 0.0, 1.0, ""),
        "fixed_point_certificate" => OperabilityCheck(:inconclusive, nothing, 1.0, ""),
        "fixed_point_euclidean_region" => OperabilityCheck(:inconclusive, nothing, 1.0, ""))
    @test PowerOptLab._operability_overall(checks) == :inconclusive
    checks["fixed_point_euclidean_region"] = OperabilityCheck(:pass, 0.5, 1.0, "")
    @test PowerOptLab._operability_overall(checks) == :pass
    checks["jacobian_regular"] = OperabilityCheck(:inconclusive, 0.0, 1.0, "")
    @test PowerOptLab._operability_overall(checks) == :inconclusive
    checks["terminal_voltage_bounds"] = OperabilityCheck(:fail, 0.0, 1.0, "")
    @test PowerOptLab._operability_overall(checks) == :fail
end
