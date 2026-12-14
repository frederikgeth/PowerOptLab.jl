# Operability reference

This page lists the options, check names, result fields, events and costs of
the post-OPF operability functions. It is organized for lookup. The
[operability guide](operability.md) explains what each check means, and the
[worked study](../tutorials/post_opf_operability_study.md) runs them on a
feeder with a closed-form answer. Docstrings are on the
[operability API](../api/operability.md) page.

The code fragments on this page are schematic and are not executed by the
docs build. They assume a network `net`, its solved voltages `pf` and a
specification `spec`, as built in the worked study.

## Entry points

| Task | Function | Returns |
|:--|:--|:--|
| Check the network data against the supported model | [`operability_scope_audit`](@ref) | `Dict` |
| Audit one solved point | [`check_opf_operability`](@ref) | [`OperabilityResult`](@ref) |
| Trace the load scale from 0 to 1 | [`continue_opf_operability`](@ref) | [`OperabilityContinuationResult`](@ref) |
| Trace through a fold | [`continue_opf_operability_pseudo_arclength`](@ref) | [`OperabilityContinuationResult`](@ref) |
| Solve for a fold near a given point | [`locate_opf_operability_fold`](@ref) | [`OperabilityFoldResult`](@ref) |
| Summarize the first boundary on a trace | [`operability_continuation_margin`](@ref) | `Dict` |
| Re-solve and audit at chosen load scales | [`operability_stress_rows`](@ref) | rows |
| Flatten a result for a table | [`operability_snapshot_row`](@ref), [`operability_continuation_rows`](@ref) | rows |
| Record the BMOPFTools interface in use | [`operability_upstream_audit`](@ref) | `Dict` |

Every function that takes a solution requires `spec`. `spec.scaling_policy`
may be left unset only when you also pass `context`, the staged OPF context
of the solve; the policy, the per-bus bases and the provenance record are
then read from it.

## Supported model

The scope audit returns `status` `:supported` or `:not_applicable`, the list
`unsupported_reasons`, a `model_inventory` of the load models and
configurations present, a `topology` record of the voltage sources, and the
`upstream` record. A network is `:not_applicable` when any of these holds.

| Condition | Reason reported |
|:--|:--|
| A `generator` entry exists | generator injections are outside the audited equations |
| An `ibr` (inverter-based resource) entry exists | IBR injections and controls are outside the audited equations |
| A load `model` is not `constant_power`, `constant_current`, `constant_impedance`, `zip` or `exponential` | unsupported model, with the load name |
| A load `configuration` is not `WYE`, `SINGLE_PHASE` or `DELTA` | unsupported configuration, with the load name |
| A transformer has no complete finite admittance primitive | the transformer, with the upstream message |
| No voltage source, or a source on a missing bus | no voltage reference |
| The upstream record is not `:supported` | upstream compatibility |

The audit, the two tracers, the fold locator and the stress rows run this
audit after resolving the coordinates, and return `:not_applicable`. The
audit and the tracers carry the reasons in `unsupported`, or in an
`unsupported_physics` event; the fold locator carries them in
`provenance["scope_audit"]`. HELM (the holomorphic embedding load-flow
method), called directly, accepts some
transformer models that the audit rejects; see the
[HELM page](../algorithms/helm.md).

## Specification

[`OperabilitySpec`](@ref) holds the options of one audit. All are keyword
arguments.

### Coordinates

| Option | Default | Meaning |
|:--|:--|:--|
| `scaling_policy` | none; required without `context` | The scaling policy of the audited solve, for example `SIUnitsScaling()` |
| `scaling_bases` | `nothing` | Per-bus `(voltage, current)` bases. Required for every bus under any policy other than `SIUnitsScaling` when no `context` is given |
| `provenance` | `nothing` | A dictionary copied into the result |
| `closure` | `:frozen_dispatch` | The only accepted value |

BMOPFTools does not export the scaling-policy types. Import the one you
need: `using BMOPFTools: SIUnitsScaling`.

### Claims

| Option | Default | Requests |
|:--|:--|:--|
| `voltage_min`, `voltage_max` | `0.0`, `Inf` | `terminal_voltage_bounds`, on load-voltage magnitudes, in volts |
| `vuf_max` | `Inf` | `sequence_unbalance`, as a ratio, so 2 % is `0.02` |
| `compute_helm` | `false` | `helm_reachability` |
| `compute_fixed_point_certificate` | `false` | `fixed_point_certificate`, `fixed_point_euclidean_region`, `fixed_point_local_region` |
| `compute_sensitivity` | `true` | `load_scale_sensitivity` and the per-connection tangents |

### Tolerances and steps

| Option | Default | Used for |
|:--|:--|:--|
| `residual_atol`, `residual_rtol` | `1e-8`, `1e-6` | `endpoint` passes when the largest normalized residual is at most their sum |
| `jacobian_step` | `1e-6` | Relative step of the finite-difference Jacobian |
| `jacobian_rank_rtol` | `1e-8` | `jacobian_regular` passes when the smallest singular value exceeds this times the largest |
| `sensitivity_step` | `1e-5` | Step of the parameter derivative of the residual |
| `helm_max_order`, `helm_tol` | `40`, `1e-8` | HELM series order and convergence tolerance |
| `helm_endpoint_atol`, `helm_endpoint_rtol` | `1e-6`, `1e-6` | Agreement of HELM with the audited voltages, in volts and relative to the largest voltage |

### Validation of derivatives

Each option evaluates one or two checks that compare two computations of
the same quantity. None changes the other results.

| Option | Check | Compares |
|:--|:--|:--|
| `compute_jacobian_validation` | `jacobian_step_validation` | The Jacobian at `jacobian_step` and at one tenth of it; tolerance `jacobian_validation_rtol` (`1e-3`) |
| `compute_analytic_jacobian_validation` | `analytic_jacobian_validation` | The finite-difference Jacobian and the analytic one; tolerance `analytic_jacobian_validation_rtol` (`1e-3`) |
| `compute_analytic_sensitivity_validation` | `analytic_load_scale_rhs_validation` | The analytic and finite-difference derivative of the residual in the load scale; tolerance `analytic_sensitivity_validation_rtol` (`1e-3`) |
| `compute_sensitivity_validation` | `load_scale_sensitivity_validation`, `directional_sensitivity_validation` | Each tangent and a central difference of two re-solved equilibria; tolerances `sensitivity_validation_atol` (`1e-6`) and `sensitivity_validation_rtol` (`1e-3`) |

The step comparison shows that the finite-difference Jacobian is stable in
its step. It does not show that it is right; the analytic comparison does.
The analytic Jacobian is unavailable when a load voltage is zero, and the
check is then `:not_applicable`.

### Size

| Option | Default | Effect |
|:--|:--|:--|
| `jacobian_spectrum` | `:full` | `:full` takes the singular value decomposition. `:extremes` estimates the largest and smallest singular values only |
| `jacobian_storage` | `:dense` | `:sparse` stores the Jacobian in compressed form and requires `jacobian_spectrum=:extremes` |
| `record_jacobian_pattern` | `false` | Keep the row and column indices of a sparse Jacobian |

## Checks

`result.checks` maps each name to an [`OperabilityCheck`](@ref) with fields
`status`, `value`, `limit` and `message`.

| Name | Present | Possible statuses | `value` | `limit` |
|:--|:--|:--|:--|:--|
| `endpoint` | always | pass, fail | Largest normalized residual | Tolerance |
| `model_domain` | always | pass, inconclusive | Description, or the list of load voltages that are zero or not finite | |
| `terminal_voltage_bounds` | always | pass, fail, not applicable | Smallest and largest load-voltage magnitude | The two limits |
| `sequence_unbalance` | always | pass, fail, not applicable | Largest unbalance factor | `vuf_max` |
| `jacobian_regular` | always | pass, inconclusive, not applicable | Smallest singular value | Rank threshold |
| `jacobian_step_validation` | always | pass, inconclusive, not applicable | Relative error | Tolerance |
| `analytic_jacobian_validation` | always | pass, inconclusive, not applicable | Relative error | Tolerance |
| `analytic_load_scale_rhs_validation` | always | pass, inconclusive, not applicable | Relative error | Tolerance |
| `load_scale_sensitivity` | always | pass, not applicable | State tangent | |
| `load_scale_sensitivity_validation` | when requested | pass, fail, inconclusive, not applicable | Absolute error | Tolerance |
| `directional_sensitivity_validation` | when requested | pass, fail, inconclusive, not applicable | Per-connection records | |
| `helm_reachability` | always | pass, fail, inconclusive, not applicable | Largest voltage mismatch | Tolerance |
| `fixed_point_certificate` | always | pass, inconclusive, not applicable | Contraction factor | 1 |
| `fixed_point_euclidean_region` | with the certificate | pass, inconclusive, not applicable | Contraction factor | 1 |
| `fixed_point_local_region` | with the certificate | pass, inconclusive, not applicable | Contraction factor | 1 |
| `scope` | out-of-scope networks only | not applicable | The reasons | |

"Always" means every in-scope result; an out-of-scope result holds `scope`
alone. A check that was not requested is `:not_applicable`.
`terminal_voltage_bounds` is not requested when both limits are at their
defaults and is also `:not_applicable` for a network without loads.
`model_domain` also lists connections whose realized power is not finite.
Likewise `sequence_unbalance` when `vuf_max` is `Inf` or no bus has
three phase terminals.

### Overall status

`result.status` is computed from the checks in this order.

1. Set aside `fixed_point_local_region`. If `fixed_point_certificate` or
   `fixed_point_euclidean_region` passes, also set aside the other one when
   it is inconclusive.
2. If any remaining check is `:fail`, the status is `:fail`.
3. Otherwise, if any is `:inconclusive`, the status is `:inconclusive`.
4. Otherwise, if any of `terminal_voltage_bounds`, `sequence_unbalance`,
   `helm_reachability`, `fixed_point_certificate` or
   `fixed_point_euclidean_region` is `:pass`, the status is `:pass`.
5. Otherwise the status is `:not_applicable`.

## Result fields

[`OperabilityResult`](@ref) has these fields.

| Field | Content |
|:--|:--|
| `status` | Overall status |
| `endpoint_residual` | Largest residual magnitude, in amperes |
| `endpoint_residual_normalized` | Largest real or imaginary residual component, divided by the current base. Up to ``\sqrt{2}`` smaller than the magnitude |
| `state_nodes` | The free terminals as `(bus, terminal)` pairs, in state order |
| `state` | Real parts, then imaginary parts, of the free voltages, in volts |
| `jacobian` | Scaled Jacobian, in the same ordering |
| `singular_values` | Descending. Two values in `:extremes` mode, the full set when the dense estimator fell back to a decomposition, and empty when the sparse estimate failed |
| `condition_number` | Largest over smallest singular value |
| `node_voltages` | Complex voltage of every terminal |
| `load_connections` | One record per load connection, keyed `"load/k"` |
| `sequences` | One record per bus with three phase terminals |
| `sensitivities` | `"load_scale"`, `"directions"` and, when requested, `"validation"` |
| `branch_evidence` | Detailed records, listed below |
| `checks` | The checks |
| `provenance` | Scaling policy, scope, upstream record and source buses |
| `unsupported` | Reasons, for an out-of-scope network |

A load-connection record holds the terminals, the complex `voltage`, its
`magnitude` (volts) and `angle` (radians), the `requested_power` from the
nominal values, the `realized_power` from the load law at the solved
voltage, and the derivative of realized power in the voltage magnitude,
computed both analytically and by finite differences. The records also have
the fields `magnitude_derivative`, `angle_derivative`, `path_dP_dlambda`,
`path_dQ_dlambda`, `path_dP_dV`, `path_dQ_dV` and `path_dP_dV_status`. In
`result.load_connections` these are `NaN` or `:not_available`; the copies
under `sensitivities["load_scale"]["load_connections"]` hold the values.

A sequence record holds the three phase voltages, the zero-, positive- and
negative-sequence components `v0`, `v1`, `v2`, the unbalance factor `vuf`,
and their derivatives when a tangent is available.

`branch_evidence` has these keys.

| Key | Content |
|:--|:--|
| `"critical_mode"` | Left and right singular vectors of the smallest singular value and each terminal's share of them. Not available in `:extremes` mode |
| `"dP_dV"` | Per-connection slope, classification and status counts |
| `"sequence_sensitivity"` | Derivatives of the sequence magnitudes and of the unbalance factor along load scaling |
| `"reachability"` | HELM status, order, residual, mismatch and tolerance |
| `"fixed_point_certificate"` | Regions, radii, contraction factors, the candidate's position, `law_bound_validation` and `oracle` |
| `"jacobian_step_validation"`, `"analytic_jacobian_validation"`, `"analytic_load_scale_rhs_validation"` | Errors and tolerances of the validation checks |
| `"complexity"` | Sizes and storage estimates |

The slope classification is `negative_high_side_indicator`,
`near_nose_indicator` (magnitude below ``10^{-9}`` W/V),
`positive_low_side_indicator`, `near_zero_voltage_tangent` or
`not_available`.

The certificate record reports two margins. `condition_margin` is
``1 - q`` at the largest region found. It is close to zero by construction,
because the search enlarges the region until the condition is about to
fail. It is present at the top level for the selected region, and in
`euclidean_region` and `local_candidate_region`. `max_condition_margin` is
the largest ``1 - q`` over the feasible regions evaluated. It is present in
`uniform_region`, `componentwise_region` and `euclidean_region`, and the
top-level value is the maximum over those three. The top-level value
therefore mixes region shapes: to compare margins of one shape between
snapshots, read the region's own entry.

## Snapshot rows

[`operability_snapshot_row`](@ref) returns a named tuple with scalar fields.
[`operability_snapshot_rows`](@ref) applies it to `id => result` pairs and
sorts by the identifier as a string, so zero-pad numeric identifiers.
Optional numeric values that are unavailable are `missing`, except the
three limit fields, which are `NaN` when their check is absent. Unavailable
text fields read `"not_available"` or `"not_applicable"`.

| Group | Fields |
|:--|:--|
| Identity | `snapshot_id`, `schema_version` (`"operability_snapshot_row/v2"`), `scope`, `claim_scope` (`"one_solved_equilibrium_only"`) |
| Status | `status`, `claim_statuses`, `check_messages`, `check_count`, `check_pass_count`, `check_fail_count`, `check_inconclusive_count`, `check_not_applicable_count`, and the same counts prefixed `primary_`, which leave out `fixed_point_local_region` |
| Per-check status | `endpoint_status`, `model_domain_status`, `jacobian_regular_status`, `terminal_voltage_bounds_status`, `sequence_unbalance_status`, `load_scale_sensitivity_status`, `helm_reachability_status`, `fixed_point_certificate_status`, `fixed_point_euclidean_region_status`, `fixed_point_local_region_status`, and a `_status` field for each validation check |
| Residual and conditioning | `endpoint_residual`, `endpoint_residual_normalized`, `endpoint_residual_normalized_limit`, `smallest_singular_value`, `condition_number` |
| Voltages | `minimum_terminal_voltage`, `maximum_terminal_voltage`, `terminal_voltage_min_limit`, `terminal_voltage_max_limit`, `maximum_vuf`, `maximum_vuf_status`, `sequence_unbalance_limit` |
| Sensitivities | `maximum_abs_terminal_angle_derivative`, `sequence_sensitivity_status`, `maximum_abs_positive_sequence_magnitude_derivative`, `maximum_abs_negative_sequence_magnitude_derivative`, `maximum_abs_vuf_derivative` |
| Slope counts | `high_side_indicator_count`, `near_nose_indicator_count`, `low_side_indicator_count`, `near_zero_voltage_tangent_count` |
| Certificate | `fixed_point_selected_region`, `fixed_point_condition_margin`, `fixed_point_radius_condition_margin`, and the same pair prefixed `fixed_point_euclidean_` and `fixed_point_local_` |
| HELM | `helm_endpoint_mismatch`, `helm_endpoint_limit`, `helm_common_node_count` |
| Validation errors | `jacobian_step_validation_relative_error`, `analytic_jacobian_validation_relative_error`, `analytic_load_scale_rhs_validation_relative_error`, `load_scale_sensitivity_validation_relative_error`, `directional_sensitivity_validation_max_relative_error` |
| Size | `jacobian_spectrum_mode`, `jacobian_storage_mode`, `jacobian_nonzero_count`, `jacobian_storage_bytes_estimate`, `zbus_storage_mode` |
| Scope and provenance | `scope_status`, `equilibrium_scope`, `closure`, `control_closure`, `topology_has_voltage_source`, `topology_missing_source_buses`, `unsupported_count`, `unsupported_reasons`, `upstream_adapter_version`, `upstream_adapter_fingerprint`, `upstream_public_equilibrium_seam` |

In a row, `fixed_point_condition_margin` is the top-level
`max_condition_margin` of the certificate and `fixed_point_radius_condition_margin` is its
`condition_margin`. `fixed_point_max_condition_margin` repeats the first.

`claim_statuses` groups the checks into `"endpoint"`, `"voltage_quality"`,
`"local_regularity"`, `"sensitivities"`, `"reachability"` and
`"certificates"`. Each group is `:fail` if any member fails, otherwise
`:inconclusive`, otherwise `:pass`, and `:not_applicable` when no member was
evaluated. The `"certificates"` group applies rule 1 of the overall status.

## Continuation

Both tracers scale the nominal active and reactive power of every load by
``\lambda``, start from the no-load network and return an
[`OperabilityContinuationResult`](@ref).

| | [`continue_opf_operability`](@ref) | [`continue_opf_operability_pseudo_arclength`](@ref) |
|:--|:--|:--|
| Options type | [`OperabilityContinuationSpec`](@ref) | [`OperabilityPseudoArclengthSpec`](@ref) |
| Range | ``\lambda`` from 0 to 1 | From 0 until the target, a boundary or `max_steps` |
| Passes a fold | No | Yes |
| Keywords | `stop_on_voltage_limit` | `stop_at_target`, `stop_on_voltage_limit` |

### Options

| Option | Natural | Pseudo-arclength | Meaning |
|:--|:--|:--|:--|
| `initial_step`, `min_step`, `max_step` | `0.1`, `1e-4`, `0.25` | `0.05`, `1e-4`, `0.1` | Step in ``\lambda``, or in arclength |
| `max_steps` | | `200` | Step budget |
| `corrector_tol`, `max_corrector_iterations` | `1e-7`, `20` | `1e-7`, `20` | Newton corrector, on the normalized residual |
| `jacobian_step` | `1e-6` | `1e-6` | Finite-difference step where the analytic Jacobian is unavailable |
| `fold_sigma_tol` | `1e-6` | `1e-6` | Ratio of smallest to largest singular value below which a point is recorded as `near_singular` |
| `endpoint_atol`, `endpoint_rtol` | `1e-5`, `1e-5` | `1e-5`, `1e-5` | Agreement of the traced point at ``\lambda = 1`` with the audited voltages |
| `tangent_lambda_tol` | | `1e-3` | Tangent component in ``\lambda`` treated as zero |
| `target_lambda_tol` | | `5e-3` | Distance from ``\lambda = 1`` accepted as the target |
| `curvature_low`, `curvature_high` | | `2.0`, `5.0` | Step grows faster below the first and shrinks above the second |
| `lambda_min` | | `0.0` | Lower end of the load scale; the trace stops when it returns there |

The arclength is measured with each voltage divided by the largest of its
bus voltage base, the largest real or imaginary part of the audited
voltages, and 1, and with ``\lambda`` unscaled.

### Status

| Status | Natural trace | Pseudo-arclength trace |
|:--|:--|:--|
| `:pass` | Reached ``\lambda = 1`` and matched the audited voltages, with no `near_singular` point before it | With `stop_at_target=true`, matched the audited voltages at a point within `target_lambda_tol` of ``\lambda = 1``; with `stop_at_target=false`, located a fold and returned to `lambda_min` |
| `:fail` | Reached ``\lambda = 1`` at different voltages; or, with `stop_on_voltage_limit=true`, met a voltage limit | With `stop_at_target=true`, reached the target at different voltages; or, with `stop_on_voltage_limit=true`, met a voltage limit |
| `:inconclusive` | The no-load or a later corrector failed; or a `near_singular` point was recorded | The no-load or a later corrector failed; the step budget ended first; the trace returned to `lambda_min` without a located fold; or the correction at `lambda_min` failed |
| `:not_applicable` | Out-of-scope network | Out-of-scope network |

A natural trace that fails on voltages means the audited point is a solution
other than the one reached from no load. With `stop_at_target=false` a
mismatch at ``\lambda = 1`` is recorded in `endpoint_match` and does not set
the status. A network with no free terminal returns `:pass` with empty
vectors from both tracers.

The last point of a pseudo-arclength trace that returns to `lambda_min` is
corrected at fixed ``\lambda``. With `lambda_min = 0` that correction lands
on the no-load solution, so the final entry of `node_voltages` jumps from
the low-voltage branch to the no-load voltages. Leave it out when you plot
the branch.

### Result fields

`status` and `message` summarize the trace and `state_nodes` gives the
state order. `lambdas`, `states`, `node_voltages`, `residuals`,
`singular_values` (the smallest at each point), `condition_numbers` and
`corrector_iterations` are parallel vectors over the accepted points.
`endpoint_match` and `endpoint_distance` describe the comparison at
``\lambda = 1``. `events` is the event log, and
`provenance["continuation"]` records the method, the Jacobian source and
the margin summary, and for a pseudo-arclength trace the step and curvature
histories.

### Events

Each event is a `Dict` with a `"kind"` and, except for the two kinds in
the last row, a `"lambda"`. The table lists the main other keys; events
also carry diagnostic keys such as `iterations`, the tangent components of
a `fold_candidate`, and the Jacobian method of a `fold_localization`.

| Kind | Meaning | Other keys |
|:--|:--|:--|
| `voltage_limit` | A load voltage is outside the limits at this accepted point. One event per connection per point | `connection`, `magnitude`, `limits`, `previous_lambda` |
| `near_singular` | The singular-value ratio is below `fold_sigma_tol` | `sigma_min`, `sigma_ratio` |
| `corrector_failure` | A step was rejected and halved | `step`, `iterations` |
| `fold_candidate` | The tangent in ``\lambda`` changed sign or vanished | `sigma_min`, `critical_mode`, `fold_localization` |
| `target_crossing`, `target_refinement` | The trace stepped over ``\lambda = 1`` and was corrected at ``\lambda = 1`` | `lambda_before`, `lambda_after`, `status` |
| `lambda_domain_crossing`, `model_domain_failure` | The trace returned to `lambda_min` and was corrected there | `lambda_min`, `status` |
| `tangent_solve_failure` | The tangent could not be computed at this point | `message` |
| `unsupported_physics`, `base_corrector_failure` | The trace did not start | `reasons`, `iterations` |

`fold_localization` holds the `status`, `lambda`, `residual_norm`,
`sigma_min` and `iterations` of [`locate_opf_operability_fold`](@ref),
started from the trace point.

### Margin

[`operability_continuation_margin`](@ref) takes the first `voltage_limit`,
`fold_candidate` or `model_domain_failure` event in trace order. When there
is none, `"status"` is `:not_observed`, `"mechanism"` is `nothing`, the
bracket is `(NaN, NaN)` and the event keys are absent. The first
in trace order is not always the smallest ``\lambda``, because a
pseudo-arclength trace reverses.

| Key | Content |
|:--|:--|
| `"status"` | `:observed` or `:not_observed` |
| `"mechanism"` | `:voltage_limit`, `:fold_candidate` or `:model_domain_failure` |
| `"lambda"` | For a fold, the located value when the location converged, otherwise the trace point. For a voltage limit, the first accepted point beyond it |
| `"lambda_bracket"` | For a voltage limit, the preceding accepted ``\lambda`` and the event ``\lambda``; the crossing lies between them. For a fold, both entries equal `"lambda"` |
| `"reference_lambda"` | `1.0` unless given |
| `"parameter_margin"`, `"relative_margin"` | `"lambda"` minus the reference, and that divided by the reference |
| `"pre_reference"` | `true` when the boundary is before the reference |
| `"trace_event_index"`, `"event"` | The event and its position in the log |

[`operability_continuation_rows`](@ref) returns one row per accepted point
with `index`, `lambda`, `residual_norm`, `sigma_min`, `condition_number`,
`corrector_iterations`, `curvature`, `arclength_step`, `event_kinds`,
`jacobian_method`, `lambda_forcing_method`, and the status and relative
error of the two analytic validations of the trace, prefixed
`analytic_jacobian_validation_` and `analytic_load_scale_validation_`.

### Fold location

[`locate_opf_operability_fold`](@ref) takes a solution near a fold and its
load scale `lambda`, and applies Newton's method to the extended system of
the [guide](operability.md#Margin-along-a-loading-path).
[`OperabilityFoldResult`](@ref) has `status`, `message`, `lambda`, `state`,
`node_voltages`, `residual_norm`, `sigma_min`, `iterations`, `critical_mode`
and `provenance`. The status is `:pass` when the system converged to `tol`
(default `1e-8`), `:inconclusive` when it did not, and `:not_applicable`
for an out-of-scope network or one with no free terminal. Convergence
is local: the result is a fold near the starting point, on the path of
uniform load scaling.

## Stress campaigns

[`OperabilityStressDirection`](@ref) names a direction.
[`operability_stress_network`](@ref) multiplies each nominal power by
``\lambda``, by `p_scale` or `q_scale`, by the entry of `load_weights` for
that load and by the entry of `connection_weights` for that connection.
Weights default to 1.

[`operability_stress_rows`](@ref) builds the network for each direction and
each value in `lambdas`, calls `solve`, and audits the returned solution.
`solve` receives `(network)`, `(network, previous_solution)`,
`(network, previous_solution, direction)` or
`(network, previous_solution, direction, lambda)`. The longest signature the
callback accepts is used; pass `solve_arity` when that is ambiguous.

```julia
rows = operability_stress_rows(net, pf; spec,
    directions = [OperabilityStressDirection(:uniform)],
    lambdas = [0.5, 1.0, 1.5],
    solve = network -> solve_pf(network; per_unit=false))
```

Each row holds `direction`, `lambda`, `status`, `endpoint_status`,
`certificate_status`, `endpoint_residual_normalized`, `selected_region`,
`contraction_factor`, `max_condition_margin`, `minimum_connection_voltage`,
`candidate_inside_region`, the direction's scales and weights, `message` and
`error`. A solve or an audit that throws an `OperabilityModelError`, or an
error from the solver itself, gives an `:inconclusive` row with the message
in `error`. Errors that indicate a mistake in the callback, such as a
`MethodError` or an `ArgumentError`, are rethrown.

[`operability_stress_summary`](@ref) gives one row per direction: status,
row counts and `error_count`, the first row in ascending ``\lambda`` whose
status is `:fail` or `:inconclusive` as `boundary_lambda` with
`boundary_status`, the margins relative to `reference_lambda`,
`minimum_condition_margin`, the smallest connection voltage,
`maximum_endpoint_residual_normalized`, the direction's `p_scale` and
`q_scale`, and `message`. `boundary_status` is `:not_observed` when no row
has either status; `:not_applicable` rows never form a boundary.
[`operability_stress_ensemble_rows`](@ref) applies the summary to several
campaigns keyed by a model label.

## Upstream record

[`operability_upstream_audit`](@ref) returns the BMOPFTools version, the
function that supplies the network equations
(`BMOPFTools.ybus_linearized`), the public load function in use
(`BMOPFTools.load_components`), the internal BMOPFTools names this package
imports, and flags for whether they are defined. `adapter_fingerprint` is a
string that changes when the BMOPFTools version, the adapter version or
that list changes. `compatibility_status` is `:supported` when both
functions are defined and every imported name resolves to the upstream
binding. Keep the record with any stored rows.

## Cost and size

Let ``n_f`` be the number of free terminals, ``n = 2n_f`` the number of real
unknowns and ``m`` the number of load connections.

| Step | Cost |
|:--|:--|
| Residual | One product with the admittance matrix and ``m`` load currents |
| Jacobian | ``2n + 1`` residual evaluations; stored dense as ``n^2`` numbers by default |
| Singular values, `:full` | ``O(n^3)`` time |
| Singular values, `:extremes` | One LU factorization, then at most 256 steps for each extreme. A step is two products with the Jacobian, or two pairs of triangular solves |
| Tangents | ``1 + 2m`` directions. Each takes one linear solve with the reused factorization, a copy of the network and two rebuilds of the network equations |
| Sensitivity validation | Two Newton re-solves per direction |
| Certificate | One factorization of ``Y_{ff}``, one solve per load connection and a few more for the map centers, four one-dimensional searches of 33 grid points and 12 bisections, and up to 200 solves for the `oracle` iteration |
| Continuation | Per accepted point, a damped Newton corrector of up to 20 iterations and one dense singular value decomposition, two on a pseudo-arclength trace. Each fold location adds Newton steps on a finite-difference Jacobian of ``2n + 1`` unknowns |

`result.branch_evidence["complexity"]` records ``n_f``, ``n``, ``m``, the
number of directions, the storage mode, the nonzero count and byte
estimates for the run.

The default mode is the reference. For ``n_f`` above a few hundred, the
dense Jacobian and its decomposition dominate. Then use
`jacobian_spectrum=:extremes`, which skips the decomposition, and add
`jacobian_storage=:sparse` to store the Jacobian in compressed form. Both
still evaluate the residual ``2n + 1`` times. In `:extremes` mode the critical
singular vectors are not available. If the dense estimator does not
converge, the full decomposition is used and
`"jacobian_spectrum_effective_mode"` reads `"full_fallback"`; in sparse
storage the regularity check is `:inconclusive` instead. These thresholds
are guidance, not measurements: time the checker on the target network.

```sh
julia --project=. scripts/benchmark_post_opf_operability_scaling.jl 8 16 32 64
```

The script times the three modes on generated radial feeders with the given
numbers of buses and prints time, allocation, state dimension and storage
for each. The numbers describe the machine that ran it.
