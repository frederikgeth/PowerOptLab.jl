# Post-OPF operability API

Docstrings of the operability functions and types. The
[operability guide](../problems/operability.md) explains the model and what
each check establishes, the
[operability reference](../problems/operability_reference.md) tabulates
options, check names and result fields, and the
[worked study](../tutorials/post_opf_operability_study.md) runs the functions
on a feeder with a closed-form answer.

## Auditing one solved point

```@docs
operability_scope_audit
OperabilitySpec
check_opf_operability
OperabilityResult
OperabilityCheck
OperabilityModelError
operability_snapshot_row
operability_snapshot_rows
operability_upstream_audit
```

## Continuation and fold location

```@docs
OperabilityContinuationSpec
continue_opf_operability
OperabilityPseudoArclengthSpec
continue_opf_operability_pseudo_arclength
OperabilityContinuationResult
operability_continuation_margin
operability_continuation_rows
locate_opf_operability_fold
OperabilityFoldResult
```

## Stress campaigns

```@docs
OperabilityStressDirection
operability_stress_network
operability_stress_rows
operability_stress_summary
operability_stress_ensemble_rows
```
