# BMOPFTools upgrade: d621aad0 → 90597149

Tracker for moving the BMOPFTools source pin from `d621aad0` (the merge of
BMOPFTools#539, 6 December 2026) to BMOPFTools `main` at `90597149`
(11 December 2026). Status keys: `[ ]` open, `[~]` in progress, `[x]` done,
`[U]` needs a user decision. Update this file in the same commit as the work
it tracks.

## Upstream delta

- 638 commits, 112 first-parent merges, 489 files (+79.6k / −11.0k lines).
  The package version stays at 0.1.0, so `BMOPFTools = "=0.1.0"` in `[compat]`
  is unchanged. Only the `[sources]` revision moves.
- **New dependency floor:** PowerIO goes from 0.11.12 to 0.12.5. The resolver
  refuses `Pkg.update("BMOPFTools")` on its own. Update both packages together
  (`Pkg.update(["BMOPFTools", "PowerIO"])`). An optional new weak dependency,
  MathOptComplements, adds `BMOPFMathOptComplementsExt` with compat
  `0.1.2 - 0.1`. The production environment does not load it, but the
  optional-backend environment of the "PWL and CCOpt" CI jobs
  (`scripts/formulations/setup.jl`) pinned 0.1.1 and failed to resolve. It now
  pins 0.1.2.
- **Public API:** no exported name was removed. 27 were added: `YbusCutoffs`,
  scenario edits (`apply_scenario`, `GroundingEdit`, `LoadLawEdit`, …),
  `opf_marginal_prices`, `opf_physical_dual(s)`, `read_solution`/`write_solution`,
  `piecewise_linear_hull`, `droop_window_restriction` and others. None clashes
  with a name PowerOptLab defines or exports.
- **Private helpers PowerOptLab calls** have unchanged signatures on `main`:
  `_Node`, `_neutral_terminal`, `_neutral_labels`, `_neutral_pos`,
  `_phase_positions`, `_DEFAULT_CONFIG` (in `src/upstream.jl`), and
  `_nw_windings`, `_nw_phase_terminals`, `_xfmr_winding_pairs`, `_shunt_yprim`,
  `_capacitor_yprim`, `_line_z_complex`, `_open_delta_bond`,
  `_pattern_keys_to_matrix` (called by qualified name from state estimation
  and one test).

### Upstream changes that touch PowerOptLab

| Upstream change | PowerOptLab exposure | Action |
|---|---|---|
| `ybus_*`, `transformer_yprim`, `nwinding_yprim`, Kron and Opti-KRON take `cutoffs=YbusCutoffs(...)`. `config=` is deprecated and only maps `domain_rules.z_line_min_ohm` / `xfmr_z_min_ohm` | `helm_series` passed `config` to `ybus_augmented` (one deprecation warning per HELM solve) | Done (P1) |
| PowerIO 0.12: `from_dss` emits BMOPF 0.2.0 field names (`tap` on two-winding units, `tap_ratio` on autotransformers and open-delta regulators, `cost` instead of `energy_cost_rate`). Taps, shunts, n-winding units and IBRs move out of `extras` | State estimation reads `tap` / `tap_ratio` with these meanings already. HELM's OpenDSS-parity tests call `from_dss` | None needed: tests pass. `from_dss` now prints many `EMIT.BMOPF.*` diagnostic warnings (P3) |
| Step-voltage regulators refer series impedance as OpenDSS does at off-nominal taps | SE and HELM use `transformer_yprim` and `ybus_augmented` for regulators, so PowerOptLab follows upstream automatically. The Australian-PV feeder has no regulator | None. Tests pass at their tolerances |
| IBR Volt-var / Volt-watt and DC droop rows act on the power auxiliaries (`opf_ibr_power_key`) instead of the bilinear `v·i` | `bilevel.jl` and `interfaces.jl` read `opf_ibr_power_key`. It is the same key, so the model is mathematically unchanged | None |
| `P_AVAILABLE` volt-watt base split over coils in proportion to `s_max` | `bilevel.jl` handles `:P_AVAILABLE`. Only coils with unequal ratings change | Covered by tests |
| Strict configuration validation (`load_config`, `config=` of `analyze`) | PowerOptLab passes only the packaged `_DEFAULT_CONFIG` | None |
| `profile_solution` checks circuit-equation residuals | PowerOptLab does not call it | None |
| Default optimizer is the first loaded of Ipopt, MadNLP and POUNCE | PowerOptLab always passes `Ipopt.Optimizer` explicitly | None |
| `priority = "ACTIVE"` and `p_min_for_q` are refused | Not used | None |
| DC reference finding codes renamed (`E.INT.DC_NO_VOLTAGE_CONTROL` → `W.INT.DC_NO_VOLTAGE_REGULATION`, …) | Not matched anywhere | None |
| Still open: BMOPFTools#542 (transformer wye P/Q start values) | The monotone-barrier workaround from #90 in the Australian-PV terminal solver options is still needed | Keep (P4) |

## Phases

### P1: pin bump and API migration (this PR)

- [x] Move the root and `docs/` `[sources]` pins to
  `90597149ca12fd00769d22af642a11ed3846a489`, and update the pin in
  `docs/src/contributing.md`.
- [x] HELM: `helm_series` / `solve_pf_helm` take
  `cutoffs::YbusCutoffs = YbusCutoffs()` and pass it to `ybus_augmented`.
  `config=` is accepted for one release with a deprecation warning and mapped
  as upstream maps it. The defaults (1e-4 Ω, 1e-6 Ω) equal the old
  configuration values, so results are unchanged. `YbusCutoffs` is
  re-exported. The tests use `cutoffs=`, and one test covers the deprecated
  path.
- [x] Full test suite, Julia 1.12.6, local, on the final code: 23,757/23,757,
  plus Aqua 11/11. No deprecation warnings remain.
- [ ] CI on Julia 1.10 (compatibility floor) and 1 (current stable): tests,
  function formulations, documentation build.

### P2: Australian-PV evidence regeneration (required before merge)

The sealed evidence records SHA-256 hashes of every `src/` file and of
`Project.toml`, so both the pin bump and the HELM edit make it stale.
`scripts/australian_pv/test_engineering_benchmark.jl` then fails with
`stale source: src/algorithms/helm.jl`. The other three local gates
(`rated_capability`, `test_coordinated_engineering`, `test_emt_circuit`) pass
on the new pin.

- [x] Regenerate every evidence root from the clean commit `1be28d32`, as in
  #90: matched benchmark 15/15 with PF/OPF agreement, legacy fixture 11/15
  (unchanged; `run_engineering_benchmark.jl` exits 1 by design when not every
  case is accepted), 60 matched EMT references enclosed, carrier domain
  972 points / 36,033 checks, DC boundary 749 checks.
- [x] Freeze the full records in `ec8d14a`, pack bundle `badc6761…` (369 files,
  15.1 MB) as `current-ec8d14a.json` = `current.json`, drop the `4042187`
  bundle and manifest, and untrack the raw records.
- [x] Compare with `4042187`. Every case and device quantity, the agreement
  record, the rated-capability gate and the iteration counts are bit-for-bit
  identical. Only solve times, source hashes and the Manifest hash differ.
  This is as expected: the study uses PowerOptLab's own inverter model and a
  delta-wye transformer, so none of the upstream IBR-row or regulator changes
  applies.
- [x] All CI evidence gates pass locally from a fresh `restore`.

### P3: follow-ups (separate PRs)

- [ ] Reduce `from_dss` warning noise in the HELM OpenDSS-parity tests. Wrap
  the calls in `@test_logs` / `with_logger`, or assert on
  `net["_meta"]["powerio_warnings"]` instead.
- [ ] Remove the deprecated HELM `config=` keyword in the release after this one.
- [ ] Shrink the private surface. Of the 14 private names, `_DEFAULT_CONFIG` is
  no longer used by any PowerOptLab code after P1. Drop it from
  `src/upstream.jl`, bump the adapter version to `v5` and update the
  fingerprint in `test/operability_tests.jl`. Do this together with the next
  evidence regeneration, because the audit record changes. The transformer and shunt primitives
  (`_shunt_yprim`, `_capacitor_yprim`, `_line_z_complex`) may be replaceable
  by the public `transformer_yprim` / `line_yprim`. Move the qualified
  `BMOPFTools._*` calls in `src/problems/state_estimation*.jl` into
  `src/upstream.jl`, so that `operability_upstream_audit()` lists every
  private dependency, as its docstring claims.
- [ ] Consider using the new upstream features: `opf_physical_dual(s)` for the
  bilevel and DOE dual readers, and `opf_marginal_prices` for price-based
  studies.

### P4: upstream watch

- [ ] BMOPFTools#542 (open). When it is fixed, retry the Australian-PV
  terminal solver options without `mu_strategy = monotone` on Julia 1.10, 1.12
  and the 1.13 pre-release, and regenerate the evidence if they change.

## How to repeat the check for a later pin

```sh
# 1. Edit [sources] in Project.toml and docs/Project.toml (full 40-character SHA)
julia --project=. -e 'using Pkg; Pkg.update(["BMOPFTools", "PowerIO"])'
julia --project=. -e 'using Pkg; Pkg.test()'
python scripts/australian_pv/evidence.py restore studies/australian_pv/evidence/current.json
julia --project=. scripts/australian_pv/test_engineering_benchmark.jl
```

Compare `BMOPFTools.jl`'s `CHANGELOG.md` and `changelog.d/` between the two
revisions for behavior changes. The test suite does not catch silent numeric
shifts.
