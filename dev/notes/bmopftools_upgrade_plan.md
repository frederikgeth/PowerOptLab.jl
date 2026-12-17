# BMOPFTools upgrades

Section 1 covers `d621aad0 → 90597149` (PR #91). Section 2 covers the next
move, `90597149 → 4a0424a5`.

## 1. d621aad0 → 90597149

Tracker for moving the BMOPFTools source pin from `d621aad0` (the merge of
BMOPFTools#539, 6 December 2026) to BMOPFTools `main` at `90597149`
(11 December 2026). Status keys: `[ ]` open, `[~]` in progress, `[x]` done,
`[U]` needs a user decision. Update this file in the same commit as the work
it tracks.

### Upstream delta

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

#### Upstream changes that touch PowerOptLab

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

### Phases

#### P1: pin bump and API migration (this PR)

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
- [~] CI on Julia 1.10 (compatibility floor) and 1 (current stable). All
  checks pass except the Julia 1.10 Linux test job: one PCC fleet case fails
  (see Q3 below). The "PWL and CCOpt" jobs needed the MathOptComplements 0.1.2
  pin first.

#### P2: Australian-PV evidence regeneration (required before merge)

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

#### P3: follow-ups (separate PRs)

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

#### P4: upstream watch

- [ ] BMOPFTools#542 (open). When it is fixed, retry the Australian-PV
  terminal solver options without `mu_strategy = monotone` on Julia 1.10, 1.12
  and the 1.13 pre-release, and regenerate the evidence if they change.

## 2. 90597149 → 4a0424a5

BMOPFTools `main` at `4a0424a56bd186e0f7ed64e95ea677cdda6bb668`
(13 December 2026).

### Upstream delta

- 73 commits, 22 merged PRs, 156 files (+7.5k / −1.3k lines). Mostly
  transformer modelling and OpenDSS import fixes, plus objective scaling and an
  in-package MCP server. The version stays 0.1.0.
- **New dependency:** PrecompileTools (for the MCP server's precompile
  workload). BMOPFTools precompilation goes from about 9 s to 53 s locally,
  in every CI job that builds it. A new `[apps]` entry, `bmopf-mcp`, does not
  affect PowerOptLab. PowerIO and MathOptComplements floors are unchanged.
- **Public API:** nothing removed. Two names added:
  `with_objective_scaling`, `opf_transformer_tap_reciprocal_key`.
- **Private helpers:** all 14 keep their signatures. **`_nw_phase_terminals`
  and `_nw_windings` change meaning for two-terminal windings.** Any
  two-terminal map is one coil from its first terminal to its second, and
  `_nw_windings` reports it as `WYE` whatever its configuration. For example,
  `["a","b"]` used to be two phases with no neutral.

### Upstream changes that touch PowerOptLab

| Upstream change | PowerOptLab exposure | Action |
|---|---|---|
| **Breaking:** a two-terminal coil map is oriented by terminal order (`["n","a"]` is a reversed coil). `kron_reduce_neutrals` refuses reversed coils | No neutral-first transformer map in `src/`, `test/`, `examples/`, `scripts/`, `studies/` or `data/` | None |
| Two-terminal `n_winding` windings are one coil (`_nw_phase_terminals`, `_nw_windings`) | The SE preflight (`state_estimation_support.jl`) and the constrained-SE weight check (`constrained_state_estimation.jl:565`) call both helpers. They now agree with the upstream primitive. A two-terminal winding marked `DELTA` is no longer rejected by the preflight | None; record it in the private-surface note (Q4) |
| An explicit zero `r_neutral_*` / `x_neutral_*` (both zero) grounds that side solidly; absent fields still stamp nothing | Only `test/helm_tests.jl:803` sets a zero, `x_neutral_to = 0` next to `r_neutral_to = 2` | None |
| **Breaking:** `solve_pf` no longer caps transformers at nameplate. Center-tap half windings are capped at `s_rating / 2` in the OPF | PowerOptLab's center-tap use is SE and HELM (no rating rows). Its few `solve_pf` calls have no overloaded transformer | None |
| `from_dss`: winding-2 tap leakage, `leadlag` on step-up units, unequal center-tap legs, `leadlag=lead` clock 11, zig-zag units | HELM OpenDSS-parity tests and SE fixtures import with `from_dss` | None: tests pass |
| One-bond wye regulator bank: its shared reference must be perfectly grounded, otherwise refused | SE regulator fixtures | None: tests pass |
| `wye_delta` / `delta_wye` that are not three-phase are refused | None in PowerOptLab | None |
| **Objective scaling**, `objective_scale = :auto` by default: where BMOPFTools creates the JuMP model, an objective whose largest start gradient is below 1 is divided by it inside an MOI layer, and values and duals are scaled back | Eight call sites create the model through `build_opf_model(net; …)` without `model=` and then set their own objective: the voltage-aware fleet (PCC fleet tests), current projection, service allocation, operating constraints, closed-loop evidence, the inverter control study, state estimation, and the Australian-PV `solve_engineering_coordinated`. The last one also has its own `objective_scale` keyword, which multiplies the objective before the layer sees it | Measured: the Australian-PV benchmark is bit-for-bit unchanged, iteration counts included, and all tests pass. Decide per call site whether to keep `:auto` or pass `objective_scale = :off` (Q4) |
| `solve_opf` / `solve_feasibility_opf` set `constr_viol_tol = 1e-8` in per unit | PowerOptLab uses `build_opf_model` + `optimize_opf!` with its own solver options | None |
| A `SINGLE_PHASE` IBR builds monitored voltage magnitudes only for curves that read them | `bilevel.jl:329` reads the magnitude of the Volt-watt curve it is controlling, which exists | None: bilevel tests pass |
| `inv_neff` of free-tap `wye_delta` / `delta_wye` is registered (`opf_transformer_tap_reciprocal_key`) | Not used | None |

### Local verification at 4a0424a5 (pin edited in the working tree only)

- Full suite, Julia 1.12.6: 23,759/23,759, plus Aqua 11/11. No new warnings;
  the remaining ones are the known `from_dss` diagnostics and two expected
  state-estimation warnings.
- Australian-PV benchmark regenerated into a scratch folder. Declared fixture
  15/15 with PF/OPF agreement, legacy fixture 11/15. Every case and device
  quantity and every iteration count is bit-for-bit identical to the sealed
  `ec8d14a` records.
- PCC fleet test file on macOS, Julia 1.10.11: 240/240.

### Phases

#### Q1: pin bump

- [x] Move the root and `docs/` `[sources]` pins and the pin in
  `docs/src/contributing.md` to `4a0424a56bd186e0f7ed64e95ea677cdda6bb668`,
  then `Pkg.update("BMOPFTools")`. No source change is needed.
- [ ] CI on Julia 1.10 and 1. Expect every job to take about 45 s longer
  (precompile workload).

#### Q2: Australian-PV evidence reseal (required, mechanical)

`Project.toml` is hashed into the sealed evidence, so Q1 makes it stale even
though the physics is unchanged.

- [x] Regenerated every root from the clean commit `3ab378fe`: matched
  benchmark 15/15 with PF/OPF agreement, legacy 11/15 (exit 1 by design),
  60 matched EMT references enclosed, carrier domain 972 points / 36,033
  checks, DC boundary 749 checks. Frozen in `80ca638`, packed as bundle
  `79c72664…` (369 files) with `current.json` = `current-80ca638.json`. The
  `ec8d14a` bundle and manifest were dropped and the raw records untracked.
- [x] Bit-for-bit identical to `ec8d14a` (case and device quantities,
  agreement record, rated-capability gate, iteration counts). Every CI
  evidence gate passes locally from a fresh `restore`.

#### Q3: Linux Julia 1.10 PCC fleet failure (blocks a green #91)

On #91 at `90597149`, `inverter_pcc_fleet_tests.jl:38` fails for
`sequence_vv_vw source=1.03 PV=0.5` (objective `loss`, Ipopt
`Restoration_Failed`) on ubuntu Julia 1.10 only: 23,749 passed, 1 failed. It
passes on Julia 1 in CI and on macOS Julia 1.10.11 and 1.12.6 locally. This
is the start-sensitive family of BMOPFTools#542. The solver options were
already tuned for it in #90.

- [ ] Rerun the job with the Q1 pin. The objective-scaling layer changes this
  model's solver path, so the result may differ.
- [ ] If it still fails, reproduce it on Linux x86_64 Julia 1.10 (CI debug
  run or container) and save the Ipopt log.
- [U] If the failure is specific to that platform, choose: (a) a second
  attempt from a different start in the test only, (b) `@test_broken` on
  Linux x86_64 Julia 1.10 that cites #542, or (c) leave the job red until
  #542 is fixed. Changing the study's solver options would need another
  evidence regeneration.

#### Q4: follow-ups (separate PRs)

- [ ] Objective scaling: for the eight model-creating call sites, decide
  whether to keep `:auto` or pass `objective_scale = :off` to keep their
  established solver paths. Retire or document the Australian-PV script's
  own `objective_scale` keyword, which predates the upstream layer.
- [ ] Add the two-terminal-winding semantics of `_nw_phase_terminals` /
  `_nw_windings` to the private-surface item in section 1 P3. Add a
  PowerOptLab test that pins the SE preflight's behaviour for a two-terminal
  `n_winding` winding.
- [ ] Consider setting the PrecompileTools preference
  `precompile_workload = false` for BMOPFTools in CI to save the extra ~45 s
  per job, if CI time matters.

## 3. 4a0424a5 → e69d7722

Pin bumped in this PR (`claude/poweroptlab-inverter-specs-bbff86`), together
with the CSIRO inverter specification work. 42 upstream commits.

### Upstream changes that touch PowerOptLab

- **Finding codes renamed (breaking, #742).** Codes whose severity broke the
  new severity rules (#740) moved from `W.SOL.*` to `E.SOL.*`/`I.SOL.*`.
  PowerOptLab matches no Finding code by string, so nothing changes here.
- **Two-terminal `THREE_LEG` IBR built as one coil (#754).** This affects
  native BMOPFTools IBRs only; PowerOptLab replaces study IBRs with its own
  `AdvancedInverter` stamps.
- **Zero generator/IBR ratings are valid off ratings (#757, #765).** No
  PowerOptLab fixture uses a zero rating.
- **Inferred current ratings become scale hints (#747) and
  `OpfScaling(:zonal_ampacity)` is added (#745).** The default scaling is
  unchanged, so PowerOptLab call sites keep their solver paths.
- **POUNCE: FERAL's inner refinement off in `solve_opf` (#771).** PowerOptLab
  does not use POUNCE.
- **Precompiled OPF path (#741).** This makes the first solve faster. Model
  building is unchanged.
- The rest is documentation, figures and global-bound internals.

### Verification

- Full suite at the bumped pin together with the inverter changes (Julia
  1.12, macOS).
- The Australian-PV evidence was regenerated in the same PR, for the CSIRO
  hardware rather than for the pin; see the study README.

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
