# Australian LV photovoltaic study: local inverter control versus OPF

**Current results:** [matched PF/OPF benchmark](engineering_benchmark.md) (generated
from audited records). **Earlier campaigns:** [study history](HISTORY.md).
**Evidence and restore commands:** [evidence index](evidence/README.md).

## Question

Twelve 10 kVA three-phase PV inverters, built to CSIRO's residential
cross-validation design, sit on a real Australian LV feeder. Each
runs a local volt-var/volt-watt (VV/VW) controller with Australia A settings
from AS/NZS 4777.2. Four controller variants are mixed in one feeder:
mean-voltage, worst-phase and positive-sequence sensing on three-leg bridges,
and per-phase control on four-leg bridges. The inverter model includes converter
current, LCL filter, DC link, sinusoidal-PWM ripple and nonlinear DC-link
energy.

The study asks:

1. Do the simulation (local fixed point) and the optimisation (OPF) give the
   same answer when they are given the same reactive service?
2. With the same reactive service, does central dispatch export more?
3. What does releasing the volt-var obligation buy, and when does the feeder
   voltage limit bind?

## Network

CSIRO's *Realistic Australian Medium Voltage Feeder with Associated Low Voltage
Feeders*, Geth et al. (2025), v1, [DOI 10.25919/ghnz-bk28](https://doi.org/10.25919/ghnz-bk28),
feeder `LV3_55bus` (CC BY-NC-SA 4.0; see `source/provenance.json`). It has 12
customers on a 500 kVA, 11 kV/433 V transformer with explicit neutral and
grounding. The feeder is short and stiff, so voltage differences between
customers are small.

Deliberate study changes: every customer gets a three-phase connection and
one inverter; demand is 1.5 kW per customer (PF 0.95) with a systematic
60/25/15 % A/B/C phase split; the 11 kV source has a 1 % negative-sequence
component. These are transparent hypothetical settings, not measured profiles.
Power flows are solved by BMOPFTools; equivalence with OpenDSS is not claimed.

## Inverter fixture

The hardware is CSIRO's three-phase residential inverter design (E.
Burstinghaus, design specification presented to the project technical
committee, November 2026): topology A (three-leg, three-wire) for the mean,
worst-phase and sequence controllers, and topology C (four-leg) for the
per-phase controller. Each value is *sourced* from that design, *derived* from
a stated requirement, or *assumed*.

| Parameter | Value | Kind | Basis |
|---|---|---|---|
| Rating | 10 kVA (14.49 A at 230 V) | sourced | CSIRO: where a three-phase connection becomes mandatory |
| Current limiter | 1.1 pu = 15.94 A fundamental | sourced | CSIRO; current, not S, binds below about 209 V |
| Phase RMS rating | 15.99 A (three-leg), 16.02 A (four-leg) | derived | 1.1 pu in quadrature with the plant's carrier RMS bound |
| DC link | 850 V; band 800–900 V | sourced / assumed | CSIRO: peak ≤ 75 % of 1200 V; 800 V floor assumed |
| DC capacitance | 40 µF (A), 220 µF (C) | sourced | CSIRO film-capacitor selection |
| LCL filter | L1 4.336 mH / 0.155 Ω, L2 1.4 mH / 0.050 Ω, Cf 9.945 µF wye + Rd 3.49 Ω | sourced | CSIRO (Liserre et al. design rules, 20 % ripple); resonance 1.55 kHz |
| Capacitor star | floating (A), on the neutral (C) | sourced | three-wire versus four-wire |
| Neutral inductor (C) | 1.8 mH / 0.064 Ω | sourced | CSIRO |
| Switching | 8 kHz sinusoidal PWM, no SVM or third harmonic | sourced | CSIRO |
| Modulation limit | m = 0.989 | derived | 0.7 µs dead time at 8 kHz removes 2·t_d·f_sw |
| 2ω ripple cap | 50 V peak | derived | 850 V + 50 V reaches the 900 V ceiling |
| Losses | 20 W + 4 W/A + 0.07 W/A² per phase | assumed | scaled to CSIRO's ~40 W per IGBT-diode pair at full output |
| **Capacitor RMS rating** | **13 A** | derived | nameplate at the AS/NZS 4777.2 corners needs 11.70 A under the model's conservative carrier bound; +10 % |
| **Phase/neutral peak rating** | **25 A** | sourced | MIP25R12E1ATN 1200 V / 25 A module |
| Volt-var | 207/220/240/258 V → +44/0/0/−60 % of rated VA | sourced | Energex STNW1170 v10 (2025), Table 8 (Australia A) |
| Volt-watt | 253/260 V → 100/20 % of rating | sourced | same, Table 9 |
| Priority | reactive (var) priority | assumed | study setting; check against the AS/NZS 4777.2 clause before relying on it |
| PV array | 8.33 kW per site (5/6 of rating) | assumed | keeps the earlier campaigns' DC:AC ratios |

**Rated-capability gate.** Before any feeder run,
[`rated_capability.jl`](../../scripts/australian_pv/rated_capability.jl) checks
that each plant delivers 10 kVA at 207, 230 and 258 V with the Australia A
volt-var extremes. The limiting quantity must be apparent power, phase current
or the manufacturer's module peak rating, never a study budget. The three-leg
plant reaches 10 kVA at every corner. At 207 V with +44 % Q, the 25 A module
holds the four-leg plant to 9.96 kVA (99.6 %): 1.1 pu fundamental (22.5 A peak)
plus the 2.7 A LCL carrier bound at 900 V just exceeds 25 A. The capacitor
current at rated unity PF (11.4 A modelled) is above the Kolar & Round (2006)
estimate of about 0.63 × 14.5 A = 9.1 A, as expected of a conservative bound.

The earlier 1 A capacitor and 14 A peak budgets have no operating point on this
plant: the four-leg's idle carrier capacitor current alone is about 6 A. They
are no longer reported as a sensitivity; `run_engineering_benchmark.jl ...
legacy` and `rated_capability.jl legacy` still run them as a diagnostic.
Earlier campaigns used a 6 kVA, 750 V, 300 µF, L-filter, 10 kHz centred-PWM
fixture; see [history](HISTORY.md).

## Conditions and modes

| Condition | Source | PV per site (kW) | Purpose |
|---|---|---|---|
| `nominal` | 1.00 pu, 1 % U₂ | 2.08 / 5 / 8.33 | baseline |
| `high_source` | 1.03 pu | 2.08 / 5 / 8.33 | high upstream voltage |
| `rotated_unbalance` | 1.00 pu, 2 % U₂ rotated 90° | 2.08 / 5 / 8.33 | unbalance sensing |
| `night` | 1.03 pu | 0 | volt-var with no PV |
| `oversized_dc` | 1.03 pu | 3.33 / 8 / 13.3 | feeder-limited: arrays up to 133 % DC:AC |

| Mode | What is solved |
|---|---|
| `local` | Fixed point of each site's local VV/VW allocation and the network power flow. Local controllers do not enforce 253 V. |
| `opf_equal_service` | OPF maximising export with each site's exact local VV request and VW ceiling imposed at the OPF's own voltages, plus the 253 V planning limit. |
| `opf_vv_released` | OPF maximising export with Q free (volt-var released), plus the 253 V limit. Under AS/NZS 4777.2 this needs network-operator agreement. |

**PF/OPF agreement.** For every condition, the equal-service OPF *without*
the 253 V row must reproduce the local fixed point (voltages within 1 mV, site
P and Q within 0.5 W/var). Two separately built formulations give one
equilibrium; the audit fails if they do not.

## Findings

The generated [benchmark report](engineering_benchmark.md) has the numbers.

- Where the feeder voltage is not binding, volt-var costs almost no export:
  every site is limited by its PV availability. Releasing volt-var gains only
  converter and filter losses (0.2–0.3 kW of about 59.6 kW).
- Equal-service OPF matches local control wherever local control meets
  253 V. Central dispatch has no export advantage at equal service on this
  feeder.
- With 10 kVA inverters, local control slightly exceeds the 253 V planning
  limit at a 1.03 pu source (`high_source`, 253.16 V) as well as in the
  feeder-limited `oversized_dc` case (253.53 V). Equal-service OPF must
  curtail to meet it (3.5 kW and 18.3 kW). Released OPF meets it with less
  absorption and slightly more export than local control (+0.3 and +0.5 kW).
  In `oversized_dc` three four-leg sites then reach the 25 A module peak.
- At night, local volt-var absorbs 44 kvar across the feeder and imports
  1.45 kW of converter and filter losses.
- The earlier headline (4–13 kW "recovered" by coordination) was an artefact of
  the 1 A capacitor budget. See [history](HISTORY.md).

## What this does not show

- Conformity with AS/NZS 4777.2 or Energex STNW1170. STNW1170 §4.3.3 requires
  balanced AC output from multiphase inverters, so per-phase four-leg control is
  a research counterfactual.
- Dynamic behaviour: controller response times, PLL, feeder dynamics and the
  10-minute averaging of the 258 V sustained-overvoltage setting. Snapshots are
  treated as their own 10-minute average.
- Global optimality: OPF results are local optima of a nonconvex problem.
- Out-of-sample validation of the thermal bound. The EMT enclosure check uses
  the same selection rule after the bound was revised (roadmap R13).
- Scalability: one 55-bus feeder with 12 sites (roadmap R11/R15).

## Validation

- **Saved-point audit** (`audit_engineering_benchmark.jl`): rebuilds every
  saved point in SI, checks hardware, policy and the PF/OPF agreement, and
  rejects corrupted records (`test_engineering_benchmark.jl`).
- **Network check** (`network_si_audit.py`): separately coded Python
  reconstruction of feeder currents and limits at the fundamental frequency.
- **EMT** (`emt_circuit.jl`): separately coded averaged and switched circuit at a
  fixed POC voltage, one highest-capacitor-stress site per condition, mode and
  controller group. It checks that the modelled capacitor current encloses the
  switched one. It is not a PSCAD/PLECS comparison or a hardware test.
- **Carrier-model validation** ([domain](engineering_domain.md),
  [DC boundary](engineering_boundary.md)): checks the carrier approximations
  across P/Q, sequence and modulation, under the declared 13 A / 25 A limits.
  Those limits only decide which points are labelled infeasible. The DC
  boundary narrows the DC band to ±7.5 V so that the DC-voltage bound binds.

## Reproduce

```sh
julia --project=. scripts/australian_pv/rated_capability.jl
julia --project=. scripts/australian_pv/run_engineering_benchmark.jl /tmp/bench python3
julia --project=. scripts/australian_pv/audit_engineering_benchmark.jl /tmp/bench python3
julia --project=. scripts/australian_pv/prepare_engineering_benchmark_emt.jl /tmp/bench /tmp/emt_inputs.json
julia --project=. scripts/australian_pv/emt_circuit.jl /tmp/emt_inputs.json /tmp/emt
python3 scripts/australian_pv/audit_engineering_benchmark_emt.py /tmp/emt_inputs.json /tmp/emt /tmp/bench
```

The benchmark takes a few minutes on a laptop. Restore the committed records
from the [evidence index](evidence/README.md) before running saved-record tests.

## Glossary

- **Fixed point (local mode):** the operating point where every inverter's
  local controller output is consistent with the voltages it causes.
- **Equal service:** the same reactive power at every site as its local
  volt-var curve requests at the solved voltages.
- **Carrier bound:** an upper bound on PWM ripple currents over a switching
  period, used for capacitor and peak limits; conservative by construction.
- **Rated-capability gate:** the nameplate check described above.
- **Planning limit:** 253 V phase-neutral at every LV bus (AS 61000.3.100 upper
  steady-state value), used as an illustrative study criterion.
