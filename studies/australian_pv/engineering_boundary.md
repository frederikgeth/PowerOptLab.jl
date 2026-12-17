# Combined switching and nonlinear DC-voltage boundary

This boundary experiment compares the existing LF-only voltage guard with the combined LF/carrier guard, and exercises the four-leg implementation. It is separate from the matched feeder PF/OPF benchmark. All three use the study's CSIRO hardware (10 kVA · 850 V · 40 µF (three-leg) / 220 µF (four-leg) · LCL filter · 8 kHz sinusoidal PWM) and its declared 13 A capacitor and 25 A peak limits, with a deliberately narrow 842.5–857.5 V band so the DC-voltage bound binds. The fixture is described in the [study README](README.md).

![DC extrema, capacitor RMS and phase/neutral peaks](figures/engineering_boundary.png)

The grey rows show averaged integration; blue rows show switched integration. Red identifies a reference that fails an engineering check. The voltage segments span measured minimum to maximum, with a dot at the measured mean. All three meshes (32, 64 and 128 steps/carrier) remain in the saved record; the figure uses the finest mesh.

| Reference | P at POC (W) | Q at POC (var) | I₂ (A RMS) | Switched DC range (V) | Capacitor RMS (A) | Outcome |
|---|---:|---:|---:|---:|---:|---|
| Three-leg: LF voltage only | 1000.000 | -300.000 | 0.235254 | 836.727135–854.402258 | 1.162314 | Fail: DC lower voltage |
| Three-leg: combined bound | 676.773 | -300.000 | 0.000002 | 844.343242–847.364439 | 0.926027 | Pass |
| Four-leg: combined bound | 711.827 | -600.000 | 0.869565 | 845.166694–855.407432 | 1.456492 | Pass |

The three-leg references request the same 1000 W active power, -300 var reactive power and 1 A negative-sequence current. Q has priority. To leave voltage headroom, the combined guard reduces the remaining service: it drops the sequence current and curtails P to 677 W. The four-leg reference has a different declared request (1000 W and per-phase Q of [-600, 0, 0] var); its row demonstrates that topology and is not a matched controller performance comparison.

The record audit covers provenance, mechanism agreement, energy, mesh convergence, extrema witnesses and engineering flags. The LF-only switched reference fails only the DC lower voltage check; its failure remains in the results and is not accepted as hardware-feasible.

These are fixed-POC, feedforward LCL-filter circuits with a constant-power DC input and fixed mean converter loss. The switched circuit dissipates carrier-ripple current in the damping and arm resistances, which the mean loss omits. On the 40 µF link that loss would pull the window mean down by tens of volts, so each switched source also supplies it, as a DC-voltage loop would (3.21–4.27 W, recorded per reference and checked by the audit). The remaining finite-window drift stays in the extrema. This experiment does not isolate a carrier-only error or establish periodic steady state, closed-loop regulation, feeder dynamics or all-time transient bounds. The 10% frozen-current validation allowance remains separate from the coupled thermal bound.

Reproduce from the repository root:

```sh
julia --project=. scripts/australian_pv/prepare_engineering_boundary_emt.jl /tmp/boundary_inputs.json
julia --project=. scripts/australian_pv/emt_circuit.jl /tmp/boundary_inputs.json /tmp/boundary_emt
python3 scripts/australian_pv/audit_emt.py /tmp/boundary_inputs.json /tmp/boundary_emt
python3 scripts/australian_pv/plot_engineering_boundary.py
```

The plotting command reaudits the committed records before regenerating the figure, table and report. New simulations retain their own input/source hashes and are not relabeled as the committed campaign.
