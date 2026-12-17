# Declared switching-envelope validation domain

Checks the LCL carrier-ripple envelopes used for converter- and grid-side current, peak and DC-charge bounds against a periodic sampled LCL solution in a separately coded NumPy script, over 972 predeclared operating points. The domain is declared in the preparation script; publication cannot shrink it to accepted points. Fixture limits are the declared ones (13 A capacitor, 25 A module peak); they only decide which points are labelled infeasible, not whether the approximations hold. Current study fixture and results: [study README](README.md).

| Dimension | Declared values |
|---|---|
| Topology | Three-leg; four-leg with explicit neutral |
| Total converter P | 0, 1200, 10000 W |
| Total converter Q | −4000, 0, +4000 var |
| Negative-sequence current | 0, 1.5 A RMS |
| Negative-sequence voltage | 2% of positive sequence |
| Sequence angle | 0°, 120°, 240° |
| Fraction of the sinusoidal modulation ceiling (m = 0.9888) | 0.30, 0.70, 0.98 |
| Carrier/line angle | 0°, 60°, 120° |
| Four-leg zero-sequence current | 0.15 A RMS |
| PWM | Sinusoidal, shared triangular carrier, 8 kHz |
| Sampling meshes | 8192, 16384 samples per carrier |

![Conservatism of phase-current and coupled DC-charge bounds](figures/engineering_domain.png)

The figure shows the largest ratio over P/Q, sequence and carrier-angle variations in each topology/modulation group. A ratio below one means the sampled waveform stays within its analytical carrier envelope; it does not measure total inverter utilization. Duties are set at the 850 V nominal link; the carrier response is driven at the 900 V ceiling at which the AC envelopes are declared. Bounds keep their all-duty derivation (exact lossless converter arm plus the LCL deviation) and are not fitted to this sweep.

The largest Julia (event-exact) versus NumPy (sampled) LCL current difference is 0.000340 A; the largest frozen-current DC-extremum difference is 0.001968 V. Across meshes, the largest RMS difference is 0.000696 A and the largest coupled-charge peak difference is 0.004162 V. The NumPy check also enforces periodic closure and three-wire KCL, and checks converter, grid and neutral RMS and peak envelopes.

513 points are rejected by at least one modelled limit under the declared fixture and keep their failure names. These include intentionally stressed power/current combinations and conservative sufficient bounds. Rejection by such a bound does not prove physical hardware infeasibility. Carrier-domain agreement does not establish an acceptable dispatch. The engineering-feasibility labels are Julia SI-model diagnostics; the NumPy check validates carrier mechanisms, bounds, coverage and retention, not all those feasibility labels.

Hardware: CSIRO 10 kVA design (850 V link, 40 µF three-leg / 220 µF four-leg, LCL 4.336 mH + 9.945 µF/3.49 Ω + 1.4 mH, 1.8 mH four-leg neutral inductor, 8 kHz sinusoidal PWM), with the declared 13 A capacitor / 25 A peak limits. This is a frozen-bus/frozen-reference LCL carrier approximation with periodic mean-subtracted charge. It does not establish coupled nonlinear transient bounds, cumulative DC-energy drift, dead-time effects or closed-loop stability. The calibrated 10% capacitor thermal allowance is separate and is not validated or retuned by this carrier sweep. Representative averaged/switched EMT is documented in the [boundary experiment](engineering_boundary.md); the [matched benchmark](engineering_benchmark.md) checks the coupled thermal bound against switched EMT.

Reproduce from the repository root:

```sh
julia --project=. scripts/australian_pv/prepare_engineering_domain.jl /tmp/domain_inputs.json
python3 scripts/australian_pv/audit_engineering_domain.py /tmp/domain_inputs.json /tmp/domain_audit.json
python3 scripts/australian_pv/test_engineering_domain.py
python3 scripts/australian_pv/plot_engineering_domain.py
```

Restore the full committed inputs using [the evidence index](evidence/README.md) before these saved-record commands; the plot reruns the complete audit. Twelve tests cover full-domain acceptance and corrupted coverage, bounds, envelopes, LCL references, hardware, currents, gates, sources and failure flags.
