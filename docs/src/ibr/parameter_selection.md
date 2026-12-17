# [Choosing inverter and controller parameters](@id ibr-parameter-selection)

Every number passed to [`AdvancedInverter`](@ref) or a
[`SequenceController`](@ref) is a modeling claim about hardware or firmware.
This page explains how to choose each one so that a reader can audit it. Each
parameter has one of three kinds of justification:

1. **derived** from the model's own equations and a stated requirement, as
   below (preferred);
2. **sourced** from a cited design reference or standard; or
3. **assumed**, which then needs a sensitivity sweep in the study.

The bibliographic metadata in [IBR references](@ref ibr-references) has been
checked, but standard clauses have not been read from the licensed text. Values
attributed only to a standard remain *to be verified* before publication;
public primary-source checks are identified explicitly below.

## Work in per unit of each device's rating

For a three-phase device with rating ``S`` and nominal phase-to-neutral voltage
``V_n``,

```math
I_r=\frac{S}{3V_n},\qquad Z_b=\frac{V_n}{I_r}=\frac{3V_n^2}{S},\qquad
Y_b=\frac1{Z_b},\qquad C_b=\frac1{\omega Z_b}.
```

The running example is CSIRO's residential three-phase design (Burstinghaus,
CSIRO cross-validation specification, 2026): 10 kVA at 230 V, where a
three-phase connection becomes mandatory. It has ``I_r=14.49`` A,
``Z_b=15.87`` Ω and ``C_b=200.6`` µF. Specify filters, gains and current headroom as fractions of
these bases and convert per device. A fixed ohmic filter or a fixed A/V gain
applied across a fleet of mixed ratings silently gives small and large
inverters different physics and different control effort.

## Output filter

The filter sets the internal-voltage drop, the converter-side carrier ripple and
the LCL resonance. Liserre, Blaabjerg and Hansen (2005) give the usual design
constraints:

- total series inductance at most about 0.1 pu, which bounds the fundamental
  voltage drop and hence the DC voltage needed;
- midpoint capacitance at most about 5% of ``C_b``, which bounds the capacitor's
  reactive power at fundamental frequency;
- resonance between roughly ``10f`` and ``f_{sw}/2``; and
- converter-side inductance large enough to keep the carrier ripple current
  within the semiconductor and inductor ratings.

Check the last constraint with the model itself: enable `pwm_ac_ripple=true`
and read `i_ac_switching_rms` against the leg rating rather than relying on a
closed-form ripple estimate. `filter_resonance_hz` reports the undamped LCL
estimate.

The CSIRO example follows these rules with a 20% converter-side ripple target
(10% forced a 1700 V device class):

| element | value | per unit |
| --- | --- | ---: |
| converter-side ``L_1`` (`x_filter`, `r_filter`) | 4.336 mH, 0.155 Ω | 0.086 |
| grid-side ``L_2`` (`x_filter_grid`, `r_filter_grid`) | 1.4 mH, 0.050 Ω | 0.028 |
| wye ``C_f`` (`c_filter_mid`), damping ``R_d`` (`r_filter_damping`) | 9.945 µF, 3.49 Ω | 0.050 of ``C_b`` |
| four-leg neutral inductor (`x_filter_neutral`, `r_filter_neutral`) | 1.8 mH, 0.064 Ω | 0.036 |

The undamped resonance is 1.55 kHz, between ``10f`` and ``f_{sw}/2=4`` kHz at
8 kHz switching. A three-wire bridge leaves the capacitor star floating
(`c_filter_star=:floating`): the bank then carries no zero-sequence current, and
the native three-leg replacement accepts the full LCL.

For a reduced single-arm study, ``X_f=0.05``–``0.10`` pu with
``X/R\approx10``–``30`` is a defensible assumption: inductor resistance at
line frequency is small, but not zero. For the 10 kVA example, 5% is
``X_f=0.79`` Ω (2.5 mH). A value an order of magnitude smaller makes the
internal voltage essentially equal to the POC voltage and removes the filter
from the study; state that if it is intended. [`AdvancedInverter`](@ref) warns
when a declared filter is below ``10^{-3}`` pu.

## DC-link voltage and modulation

The hull depends on the modulation (`modulation`, see [Scientific
foundations](@ref ibr-scientific-foundations)). Sinusoidal PWM, the default,
injects no common mode, so each pole stays within half the rail. Space-vector
or centered PWM (`modulation=:svm`) reaches the pairwise line-to-line hull. A
balanced internal RMS voltage ``|U|`` needs

```math
V_{dc}\ge\frac{2\sqrt2\,|U|}{m}\quad(\text{sinusoidal, or split link}),\qquad
V_{dc}\ge\frac{\sqrt6\,|U|}{m}\quad(\text{SVM, three/four-leg}).
```

Size ``|U|`` at the highest supply voltage the inverter must operate at plus the
filter drop at rated current. Dead time ``t_d`` removes ``2t_df_{sw}`` of each
leg's linear range, so ``m=1-2t_df_{sw}``. The CSIRO design uses sinusoidal PWM
(no SVM or third-harmonic injection) with ``t_d=0.7`` µs at 8 kHz, so
``m=0.989``. At its 260 V continuous-operation ceiling plus the 29 V series drop
at 1.1 pu, ``|U|\approx289`` V needs ``V_{dc}\ge826`` V (derived). CSIRO
chose 850 V, with the peak link at most 900 V (75% of the 1200 V device class,
for cosmic-ray burnout margin). Unbalance increases the largest phase or
line-to-line voltage; `switching_margin` reports the remaining headroom. Use the
bus voltage of the actual product when it is known, and treat the model's limit
as a check rather than a design.

## DC-link capacitance and ripple-current rating

Capacitance and ripple-current rating are separate constraints. For a
three-wire converter the 2ω power is

```math
\widetilde S=3(U_1I_2+U_2I_1),\qquad
C\ge\frac{|\widetilde S|}{2\omega V_{dc}\,\Delta V_{2}},\qquad
I_{2\omega,rms}=\frac{|\widetilde S|}{\sqrt2V_{dc}},
```

for an open line-frequency DC source (derived; the source-branch
generalization is in the foundations page). The controller choice dominates
this requirement. Take the 10 kVA example at 1% voltage unbalance with
``V_{dc}=850`` V and a 50 V peak ripple allowance (the margin to the 900 V
ceiling):

| operating point | ``\lvert\widetilde S\rvert`` | required ``C`` | ``I_{2\omega,rms}`` |
| --- | ---: | ---: | ---: |
| balanced current (``I_2=0``), rated ``I_1`` | ≈ 100 VA | ≈ 4 µF | 0.08 A |
| plus ``I_2=3`` A of negative-sequence support | up to ≈ 2.2 kVA | up to ≈ 81 µF | up to 1.8 A |

CSIRO's film-capacitor selection is 40 µF for the three-leg bridge, 2 × 65 µF
for the split link and 220 µF for the four-leg bridge (sized for unbalanced
backup supply). Modulation headroom, not 2ω ripple, was their tightest
constraint, so the three-leg link cannot absorb 3 A of negative-sequence
current within 50 V.

A three-phase product sized for balanced operation therefore cannot be assumed
to tolerate a negative-sequence law. Studies should either
(a) use a sourced capacitance and ripple rating for a named product class and
declare `dv2_max` and `i_cap_max`, or (b) treat capacitance as the hardware
counterfactual and sweep it (see [Fleet and hardware studies](network_control_studies.md)). A
capacitance chosen so large that `dv2` never binds removes the trade-off this
model is built to expose; if that is deliberate, say so. Switching ripple,
hold-up energy and control requirements add further lower bounds that the 2ω
formula does not cover.

**Size `i_cap_max` for switching ripple, not only 2ω.** With centered PWM
enabled, the carrier-frequency capacitor current dominates. For a two-level
three-phase bridge at unity power factor and modulation index ``M``, Kolar and
Round (2006) give
``I_{C,rms}\approx I_{ph}\sqrt{2M\left[\tfrac{\sqrt3}{4\pi}+\cos^2\varphi\left(\tfrac{\sqrt3}{\pi}-\tfrac{9M}{16}\right)\right]}``,
about ``0.63\,I_{ph}`` at ``M\approx0.77`` (no filter ripple). For the 10 kVA
example this is about 9.1 A at rated current; the model's conservative carrier
bound gives 11.4 A. A 2ω-only budget of order 1 A would cap the inverter near
10% of its nameplate. Check the declared nameplate
is deliverable before any study: the Australian study's `rated_capability.jl`
solves the AS/NZS 4777.2 volt-var corners and requires apparent power or phase
current, never an internal budget, to be the limit. Declared peak-current limits
need the same check, since the conservative carrier envelope adds to
``\sqrt2\,I_{max}``. With an LCL filter, `pwm_current_envelope=true` bounds the
converter-arm ripple (exact lossless enclosure plus a damped-LCL deviation) and,
separately, the much smaller grid-arm ripple. For the CSIRO example at 900 V:
2.23 A converter peak (three-leg) and 2.74 A (four-leg), against 0.24 A and
0.30 A on the grid arm. With the 25 A module rating, 1.1 pu
(``\sqrt2\cdot15.94=22.5`` A) fits the three-leg bridge but leaves the
four-leg bridge 0.3 A short.

## Current rating and headroom

`i_max` is the per-leg semiconductor (or inductor) rating, distinct from
``I_r=S/(3V_n)``. To deliver rated apparent power at the lowest operating
voltage ``V_{min}``, it must satisfy ``i_{max}\ge S/(3V_{min})``. At 207 V this is
``1.11I_r`` (derived). A headroom of 10–20% is a common assumption;
anything above the supply-voltage requirement is current available for
negative-sequence support. The CSIRO design limits the controlled current to
1.1 pu (15.94 A), so current, not apparent power, binds below about 209 V. When
the carrier ripple is enforced inside `i_max`, add the carrier RMS bound in
quadrature to keep the fundamental limit at 1.1 pu. With `SequencePriorityLimiter(priority=:power)` a
phase can always carry at least ``I_{max}-|I_1|`` of negative-sequence current.

## Losses

Fit `p_loss_fixed`, `a_loss` and `c_loss` to a datasheet efficiency curve at
several load points (for example 10, 20, 30, 50, 75 and 100% of rating) by least
squares on ``P_{loss}=P_0+a\sum|I|+c\sum|I|^2``. Report the fit residual.
Losses enter the DC-availability limit, so a lossless plant overstates
delivered energy by the full converter loss. Without a datasheet curve, scale to
a stated device loss: CSIRO budgets about 40 W per IGBT-diode pair at full output
and 60 °C ambient, about 240 W for a three-leg bridge at 10 kVA. Capacitor ESR (`esr_dc*`) and its
frequency weights come from the capacitor datasheet.

## Volt-var and Volt-watt curves

Use the curve and the *basis* of the jurisdiction being studied. The AS/NZS
4777.2:2020 Australia A curve values below are publicly confirmed by
[Energex STNW1170 v10 (2025), Tables 8–9](https://www.energex.com.au/__data/assets/pdf_file/0010/1072549/STNW1170-Standard-for-Small-IES-Connections.pdf).
The product standard includes Amendment 2:2024, effective August 2025.
This checks curve knots and bases; multiphase monitored-voltage semantics,
priority requirements and complete conformance still require the applicable
licensed standard. Other regional profiles differ.

| curve | knots (V) | ordinates | basis |
| --- | --- | --- | --- |
| Volt-var | 207, 220, 240, 258 | +44%, 0, 0, −60% | rated VA (`q_scale = S`) |
| Volt-watt | 253, 260 | 100%, 20% | rated power (`volt_watt_basis=:rated`) |

A rated basis caps the curve ordinate at availability. A Volt-watt curve
applied to *available* power, or with an earlier or lower knee, curtails more
than the standard at partial irradiance. Such curves are legitimate
sensitivity cases but should not be labeled as the standard.

For quantitative softplus corner deviations and width refinement, see the
[Australia A corner example](@ref australia-a-curve-corners).
In particular, smoothing can put the requested volt-watt power above the
original piecewise-linear ceiling near its lower corner.

## Negative-sequence gain and angle

The static attenuation result in [Phase-aware local control laws](@ref
ibr-phase-aware-control-laws) gives the design rule:

```math
\frac{|U_2|}{|E_2|}=\frac1{|1+g\,e^{j\delta}|},\qquad
g=\kappa_{tot}|Z_2|,\qquad \delta=\arg Z_2-\phi_2.
```

1. **Measure ``Z_2``.** Use the feeder's negative-sequence Thévenin impedance at
   the connection point, for example from
   [`inverter_control_network_voltage_sensitivity`](@ref) in sequence
   coordinates. Do not assume a typical LV angle: a short feeder behind a
   transformer is much more inductive than the cable alone.
2. **Choose the angle.** ``\phi_2=\arg Z_2`` aligns the response (``\delta=0``); any
   ``|\delta|>90°`` can amplify unbalance. Report ``\delta`` for every device.
3. **Choose the attenuation.** For a target ratio ``a<1``, ``g=1/a-1`` when
   aligned; for example ``a=0.8`` needs ``g=0.25``. With a common per-inverter
   gain ``\kappa``, bus ``i`` sees ``g_i=\kappa\left|\sum_jZ_{2,ij}\right|``, where
   the sum over the fleet's measured mutual impedances already accounts for the
   number of inverters. Do not divide by ``N`` again: for ``N`` inverters behind
   one shared impedance this is ``g=N\kappa|Z_2|``.
4. **Check the current.** ``|I_2|=\kappa|U_2|`` must fit the headroom above.
   Express ``\kappa`` in per unit of ``Y_b`` so that heterogeneous fleets receive
   comparable effort.

A gain chosen without these steps can be a no-op (``g\ll0.1``), saturate every
inverter, or point in the wrong direction. Each of these is a different study
conclusion.

## Sensing reference

Declare what the product measures: `sensing_reference=:device` (the plant's
neutral, or ground for a three-wire plant), `:ground`, or a terminal name such
as `"n"` for a three-wire power stage with a neutral sensing lead. Worst-phase
laws respond to the zero-sequence voltage to first order and mean-phase laws to
second order, so this choice changes results on feeders with neutral
displacement.

## Smoothing widths

Smoothing widths are approximation budgets, not tuning knobs. The defaults
(extrema 0.05 V, curve corners 0.05 V, current widths ``2.5\times10^{-5}`` of the
rating, power widths ``5\times10^{-8}`` of the rating) are starting values,
not a universal current-error guarantee. Curve-corner error also depends on
slope, power base and voltage; the Australia A corner example quantifies it.
Use identical widths
for every variant in a matched comparison, record them, and show that halving
them does not change the conclusions.

## What to record

For each study, give a table with: parameter, value, kind (derived / sourced /
assumed), source or derivation, and the sensitivity run that covers it. The
[Australian LV study](https://github.com/frederikgeth/PowerOptLab.jl/tree/main/studies/australian_pv)
README follows this format.
