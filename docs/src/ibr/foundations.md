# [Scientific foundations](@id ibr-scientific-foundations)

This page derives the equations stamped by [`AdvancedInverter`](@ref). All
phasors are fundamental-frequency RMS quantities in an `a-b-c` phase order.
Displayed equations use SI units; the implementation applies the same equations
after converting AC quantities to the network's per-unit bases.

## Notation

A few letters are conventional in more than one of the fields this page draws
on. The table fixes what each means here.

| Symbol | Meaning | Convention |
| --- | --- | --- |
| ``U_x``, ``V_{p,x}``, ``M_x`` | converter internal, POC and LCL-midpoint phase-to-neutral voltages | RMS phasor |
| ``I_x``, ``I_{c,x}``, ``I_{g,x}``, ``I_{sh,x}`` | phase current; converter-arm, grid-arm and midpoint-shunt currents | RMS phasor, positive toward the POC |
| ``I_n``, ``J`` | neutral current ``-\sum_x I_x``; return current ``\sum_x I_x`` into a split-link midpoint | RMS phasor |
| ``I_0, I_1, I_2`` | zero-, positive- and negative-sequence currents | RMS phasor |
| ``\alpha`` | Fortescue operator ``e^{j2\pi/3}`` | |
| ``\alpha_u, \alpha_l`` | upper and lower half-bank shares of the neutral current | dimensionless |
| ``S``, ``\widetilde S`` | complex power ``\sum U I^*``; oscillating power ``\sum U I`` | ``|\widetilde S|`` is a peak amplitude |
| ``V_{dc}``, ``C_{eq}`` | mean DC-link voltage and equivalent bus capacitance | |
| ``D`` | 2ω DC-bus voltage ripple | peak phasor |
| ``N``, ``\bar N``, ``N_2`` | split-link midpoint displacement at ω, its mean, and at 2ω | ``N`` RMS phasor; ``\bar N`` volts; ``N_2`` peak phasor |
| ``B`` | split-link total-bus ripple at ω | RMS phasor |
| ``\rho`` | split-link source-current ratio (Section 6) | dimensionless |
| ``\rho_{dc}`` | carrier-frequency DC network margin (Section 9.3) | dimensionless |
| ``m`` | utilization factor `m_max` on the ideal switching hull | |
| ``N_s``, ``\theta_k`` | number of rail samples `n_samples` and sample angles | |
| ``\beta(d,K)``, ``\Delta_\alpha`` | carrier-coupling variance bound and damping residual (Section 9.2) | |

## 1. Reference directions and internal node

For phase `x`, current ``I_x`` is positive from the converter toward the POC.
AC power is positive when injected into the network. DC power is positive when
drawn from the DC source. Let ``V_{p,xn}`` and ``U_{xn}`` be POC and converter
internal phase-to-neutral voltages. The most general implemented series element
is a primitive conductor-domain impedance ``\mathbf Z_f=\mathbf R_f+j\mathbf
X_f``. Its conductor order is `phase_terminals`, followed by `neutral` when a
physical neutral exists. In the reduced, single-arm model, with

```math
\mathbf J=[I_a,I_b,I_c,I_n]^T,\qquad I_n=-\sum_x I_x,
```

conductor KVL is

![Four-conductor internal-node filter and current directions](../assets/ibr/four-conductor-filter.svg)

```math
\boldsymbol{\Delta V}=\mathbf Z_f\mathbf J,
\qquad
\boxed{U_{xn}-V_{p,xn}=\Delta V_x-\Delta V_n.}
```

The scalar parameters are the diagonal special case. With phase impedance
``Z_x`` and neutral impedance ``Z_n``, subtracting the neutral-conductor drop
recovers

```math
\boxed{U_{xn}-V_{p,xn}=Z_xI_x+Z_n\sum_y I_y.}
```

The second term is shared by all phases. Omitting it treats the neutral as an
ideal zero-impedance reference even when a real return conductor is present. For
a 3-wire bridge, ``\sum I_x=0``, so it vanishes automatically. For a
single-phase two-wire connection it gives the expected loop impedance
``Z_x+Z_n``. Full `r_filter_matrix` and `x_filter_matrix` inputs additionally
retain unequal self impedances and phase-phase, phase-neutral, or neutral-phase
mutual coupling. Reciprocity is enforced by symmetry; ``\mathbf R_f`` must be
positive semidefinite so the element cannot generate real power.

### Explicit LCL midpoint

When a grid-side arm or `c_filter_mid` is supplied, the model inserts an
internal filter midpoint. Let ``M_{xn}`` be its phase-to-neutral voltage,
``I_{c,x}`` converter-arm current, and ``I_{g,x}`` grid-arm current:

![Explicit LCL circuit and current reference directions](../assets/ibr/generated-lcl-circuit.svg)

```math
\boxed{U-M=\mathcal Z_c(I_c)},\qquad
\boxed{M-V_p=\mathcal Z_g(I_g)},\qquad
\boxed{I_{c,x}=I_{g,x}+I_{sh,x}}.
```

``\mathcal Z_c`` and ``\mathcal Z_g`` denote the primitive conductor-domain
drop operation above, including subtraction of the neutral-conductor drop. Each
arm may use independent scalar or full matrix parameters. The midpoint branch
is a per-phase capacitor in series with a damping resistor:

```math
Y_{sh}(\omega)=\frac{1}{R_d+1/(j\omega C_f)}=G_f+jB_f,
\qquad I_{sh,x}=Y_{sh}M_{xn}.
```

Consequently, converter current and grid current are not interchangeable.
`i_max` limits ``I_c``; `i_grid_max` independently limits ``I_g``. For a
three-leg bridge, ``\sum I_c=0`` still applies at the converter.

The midpoint capacitors are always connected in wye to the plant's `neutral`
terminal, or to ground when `neutral=nothing`. Through that star point they
exchange zero-sequence current ``-Y_{sh}M_0`` with the grid; this is a filter
path, not a fourth semiconductor leg. Many three-wire inverters instead use a
floating-star or delta capacitor bank, which has no zero-sequence path, and
the model does not represent that connection. The difference is visible. With
a grounded star, a three-leg plant asked for balanced grid current
(`current_allocation=:balanced_grid`) is infeasible whenever the POC voltage
contains zero sequence, because ``I_{g,0}=0`` and ``I_{c,0}=0`` together force
``M_0=0`` and hence ``V_{p,0}=0``.

If ``C_f=0``, KCL gives ``I_c=I_g`` and the two series arms collapse exactly to
their summed impedance. This limiting case is tested against the original
single-arm formulation.

The optional POC shunt remains a separate scalar phase-to-neutral susceptance
``b_p``:

```math
I_{p,sh,x}=j b_p V_{p,xn}.
```

It changes POC reactive exchange but is not part of the LCL midpoint KCL.

The explicit LCL is evaluated only at the snapshot's fundamental frequency. For
scalar inductive arms, the result reports the familiar undamped estimate

```math
f_r=\frac{1}{2\pi}\sqrt{\frac{L_c+L_g}{L_cL_gC_f}},
\qquad L_c=\frac{X_c}{\omega},\quad L_g=\frac{X_g}{\omega}.
```

This is a screening diagnostic, not a stability claim. Matrix-valued filters do
not have one scalar resonance, and controller delay, grid impedance, damping
strategy, frequency-dependent parasitics, and modal resonances require an
impedance scan or dynamic model.

## 2. Power and loss bookkeeping

Converter-side and POC powers follow directly from their respective currents:

```math
S_{conv}=P_{conv}+jQ_{conv}=\sum_x U_{xn}I_{c,x}^*,\qquad
S_{poc,series}=\sum_x V_{p,xn}I_{g,x}^*.
```

For the reduced primitive, the real-power difference is

```math
P_{conv}-P_{poc,series}=\Re\{\mathbf J^H\mathbf Z_f\mathbf J\}
=\mathbf J^H\mathbf R_f\mathbf J.
```

For the scalar diagonal parameterization this becomes

```math
P_{conv}-P_{poc,series}
=\sum_x R_x|I_x|^2+R_n\left|\sum_x I_x\right|^2.
```

For the explicit LCL, the same balance extends across both arms and the damping
branch:

```math
\boxed{P_{filter}=P_{conv}-P_{poc}
=\mathbf J_c^H\mathbf R_c\mathbf J_c
 +\mathbf J_g^H\mathbf R_g\mathbf J_g
 +R_d\sum_x|I_{sh,x}|^2.}
```

`result.p_filter_loss` reports this terminal difference. It is distinct from
the fitted semiconductor `p_loss`; `p_dc=p_conv+p_loss+p_cap_loss` therefore
includes the filter loss implicitly through the converter-side power required to deliver a
given POC setpoint.

The semiconductor loss fit is kept separate:

```math
P_{loss}=P_0+a\sum_{\ell\in\mathcal L}|I_\ell|
              +c\sum_{\ell\in\mathcal L}|I_\ell|^2,
\qquad P_{dc}=P_{conv}+P_{loss}+P_{cap}.
```

``P_{cap}`` is the capacitor ESR loss of Section 8 and is zero unless an ESR is
declared.

``\mathcal L`` contains the three phase legs and, for `:FOUR_LEG`, the neutral
leg carrying ``I_n``. For `:SPLIT_DC` there is no fourth semiconductor leg;
neutral-induced capacitor heating is handled in the capacitor budget. The same
``a`` and ``c`` are applied to every included leg, so they should be understood
as an equivalent fitted per-leg curve. Device-specific phase/neutral coefficients,
temperature feedback, switching-state dependence, and reverse-conduction maps
remain future refinements.

Numerically, the current-linear term uses the shifted smooth norm
``\sqrt{|I|^2+\epsilon^2}-\epsilon``. It is zero at zero current,
underestimates ``|I|`` by less than ``\epsilon``, and avoids the singular
Jacobian of an exact current-magnitude equality at the origin. For a phase leg
``\epsilon`` is ``10^{-9}`` of the declared `i_max`, or 1 mA when no rating is
declared. Every width is then capped so that the total loss deficit
``a\sum_\ell\epsilon_\ell`` is at most 0.1 mW per inverter. The fourth leg uses
its share of that watt budget, capped at 1 mA, because its current can vanish
while the phase currents do not. Reported losses in the physical acceptance
check use the exact norm.

The non-branching equality is important: it stays valid in charging and
discharging without binary direction variables or sign-dependent efficiency
branches.

## 3. Symmetrical components and physical channels

With ``\alpha=e^{j2\pi/3}``, Fortescue components are

```math
\begin{bmatrix}I_0\\I_1\\I_2\end{bmatrix}
=\frac13
\begin{bmatrix}
1&1&1\\1&\alpha&\alpha^2\\1&\alpha^2&\alpha
\end{bmatrix}
\begin{bmatrix}I_a\\I_b\\I_c\end{bmatrix}.
```

The implementation can constrain each RMS magnitude independently with
`i_zero_max`, `i_positive_max`, and `i_negative_max`, and reports all three.
For a physical neutral,

```math
I_n=-(I_a+I_b+I_c)=-3I_0,\qquad |I_n|=3|I_0|.
```

This separates two effects that are often incorrectly combined into a single
“unbalance” number. Zero sequence purchases a neutral-current path. Negative
sequence can have ``I_n=0`` but, when it interacts with positive-sequence
voltage, produces double-frequency power. Voltage unbalance also couples the
channels, so these statements are mechanisms, not a promise that an arbitrary
unbalanced operating point contains only one stress.

![Mapping from sequence currents to converter hardware stresses](../assets/ibr/ripple-pathways.svg)

## 4. Why the unconjugated product produces 2ω power

For RMS phasors ``U`` and ``I``, write instantaneous waveforms as

```math
u(t)=\sqrt2\,\Re\{Ue^{j\omega t}\},\qquad
i(t)=\sqrt2\,\Re\{Ie^{j\omega t}\}.
```

Their product separates into mean and double-frequency terms:

```math
u(t)i(t)=\Re\{UI^*\}+\Re\{UIe^{j2\omega t}\}.
```

Summing phases therefore gives ordinary complex power from the conjugated
sum and oscillating-power amplitude from the unconjugated sum:

```math
S=\sum_x U_xI_x^*,\qquad
\boxed{\widetilde S=\sum_x U_xI_x}.
```

In rectangular coordinates,

```math
\widetilde S_{re}=\sum_x(U_x^{re}I_x^{re}-U_x^{im}I_x^{im}),\quad
\widetilde S_{im}=\sum_x(U_x^{re}I_x^{im}+U_x^{im}I_x^{re}).
```

``|\widetilde S|`` is a sinusoidal amplitude, not RMS. This convention is
validated against the six prescribed current patterns in Deakin, Heidari, and
Deng's Table V and their PLECS results.

![Equation-generated 2ω power and DC-link ripple for the published negative-sequence case](../assets/ibr/generated-ripple-waveforms.svg)

The figure is regenerated by `docs/scripts/generate_ibr_figures.jl` from the
Table V phasors and the equations below. It deliberately labels peak and RMS
conventions rather than relying on an ambiguous “ripple magnitude.”

## 5. DC-bus energy balance and 2ω voltage ripple

Let the mean DC voltage be ``V_{dc}``, the small ripple be ``d(t)``, and the
equivalent bus capacitance be ``C_{eq}``. Linearizing the capacitor power around
``V_{dc}`` gives

```math
p_C(t)=C_{eq}v_{dc}\frac{dv_{dc}}{dt}
\approx C_{eq}V_{dc}\frac{dd}{dt}.
```

Assuming the DC source contributes negligibly at ``2\omega`` and integrating the
oscillating AC power yields the bus-ripple phasor

```math
\boxed{D=\frac{j\widetilde S}{2\omega C_{eq}V_{dc}}},\qquad
d(t)=\Re\{De^{j2\omega t}\}.
```

Thus ``D_{re}=-\widetilde S_{im}/(2\omega C_{eq}V_{dc})`` and
``D_{im}=\widetilde S_{re}/(2\omega C_{eq}V_{dc})``. A monolithic link uses
``C_{eq}=C_{dc}``. For split-link half-banks ``C_u`` and ``C_l`` in series,

```math
\boxed{C_{eq}=\frac{C_uC_l}{C_u+C_l}}.
```

The symmetric case ``C_u=C_l=C_{dc}`` recovers ``C_{eq}=C_{dc}/2``. A split
link also adds a midpoint term to ``\widetilde S`` in the bus excitation
(Section 6). `result.dv2` is ``|D|``, a peak sinusoidal voltage amplitude, and `dv2_max`
bounds it.

When the DC source is not open at line frequencies, `dc_source_r` and
`dc_source_l` declare a series branch ``Z_s(\Omega)=R_s+j\Omega L_s``. The
bridge's 2ω current ``\widetilde S/V_{dc}`` then divides between that branch and
the link:

```math
D=-\frac{\widetilde S}{V_{dc}}\,
\frac{Z_s(2\omega)}{1+j2\omega C_{eq}Z_s(2\omega)},
```

which reduces to the boxed open-source result as ``Z_s\to\infty`` and to
``D=0`` for an ideal stiff source. The capacitor's 2ω current is
``|j2\omega C_{eq}D|``. The same branch is used at the fundamental (Section 6),
so one physical source model governs every line-frequency quantity. Carrier
frequencies use the separate `pwm_dc_source_*` branch (Section 9.3).

The mean power boundary is separate from this small-signal impedance model.
`p_dc`, request availability and `DCSourceBounds` apply at the regulated DC-link
input, including converter and modeled capacitor ESR loss. They do not include
upstream source/DC–DC or mean-current-path dissipation. The line-frequency source
resistor additionally dissipates
``R_s(|I_{s,\omega}|^2+|\widehat I_{s,2\omega}|^2/2)``: the fundamental phasor is
RMS, while the second-harmonic phasor is peak. The public
`dc_source_line_frequency_diagnostics` reconstructs these currents and their
dissipation from terminal phasors. It reports a normalized cancellation screen
for singular/ill-conditioned sharing, not a stability or source thermal rating.
An upstream availability bound requires an explicit additional source-path
model; setting an impedance here does not add that capability.

This derivation is first order. It neglects products of ripple quantities,
higher harmonics, ESR/ESL, and controller response. A practical small-ripple
audit should report ``|D|/V_{dc}``.

### Nonlinear energy option

The optional `dc_energy_model=:nonlinear` applies to monolithic THREE_LEG and
FOUR_LEG links with constant input power and fixed mean converter loss. It
integrates capacitor energy for the fundamental AC power waveform:

```math
v_{dc}^2(t)=A+2V_{dc}\Re\{D_Ee^{j2\omega t}\},\qquad
D_E=\frac{j\widetilde S}{2\omega CV_{dc}}.
```

The offset `A` is selected from `mean(vdc)=Vdc`; it is not set to `Vdc²`.
Voltage has higher even harmonics. The actual Fourier 2ω coefficient retains
the meaning of `dv2_max`, while optional `v_dc_min` / `v_dc_max` bound the
complete low-frequency waveform. Total low-frequency capacitor RMS is

```math
I_{C,LF}^2=\frac{|\widetilde S|^2}{A+\sqrt{A^2-(2V_{dc}|D_E|)^2}}.
```

The solver uses positive voltage lifts at 64 angles, and independently
reconstructed energy/Fourier integrals gate publication. The numerical domain
excludes vanishing DC voltage; this is not a DC-collapse or protection model.
Squaring each modulation inequality gives a degree-two trigonometric polynomial
in energy coordinates, so its full-cycle minimum is checked without assuming a
sinusoidal bus voltage. Nonlinear extrema also bound the denominators in
embedded PWM thermal allocation.

`dc_link_energy_diagnostics` exposes the energy offset, actual voltage extrema,
2ω coefficient and total low-frequency RMS. Finite small-signal DC source
branches and split banks are explicitly outside this nonlinear option; they
need their separate energy/source dynamics.

## 6. Split-link midpoint motion

In `:SPLIT_DC`, neutral current moves the capacitor midpoint. Let
``C_\Sigma=C_u+C_l`` and ``J=\sum_xI_x=-I_n`` be the bridge current returning
into the midpoint. Each half-bridge places its pole at the phase voltage
measured from the moving midpoint, whose displacement from the center of the
bus is ``n(t)``. Its duty ratio is therefore
``d_x=\tfrac12+(u_x+n)/v_{dc}``, and the averaged rail currents are
``i_P=\tfrac12J+p_n/v_{dc}`` and ``i_N=\tfrac12J-p_n/v_{dc}`` with
``p_n=\sum_x(u_x+n)i_x``. Each rail supplies half of ``J`` at the fundamental. Nodal analysis of the
three DC nodes with the source branch ``Z_s(\omega)`` between the rails gives
the source current ``\tfrac12\rho J`` and the half-bank currents

```math
\rho=\frac{C_l-C_u}{C_\Sigma+j\omega C_uC_lZ_s(\omega)},\qquad
I_{C,u}=\frac{\rho-1}{2}J,\qquad I_{C,l}=\frac{\rho+1}{2}J.
```

The midpoint displacement from the center of the bus and the total-bus
fundamental ripple are then

```math
N=\tfrac12\Bigl(\frac{I_{C,l}}{j\omega C_l}-\frac{I_{C,u}}{j\omega C_u}\Bigr),
\qquad
B=\frac{I_{C,u}}{j\omega C_u}+\frac{I_{C,l}}{j\omega C_l}.
```

Equal banks give ``\rho=0``, ``|N|=|I_n|/(\omega C_\Sigma)`` and ``B=0`` for every
source impedance. Unequal banks depend on the source:

| line-frequency source | neutral-current shares | ``\lvert N\rvert`` | total-bus ripple ``\lvert B\rvert`` |
| --- | --- | --- | --- |
| open (default, `dc_source_r=nothing`) | ``\tfrac12,\ \tfrac12`` | ``\lvert I_n\rvert(1/C_u+1/C_l)/(4\omega)`` | ``\lvert I_n\rvert\,\lvert1/C_l-1/C_u\rvert/(2\omega)`` |
| ideal stiff (`dc_source_r=0`) | ``C_u/C_\Sigma,\ C_l/C_\Sigma`` | ``\lvert I_n\rvert/(\omega C_\Sigma)`` | 0 |

The same source model applies at ω and 2ω: pairing a stiff source at the
fundamental with an open source at 2ω would be inconsistent for unequal banks.
The default open source matches a PV or battery interface whose DC/DC
regulation bandwidth lies below 100 Hz. `result.dv_bus_fundamental` reports
``|B|``. The 2ω bus ripple likewise divides between unequal banks as
``C_{eq}/C_u`` and ``C_{eq}/C_l``, which moves the midpoint by
``N_2=D(C_u-C_l)/(2C_\Sigma)`` at 2ω.

The midpoint also changes the 2ω excitation of the bus. The product ``n\,j``
in ``p_n`` has a 2ω part, so a split link drives Section 5 with

```math
\boxed{\widetilde S_{dc}=\sum_xU_xI_x+NJ},
```

in place of ``\widetilde S``. Equivalently, the midpoint capacitors store
energy in proportion to ``n^2``, and the bus supplies its 2ω part. The extra
term matters most for zero-sequence current. Under balanced voltage with
``I_a=I_b=I_c``, ``\sum_xU_xI_x=0`` and a monolithic link would show no 2ω
ripple, yet the midpoint oscillates and the bus ripples by
``|NJ|/(2\omega C_{eq}V_{dc})``. `result.ripple` remains the AC-side
``\widetilde S``; `dv2`, the 2ω capacitor current and the rail samples use
``\widetilde S_{dc}``. An averaged time-domain model of the split link checks
this within 2 % for single-phase, zero-sequence and unequal-bank cases
(`test/inverter_split_dc_ripple_tests.jl`).

The mean midpoint voltage is not determined by the fundamental-frequency
circuit. `midpoint_mean_model` declares it. The default `:balanced` sets
``\bar N_{nat}=0``: bleeder resistors or a balancing loop hold the mean midpoint
at half the bus, whatever the capacitance mismatch. `:equal_charge` describes
two series banks with no balancing path that have only ever carried the same
charge, which shifts the mean midpoint away from half the bus:

```math
\boxed{\bar N_{nat}=\frac{V_{dc}(C_u-C_l)}{2C_\Sigma}}.
```

This offset is large for ordinary tolerances (40 V on an 800 V link for a
±10 % mismatch) and subtracts directly from the half-rail headroom.

The optional quasi-static balancing actuator transfers a bounded differential
charge ``q_b``:

```math
\bar N=\bar N_{nat}+\frac{2q_b}{C_\Sigma},\qquad
|q_b|\le q_{b,max},\qquad |\bar N|\le \bar N_{max}.
```

`result.dv_mid` reports ``|N|``; `result.v_mid_mean` and
`result.q_mid_balance` report the signed mean shift and balancing action.
`dv_mid_max` and `v_mid_mean_max` can bound the two distinct quantities. The
instantaneous phase reference seen by each half-bridge is formed from
``U_x+N+N_2+\bar N``, and the half rail includes ``B``. Fundamental ripple and mean mismatch therefore affect voltage
feasibility as well as capacitor stress; neither is merely a reporting variable.

The balancing variable is a steady-state charge-authority abstraction, not a
controller state. The model does not represent leakage, ESR-induced mean drift,
balancer loss or bandwidth, saturation trajectories, capacitor voltage-dependent
capacitance, tolerance distributions, or aging. Setting ``C_u=C_l`` and omitting
the actuator reproduces the original stiff symmetric split exactly.

## 7. Ideal switching hull and sampled enforcement

Let ``\theta_k=2\pi(k-1)/N_s`` with ``N_s`` = `n_samples`, and

```math
v_{dc}(\theta)=V_{dc}+D_{re}\cos2\theta-D_{im}\sin2\theta.
```

At each sample, both polarities of the relevant instantaneous converter voltage
must fit inside a fraction ``m=m_{max}`` of the ideal two-level rail:

- `:THREE_LEG`: every line-to-line pair ``u_x-u_y`` fits the full rail and
  ``\sum I_x=0``;
- `:FOUR_LEG`: those pairwise inequalities plus every phase-to-neutral voltage
  fit the full rail, while ``|I_n|\le I_{n,max}``;
- `:SPLIT_DC`: every ``u_x+n+n_2+\bar n`` fits half the rail, and for unequal
  half-banks the rail includes the fundamental bus ripple ``B`` (Section 6).

For a balanced sinusoid with no ripple, these recover the familiar RMS limits

```math
|U|\le \frac{mV_{dc}}{\sqrt6}\quad\text{(3-leg / 4-leg pairwise hull)},
\qquad
|U|\le \frac{mV_{dc}}{2\sqrt2}\quad\text{(split link)}.
```

The split link therefore requires ``2/\sqrt3\approx1.155`` times the total DC
voltage for the same balanced phase RMS voltage.

The three- and four-leg rows are the ideal two-level hull, which centered PWM
reaches by injecting common-mode voltage. Sinusoidal PWM injects none, so every
phase pole, and a four-leg neutral pole held at mid-rail, must stay within half
the rail. `modulation=:sinusoidal`, the default, adds these
per-phase half-rail rows to the sampled hull, the separating cuts and the
continuous enclosure; `modulation=:svm` omits them. A three-wire bridge with
dq-only control cannot synthesize the network's zero sequence, so its pole
reference is the phase voltage minus its zero-sequence component. A balanced
three-leg bridge is then limited to ``|U|\le mV_{dc}/(2\sqrt2)``, the same as
the split link. Without these rows, an SPWM plant would be optimized on a hull
its own carrier audit rejects.

![Equation-generated comparison of balanced DC-voltage utilization](../assets/ibr/generated-topology-utilisation.svg)

Sampling is an outer approximation: a peak between samples can be missed,
and no uniform a priori error bound is claimed once endogenous DC ripple is
included. Two post-solve checks therefore close the gap.

1. `physical_feasibility(result).rail` encloses the minimum headroom over the
   whole electrical cycle. Each signed rail inequality is a degree-two
   trigonometric polynomial in ``\theta``; a Taylor bound with adaptive
   subdivision brackets its minimum to 1 µV by default. The standalone solvers
   add the worst violating angle as a new constraint and re-solve, at most 12
   times (`rail_refinement=false` disables this). A point whose enclosed
   headroom is negative is never publishable.
2. `result.switching_margin` evaluates the same inequalities on a separate
   grid of at least 3600 angles. It is a convenient scalar diagnostic in volts,
   but it is a dense sample and not an enclosure.

Use `solve_status(result).publishable` to accept a point. Both checks cover
the declared averaged fundamental-plus-2ω waveform, not switching transients
or unmodeled harmonics; see [verification](@ref ibr-verification).

## 8. Capacitor RMS thermal allocation

For an open line-frequency source the 2ω capacitor-current amplitude is
``|\widetilde S|/V_{dc}``; its RMS value is

```math
I_{2\omega,rms}=\frac{|\widetilde S|}{\sqrt2V_{dc}}
\quad\text{(open source; in general } |2\omega C_{eq}D|/\sqrt2\text{)}.
```

For a split link, both half-banks carry the common 2ω bus current and reserved
switching component, while the fundamental neutral current divides with
``\alpha_u=|\rho-1|/2`` and ``\alpha_l=|\rho+1|/2`` from Section 6. These are
one half each for an open source and ``C_u/C_\Sigma``, ``C_l/C_\Sigma`` for an
ideal stiff source. The *physical* RMS currents are therefore

```math
I_{u,rms}^2=\alpha_u^2|I_n|^2+I_{2\omega,rms}^2+i_{sw}^2,
\qquad
I_{l,rms}^2=\alpha_l^2|I_n|^2+I_{2\omega,rms}^2+i_{sw}^2.
```

`i_sw` is a fixed reservation for unmodeled switching-frequency current. To
separate measurement from heating, the model applies user-supplied squared-
current weights ``(w_n,w_{2\omega},w_{sw})``:

```math
I_{u,th}^2=w_n\alpha_u^2|I_n|^2+w_{2\omega}I_{2\omega,rms}^2
            +w_{sw}i_{sw}^2,
```

with an analogous lower-bank equation. Set each weight to the relevant ESR
ratio relative to the rating/reference frequency; ``(1,1,1)`` recovers the
unweighted RMS allocation. Common `i_cap_max` constrains both half-banks, while
`i_cap_upper_max` and `i_cap_lower_max` allow different bank ratings.

`result.i_cap` is the larger *physical* half-bank RMS current;
`result.i_cap_thermal` is the larger thermally equivalent current used by the
ratings. The corresponding upper/lower values are also reported separately.
For reference ESR values ``R_{ESR,u}`` and ``R_{ESR,l}``, the modeled dissipation
is

```math
P_{cap}=R_{ESR,u}I_{u,th}^2+R_{ESR,l}I_{l,th}^2,
```

and is included in ``P_{dc}=P_{conv}+P_{semi}+P_{cap}``. A monolithic link uses
the same construction without the neutral term. These weights approximate the
more general ``\sum_h ESR(f_h,T)|I_h|^2`` relation; they do not model ESR/ESL as
electrical impedances or solve the capacitor temperature.

## 9. Carrier-level PWM ripple and sequential closure

The low-frequency model above cannot infer switching stress from line-frequency
RMS current alone: the DC-link current depends on correlated switch states. For
an ideal two-level leg ``\ell`` with top-switch function
``s_\ell(\theta,\tau)\in\{0,1\}``, frozen fundamental current
``i_\ell(\theta)``, and duty ratio ``d_\ell(\theta)``, the instantaneous and
switching-period-averaged converter input currents are

```math
i_{dc}(\theta,\tau)=\sum_{\ell\in\mathcal L}s_\ell i_\ell,
\qquad
\bar i_{dc}(\theta)=\sum_{\ell\in\mathcal L}d_\ell i_\ell,
\qquad
\hat i=i_{dc}-\bar i_{dc}.
```

Here ``\tau`` is position within a switching period. `:THREE_LEG` and
`:SPLIT_DC` use the three phase legs; `:FOUR_LEG` additionally includes the
neutral leg with ``i_n=-\sum_x i_x``. A shared triangular carrier preserves the
cross-correlation among leg switching functions. PowerOptLab samples that
carrier directly rather than adding independent per-leg ripple RMS values.

![Carrier-level PWM audit and conservative reserve closure](../assets/ibr/generated-pwm-ripple-closure.svg)

For pole command ``u_\ell^*`` and local rail voltage ``v_{dc}(\theta)``,

```math
d_\ell=\frac12+\frac{u_\ell^*}{v_{dc}(\theta)}.
```

SPWM uses zero common-mode command. Centered PWM applies
``\gamma=-[\max_\ell u_\ell+\min_\ell u_\ell]/2`` before forming the duties;
for a four-leg bridge the neutral reference is included in this centering. A
split link has a fixed physical midpoint and therefore supports SPWM only in
this audit. The predicted switching-current RMS is

```math
\boxed{I_{sw,pred}^2=\frac{1}{2\pi}\int_0^{2\pi}
       \mathbb E_\tau\{\hat i(\theta,\tau)^2\}\,d\theta}.
```

The default high-impedance-source case closes the switching current through the
DC-link capacitance:

```math
\frac{d\hat v}{dt}=-\frac{\hat i}{C_{eq}}.
```

The carrier integration therefore also reports total-bus switching-voltage RMS
and the maximum local peak-to-peak excursion. These quantities scale as
``1/(C_{eq}f_{sw})`` under the frozen-current assumption, while
``I_{sw,pred}`` itself is independent of ``C_{eq}`` and ``f_{sw}``.

Putting every carrier state inside the OPF would require a much larger
mixed-integer switching model. The convenience solver instead uses a sequential
majorant. At outer iteration ``r`` the smooth NLP includes

```math
I_{sw,alloc}^{(r)}=\kappa^{(r)}
\sqrt{\sum_{\ell\in\mathcal L}|I_\ell|^2}
```

in each physical and thermal capacitor budget. A carrier audit of the solved
point updates ``\kappa`` until ``I_{sw,alloc}\ge I_{sw,pred}`` within tolerance.
`result.pwm_reserve_margin` reports this inequality and
`result.pwm_modulation_margin` independently checks that all carrier references
remain inside ``[-1/2,1/2]``. The manual `i_sw` parameter is retained as a
quadrature residual for dead time, device commutation, unresolved output-current
ripple, or spectral content outside the enabled ideal carrier calculations.

This procedure is locally self-consistent and conservative at the returned
operating point, but it is not a proof of the globally optimal switched system.
It assumes ideal complementary switches, no dead time, sinusoidal current frozen
within each switching period, and a shared triangular carrier. The optional
finite source branch of Section 9.3 relaxes the final open-source assumption.

### 9.1 Embedded thermal allocation

`ConstrainedInverter`, three-leg service allocation and four-leg phase-service
allocation embed a dispatch-dependent switching-current bound when
`pwm_strategy=:CENTERED`. This avoids fitting a reserve to one prior dispatch.
For shared-carrier duties, the instantaneous second moment uses
`min(dj, dk)` cross terms. Their line-cycle integrals have analytic expressions
in the voltage and current phasors; a norm-smoothing error enclosure and complete
low-frequency DC-voltage extrema bound the resulting variance. Independent
carrier/event quadrature checks frozen-current RMS, the lossless AC-induced
contribution, the damping reserve and modulation. The allocator additionally
includes the all-duty coupled thermal term derived in Section 9.2.

`pwm_thermal_headroom` defaults to 0.10 in the constrained allocator. The
service allocators use the same default. It applies to the frozen-current
component and does not enlarge the capacitor rating. The historical Australian
campaign retains three failed points from the initial 5% allowance and tests
the later 10% commands in switched circuits. Manual `i_sw` remains an additional
quadrature reserve.

The former frozen-current-only model omitted capacitor current generated by
AC carrier ripple. Its night predictions near 0.012 A versus 0.276–0.316 A
measured are kept in `studies/australian_pv/results/historical_night_thermal_misses.csv`
(full records under the Git tag `evidence/historical-d2c9a97`). The
current model corrects that omission with the all-duty term and passive-damping
residual. The current matched PF/OPF campaign checks thermal prediction
enclosures separately from fixed-hardware acceptance; the 10% allowance is not
the source of the new analytical bound.

This embedded formulation currently requires a monolithic three/four-leg link,
centered PWM, an L filter with proportional passive R/L and an open
carrier-frequency source. LCL dynamics, finite source sharing, SPWM,
split banks and automatic output-current ripple closure are rejected here.
The standalone sequential solver above supports a different scope; nonlinear
DC energy combined with PWM requires the constrained or service allocator.
PWM/nonlinear service stages preserve preceding services within an explicit
100 µvar or 100 µW numerical budget, independently of the hardware acceptance limits.

### 9.2 Coupled thermal allocation in constrained dispatch

Embedded centered-PWM allocation additionally includes DC current caused by
AC switching ripple. This term remains present when fundamental current is
zero. The following bound applies to a monolithic three/four-leg L filter with
proportional passive R/L and an open carrier-frequency DC source.

Let ``t`` be normalized carrier time, ``d_j`` the duty of leg ``j``, ``g_j(t)\in\{0,1\}`` its
centered gate signal, ``a_j=(1-d_j)/2`` and
``h_j(t)=-d_jt+(t-a_j)_+`` on ``0\le t\le1/2``. The lossless periodic leg
ripple is ``i_L=V_{dc}T_{sw}Kh``, where ``K`` maps physical leg voltages to
current derivatives and includes the fourth neutral leg. Thus

```math
\beta(d,K)=2\int_0^{1/2}(g(t)^TKh(t))^2\,dt,\qquad
I_{dc,AC,L}^2=(V_{dc}T_{sw})^2 \beta(d,K).
```

On each gate interval, the bridge current is affine and its square integrates
exactly. Centered gates are even about mid-carrier and the lossless ripple is
odd. This contribution therefore has zero carrier mean and is orthogonal to
the even frozen-fundamental carrier current. Their variances add.

For each duty ordering, write the extreme duties as ``(1\pm r)/2``, with
``0\le r\le m_{max}``. The middle duties use one unit-box coordinate for
three legs and two ordered unit-box coordinates for four legs. The event
integral is polynomial of degree at most five in each coordinate. Exact
rational interpolation and a tensor Bernstein basis give an upper bound on
the entire box. Subdivision rounds coefficients upward; stopping early only
makes the bound more conservative. All duty permutations are covered. The
result is cached per geometry and enters the NLP as a constant times the
upper bus-voltage bound squared, without event sorting inside the NLP.

For damping rate ``\alpha``, the periodic passive response differs from its
lossless primitive by at most ``\alpha/\omega_{sw}`` times the primitive RMS.
Because leg currents sum to zero, ``g^T\delta i=(g-1/2)^T\delta i``. A
separate residual ``\Delta_\alpha\le\alpha\sum_j I_{L,j,bound}/(2\omega_{sw})`` bounds
the mean-subtracted damped bridge current. Young's inequality gives

```math
I_{sw}^2\le(1+\eta)(F+V_{upper}^2T_{sw}^2\beta_{upper})
 +(1+1/\eta)\Delta_\alpha^2,\qquad \eta=\alpha/\omega_{sw},
```

where ``F`` is the frozen-current variance enclosure including the declared
10% validation allowance. At zero damping the residual vanishes and the
lossless sum is used directly. No thermal rating is enlarged. An all-duty
bound can exhaust a rating even if a particular waveform would fit; rejection
by this sufficient bound does not prove physical infeasibility.

This remains a periodic carrier model with frozen slow quantities. The slow
energy balance retains the declared fitted mean converter-loss model; it does
not infer extra filter/semiconductor heating from an ideal switched orbit.
Carrier-scale bus variation, low-frequency dynamics of switching losses,
dead time, semiconductor drops and transients require separate validation.
The independent switched EMT comparison must therefore remain a separate gate.

### 9.3 DC-source current sharing and split-bank voltage

Hammami et al. and Vujacic et al. explicitly place a source R–L impedance in
parallel with the link capacitor at switching frequencies. At retained carrier
harmonic ``\Omega_h=2\pi h f_{sw}``, PowerOptLab uses

```math
Y_{C,h}=j\Omega_h C_{eq},\qquad
Z_{s,h}=R_s+j\Omega_h L_s,\qquad Y_{s,h}=Z_{s,h}^{-1},
```

and solves the DC-node KCL

```math
\boxed{\hat V_h=-\frac{\hat I_{bridge,h}}{Y_{C,h}+Y_{s,h}}},\qquad
\hat I_{C,h}=Y_{C,h}\hat V_h,\qquad
\hat I_{s,h}=Y_{s,h}\hat V_h,
```

so that ``\hat I_{bridge,h}+\hat I_{C,h}+\hat I_{s,h}=0`` for every retained
harmonic. Omitting `pwm_dc_source_r` and leaving `pwm_dc_source_l=0` recovers
the open-source limit exactly. `pwm_dc_harmonics` controls the finite-network
bandwidth; any unretained bridge-current energy is assigned conservatively to
the capacitor for thermal reserve closure, while voltage and source-current
diagnostics contain the retained series only.

For a split link, ``C_{eq}=C_uC_l/(C_u+C_l)`` and the same series charge crosses
both half-banks. The rail-resolved ripple therefore obeys

```math
\hat V_{u,h}=\frac{C_{eq}}{C_u}\hat V_h,\qquad
\hat V_{l,h}=\frac{C_{eq}}{C_l}\hat V_h,\qquad
\hat V_{u,h}+\hat V_{l,h}=\hat V_h.
```

This exposes unequal rail stress without inventing an independent switching
charge in each capacitor. Source-resistor dissipation is reported as
``P_{s,sw}=R_s I_{s,sw,rms}^2`` and is not included in converter-side `p_dc`.

![DC-source and capacitor current sharing at carrier harmonics](../assets/ibr/generated-dc-source-sharing.svg)

A lossless source inductance can form a parallel antiresonance with the link
capacitance. The audit reports

```math
\rho_{dc}=\min_h\frac{|Y_{C,h}+Y_{s,h}|}{|Y_{C,h}|+|Y_{s,h}|}.
```

`pwm_dc_network_margin` near zero means a retained carrier harmonic lies close
to that undamped singularity and the result should not be published. This is a
screening metric, not a stability margin: real batteries, DC/DC stages, cables,
busbars, capacitors, and control loops have frequency-dependent impedance,
ESR/ESL, and additional resonances not represented by one constant series R–L
branch.

### 9.4 AC-side carrier harmonics through the conductor network

When `pwm_ac_ripple=true`, the same switch states also define pole-voltage error

```math
\hat e_\ell(\theta,\tau)=V_{dc}(\theta)
\left[s_\ell(\theta,\tau)-d_\ell(\theta)\right].
```

For a four-leg bridge, the phase-to-neutral excitation is
``\hat e_x-\hat e_n``; a split-link phase is measured from its physical DC
midpoint. A 3-leg bridge is projected onto the two-dimensional sum-zero current
subspace, so common-mode pole voltage cannot create a fictitious fourth-wire
current.

Let ``\mathbf B=[\mathbf I_3;-\mathbf 1^T]`` map three phase currents to the
four physical conductor currents. At carrier harmonic ``\Omega_h=2\pi h f_{sw}``,
each four-wire primitive becomes

```math
\mathbf Z_{c,h}=\mathbf B^T
\left(\mathbf R_c+j\Omega_h\mathbf L_c\right)\mathbf B,
\qquad
\mathbf L_c=\frac{\mathbf X_c(\omega)}{\omega},
```

with the analogous grid-side matrix ``\mathbf Z_{g,h}``. This retains unequal
phase and neutral inductors and all supplied mutual terms. The 3-wire version
replaces ``\mathbf B`` with an orthonormal basis ``\mathbf Q`` satisfying
``\mathbf 1^T\mathbf Q=0``.

For the explicit LCL circuit, define the damped midpoint-branch admittance

```math
Y_{d,h}=\left(R_d+\frac{1}{j\Omega_h C_f}\right)^{-1}.
```

The exact linear harmonic circuit used by the audit is then

```math
\boxed{\mathbf I_{g,h}=
\left[\mathbf Z_{c,h}(\mathbf I+Y_{d,h}\mathbf Z_{g,h})
      +\mathbf Z_{g,h}\right]^{-1}\mathbf E_h},
```

```math
\mathbf V_{m,h}=\mathbf Z_{g,h}\mathbf I_{g,h},\qquad
\mathbf I_{sh,h}=Y_{d,h}\mathbf V_{m,h},\qquad
\mathbf I_{c,h}=\mathbf I_{g,h}+\mathbf I_{sh,h}.
```

With no explicit LCL section this reduces to
``\mathbf I_{c,h}=\mathbf Z_{c,h}^{-1}\mathbf E_h``. The carrier waveform is
integrated as a zero-order-held Fourier series. For any conductor quantity,

```math
I_{sw,rms}^2(\theta)=2\sum_{h=1}^{H}|I_h(\theta)|^2,
\qquad
I_{sw,rms}^2=\frac{1}{2\pi}\int_0^{2\pi}
I_{sw,rms}^2(\theta)\,d\theta.
```

This construction reproduces the published split-capacitor phase and neutral
RMS formulas and the four-leg neutral-inductor trends, while also covering the
implemented mutually coupled LCL circuit. The sequential solver reserves these
orthogonal RMS currents inside `i_max`, `i_grid_max`, and `In_max`; the reported
`i_ac_total_rms`, `i_grid_total_rms`, and `i_neutral_total_rms` combine the
fundamental and carrier contributions.

![AC carrier harmonics through the reduced-L and LCL networks](../assets/ibr/generated-ac-ripple-network.svg)

This remains a local harmonic audit, not broadband EMT. It freezes the
fundamental state within each carrier period, truncates the carrier Fourier
series at `pwm_ac_harmonics`, treats the POC as stiff at switching frequencies,
and reuses frequency-independent R/L/C values. PWM sidebands are represented by
averaging frozen-duty carrier spectra rather than one long asynchronous record.
Dead time, device capacitance, magnetic saturation/core loss, skin/proximity
effects, common-mode paths to earth, grid impedance at carrier harmonics, and
frequency-dependent damping remain outside the model.

## 10. Steady-state grid-forming constraint

`grid_forming=true` constrains the internal voltages to a balanced
positive-sequence set with a common magnitude decision variable:

```math
U_b=\alpha^2U_a,\qquad U_c=\alpha U_a,
\qquad V_{min}\le |U_a|\le V_{max}.
```

For `:THREE_LEG` the bridge has no zero-sequence path (``I_0=0``). For a
sequence-decoupled series filter, zero-sequence KVL gives ``U_0=V_{p,0}``: the converter cannot
set its own zero-sequence EMF. The constraint is then ``U_2=0`` with
``V_{min}\le|U_1|\le V_{max}``, and ``U_0`` follows the network. (Imposing the
ground-referred balanced set above on a three-leg bridge would also force the
POC zero-sequence voltage to zero, which is infeasible on any network with
zero-sequence unbalance.)

For a sequence-decoupled series filter, zero internal negative-sequence EMF
fixes the grid-forming plant's negative-sequence current as

```math
I_2=-\frac{V_{p,2}}{Z_{f,2}},
```

which is a passive negative-sequence admittance at angle ``\arg Z_{f,2}``. The
same law is available to the local controllers as
[`negative_sequence_virtual_impedance`](@ref), for a virtual impedance that
need not equal the physical filter. With realistic filters ``|Z_f|`` is small,
so this current can exceed the converter rating even at modest unbalance; real
grid-forming controls must limit it.

Asymmetric conductor primitives and an LCL shunt require the full coupled
circuit. Their converter- and grid-current sequence admittances need not equal
the scalar series-filter expression above. Derive the appropriate terminal
admittance before treating a virtual-impedance comparator as an equivalent.

This is the steady-state voltage-source property used in algebraic power flow.
It has no PLL, droop state, virtual impedance dynamics, current-priority state
machine, or reference-frame transient. The network still needs an angle/voltage
reference.

## 11. Mathematical character

The model is a smooth nonlinear program. Fundamental power and
``\widetilde S`` contain bilinear voltage-current products; lower voltage bounds
and exact current-linear losses can add nonconvex equalities; the sampled rail
inequalities themselves are affine once the ripple auxiliaries are introduced.
Ipopt returns a local solution, not a global certificate. Critical capability
claims should use multiple initializations, residual checks, sampling refinement,
and a time-domain oracle as described in [Verification and benchmark cases](@ref
ibr-verification).
