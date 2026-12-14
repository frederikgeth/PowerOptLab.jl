# Observability and under-observed estimates

This page is for anyone who has a state estimate and needs to know which parts
of it the readings support. An estimator returns a state even when the
readings do not determine it. Observability analysis tells you which
directions of the state the readings determine, how precisely, and what to
report about the rest. The notation follows
[the estimation problem](formulation.md).

Every number on this page is computed on small feeders defined in
`test/state_estimation_documentation_tests.jl`, which asserts each value at
the precision printed here.

## Local numerical observability

Both estimators report local numerical observability: a rank test of the
whitened measurement Jacobian at the returned point. The test is on the
feasible tangent space. With ``C`` the Jacobian of the exact equations and
``Z`` an orthonormal basis of its null space,

```math
\text{locally observable} \iff \operatorname{rank}(HZ) = \dim Z .
```

The relevant matrix is ``HZ``, not ``H``: exact equations fix some directions,
and the readings need to determine only the rest.

![Exact equations fix the directions normal to their surface; measurements must determine the rest. Observability is the rank of H restricted to the tangent space.](../assets/estimation/tangent-space.svg)

The test has three properties to keep in mind.

- **It is local.** It describes one point, from a linearization there. It is
  not a global uniqueness certificate, and no local test can be one.
- **It is numerical.** It asks whether a matrix has full rank in floating
  point, not whether the network graph admits a spanning structure (see
  [numerical and topological observability](#Numerical-and-topological-observability)).
- **Its useful output is a number.** Rank is a yes or no, but the smallest
  singular value of ``HZ`` varies continuously and predicts the precision of
  the estimate.

## Reading the diagnostic

```julia
d = observability_diagnostics(structure, parameters, x)
```

| Field | Meaning |
|:--|:--|
| `constraint_rank` | independent exact equations at this point |
| `tangent_dimension` | free directions left by the exact equations, ``\dim Z`` |
| `observable_dimension` | ``\operatorname{rank}(HZ)``, directions the readings determine |
| `unobservable_dimension` | the difference; zero means locally identified |
| `min_singular` | ``\sigma_{\min}(HZ)``, the inverse of the largest local standard deviation |
| `condition_number` | ``\sigma_{\max}/\sigma_{\min}`` of ``HZ`` |

The diagnostic includes prior rows by default; pass `include_prior=false` for
the readings alone. The legacy estimator's `result.observability` reports
`(observable, n_states, rank, redundancy, nuisance_dimension, min_singular,
cond, tangent_dimension)`. There, `rank` is the rank of the exact equations
plus that of ``HZ``, and `redundancy` counts reading rows beyond the
directions they determine, less any fitted customer power allocations.

Exact equations and readings are ranked separately, each in its own scale.
Exact rank does not change with row scaling, but numerical rank compares
singular values with a tolerance, and KCL rows in amperes stacked with
whitened readings would let the arbitrary relative scale decide it.

## Redundancy and observability

More readings than states does not mean the state is determined; placement
decides. On a two-section radial feeder with buses `b` and `c` (four states:
real and imaginary voltage at each bus), with ``\sigma = 0.1`` V:

| Reading set | Rows | Tangent | Observable | Unobservable | ``\sigma_{\min}`` |
|:--|---:|---:|---:|---:|---:|
| three ``\lvert V_b\rvert`` readings | 3 | 4 | 1 | 3 | 0 |
| ``\lvert V_b\rvert``, ``\lvert V_c\rvert`` | 2 | 4 | 2 | 2 | 0 |
| ``V_{re}``, ``V_{im}`` at both buses | 4 | 4 | 4 | 0 | 10.0 |

Repeating one reading adds redundancy against noise but no information about
other directions. The second and third rows show that the count alone does not
decide the outcome.

## Unobservable directions

The rank says how many directions are missing; [`unobservable_directions`](@ref)
says which:

```julia
s = compile_state_estimator(net, [vmag_b, vmag_c])
p = SEParameters(s, [vmag_b, vmag_c])
U = unobservable_directions(s, p, x)     # 4×2, orthonormal columns
```

With the state ordered ``[V_{re,b}, V_{re,c}, V_{im,b}, V_{im,c}]``,
``V_b = 211.58 + j7.79`` V and ``V_c = 204.90 + j10.90`` V:

```
direction 1: -0.0368   0.0000   0.9993   0.0000
direction 2:  0.0000  -0.0531   0.0000   0.9986
```

Each direction touches one bus, and each is

```math
\frac{1}{\lvert V\rvert}\bigl(-\operatorname{Im} V,\; \operatorname{Re} V\bigr),
```

the tangent to the circle of constant ``\lvert V\rvert``: a pure rotation of
that bus's voltage phasor. The diagnostic finds, without being told, that
magnitude-only readings leave phase angles free. ``\lVert HU\rVert`` is below
``10^{-16}``.

A direction is more useful than a count when a result looks wrong. "Rank 6 of
8" does not say what to fix; "the unobservable direction is the neutral common
mode at these three buses" does. No basis is stored on the structure; the
directions are computed when requested.

## Exact constraints and observability

Two readings, four states, and one exact zero injection:

| Set | Rows | Tangent | Observable | Unobservable |
|:--|---:|---:|---:|---:|
| ``V_{re}``, ``V_{im}`` at `b` | 2 | 4 | 2 | 2 |
| the same, with `zero_injection=["c"]` | 2 | 2 | 2 | 0 |

The readings did not change. The constraint removed two directions from the
space the readings had to explain, and the set became sufficient. A test of
``\operatorname{rank}(H)`` alone would call both cases unobservable.

This is why the literature treats zero injections as constraints rather than
as very precise pseudo-measurements. The ``HZ`` test extends the idea: any
exact device law (constant power, constant current, ZIP, a delta connection)
enters ``c(x)=0`` and removes directions in the same way. For a nonlinear law
the removed directions depend on the operating point, so local observability
can change with loading.

## Strength of observability

The rank test reports a yes or no; the smallest singular value says how well.
Take a ``\lvert V_b\rvert`` and a ``\lvert I_\ell\rvert`` reading on a resistive
two-bus feeder, at a constant 40 A, as the current angle relative to the
source falls toward zero. The two rows rotate onto each other
([why](current_magnitude.md#Sensitivity-rows-that-become-parallel)):

| Source-referenced ``\angle I`` (rad) | ``\sigma_{\min}(HZ)`` | ``\operatorname{cond}(HZ)`` | sd of estimated ``\angle V_b`` (rad) |
|---:|---:|---:|---:|
| −0.6 | 5.61e+01 | 3.86 | 7.2e−05 |
| −0.3 | 2.91e+01 | 7.63 | 1.6e−04 |
| −0.1 | 9.78e+00 | 22.8 | 4.8e−04 |
| −0.03 | 2.94e+00 | 76.1 | 1.6e−03 |
| −0.01 | 9.80e−01 | 228 | 4.9e−03 |
| −0.003 | 2.94e−01 | 761 | 1.6e−02 |
| 0 | 0 | ``\infty`` | undefined |

Every row except the last is observable. The rank test passes them all while
the angle uncertainty grows by more than two orders of magnitude.

Under the assumptions of the [formulation](formulation.md#Statistical-meaning)
(independent Gaussian errors, a model linearized at the returned point), the
local covariance on the tangent space is ``(Z^\top H^\top H Z)^{-1}`` in the
coordinates of ``Z``, so ``1/\sigma_{\min}`` is the standard deviation in the
worst-determined direction, in volts. This is the Cramér–Rao bound of the
linearized Gaussian problem, not of the nonlinear one. Report it, with that
qualification, next to the estimate.

## Critical measurements and bad data

A reading is critical when removing it makes the state unobservable. Its
residual is always zero, whatever its value, so an error in it cannot be
detected. In an exactly determined set every reading is critical.

Four rectangular readings for four states, then one of them shifted by 5 V
(50 standard deviations):

| | Status | ``\lVert r\rVert`` | Estimated ``V_b`` |
|:--|:--|---:|:--|
| clean | `:converged_unique` | below 1e−13 | 211.5800 + j7.7900 |
| one reading +50σ | `:converged_unique` | below 1e−13 | 216.5800 + j7.7900 |

The estimate moved by the whole error and the residual did not change.
Nothing in the output distinguishes the two runs. Adding one redundant reading,
``\lvert V_b\rvert``, exposes the same error in the whitened residuals:

```
-24.97   -0.90   0.00   0.00   24.98
```

Global redundancy does not protect a locally critical reading: a feeder with
twice as many readings as states can still have a pocket where one meter is
unchecked.

Bad-data detection needs the covariance of the residuals, not the residuals
alone. For the linearized constrained model with whitened rows, set
``A = HZ``. The whitened residual covariance is ``\Omega = I - AA^{+}``, and
the normalized residual of row ``i`` is ``r_i/\sqrt{\Omega_{ii}}``. A critical
reading has ``\Omega_{ii}=0``. Prior rows and reused temporal information need
a separate derivation. Neither estimator implements a ``\chi^2`` test or
largest-normalized-residual identification; `standardized` in the legacy result
is ``r_i/\sigma_i``, not ``r_i/\sqrt{\Omega_{ii}}``.

## Restoring observability with priors

Distribution practice fills telemetry gaps with pseudo-measurements: load
allocations from billing data, forecasts or typical profiles. Here, uncertain
P/Q forecasts are `Measurement` residuals and beliefs about rectangular
voltages are a [`StatePrior`](@ref). Neither is an exact constraint.

A prior restores rank. The covariance then shows how much of the answer it
supplies. With ``V_{re}`` and ``V_{im}`` readings at bus `b` (``\sigma=0.1`` V)
and a prior on bus `c`:

| Prior σ (V) | Observable | sd of ``V_{re,b}`` (V) | sd of ``V_{re,c}`` (V) |
|---:|---:|---:|---:|
| none | 2 / 4 | 0.1000 | refused |
| 1.0 | 4 / 4 | 0.1000 | 1.0000 |
| 10.0 | 4 / 4 | 0.1000 | 10.0000 |
| 100.0 | 4 / 4 | 0.1000 | 100.0000 |

Bus `b` keeps its meter's standard deviation whatever the prior. Bus `c` has no
meter, and its standard deviation equals the prior's in every row: the
estimate at `c` comes entirely from the prior. Publish this covariance with an
under-observed estimate, so that readers can see which values were measured
and which were assumed.

## Covariance of unobserved quantities

```julia
selected_state_covariance(s, p, x, [2])  # V_re at the unmetered bus c
# ArgumentError: requested covariance is not finite:
# quantity 1 depends on an unobservable tangent direction
```

A quantity has a finite first-order covariance only if its gradient is
orthogonal to every unobservable direction. The covariance routines check
this and throw otherwise. A measured voltage component therefore keeps a finite
covariance while an unrelated bus is unobserved. A zero variance from a zero
gradient is a first-order statement, not a claim that the nonlinear
uncertainty vanishes.

[`derived_covariance`](@ref) answers questions about quantities other than
rectangular components. With the four rectangular readings and the gradient of
each voltage magnitude:

| Readings | ``\lvert V_b\rvert`` (V) | sd | ``\lvert V_c\rvert`` (V) | sd |
|:--|---:|---:|---:|---:|
| ``V_{re}``, ``V_{im}`` at both buses | 211.7234 | 0.1000 | 205.1897 | 0.1000 |
| the same, plus ``\lvert V_b\rvert`` with ``\sigma=0.1`` V | 211.7234 | 0.0707 | 205.1897 | 0.1000 |

A second independent reading of ``\lvert V_b\rvert`` with the same standard
deviation divides that standard deviation by ``\sqrt2``.

## Four-wire networks and gauge freedoms

A four-wire network can have a potential-reference freedom in addition to the
usual phase-angle reference. A common voltage shift of a set of conductors is a
gauge freedom only when it leaves every source, grounding, device and
measurement equation unchanged. Readings that measure only voltage
differences cannot remove it. A fixed phase-to-earth source phasor can; an
ungrounded neutral alone is not evidence of a gauge freedom.

Because both estimators keep ungrounded neutrals as states, the freedom shows
in the diagnostic instead of being removed by grounding the neutral for
convenience. A two-section feeder with one phase and a neutral, with
``\lvert V\rvert``, P and Q readings at both downstream buses, gives:

| Network | Diagnostic | States | Rank | Tangent | Redundancy | ``\sigma_{\min}`` |
|:--|:--|---:|---:|---:|---:|---:|
| source neutral bonded to earth | legacy | 8 | 8 | 4 | 2 | 1.35e+00 |
| source neutral floating | legacy | 10 | 9 | 4 | 3 | 0 |

The floating network has more redundancy and less observability: the missing
direction is the gauge, and redundancy counts readings beyond the directions
they determine, so it rises when one direction drops out. The compiled
estimator reports the same picture with its own fields: on the bonded network
4 observed of 4 tangent directions and `:converged_unique`; on the floating one
5 of 6 and `:converged_underobserved`. Its preflight also warns that the
floating source neutral has no declared injection path, so its injection is
left free.

A local diagnostic depends on the point where it is evaluated. Evaluate it at a
solved state, not at the initial guess. A load-free start can sit exactly
where a reading has no derivative: a line carries zero current there, and the
[current-magnitude page](current_magnitude.md#The-derivative-at-zero-current)
shows the consequence. A zero current does not by itself remove power
sensitivity: at nonzero voltage, ``dS = V\,\overline{dI}`` is nonzero.

## Numerical and topological observability

Two traditions answer the observability question in slightly different
forms. Topological methods (Krumpholz, Clements and Davis, 1980; Monticelli
and Wu, 1985) work on the network graph and look for a spanning tree that the
measurements cover. They are combinatorial, unaffected by round-off, and give
observable islands directly, but they assume generic parameter values, so a
numerical coincidence can make a topologically observable network
unobservable. Numerical methods factor the Jacobian or gain matrix and count
its rank. They use the actual values, handle mixed reading types and exact
constraints, and give ``\sigma_{\min}``. Their weakness is that rank in
floating point needs a threshold, and weights that differ by many orders of
magnitude make that threshold a modeling choice.

PowerOptLab is numerical. Both estimators rank the exact equations first, then
compute a dense SVD of ``HZ``. The compiled estimator counts a singular value
as zero below

```math
\max\bigl(\texttt{rank\_rtol}\,\sigma_{\max},\;
\varepsilon\max(m,n)\,\sigma_{\max},\;
8\varepsilon\max(m,n)\,\lVert H\rVert_F,\; \varepsilon\bigr),
```

with `rank_rtol` defaulting to ``\sqrt{\varepsilon}\approx1.5\times10^{-8}``.
The third term stops projection round-off from counting as information. The
legacy diagnostic uses only the round-off terms, so the two can classify an
extremely weak direction differently. `rank_rtol` is a conditioning threshold
and is not multiplied by the dimension: a large, fully metered feeder is not
less observable because it has more states. Treat a ``\sigma_{\min}`` near the
threshold as a reason to examine the problem, not as a verdict. The dense SVD
costs ``O(n^3)`` in the tangent dimension.

With a zero-dimensional tangent space, `min_singular` is `Inf` and
`condition_number` is `1.0` by convention: no free direction is left. This
does not mean the stipulated exact equations are certain in the real network.

## Checklist for an under-observed estimate

1. Read `unobservable_dimension` and `min_singular` before the state.
2. Call [`unobservable_directions`](@ref) and interpret each direction
   physically. It is usually a gauge freedom, an unmetered part of the
   network, or a phase ambiguity from magnitude-only readings, and each has a
   different remedy.
3. Use an exact constraint instead of a pseudo-measurement when the physics is
   exact, such as a conductor with nothing connected.
4. If you add a prior, publish the covariance with the estimate.
5. Do not report a state whose covariance the estimator refused to compute
   without saying which directions were unsupported.
6. Evaluate the diagnostic at a solved operating point.

[Literature and open questions](state_of_the_art.md#Research-questions) lists
research questions on observability that the prototype raises.

## References

- Krumpholz, G. R., Clements, K. A. and Davis, P. W., "Power system
  observability: a practical algorithm using network topology", *IEEE Trans.
  Power Apparatus and Systems*, PAS-99(4):1534–1542, Jul. 1980.
  DOI: 10.1109/TPAS.1980.319578.
- Monticelli, A. and Wu, F. F., "Network observability: theory", *IEEE Trans.
  Power Apparatus and Systems*, PAS-104(5):1042–1048, May 1985.
  DOI: 10.1109/TPAS.1985.323454.
- Clements, K. A., Krumpholz, G. R. and Davis, P. W., "Power system state
  estimation with measurement deficiency: an observability/measurement
  placement algorithm", *IEEE Trans. Power Apparatus and Systems*,
  PAS-102(7):2012–2020, Jul. 1983. DOI: 10.1109/TPAS.1983.318187.
- Gómez Expósito, A. and Abur, A., "Generalized observability analysis and
  measurement classification", *IEEE Trans. Power Systems*, 13(3):1090–1095,
  Aug. 1998. DOI: 10.1109/59.709104.
- Handschin, E., Schweppe, F. C., Kohlas, J. and Fiechter, A., "Bad data
  analysis for power system state estimation", *IEEE Trans. Power Apparatus
  and Systems*, PAS-94(2):329–337, Mar. 1975. DOI: 10.1109/T-PAS.1975.31858.
- Monticelli, A. and Garcia, A., "Reliable bad data processing for real-time
  state estimation", *IEEE Trans. Power Apparatus and Systems*,
  PAS-102(5):1126–1139, May 1983. DOI: 10.1109/TPAS.1983.318053.
- Abur, A. and Gómez Expósito, A., *Power System State Estimation: Theory and
  Implementation*, Marcel Dekker, 2004, chapters on observability and bad
  data. DOI: 10.1201/9780203913673.
