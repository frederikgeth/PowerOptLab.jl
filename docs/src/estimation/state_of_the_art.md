# Literature and open questions

This page places the two PowerOptLab state estimators in the state-estimation
literature, lists what they implement and what they do not, and states the
research questions the implementation raises. It is written for power
engineering researchers who know the field and want to see where these
estimators sit, and for optimization researchers who want the relevant power
systems background.

The bibliography is selective. It covers the works that bear on decisions in
this code, not the whole field. For surveys of distribution system state
estimation, read Primadianto and Lu (2017) and Dehghanpour et al. (2019); for
transmission state estimation, read Monticelli (2000) and the textbook by Abur
and Expósito (2004). The research questions are open relative to this
bibliography; check them against a systematic search before you present one as
new.

## Classical state estimation

**Formulation.** Schweppe and Wildes (1970) posed static state estimation as
weighted least squares over a nonlinear measurement model. Under independent
Gaussian errors this is the maximum-likelihood estimate. Both PowerOptLab
estimators use this objective; adding a state prior turns it into a maximum a
posteriori estimate (see [Likelihood, loss and priors](maximum_likelihood.md)).

**Exact information as constraints.** A zero injection modeled as a
measurement with a very small standard deviation spreads the weights, which
raises the condition number of ``W^{1/2}H`` by up to ``\sqrt{w_{\max}/w_{\min}}``;
forming the normal equations then squares it. Aschmoneit, Peterson and Adrian
(1977) imposed such information as equality constraints and solved the
resulting Lagrangian (KKT) system. Clements, Woodzell and Burchett (1990)
eliminated the constraints through a variable transformation onto their null
space. The compiled estimator follows the constrained formulation, and its
observability and covariance work in the null space ``Z`` of the constraint
Jacobian, as Clements et al. do.

**Augmented systems.** Hachtel's sparse tableau, introduced for circuit
analysis (Hachtel, Brayton and Gustavson, 1971), avoids forming
``H^\top W H``. Gjelsvik, Aam and Holten (1985) applied it to state estimation
and showed better numerical stability on ill-conditioned networks; Holten et
al. (1988) compared it with normal equations, orthogonal factorization and
other methods. `solve_sparse_state_estimator` factors a Hachtel system with
sparse QR (see [Solvers and convergence](solvers.md#Sparse-Hachtel-solver)).

**Observability.** Krumpholz, Clements and Davis (1980) gave a topological
observability test; Monticelli and Wu (1985) gave the numerical theory based on
the rank of the gain matrix; Clements, Krumpholz and Davis (1983) used the same
ideas to place additional meters. The compiled estimator uses the numerical
approach on the constraint null space, and reports a continuous strength
measure, the smallest singular value of ``HZ``, alongside the rank (see
[Observability](observability.md)).

**Bad data.** Handschin, Schweppe, Kohlas and Fiechter (1975) introduced the
chi-square detection test on the objective and identification by normalized
residuals, ``r_i^N = r_i/\sqrt{\Omega_{ii}}`` with ``\Omega`` the residual
covariance. Monticelli and Garcia (1983) made largest-normalized-residual
processing reliable for real-time use. Robust alternatives bound the influence
of a bad reading: Merrill and Schweppe (1971) proposed a non-quadratic
criterion, Celik and Abur (1992) a weighted least-absolute-value (WLAV)
estimator, and Mili et al. (1996) a Schweppe-type Huber estimator with
projection statistics against leverage points. Neither PowerOptLab estimator
implements detection, identification or a robust loss.

**Current magnitudes.** Abur and Expósito (1997) showed that current-magnitude
measurements can admit more than one solution. The
[current-magnitude page](current_magnitude.md) reproduces such a pair on a
small feeder and shows two separate ways these rows lose information.

## Distribution system state estimation

Distribution networks differ from transmission networks in four ways that
matter here: they are unbalanced and often four-wire, they have few real-time
meters, their line resistance is comparable to reactance, and much of their
"telemetry" is load forecasts or billing data.

**Formulations.** Baran and Kelley (1994) formulated a three-phase
node-voltage estimator; Baran and Kelley (1995) and Lu, Teng and Liu (1995)
introduced branch-current and current-based formulations that exploit radial
structure; Wang and Schulz (2004) revised the branch-current method and
studied meter placement. Pau, Pegoraro and Sulis (2013) included synchronized
phasor measurements in the branch-current formulation. Vanin et al. (2022)
compared constrained static formulations in rectangular and polar
coordinates for unbalanced networks. PowerOptLab uses rectangular node
voltages with optional explicit currents, and keeps radial structure out of
the formulation so meshed and multi-grounded networks need no special case.

**Pseudo-measurements.** Real feeders are observable only with
pseudo-measurements built from load profiles or forecasts. Their errors are
large, often non-Gaussian, and correlated. Singh, Pal and Jabr (2010) modeled
load pseudo-measurements with Gaussian mixtures; Muscas et al. (2014) showed
that ignoring their correlation biases the estimated uncertainty; Della
Giustina et al. (2014) reviewed these measurement issues from field
experience. Both PowerOptLab estimators assume a diagonal covariance.

**Meter placement.** Singh, Pal and Vinter (2009) placed meters to bound the
probability that voltage and angle errors exceed a threshold, a criterion
based on the estimate's covariance rather than on rank alone. The
compiled estimator's `derived_covariance` supplies the quantity such methods
optimize.

**Time series.** Forecasting-aided state estimation (Do Coutto Filho and de
Souza, 2009) carries a dynamic model and its covariance between snapshots.
`solve_time_series_state_estimator` is simpler: it adds the previous estimate
as a prior with a fixed standard deviation and does not propagate covariance,
so it is temporal regularization, not a filter.

## Four-wire low-voltage networks

Explicit neutral conductors and multiple earthing points make the voltage
reference, the neutral-to-earth voltage and the return current part of the
state. Ciric, Feltrin and Ochoa (2003) formulated four-wire power flow with
explicit neutral and earth; Bandara et al. (2021) built a complete four-wire
low-voltage state estimator with high photovoltaic penetration; Melo, Teixeira
and Mingorança (2023) estimated neutral-to-earth voltages with an optimization
model. Claeys, Geth and Deconinck (2022) compared four-wire optimal power flow
formulations, and PowerModelsDistribution (Fobes et al., 2020) provides the
multi-conductor modeling framework that several of these use.

Vanin et al. (2023a) modeled non-Gaussian measurement errors exactly in a
general nonlinear program; Vanin et al. (2023b) estimated line impedance
matrices jointly with the state; Vanin et al. (2025) added Carson's equations
to that joint problem. These are the closest related works in the same
modeling ecosystem.

PowerOptLab's distinguishing choices are the explicit separation of network
identity, exact equations and stochastic information; observability and
covariance on the constraint null space, including floating neutrals and
gauge freedoms; and exact device laws as constraints.

## Capabilities

| Capability | Legacy WLS | Compiled | Notes |
|---|:--:|:--:|---|
| Nonlinear WLS fit | yes | yes | |
| Exact zero injection | yes | yes | constraints, not weighted rows |
| Exact device laws | no | yes | constant power, constant current, ZIP |
| Explicit neutrals | yes | yes | legacy requires a bonded source neutral |
| Branch telemetry | no | yes | finite lines, transformer ports, shunts |
| Local observability | yes | yes | dense SVD in both |
| State covariance | no | yes | checks that each requested quantity is identified |
| Time series and priors | no | yes | temporal regularization |
| Hachtel sparse step | no | yes | |
| Chi-square detection | no | no | |
| Largest-normalized-residual identification | no | no | |
| Robust loss (WLAV, Huber) | no | no | expressible in the legacy JuMP model |
| Correlated covariance | no | no | |
| Topology error hypotheses | no | no | |
| Multistart or global search | no | no | |
| PMU error model | partial | partial | `:vr` and `:vi` exist; no reference-angle model |

[Measurement and electrical compatibility](compatibility.md) lists the tested
transformer variants, custom functions and grounding arrangements;
[Verification](verification.md) lists the evidence.

## Open questions

These are the gaps that most affect what an estimate from this code means.

1. **Bad-data processing.** Neither estimator can tell a bad reading from a bad
   model. On the tangent space, the residual sensitivity is
   ``S = I - HZ\,(HZ)^{+}``, and the covariance code already computes the
   pieces. Constraint multipliers from the sparse solver are leads for a wrong
   exact equation, not a test.
2. **Correlated covariance.** Pseudo-measurements from a common load
   allocation are correlated. A Cholesky factor of a block covariance would
   replace the diagonal whitening without changing the solvers.
3. **Robust and non-Gaussian losses.** The Gauss–Newton step, Hachtel system
   and covariance all assume least squares. The legacy JuMP model can express
   WLAV exactly; the compiled solvers would need iteratively reweighted steps
   and new stopping tests and uncertainty.
4. **Multistart.** Both problems are nonconvex, and two exactly fitting
   solutions exist on the current-magnitude example. A multistart with a
   spread comparison would give evidence of global uniqueness, not proof.
5. **Sparse rank and covariance.** Rank, null space, covariance and curvature
   use dense SVDs. A sparse rank-revealing factorization and symbolic reuse are
   needed before feeder-scale use.
6. **Augmented current states.** Ideal transformers, ideal-switch reaction
   currents and uncertain source phasors need explicit current states and
   equipment equations.
7. **Temporal models.** Timestamp alignment, missing-channel handling and a
   process model with covariance propagation would turn the time-series driver
   into a filter.

## Research questions

These questions come from the implementation. They are leads, not claims of
novelty.

1. **Observability of four-wire networks with explicit neutrals.** How do
   bonding, multiple earthing, broken neutrals and the choice of measurement
   reference change the null space of ``HZ``, and how does that relate to
   existing neutral reductions and observability results?
2. **Observability under exact device laws.** The ``HZ`` formulation admits any
   exact law: ZIP, delta connections, an inverter control characteristic. A
   constant-power law is nonlinear, so its contribution to ``Z`` and therefore
   local observability depend on the operating point. When do such laws add
   usable rank, and how does this compare with augmented-state formulations?
3. **Covariance-based meter placement.** With `derived_covariance` the
   placement objective can be the smallest singular value of ``HZ``
   (E-optimality) or the variance of a quantity the operator cares about, such
   as the worst phase-to-neutral voltage. The
   [observability page](observability.md#Strength-of-observability) shows why a
   binary rank criterion is a weak objective.
4. **Critical measurements with exact constraints.** A measurement can be
   critical on the tangent space while looking redundant by count.
   Characterizing critical ``k``-tuples of ``HZ``, and the matching critical
   constraints whose multipliers the sparse solver exposes, would extend the
   classical framework of Monticelli and Garcia (1983).
5. **Local against global identifiability.** The
   [mirror solutions](current_magnitude.md#Two-states-that-fit-the-same-magnitudes)
   are each locally unique. Which tools from polynomial system solving,
   interval analysis, convex relaxation or certified continuation give useful
   uniqueness certificates for bounded distribution-network models?
6. **Observable islands from the null space.** The unobservable directions are
   computed. Turning them into maximal observable islands, and into a minimal
   set of pseudo-measurements that merges them, is a combinatorial step this
   code does not take.

## References

### Transmission state estimation

* Schweppe, F. C., and Wildes, J. (1970). Power system static-state estimation,
  Part I: Exact model. *IEEE Transactions on Power Apparatus and Systems*,
  PAS-89(1), 120–125.
  [doi:10.1109/TPAS.1970.292678](https://doi.org/10.1109/TPAS.1970.292678)
* Merrill, H. M., and Schweppe, F. C. (1971). Bad data suppression in power
  system static state estimation. *IEEE Transactions on Power Apparatus and
  Systems*, PAS-90(6), 2718–2725.
  [doi:10.1109/TPAS.1971.292925](https://doi.org/10.1109/TPAS.1971.292925)
* Handschin, E., Schweppe, F. C., Kohlas, J., and Fiechter, A. (1975). Bad data
  analysis for power system state estimation. *IEEE Transactions on Power
  Apparatus and Systems*, PAS-94(2), 329–337.
  [doi:10.1109/T-PAS.1975.31858](https://doi.org/10.1109/T-PAS.1975.31858)
* Aschmoneit, F. C., Peterson, N. M., and Adrian, E. C. (1977). State
  estimation with equality constraints. *Proceedings of the 10th Power Industry
  Computer Applications Conference (PICA)*.
* Krumpholz, G. R., Clements, K. A., and Davis, P. W. (1980). Power system
  observability: a practical algorithm using network topology. *IEEE
  Transactions on Power Apparatus and Systems*, PAS-99(4), 1534–1542.
  [doi:10.1109/TPAS.1980.319578](https://doi.org/10.1109/TPAS.1980.319578)
* Clements, K. A., Krumpholz, G. R., and Davis, P. W. (1983). Power system
  state estimation with measurement deficiency: an observability/measurement
  placement algorithm. *IEEE Transactions on Power Apparatus and Systems*,
  PAS-102(7), 2012–2020.
  [doi:10.1109/TPAS.1983.318187](https://doi.org/10.1109/TPAS.1983.318187)
* Monticelli, A., and Garcia, A. (1983). Reliable bad data processing for
  real-time state estimation. *IEEE Transactions on Power Apparatus and
  Systems*, PAS-102(5), 1126–1139.
  [doi:10.1109/TPAS.1983.318053](https://doi.org/10.1109/TPAS.1983.318053)
* Monticelli, A., and Wu, F. F. (1985). Network observability: theory. *IEEE
  Transactions on Power Apparatus and Systems*, PAS-104(5), 1042–1048.
  [doi:10.1109/TPAS.1985.323454](https://doi.org/10.1109/TPAS.1985.323454)
* Gjelsvik, A., Aam, S., and Holten, L. (1985). Hachtel's augmented matrix
  method: a rapid method improving numerical stability in power system static
  state estimation. *IEEE Transactions on Power Apparatus and Systems*,
  PAS-104(11), 2987–2993.
  [doi:10.1109/TPAS.1985.318939](https://doi.org/10.1109/TPAS.1985.318939)
* Holten, L., Gjelsvik, A., Aam, S., Wu, F. F., and Liu, W.-H. E. (1988).
  Comparison of different methods for state estimation. *IEEE Transactions on
  Power Systems*, 3(4), 1798–1806.
  [doi:10.1109/59.192998](https://doi.org/10.1109/59.192998)
* Clements, K. A., Woodzell, G. W., and Burchett, R. C. (1990). A new method
  for solving equality-constrained power system static-state estimation. *IEEE
  Transactions on Power Systems*, 5(4), 1260–1266.
  [doi:10.1109/59.99377](https://doi.org/10.1109/59.99377)
* Celik, M. K., and Abur, A. (1992). A robust WLAV state estimator using
  transformations. *IEEE Transactions on Power Systems*, 7(1), 106–113.
  [doi:10.1109/59.141693](https://doi.org/10.1109/59.141693)
* Mili, L., Cheniae, M. G., Vichare, N. S., and Rousseeuw, P. J. (1996). Robust
  state estimation based on projection statistics. *IEEE Transactions on Power
  Systems*, 11(2), 1118–1127.
  [doi:10.1109/59.496203](https://doi.org/10.1109/59.496203)
* Abur, A., and Expósito, A. G. (1997). Detecting multiple solutions in state
  estimation in the presence of current magnitude measurements. *IEEE
  Transactions on Power Systems*, 12(1), 370–375.
  [doi:10.1109/59.575721](https://doi.org/10.1109/59.575721)
* Monticelli, A. (2000). Electric power system state estimation. *Proceedings
  of the IEEE*, 88(2), 262–282.
  [doi:10.1109/5.824004](https://doi.org/10.1109/5.824004)
* Abur, A., and Expósito, A. G. (2004). *Power System State Estimation: Theory
  and Implementation.* Marcel Dekker.
  [doi:10.1201/9780203913673](https://doi.org/10.1201/9780203913673)

### Numerical methods

* Hachtel, G. D., Brayton, R. K., and Gustavson, F. G. (1971). The sparse
  tableau approach to network analysis and design. *IEEE Transactions on
  Circuit Theory*, 18(1), 101–113.
  [doi:10.1109/TCT.1971.1083223](https://doi.org/10.1109/TCT.1971.1083223)

### Distribution state estimation

* Baran, M. E., and Kelley, A. W. (1994). State estimation for real-time
  monitoring of distribution systems. *IEEE Transactions on Power Systems*,
  9(3), 1601–1609. [doi:10.1109/59.336098](https://doi.org/10.1109/59.336098)
* Baran, M. E., and Kelley, A. W. (1995). A branch-current-based state
  estimation method for distribution systems. *IEEE Transactions on Power
  Systems*, 10(1), 483–491.
  [doi:10.1109/59.373974](https://doi.org/10.1109/59.373974)
* Lu, C. N., Teng, J. H., and Liu, W.-H. E. (1995). Distribution system state
  estimation. *IEEE Transactions on Power Systems*, 10(1), 229–240.
  [doi:10.1109/59.373946](https://doi.org/10.1109/59.373946)
* Wang, H., and Schulz, N. N. (2004). A revised branch current-based
  distribution system state estimation algorithm and meter placement impact.
  *IEEE Transactions on Power Systems*, 19(1), 207–213.
  [doi:10.1109/TPWRS.2003.821426](https://doi.org/10.1109/TPWRS.2003.821426)
* Singh, R., Pal, B. C., and Vinter, R. B. (2009). Measurement placement in
  distribution system state estimation. *IEEE Transactions on Power Systems*,
  24(2), 668–675.
  [doi:10.1109/TPWRS.2009.2016457](https://doi.org/10.1109/TPWRS.2009.2016457)
* Do Coutto Filho, M. B., and de Souza, J. C. S. (2009). Forecasting-aided
  state estimation, Part I: Panorama. *IEEE Transactions on Power Systems*,
  24(4), 1667–1677.
  [doi:10.1109/TPWRS.2009.2030295](https://doi.org/10.1109/TPWRS.2009.2030295)
* Singh, R., Pal, B. C., and Jabr, R. A. (2010). Distribution system state
  estimation through Gaussian mixture model of the load as pseudo-measurement.
  *IET Generation, Transmission & Distribution*, 4(1), 50–59.
  [doi:10.1049/iet-gtd.2009.0167](https://doi.org/10.1049/iet-gtd.2009.0167)
* Pau, M., Pegoraro, P. A., and Sulis, S. (2013). Efficient branch-current-based
  distribution system state estimation including synchronized measurements.
  *IEEE Transactions on Instrumentation and Measurement*, 62(9), 2419–2429.
  [doi:10.1109/TIM.2013.2272397](https://doi.org/10.1109/TIM.2013.2272397)
* Muscas, C., Pau, M., Pegoraro, P. A., and Sulis, S. (2014). Effects of
  measurements and pseudomeasurements correlation in distribution system state
  estimation. *IEEE Transactions on Instrumentation and Measurement*, 63(12),
  2813–2823. [doi:10.1109/TIM.2014.2318391](https://doi.org/10.1109/TIM.2014.2318391)
* Della Giustina, D., Pau, M., Pegoraro, P. A., Ponci, F., and Sulis, S. (2014).
  Electrical distribution system state estimation: measurement issues and
  challenges. *IEEE Instrumentation & Measurement Magazine*, 17(6), 36–42.
  [doi:10.1109/MIM.2014.6968929](https://doi.org/10.1109/MIM.2014.6968929)
* Primadianto, A., and Lu, C.-N. (2017). A review on distribution system state
  estimation. *IEEE Transactions on Power Systems*, 32(5), 3875–3883.
  [doi:10.1109/TPWRS.2016.2632156](https://doi.org/10.1109/TPWRS.2016.2632156)
* Dehghanpour, K., Wang, Z., Wang, J., Yuan, Y., and Bu, F. (2019). A survey on
  state estimation techniques and challenges in smart distribution systems.
  *IEEE Transactions on Smart Grid*, 10(2), 2312–2322.
  [doi:10.1109/TSG.2018.2870600](https://doi.org/10.1109/TSG.2018.2870600)
* Vanin, M., Van Acker, T., D'hulst, R., and Van Hertem, D. (2022). A framework
  for constrained static state estimation in unbalanced distribution networks.
  *IEEE Transactions on Power Systems*, 37(3), 2075–2085.
  [doi:10.1109/TPWRS.2021.3116291](https://doi.org/10.1109/TPWRS.2021.3116291)

### Four-wire networks

* Ciric, R. M., Feltrin, A. P., and Ochoa, L. F. (2003). Power flow in
  four-wire distribution networks: general approach. *IEEE Transactions on
  Power Systems*, 18(4), 1283–1290.
  [doi:10.1109/TPWRS.2003.818597](https://doi.org/10.1109/TPWRS.2003.818597)
* Fobes, D. M., Claeys, S., Geth, F., and Coffrin, C. (2020).
  PowerModelsDistribution.jl: an open-source framework for exploring
  distribution power flow formulations. *Electric Power Systems Research*,
  189, 106664.
  [doi:10.1016/j.epsr.2020.106664](https://doi.org/10.1016/j.epsr.2020.106664)
* Bandara, W. G. C., Almeida, D., Godaliyadda, R. I., Ekanayake, M. P., and
  Ekanayake, J. (2021). A complete state estimation algorithm for a three-phase
  four-wire low voltage distribution system with high penetration of solar PV.
  *International Journal of Electrical Power & Energy Systems*, 124, 106332.
  [doi:10.1016/j.ijepes.2020.106332](https://doi.org/10.1016/j.ijepes.2020.106332)
* Claeys, S., Geth, F., and Deconinck, G. (2022). Optimal power flow in
  four-wire distribution networks: formulation and benchmarking. *Electric
  Power Systems Research*, 213, 108522.
  [doi:10.1016/j.epsr.2022.108522](https://doi.org/10.1016/j.epsr.2022.108522)
* Melo, I. D., Teixeira, M. O. N., and Mingorança, J. S. (2023).
  Neutral-to-earth voltage (NEV) and state estimation for unbalanced multiphase
  distribution systems based on an optimization model. *Electric Power Systems
  Research*, 217, 109123.
  [doi:10.1016/j.epsr.2023.109123](https://doi.org/10.1016/j.epsr.2023.109123)
* Vanin, M., Van Acker, T., D'hulst, R., and Van Hertem, D. (2023a). Exact
  modeling of non-Gaussian measurement uncertainty in distribution system state
  estimation. *IEEE Transactions on Instrumentation and Measurement*, 72,
  9002911. [doi:10.1109/TIM.2023.3287253](https://doi.org/10.1109/TIM.2023.3287253)
* Vanin, M., Geth, F., D'hulst, R., and Van Hertem, D. (2023b). Combined
  unbalanced distribution system state and line impedance matrix estimation.
  *International Journal of Electrical Power & Energy Systems*, 151, 109155.
  [doi:10.1016/j.ijepes.2023.109155](https://doi.org/10.1016/j.ijepes.2023.109155)
* Vanin, M., Geth, F., Heidari, R., and Van Hertem, D. (2025). Distribution
  system state and impedance estimation augmented with Carson's equations.
  arXiv:2506.04949. [arXiv:2506.04949](https://arxiv.org/abs/2506.04949)
