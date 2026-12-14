# Likelihood, loss, and priors

This page is for readers who need to state what an estimate means
statistically, or who want to use an error model other than the Gaussian.
With measurement rows only, both estimators compute the constrained
maximum-likelihood estimate for independent, zero-mean Gaussian errors. With a
state prior, the estimate is maximum a posteriori (MAP). When the errors are
not Gaussian, the same objective is a weighted nonlinear least-squares fit, and
its covariance and residual tests need separate justification.

The probability model decides what ``\sigma`` means, which objectives are
allowed, what the residuals can be tested against, and which estimator can
represent a given error model.

## Weighted least squares as maximum likelihood

Given measurements ``z_j`` with independent errors distributed as ``f_j``, the
most likely state maximizes the likelihood, or equivalently minimizes the
negative log-likelihood:

```math
\hat x \;=\; \arg\min_x \; \sum_j -\log f_j\bigl(z_j - h_j(x)\bigr)
\qquad \text{subject to}\qquad c(x) = 0 .
```

Substitute a zero-mean Gaussian, ``f_j = \mathcal N(0, \sigma_j^2)``:

```math
-\log f_j(r_j) = \frac{r_j^2}{2\sigma_j^2} + \log\bigl(\sigma_j\sqrt{2\pi}\bigr)
```

The additive term does not depend on ``x``. Dropping it leaves

```math
\min_x \sum_j \frac{\bigl(z_j - h_j(x)\bigr)^2}{\sigma_j^2}
```

which is weighted least squares (WLS). WLS is therefore the maximum-likelihood
estimate under independent Gaussian additive errors. Under weaker moment
assumptions WLS remains a usable estimator, but its likelihood, covariance and
residual-test interpretations do not follow automatically.
When a Gaussian model *is* asserted, the weight ``1/\sigma_j^2`` is an inverse
variance rather than a preference score.

This is why the [shared assumptions](index.md#Assumptions-behind-every-estimate) put the
error model first. Under the Gaussian model, `sigma` specifies the likelihood variance. In a
least-squares fit without that distributional assumption, it specifies the
measurement weighting.

## Error distributions and their objectives

| Error distribution | ``-\log f`` (up to constants) | Objective form | Classical name |
|---|---|---|---|
| Gaussian ``\mathcal N(0,\sigma^2)`` | ``r^2/2\sigma^2`` | sum of squares | WLS |
| Laplace ``(0,b)`` | ``\lvert r\rvert / b`` | sum of absolute values | WLAV / LAV |
| Huber density ``f\propto e^{-\rho_H}`` | Huber loss ``\rho_H(r)`` | quadratic core, linear tails | Huber M-estimator |
| Student ``t_\nu(0,s)`` | ``\tfrac{\nu+1}{2}\log(1 + r^2/(\nu s^2))`` | smooth, generally nonconvex | heavy-tailed robust MLE |
| Beta, Gamma, Weibull, LogNormal | general ``-\log f(x)`` on bounded or half-line support | smooth on the interior of support | non-Gaussian model for a pseudo-measured quantity |
| Gaussian mixture | ``-\log \sum_i \omega_i \mathcal N_i`` | smooth and generally nonconvex; may be uni- or multimodal | GMM pseudo-measurement |

The first two rows are additive residual models. Positive- or bounded-support
families are usually models for the pseudo-measured quantity itself, not for a
zero-centered additive residual; writing every row as ``f(z-h(x))`` would be the
wrong model for them. Read in reverse, the first two rows say that an
``\ell_2`` fit, interpreted as a likelihood, asserts Gaussian residuals and an
``\ell_1`` fit asserts Laplace residuals. Neither is a neutral choice of norm.
Mixture models of load pseudo-measurements are studied by Singh, Pal and Jabr
(2010); non-Gaussian estimation in power systems more broadly by Mínguez,
Conejo and Hadi (2008).

## Requirements on an error model

For a general nonlinear-programming formulation the main requirement is that
a maximum-likelihood estimate exists and the solver can reach it. The compiled
estimator's algorithms add a stronger requirement.

### In a general NLP formulation

The objective is whatever expression you write, so the requirements are those
of the solver and of the estimator being well posed:

1. **Support.** ``f_j(r_j) > 0`` wherever the solver may step, or ``-\log f_j``
   is ``+\infty`` there. Bounded-support densities (Beta especially) are a real
   hazard: a reading that falls outside the assumed support makes the problem
   infeasible rather than merely unlikely.
2. **Smoothness.** Interior-point methods want ``-\log f`` twice continuously
   differentiable in the residual. Non-smooth likelihoods are admissible only
   through an exact reformulation — see the next section.
3. **Attainment.** The minimum must exist. Likelihoods that are unbounded above
   (mixtures with a free variance collapsing onto a point) have no MLE to find.
4. **Log-concavity helps optimization but is not required.** It makes
   ``-\log f`` convex *in the modeled random variable* and would give a convex
   objective if the measurement map and feasible set were convex. It does not
   imply robustness: the Gaussian is log-concave, yet its linear score gives
   least squares an unbounded influence function.

In short: smooth on the represented domain, with a finite attained optimum.
Log-concavity improves the objective's geometry; bounded influence and
resistance to contamination are separate statistical properties (Huber and
Ronchetti, 2009).

### In the Gauss–Newton and Hachtel solvers

[`solve_compiled_state_estimator`](@ref) and
[`solve_sparse_state_estimator`](@ref) minimize ``\tfrac12\lVert r(x)\rVert_2^2``.
The Gauss–Newton step, the null-space composite step, the Hachtel augmented
system and the ``(H^\top H)^{-1}`` covariance all use the sum-of-squares
structure: it is what makes ``H^\top H`` a Hessian approximation.

A sum of squared *standardized measurement residuals* is the Gaussian negative
log-likelihood, so the implemented solvers and their covariance are
Gaussian. This is a limit of the implementation, not of Gauss–Newton methods:
Huber or Student objectives can use iteratively reweighted or generalized
Gauss–Newton steps, but the weights, globalization, stopping tests and
covariance would need new definitions. A Laplace model needs a nonsmooth or
reformulated step.

This is the one axis on which the [comparison](comparison.md) favors the
legacy estimator: the compiled estimator has exact device laws, branch
telemetry, covariance and time series, while a JuMP model is the easier place
to experiment with other error models.

## Exact WLAV by reformulation

The absolute value is not differentiable at zero, but the ``\ell_1``
objective has an exact smooth reformulation, so an NLP-based estimator can
compute the Laplace MLE without approximation. Weighted least absolute value
(WLAV) estimation has a long history in power systems; Celik and Abur (1992)
give a robust WLAV estimator.

Introduce one epigraph variable per residual:

```math
\min_{x,\,t}\; \sum_j \frac{t_j}{b_j}
\qquad\text{s.t.}\qquad
-t_j \le r_j(x) \le t_j,\quad c(x)=0 .
```

At the optimum ``t_j = \lvert r_j\rvert``, because nothing else pushes ``t_j``
down. The equivalent split-variable form, ``r_j = u_j - v_j`` with
``u_j, v_j \ge 0`` minimizing ``\sum (u_j+v_j)/b_j``, is the same trick.

The reformulation adds linear constraints and linear objective terms, while the
sole nonlinear expression remains ``r_j(x)``. It is exact, but it is not
computationally free: it adds one variable and two inequalities per residual,
enlarges the interior-point system, and can change convergence behavior. That
cost has not been measured here. Neither estimator implements it.

Huber also has exact auxiliary-variable formulations. More general convex losses
need a solver-compatible representation of their epigraph; piecewise smoothness
alone does not guarantee a finite smooth NLP formulation.

## Priors and maximum a posteriori estimates

A likelihood describes data conditional on a state, ``p(z\mid x)``. A state
prior describes ``p(x)``. Combining them gives

```math
\hat x_{\mathrm{MAP}} = \arg\min_x
  \{-\log p(z\mid x)-\log p(x)\}\quad\text{s.t.}\quad c(x)=0,
```

not an MLE. A `StatePrior` row can instead be interpreted as an additional
pseudo-measurement of the state; then it belongs to an augmented likelihood,
but its independence from the meter rows must be defensible.

The time-series option inserts the previous point estimate, on the entries
that the previous snapshot identified, with a user-chosen movement standard
deviation. It does not propagate the previous covariance, specify a process
model, or account for correlation caused by reusing earlier measurements. It
is temporal regularization, not a Kalman filter or a forecasting-aided
estimator in the sense of Do Coutto Filho and de Souza (2009). Covariance
reported after adding such rows is conditional on that modeling choice.

## Error models in each estimator

| | Error model implemented | Possible extension |
|---|---|---|
| [`solve_state_estimation`](@ref) (JuMP and Ipopt) | Gaussian; the objective is a fixed quadratic | any solver-compatible ``-\log f``; WLAV and Huber through reformulation |
| compiled estimator | Gaussian | robust losses through reweighted Gauss–Newton steps, with new stopping tests and covariance |

Neither estimator offers a non-Gaussian option. Both extensions are listed
under [open questions](state_of_the_art.md#Open-questions).

## Related work: Vanin et al. (2023)

A directly relevant implementation in the same JuMP ecosystem is Vanin, Van
Acker, D'hulst and Van Hertem,
*Exact Modeling of Non-Gaussian Measurement Uncertainty in Distribution System
State Estimation*, IEEE Trans. Instrumentation and Measurement, 72:9002911,
2023, implemented in the open-source
[PowerModelsDistributionStateEstimation.jl](https://github.com/Electa-Git/PowerModelsDistributionStateEstimation.jl).

It takes the position argued above (state estimation as MLE, with WLS and WLAV
as its Gaussian and Laplace cases) and builds an unbalanced distribution
system state estimator in JuMP that admits any smooth pdf, reporting that the tool
supports Laplacian, Beta, Gamma, Weibull, Gaussian, LogNormal, GMM and
polynomial log-pdf fits. It shares two choices made here: zero injections are
equality constraints rather than high-weight pseudo-measurements (citing
Clements, Woodzell and Burchett, 1990), and the estimator is posed over an
OPF-like variable space rather than as a reduced normal-equation system. The
same authors' constrained framework (Vanin et al., 2022) adds operational
constraints to the estimator.

Four points are worth weighing before adopting its conclusions:

* **The accuracy gain is concentrated in one case.** For
  the Beta pseudo-measurements the authors describe as realistic for Belgian
  residential demand (Cases I and II), the paper says the differences between
  the exact model and its Gaussian approximation are "minimal", with the
  approximation showing mainly a few more outliers. The large gain appears in
  Case III, whose polynomial pdf was chosen for being strongly non-Gaussian. So
  the demonstrated result is that approximating a strongly non-Gaussian
  density by a Gaussian loses accuracy, rather than that exact modeling helps
  for realistic residential densities.
* **It assumes the pdf is known.** The entire benefit comes from using the correct density, and the
  authors concede that both estimators "work better when the provided pdfs are
  correct and known in advance". In deployment the pseudo-measurement density
  is itself estimated from limited, non-stationary data. Sensitivity to pdf
  misspecification is not tested; it could be larger than the
  Gaussian-approximation error being removed.
* **Bounded supports need explicit domain handling.** A Beta density is zero
  outside ``[x^{\min}, x^{\max}]``. The corresponding state or pseudo-measurement
  variable must remain inside that support; inconsistent physics or other data
  can therefore make the model infeasible. A Gaussian approximation has no hard
  support boundary, although that is not by itself evidence that it is the
  better statistical model.
* **The PV correlation constraint is strong.** Correlated irradiance is
  handled by ``x_i = x_j``, a hard equality asserting identical irradiance
  across the selected users. The numerical study separately assumes equal PV
  capacities, while noting that unequal capacities can scale the common
  irradiance. Strong spatial correlation is not exact equality; a joint
  stochastic model would expose imperfect correlation instead of suppressing it.
* **Nonconvexity adds up.** The formulation keeps the nonconvex
  rectangular power flow and can add nonconvex objectives; a GMM can also be
  multimodal. Ipopt returns a local stationary point, and the paper reports no
  multistart or uniqueness check. Its remark that log-concave pdfs would
  permit convex methods if the power flow were convex makes the same point.

The paper targets accuracy under known error statistics and does not address
gross errors, so bad data remains unhandled there as it does here. Robust
alternatives include Merrill and Schweppe (1971), Mili et al. (1996) and Zhao,
Mili and Pires (2018).

## References

* Clements, K. A., Woodzell, G. W. and Burchett, R. C., "A new method for
  solving equality-constrained power system static-state estimation", *IEEE
  Trans. Power Systems*, 5(4):1260–1266, Nov. 1990. DOI: 10.1109/59.99377.
* Huber, P. J. and Ronchetti, E. M., *Robust Statistics*, 2nd ed., Wiley,
  2009. DOI: 10.1002/9780470434697.
* Celik, M. K. and Abur, A., "A robust WLAV state estimator using
  transformations", *IEEE Trans. Power Systems*, 7(1):106–113, Feb. 1992.
  DOI: 10.1109/59.141693.
* Mili, L., Cheniae, M. G., Vichare, N. S. and Rousseeuw, P. J., "Robust state
  estimation based on projection statistics", *IEEE Trans. Power Systems*,
  11(2):1118–1127, May 1996. DOI: 10.1109/59.496203.
* Do Coutto Filho, M. B. and de Souza, J. C. S., "Forecasting-aided state
  estimation — Part I: Panorama", *IEEE Trans. Power Systems*,
  24(4):1667–1677, Nov. 2009. DOI: 10.1109/TPWRS.2009.2030295.
* Vanin, M., Van Acker, T., D'hulst, R. and Van Hertem, D., "Exact modeling of
  non-Gaussian measurement uncertainty in distribution system state
  estimation", *IEEE Trans. Instrumentation and Measurement*, 72:9002911, 2023.
  DOI: 10.1109/TIM.2023.3287253.
* Vanin, M., Van Acker, T., D'hulst, R. and Van Hertem, D., "A framework for
  constrained static state estimation in unbalanced distribution networks",
  *IEEE Trans. Power Systems*, 37(3):2075–2085, May 2022.
  DOI: 10.1109/TPWRS.2021.3116291.
* Mínguez, R., Conejo, A. J. and Hadi, A. S., "Non Gaussian State Estimation in
  Power Systems", in B. C. Arnold, N. Balakrishnan, J. M. Sarabia and R.
  Mínguez (eds.), *Advances in Mathematical and Statistical Modeling*,
  Birkhäuser Boston, pp. 141–156, 2008. DOI: 10.1007/978-0-8176-4626-4_10.
* Merrill, H. M. and Schweppe, F. C., "Bad data suppression in power system
  static state estimation", *IEEE Trans. Power Apparatus and Systems*,
  PAS-90(6):2718–2725, Nov. 1971. DOI: 10.1109/TPAS.1971.292925.
* Zhao, J., Mili, L. and Pires, R. C., "Statistical and numerical robust state
  estimator for heavily loaded power systems", *IEEE Trans. Power Systems*,
  33(6):6904–6914, Nov. 2018. DOI: 10.1109/TPWRS.2018.2849325.
* Singh, R., Pal, B. C. and Jabr, R. A., "Distribution system state estimation
  through Gaussian mixture model of the load as pseudo-measurement", *IET
  Generation, Transmission & Distribution*, 4(1):50–59, Jan. 2010.
  DOI: 10.1049/iet-gtd.2009.0167.
