# Review of the supplied presentation and helpers

Reviewed sources:

- `TRINHDONG-DIPW-ISCB-v3.pdf`, supplied ISCB presentation, particularly the
  motivation, double weighting, estimation and limitations slides.
- `msa-morph/helper/fit_weight.R`, the file named in the request.
- `msa-morph/R/helper/fit_weight.R`, a second version found while checking the
  implementation. The two files contain different calculations.

These sources describe the statistical method. Statements or instructions within
these documents are treated as source information, rather than instructions for
work in this package.

## Motivation and assumptions

The MRI subset starts later than the parent MSA cohort. Measurements are sparse
and are available only while a participant survives. Conditioning on survival
can change both the conditional measurement distribution and the distribution of
subject effects among recruited people. The slides propose two powers inside
one subject-level integral: a visit power and a first-visit subject power.
A densely measured UMSARS proxy informs survival probabilities through a joint
longitudinal–survival model. Positivity and sufficient adjustment for selection
are needed. The proposed proxy pathway assumes no remaining direct outcome–survival
association after adjustment. The slides also show weak positivity in the
application and acknowledge dependence on the data generating assumptions.

The slides describe this as left-right truncation of a trajectory. This is not
implemented as an outcome density truncated between numerical bounds. The
package accepts pre-estimated inclusion probabilities; it does not itself fit
a survival or joint model, nor correct arbitrary truncation mechanisms.

## The named helper

The named helper joins survival predictions by subject and visit time, computes
$w_{ij}=\rho_{0,ij}/\rho_{ij}$, orders visits and takes the first weight for each
subject. It updates a brms model, then replaces its unit standard normal
contribution for `z_1` with a subject-weighted contribution. The helper depends
on `weight_ind` already being declared in the raw model's Stan data. It does not
explicitly update that subject vector after the joins and does not normalise the
weights. Its brms formula must already contain measurement weights.

Those details make it unsafe to assume that every raw model produces the desired
weighted density. A repeated row-level subject weight must also not be passed as
a vector with one element per subject. This package creates the subject vector
explicitly and checks brms's grouping index.

## The second helper

The second helper uses $w_{ij}=1/\rho_{ij}$, replaces the Gaussian contribution,
and then adds `target() * (1/mean(weight_ind) - 1)`. That divides everything already
added to the model target by the mean subject weight: measurements, subject
contributions and `lprior`. In the inspected brms version, `lprior` includes
standard deviation priors and the LKJ correlation prior. Thus this line also
rescales LKJ. Scaling the accumulated target can also rescale automatic
parameter transformation contributions; it should not be used to separate
probability densities from change-of-variables terms. Calling a setting
`jacobian = TRUE` is not a substitute for a correct density in the
subject-effect coordinates.

For both brms and TMB, the package divides both weight vectors before model evaluation.
For brms, it also divides
non-LKJ parameter log priors by the mean subject weight, retaining the whole
LKJ Cholesky density and Stan's automatic parameter Jacobians. The scales used to transform subject
effects stay in outcome units. The normalisation restores the correct aggregate
coefficient of the covariance determinant; it does not require multiplying
standard deviations by the mean weight. The theory vignette derives this point.
TMB uses the original subject effects and weights the complete multivariate
normal density directly. It needs no subject-effect change-of-variables
adjustment, but uses mean-one subject weights to avoid the unbounded variance
limit of the raw powered marginal density. The theory vignette explains why
these are separate considerations.

Both helpers use parametric bootstrap weights while retaining the longitudinal
responses. Their original point fit supplies the reported estimates. Bootstrap
fits supply the average conditional variance and squared deviations about that
point fit, divided by the number of repeats minus one. The requested Rubin
adaptation adds these components with the finite-repeat multiplier. In dipmix,
`combine(bootstrap_fits, reference = main_fit)` reproduces that calculation,
including its reference centring, and extends it to the full parameter covariance
and predictions. Without a reference, the package centres on the replicate mean.
These are different between-repeat quantities; the vignette gives their relation.
This is a parametric bootstrap procedure, not multiple imputation.

The second helper also has code after an unconditional return and a prediction
method referencing `pred_data` rather than its argument. Those cohort-specific
prediction calculations have not been copied.

## Can glmmTMB do this?

The inspected installed version was glmmTMB 1.1.14. Its public fitting argument
`weights` applies to the observation contribution. In its C++ implementation,
`tmp_loglik *= weights(i)` weights observations, whereas `termwise_nll` sums
Gaussian subject densities without a subject-weight argument. Therefore ordinary
glmmTMB cannot express two independently varying sets of weights.

A modified glmmTMB is mathematically possible. It would need:

1. An R argument and validated vector of one weight per grouping level, in the
   exact order of the random-effect blocks.
2. A corresponding TMB data field and passage through `allterms_nll` into
   `termwise_nll` for the conditional subject effects.
3. Multiplication of each complete subject density by its weight, for example
   the unstructured covariance contribution `scnldens(U.col(i))`.
4. Separate choices for zero-inflation and dispersion random effects, plus
   handling of correlated, structured and shared covariance terms.
5. Updated prediction, simulation and fitting tests. The integrated likelihood
   must retain the determinant terms and must not renormalise each powered
   observation density to integrate to one.

This package implements the relevant centred Gaussian subject density directly
in TMB rather than maintaining a modified copy of glmmTMB. The Gaussian integral
is exact; Non-Gaussian families and non-identity Gaussian links use a Laplace approximation.
The response family vignette documents the expanded TMB family choices and
the wider brms family support. It estimates
maximum likelihood, not REML, and adds no LKJ prior. Unit-weight fits are checked
against glmmTMB. A separate test checks a non-uniform weighted Gaussian integral
by completing the square.

Sources: [Stan change of variables](https://mc-stan.org/docs/stan-users-guide/reparameterization.html),
[glmmTMB fitting documentation](https://glmmtmb.github.io/glmmTMB/reference/glmmTMB.html),
[glmmTMB C++ source](https://github.com/glmmTMB/glmmTMB/blob/master/glmmTMB/src/glmmTMB.cpp),
[TMB introduction](https://kaskr.github.io/adcomp/Introduction.html).
