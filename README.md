# mvf.susie.alpha

R package implementing the multiple and multivariate functional Sum of Single Effect methods.

Functional outcomes now default to `residual_noise = "per_coefficient"`:
each wavelet coefficient has its own independently estimated residual variance.
This uses posterior expected residual sums of squares, including uncertainty
in effects and SNP assignments, as in the coefficient-noise implementation of
`fsusieR` on `dev_pf`. Install that updated `fsusieR` checkout before using this
development version. Interpolation-induced correlations are still ignored.

```r
fit <- multfsusie(Y, X, residual_noise = "per_coefficient")
fit$sigma2$sd_f[[1]]  # variances for the first functional modality
```

Use `residual_noise = "constant"` for the previous scalar-per-modality model.
Calls supplying `residual_variance` without `residual_noise` retain that previous
model. With explicit coefficient noise, a fixed modality variance is applied to
all its coefficients. Univariate outcomes always have one variance per trait.
Resumed fits inherit their original noise model.

## Quick Start

Install and load the package:

```R
# install.packages("remotes")
remotes::install_github("william-denault/mvf.susie.alpha")
```

If this doesn't work, try to install the package instead by
downloading the git repository, and installing from the repository on
your computer (this is assuming that your R working directory is a
directory containing the git repository):

```R
remotes::install_local("mvf.susie.alpha")
```



 David A Knowles

Associate Professor of Computer Science; Interdisciplinary Appointee in Systems Biology; Core Faculty Member, New York Genome Center 
