# likelihood_from_estim

Function to calculate the log-likelihood of the observed data under the
covariance matrix created with current parameter values

## Usage

``` r
likelihood_from_estim(estim, svd_obj, D_list, vec_X)
```

## Arguments

- estim:

  Matrix of parameter estimates over all iterations as outputted by
  optim_procedure

- svd_obj:

  Output of performing SVD on the spatial weight matrix. Also includes
  slots for the inverses of U and V, as well as t(U) \* V.

## Value

Log-likelihood value of the observed data under the given parameters
