# calcul_dl_dVinv

Function to calculate the derivative of the log-likelihood with respect
to the inverse of the covariance matrix of vec(X)

## Usage

``` r
calcul_dl_dVinv(vec_X, V)
```

## Arguments

- vec_X:

  vectorised gene expression matrix

- V:

  (possible) covariance matrix of vec(X)

## Value

Matrix of derivative of log-likelihood with respect to V-inverse
