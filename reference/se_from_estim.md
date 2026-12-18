# se_from_estim

Function to calculate the standard errors of each parameter through the
Fisher Information matrix.

## Usage

``` r
se_from_estim(estim, vec_X, svd_obj, D_list, W)
```

## Arguments

- estim:

  Matrix of parameter estimates at each iteration, as returned by
  optim_procedure

- vec_X:

  Vectorised spot-level gene expression matrix

- svd_obj:

  Output of performing SVD on the spatial weight matrix. Also includes
  slots for the inverses of U and V, as well as t(U) \* V.

- D_list:

  List of expanded proportions of length K. Each is a diagonal \\np
  \times np\\ matrix whose values are the k'th cell type proportions,
  repeated p times.

- W:

  Spatial weight matrix

## Value

Vector of standard errors for each parameter
