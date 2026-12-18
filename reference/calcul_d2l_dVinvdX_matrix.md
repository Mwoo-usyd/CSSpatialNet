# calcul_d2l_dVinvdX_matrix

This functions calculates the second derivative of the log-likelihood
with respect to \\V^{-1}\\ (inverse of the covariance matrix of vec(X))
and each parameter.

## Usage

``` r
calcul_d2l_dVinvdX_matrix(Ainv_list, D_list, W, Sigma_list, V, dl_dVinv_Vinv)
```

## Arguments

- Ainv_list:

  List of matrices of the form \\(I\_{n} - P\_{k,i} \otimes W)^{-1}\\
  where \\P\_{k,i}\\ is the spatial autocorrelation of the i'th gene in
  the k'th cell type

- D_list:

  List of expanded proportions of length K. Each is a diagonal \\np
  \times np\\ matrix whose values are the k'th cell type proportions,
  repeated p times.

- W:

  Spatial weight matrix

- Sigma_list:

  List of cell-type-specific covariance matrices

- V:

  Covariance matrix of vec(X)

- dl_dVinv_Vinv:

  Derivative of log-likelihood with respect to \\V^{-1}\\, multiplied by
  \\V^{-1}\\

## Value

Matrix of partial second derivatives of log-likelihood with respect to
\\V^{-1}\\ and each parameter.
