# get_trace_d2V_dA_dB

Function to generate the component of the second derivative of the
log-likelihood that is only non-zero if the two parameters are of the
same cell type.

## Usage

``` r
get_trace_d2V_dA_dB(
  a,
  b,
  p,
  K,
  d2V_dPk_dPk_list,
  d2V_dSigmak_dPk_list,
  Vinv_dl_dVinv_Vinv,
  all_cell_types
)
```

## Arguments

- a:

  Index of first parameter

- b:

  Index of second parameter

- p:

  number of genes

- K:

  number of cell types

- d2V_dPk_dPk_list:

  List of second derivatives of V (covariance matrix of vec(X)) with
  respect to two spatial autocorrelation parameters

- d2V_dSigmak_dPk_list:

  List of second derivatives of V (covariance matrix of vec(X)) with
  respect to one spatial autocorrelation parameter and one gene variance
  or covariance parameter

- Vinv_dl_dVinv_Vinv:

  \\V^{-1} \times\\ derivative of log-likelihood with respect to
  \\V^{-1} \times V^{-1}\\

- all_cell_types:

  vector of cell types (labelled 1 to K) for each parameter

## Value

Matrix of parts of second derivative of V that are non-zero only if the
two parameters are of the same cell type
