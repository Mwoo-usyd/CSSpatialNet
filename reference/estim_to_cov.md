# estim_to_cov

Function to turn a vector of values (estimates or SEs), such as is
returned at each iteration of optim_procedure, into a more interpretable
list of matrices.

## Usage

``` r
estim_to_cov(long_estim, K, p)
```

## Arguments

- long_estim:

  Vector of values to be turned into an interpretable list of matrices

- K:

  Number of cell types

- p:

  Number of genes

## Value

List of length 2\*K, where the first K are the diagonal matrices of
spatial autocorrelation for each cell type, and the remaining K are the
gene-gene covariance matrices for each cell type.
