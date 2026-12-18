# calcul_V_P

Function to calculate the covariance of vec(X), which is the vectorised
spot-level gene expression data, given some parameters and proportions.

## Usage

``` r
calcul_V_P(Ainv_list, Sigma_list, D_list)
```

## Arguments

- Ainv_list:

  List of matrices of the form \\(I\_{n} - P\_{k,i} \otimes W)^{-1}\\
  where \\P\_{k,i}\\ is the spatial autocorrelation of the i'th gene in
  the k'th cell type

- Sigma_list:

  List of cell-type-specific covariance matrices

- D_list:

  List of expanded proportions of length K. Each is a diagonal \\np
  \times np\\ matrix whose values are the k'th cell type proportions,
  repeated p times.

## Value

Covariance matrix of vectorised spot-level gene expression matrix using
the input parameters. Dimension \\np \times np\\
