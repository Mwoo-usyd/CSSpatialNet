# calcul_dV_dSigmak

Function to calculate the derivative of V (covariance matrix of vec(X))
with respect to each parameter in the covariance matrix of each cell
type's gene expression matrix.

## Usage

``` r
calcul_dV_dSigmak(Ainv_list, D_list, n, Ainv_D_list, D_Ainv_list)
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

- n:

  Sample size

- Ainv_D_list:

  List (length K) of each \\(I\_{np}-P\_{k}W)^{-1} \times D_k\\

- D_Ainv_list:

  List (length K) of each \\D_k \times (I\_{np}-P\_{k}W)^{-1}\\

## Value

List of matrices, each corresponding to the derivative of V with respect
to a gene-gene covariance matrix parameter
