# calcul_dV_dPk

Function to calculate the derivative of V (covariance matrix of vec(X))
with respect to each spatial autocorrelation parameter

## Usage

``` r
calcul_dV_dPk(Ainv_list, D_list, Sigma_list, W, D_Ainv_list, Ainv_D_list)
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

- Sigma_list:

  List of cell-type-specific covariance matrices

- W:

  Spatial weight matrix

- D_Ainv_list:

  List (length K) of each \\D_k \times (I\_{np}-P\_{k}W)^{-1}\\

- Ainv_D_list:

  List (length K) of each \\(I\_{np}-P\_{k}W)^{-1} \times D_k\\

## Value

List of matrices, each corresponding to the derivative of V with respect
to a spatial autocorrelation parameter
