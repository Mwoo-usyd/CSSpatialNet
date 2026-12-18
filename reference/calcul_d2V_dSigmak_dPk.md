# calcul_d2V_dSigmak_dPk

Calculates second derivative of V (covariance matrix of vec(X)) with
respect to a spatial autocorrelation parameter and a gene variance or
covariance parameter (both belonging to the same cell type)

## Usage

``` r
calcul_d2V_dSigmak_dPk(Ainv_list, D_list, W, Ainv_D_list, D_Ainv_list)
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

- Ainv_D_list:

  List (length K) of each \\(I\_{np}-P\_{k}W)^{-1} \times D_k\\

- D_Ainv_list:

  List (length K) of each \\D_k \times (I\_{np}-P\_{k}W)^{-1}\\

## Value

List of second derivative matrices, each corresponding to a unique
combination of cell type, gene, and covariance matrix entry, where the
matrix is the second derivative of V with respect to the gene and the
covariance matrix entry within one cell type.
