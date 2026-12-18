# calcul_d2V_dPk_dPk

Calculates second derivative of V (covariance matrix of vec(X)) with
respect to two spatial autocorrelation parameters.

## Usage

``` r
calcul_d2V_dPk_dPk(Ainv_list, D_Ainv_list, Ainv_D_list, W, Sigma_list)
```

## Arguments

- Ainv_list:

  List of matrices of the form \\(I\_{n} - P\_{k,i} \otimes W)^{-1}\\
  where \\P\_{k,i}\\ is the spatial autocorrelation of the i'th gene in
  the k'th cell type

- D_Ainv_list:

  List (length K) of each \\D_k \times (I\_{np}-P\_{k}W)^{-1}\\

- Ainv_D_list:

  List (length K) of each \\(I\_{np}-P\_{k}W)^{-1} \times D_k\\

- W:

  Spatial weight matrix

- Sigma_list:

  List of cell-type-specific covariance matrices

## Value

List of second derivative matrices, each corresponding to a unique
combination of cell type, gene 1, and gene 2, where the matrix is the
second derivative of V with respect to genes 1 and two in that cell
type.
