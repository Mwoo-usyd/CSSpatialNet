# calcul_grad_P

Function to calculate the gradient of the log-likelihood with respect to
each spatial autocorrelation and cell-type-specific covariance matrix
parameter

## Usage

``` r
calcul_grad_P(
  P_list,
  Sigma_list,
  D_list,
  W,
  svd_obj,
  vec_X,
  Ainv_list = NULL,
  D_Ainv_list = NULL,
  Ainv_D_list = NULL,
  V = NULL
)
```

## Arguments

- P_list:

  List of cell-type specific diagonal matrices of spatial
  autocorrelation

- Sigma_list:

  List of cell-type-specific covariance matrices

- D_list:

  List of expanded proportions of length K. Each is a diagonal \\np
  \times np\\ matrix whose values are the k'th cell type proportions,
  repeated p times.

- W:

  Spatial weight matrix

- svd_obj:

  Output of performing SVD on the spatial weight matrix. Also includes
  slots for the inverses of U and V, as well as t(U) \* V.

- vec_X:

  Vectorised gene expression matrix

- Ainv_list:

  List of matrices of the form \\(I\_{n} - P\_{k,i} \otimes W)^{-1}\\
  where \\P\_{k,i}\\ is the spatial autocorrelation of the i'th gene in
  the k'th cell type

- D_Ainv_list:

  List (length K) of each \\D_k \times (I\_{np}-P\_{k}W)^{-1}\\

- Ainv_D_list:

  List (length K) of each \\(I\_{np}-P\_{k}W)^{-1} \times D_k\\

- V:

  Covariance matrix of vec(X)

## Value

List of gradients of the log-likelihood with respect to the (diagonal)
matrices of cell-type-specific spatial autocorrelation, and the
gene-gene covariance matrices
