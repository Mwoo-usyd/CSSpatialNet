# get_ainv

Function to calculate K matrices of the form \\(I\_{np} - P\_{k}\otimes
W)-1\\

## Usage

``` r
get_ainv(P_list, U_inv, d, V_inv, tUxV)
```

## Arguments

- P_list:

  List of cell-type specific diagonal matrices of spatial
  autocorrelation

- U_inv:

  Inverse of U, which is an output of SVD(weight matrix)

- d:

  An output of SVD(weight matrix)

- V_inv:

  Inverse of V, which is an output of SVD(weight matrix)

- tUxV:

  transpose of U times V, where U and V are outputs of SVD(weight
  matrix)

## Value

List of K matrices of the form \\(I\_{np} - P\_{k} \otimes W)-1\\
