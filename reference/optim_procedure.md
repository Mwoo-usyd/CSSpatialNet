# optim_procedure

Function to perform the optimisation procedure to obtain the best
parameter estimates.

## Usage

``` r
optim_procedure(
  W,
  svd_obj,
  vec_X,
  tol,
  max_iter,
  print_every,
  D_list,
  alpha = 0.01,
  beta1 = 0.9,
  beta2 = 0.999,
  epsilon = 1e-08
)
```

## Arguments

- W:

  Spatial weight matrix

- svd_obj:

  Output of performing SVD on the spatial weight matrix. Also includes
  slots for the inverses of U and V, as well as t(U) \* V.

- vec_X:

  Vectorised gene expression matrix

- tol:

  Tolerance level for optimisation procedure. Optimisation steps when
  absolute relative change in all parameters and log-likelihood from one
  iteration to the next is within tol

- max_iter:

  Maximum number of iterations in optimisation procedure. Once this is
  reached, the last estimates are returned, even if the absolute
  relative changes of the parameters are not within tol

- print_every:

  Frequency of printing estimation procedure progress

- D_list:

  List of expanded proportions of length K. Each is a diagonal \\np
  \times np\\ matrix whose values are the k'th cell type proportions,
  repeated p times.

- alpha:

  Alpha value in ADAM optimisation method

- beta1:

  Beta1 value in ADAM optimisation method

- beta2:

  Beta2 value in ADAM optimisation method

- epsilon:

  Epsilon value in ADAM optimisation method

## Value

Matrix of estimates at each iteration. Each row is one iteration, each
column is one parameter
