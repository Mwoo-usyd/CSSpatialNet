# CSSpatialNet

Description of function

## Usage

``` r
CSSpatialNet(
  X,
  coords,
  W = NULL,
  proportions,
  tol = 0.01,
  max_iter = 1000,
  print_every = 200,
  alpha = 0.01,
  beta1 = 0.9,
  beta2 = 0.999,
  epsilon = 1e-08,
  lattice_shape = "hexagon"
)
```

## Arguments

- X:

  Spot-level gene expression matrix, dimension \\n \times p\\, where n
  is the number of spots and p is the number of genes

- coords:

  Spot-level spatial coordinates matrix, dimension \\n \times 2\\

- W:

  Spatial weight matrix. If it is provided, it is used in the
  optimisation procedure. If not, it is generated with the inputs coords
  and lattice_shape

- proportions:

  Matrix of cell type proportions within each spot. Each row represents
  one spot, and contains the proportions of that spot that is each cell
  type. Dimension \\n \times K\\, where K is the number of cell types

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

- alpha:

  Alpha value in ADAM optimisation method

- beta1:

  Beta1 value in ADAM optimisation method

- beta2:

  Beta2 value in ADAM optimisation method

- epsilon:

  Epsilon value in ADAM optimisation method

- lattice_shape:

  String, either "hexagon" or "square", specifying if the spots are on a
  hexagonal grid or a square grid.

## Value

List of two lists, where the first list is titled estims and the second
list is titled SEs. The estims entry is a list of matrices of length
2*K, where the first K matrices are the estimated cell-type-specific
diagonal matrices of spatial autocorrelation, and the last K matrices
are the estimated cell-type-specific gene-gene covariance matrices. The
SEs slot contains a list of 2*K matrices as well, where each entry
represents the standard error of that parameter. The structure is the
same as the matrices in the estims slot.

## Examples

``` r
data(SimulatedData)
CSSpatialNet_output <- CSSpatialNet(X = X,
  W = weights,
  proportions = props_mat)
```
