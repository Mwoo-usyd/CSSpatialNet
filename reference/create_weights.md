# create_weights

Function to create spatial weights from two-dimensional coordinates

## Usage

``` r
create_weights(coords, lattice_shape = "hexagon")
```

## Arguments

- coords:

  Matrix of spatial coordinates. Dimension \\n \times 2\\

- lattice_shape:

  String, either "hexagon" or "square", specifying if the spots are on a
  hexagonal grid or a square grid.

## Value

Spatial weight matrix of dimension n x n to be used for parameter
estimation.
