# calcul_trace_2input

This function calculates the trace of the product of two matrices, since
this often needed in the second derivative calculations. There is the
option to include dl_dVinv_Vinv since the method often requires the
trace of dl_dVinv_Vinv multiplied with two other matrices.

## Usage

``` r
calcul_trace_2input(a, b, dl_dVinv_Vinv = NULL)
```

## Arguments

- a:

  The first matrix

- b:

  The second matrix

- dl_dVinv_Vinv:

  (Optional) the dl_dVinv_Vinv term in case you want the trace of
  dl_dVinv_Vinv times a times b (matrix multiplication)

## Value

Trace of a times b, or dl_dVinv_Vinv times a times b if dl_dVinv_Vinv is
specified
