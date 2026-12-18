# calculate_CIs

Function to calculate confidence intervals for each parameter in the
CSSpatialNet output, of a given confidence level.

## Usage

``` r
calculate_CIs(X, proportions, CSSpatialNet_output, conf_level = 0.95)
```

## Arguments

- X:

  Spot-level gene expression matrix, dimension \\n \times p\\, where n
  is the number of spots and p is the number of genes

- proportions:

  Matrix of cell type proportions within each spot. Each row represents
  one spot, and contains the proportions of that spot that is each cell
  type. Dimension \\n \times K\\, where K is the number of cell types

- CSSpatialNet_output:

  Output from CSSpatialNet function performed on the given X and
  proportions

- conf_level:

  Confidence level to be used when constructing the confidence
  intervals. Default is 0.95

## Value

Matrix of confidence intervals for each parameter. Each row represents
one parameter, and there are 7 columns, each as follows.

1.  Name of the cell type corresponding to that parameter

2.  Name of the gene (or pair of genes) corresponding to that parameter

3.  Parameter estimate from CSSpatialNet

4.  Standard error of parameter estimate from CSSpatialNet

5.  Parameter type, either spatial autocorrelation, variance, or
    covariance

6.  Lower bound of confidence interval

7.  Upper bound of confidence interval

## Examples

``` r
data(SimulatedData)
CSSpatialNet_output <- CSSpatialNet(X = X,
  W = weights,
  proportions = props_mat)
CIs_dataframe <- calculate_CIs(X = X,
  proportions = props_mat,
  CSSpatialNet_output = CSSpatialNet_output)
```
