# CSSpatialNet

``` r

# Installation
# library(devtools)
# devtools::install_github("Mwoo-usyd/CSSpatialNet")

library(CSSpatialNet)
library(magrittr) # for %>% 
library(ggplot2) # for ggplot
library(vctrs) # for vec_rep_each
library(gtools) # for rdirichlet
library(emo) # for emo::ji

set.seed(2026)
```

## Introduction

CSSpatialNet is a method for estimation of cell-type-specific spatial
autocorrelations and gene covariances from spot-level spatial data. The
method works by fitting a spatially autoregressive model on each cell
type’s gene expression matrix, including a non-spatial multivariate
normal error term for the gene covariances. The spatial autocorrelations
and (non-spatial) gene covariances are estimated through maximum
likelihood estimation. The resulting parameter estimates can be used to
better understand gene-gene covariances in a way that accounts for the
spatial autocorrelation of genes in spatial biology. The method allows
for calculating the standard error of each parameter, which can be used
to construct confidence intervals or perform hypothesis tests.

### Method overview

1.  Set up model
2.  Maximum likelihood with ADAM optimiser for parameter estimation
3.  Standard errors calculated with Fisher information

CSSpatialNet begins with modelling the gene expression matrix for each
cell type with a spatial autoregressive model Specifically, for gene
expression matrix in cell type $`k`$ denoted $`X_k`$, we have
$`X_k = W \times X_k \times P_k + E_k`$, where: - $`W`$ is the
$`n \times n`$ spatial weight matrix (with 0 along the diagonal) -
$`P_k`$ is the $`p \times p`$ diagonal matrix of spatial
autocorrelations in cell type $`k`$ - $`E_k`$ is the non-spatial error
term, where $`E_k \sim N(0, \Sigma_k)`$ and $`\Sigma_k`$ is the
$`p \times p`$ non-spatial gene-gene covariance matrix within cell type
$`k`$

CSSpatialNet assumes the cell type proportions inside each spot to be
known (in a similar way to CSNet \[citation\]). This means we can write
the spot-level gene expression matrix as
$`X = \sum_{k=1}^K \pi_k \times X_k`$, where $`\pi_k`$ is the diagonal
matrix of the proportion of cell type $`k`$ inside each spot.

Using those expressions, we can then express $`X`$ as a function of
$`\pi_k`$ and $`W`$, which are both known, and $`P_k`$ and $`\Sigma_k`$,
which we aim to estimate. Since $`X`$ is normally distributed, the
log-likelihood can be written using the variables above, which
CSSpatialNet maximises to obtain maximum likelihood estimates for
$`P_k`$ and $`\Sigma_k`$.

CSSpatialNet also allows for computing the standard errors of the
parameters through the Fisher Information Matrix. This is also included
in this package.

### Vignette overview

## Data

### Simulated Data

For this vignette, we generate a small simulated dataset to demonstrate
CSSpatialNet’s capabilities. For this simulation, we will have
$`n = 100`$ points, $`p = 2`$ genes, and $`K = 2`$ cell types. $`P_k`$,
the spatial autocorrelation vector for cell type $`k`$ and $`\Sigma_k`$,
the gene-gene covariance matrix for cell type $`k`$, are constructed as
follows:

``` math
P_1 = (0,0.7), P_2 = (0.8,0.4)
```
``` math
\Sigma_1 = \begin{bmatrix}1.2 & 0.5 \\0.5 & 1\end{bmatrix},
\Sigma_2 = \begin{bmatrix}1.5 & 0 \\0 & 0.8\end{bmatrix}
```

The $`n = 100`$ points are equally spaced on a $`10 \times 10`$ grid.
The spatial weights, as by default, are constructed to be an adjacency
matrix where there is an edge between points that are adjacent or
diagonally opposite. The adjacency matrix is row normalised, made
symmetric, and then the largest eigenvalue is set to be 0. These are
needed for the estimation procedure to hold.

We then randomly generate each cell type’s gene expression matrix under
the correct model.

``` r

n <- 400
p <- 2
K <- 2
P1 <- diag(c(0, 0.7))
P2 <- diag(c(0.8, 0.4))

Sigma1 <- matrix(c(1.2,0.5,0.5,1), nrow = 2)
Sigma2 <- matrix(c(1.5,0,0,0.8), nrow = 2)

coords_df <- expand.grid(c(1:sqrt(n)), c(1:sqrt(n)))/sqrt(n)

# create spatial weight matrix
weights <- CSSpatialNet:::create_weights(coords = coords_df, lattice_shape = "square")

# Create covariance matrix of vec(X) for cell type 1
Ainv_ct1 <- solve(diag(n*p) - kronecker(P1, weights))
cov_mat_vecX_ct1 <- Ainv_ct1 %*% kronecker(Sigma1, diag(n)) %*% Ainv_ct1

# Create covariance matrix of vec(X) for cell type 2
Ainv_ct2 <- solve(diag(n*p) - kronecker(P2, weights))
cov_mat_vecX_ct2 <- Ainv_ct2 %*% kronecker(Sigma2, diag(n)) %*% Ainv_ct2

# create proportions
props_mat <- rdirichlet(n = n, alpha = rep(5, 2))

# create the per-cell-type and spot-level gene expression matrices
vecX_ct1 <- mvnfast::rmvn(n = 1,
                          mu = rep(0, n*p),
                          sigma = cov_mat_vecX_ct1)
X_ct1 <- matrix(vecX_ct1, nrow = n, ncol = p)
vecX_ct2 <- mvnfast::rmvn(n = 1,
                          mu = rep(0, n*p),
                          sigma = cov_mat_vecX_ct2)
X_ct2 <- matrix(vecX_ct2, nrow = n, ncol = p)
vecX <- vecX_ct1 * rep(props_mat[,1], p) +
  vecX_ct2 * rep(props_mat[,2], p)
X <- matrix(vecX, nrow = n, ncol = p)

# cov(X)
# CSNet::mom_ls(X = X, P = props_mat, weight_th = 0.01)
```

Below is displayed the expression of gene 1 within each cell type and in
the spot-level dataset. It is important to note that this gene has no
spatial autocorrelation in cell type 1, since $`P_1[1] = 0`$, which
corresponds to no clear pattern in the first facet. There is spatial
autocorrelation for cell type 2, since $`P_2[1] \neq 0`$, corresponding
to visible clumping in the middle facet. The spot-level expression has a
mild level of clumping in the right facet. CSSpatialNet attemps to
recover the spatial autocorrelation for each gene within each cell type,
while also estimating the gene-gene covariance matrices.

``` r

X_df <- data.frame(g1 = c(X_ct1[,1],X_ct2[,1],X[,1]),
                        g2 = c(X_ct1[,2],X_ct2[,2],X[,2]),
                        spatial1 = rep(coords_df$Var1, 3),
                        spatial2 = rep(coords_df$Var2, 3),
                        group = vec_rep_each(c("Cell type 1",
                                               "Cell type 2",
                                               "Spot"), n))

ggplot(X_df, aes(x = spatial1, y = spatial2, colour = g1)) +
  geom_point(size = 3) +
  scale_colour_viridis_c() +
  facet_wrap(vars(group)) +
  theme_classic() +
  theme(legend.position = "bottom") +
  labs(x = "Spatial 1",
       y = "Spatial 2",
       colour = "Gene 1") +
  ggtitle("Spot-level and within-cell-type expression of gene 1")
```

![](CSSpatialNet_files/figure-html/unnamed-chunk-4-1.png)

### Real data application

Real pseudo-spot-level spatial data application coming soon!

## CSSpatialNet for spatial autocorrelation and gene-gene covariance estimation

### CSSpatialNet computation

Below we run CSSpatialNet on the simulated data we created before, using
the `CSSpatialNet` function.

``` r

csspatialnet_out <- CSSpatialNet(X = X,
                                 proportions = props_mat,
                                 W = weights,
                                 print_every = 50)
```

    ## [1] 50
    ## [1] 100

Next we calculate confidence intervals for each parameter using the
`calculate_CIs` function. These can be straightforwardly interpreted to
analyse the input dataset.

``` r

CI_dataframe <- calculate_CIs(X = X, 
                              proportions = props_mat, 
                              CSSpatialNet_output = csspatialnet_out)
CI_dataframe
```

    ##      cell_type           gene       estim         SE              param_type
    ## 1  Cell type 1         Gene 1  0.38304440 0.17714218 Spatial autocorrelation
    ## 2  Cell type 1         Gene 2  0.68340186 0.06688912 Spatial autocorrelation
    ## 3  Cell type 2         Gene 1  0.79717360 0.04769691 Spatial autocorrelation
    ## 4  Cell type 2         Gene 2  0.43395116 0.15418847 Spatial autocorrelation
    ## 5  Cell type 1         Gene 1  0.98611079 0.16109406                Variance
    ## 6  Cell type 1 Gene 2, Gene 1  0.47484774 0.10921365              Covariance
    ## 7  Cell type 1         Gene 2  1.16042620 0.16281522                Variance
    ## 8  Cell type 2         Gene 1  1.74423723 0.24028553                Variance
    ## 9  Cell type 2 Gene 2, Gene 1 -0.02255039 0.09370797              Covariance
    ## 10 Cell type 2         Gene 2  0.79323323 0.13602459                Variance
    ##         lower     upper
    ## 1   0.0358521 0.7302367
    ## 2   0.5523016 0.8145021
    ## 3   0.7036894 0.8906578
    ## 4   0.1317473 0.7361550
    ## 5   0.6703722 1.3018493
    ## 6   0.2607929 0.6889026
    ## 7   0.8413142 1.4795382
    ## 8   1.2732862 2.2151882
    ## 9  -0.2062146 0.1611139
    ## 10  0.5266299 1.0598365

In this simulation setup, we can visually check if the resulting
confidence intervals contain the true values we set originally. In this
result, it is only for the first parameter, which corresponds to the
spatial autocorrelation of gene 1 in cell type 1, that the estimated
confidence interval of $`(-0.049, 0.692)`$ does not contain the true
value of $`0`$ in this case.

### Case study

Coming soon `emo::ji("sunglasses")`
