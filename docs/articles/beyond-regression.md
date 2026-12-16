# Beyond Simple Regression

The vignette [Least Squares by
Springs](https://friendly.github.io/ggsprings/articles/least-squares.md)
shows how a system of springs coming to rest solves least squares
problems: the mean, the bivariate centroid and simple linear regression.
At equilibrium the springs’ forces balance, \\\sum_i e_i = 0\\, and so
do their torques, \\\sum_i x_i e_i = 0\\; these are the normal
equations. This vignette carries the idea further: springs to the fitted
values from any smoother, springs of different stiffness for weighted
least squares, and springs perpendicular to the rod for principal
components.

## Residual springs from any smoother

In the regression example for the `anscombe` data in [Least Squares by
Springs](https://friendly.github.io/ggsprings/articles/least-squares.html#example),
we had to fit the same model that
[`geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html)
draws, add the fitted values to the dataset and use them as `yend` in
[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md).
That is inconvenient.
[`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md),
adapted from the [ggsmoothfit
repo](https://github.com/EvaMaeRey/ggsmoothfit/), does this for you: it
uses the same `method` and `formula` as
[`geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html)
and draws springs from each observation to its fitted value.

``` r
ggplot(anscombe, aes(x = x1, y = y1)) +
  geom_point(size = 4, color = "red") +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
  geom_residual_springs(method = lm, formula = y ~ x, color = "blue")
```

![Scatterplot of y1 against x1 for the first Anscombe data set, with the
blue least squares line. Thin blue vertical springs, drawn by
geom_residual_springs(), join each red point to the line; their lengths
are the residuals, longest at x1 = 7, 12 and
13.](beyond-regression_files/figure-html/residual-springs-1.png)

Another way to simplify spring plots for models that you fit yourself is
to use
[`broom::augment()`](https://generics.r-lib.org/reference/augment.html)
for a fitted model to get the data.frame containing all necessary
information.

``` r
ans_mod <- lm(y1 ~ x1, data = anscombe)
ans_aug <- broom::augment(ans_mod)
ans_aug
```

    ## # A tibble: 11 × 8
    ##       y1    x1 .fitted  .resid   .hat .sigma   .cooksd .std.resid
    ##    <dbl> <dbl>   <dbl>   <dbl>  <dbl>  <dbl>     <dbl>      <dbl>
    ##  1  8.04    10    8.00  0.0390 0.100    1.31 0.0000614     0.0332
    ##  2  6.95     8    7.00 -0.0508 0.1      1.31 0.000104     -0.0433
    ##  3  7.58    13    9.50 -1.92   0.236    1.06 0.489        -1.78  
    ##  4  8.81     9    7.50  1.31   0.0909   1.22 0.0616        1.11  
    ##  5  8.33    11    8.50 -0.171  0.127    1.31 0.00160      -0.148 
    ##  6  9.96    14   10.0  -0.0414 0.318    1.31 0.000383     -0.0405
    ##  7  7.24     6    6.00  1.24   0.173    1.22 0.127         1.10  
    ##  8  4.26     4    5.00 -0.740  0.318    1.27 0.123        -0.725 
    ##  9 10.8     12    9.00  1.84   0.173    1.10 0.279         1.63  
    ## 10  4.82     7    6.50 -1.68   0.127    1.15 0.154        -1.45  
    ## 11  5.68     5    5.50  0.179  0.236    1.31 0.00427       0.166

Then, the anscombe example can be re-created as follows:

``` r
ggplot(ans_aug) +
  aes(x = x1, y = y1) +
  geom_point(size = 4, color = "red") +
  geom_smooth(method = lm, formula = y~x,
              se = FALSE,
              linewidth = 1.4) +
  geom_spring(
            aes(xend = x1, yend = .fitted),
            color = "blue",
            linewidth = 1)
```

![The same plot made from broom::augment(): the red points of y1 against
x1, the least squares line, and a thicker blue vertical spring from each
point to its fitted value. It looks the same as the plot from
geom_residual_springs().](beyond-regression_files/figure-html/anscombe3-1.png)

### Smoothing methods & families

It is also important to be able to construct spring plots for *any model
method* that can be represented by
`geom_smooth(method = AA, formula = y ~ BB)`, where:

- `method` can be: `lm`, `glm`, `loess` or nearly any other fitting
  function, such as [`MASS::rlm`](https://rdrr.io/pkg/MASS/man/rlm.html)
  for robust fits or
  [`mgcv::gam`](https://rdrr.io/pkg/mgcv/man/gam.html) for generalized
  additive models; a `weight` aesthetic supplies case weights to the fit
  (see [Weighted least squares](#weighted-least-squares) below).

- `formula` can be any model formula involving only `y` and `x`, such as
  `y ~ x` or `y ~ poly(x, 2)` or even `y ~ splines::ns(x, df =)`

For example Gaines and Palfrey (1932) actually constructed the machine
shown in the figure [1](#fig:Gaines-fig1) for fitting the relation \\y =
A \\ e^{-k x}\\ This solved a practical agricultural problem:

> Breeders of dairy cattle are accumulating a large body of yearly
> records of production based on the milk yield and fat test of
> individual cows by calendar months. The problem is to measure the rate
> of milk secretion for each cow by fitting the data of the first
> *eleven* full months of lactation with the equation \\y = A \\ e^{-k
> x}\\, in which \\y\\ is milk-energy yield per day, and \\x\\ is time
> in months with origin at one month after calving.

![A mechanical spring-driven curve fitting
machine,](figures/Gaines-fig1.png)

Figure 1: A mechanical spring-driven curve fitting machine,

For this figure, they say, “When the eleven stops, representing the
observed y’s, are set the machine immediately indicates the fitted \\A\\
and \\k\\ constants”.

## Weighted least squares

Newcomb’s rod was attracted to each point “with a force proportional to
the weight of the corresponding observation” (see [Early
history](https://friendly.github.io/ggsprings/articles/least-squares.html#early-history)).
In spring terms, observation \\i\\ gets its own spring constant, \\k_i =
w_i\\. A stiff spring (large \\w_i\\) is costly to stretch, so the rod
comes to rest closer to that point. The potential energy of the system
is now \\ P = \frac12 \sum_i w_i \\ e_i^2 \\ , \\ and the force and
torque balances, \\\sum_i e_i = 0\\ and \\\sum_i x_i e_i = 0\\, become
\\\sum_i w_i e_i = 0\\ and \\\sum_i w_i x_i e_i = 0\\. With \\\mathbf{W}
= \text{diag}(w_i)\\, these are the weighted normal equations,
\\\mathbf{X}^\top \mathbf{W} \mathbf{X} \mathbf{b} = \mathbf{X}^\top
\mathbf{W} \mathbf{y}\\, so \\ \widehat{\mathbf{b}} = (\mathbf{X}^\top
\mathbf{W} \mathbf{X})^{-1} \\ \mathbf{X}^\top \mathbf{W} \mathbf{y} \\
. \\

The usual reason to weight is that some observations are more reliable
than others. When the residual variance is not constant, the optimal
weights are \\w_i = 1 / \sigma^2_i\\. The data below are generated from
the line \\y = 1 + x\\, with a standard deviation that increases with
\\x\\, \\\sigma_i \propto x_i\\, so the weights are \\w_i \propto 1 /
x_i^2\\, scaled here to have a mean of 1.

``` r
set.seed(8)
wls <- data.frame(x = seq(1, 5, length.out = 20))
wls$y <- 1 + 1 * wls$x + rnorm(20, sd = 0.4 * wls$x)
wls$w <- 1 / wls$x^2
wls$w <- wls$w / mean(wls$w)
```

In `ggsprings`, the `weight` aesthetic does two things. In
[`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
(and
[`geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html)),
it is passed to the fitting function as case weights. In
[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md),
it is the stiffness of each spring. As with a real spring, a stiffer
spring is drawn with fewer coils (`coils / weight`) and thicker
(`linewidth * sqrt(weight)`). The number of coils is capped at
`5 * coils`, so all weights below 0.2 get the same number of coils.

``` r
ggplot(wls, aes(x = x, y = y, weight = w)) +
  geom_smooth(aes(weight = NULL, linetype = "unweighted"),
              method = lm, formula = y ~ x, se = FALSE, color = "grey50") +
  geom_smooth(aes(linetype = "weighted"),
              method = lm, formula = y ~ x, se = FALSE, color = "black") +
  geom_residual_springs(method = lm, formula = y ~ x, color = "blue", coils = 6) +
  geom_point(size = 3, color = "red") +
  scale_linetype_manual(values = c(unweighted = "dashed", weighted = "solid"),
                        name = "fit") +
  theme(legend.position = "inside", legend.position.inside = c(0.15, 0.85))
```

![Weighted least squares by springs. The weights decrease with \$x\$:
springs at the left are stiff (thick, few coils) and those at the right
are lax. The weighted fit (solid) follows the precise observations at
the left more closely than the unweighted fit
(dashed).](beyond-regression_files/figure-html/wls-springs-1.png)

Figure 2: Weighted least squares by springs. The weights decrease with
\\x\\: springs at the left are stiff (thick, few coils) and those at the
right are lax. The weighted fit (solid) follows the precise observations
at the left more closely than the unweighted fit (dashed).

The weighted fit is the same as from
[`lm()`](https://rdrr.io/r/stats/lm.html) with `weights`. Here it is
much closer to the true line, \\y = 1 + x\\, because it discounts the
noisy observations at large \\x\\:

``` r
rbind(unweighted = coef(lm(y ~ x, data = wls)),
      weighted   = coef(lm(y ~ x, data = wls, weights = w)))
```

    ##            (Intercept)      x
    ## unweighted      0.2029 1.2085
    ## weighted        1.0482 0.8997

With squares on the residuals instead of springs, a weighted residual is
drawn as a rectangle of area \\w_i e_i^2\\ (see [Weighted least squares:
rectangles](https://friendly.github.io/ggsprings/articles/least-squares-squares.html#weighted-least-squares-rectangles)
in “Least Squares by Squares”).

## Principal components

In least squares regression, the springs are constrained to be vertical,
because only the errors in \\y\\ count. If, instead, the springs are
attached **perpendicular** to the rod, and their feet are free to slide
along it, they measure the perpendicular distances \\d_i\\ of the points
to the line. The rod then comes to rest where the potential energy,
\\\frac{k}{2} \sum_i d_i^2\\, is a minimum. The line that minimizes the
sum of squared perpendicular distances is the first principal component,
the major axis of the [data
ellipse](https://friendly.github.io/ggsprings/articles/least-squares.html#the-data-ellipse-and-the-geometry-of-least-squares).

At equilibrium the rod must pass through the centroid, \\(\bar{x},
\bar{y})\\, where the forces of the springs balance. If the rod makes an
angle \\\theta\\ with the \\x\\ axis and \\p_i\\ is the position of the
foot of spring \\i\\ along it, the springs exert a torque \\k \sum_i d_i
\\ p_i\\ about the centroid. This is zero only when the rod lies along
one of the eigenvectors of the covariance matrix; the rod is stable
along the first and balanced only precariously along the second.

Figure [3](#fig:pca-springs-anim) shows the rod released at an angle far
from the first principal component. The code for this is in
[`examples/animate-pca.R`](https://github.com/friendly/ggsprings/blob/master/examples/animate-pca.R).
Comparing this with the [regression
animation](https://friendly.github.io/ggsprings/articles/least-squares.html#least-squares-regression)
in “Least Squares by Springs”, the only difference is the direction of
the springs: vertical springs give the regression line; perpendicular
springs give the principal axis. Squares drawn on the perpendicular
distances tilt with the line, and their total area is the same criterion
(see [Perpendicular
squares](https://friendly.github.io/ggsprings/articles/least-squares-squares.html#perpendicular-squares-principal-components)
in “Least Squares by Squares”).

![Principal components by springs, animated. The rod (black) pivots
about the centroid (white circle), pulled by springs perpendicular to
it, and settles on the first principal component
(dashed).](figures/pca-springs.gif)

Figure 3: Principal components by springs, animated. The rod (black)
pivots about the centroid (white circle), pulled by springs
perpendicular to it, and settles on the first principal component
(dashed).

## What next?

The article [Animating
Springs](https://friendly.github.io/ggsprings/articles/animating-springs.html)
shows how the animations are made, and uses a network of springs for
multidimensional scaling. [Springs to
Try](https://friendly.github.io/ggsprings/articles/springs-to-try.md)
describes more least squares problems with a spring picture (smoothing,
shrinkage, robust regression, ANOVA and surveying) for you to work out.

## References

Gaines, W. L., and J. R. Palfrey. 1932. “A Least-Squares Curve-Fitting
Machine, Using Springs.” *Science* 76 (1977): 472–74.
<http://www.jstor.org/stable/1658643>.
