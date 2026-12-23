
<!-- README.md is generated from README.Rmd. Please edit that file -->
<!-- badges: start -->

[![R-CMD-check](https://github.com/friendly/ggsprings/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/friendly/ggsprings/actions/workflows/R-CMD-check.yaml)
[![R-universe](https://friendly.r-universe.dev/badges/ggsprings)](https://friendly.r-universe.dev/ggsprings)
[![Last
Commit](https://img.shields.io/github/last-commit/friendly/ggsprings)](https://github.com/friendly/ggsprings)
[![Docs](https://img.shields.io/badge/pkgdown%20site-blue)](https://friendly.github.io/ggsprings/)
<!-- badges: end -->

# ggsprings <img src="man/figures/logo.png" align="right" height="138" alt="ggsprings hex logo" />

<!-- explicit version number now dynamic -->

Version 0.6.0; documentation built for `pkgdown` 2026-12-23

`ggsprings` is a `ggplot2` extension that draws springs, instead of
straight lines, between pairs of points. Aside from possible artistic
use, the main impetus for this is to illustrate statistical ideas by
their physical analogs: least squares problems such as the sample mean,
the multivariate centroid, linear and non-linear regression and
principal components analysis are all “solved” by a system of springs
coming to rest.

> *Just connect your observations to what you want to estimate with
> springs, and bingo!, let the springs give the answer.*
>
> — Gina Reynolds

<img src="vignettes/figures/least-squares-springs.gif" alt="Animation of a rod pulled by springs attached to data points; it swings and settles on the least squares regression line." width="60%" style="display: block; margin: auto;" />

## Goals

The initial goal of the package was to make this idea into something
concrete you can play with, use for your own examples and perhaps
extend. The initial idea and code came from the springs case study in
[ggplot2: Elegant Graphics for Data Analysis (3e), Ch.
21](https://ggplot2-book.org/ext-springs). But actually making that work
took many iterations:

- **the physics had to work**: How to characterize a spring, with it’s
  properties of length, stiffness, and the forces it exerts, in a
  graphic analog of a physical system.

- **the ggplot implementation had to work**: What appeared in the ggplot
  case study was just a basic sketch, suggesting `stat_spring()`,
  `geom_spring()` and some infrastructure to show how something like
  this could be done in `ggplot2`. But, the devil is always in the
  details, and the most work in this release was how to make that work
  with grouping and faceting by factors, and their legends.

- **Animate This!**: A further challenge was how to use this to make
  animated graphics, which was the thought I had that motivated making
  this into a package. The vignette, [Least squares by
  springs](https://friendly.github.io/ggsprings/articles/least-squares.html),
  now has two animations. Both are small simulations of the physics,
  drawn with `geom_spring()` and animated with `gganimate`. In the first
  (shown at the top), a rod is released from the wrong position and
  settles where the forces and torques of the springs balance: the least
  squares regression line. In the second, the springs are perpendicular
  to the rod, which then settles on the first principal component. The
  only difference between the two is the direction of the springs. The
  [Inspiration](#inspiration) section below describes the plots and
  animation that got this started.

## Going further

The first version of `ggsprings` only drew springs. Since then, I’ve
begun to explore other uses of physical springs to solve least squares
problems. That gave rise to a new class of functions to simulate a
network, represented by masses joined by springs, which could settle at
equilibrium at a balanced state, and represent a force-directed graph
layout. Several new vignettes flesh out these ideas.

Strings with hanging weights (`geom_strings()`) do the same for least
absolute deviations and quantile regression. Once that was done, a new
`geom_squares()` was easy to do, showing visualizations of least squares
represented by the areas of squares attached to the points, where their
total area is the least squares criterion $RSS = \Sigma e_i^2$. With
this extended framework, it became possible to render these other
processes in animated graphics.

## Installation

Install the released version from CRAN (once it has been accepted there)
with:

``` r
install.packages("ggsprings")
```

or the development version from
[R-universe](https://friendly.r-universe.dev/ggsprings) with:

``` r
install.packages("ggsprings",
                 repos = c("https://friendly.r-universe.dev", "https://cloud.r-project.org"))
```

or from GitHub with:

``` r
remotes::install_github("friendly/ggsprings")
```

## Least squares by springs

A leading example is to illustrate how least squares regression is
“solved” by connecting data points to a rod, where the springs are
constrained to be vertical. The mathematics behind this are
well-described in this [Math Stackexchange
post](https://math.stackexchange.com/questions/2369673/proving-linear-regression-by-using-physical-springs-model),
where the least squares estimates of intercept and slope are shown to be
the equilibrium position that minimizes the sum of forces and torques
exerted by the springs.

By Hooke’s law, a spring stretched a distance $x$ exerts a force
proportional to $x$ and stores potential energy proportional to $x^2$.
The system comes to rest where the total potential energy, the sum of
squared residuals, is a minimum.

<img src="man/figures/README-fig-potential-1.png" alt="Potential energy of a spring as a quadratic function of its extension, with the force given by the negative slope of the tangent line." width="50%" style="display: block; margin: auto;" />

If the springs are allowed to be free, rather than vertical, the
physical solution is the major axis of a principal components analysis.

## Examples

``` r
library(ggplot2)
library(ggsprings)
theme_set(theme_bw(base_size = 14))
```

### The mean

The sample mean is the point where springs attached to each observation
come to rest. Each spring has the same number of coils, so a spring is
drawn more stretched the further its observation is from the mean: the
picture shows the tension in each spring directly.

``` r
set.seed(1234)
N <- 10
df <- data.frame(x = runif(N, 1, 10), y = 1:N)
xbar <- mean(df$x)

ggplot(df, aes(x, y)) +
  geom_vline(xintercept = xbar, linewidth = 2) +
  geom_spring(aes(xend = xbar, yend = y), color = "blue", diameter = 4, linewidth = 0.6) +
  geom_point(size = 4, color = "red") +
  scale_y_continuous(breaks = 1:N) +
  labs(x = "Value (x)", y = "Observation")
```

<img src="man/figures/README-mean-1.png" alt="Ten points connected by horizontal springs to a vertical rod at their mean."  />

### The bivariate centroid

For points in two dimensions, the centroid $(\bar{x}, \bar{y})$ is where
a free point attached by springs to all the observations comes to rest.

``` r
set.seed(1234)
df <- data.frame(x = runif(N, 1, 10), y = runif(N, 1, 10))
xbar <- mean(df$x)
ybar <- mean(df$y)

ggplot(df, aes(x, y)) +
  geom_spring(aes(xend = xbar, yend = ybar), color = "blue", linewidth = 0.6) +
  geom_point(size = 4, color = "red") +
  annotate("point", x = xbar, y = ybar, size = 6, shape = 15) +
  coord_equal()
```

<img src="man/figures/README-centroid-1.png" alt="Ten points connected by springs to their centroid, shown as a black square."  />

### Regression: residual springs

`geom_residual_springs()` fits the same model as `geom_smooth()` and
draws a spring from each observation to its fitted value. Any `method`
and `formula` that `geom_smooth()` accepts can be used.

``` r
ggplot(mtcars, aes(wt, mpg)) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
  geom_residual_springs(method = lm, formula = y ~ x) +
  geom_point(size = 2)
```

<img src="man/figures/README-residuals-1.png" alt="Scatterplot of mpg against weight with a regression line; each point is connected to the line by a vertical spring."  />

Fits are computed separately for each group (or facet panel), as with
`geom_smooth()`, and the springs look the same whatever the scales of
`x` and `y`:

``` r
ggplot(mtcars, aes(wt, mpg, color = factor(cyl))) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
  geom_residual_springs(method = lm, formula = y ~ x) +
  geom_point(size = 2) +
  labs(color = "Cylinders")
```

<img src="man/figures/README-groups-1.png" alt="Separate regression lines and residual springs for cars with 4, 6 and 8 cylinders."  />

A `weight` aesthetic is used as case weights in the fit and as the
stiffness of each spring, so weighted least squares can be shown too. As
with a real spring, a stiffer spring has fewer coils, and it is drawn
thicker. Here two observations (red) have weight 5. They pull the
weighted fit (solid) toward them, away from the unweighted fit (dashed),
so their residuals are small: short, stiff springs.

``` r
set.seed(3)
d <- data.frame(x = 1:10, w = c(1, 1, 1, 5, 1, 1, 5, 1, 1, 1))
d$y <- 2 + 0.8 * d$x + rnorm(10, sd = 1.2) + ifelse(d$w == 5, 2.2, 0)

ggplot(d, aes(x, y, weight = w)) +
  geom_smooth(aes(weight = NULL, linetype = "unweighted"),
              method = lm, formula = y ~ x, se = FALSE, color = "grey50") +
  geom_smooth(aes(linetype = "weighted"), method = lm, formula = y ~ x, se = FALSE) +
  geom_residual_springs(aes(color = after_stat(factor(weight))),
                        method = lm, formula = y ~ x, coils = 6, diameter = 3.5) +
  geom_point(aes(color = factor(w)), size = 3) +
  scale_color_manual(values = c("1" = "#4A90D9", "5" = "#D9534F"), name = "weight") +
  scale_linetype_manual(values = c(unweighted = "dashed", weighted = "solid"), name = "fit")
```

<img src="man/figures/README-weights-1.png" alt="Weighted and unweighted regression lines; two heavily weighted points, in red, are attached by short, thick springs with few coils and pull the weighted line toward them."  />

## Spring aesthetics

Besides the usual `color`, `linewidth`, `linetype` and `alpha`,
`geom_spring()` understands:

- `diameter`: the diameter of the coils, in mm (default 3);
- `coils`: the number of coils in each spring (default 10);
- `weight`: the stiffness of each spring (default 1); the line width is
  scaled by `sqrt(weight)`.

Every spring has the same number of coils, so a short spring is drawn
with its coils close together and a long one is stretched out:

``` r
df <- data.frame(x = 0, y = 1:5, xend = c(1, 2.5, 4, 6.5, 10))

ggplot(df, aes(x, y, xend = xend, yend = y)) +
  geom_spring(diameter = 5, linewidth = 0.625) +
  labs(x = "length", y = NULL)
```

<img src="man/figures/README-aesthetics-1.png" alt="Five horizontal zigzag springs with 10 coils each and lengths from 1 to 10; the coils of the short springs are close together, those of the long springs spread out."  />

The `shape` argument changes how springs are drawn: `"zigzag"` (the
default), `"wave"`, or `"coil"`, with round coils that open into a wave
as the spring is stretched. Here are a short and a long spring in each
shape:

``` r
shapes <- c("zigzag", "wave", "coil")
df <- data.frame(shape = rep(shapes, each = 2),
                 y = rep(3:1, each = 2) + c(0.15, -0.15),
                 x = 0, xend = c(3, 9))

p <- ggplot(df, aes(x, y, xend = xend, yend = y)) +
  scale_y_continuous(breaks = 3:1, labels = shapes, limits = c(0.6, 3.4)) +
  labs(x = "length", y = "shape")
for (s in shapes) {
  p <- p + geom_spring(data = df[df$shape == s, ], shape = s, diameter = 4, linewidth = 0.625)
}
p
```

<img src="man/figures/README-shapes-1.png" alt="A short and a long spring drawn in each of the three shapes: zigzag, wave and coil."  />

## Strings: least absolute deviations

A spring pulls harder the more it is stretched, which gives least
squares. A string pulled by a hanging weight pulls with the same force
at any length, which gives **least absolute deviations** (LAD): the line
that minimizes the sum of the absolute residuals.
`geom_residual_strings()` fits the median regression line with
`quantreg::rq()` and draws each residual as a string, running through a
ring at the observation to a weight. All the weights are the same size,
whatever the length of the string. The filled rings are the points on
the line, which hold it in place. Compare the springs for the same data,
[above](#regression-residual-springs):

``` r
ggplot(mtcars, aes(wt, mpg)) +
  geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE) +
  geom_residual_strings()
```

<img src="man/figures/README-strings-1.png" alt="Scatterplot of mpg against weight with the median regression line; each point is shown as a ring, connected to the line by a vertical string that ends in a small square weight. Two points on the line are filled rings."  />

`geom_strings()` draws strings between any pairs of points, as
`geom_spring()` does for springs, with a `weight` aesthetic for the
tension. With `method.args = list(tau = )`, `geom_residual_strings()`
shows quantile regression. See the vignette [Least Absolute Deviations
by Weights and
Strings](https://friendly.github.io/ggsprings/articles/least-absolute-deviations.html).

## Learn more

- The vignette, [Least squares by
  springs](https://friendly.github.io/ggsprings/articles/least-squares.html),
  describes the physics of springs, the history of mechanical least
  squares machines, and the relation to the geometry and algebra of
  least squares.
- [Beyond Simple
  Regression](https://friendly.github.io/ggsprings/articles/beyond-regression.html)
  carries the idea further: residual springs from any smoother, springs
  of different stiffness for weighted least squares, and perpendicular
  springs for principal components.
- [Drawing
  Springs](https://friendly.github.io/ggsprings/articles/drawing-springs.html)
  is about how springs look: their aesthetics (`diameter`, `coils`,
  `weight`), shapes (including `"helix"`) and outlines, from a `ggplot2`
  perspective.
- [Multidimensional Scaling by
  Springs](https://friendly.github.io/ggsprings/articles/mds-springs.html)
  draws a map from a table of distances: a network with a spring between
  every pair of cities comes to rest at the least squares MDS solution,
  and the springs left stretched point to errors in the data.
- [Least Absolute Deviations by Weights and
  Strings](https://friendly.github.io/ggsprings/articles/least-absolute-deviations.html)
  replaces each spring by a string that pulls with a constant force,
  through a ring at the observation, to a hanging weight: the rod then
  finds the median, or the least absolute deviations line, which resists
  outliers.
- [Springs to
  Try](https://friendly.github.io/ggsprings/articles/springs-to-try.html)
  describes more least squares problems as springs (smoothing,
  shrinkage, robust regression, ANOVA, surveying), as problems for you
  to work out, with hints.
- The article [Animating
  Springs](https://friendly.github.io/ggsprings/articles/animating-springs.html)
  shows how the animations are made with `gganimate`: a rod settling on
  the regression line or the first principal component, and a network of
  springs coming to rest.
- [Least Squares by
  Squares](https://friendly.github.io/ggsprings/articles/least-squares-squares.html)
  draws each residual as a square with `geom_squares()`, so the least
  squares line is the one with the smallest total area; it compares
  squares with springs and animates gradient descent down the surface of
  total area.
- The [package website](https://friendly.github.io/ggsprings/) has the
  full documentation.

## Inspiration

A blog post by Joshua Loftus, [Least squares by
springs](https://joshualoftus.com/posts/2020-11-23-least-squares-as-springs/least-squares-as-springs.html),
illustrates this, citing code from Thomas Lin Pedersen. Here is his plot
of `lifeExp` against `gdpPercap` from the `gapminder` data, with springs
from each observation to the regression line:

<figure>
<img src="man/figures/loftus-springs-ex1.png" style="width:60.0%"
alt="Gapminder life expectancy versus GDP per capita, with springs connecting each country to the regression line." />
<figcaption aria-hidden="true">Gapminder life expectancy versus GDP per
capita, with springs connecting each country to the regression
line.</figcaption>
</figure>

In PCA, the first principal component minimizes the sum of squares of
**perpendicular** distances of the points to the line:

<figure>
<img src="man/figures/loftus-springs-ex2.png" style="width:60.0%"
alt="Principal components line with perpendicular springs to each point." />
<figcaption aria-hidden="true">Principal components line with
perpendicular springs to each point.</figcaption>
</figure>

This [Cross Validated
answer](https://stats.stackexchange.com/questions/2691/making-sense-of-principal-component-analysis-eigenvectors-eigenvalues/140579#140579)
shows an animation of fitting PCA by springs. The forces of the springs
initially produce large changes in the fitted line, which swings back
and forth across its final position until the forces balance out. (It is
written in Matlab, using the code in
[pca_animation.m](https://gist.github.com/anonymous/7d888663c6ec679ea65428715b99bfdd).)

<figure>
<img src="man/figures/pca-springs-cropped.gif"
alt="Animation of a line rotating to its principal component position as springs pull on it." />
<figcaption aria-hidden="true">Animation of a line rotating to its
principal component position as springs pull on it.</figcaption>
</figure>

An [interactive demo](https://www.desmos.com/calculator/90vaqtqpx6) by
Trey Goesh lets you move points and change spring parameters to see the
effect.

## Acknowledgments

Thanks to the [ggplot2 extenders
club](https://github.com/ggplot2-extenders/ggplot-extension-club/discussions/83),
particularly Gina Reynolds (@EvaMaeRey), who contributed the functions
for fitted values and residual springs (adapted from
[ggsmoothfit](https://github.com/EvaMaeRey/ggsmoothfit)), and Teun van
den Brand (@teunbrand), who helped with the documentation.
