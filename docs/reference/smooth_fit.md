# Fitted values, residuals and residual springs from a smoother

These layers use the same fitting machinery as
[`ggplot2::geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html),
but return the fitted values at the observed `x` values (or at `xseq`),
keeping the observed `y` as `yend`. This makes it easy to draw the
residuals from any smoothing `method` and `formula` as points, segments
or springs.

## Usage

``` r
layer_smooth_fit(
  mapping = NULL,
  data = NULL,
  stat = StatSmoothFit,
  geom = GeomPointAccent,
  position = "identity",
  ...,
  show.legend = NA,
  inherit.aes = TRUE
)

stat_smooth_fit(..., geom = GeomPointAccent)

geom_smooth_fit(...)

geom_residuals(...)

geom_residual_springs(...)
```

## Arguments

- mapping, data, position, show.legend, inherit.aes:

  See
  [`ggplot2::layer()`](https://ggplot2.tidyverse.org/reference/layer.html).

- stat:

  The stat; defaults to `StatSmoothFit`.

- geom:

  The geom used to draw the result.

- ...:

  Other arguments passed to the layer, e.g. `method`, `formula`,
  `method.args`, `span`, `xseq`, and fixed aesthetics.

## Value

A ggplot2 layer: an object of class `Layer` (a ggproto object), to be
added to a plot with `+`. The layer computes the fitted value of the
smoother for each observation (or at each value of `xseq`), and draws
these as points (`geom_smooth_fit()`, and by default
`stat_smooth_fit()`), or draws the residuals as line segments
(`geom_residuals()`) or as springs (`geom_residual_springs()`).
`layer_smooth_fit()` draws them with the `geom` it is given.

## Details

- `geom_smooth_fit()` draws the fitted values as points.

- `geom_residuals()` draws the residuals as line segments.

- `geom_residual_springs()` draws the residuals as springs.

- [`geom_residual_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md)
  draws the residuals as strings with hanging weights, for least
  absolute deviations and quantile regression.

- [`geom_residual_squares()`](https://friendly.github.io/ggsprings/reference/geom_squares.md)
  draws a square on each residual, whose area is the squared residual.

- `stat_smooth_fit()` and `layer_smooth_fit()` are the general
  constructors.

A `weight` aesthetic is used as case weights in the fit (as in
[`ggplot2::geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html))
and, in `geom_residual_springs()`, as the stiffness of each spring
(fewer, thicker coils; see
[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)),
so that a weighted least squares fit can be shown.

## Computed variables

Besides `x` and the fitted `y`, the stat returns, when the fit is at the
observed `x` values:

- `xend`, `yend`: the observation.

- `side`: a factor, `"above"` or `"below"`, saying which side of the fit
  the observation is on. Map it with
  [`ggplot2::after_stat()`](https://ggplot2.tidyverse.org/reference/aes_eval.html),
  e.g. `aes(color = after_stat(side))`, to show the sign of the
  residuals.

- `rss`: the residual sum of squares of the group (weighted by `weight`,
  if given), \\\sum w_i e_i^2\\, the same in every row. It is the total
  area of the squares drawn by
  [`geom_residual_squares()`](https://friendly.github.io/ggsprings/reference/geom_squares.md);
  see the examples there for a label that shows it.

## Examples

``` r
library(ggplot2)
p <- ggplot(mtcars, aes(wt, mpg)) +
  geom_point() +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE)

p + geom_residual_springs(method = lm, formula = y ~ x)

p + geom_residuals(method = lm, formula = y ~ x)


# color the springs by the sign of the residual
p + geom_residual_springs(aes(color = after_stat(side)), method = lm, formula = y ~ x)


# by group
ggplot(mtcars, aes(wt, mpg, color = factor(cyl))) +
  geom_point() +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
  geom_residual_springs(method = lm, formula = y ~ x)
```
