# Strings with hanging weights, for least absolute deviations

`geom_strings()` connects a start point (`x`, `y`) to an end point
(`xend`, `yend`) with a string. The string runs through a ring at the
end point and on for a short tail, where a weight hangs.
`geom_residual_strings()` draws the residuals from a fitted line as
strings: by default a least absolute deviations (LAD, \\L_1\\) fit, the
median regression line from
[`quantreg::rq()`](https://rdrr.io/pkg/quantreg/man/rq.html).

## Usage

``` r
geom_strings(
  mapping = NULL,
  data = NULL,
  stat = "identity",
  position = "identity",
  ...,
  room.mm = 100,
  ring.size = 2.5,
  tail.length = 2,
  mass.size = 2.5,
  mass.alpha = 0.35,
  ring.fill = NA,
  held.fill = "auto",
  zero.tol = 0.05,
  na.rm = FALSE,
  show.legend = NA,
  inherit.aes = TRUE
)

geom_residual_strings(
  mapping = NULL,
  data = NULL,
  ...,
  method = NULL,
  formula = y ~ x
)
```

## Arguments

- mapping:

  Set of aesthetic mappings created by
  [`aes()`](https://ggplot2.tidyverse.org/reference/aes.html). If
  specified and `inherit.aes = TRUE` (the default), it is combined with
  the default mapping at the top level of the plot. You must supply
  `mapping` if there is no plot mapping.

- data:

  The data to be displayed in this layer. There are three options:

  If `NULL`, the default, the data is inherited from the plot data as
  specified in the call to
  [`ggplot()`](https://ggplot2.tidyverse.org/reference/ggplot.html).

  A `data.frame`, or other object, will override the plot data. All
  objects will be fortified to produce a data frame. See
  [`fortify()`](https://ggplot2.tidyverse.org/reference/fortify.html)
  for which variables will be created.

  A `function` will be called with a single argument, the plot data. The
  return value must be a `data.frame`, and will be used as the layer
  data. A `function` can be created from a `formula` (e.g.
  `~ head(.x, 10)`).

- stat:

  The statistical transformation to use on the data for this layer. When
  using a `geom_*()` function to construct a layer, the `stat` argument
  can be used to override the default coupling between geoms and stats.
  The `stat` argument accepts the following:

  - A `Stat` ggproto subclass, for example `StatCount`.

  - A string naming the stat. To give the stat as a string, strip the
    function name of the `stat_` prefix. For example, to use
    [`stat_count()`](https://ggplot2.tidyverse.org/reference/geom_bar.html),
    give the stat as `"count"`.

  - For more information and other ways to specify the stat, see the
    [layer
    stat](https://ggplot2.tidyverse.org/reference/layer_stats.html)
    documentation.

- position:

  A position adjustment to use on the data for this layer. This can be
  used in various ways, including to prevent overplotting and improving
  the display. The `position` argument accepts the following:

  - The result of calling a position function, such as
    [`position_jitter()`](https://ggplot2.tidyverse.org/reference/position_jitter.html).
    This method allows for passing extra arguments to the position.

  - A string naming the position adjustment. To give the position as a
    string, strip the function name of the `position_` prefix. For
    example, to use
    [`position_jitter()`](https://ggplot2.tidyverse.org/reference/position_jitter.html),
    give the position as `"jitter"`.

  - For more information and other ways to specify the position, see the
    [layer
    position](https://ggplot2.tidyverse.org/reference/layer_positions.html)
    documentation.

- ...:

  Other arguments passed on to
  [`layer()`](https://ggplot2.tidyverse.org/reference/layer.html)'s
  `params` argument. These arguments broadly fall into one of 4
  categories below. Notably, further arguments to the `position`
  argument, or aesthetics that are required can *not* be passed through
  `...`. Unknown arguments that are not part of the 4 categories below
  are ignored.

  - Static aesthetics that are not mapped to a scale, but are at a fixed
    value and apply to the layer as a whole. For example,
    `colour = "red"` or `linewidth = 3`. The geom's documentation has an
    **Aesthetics** section that lists the available options. The
    'required' aesthetics cannot be passed on to the `params`. Please
    note that while passing unmapped aesthetics as vectors is
    technically possible, the order and required length is not
    guaranteed to be parallel to the input data.

  - When constructing a layer using a `stat_*()` function, the `...`
    argument can be used to pass on parameters to the `geom` part of the
    layer. An example of this is
    `stat_density(geom = "area", outline.type = "both")`. The geom's
    documentation lists which parameters it can accept.

  - Inversely, when constructing a layer using a `geom_*()` function,
    the `...` argument can be used to pass on parameters to the `stat`
    part of the layer. An example of this is
    `geom_area(stat = "density", adjust = 0.5)`. The stat's
    documentation lists which parameters it can accept.

  - The `key_glyph` argument of
    [`layer()`](https://ggplot2.tidyverse.org/reference/layer.html) may
    also be passed on through `...`. This can be one of the functions
    described as [key
    glyphs](https://ggplot2.tidyverse.org/reference/draw_key.html), to
    change the display of the layer in the legend.

- room.mm:

  Approximate width of the panel in mm, used to make room for the tails
  and weights (see "Room for the weights"). `NA` turns this off.

- ring.size:

  Diameter of the ring at each end point, in mm.

- tail.length:

  Length of the string beyond the ring, to the weight, in mm.

- mass.size:

  Side of the square weight for a tension of 1, in mm. A weight's side
  is `mass.size * sqrt(weight)`, so its area is proportional to the
  tension.

- mass.alpha:

  When `fill` is `NA` (the default), the weights are filled with
  `color`, faded to this opacity.

- ring.fill:

  Fill color of the rings (default `NA`, open rings).

- held.fill:

  Fill color of the rings of zero-length strings, the observations that
  hold the line. `"auto"` (the default) uses `color`.

- zero.tol:

  Strings shorter than this, in mm, are treated as having zero length.

- na.rm:

  If `FALSE`, the default, missing values are removed with a warning. If
  `TRUE`, missing values are silently removed.

- show.legend:

  logical. Should this layer be included in the legends? `NA`, the
  default, includes if any aesthetics are mapped. `FALSE` never
  includes, and `TRUE` always includes. It can also be a named logical
  vector to finely select the aesthetics to display. To include legend
  keys for all levels, even when no data exists, use `TRUE`. If `NA`,
  all levels are shown in legend, but unobserved levels are omitted.

- inherit.aes:

  If `FALSE`, overrides the default aesthetics, rather than combining
  with them. This is most useful for helper functions that define both
  data and aesthetics and shouldn't inherit behaviour from the default
  plot specification, e.g.
  [`annotation_borders()`](https://ggplot2.tidyverse.org/reference/annotation_borders.html).

- method, formula:

  The smoothing method and formula, as in
  [`ggplot2::geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html).
  The default `method = NULL` uses
  [`quantreg::rq()`](https://rdrr.io/pkg/quantreg/man/rq.html), which
  needs the quantreg package.

## Value

A ggplot2 layer: an object of class `Layer` (a ggproto object), to be
added to a plot with `+`. `geom_strings()` draws one string with its
ring and hanging weight for each row of the data.
`geom_residual_strings()` first fits the line, and draws one for the
residual of each observation.

## Details

Strings are the \\L_1\\ counterpart of springs. A spring pulls in
proportion to how far it is stretched, so a fit held by springs
minimizes the sum of squared residuals: least squares
([`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)).
A string pulled by a hanging weight pulls with the same force, its
tension, at every length. A fit held by strings therefore minimizes the
sum of the absolute residuals, each multiplied by its tension. So every
string is drawn the same, whatever its length, and the weight at its end
shows its tension: the **area** of each weight is proportional to the
`weight` aesthetic.

A string of (nearly) zero length has no direction, and its tension is
not determined: an observation on the line can pull with any force up to
its weight, and it holds the line in place. An LAD line always passes
through (at least) two of the observations. These are drawn as a filled
ring only, with no string or weight. The rings serve as the point
markers, so there is no need for
[`ggplot2::geom_point()`](https://ggplot2.tidyverse.org/reference/geom_point.html)
under them.

Sizes (`ring.size`, `tail.length`, `mass.size`) are in mm and are
computed when the plot is drawn, so the rings are round and the weights
square whatever the scales of `x` and `y`, and the same in every facet
panel.

## Quantile regression

In `geom_residual_strings()`, a `tau` given in `method.args` (as for
[`quantreg::rq()`](https://rdrr.io/pkg/quantreg/man/rq.html)) sets the
tensions for the quantile regression with that `tau`: an observation
above the line pulls with `2 * tau` and one below with `2 * (1 - tau)`
(each multiplied by its case weight). With `tau = 0.5`, the default,
every string pulls with 1. The scale of 2 makes the weights in a median
regression the same size as in a plain `geom_strings()`. With a `method`
other than [`quantreg::rq()`](https://rdrr.io/pkg/quantreg/man/rq.html)
and no `tau`, every string pulls with its case weight.

To show which strings pull up and which pull down, fill the weights by
the computed variable `side` (`"above"` or `"below"` the line):
`geom_residual_strings(aes(fill = after_stat(side)))`. A point on the
line has no weight drawn, so its `side` does not show.

Only vertical residuals (`y` on `x`) are supported in
`geom_residual_strings()`.

## Colors

The string, its ring and the outline of its weight are drawn in `color`
(in `geom_residual_strings()`, the accent color of
[`ggplot2::geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html)
by default). The weight is filled with `fill`, or, if `fill` is `NA`
(the default), with `color` faded to `mass.alpha`. Rings are open
(`ring.fill = NA`), except those of the points on the line, filled with
`held.fill`. Some useful choices:

- `mass.alpha = 1`: solid weights in the string color.

- A contrasting `fill`, such as `fill = "#E69F00"`: the weights, which
  show the tensions, stand out from the strings.

- A quiet `color` with a strong `fill`, such as
  `color = "grey30", fill = "#3366FF"`: the eye goes to the weights.

- `aes(fill = after_stat(side))`: weights filled by the side of the
  line.

See `examples/strings-colors.R` in the package's GitHub repository for a
comparison of these.

## Room for the weights

The tails and weights are drawn in mm, outside the range of the data,
which the position scales cannot know about. So that they are not cut
off at the edge of the panel, `geom_strings()` extends the range the
scales are trained on, assuming a panel about `room.mm` mm across. This
is a heuristic: in small panels, or with large weights, use a larger
`room.mm`. With `room.mm = NA` it is off; you can then use the `expand`
argument of the position scales, or `coord_cartesian(clip = "off")`.

## Aesthetics

`geom_strings()` understands the following aesthetics (required
aesthetics are in bold):

- **`x`**

- **`y`**

- **`xend`**

- **`yend`**

- `color`

- `fill`

- `linewidth`

- `linetype`

- `alpha`

- `weight`

`weight` is the tension of each string (default `1`), shown by the area
of the weight hanging from it. `fill` is the fill of the weights. In
`geom_residual_strings()`, `weight` is also used as the case weights in
the fit, and the default `color` is the accent color of
[`ggplot2::geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html).

## See also

[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
and
[`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
for the least squares counterparts; the vignette "Least Absolute
Deviations by Weights and Strings",
[`vignette("least-absolute-deviations", package = "ggsprings")`](https://friendly.github.io/ggsprings/articles/least-absolute-deviations.md).

## Examples

``` r
library(ggplot2)

# Varignon's frame: strings from a knot to rings at the points, with
# weights m hanging below. The knot rests at the weighted spatial median.
pts <- data.frame(x = c(1, 8, 9, 3, 5), y = c(2, 1, 7, 8, 4), m = c(1, 2, 1, 3, 1))
dist <- function(v) sum(pts$m * sqrt((pts$x - v[1])^2 + (pts$y - v[2])^2))
knot <- optim(colMeans(pts[, 1:2]), dist)$par
ggplot(pts, aes(x = knot[1], y = knot[2], xend = x, yend = y)) +
  geom_strings(aes(weight = m), fill = "steelblue") +
  annotate("point", knot[1], knot[2], color = "red", size = 3) +
  coord_equal() +
  labs(x = "x", y = "y")


if (requireNamespace("quantreg", quietly = TRUE)) {
  # Median (LAD) regression: every string pulls the same; two points
  # hold the line (filled rings)
  p <- ggplot(mtcars, aes(wt, mpg)) +
    geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE)
  print(p + geom_residual_strings())

  # Colors: quiet strings, strong weights; or a contrasting fill
  print(p + geom_residual_strings(color = "grey30", fill = "#3366FF"))
  print(p + geom_residual_strings(fill = "#E69F00", ring.fill = "white"))

  # Quantile regression, tau = 0.8: points above the line pull with
  # tension 1.6, points below with 0.4; the weights filled by side
  q8 <- list(tau = 0.8)
  print(ggplot(mtcars, aes(wt, mpg)) +
    geom_smooth(method = quantreg::rq, formula = y ~ x, method.args = q8, se = FALSE) +
    geom_residual_strings(aes(fill = after_stat(side)), method.args = q8) +
    scale_fill_manual(values = c(above = "#E69F00", below = "#56B4E9")))

  # By group, with a legend
  print(ggplot(mtcars, aes(wt, mpg, color = factor(cyl))) +
    geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE) +
    geom_residual_strings() +
    labs(color = "cyl"))
}




```
