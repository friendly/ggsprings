# Squares on residuals, for least squares

`geom_squares()` draws a square on the segment from a start point (`x`,
`y`) to an end point (`xend`, `yend`), on one side of it. The segment is
one side of the square, so the square's area is the squared length of
the segment. `geom_residual_squares()` draws a square on each residual
from a fitted line (any `method` and `formula`, as in
[`ggplot2::geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html)).
The area of each square is then the squared residual \\e_i^2\\, the
contribution of observation \\i\\ to the least squares criterion, and
the total area of the squares is the residual sum of squares, \\RSS =
\sum e_i^2\\. The least squares line is the line with the smallest total
area.

## Usage

``` r
geom_squares(
  mapping = NULL,
  data = NULL,
  stat = "identity",
  position = "identity",
  ...,
  side = "inward",
  fill.alpha = 0.12,
  na.rm = FALSE,
  show.legend = NA,
  inherit.aes = TRUE
)

geom_residual_squares(mapping = NULL, data = NULL, ...)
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

- side:

  Which side of each segment its square is drawn on: `"inward"`
  (default), `"right"`, `"left"` or `"alternate"`. See "Which side".

- fill.alpha:

  The opacity of the fill of the squares (default 0.12: quite
  transparent, as squares overlap). It applies to `fill`, whether set or
  mapped, or, when `fill` is `NA` (the default), to `color`. Use
  `fill.alpha = 1` for solid squares, or `fill.alpha = 0` for outlines
  only. If the `alpha` aesthetic is set, it is used instead, for both
  the outline and the fill.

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

## Value

A ggplot2 layer: an object of class `Layer` (a ggproto object), to be
added to a plot with `+`. `geom_squares()` draws one square (or
rectangle, with `weight`) for each row of the data.
`geom_residual_squares()` first fits the line, and draws one for the
residual of each observation.

## Details

Squares are the geometric picture of least squares, and springs are its
physical picture: a spring with stiffness \\k\\, stretched by \\e_i\\,
stores the energy \\\frac{1}{2} k e_i^2\\, which is half the area of its
square
([`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)).
Strings, which pull the same at any length, give the least absolute
deviations fit instead
([`geom_residual_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md)).

Sizes are computed when the plot is drawn, in mm: on the screen, the
side of each square is the drawn length of its segment, so squares are
square at any aspect ratio and whatever the scales of `x` and `y`. The
largest squares are drawn first, so the small ones stay visible on top
of them.

## Comparing areas

A vertical residual of \\e_i\\ is drawn \\c\\\|e_i\|\\ mm long, where
\\c\\ is the number of mm per unit of the y scale, so its square has an
area of \\c^2 e_i^2\\ square mm. Within a panel, \\c\\ is the same for
every square, so the areas are proportional to the squared residuals and
can be compared. The same holds between the panels of a faceted plot
with fixed scales, whose panels are the same height.

They **cannot** be compared between panels when the y scales differ:
`facet_wrap(scales = "free_y")` or `"free"`, or
[`facet_grid()`](https://ggplot2.tidyverse.org/reference/facet_grid.html)
with free scales or `space = "free"`, or between separate plots. A
residual of 1 is then drawn with a different length, and its square with
a different area, in each panel: two panels whose squares look the same
size can have very different RSS. Keep the y scales fixed when the total
areas are to be compared, or show the RSS of each panel in a label (see
the computed variable `rss`, below).

For segments that are not vertical, such as perpendicular residuals from
principal components, the length of a segment on the screen depends on
both scales, so the areas are only proportional to the squared distances
with
[`ggplot2::coord_equal()`](https://ggplot2.tidyverse.org/reference/coord_fixed.html).

## Which side

`side` chooses the side of the segment the square is drawn on:

- `"inward"` (the default): the side facing the middle of the panel.
  Squares for points on the right of the panel open to the left, and the
  reverse, so they rarely run off its edge.

- `"right"`, `"left"`: the side to the right or left of the segment as
  seen on the screen (for a vertical residual, towards larger or smaller
  `x`; for a horizontal segment, `"right"` is up).

- `"alternate"`: right and left in turn, in the order of the data.

Squares are drawn in mm, outside the range of the data, which the
position scales can't know about, so a square can still be cut off at
the edge of the panel. If one is, use the `expand` argument of
[`ggplot2::scale_x_continuous()`](https://ggplot2.tidyverse.org/reference/scale_continuous.html),
or `coord_cartesian(clip = "off")` and a wider plot margin.

## Case weights

For weighted least squares, the contribution of observation \\i\\ is
\\w_i e_i^2\\. With a `weight` aesthetic, each square becomes a
rectangle with the residual \\\|e_i\|\\ as one side and \\w_i \|e_i\|\\
as the other, so its area is \\w_i e_i^2\\ and it still shows the
residual. In `geom_residual_squares()`, `weight` is also used as the
case weights in the fit.

## Computed variables

`geom_residual_squares()` uses the stat of
[`stat_smooth_fit()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md).
Besides `x`, the fitted `y`, and the observation as `xend`, `yend`, it
computes:

- `side`: `"above"` or `"below"` the fitted line, e.g. for
  `aes(color = after_stat(side))`, which colors the outline and the
  faded fill of each square by the side of the line it is on. (Not to be
  confused with the `side` parameter, which says where each square is
  drawn.)

- `rss`: the residual sum of squares of each group, \\\sum w_i e_i^2\\
  (with \\w_i = 1\\ without weights), the same in every row: the total
  area of the group's squares. Get it with
  [`ggplot2::layer_data()`](https://ggplot2.tidyverse.org/reference/ggplot_build.html)
  for a title or label, as in the examples.

## Aesthetics

`geom_squares()` understands the following aesthetics (required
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

`color` is the outline of each square, and `fill` its fill (by default,
`color`), faded to `fill.alpha`. `weight` (default `1`) makes the side
across the segment `weight` times as long (see "Case weights"). In
`geom_residual_squares()`, the default `color` is the accent color of
[`ggplot2::geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html).

## See also

[`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
for the springs that show the same least squares fit, and
[`geom_residual_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md)
for least absolute deviations.

## Examples

``` r
library(ggplot2)

# A square on each residual from the least squares line: the total area
# of the squares is the residual sum of squares
p <- ggplot(mtcars, aes(wt, mpg)) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
  geom_residual_squares(method = lm, formula = y ~ x) +
  geom_point()
rss <- layer_data(p, 2)$rss[1]
p + labs(subtitle = sprintf("Total area = RSS = %.1f", rss))


# Color by the side of the line: the outline and the faded fill
ggplot(mtcars, aes(wt, mpg)) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE, color = "grey30") +
  geom_residual_squares(aes(color = after_stat(side)), method = lm, formula = y ~ x) +
  geom_point() +
  scale_color_manual(values = c(above = "#E69F00", below = "#0072B2"))


# Or a fill by side, under grey outlines, a little stronger
ggplot(mtcars, aes(wt, mpg)) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE, color = "grey30") +
  geom_residual_squares(aes(fill = after_stat(side)), method = lm, formula = y ~ x,
                        color = "grey40", fill.alpha = 0.3) +
  geom_point() +
  scale_fill_manual(values = c(above = "#E69F00", below = "#0072B2"))


# Any other line has a larger total area: squares on the residuals from a
# line that is too flat, with geom_squares() and the residuals computed
d <- transform(mtcars, flat = 30 - 3 * wt)
ggplot(d, aes(wt, flat, xend = wt, yend = mpg)) +
  geom_line(color = "#3366FF", linewidth = 1) +
  geom_squares(color = "#3366FF") +
  geom_point(aes(y = mpg)) +
  labs(y = "mpg", subtitle = sprintf("Total area = %.1f", sum((d$mpg - d$flat)^2)))


# Weighted least squares: rectangles |e| by w|e|, with area w e^2
set.seed(3)
dw <- data.frame(x = 1:10, w = c(1, 1, 1, 3, 1, 1, 3, 1, 1, 1))
dw$y <- 2 + 0.8 * dw$x + rnorm(10, sd = 1.2)
ggplot(dw, aes(x, y, weight = w)) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
  geom_residual_squares(method = lm, formula = y ~ x) +
  geom_point(aes(color = factor(w)), size = 2) +
  labs(color = "weight")


# Perpendicular residuals to the first principal component: the total area
# is the criterion that the principal component minimizes. Compare areas only
# with coord_equal().
X <- scale(mtcars[, c("wt", "mpg")])
v <- prcomp(X)$rotation[, 1]
proj <- (X %*% v) %*% t(v)
dp <- data.frame(x = proj[, 1], y = proj[, 2], xend = X[, 1], yend = X[, 2])
ggplot(dp, aes(x, y, xend = xend, yend = yend)) +
  geom_abline(slope = v[2] / v[1], intercept = 0, color = "#3366FF") +
  geom_squares(color = "#3366FF") +
  geom_point(aes(xend, yend)) +
  coord_equal() +
  labs(x = "wt (standardized)", y = "mpg (standardized)")


# By group, with a legend; the areas compare across the panels, as the
# scales are fixed
ggplot(mtcars, aes(wt, mpg, color = factor(cyl))) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
  geom_residual_squares(method = lm, formula = y ~ x) +
  geom_point() +
  facet_wrap(~ am) +
  labs(color = "cyl")
```
