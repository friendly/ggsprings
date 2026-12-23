# Connect observations with springs

`geom_spring()` is similar to
[`ggplot2::geom_segment()`](https://ggplot2.tidyverse.org/reference/geom_segment.html)
in that it connects a start point (`x`, `y`) to an end point (`xend`,
`yend`), but it draws a spring instead of a straight line.

## Usage

``` r
geom_spring(
  mapping = NULL,
  data = NULL,
  stat = "identity",
  position = "identity",
  ...,
  shape = c("zigzag", "wave", "coil", "helix"),
  n = 50,
  outline.colour = NA,
  outline.linewidth = 0.3,
  back.alpha = 0.5,
  arrow = NULL,
  lineend = "butt",
  linejoin = "round",
  na.rm = FALSE,
  show.legend = NA,
  inherit.aes = TRUE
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

- shape:

  How each spring is drawn:

  - `"zigzag"` (the default): the classic textbook spring.

  - `"wave"`: a smooth wave, a coil seen exactly from the side.

  - `"coil"`: round coils when compressed, opening into a wave when
    stretched.

  - `"helix"`: a wire wound in 3D, seen a little off its side. The half
    of each turn behind the axis is faded (see `back.alpha`), so the
    front of the wire seems to cross over its back.

  With `"zigzag"` and `"wave"` every spring has the same form, so only
  the spacing of its coils shows how far it is stretched. This makes
  springs of different lengths easy to compare.

- n:

  Number of points used to draw each coil of a spring (ignored for
  `"zigzag"`, which needs only its turning points).

- outline.colour:

  Color of an outline drawn under each spring, or `NA` (the default) for
  none. The springs are drawn one at a time, each on top of its own
  outline, so an outline cuts a gap through the springs drawn before it.
  Where springs cross, you can then follow each one through the
  crossing. An outline in the background color (e.g. `"white"`) gives
  just the gaps; a contrasting color (e.g. `"red"`, `"grey30"`) gives
  each spring a colored edge. With `shape = "helix"`, the front of the
  wire also gets a thin outline, so it visibly crosses over the back.

- outline.linewidth:

  Width of the outline on each side of the wire, in mm (default `0.3`).

- back.alpha:

  For `shape = "helix"`, the opacity of the half of each turn behind the
  axis, relative to the front (default `0.5`).

- arrow:

  specification for arrow heads, as created by
  [`grid::arrow()`](https://rdrr.io/r/grid/arrow.html).

- lineend:

  Line end style (round, butt, square).

- linejoin:

  Line join style (round, mitre, bevel).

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
added to a plot with `+`. It draws one spring for each row of the data,
from (`x`, `y`) to (`xend`, `yend`).

## Details

Each spring has a fixed number of `coils`, so a longer spring is drawn
more stretched out than a shorter one. This is the visual analog of
Hooke's law: the force exerted by a spring is proportional to how far it
is stretched. Springs connecting data points to a fitted line or point
therefore show, directly, the forces whose balance gives the least
squares solution.

The coils are computed when the plot is drawn, in physical units (mm),
so they are always round and look the same in every facet panel and
group, whatever the scales of `x` and `y`. Only the endpoints are
transformed by the coordinate system; in non-linear coordinate systems
such as
[`ggplot2::coord_polar()`](https://ggplot2.tidyverse.org/reference/coord_radial.html)
the axis of each spring is a straight line on the screen.

## Aesthetics

`geom_spring()` understands the following aesthetics (required
aesthetics are in bold):

- **`x`**

- **`y`**

- **`xend`**

- **`yend`**

- `color`

- `linewidth`

- `linetype`

- `alpha`

- `diameter`

- `coils`

- `weight`

The spring-specific aesthetics are:

- `diameter`: Diameter of the spring coils, in mm (default `3`).

- `coils`: Number of coils (turns) in each spring (default `10`). Need
  not be a whole number.

- `weight`: The stiffness (spring constant) of each spring (default
  `1`). As with a real spring, whose stiffness is inversely proportional
  to its number of coils, a stiffer spring is drawn with fewer coils
  (`coils / weight`, but at least 1), and thicker
  (`linewidth * sqrt(weight)`). The number of coils is capped at
  `5 * coils`, so that a very weak spring is not drawn as a solid
  smudge: every weight below 0.2 gets the same coils (a weight of 0
  draws nothing, as its line width is 0). Used with a weighted fit, this
  shows weighted least squares: the heavily weighted observations have
  short residuals, drawn as short, stiff springs.

## See also

[`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
to draw springs from the observations to a fitted smooth.

## Examples

``` r
library(ggplot2)

# springs connecting points to their mean
set.seed(1234)
df <- data.frame(x = runif(10, 0, 10), y = runif(10, 0, 10))
xbar <- mean(df$x)
ybar <- mean(df$y)

ggplot(df, aes(x, y)) +
  geom_spring(aes(xend = xbar, yend = ybar), color = "blue") +
  geom_point(size = 3, color = "red") +
  annotate("point", x = xbar, y = ybar, size = 5, shape = 15)


# spring aesthetics, with groups and facets
df <- data.frame(
  x = runif(6, max = 10), y = runif(6, max = 10),
  xend = runif(6, max = 10), yend = runif(6, max = 10),
  class = rep(c("a", "b"), 3),
  coils = c(5, 10, 15, 5, 10, 15)
)

ggplot(df, aes(x, y, xend = xend, yend = yend, color = class)) +
  geom_spring(aes(coils = coils), diameter = 4) +
  facet_wrap(~class)


# spring shapes
df <- data.frame(x = 0, xend = c(1, 2, 4, 7, 10), y = 1:5)
p <- ggplot(df, aes(x, y, xend = xend, yend = y))
p + geom_spring(diameter = 5)

p + geom_spring(diameter = 5, shape = "wave")

p + geom_spring(diameter = 5, shape = "coil")

p + geom_spring(diameter = 5, shape = "helix", linewidth = 1)


# outlines separate springs that cross
set.seed(2)
df <- data.frame(x = runif(12), y = runif(12), xend = runif(12), yend = runif(12))
p <- ggplot(df, aes(x, y, xend = xend, yend = yend)) + coord_equal()
p + geom_spring(linewidth = 1, color = "steelblue4")

p + geom_spring(linewidth = 1, color = "steelblue4", outline.colour = "white")

p + geom_spring(linewidth = 1, color = "steelblue4", outline.colour = "red")

p + geom_spring(linewidth = 1, color = "steelblue4", shape = "helix",
                outline.colour = "white")
```
