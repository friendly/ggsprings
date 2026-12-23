# Legend key for squares

Draws a small square, outlined in `color` and filled with `fill` (or
`color`), faded as in the squares, as the legend key for
[`geom_squares()`](https://friendly.github.io/ggsprings/reference/geom_squares.md)
and
[`geom_residual_squares()`](https://friendly.github.io/ggsprings/reference/geom_squares.md).

## Usage

``` r
draw_key_squares(data, params, size)
```

## Arguments

- data, params, size:

  See
  [`ggplot2::draw_key_rect()`](https://ggplot2.tidyverse.org/reference/draw_key.html).

## Value

A grid graphical object (grob) of class `rect`: a small square, which
ggplot2 draws as the key for one entry in the legend.

## Examples

``` r
library(ggplot2)
df <- data.frame(x = 1:3, y = 0, xend = 1:3, yend = c(1, 2, 1.5), g = c("a", "b", "c"))
ggplot(df, aes(x, y, xend = xend, yend = yend, color = g)) +
  geom_squares(key_glyph = draw_key_squares)
```
