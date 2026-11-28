# Legend key for springs

Draws a short horizontal spring as the legend key for
[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md).

## Usage

``` r
draw_key_spring(data, params, size)
```

## Arguments

- data, params, size:

  See
  [`ggplot2::draw_key_path()`](https://ggplot2.tidyverse.org/reference/draw_key.html).

## Value

A grob.

## Examples

``` r
library(ggplot2)
df <- data.frame(x = 1:3, y = 1, xend = 1:3, yend = 2:4, g = c("a", "b", "c"))
ggplot(df, aes(x, y, xend = xend, yend = yend, colour = g)) +
  geom_spring(key_glyph = draw_key_spring)
```
