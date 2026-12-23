# Legend key for strings

Draws a short horizontal string, with its ring and weight, as the legend
key for
[`geom_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md)
and
[`geom_residual_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md).

## Usage

``` r
draw_key_strings(data, params, size)
```

## Arguments

- data, params, size:

  See
  [`ggplot2::draw_key_path()`](https://ggplot2.tidyverse.org/reference/draw_key.html).

## Value

A grid graphical object (grob) of class `stringsGrob`: a short string
with its ring and weight, which ggplot2 draws as the key for one entry
in the legend.

## Examples

``` r
library(ggplot2)
df <- data.frame(x = 0, y = 1:3, xend = c(2, 3, 4), yend = 1:3, g = c("a", "b", "c"))
ggplot(df, aes(x, y, xend = xend, yend = yend, color = g)) +
  geom_strings(key_glyph = draw_key_strings)
```
