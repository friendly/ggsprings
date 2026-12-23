# ggSprings extensions to ggplot2

`GeomSpring`, `GeomStrings` and `GeomSquares` are the ggproto classes
behind
[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md),
[`geom_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md)
and
[`geom_squares()`](https://friendly.github.io/ggsprings/reference/geom_squares.md).
`StatSmoothFit` is the ggproto class behind
[`stat_smooth_fit()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
and the residual layers, and `StatStringsFit` the one behind
[`geom_residual_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md).
They are used for extending ggplot2 and are not intended to be used
directly.

## Value

These are ggproto objects, not functions, so they do not return a value
themselves. They are used as the `geom` or `stat` of a layer:

- `GeomSpring`, `GeomStrings` and `GeomSquares` are objects of class
  `"Geom"` (and `"ggproto"`), which tell ggplot2 how to draw each row of
  the layer data as a spring, a string with a hanging weight, or a
  square.

- `StatSmoothFit` is an object of class `"Stat"` (and `"ggproto"`),
  which tells ggplot2 how to compute the fitted value of a smoother for
  each observation. `StatStringsFit` inherits from it, and also computes
  the tension of each string.
