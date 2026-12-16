# Package index

## Springs

Draw springs connecting pairs of points.

- [`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
  : Connect observations with springs
- [`create_spring()`](https://friendly.github.io/ggsprings/reference/create_spring.md)
  : Create the path of a spring
- [`draw_key_spring()`](https://friendly.github.io/ggsprings/reference/draw_key_spring.md)
  : Legend key for springs

## Fitted values and residual springs

Draw fitted values, residuals or residual springs from any smoothing
method.

- [`layer_smooth_fit()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
  [`stat_smooth_fit()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
  [`geom_smooth_fit()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
  [`geom_residuals()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
  [`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
  : Fitted values, residuals and residual springs from a smoother

## Strings

Strings with hanging weights, the analog of least absolute deviations
and quantile regression: every string pulls the same at any length.

- [`geom_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md)
  [`geom_residual_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md)
  : Strings with hanging weights, for least absolute deviations
- [`draw_key_strings()`](https://friendly.github.io/ggsprings/reference/draw_key_strings.md)
  : Legend key for strings

## Squares

A square on each residual, whose area is the squared residual: the total
area is the residual sum of squares, which the least squares line makes
as small as it can be.

- [`geom_squares()`](https://friendly.github.io/ggsprings/reference/geom_squares.md)
  [`geom_residual_squares()`](https://friendly.github.io/ggsprings/reference/geom_squares.md)
  : Squares on residuals, for least squares
- [`draw_key_squares()`](https://friendly.github.io/ggsprings/reference/draw_key_squares.md)
  : Legend key for squares

## Spring networks

Simulate a network of masses joined by springs, settling to equilibrium
as in force-directed graph layout, and extract data frames to draw it
with
[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md).

- [`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)
  : Create a network of masses connected by springs
- [`random_spring_network()`](https://friendly.github.io/ggsprings/reference/random_spring_network.md)
  : Create a random network of springs
- [`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)
  : Simulate the motion of a spring network
- [`network_springs()`](https://friendly.github.io/ggsprings/reference/network_springs.md)
  [`network_masses()`](https://friendly.github.io/ggsprings/reference/network_springs.md)
  : Data frames of the springs and masses of a simulated network
- [`network_energy()`](https://friendly.github.io/ggsprings/reference/network_energy.md)
  : Energy of a simulated spring network

## ggproto objects

ggproto classes used for extending ggplot2; not intended to be used
directly.

- [`ggSpring`](https://friendly.github.io/ggsprings/reference/Spring_protos.md)
  [`GeomSpring`](https://friendly.github.io/ggsprings/reference/Spring_protos.md)
  [`GeomSquares`](https://friendly.github.io/ggsprings/reference/Spring_protos.md)
  [`GeomStrings`](https://friendly.github.io/ggsprings/reference/Spring_protos.md)
  [`StatSmoothFit`](https://friendly.github.io/ggsprings/reference/Spring_protos.md)
  [`StatStringsFit`](https://friendly.github.io/ggsprings/reference/Spring_protos.md)
  : ggSprings extensions to ggplot2
- [`ggsprings`](https://friendly.github.io/ggsprings/reference/ggsprings-package.md)
  [`ggsprings-package`](https://friendly.github.io/ggsprings/reference/ggsprings-package.md)
  : ggsprings: Draw Springs in 'ggplot2' to Illustrate Least Squares
