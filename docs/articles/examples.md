# Example Scripts

The vignettes and articles show the main ideas of **ggsprings**. Behind
them is a set of stand-alone R scripts in the
[`examples/`](https://github.com/friendly/ggsprings/tree/master/examples)
folder of the package source on GitHub. They are not installed with the
package. Some make the animations shown in the vignettes, and others go
further than the vignettes do. Each one can be copied, run and changed
on its own. Most need only **ggplot2** and **ggsprings**. The animations
also use **gganimate** or **gifski**, and a few use **quantreg**,
**patchwork** or **gapminder**.

Run the animation scripts from the top folder of the package source, as
some of them write their GIF into `vignettes/figures/`.

## Springs: least squares in motion

### `animate-regression.R`

[`animate-regression.R`](https://github.com/friendly/ggsprings/blob/master/examples/animate-regression.R):
A rigid rod is attached to each point by a vertical spring and released
from the wrong place. The springs’ net force and torque vanish only at
the normal equations, so the rod swings and settles on the least squares
line. Change the damping, or the spring constant, to see how quickly it
comes to rest. Explained step by step in the article [Animating
Springs](https://friendly.github.io/ggsprings/articles/animating-springs.md);
used in [Least Squares by
Springs](https://friendly.github.io/ggsprings/articles/least-squares.md).

![Animation: a rod above ten points, attached to each by a vertical
spring, swings and settles on the least squares
line.](figures/least-squares-springs.gif)

Animation: a rod above ten points, attached to each by a vertical
spring, swings and settles on the least squares line.

### `animate-pca.R`

[`animate-pca.R`](https://github.com/friendly/ggsprings/blob/master/examples/animate-pca.R):
Here the rod pivots about the centroid, and each spring stays
perpendicular to it. The rod settles on the first principal component,
the line of least perpendicular energy. Used in [Beyond Simple
Regression](https://friendly.github.io/ggsprings/articles/beyond-regression.md).

![Animation: a rod pivoting about the centroid of the points, pulled by
springs perpendicular to it, settles on the first principal
component.](figures/pca-springs.gif)

Animation: a rod pivoting about the centroid of the points, pulled by
springs perpendicular to it, settles on the first principal component.

## Networks of springs

### `spring-network.R`

[`spring-network.R`](https://github.com/friendly/ggsprings/blob/master/examples/spring-network.R):
Twenty masses joined at random by springs, moving under Hooke’s law,
with damping and a weak repulsion so that they spread out. In an
interactive session it plays a live animation in base graphics; it also
draws snapshots with
[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
and makes a GIF with **gganimate**. A standalone version of the network
section in [Animating
Springs](https://friendly.github.io/ggsprings/articles/animating-springs.md).

![](examples_files/figure-html/spring-network-1.png)

### `network-masses.R`

[`network-masses.R`](https://github.com/friendly/ggsprings/blob/master/examples/network-masses.R):
The same network twice, with equal masses and with masses from 1 to 5,
drawn as points with area proportional to mass. Do heavy masses move
more slowly, and does the network come to rest in the same place? The
script also compares the energy over time, and lines up the two networks
at rest by a Procrustes rotation.

![](examples_files/figure-html/network-masses-1.png)

### `animate-mds.R`

[`animate-mds.R`](https://github.com/friendly/ggsprings/blob/master/examples/animate-mds.R):
The 21 European cities of `eurodist`, joined by a spring for every pair,
with the road distance as the rest length. From random positions, the
network comes to rest at the least squares (stress) MDS map. Used in
[Multidimensional Scaling by
Springs](https://friendly.github.io/ggsprings/articles/mds-springs.md).

![Animation: 21 European cities joined by springs move from random
positions to a map of Europe.](figures/mds-springs.gif)

Animation: 21 European cities joined by springs move from random
positions to a map of Europe.

## Least squares regression with `geom_residual_springs()`

### `gapminder-ex.R`

[`gapminder-ex.R`](https://github.com/friendly/ggsprings/blob/master/examples/gapminder-ex.R):
Life expectancy against GDP per capita for the countries of Asia in
2007, recreating the plot in Joshua Loftus’s blog post “Least squares by
springs”.
[`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
fits the same model as
[`geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html),
on the scale of the axes, so with
[`scale_x_log10()`](https://ggplot2.tidyverse.org/reference/scale_continuous.html)
the springs go to the fit of `lifeExp` on `log10(gdpPercap)`.

![](examples_files/figure-html/gapminder-1.png)

## Strings: least absolute deviations

### `animate-lad.R`

[`animate-lad.R`](https://github.com/friendly/ggsprings/blob/master/examples/animate-lad.R):
The rod is held by strings, each running through a ring at its point to
a hanging weight. A string pulls the same at any length, so only the
number of points above and below the rod matters, and it settles on the
least absolute deviations line with two points on it. Used in [Least
Absolute Deviations by Weights and
Strings](https://friendly.github.io/ggsprings/articles/least-absolute-deviations.md).

![Animation: a rod held by strings through rings at twelve points to
hanging weights settles on the least absolute deviations line, passing
through two points.](figures/lad-strings.gif)

Animation: a rod held by strings through rings at twelve points to
hanging weights settles on the least absolute deviations line, passing
through two points.

### `strings-regression.R`

[`strings-regression.R`](https://github.com/friendly/ggsprings/blob/master/examples/strings-regression.R):
[`geom_residual_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md)
in use: Anscombe’s third data set, where the LAD line ignores the
outlier; regression quantiles for Engel’s food expenditure data (shown);
separate lines for groups and facets; and case weights.

![](examples_files/figure-html/strings-regression-1.png)

### `strings-colors.R`

[`strings-colors.R`](https://github.com/friendly/ggsprings/blob/master/examples/strings-colors.R):
A gallery of the colour options of
[`geom_residual_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md):
the colour of the string, ring and outline, the fill of the weights and
their transparency, open and filled rings. Then weights filled by the
side of the line, and coloured by group.

![](examples_files/figure-html/strings-colors-1.png)

### `strings-weber.R`

[`strings-weber.R`](https://github.com/friendly/ggsprings/blob/master/examples/strings-weber.R):
Varignon’s frame. Where should one warehouse go to serve the 48
continental US states with the least travel, weighted by population? A
string from each state, through a hole in the table, to a weight
proportional to its population, pulls a knot to the weighted spatial
median. Drawn with
[`geom_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md)
and computed with Weiszfeld’s algorithm; compared with equal weights.

![](examples_files/figure-html/strings-weber-1.png)

## Squares

### `animate-gd-squares.R`

[`animate-gd-squares.R`](https://github.com/friendly/ggsprings/blob/master/examples/animate-gd-squares.R):
A square on each residual, so the total area is the residual sum of
squares, while gradient descent walks the line downhill on that area.
Two settings control how the line moves: `path` (both parameters
together, or the height first and then the slope) and `momentum`
(heavy-ball descent, which overshoots and swings back). Used in [Least
Squares by
Squares](https://friendly.github.io/ggsprings/articles/least-squares-squares.md).

![Animation: a line with a square on each residual moves down, then
turns, and settles on the least squares line as the squares shrink; side
panels show its path on contours of the total area and the area falling
at each step.](figures/gd-squares-staged.gif)

Animation: a line with a square on each residual moves down, then turns,
and settles on the least squares line as the squares shrink; side panels
show its path on contours of the total area and the area falling at each
step.
