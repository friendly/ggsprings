# Drawing Springs

``` r

library(ggsprings)
library(ggplot2)
```

[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
draws a spring from (`x`, `y`) to (`xend`, `yend`), like
[`geom_segment()`](https://ggplot2.tidyverse.org/reference/geom_segment.html)
draws a line. This vignette shows the ways a spring can be drawn: its
shape, its size and number of coils, and outlines that keep springs
apart where they cross. The other vignettes, [Least Squares by
Springs](https://friendly.github.io/ggsprings/articles/least-squares.md)
and [Beyond Simple
Regression](https://friendly.github.io/ggsprings/articles/beyond-regression.md),
are about what springs *mean* in statistics; this one is about how they
look, from a `ggplot2` perspective, in relation to the aesthetic
properties that we can add to springs.

## The parts of a spring

Each spring has a fixed number of `coils`. A longer spring is therefore
drawn more stretched out, the visual analog of Hooke’s law: the force of
a spring is proportional to how far it is stretched. The coils are
computed when the plot is drawn, in mm, so they are round whatever the
scales of `x` and `y`.

Three aesthetics are special to springs:

- `diameter`: the width of the coils, in mm (default 3);
- `coils`: the number of turns (default 10);
- `weight`: the stiffness. A stiffer spring is drawn with fewer coils
  (`coils / weight`, at most `5 * coils`) and thicker
  (`linewidth * sqrt(weight)`).

``` r

df <- data.frame(x = 0, xend = c(3, 6, 9), y = 3:1)
ggplot(df, aes(x, y, xend = xend, yend = y)) +
  geom_spring(linewidth = 1) +
  geom_point(size = 3) +
  geom_point(aes(x = xend), size = 3) +
  ylim(0.5, 3.5) +
  labs(x = NULL, y = NULL)
```

![](drawing-springs_files/figure-html/parts-1.png)

Mapping `weight` gives stiffer springs fewer, thicker coils:

``` r

df$weight <- c(1, 2, 4)
ggplot(df, aes(x, y, xend = 9, yend = y)) +
  geom_spring(aes(weight = weight), linewidth = 1) +
  geom_point(size = 3) +
  geom_point(aes(x = 9), size = 3) +
  scale_y_continuous(breaks = 1:3, labels = paste("weight =", df$weight[3:1]),
                     limits = c(0.5, 3.5)) +
  labs(x = NULL, y = NULL)
```

![](drawing-springs_files/figure-html/weight-1.png)

## Shapes

The `shape` argument chooses how the wire is drawn:

- `"zigzag"` (the default): the textbook spring;
- `"wave"`: a smooth wave, a coil seen exactly from the side;
- `"coil"`: round coils when compressed, opening into a wave when
  stretched;
- `"helix"`: a wire wound in 3D, seen a little off its side. The half of
  each turn behind the axis is faded, so the front of the wire seems to
  cross over its back.

Here is each shape, compressed and stretched. Thick lines
(`linewidth = 1.4`) make the differences easy to see.

``` r

shapes <- c("zigzag", "wave", "coil", "helix")
gallery <- expand.grid(len = c(4, 8), shape = shapes, stringsAsFactors = FALSE)
gallery$y <- seq_len(nrow(gallery))

shape_layers <- function(x0 = 0, ...) {
  lapply(shapes, function(s) {
    geom_spring(aes(x = x0, y = y, xend = x0 + len, yend = y),
                data = gallery[gallery$shape == s, ],
                shape = s, diameter = 6, linewidth = 1.4, colour = "steelblue4", ...)
  })
}

ggplot() +
  shape_layers() +
  scale_y_continuous(breaks = c(1.5, 3.5, 5.5, 7.5), labels = shapes) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 14) +
  theme(panel.grid = element_blank(), axis.text.x = element_blank())
```

![](drawing-springs_files/figure-html/shapes-1.png)

With `"zigzag"` and `"wave"`, a stretched spring is the compressed one
pulled out along its axis; only the spacing of the coils changes. That
makes springs of different lengths easy to compare. `"coil"` and
`"helix"` look more like real springs, at the cost of a busier picture.

For a helix, `back.alpha` sets how faint the back of each turn is
(default `0.5`):

``` r

df <- data.frame(x = 0, xend = 8, y = 1:3, a = c(0.2, 0.5, 0.8))
ggplot(df, aes(x, y, xend = xend, yend = y)) +
  lapply(1:3, function(i)
    geom_spring(data = df[i, ], shape = "helix", back.alpha = df$a[i],
                diameter = 6, linewidth = 1.4, colour = "steelblue4")) +
  scale_y_continuous(breaks = 1:3, labels = paste("back.alpha =", df$a),
                     limits = c(0.5, 3.5)) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 14) +
  theme(panel.grid = element_blank(), axis.text.x = element_blank())
```

![](drawing-springs_files/figure-html/helix-alpha-1.png)

## Outlines

When many springs cross, as in a network, their coils merge into a
tangle. An outline helps: `outline.colour` draws a wider line under each
spring, `outline.linewidth` mm on each side of the wire (default `0.3`).

The springs are drawn one at a time, each on top of its own outline. So
an outline cuts a gap through the springs drawn before it, and you can
follow each spring through a crossing, like roads on a map.

- An outline in the **background colour** (`"white"` on a white page)
  gives just the gaps.
- A **contrasting colour** (`"red"`, `"grey30"`) gives each spring a
  coloured edge, a “cartoon” look.
- With `shape = "helix"`, the front of the wire also gets a thin
  outline, so it visibly crosses over the back of the same spring.

The panel here is grey, so that a white outline shows:

``` r

outlines <- c(NA, "white", "grey30", "red")
ggplot() +
  lapply(seq_along(outlines), function(j)
    shape_layers(x0 = 10 * (j - 1), outline.colour = outlines[j])) +
  annotate("text", x = 10 * (seq_along(outlines) - 1) + 4, y = 8.9,
           label = c("no outline", "\"white\"", "\"grey30\"", "\"red\"")) +
  scale_y_continuous(breaks = c(1.5, 3.5, 5.5, 7.5), labels = shapes) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 14) +
  theme(panel.background = element_rect(fill = "grey92", colour = NA),
        panel.grid = element_blank(), axis.text.x = element_blank())
```

![](drawing-springs_files/figure-html/outlines-1.png)

## A network of springs

Outlines matter most when springs cross.
[`random_spring_network()`](https://friendly.github.io/ggsprings/reference/random_spring_network.md)
makes a random network of masses joined by springs, and
[`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)
lets it settle to equilibrium (see
[`?spring_network`](https://friendly.github.io/ggsprings/reference/spring_network.md)
and the article [Animating
Springs](https://friendly.github.io/ggsprings/articles/animating-springs.html)).
[`network_springs()`](https://friendly.github.io/ggsprings/reference/network_springs.md)
and
[`network_masses()`](https://friendly.github.io/ggsprings/reference/network_springs.md)
return the springs and masses at rest as data frames.

``` r

set.seed(42)
net <- random_spring_network(20)
sim <- simulate_network(net)
springs <- network_springs(sim, "last")
masses <- network_masses(sim, "last")
```

A function draws the network with any spring style. The springs are
drawn under the masses, and the masses are open circles, so the springs
visibly attach to them. Springs are coloured by how far they are
stretched (red) or compressed (blue) at rest.

``` r

draw_network <- function(...) {
  ggplot(springs, aes(x, y, xend = xend, yend = yend)) +
    geom_spring(diameter = 3, coils = 8, linewidth = 1.3, ...) +
    geom_point(data = masses, aes(x, y), inherit.aes = FALSE,
               shape = 21, size = 4, fill = "white", stroke = 1) +
    coord_equal() +
    theme_void() +
    theme(legend.position = "none")
}
stretch_colours <- scale_colour_gradient2(low = "blue", mid = "grey40", high = "red")
```

``` r

draw_network(aes(colour = stretch)) + stretch_colours
draw_network(aes(colour = stretch), outline.colour = "white") + stretch_colours
```

![The network drawn with zigzag springs: plain (left) and with a white
outline
(right).](drawing-springs_files/figure-html/network-zigzag-1.png)![The
network drawn with zigzag springs: plain (left) and with a white outline
(right).](drawing-springs_files/figure-html/network-zigzag-2.png)

The network drawn with zigzag springs: plain (left) and with a white
outline (right).

The plain springs merge where they cross; with a white outline, each
crossing shows which spring is on top.

``` r

draw_network(aes(colour = stretch), shape = "helix", outline.colour = "white") + stretch_colours
draw_network(shape = "helix", colour = "grey15", outline.colour = "red")
```

![Helical springs: with a white outline (left), and in one colour with a
red outline
(right).](drawing-springs_files/figure-html/network-helix-1.png)![Helical
springs: with a white outline (left), and in one colour with a red
outline (right).](drawing-springs_files/figure-html/network-helix-2.png)

Helical springs: with a white outline (left), and in one colour with a
red outline (right).

A red outline would clash with the red/blue stretch colours, so the
right panel draws the springs in one colour. With many springs, a
contrasting outline takes over the picture; it suits a few springs
better than many.

## Springs in data units

[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
computes its coils in mm on the screen. To draw a spring in data units
instead, for example as part of a diagram drawn with
[`coord_equal()`](https://ggplot2.tidyverse.org/reference/coord_fixed.html),
[`create_spring()`](https://friendly.github.io/ggsprings/reference/create_spring.md)
returns its path as a data frame for
[`geom_path()`](https://ggplot2.tidyverse.org/reference/geom_path.html).
For a helix the path has a column `front`, so you can style the front
and back of the wire yourself:

``` r

h <- create_spring(0, 0, 10, 0, diameter = 1.5, coils = 6, shape = "helix")
front <- h; front$y[!front$front] <- NA   # NA breaks the path between front runs
ggplot(h, aes(x, y)) +
  geom_path(colour = "grey70", linewidth = 1.2) +
  geom_path(data = front, colour = "black", linewidth = 1.6, na.rm = TRUE) +
  coord_equal() +
  theme_void()
```

![](drawing-springs_files/figure-html/create-spring-1.png)
