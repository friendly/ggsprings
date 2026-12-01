# Create a network of masses connected by springs

A spring network is a set of `n` masses (nodes) at positions in the
plane, some pairs of which are joined by springs (edges). Released from
their starting positions, the masses move under the pull and push of the
springs (Hooke's law), a weak repulsion between every pair of masses,
and damping, until the network comes to rest in an equilibrium where the
forces on every mass balance. This is a physical version of
force-directed graph layout, the method commonly used to draw network
graphs.

The spring network functions work together, in three steps:

1.  **Create** a network: `spring_network()` from a given set of springs
    (edges), with starting positions and masses; or
    [`random_spring_network()`](https://friendly.github.io/ggsprings/reference/random_spring_network.md),
    with random springs.

2.  **Simulate** its motion:
    [`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)
    follows the masses through time and records their positions. Its
    help page describes the physics.

3.  **Extract** data frames from the simulation:
    [`network_springs()`](https://friendly.github.io/ggsprings/reference/network_springs.md)
    (one row per spring, for
    [`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md))
    and
    [`network_masses()`](https://friendly.github.io/ggsprings/reference/network_springs.md)
    (one row per mass, for
    [`ggplot2::geom_point()`](https://ggplot2.tidyverse.org/reference/geom_point.html)),
    at any recorded steps, to plot the network, facet by step, or
    animate with `gganimate`; and
    [`network_energy()`](https://friendly.github.io/ggsprings/reference/network_energy.md),
    the kinetic and potential energy over time.

The article "Animating Springs" on the package website shows an example,
with an animation.

## Usage

``` r
spring_network(edges, n = NULL, x0 = NULL, mass = 1, size = 3)
```

## Arguments

- edges:

  A two-column matrix or data frame of whole numbers. Each row gives the
  indices (in `1:n`) of the two masses joined by a spring.

- n:

  Number of masses. The default is the largest index in `edges`; give a
  larger value to include masses with no springs.

- x0:

  Starting positions: an `n` x 2 numeric matrix or data frame of x and y
  coordinates, no two the same. If `NULL` (the default), the masses are
  placed at random, uniformly in a `size` x `size` square.

- mass:

  The mass of each mass: a single positive number, or one for each of
  the `n` masses. Heavier masses respond more slowly to the same force.

- size:

  Side of the square in which random starting positions are drawn.
  Springs have rest length 1 by default (see
  [`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)),
  so a `size` of about `sqrt(n) / 1.5` gives them room.

## Value

An object of class `"spring_network"`: a list with components `n`,
`edges` (an integer matrix with columns `from` and `to`), `x0` (the
starting positions, an `n` x 2 matrix with columns `x` and `y`), and
`mass` (a vector of length `n`).

## Details

Each spring is stored once, as a row (`from`, `to`) of `edges` with
`from < to`; duplicated springs are dropped.

## References

Fruchterman, T. M. J., & Reingold, E. M. (1991). Graph drawing by
force-directed placement. *Software: Practice and Experience*, 21(11),
1129–1164.
[doi:10.1002/spe.4380211102](https://doi.org/10.1002/spe.4380211102)

## See also

Other spring networks:
[`network_energy()`](https://friendly.github.io/ggsprings/reference/network_energy.md),
[`network_springs()`](https://friendly.github.io/ggsprings/reference/network_springs.md),
[`random_spring_network()`](https://friendly.github.io/ggsprings/reference/random_spring_network.md),
[`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)

## Examples

``` r
# a square with one diagonal
sq <- spring_network(edges = rbind(c(1, 2), c(2, 3), c(3, 4), c(4, 1), c(1, 3)),
                     x0 = rbind(c(0, 0), c(2, 0.2), c(1.8, 2), c(0.3, 1.5)))
sq
#> A spring network: 4 masses, 5 springs
#> Mass: 1
sq$edges
#>      from to
#> [1,]    1  2
#> [2,]    1  3
#> [3,]    1  4
#> [4,]    2  3
#> [5,]    3  4

# the three steps: create, simulate, extract and plot
sim <- simulate_network(sq)
sim
#> Simulated spring network: 4 masses, 5 springs
#> Came to rest after 1889 steps (time 37.78); 379 steps recorded
library(ggplot2)
ggplot(network_springs(sim, steps = c(0, sim$steps)), aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend, colour = stretch)) +
  geom_point(data = network_masses(sim, steps = c(0, sim$steps)), size = 3) +
  scale_colour_gradient2(low = "blue", mid = "grey40", high = "red") +
  facet_wrap(~ step, labeller = label_both) +
  coord_equal()
```
