# Simulate the motion of a spring network

Releases the masses of a
[`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)
from their starting positions, at rest, and follows their motion until
they come to rest, recording their positions along the way. This is step
2 of the spring network functions; see
[`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)
for an overview, and
[`network_springs()`](https://friendly.github.io/ggsprings/reference/network_springs.md),
[`network_masses()`](https://friendly.github.io/ggsprings/reference/network_springs.md)
and
[`network_energy()`](https://friendly.github.io/ggsprings/reference/network_energy.md)
to extract the results.

## Usage

``` r
simulate_network(
  net,
  k = 1,
  d0 = 1,
  q = 0.05,
  damping = 0.5,
  dt = 0.02,
  steps = 5000,
  every = 5,
  tol = 1e-04
)
```

## Arguments

- net:

  A `"spring_network"` object, from
  [`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)
  or
  [`random_spring_network()`](https://friendly.github.io/ggsprings/reference/random_spring_network.md).

- k:

  Spring constant (stiffness): a single positive number, or one for each
  spring (row of `net$edges`).

- d0:

  Rest length of the springs: a single non-negative number, or one for
  each spring.

- q:

  Strength of the repulsion between all pairs of masses. `0` for none.

- damping:

  Damping constant \\c\\. `0` for none, in which case the network never
  comes to rest.

- dt:

  Time step. Smaller is more accurate; if the simulation becomes
  unstable, make it smaller.

- steps:

  Maximum number of time steps.

- every:

  Record the positions every `every` steps (and at the first and last
  steps).

- tol:

  Stop early when every velocity and acceleration component is smaller
  than `tol` in absolute value: the network is at rest. `0` to always
  run all `steps`.

## Value

An object of class `"spring_network_sim"`: a list with components

- `positions`: a data frame with one row per mass per recorded step,
  with columns `step`, `time`, `node` (the index of the mass), `x`, `y`,
  `vx`, `vy` (velocity) and `mass`.

- `network`: the `"spring_network"` simulated.

- `k`, `d0`: the spring constants and rest lengths, one per spring.

- `q`, `damping`, `dt`: the other parameters.

- `steps`: the number of steps taken.

- `converged`: `TRUE` if the network came to rest (within `tol`) before
  `steps` ran out.

Use
[`network_springs()`](https://friendly.github.io/ggsprings/reference/network_springs.md),
[`network_masses()`](https://friendly.github.io/ggsprings/reference/network_springs.md)
and
[`network_energy()`](https://friendly.github.io/ggsprings/reference/network_energy.md)
to extract data frames from it.

## Details

Three forces act on the masses:

- **Springs** (Hooke's law). The spring joining masses \\i\\ and \\j\\,
  with length \\d\_{ij}\\, pulls them together when it is stretched
  (\\d\_{ij} \> d_0\\) and pushes them apart when it is compressed, with
  force \\k (d\_{ij} - d_0)\\.

- **Repulsion.** Every pair of masses, joined or not, pushes apart with
  force \\q / d\_{ij}^2\\, like electric charges. Without it, a network
  can satisfy its springs by folding masses on top of each other.

- **Damping**, a drag force \\-c\\ v\\ on each mass, proportional to its
  velocity \\v\\, so that the network comes to rest.

The acceleration of each mass is its total force divided by its mass
(Newton's second law). The motion is integrated by the semi-implicit
Euler method: at each time step `dt`, update the velocities from the
accelerations, then the positions from the new velocities.

The spring and repulsion forces are the downhill gradient of the
potential energy \$\$U = \sum\_{\rm springs} \frac{k}{2} (d\_{ij} -
d_0)^2 + \sum\_{\rm pairs} \frac{q}{d\_{ij}},\$\$ and damping steadily
removes energy (see
[`network_energy()`](https://friendly.github.io/ggsprings/reference/network_energy.md)),
so the network comes to rest at a (local) minimum of \\U\\, where the
forces on every mass balance. This is the idea of force-directed graph
layout (Eades, 1984; Fruchterman & Reingold, 1991). Which minimum it
reaches depends on where the masses start and, through the path they
take, on their masses and on the damping.

## References

Eades, P. (1984). A heuristic for graph drawing. *Congressus
Numerantium*, 42, 149–160.

Fruchterman, T. M. J., & Reingold, E. M. (1991). Graph drawing by
force-directed placement. *Software: Practice and Experience*, 21(11),
1129–1164.
[doi:10.1002/spe.4380211102](https://doi.org/10.1002/spe.4380211102)

## See also

Other spring networks:
[`network_energy()`](https://friendly.github.io/ggsprings/reference/network_energy.md),
[`network_springs()`](https://friendly.github.io/ggsprings/reference/network_springs.md),
[`random_spring_network()`](https://friendly.github.io/ggsprings/reference/random_spring_network.md),
[`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)

## Examples

``` r
set.seed(42)
net <- random_spring_network(n = 20)
sim <- simulate_network(net)
sim
#> Simulated spring network: 20 masses, 41 springs
#> Came to rest after 2657 steps (time 53.14); 533 steps recorded

# the network at a few steps, springs coloured by stretch
library(ggplot2)
show <- c(0, 50, 150, 400, sim$steps)
ggplot(network_springs(sim, steps = show), aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend, colour = stretch),
              diameter = 2, coils = 5) +
  geom_point(data = network_masses(sim, steps = show), size = 2) +
  scale_colour_gradient2(low = "blue", mid = "grey40", high = "red") +
  facet_wrap(~ step, nrow = 1) +
  coord_equal() +
  theme_void() +
  theme(legend.position = "bottom")


# unequal masses: slower to settle, and maybe a different equilibrium
set.seed(42)
net5 <- random_spring_network(n = 20, mass = runif(20, 1, 5))
sim5 <- simulate_network(net5, steps = 8000)
sim5
#> Simulated spring network: 20 masses, 41 springs
#> Came to rest after 7172 steps (time 143.44); 1436 steps recorded
ggplot(network_springs(sim5, steps = "last"), aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend), diameter = 2, coils = 5) +
  geom_point(aes(size = mass), data = network_masses(sim5, steps = "last")) +
  coord_equal() +
  theme_void()
```
