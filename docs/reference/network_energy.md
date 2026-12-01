# Energy of a simulated spring network

Computes, for each recorded step of a simulation, the kinetic energy of
the masses and the potential energy stored in the springs and in the
repulsion between masses (see
[`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)).
With damping, the total energy falls steadily as the network comes to
rest; without damping, it stays (nearly) constant, and the network never
settles. See
[`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)
for an overview of the spring network functions.

## Usage

``` r
network_energy(sim, steps = NULL)
```

## Arguments

- sim:

  A `"spring_network_sim"` object, from
  [`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md).

- steps:

  Which of the recorded steps to return: `NULL` (the default) for all of
  them, a numeric vector of steps, or `"last"` for the final positions.
  Steps that were not recorded are dropped, with a warning.

## Value

A data frame with columns `step`, `time`, `kinetic` (\\\sum \frac12 m
v^2\\), `spring` (\\\sum \frac{k}{2} (d - d_0)^2\\), `repulsion` (\\\sum
q / d\\, over all pairs of masses) and `total`.

## See also

Other spring networks:
[`network_springs()`](https://friendly.github.io/ggsprings/reference/network_springs.md),
[`random_spring_network()`](https://friendly.github.io/ggsprings/reference/random_spring_network.md),
[`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md),
[`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)

## Examples

``` r
set.seed(42)
sim <- simulate_network(random_spring_network(n = 20))
en <- network_energy(sim)
head(en)
#>   step time  kinetic    spring repulsion    total
#> 1    0  0.0 0.000000 17.429634  9.432276 26.86191
#> 2    5  0.1 1.013123 16.487675  9.150615 26.65141
#> 3   10  0.2 3.196735 14.232145  8.935936 26.36482
#> 4   15  0.3 5.786662 11.204061  8.909044 25.89977
#> 5   20  0.4 8.127298  8.049701  9.068213 25.24521
#> 6   25  0.5 9.491796  5.360147  9.562381 24.41432

library(ggplot2)
en_long <- stack(en[c("kinetic", "spring", "repulsion", "total")])
en_long$time <- en$time
ggplot(en_long, aes(time, values, colour = ind)) +
  geom_line() +
  labs(y = "energy", colour = NULL)
```
