# Data frames of the springs and masses of a simulated network

Extract data frames for plotting a simulated spring network: one row per
spring, ready for
[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
(aesthetics `x`, `y`, `xend`, `yend`), or one row per mass, ready for
[`ggplot2::geom_point()`](https://ggplot2.tidyverse.org/reference/geom_point.html).
Each has a `step` column, for faceting, or for animating with
[`gganimate::transition_manual()`](https://gganimate.com/reference/transition_manual.html).
This is step 3 of the spring network functions, after
[`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md);
see
[`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)
for an overview.

## Usage

``` r
network_springs(sim, steps = NULL)

network_masses(sim, steps = NULL)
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

For `network_springs()`, a data frame with columns `step`, `time`,
`spring` (the row of `edges`), `from`, `to`, `x`, `y`, `xend`, `yend`,
`k`, `d0`, `length` and `stretch` (`length - d0`: positive when the
spring is stretched, negative when it is compressed).

For `network_masses()`, a data frame with columns `step`, `time`,
`node`, `x`, `y`, `vx`, `vy` and `mass`.

## See also

Other spring networks:
[`network_energy()`](https://friendly.github.io/ggsprings/reference/network_energy.md),
[`random_spring_network()`](https://friendly.github.io/ggsprings/reference/random_spring_network.md),
[`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md),
[`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)

## Examples

``` r
set.seed(1)
sim <- simulate_network(random_spring_network(n = 8), steps = 1000)
head(network_springs(sim, steps = "last"))
#>   step time spring from to        x         y     xend      yend k d0    length
#> 1 1000   20      1    1  2 2.432825 1.3025777 2.137395 0.7437582 1  1 0.6321062
#> 2 1000   20      2    1  5 2.432825 1.3025777 2.538749 2.0671865 1  1 0.7719109
#> 3 1000   20      3    1  6 2.432825 1.3025777 1.571850 1.7679675 1  1 0.9787062
#> 4 1000   20      4    1  7 2.432825 1.3025777 1.207116 0.8527860 1  1 1.3056317
#> 5 1000   20      5    1  8 2.432825 1.3025777 3.214312 0.6069461 1  1 1.0462430
#> 6 1000   20      6    2  5 2.137395 0.7437582 2.538749 2.0671865 1  1 1.3829489
#>       stretch
#> 1 -0.36789377
#> 2 -0.22808905
#> 3 -0.02129380
#> 4  0.30563169
#> 5  0.04624303
#> 6  0.38294895
head(network_masses(sim, steps = "last"))
#>   step time node         x            y           vx            vy mass
#> 1 1000   20    1 2.4328250  1.302577689  0.028964109  3.471377e-03    1
#> 2 1000   20    2 2.1373947  0.743758193 -0.004076145  1.493098e-02    1
#> 3 1000   20    3 0.1153143  0.937870828  0.008076173 -3.777174e-03    1
#> 4 1000   20    4 0.5329734 -0.008750321  0.001580861 -2.284976e-04    1
#> 5 1000   20    5 2.5387492  2.067186468 -0.028357498  8.176499e-03    1
#> 6 1000   20    6 1.5718499  1.767967500 -0.002487453  1.239917e-05    1

# how the stretch of each spring changes over time
library(ggplot2)
ggplot(network_springs(sim), aes(time, stretch, group = spring)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_line(alpha = 0.6)
```
