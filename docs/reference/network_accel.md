# Acceleration of the masses in a spring network

Computes the acceleration of every mass from the spring, repulsion and
damping forces described in
[`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md).
Used internally by
[`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md).

## Usage

``` r
network_accel(x, v, edges, mass, k = 1, d0 = 1, q = 0.05, damping = 0.5)
```

## Arguments

- x, v:

  Positions and velocities: `n` x 2 matrices.

- edges:

  Two-column integer matrix of springs, as in
  [`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md).

- mass:

  Masses, a vector of length `n` (or 1).

- k, d0:

  Spring constants and rest lengths, one per spring (or 1).

- q, damping:

  Repulsion and damping constants.

## Value

An `n` x 2 matrix of accelerations.
