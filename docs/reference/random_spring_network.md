# Create a random network of springs

Places `n` masses at random positions and joins random pairs of them
with springs, until every mass has at least `min_degree` springs. This
is step 1 of the spring network functions; see
[`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)
for an overview.

## Usage

``` r
random_spring_network(n = 20, min_degree = 2, ...)
```

## Arguments

- n:

  Number of masses.

- min_degree:

  Minimum number of springs attached to each mass.

- ...:

  Other arguments passed to
  [`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md):
  `x0`, `mass`, `size`.

## Value

An object of class `"spring_network"`: a list with components `n`,
`edges` (an integer matrix with columns `from` and `to`), `x0` (the
starting positions, an `n` x 2 matrix with columns `x` and `y`), and
`mass` (a vector of length `n`).

## Details

The result is random: call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first to make it
reproducible.

## See also

Other spring networks:
[`network_energy()`](https://friendly.github.io/ggsprings/reference/network_energy.md),
[`network_springs()`](https://friendly.github.io/ggsprings/reference/network_springs.md),
[`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md),
[`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)

## Examples

``` r
set.seed(42)
net <- random_spring_network(n = 20)
net
#> A spring network: 20 masses, 41 springs
#> Mass: 1
# number of springs attached to each mass
table(net$edges)
#> 
#>  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15 16 17 18 19 20 
#>  4  4  4  7  9  2  5  5  4  4  5  2  3  2  4  4  5  3  4  2 

# masses drawn from U[1, 5]
net5 <- random_spring_network(n = 20, mass = runif(20, 1, 5))
```
