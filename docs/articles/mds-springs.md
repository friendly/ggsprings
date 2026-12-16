# Multidimensional Scaling by Springs

``` r
library(ggplot2)
library(ggsprings)
```

In [Least Squares by
Springs](https://friendly.github.io/ggsprings/articles/least-squares.md),
springs pull a rod to the least squares line, and in [Animating
Springs](https://friendly.github.io/ggsprings/articles/animating-springs.html),
a network of masses joined by springs settles into a layout for a graph.
This vignette puts the two ideas together. If every pair of points is
joined by a spring whose rest length is a given distance, the network
comes to rest at the least squares solution of a classic problem:
**multidimensional scaling**, making a map from a table of distances.

## Background: multidimensional scaling

The data for multidimensional scaling (MDS) are **dissimilarities**,
\\\delta\_{ij}\\, between all pairs of \\n\\ objects. They can be
measured distances, such as the road distances between cities, or
something less physical: how different two colors, two Morse code
signals or two political candidates are judged to be, or a distance
computed from many variables. The goal is a configuration of \\n\\
points, \\\mathbf{x}\_i\\, in a space of few dimensions, usually two,
whose distances \\ d\_{ij} = \\ \mathbf{x}\_i - \mathbf{x}\_j \\ \\
reproduce the dissimilarities as well as possible. The configuration is
a map: objects that are similar are close together. Only distances are
fitted, so the map can be shifted, rotated or reflected without changing
the fit.

MDS comes in two main flavours, which differ in how literally they take
the numbers \\\delta\_{ij}\\.

- **Metric MDS** treats the dissimilarities as distances, measured on a
  ratio (or interval) scale. The fitted distances should match them:
  \\d\_{ij} \approx \delta\_{ij}\\ (or \\d\_{ij} \approx a + b\\
  \delta\_{ij}\\). There are two approaches.
  - **Classical MDS** (Torgerson 1952),
    [`cmdscale()`](https://rdrr.io/r/stats/cmdscale.html) in R, works
    with inner products instead of distances. It converts the squared
    dissimilarities into a matrix of inner products, \\\mathbf{B} =
    -\tfrac12 \mathbf{J} \mathbf{\Delta}^{(2)} \mathbf{J}\\, where
    \\\mathbf{\Delta}^{(2)}\\ holds the \\\delta\_{ij}^2\\ and
    \\\mathbf{J}\\ centres the rows and columns, and takes the
    configuration from the largest eigenvalues and eigenvectors of
    \\\mathbf{B}\\, much as in principal components. It is fast and has
    a closed-form solution, and it recovers the configuration exactly
    when the \\\delta\_{ij}\\ are Euclidean distances. But it minimizes
    a criterion on the inner products, called *strain*, not on the
    distances themselves.
  - **Least squares MDS** fits the distances directly, minimizing the
    **stress** \\ \sigma = \sum\_{i \< j} w\_{ij} \\ (d\_{ij} -
    \delta\_{ij})^2 , \\ with optional weights \\w\_{ij}\\. There is no
    closed-form solution, so it is found iteratively, for example by the
    SMACOF algorithm in the **smacof** package (de Leeuw and Mair 2009).
- **Non-metric MDS** (Shepard 1962; Kruskal 1964a, 1964b) uses only the
  **rank order** of the dissimilarities. This suits judgments of
  similarity, where it may be clear that *a* and *b* are more alike than
  *a* and *c*, but “twice as different” means little. The fitted
  distances need only be in the same order as the dissimilarities:
  \\d\_{ij} \approx f(\delta\_{ij})\\ for some unknown increasing
  function \\f\\, which is estimated along with the configuration.
  [`MASS::isoMDS()`](https://rdrr.io/pkg/MASS/man/isoMDS.html) does
  this.

Borg and Groenen (2005) give a full account of these methods.

This vignette is about the second kind of metric MDS, least squares on
the distances, because that is the one that springs solve. Non-metric
MDS needs one more idea, which is sketched at the
[end](#next-non-metric-mds).

## Stress is the energy of a network of springs

Join every pair of points \\i\\ and \\j\\ by a spring of stiffness
\\k\_{ij}\\ and rest length \\\delta\_{ij}\\. When the points are at
distance \\d\_{ij}\\, the spring is stretched (or compressed) by
\\d\_{ij} - \delta\_{ij}\\, and by Hooke’s law it stores the potential
energy \\\tfrac12 k\_{ij} (d\_{ij} - \delta\_{ij})^2\\. The total energy
of the network, \\ U = \tfrac12 \sum\_{i \< j} k\_{ij} \\ (d\_{ij} -
\delta\_{ij})^2 , \\ is one half the stress, with the spring constants
as the weights, \\k\_{ij} = w\_{ij}\\. A network of springs that comes
to rest minimizes its potential energy, so **the network at rest is the
least squares MDS solution**.

The forces show the same thing. Spring \\ij\\ pulls point \\i\\ towards
\\j\\ (or pushes it away) with the force \\-k\_{ij} (d\_{ij} -
\delta\_{ij}) \\ \mathbf{e}\_{ij}\\, where \\\mathbf{e}\_{ij}\\ is the
unit vector from \\j\\ to \\i\\. This is minus the gradient of \\U\\
with respect to \\\mathbf{x}\_i\\. At rest the forces on every point
balance, \\ \sum\_{j \ne i} k\_{ij} \\ (d\_{ij} - \delta\_{ij}) \\
\mathbf{e}\_{ij} = \mathbf{0}, \quad i = 1, \dots, n , \\ which are the
equations for a minimum of the stress, the counterpart, for MDS, of the
normal equations of regression, \\\sum_i e_i = 0\\ and \\\sum_i x_i e_i
= 0\\.

As with the rod in regression, each spring’s stretch, \\d\_{ij} -
\delta\_{ij}\\, is a residual. Springs that remain stretched or
compressed at rest show the pairs that the map cannot fit.

There is one important difference from regression: the stress can have
several local minima, and the network comes to rest in one of them,
which one depends on where the points start. This is the same issue as
in the [network
layout](https://friendly.github.io/ggsprings/articles/animating-springs.html#a-network-of-springs)
of “Animating Springs”.

In `ggsprings`, this is a job for the [spring
network](https://friendly.github.io/ggsprings/reference/spring_network.html)
functions:

- [`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)
  with a spring between **every pair** of points (a complete graph);
- [`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)
  with the rest lengths set to the dissimilarities, `d0 = delta`, and
  **no repulsion**, `q = 0`. The repulsion in a network layout keeps
  unrelated points apart; here every pair already has its own spring to
  do that.

In graph drawing, this is the layout method of Kamada and Kawai (1989),
which joins every pair of nodes by a spring whose rest length is their
distance in the graph.

## Example: a map of Europe from road distances

The dataset `eurodist` gives the road distances, in km, between 21
cities in Europe. Can the springs rebuild the map? Divide by 1000 so the
distances are in thousands of km, and make one spring for each of the
\\21 \times 20 / 2 = 210\\ pairs of cities. `delta` gives the rest
length of each spring.

``` r
D <- as.matrix(eurodist) / 1000
city <- rownames(D)
n <- nrow(D)
edges <- t(combn(n, 2))      # all pairs (i, j), i < j
delta <- D[edges]            # the rest length of each spring
head(cbind(edges, delta))
```

    ##          delta
    ## [1,] 1 2 3.313
    ## [2,] 1 3 2.963
    ## [3,] 1 4 3.175
    ## [4,] 1 5 3.339
    ## [5,] 1 6 2.762
    ## [6,] 1 7 3.276

Start the cities at random positions in a 3 x 3 square, and release
them. With 210 springs pulling on each point, a damping constant
`damping = 1` brings the network to rest smoothly.

``` r
set.seed(1)
net <- spring_network(edges, x0 = matrix(runif(2 * n, 0, 3), n, 2))
sim <- simulate_network(net, k = 1, d0 = delta, q = 0,
                        damping = 1, steps = 20000, tol = 1e-5)
sim
```

    ## Simulated spring network: 21 masses, 210 springs
    ## Came to rest after 1409 steps (time 28.18); 283 steps recorded

### Turning the map north up

The springs fix only the distances between the cities, so the network
comes to rest with the map at some arbitrary rotation, possibly
mirror-reversed. To compare it with other solutions, and with a real
map, rotate it to match the classical MDS solution from
[`cmdscale()`](https://rdrr.io/r/stats/cmdscale.html), with its second
dimension reversed so that north is up. The best rotation (or
reflection) of the centred configuration \\\mathbf{X}\\ to a target
\\\mathbf{Y}\\ is \\\mathbf{R} = \mathbf{U} \mathbf{V}^\top\\, from the
singular value decomposition \\\mathbf{X}^\top \mathbf{Y} = \mathbf{U}
\mathbf{\Lambda} \mathbf{V}^\top\\ (orthogonal Procrustes rotation).
`align()` applies the same rotation to the positions at every step, and
to both ends of the springs.

``` r
cmd <- cmdscale(eurodist / 1000)
cmd[, 2] <- -cmd[, 2]                       # north up

last <- network_masses(sim, steps = "last")
centre <- colMeans(last[c("x", "y")])
X <- scale(as.matrix(last[c("x", "y")]), center = centre, scale = FALSE)
s <- svd(t(X) %*% cmd)
R <- s$u %*% t(s$v)

align <- function(df, x = "x", y = "y") {
  xy <- scale(as.matrix(df[c(x, y)]), center = centre, scale = FALSE) %*% R
  df[[x]] <- xy[, 1]
  df[[y]] <- xy[, 2]
  df
}
springs <- align(align(network_springs(sim)), "xend", "yend")
masses  <- align(network_masses(sim))
masses$city <- city[masses$node]
masses$vjust <- ifelse(masses$city %in% c("Brussels", "Geneva"), 1.9, -0.9)  # labels below
springs$pair <- paste(city[springs$from], city[springs$to], sep = " - ")
```

### The network settles

Figure [1](#fig:eurodist-snapshots) shows the network coming to rest. At
the start, the cities are at random positions, so springs between cities
that are close together in Europe are mostly stretched (red), and those
between distant cities are mostly compressed (blue). The stretched
springs pull their cities together and the compressed ones push theirs
apart. The network overshoots and swings back, and in a few hundred
steps the map of Europe appears: the Iberian peninsula at the left,
Stockholm at the top, Athens far off at the lower right.

``` r
show <- c(0, 50, 150, 400, sim$steps)
stretch_colors <- scale_color_gradient2(low = "blue", mid = "grey70", high = "red",
                                          limits = c(-3.5, 3.5))
ggplot(springs[springs$step %in% show, ], aes(x, y)) +
  geom_segment(aes(xend = xend, yend = yend, color = stretch),
               linewidth = 0.3, alpha = 0.7) +
  geom_point(data = masses[masses$step %in% show, ], size = 1.8) +
  stretch_colors +
  facet_wrap(~ step, nrow = 1, labeller = label_both) +
  coord_equal() +
  theme_void(base_size = 14) +
  theme(legend.position = "bottom")
```

![Five panels of a network of 21 points joined by thin colored lines at
steps 0, 50, 150, 400 and 1409. At step 0 the points are bunched in a
square, with a mix of red (stretched) and blue (compressed) lines. At
step 50 the network has flung out, with mostly red lines. By step 400
the points have settled into the shape of a map of Europe, and the lines
are grey, nearly at their rest
lengths.](mds-springs_files/figure-html/eurodist-snapshots-1.png)

Figure 1: The network of 210 springs between 21 European cities,
settling from random starting positions. With so many springs, they are
drawn here as straight lines, colored by how far they are stretched
(red) or compressed (blue).

The stress falls quickly at first, then slowly as the last springs
adjust (Figure [2](#fig:eurodist-energy)).
[`network_energy()`](https://friendly.github.io/ggsprings/reference/network_energy.md)
gives the energy stored in the springs, which is half the stress.

``` r
energy <- network_energy(sim)
ggplot(energy, aes(step, 2 * spring)) +
  geom_line(linewidth = 1) +
  scale_y_log10() +
  labs(y = "stress") +
  theme_bw(base_size = 14)
```

![Line plot of stress, on a log scale, against step, from 0 to 1409. The
stress drops steeply, from about 270 to 4, over the first 300 steps,
with a few bumps where the network overshoots, then levels off at about
3.4.](mds-springs_files/figure-html/eurodist-energy-1.png)

Figure 2: The stress, twice the energy in the springs, as the network
settles (log scale).

### Animation

An animation shows the map forming, with the cities labelled. It is
shown below in the [version of this vignette on the package
website](https://friendly.github.io/ggsprings/articles/mds-springs.html#animation),
and left out of the installed package to keep it small. Most of the
motion happens in the first few hundred steps, so the frames are not
equally spaced in time: the steps shown are equally spaced on a log
scale, from every 5 steps at the start to every 100 or so at the end.
The step number is shown at the top.

The animation is made with `gganimate`, as in [Animating
Springs](https://friendly.github.io/ggsprings/articles/animating-springs.html).
It takes a while to render, so it is not run here; the code below (also
in
[`examples/animate-mds.R`](https://github.com/friendly/ggsprings/blob/master/examples/animate-mds.R))
made the GIF.

``` r
library(gganimate)
# recorded steps (every 5), spaced evenly on a log scale
keep <- 5 * round(expm1(seq(0, log1p(sim$steps), length.out = 120)) / 5)
keep <- unique(c(keep, sim$steps))
p <- ggplot(springs[springs$step %in% keep, ], aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend, color = stretch),
              diameter = 1.2, coils = 4, linewidth = 0.3) +
  geom_point(data = masses[masses$step %in% keep, ], size = 3) +
  geom_text(aes(label = city), data = masses[masses$step %in% keep, ],
            size = 3.5, vjust = -0.9) +
  stretch_colors +
  coord_equal() +
  theme_void(base_size = 14) +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5)) +
  labs(title = "step {current_frame}") +
  transition_manual(step)

animate(p, nframes = length(keep) + 20, fps = 8, width = 600, height = 560,
        end_pause = 20, units = "px", renderer = gifski_renderer())
```

![Animation of 21 labelled cities joined by springs. Starting bunched
together with blue, compressed springs, the cities spread apart,
overshoot a little and settle into a recognizable map of Europe with
grey springs.](figures/mds-springs.gif)

Figure 3: Multidimensional scaling by springs, animated: 21 European
cities, joined by springs whose rest lengths are their road distances,
settle into a map.

### Which springs are left stretched?

At rest, most springs are close to their rest lengths, but some are not.
These are the residuals of MDS. The springs that are left the most
stretched or compressed are:

``` r
final <- springs[springs$step == sim$steps, ]
worst <- final[order(-abs(final$stretch)), ]
print(head(worst[c("pair", "d0", "length", "stretch")], 8), row.names = FALSE)
```

    ##                          pair    d0 length stretch
    ##              Cologne - Geneva 1.662 0.8528 -0.8092
    ##                 Athens - Rome 0.817 1.6242  0.8072
    ##                Lisbon - Lyons 1.178 1.7648  0.5868
    ##  Copenhagen - Hook of Holland 0.269 0.6956  0.4266
    ##                 Rome - Vienna 1.209 0.8918 -0.3172
    ##         Cherbourg - Stockholm 2.196 1.8851 -0.3109
    ##            Athens - Gibraltar 4.485 4.2150 -0.2700
    ##            Cherbourg - Lisbon 1.827 1.5716 -0.2554

Figure [4](#fig:eurodist-map) shows the final map, with all 210 springs
as faint lines and the eight with the largest residuals drawn as
springs.

``` r
top <- head(worst, 8)
ggplot(final, aes(x, y)) +
  geom_segment(aes(xend = xend, yend = yend), color = "grey85", linewidth = 0.3) +
  geom_spring(data = top, aes(xend = xend, yend = yend, color = stretch),
              diameter = 3, coils = 10, linewidth = 1) +
  geom_point(data = masses[masses$step == sim$steps, ], size = 3) +
  geom_text(data = masses[masses$step == sim$steps, ], aes(label = city, vjust = vjust),
            size = 3.5) +
  scale_color_gradient2(low = "blue", mid = "grey60", high = "red",
                         limits = c(-0.85, 0.85), name = "stretch\n(1000 km)") +
  coord_equal(clip = "off") +
  theme_void(base_size = 14)
```

![Map of 21 European cities, labelled, with Lisbon, Madrid and Gibraltar
at the left, Stockholm at the top and Athens at the lower right, joined
by 210 faint grey lines. Eight springs are highlighted: Athens to Rome
is strongly stretched (red), as are Lisbon to Lyons and Copenhagen to
Hook of Holland; Cologne to Geneva is strongly compressed
(blue).](mds-springs_files/figure-html/eurodist-map-1.png)

Figure 4: The map of Europe found by the springs. All the springs are
shown as faint grey lines; the eight springs left most stretched (red)
or compressed (blue) are drawn as springs.

Four springs stand out. A road distance can never be shorter than the
straight-line distance, and it is seldom much more than half as long
again. But in `eurodist`:

- Athens - Rome is 817 km, while the two cities are about 1050 km apart
  in a straight line (on the globe);
- Copenhagen - Hook of Holland is 269 km, against about 690 km in a
  straight line;
- Lisbon - Lyons is 1178 km, against about 1390 km;
- Cologne - Geneva is 1662 km, more than three times the straight-line
  distance of about 530 km.

These distances are almost certainly errors in the data. The first three
are impossible, so their springs are held stretched (red); the last is
far too long, so its spring is held compressed (blue). The springs found
them because each city is held in place by 20 springs, and all the
others agree with each other. One wrong spring cannot move the cities
far; it stays stretched, as a large residual.

The usual MDS diagnostic is the **Shepard diagram**, a plot of the
fitted distances, \\d\_{ij}\\, against the dissimilarities,
\\\delta\_{ij}\\ (Figure [5](#fig:eurodist-shepard)). For metric MDS,
the points should lie along the line \\d = \delta\\; a point’s vertical
distance from the line is the stretch of its spring.

``` r
ggplot(final, aes(d0, length)) +
  geom_abline(linetype = "dashed") +
  geom_point(aes(color = stretch), size = 2) +
  geom_text(data = head(worst, 4), aes(label = pair), size = 3.5, hjust = -0.08) +
  scale_color_gradient2(low = "blue", mid = "grey60", high = "red",
                         limits = c(-0.85, 0.85)) +
  scale_x_continuous(expand = expansion(mult = c(0.02, 0.12))) +
  labs(x = expression("road distance, " * delta * " (1000 km)"),
       y = "map distance, d (1000 km)") +
  coord_equal() +
  theme_bw(base_size = 14) +
  theme(legend.position = "none")
```

![Scatterplot of map distance against road distance for 210 pairs of
cities, both from 0 to about 4.5 thousand km. Most points lie close to
the dashed 45 degree line. Four labelled pairs lie far from it: Athens -
Rome, Lisbon - Lyons and Copenhagen - Hook of Holland above the line,
and Cologne - Geneva well below
it.](mds-springs_files/figure-html/eurodist-shepard-1.png)

Figure 5: Shepard diagram: the distances on the map against the road
distances, for all 210 pairs of cities. The vertical distance of each
point from the dashed line \\d = \delta\\ is the stretch of its spring.

### Springs versus classical MDS

How does the spring solution compare with classical MDS? The stress of
each, and Kruskal’s *stress-1*, \\\sqrt{\sum (d\_{ij} - \delta\_{ij})^2
/ \sum d\_{ij}^2}\\, a standardized version:

``` r
stress <- function(X) {
  d <- as.matrix(dist(X))[edges]
  c(stress = sum((d - delta)^2), stress1 = sqrt(sum((d - delta)^2) / sum(d^2)))
}
X_springs <- as.matrix(masses[masses$step == sim$steps, c("x", "y")])
rbind(classical = stress(cmd), springs = stress(X_springs))
```

    ##           stress stress1
    ## classical  5.238 0.08913
    ## springs    3.356 0.07235

The springs reduce the stress by more than a third. This is no surprise:
classical MDS minimizes a different criterion, strain, so it is not the
best solution in terms of stress. Least squares MDS fits the distances
themselves.

Since the stress may have several minima, it is worth checking the
solution from another start. A good start is the classical solution
itself. Starting the springs there, they move the cities to the
positions in Figure [6](#fig:classical-to-springs).

``` r
net_cmd <- spring_network(edges, x0 = cmd)
sim_cmd <- simulate_network(net_cmd, k = 1, d0 = delta, q = 0,
                            damping = 1, steps = 20000, tol = 1e-5)
sim_cmd
```

    ## Simulated spring network: 21 masses, 210 springs
    ## Came to rest after 1157 steps (time 23.14); 233 steps recorded

``` r
X_cmd <- as.matrix(network_masses(sim_cmd, steps = "last")[c("x", "y")])
stress(X_cmd)
```

    ##  stress stress1 
    ## 3.35650 0.07235

The network comes to rest with the same stress as from the random start,
so both probably found the same, global, minimum. The cities move by at
most about 220 km (Cherbourg).

``` r
moves <- data.frame(city = city, x = cmd[, 1], y = cmd[, 2],
                    xend = X_cmd[, 1], yend = X_cmd[, 2])
ggplot(moves, aes(x, y)) +
  geom_segment(aes(xend = xend, yend = yend), color = "red",
               arrow = arrow(length = unit(2, "mm")), linewidth = 0.7) +
  geom_point(shape = 21, fill = "white", size = 3) +
  geom_point(aes(xend, yend), size = 2) +
  geom_text(aes(xend, yend, label = city), size = 3.5, vjust = -0.9) +
  coord_equal(clip = "off") +
  theme_void(base_size = 14)
```

![Map of 21 European cities, each shown twice: an open circle at its
classical MDS position and a filled circle at its position after the
springs settle, joined by an arrow. Most arrows are short; Cherbourg
moves the most, about 220 km, followed by Athens, Stockholm, Marseilles
and Vienna.](mds-springs_files/figure-html/classical-to-springs-1.png)

Figure 6: From classical MDS (open circles) to least squares MDS by
springs (filled circles). Arrows show how far each city moves when the
springs are released from the classical solution.

## Weighted springs

The stress counts an error of 100 km the same for a pair of cities 200
km apart as for a pair 4000 km apart. In the stress formula, the weights
\\w\_{ij}\\ can change that, and for springs they are just the spring
constants, `k`, one per spring. Two choices are well known:

- \\k\_{ij} = 1 / \delta\_{ij}\\ gives **Sammon mapping** (Sammon 1969),
  [`MASS::sammon()`](https://rdrr.io/pkg/MASS/man/sammon.html), which
  pays more attention to the small distances, so local structure is kept
  better.
- \\k\_{ij} = 1 / \delta\_{ij}^2\\ is the choice of Kamada and
  Kawai (1989) for drawing graphs: it penalizes the *relative* error of
  each distance, \\(d\_{ij} - \delta\_{ij}) / \delta\_{ij}\\, equally.

For example, Sammon mapping by springs is:

``` r
sim_sammon <- simulate_network(net_cmd, k = 1 / delta, d0 = delta, q = 0,
                               damping = 1, steps = 20000, tol = 1e-5)
```

Weak springs between distant cities respond more slowly, so these
networks may need more steps to come to rest.

## Next: non-metric MDS

In non-metric MDS, the dissimilarities give only an order, so the rest
lengths of the springs are not known in advance. Kruskal’s solution
alternates two steps:

1.  For the current configuration, find the **disparities**,
    \\\hat{d}\_{ij}\\: the numbers closest to the current distances
    \\d\_{ij}\\ in least squares, subject to being in the same order as
    the \\\delta\_{ij}\\. This is **isotonic** (monotone) regression of
    \\d\_{ij}\\ on the rank order of \\\delta\_{ij}\\,
    [`stats::isoreg()`](https://rdrr.io/r/stats/isoreg.html).
2.  Move the points to reduce the stress, \\\sum (d\_{ij} -
    \hat{d}\_{ij})^2\\, with the disparities held fixed.

In spring terms, step 2 is what the network does by itself, with the
disparities as the rest lengths. Step 1 resets the rest lengths, every
so often, to the monotone regression of the springs’ current lengths.
One new wrinkle is that the whole configuration could shrink towards a
point, making all distances and disparities small, so the stress has to
be normalized, as in Kruskal’s stress-1, or the size of the map fixed.
This is a topic for a later version of this vignette.

## Exercises

- **Other data.** The dataset `UScitiesD` gives the straight-line
  distances between 10 US cities. Make a map of them with springs. These
  are distances on the curved surface of the earth, so no flat map fits
  them exactly, but they come close. How does the stress of the spring
  solution compare with that of
  [`cmdscale()`](https://rdrr.io/r/stats/cmdscale.html)? Which springs
  are left stretched?
- **Starting positions.** Run the `eurodist` example from a few
  different random starts
  ([`set.seed()`](https://rdrr.io/r/base/Random.html)). Do they all
  reach the same stress? Do they look the same after `align()`? When
  would you expect local minima?
- **Fix the data.** Remove the four doubtful springs (their rows of
  `edges`, and of `delta`) and run the springs again. How much does the
  stress go down? Which springs are now the most stretched? Removing a
  spring is how the springs handle a *missing* distance, something
  [`cmdscale()`](https://rdrr.io/r/stats/cmdscale.html) cannot do.
- **Weighted springs.** Compare the map from Sammon mapping,
  `k = 1 / delta`, with the one above. Then try `k = 1 / delta^2`, which
  makes the stress depend only on the *relative* errors, \\\sum
  ((d\_{ij} - \delta\_{ij}) / \delta\_{ij})^2\\. Which cities move?
  Which springs are now the most strained?

## References

Borg, I., and P. J. F. Groenen. 2005. *Modern Multidimensional Scaling:
Theory and Applications*. 2nd ed. New York: Springer.

de Leeuw, Jan, and Patrick Mair. 2009. “Multidimensional Scaling Using
Majorization: SMACOF in R.” *Journal of Statistical Software* 31 (3):
1–30. <https://doi.org/10.18637/jss.v031.i03>.

Kamada, Tomihisa, and Satoru Kawai. 1989. “An Algorithm for Drawing
General Undirected Graphs.” *Information Processing Letters* 31 (1):
7–15. <https://doi.org/10.1016/0020-0190(89)90102-6>.

Kruskal, Joseph B. 1964a. “Multidimensional Scaling by Optimizing
Goodness of Fit to a Nonmetric Hypothesis.” *Psychometrika* 29 (1):
1–27. <https://doi.org/10.1007/BF02289565>.

———. 1964b. “Nonmetric Multidimensional Scaling: A Numerical Method.”
*Psychometrika* 29 (2): 115–29. <https://doi.org/10.1007/bf02289694>.

Sammon, John W. 1969. “A Nonlinear Mapping for Data Structure Analysis.”
*IEEE Transactions on Computers* C-18 (5): 401–9.
<https://doi.org/10.1109/T-C.1969.222678>.

Shepard, Roger N. 1962. “The Analysis of Proximities: Multidimensional
Scaling with an Unknown Distance Function. I.” *Psychometrika* 27 (2):
125–40. <https://doi.org/10.1007/bf02289630>.

Torgerson, Warren S. 1952. “Multidimensional Scaling: I. Theory and
Method.” *Psychometrika* 17 (4): 401–19.
<https://doi.org/10.1007/BF02288916>.
