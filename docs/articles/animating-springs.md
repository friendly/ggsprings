# Animating Springs

``` r

library(ggplot2)
library(ggsprings)
library(gganimate)
```

The vignettes [Least Squares by
Springs](https://friendly.github.io/ggsprings/articles/least-squares.md)
and [Beyond Simple
Regression](https://friendly.github.io/ggsprings/articles/beyond-regression.md)
show two animations: a rod pulled by vertical springs settles on the
least squares regression line, and a rod pulled by perpendicular springs
settles on the first principal component. This article shows how they
are made. There are three steps:

1.  **Simulate** the motion of the rod under the forces of the springs,
    as a small physics problem.
2.  **Lay out frames**: for each time step kept, compute the position of
    the rod and the two ends of each spring.
3.  **Animate**: draw one frame with
    [`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
    and
    [`geom_segment()`](https://ggplot2.tidyverse.org/reference/geom_segment.html),
    and let `gganimate` step through them with
    [`transition_manual()`](https://gganimate.com/reference/transition_manual.html).

The code here is also in `examples/animate-regression.R` and
`examples/animate-pca.R` in the package source. The last sections apply
the same recipe to a whole [network of springs](#a-network-of-springs),
and then use such a network to draw a map from a table of distances, by
[multidimensional
scaling](#multidimensional-scaling-a-map-from-distances).

## Regression: the physics of the rod

Write the rod as the line \\y = a + b \\ (x - \bar{x})\\. Centering
\\x\\ makes \\a\\ the height of the rod at its middle, \\\bar{x}\\, and
\\b\\ its slope. Each data point \\(x_i, y_i)\\ is attached to the rod
by a vertical spring, stretched by the residual \\ e_i = a + b \\ (x_i -
\bar{x}) - y_i \\ . \\

By Hooke’s law, spring \\i\\ pulls on the rod with force \\-k \\ e_i\\.
Summing over the springs gives a net **force**, which moves the rod up
or down, and a net **torque** about its middle, which rotates it: \\ F =
-k \sum_i e_i \\ , \qquad T = -k \sum_i (x_i - \bar{x}) \\ e_i \\ . \\
The rod is at rest when \\F = 0\\ and \\T = 0\\: these are the normal
equations, so the resting position is the least squares line.

To see the rod *move* there, we need Newton’s second law. With mass
\\M\\ and moment of inertia \\I\\, and a little friction, or
**damping**, \\c\\, that opposes the motion, \\ M \\ \ddot{a} = F - c \\
M \\ \dot{a} \\ , \qquad I \\ \ddot{b} = T - c \\ I \\ \dot{b} \\ , \\
where dots are derivatives with respect to time. Without damping, the
rod would oscillate forever about the least squares line; damping makes
the oscillations die out.

Because \\x\\ is centered, \\\sum_i (x_i - \bar{x}) = 0\\, so the force
depends only on \\a\\ and the torque only on \\b\\. The up-and-down
motion and the rotation are two independent damped oscillators.

## Simulating the motion

The simulation steps time forward in small increments, \\\Delta t\\. At
each step it computes the force and torque at the current position,
updates the velocities, and then updates the position using the *new*
velocities. This is the semi-implicit (or symplectic) Euler method; it
is as simple as the ordinary Euler method, but does not gain energy over
time, so the simulated rod doesn’t fly off.

``` r

simulate_rod <- function(x, y, a0, b0, k = 1, mass = 1, inertia = NULL,
                         damping = 0.35, dt = 0.05, steps = 600) {
  xc <- x - mean(x)
  if (is.null(inertia)) inertia <- mass * mean(xc^2)   # rod's moment of inertia
  a <- a0; b <- b0; va <- 0; vb <- 0
  out <- data.frame(step = 0:steps, time = (0:steps) * dt, a = NA_real_, b = NA_real_)
  for (s in 0:steps) {
    out$a[s + 1] <- a
    out$b[s + 1] <- b
    e <- (a + b * xc) - y                  # spring stretches (residuals)
    force  <- -k * sum(e)
    torque <- -k * sum(e * xc)
    # semi-implicit Euler, with damping
    va <- va + dt * (force / (length(x) * mass) - damping * va)
    vb <- vb + dt * (torque / (length(x) * inertia) - damping * vb)
    a <- a + dt * va
    b <- b + dt * vb
  }
  out
}
```

Some data, and a starting position for the rod: too high, and sloping
the wrong way.

``` r

set.seed(42)
n <- 10
df <- data.frame(x = sort(runif(n, 1, 10)))
df$y <- 2 + 0.8 * df$x + rnorm(n, sd = 1.2)
xbar <- mean(df$x)

rod <- simulate_rod(df$x, df$y, a0 = mean(df$y) + 3, b0 = -0.4)
```

The rod ends (very nearly) where least squares puts it:

``` r

fit <- lm(y ~ I(x - xbar), data = df)
rbind(rod = unlist(tail(rod[, c("a", "b")], 1)),
      lm  = coef(fit))
```

    ##         a      b
    ## rod 7.983 0.6872
    ## lm  7.988 0.6854

Before animating, it helps to look at the motion as time series. Figure
[1](#fig:reg-trace) shows the height and slope of the rod over time:
each oscillates about its least squares value (dashed), and the
oscillations die out.

``` r

trace <- rbind(data.frame(time = rod$time, param = "a (height)", value = rod$a),
               data.frame(time = rod$time, param = "b (slope)",  value = rod$b))
ls_vals <- data.frame(param = c("a (height)", "b (slope)"), value = coef(fit))

ggplot(trace, aes(time, value)) +
  geom_hline(data = ls_vals, aes(yintercept = value), linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 1) +
  facet_wrap(~ param, scales = "free_y") +
  labs(y = NULL) +
  theme_minimal(base_size = 14)
```

![Height (\$a\$) and slope (\$b\$) of the rod over time. The dashed
lines are the least squares
values.](animating-springs_files/figure-html/reg-trace-1.png)

Figure 1: Height (\\a\\) and slope (\\b\\) of the rod over time. The
dashed lines are the least squares values.

### Damping

The `damping` constant controls how quickly the motion dies out, not how
fast the rod swings. In `simulate_rod()` the rod’s mass is \\M = n m\\,
\\m\\ for each spring, and its moment of inertia is \\I = M \cdot
\overline{(x - \bar{x})^2}\\. Then both oscillators swing with the same
angular frequency, \\\omega = \sqrt{k/m}\\, whatever the data. Here \\k
= m = 1\\, so \\\omega = 1\\, a period of \\2 \pi \approx 6.3\\ time
units. With damping \\c\\ the amplitude decays as \\e^{-c t / 2}\\. With
\\c \< 2\omega\\ (underdamped), the rod overshoots and swings back and
forth; at \\c = 2 \omega\\ (critically damped) it moves to rest as fast
as possible without overshooting; with \\c \> 2 \omega\\ (overdamped) it
creeps there slowly (Figure [2](#fig:damping)).

``` r

damp <- do.call(rbind, lapply(c(0.1, 0.35, 2, 6), function(c) {
  r <- simulate_rod(df$x, df$y, a0 = mean(df$y) + 3, b0 = -0.4, damping = c)
  data.frame(time = r$time, b = r$b, damping = factor(c))
}))

ggplot(damp, aes(time, b, colour = damping)) +
  geom_hline(yintercept = coef(fit)[2], linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 1) +
  labs(y = "slope, b") +
  theme_minimal(base_size = 14)
```

![The slope of the rod over time, for four values of the damping
constant. The dashed line is the least squares
slope.](animating-springs_files/figure-html/damping-1.png)

Figure 2: The slope of the rod over time, for four values of the damping
constant. The dashed line is the least squares slope.

For an animation, a little underdamping looks most natural: enough
swinging to show the springs at work, and the rod comes to rest in a
reasonable time. The regression animation uses `damping = 0.35`.

## Laying out the frames

The simulation has 601 time steps; every 5th is enough for smooth
motion. Each frame needs one row per spring, with its two ends: the data
point \\(x_i, y_i)\\ and the point directly above or below it on the
rod. [`merge()`](https://rdrr.io/r/base/merge.html) with `by = NULL`
forms all combinations of frames and data points.

``` r

rod <- rod[rod$step %% 5 == 0, ]
rod$frame <- seq_len(nrow(rod))

springs <- merge(rod, df, by = NULL)
springs$yend <- springs$a + springs$b * (springs$x - xbar)

xr <- range(df$x) + c(-0.5, 0.5)            # the rod extends a little past the data
rods <- data.frame(frame = rod$frame,
                   x = xr[1], xend = xr[2],
                   y = rod$a + rod$b * (xr[1] - xbar),
                   yend = rod$a + rod$b * (xr[2] - xbar))
springs[springs$frame == 1, c("frame", "x", "y", "yend")]   # the springs in frame 1
```

    ##      frame     x      y   yend
    ## 1        1 2.212  3.642 12.794
    ## 122      1 3.575  6.674 12.248
    ## 243      1 5.672  6.424 11.410
    ## 364      1 6.776  9.843 10.968
    ## 485      1 6.913  7.455 10.913
    ## 606      1 7.346  9.442 10.740
    ## 727      1 7.629 10.847 10.627
    ## 848      1 8.474  7.113 10.289
    ## 969      1 9.233  9.052  9.985
    ## 1090     1 9.434  9.387  9.905

## Animating

A single frame is an ordinary `ggplot`: the least squares line (dashed)
for reference, the springs, the rod and the points. Adding
`transition_manual(frame)` makes `gganimate` draw one frame for each
value of `frame`, using only the rows of each layer’s data for that
frame. The data points and the reference line have no `frame` column, so
they appear in every frame.

``` r

p <- ggplot() +
  geom_abline(intercept = coef(fit)[1] - coef(fit)[2] * xbar,
              slope = coef(fit)[2], colour = "grey70", linetype = "dashed") +
  geom_spring(data = springs, aes(x = x, y = y, xend = x, yend = yend),
              colour = "blue", diameter = 3, shape = "coil") +
  geom_segment(data = rods, aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 2, lineend = "round") +
  geom_point(data = df, aes(x, y), size = 3, colour = "red") +
  labs(title = "Least squares by springs",
       subtitle = "The rod settles where the forces and torques of the springs balance",
       x = "x", y = "y") +
  theme_bw(base_size = 14) +
  transition_manual(frame)
```

[`transition_manual()`](https://gganimate.com/reference/transition_manual.html)
is the right choice here, rather than
[`transition_time()`](https://gganimate.com/reference/transition_time.html)
or
[`transition_states()`](https://gganimate.com/reference/transition_states.html):
those *interpolate* between frames, but our frames already come from the
simulation. [`animate()`](https://gganimate.com/reference/animate.html)
renders the frames; `end_pause` holds the last frame for a moment before
the GIF loops.

``` r

animate(p, nframes = nrow(rod) + 30, fps = 20, width = 600, height = 450,
        end_pause = 30, units = "px", renderer = gifski_renderer())
```

![Least squares by springs,
animated.](animating-springs_files/figure-html/reg-anim-1.gif)

Figure 3: Least squares by springs, animated.

To save the animation to a file, use
`anim_save("least-squares-springs.gif", anim)` on the result of
[`animate()`](https://gganimate.com/reference/animate.html).

## Principal components

For principal components the springs are attached **perpendicular** to
the rod, and their feet slide freely along it. The springs’ forces
balance only when the rod passes through the centroid, so we can fix the
rod there and let it only rotate. If the rod makes angle \\\theta\\ with
the \\x\\ axis, the centered point \\(x_i, y_i)\\ has its foot at
position \\p_i\\ along the rod and is at perpendicular distance \\d_i\\
from it: \\ p_i = x_i \cos \theta + y_i \sin \theta \\ , \qquad d_i =
-x_i \sin \theta + y_i \cos \theta \\ . \\ The springs exert a torque
\\T = k \sum_i d_i \\ p_i\\ about the centroid. This is zero when the
rod lies along either eigenvector of the covariance matrix; the rod is
stable only along the first.

``` r

simulate_pca_rod <- function(xc, yc, theta0, k = 1, inertia = NULL,
                             damping = 0.15, dt = 0.05, steps = 1100) {
  if (is.null(inertia)) inertia <- mean(xc^2 + yc^2)  # rod's moment of inertia
  theta <- theta0; omega <- 0
  out <- data.frame(step = 0:steps, theta = NA_real_)
  for (s in 0:steps) {
    out$theta[s + 1] <- theta
    p <-  xc * cos(theta) + yc * sin(theta)    # position of the foot along the rod
    d <- -xc * sin(theta) + yc * cos(theta)    # perpendicular stretch of each spring
    torque <- k * sum(d * p)
    # semi-implicit Euler, with damping
    omega <- omega + dt * (torque / (length(xc) * inertia) - damping * omega)
    theta <- theta + dt * omega
  }
  out
}
```

The data are correlated, and the rod starts at a large angle from the
first principal component. It must not start exactly on the second,
where it would balance, precariously, and never move.

``` r

set.seed(1234)
n <- 15
z1 <- rnorm(n)
dp <- data.frame(x = 5 + 2 * z1 + 0.6 * rnorm(n),
                 y = 4 + 1.2 * z1 + 0.6 * rnorm(n))
xbar <- mean(dp$x)
ybar <- mean(dp$y)
xc <- dp$x - xbar
yc <- dp$y - ybar

pc1 <- prcomp(cbind(xc, yc))$rotation[, 1]
theta_pc1 <- atan2(pc1[2], pc1[1])
theta_pc1 <- (theta_pc1 + pi / 2) %% pi - pi / 2   # same line, angle in [-pi/2, pi/2)

rod <- simulate_pca_rod(xc, yc, theta0 = theta_pc1 + 1.3)
c(rod = tail(rod$theta, 1), pc1 = unname(theta_pc1)) * 180 / pi   # final angle, in degrees
```

    ##   rod   pc1 
    ## 25.24 25.80

The frames are laid out as before. The foot of each spring is the
projection of its point on the rod.

``` r

rod <- rod[rod$step %% 5 == 0, ]
rod$frame <- seq_len(nrow(rod))

springs <- merge(rod, dp, by = NULL)
p <- (springs$x - xbar) * cos(springs$theta) + (springs$y - ybar) * sin(springs$theta)
springs$xend <- xbar + p * cos(springs$theta)
springs$yend <- ybar + p * sin(springs$theta)

half <- 1.15 * max(sqrt(xc^2 + yc^2))           # half-length of the rod
rods <- data.frame(frame = rod$frame,
                   x = xbar - half * cos(rod$theta), xend = xbar + half * cos(rod$theta),
                   y = ybar - half * sin(rod$theta), yend = ybar + half * sin(rod$theta))
```

[`coord_equal()`](https://ggplot2.tidyverse.org/reference/coord_fixed.html)
matters here: perpendicular springs only look perpendicular when the two
axes have the same scale.

``` r

p <- ggplot() +
  geom_abline(intercept = ybar - tan(theta_pc1) * xbar, slope = tan(theta_pc1),
              colour = "grey70", linetype = "dashed") +
  geom_spring(data = springs, aes(x = x, y = y, xend = xend, yend = yend),
              colour = "blue", diameter = 3, shape = "coil") +
  geom_segment(data = rods, aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 2, lineend = "round") +
  geom_point(data = dp, aes(x, y), size = 3, colour = "red") +
  annotate("point", x = xbar, y = ybar, size = 4, shape = 21, fill = "white", stroke = 1.5) +
  coord_equal(xlim = xbar + c(-1, 1) * half, ylim = ybar + c(-1, 1) * half * 0.75) +
  labs(title = "Principal components by springs",
       subtitle = "With springs perpendicular to the rod, it settles on the first PC",
       x = "x", y = "y") +
  theme_bw(base_size = 14) +
  transition_manual(frame)

animate(p, nframes = nrow(rod) + 30, fps = 20, width = 600, height = 500,
        end_pause = 30, units = "px", renderer = gifski_renderer())
```

![Principal components by springs,
animated.](animating-springs_files/figure-html/pca-anim-1.gif)

Figure 4: Principal components by springs, animated.

## Things to try

- Start the PCA rod very close to the second principal component, e.g.,
  `theta0 = theta_pc1 + pi/2 + 0.01`. It balances there for a while
  before falling away towards the first.
- Give the regression springs different stiffnesses, for weighted least
  squares: in `simulate_rod()`, use `sum(w * e)` and `sum(w * e * xc)`
  for the force and torque, and map `weight = w` in
  [`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md).
  The rod settles on the weighted least squares line.
- Change `damping` and `steps`. With less damping the rod swings longer;
  increase `steps` so it still comes to rest before the animation ends.
- Apply the same recipe to the mean of a sample, or to the bivariate
  centroid.

## A network of springs

The rods above have one or two degrees of freedom. The same recipe works
for a whole network of masses joined by springs, each mass free to move
in the plane. This example is adapted from a small R simulation [posted
on
Mastodon](https://mastodon.social/@safest_integer/115128042642307128).
The code is in `vignettes/R/spring-network.R` in the package source; the
chunks below are read from that file.

### The physics

Start with \\n = 20\\ masses at random positions, and join them with
random springs until every mass has at least two. Each spring has
stiffness \\k\\ and rest length \\d_0 = 1\\. Three forces act on mass
\\i\\, at position \\\mathbf{x}\_i\\:

- **Springs** (Hooke’s law). A spring joining \\i\\ and \\j\\, of length
  \\d\_{ij} = \\ \mathbf{x}\_i - \mathbf{x}\_j \\\\, pulls \\i\\ towards
  \\j\\ when it is stretched (\\d\_{ij} \> d_0\\) and pushes it away
  when it is compressed, with force \\ -k \\ (d\_{ij} - d_0) \\
  \mathbf{e}\_{ij} , \\ where \\\mathbf{e}\_{ij} = (\mathbf{x}\_i -
  \mathbf{x}\_j) / d\_{ij}\\ is the unit vector from \\j\\ to \\i\\.
  Mass \\j\\ feels the equal and opposite force.
- **Repulsion.** Every pair of masses, joined or not, pushes apart with
  force \\q / d\_{ij}^2\\ along \\\mathbf{e}\_{ij}\\, like electric
  charges of the same sign. It is weak (\\q = 0.05\\), but without it
  the network can satisfy all its springs by folding masses on top of
  each other.
- **Damping**, \\-c \\ \mathbf{v}\_i\\, a drag proportional to the
  velocity, so that the network comes to rest.

By Newton’s second law, the acceleration of mass \\i\\ is the total
force divided by its mass \\m\\. The spring and repulsion forces are the
downhill gradient of the potential energy \\ U = \sum\_{\text{springs}}
\tfrac{k}{2} (d\_{ij} - d_0)^2 + \sum\_{\text{pairs}} \frac{q}{d\_{ij}}
, \\ and damping steadily removes energy, so the network slides down
into a minimum of \\U\\: a configuration where the forces on every mass
balance. It is a *local* minimum, which one depends on where the masses
start.

### Force-directed graph layout

This is, in essence, the *force-directed* (or “spring embedder”) method
for drawing network graphs. Eades (1984) proposed treating the nodes of
a graph as rings and its edges as springs, with a repulsive force
between nodes that are not joined, and letting the system move to a
state of minimal energy. Fruchterman and Reingold (1991) refined this
into the widely used algorithm that bears their names: connected nodes
attract, all pairs of nodes repel, and the layout is the configuration
where these forces balance. Edges end up of roughly equal length, and
nodes are spread out without overlapping.

The forces differ in detail. Fruchterman and Reingold use an attraction
proportional to \\d^2\\ and a repulsion proportional to \\1/d\\, and
rather than simulating motion they move each node a limited distance in
the direction of its net force, shrinking that limit as the layout
cools. Here the springs obey Hooke’s law, so the network moves as a real
physical system would, which is what makes it worth animating. Network
packages such as **igraph** (`layout_with_fr()`) and **ggraph** use the
Fruchterman–Reingold algorithm to lay out graphs.

### Simulation

`make_network()` creates the random network, storing each spring once as
a row \\(i, j)\\ of `edges`.

``` r

# n masses at random positions in a `size` x `size` square, joined by random
# springs until every mass has at least two. Each spring is one row of
# `edges`, with i < j.
make_network <- function(n = 20, size = 3, seed = 42) {
  set.seed(seed)
  x0 <- matrix(runif(2 * n, 0, size), n, 2)
  cc <- replicate(n, integer(0), simplify = FALSE)
  while (any(lengths(cc) < 2)) {
    i <- sample(n, 1)
    j <- sample((1:n)[-i], 1)
    cc[[i]] <- unique(c(cc[[i]], j))
    cc[[j]] <- unique(c(cc[[j]], i))
  }
  edges <- do.call(rbind, lapply(seq_len(n), \(i) cbind(i = i, j = cc[[i]])))
  edges <- edges[edges[, "i"] < edges[, "j"], , drop = FALSE]
  list(x0 = x0, edges = edges)
}
```

[`network_accel()`](https://friendly.github.io/ggsprings/reference/network_accel.md)
computes the acceleration of all masses at once: the spring forces from
`edges`, and the repulsion from the matrices of differences between all
pairs.

``` r

# Acceleration of every mass: spring forces (Hooke's law), repulsion between
# all pairs of masses, and damping.
network_accel <- function(xx, vv, edges,
                          k = 1, d0 = 1, q = 0.05, m = 1, damping = 0.5) {
  n <- nrow(xx)
  # springs: force on i is -k (d - d0) times the unit vector from j to i;
  # j gets the opposite force
  vd <- xx[edges[, "i"], , drop = FALSE] - xx[edges[, "j"], , drop = FALSE]
  dd <- sqrt(rowSums(vd^2))
  ff <- -k * (dd - d0) * vd / dd
  ftot <- rowsum(rbind(ff, -ff), c(edges[, "i"], edges[, "j"]), reorder = TRUE)
  fspring <- matrix(0, n, 2)
  fspring[as.integer(rownames(ftot)), ] <- ftot
  # repulsion, all pairs: force q / d^2 along the line joining them
  dx <- outer(xx[, 1], xx[, 1], "-")
  dy <- outer(xx[, 2], xx[, 2], "-")
  d3 <- (dx^2 + dy^2)^1.5
  diag(d3) <- Inf
  frepel <- q * cbind(rowSums(dx / d3), rowSums(dy / d3))
  (fspring + frepel) / m - damping * vv
}
```

[`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)
steps through time as for the rods, keeping the positions every 5 steps.
[`network_springs()`](https://friendly.github.io/ggsprings/reference/network_springs.md)
and
[`network_masses()`](https://friendly.github.io/ggsprings/reference/network_springs.md)
turn those into data frames with one row per spring or mass, per step.
Each spring gets its `stretch`, \\d\_{ij} - d_0\\, used to colour it.

``` r

# Semi-implicit Euler: update the velocities, then the positions with the new
# velocities. Keep the positions every `every` steps, and at the last step.
simulate_network <- function(net, dt = 0.02, steps = 2500, every = 5, ...) {
  xx <- net$x0
  vv <- 0 * xx
  frames <- list(`0` = xx)
  for (step in seq_len(steps)) {
    vv <- vv + dt * network_accel(xx, vv, net$edges, ...)
    xx <- xx + dt * vv
    if (step %% every == 0 || step == steps) frames[[as.character(step)]] <- xx
  }
  frames
}
```

``` r

# Data frames for plotting: one row per spring, and one row per mass, for each
# kept step. `stretch` is how far each spring is from its rest length.
network_springs <- function(frames, edges, d0 = 1) {
  do.call(rbind, Map(function(xx, step) {
    xi <- xx[edges[, "i"], , drop = FALSE]
    xj <- xx[edges[, "j"], , drop = FALSE]
    data.frame(step = as.integer(step),
               x = xi[, 1], y = xi[, 2], xend = xj[, 1], yend = xj[, 2],
               stretch = sqrt(rowSums((xi - xj)^2)) - d0)
  }, frames, names(frames)))
}
network_masses <- function(frames) {
  do.call(rbind, Map(function(xx, step)
    data.frame(step = as.integer(step), x = xx[, 1], y = xx[, 2]),
    frames, names(frames)))
}

# Springs coloured by stretch: red stretched, blue compressed. The colours
# saturate beyond |stretch| = 1, so the small stretches at the end still show.
stretch_colours <- list(
  scale_colour_gradient2(low = "blue", mid = "grey40", high = "red",
                         limits = c(-1, 1), oob = scales::squish,
                         name = "stretch (d - d0)"),
  guides(colour = guide_colourbar(
    direction = "horizontal",
    theme = theme(legend.title.position = "top",
                  legend.key.width = unit(4, "cm"))))
)
```

``` r

net <- make_network(n = 20, seed = 42)
frames <- simulate_network(net, steps = 2500)
springs <- network_springs(frames, net$edges)
masses  <- network_masses(frames)
```

### Snapshots

The snapshots in Figure [5](#fig:network-snapshots) show the network
settling. At the start the masses are packed into a \\3 \times 3\\
square, and most springs are stretched (red). They pull the masses
together, overshoot into a tangle of compressed (blue) springs, and then
the network unfolds and relaxes. At rest most springs are a little
stretched, holding the network together against the repulsion.

``` r

show <- c(0, 50, 150, 400, 2500)
snap <- function(d) transform(d[d$step %in% show, ],
                              step = factor(step, levels = show,
                                            labels = paste("step", show)))
ggplot(snap(springs), aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend, colour = stretch),
              diameter = 2, coils = 5, linewidth = 0.6) +
  geom_point(data = snap(masses), size = 2.5) +
  stretch_colours +
  facet_wrap(~ step, nrow = 1) +
  coord_equal() +
  theme_void() +
  theme(strip.text = element_text(size = 12),
        legend.position = "bottom")
```

![A random network of springs settling to equilibrium. Springs are
coloured by how far they are stretched (red) or compressed
(blue).](animating-springs_files/figure-html/network-snapshots-1.png)

Figure 5: A random network of springs settling to equilibrium. Springs
are coloured by how far they are stretched (red) or compressed (blue).

### Animation

For the animation, keep every 15th time step. `transition_manual(step)`
shows one frame per step; the scales are shared by all the frames, so
the view stays fixed while the network moves.

``` r

# every third kept step (every 15 time steps), and the last
keep <- unique(c(seq(0, 2500, by = 15), 2500))
p <- ggplot(springs[springs$step %in% keep, ], aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend, colour = stretch),
              diameter = 2.5, coils = 6, linewidth = 0.7) +
  geom_point(data = masses[masses$step %in% keep, ], size = 4) +
  stretch_colours +
  coord_equal() +
  theme_void(base_size = 14) +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5)) +
  labs(title = "step {current_frame}") +
  transition_manual(step)
```

``` r

animate(p, nframes = length(keep) + 30, fps = 15, width = 600, height = 650,
        end_pause = 30, units = "px", renderer = gifski_renderer())
```

![A network of springs,
animated.](animating-springs_files/figure-html/network-gif-1.gif)

Figure 6: A network of springs, animated.

### Exercise: Network parameters

To explore further, try a different `seed` or more masses in
`make_network()`, set `q = 0` to see the network collapse onto itself,
or lower `damping` to watch it oscillate for longer. The complete code
is in
[`vignettes/R/spring-network.R`](https://github.com/friendly/ggsprings/blob/master/vignettes/R/spring-network.R).

### Exercise: unequal masses

So far every mass is the same, \\m = 1\\. **What happens if the masses
differ?** Generalize the simulation so that each mass \\m_i\\ is drawn
at random from a uniform distribution, \\m_i \sim U\[1, 5\]\\.

- Where in the code does the mass enter? What needs to change so that
  each mass has its own \\m_i\\?
- How do the forces on each mass change? How does its acceleration
  change?
- Does the network take longer to settle? Do you need more `steps`?
- Does it come to rest in the same configuration as with equal masses?
  Why, or why not? (Hint: what determines the equilibrium, and what
  determines the path the network takes to get there?)
- Show the masses in the plots, for example by mapping the size of each
  point to \\m_i\\. (Hint:
  [`scale_size_area()`](https://ggplot2.tidyverse.org/reference/scale_size.html)
  makes the *area* of each point proportional to its mass.)

If you get stuck, you can peek at
[`examples/network-masses.R`](https://github.com/friendly/ggsprings/blob/master/examples/network-masses.R)
in the package source. It uses the package’s own
[`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)
and
[`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md),
which take a `mass` for each node, to run the same network with equal
and with unequal masses, and compares how fast they settle and where
they come to rest.

### Exercise: Spring aesthetics

The animation draws the springs as plain zigzags, and where many of them
cross in the middle of the network they merge into a tangle.
[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
can draw springs in other styles (see the vignette [Drawing
Springs](https://friendly.github.io/ggsprings/articles/drawing-springs.md)).
**Redraw the animation with helical springs and a white outline**, and
see whether it is easier to follow.

- Which layer in the `network-anim` code draws the springs? Add
  `shape = "helix"` and `outline.colour = "white"` to it. What happens
  where two springs cross? (Hint: the springs are drawn one at a time,
  each on top of its own outline.)
- With the current `linewidth = 0.7` the helix is hard to see. Try
  thicker springs, e.g. `linewidth = 1.1` and `diameter = 3`. Why does a
  helix need a thicker line than a zigzag? (Hint: half of each turn is
  faded; see `back.alpha`.)
- Draw the masses as open circles,
  `geom_point(shape = 21, fill = "white")`, so that the springs visibly
  attach to them. Why does the order of the layers matter?
- At step 0 most springs are stretched a lot. How does a stretched helix
  look, compared with a compressed one? Which shapes, `"zigzag"`,
  `"wave"`, `"coil"` or `"helix"`, make it easiest to compare how far
  different springs are stretched?
- The springs are coloured by `stretch`, from blue to red. Try an
  outline in a contrasting colour, such as `"grey30"`. Why would a red
  outline be a poor choice here?
- Other aesthetics can show the stretch too. Try mapping `linewidth` or
  `diameter` to `abs(stretch)`. Which mapping shows the forces in the
  springs best?
- The GIF gets larger with these styles (more detail in each frame). To
  keep it small, keep fewer frames (e.g. `seq(0, 2500, by = 20)`) or
  reduce `width` and `height` in
  [`animate()`](https://gganimate.com/reference/animate.html).

## Multidimensional scaling: a map from distances

Here is an old puzzle. You are given only the table of distances between
some cities, and no map. Can you draw the map? This is the problem of
*multidimensional scaling* (MDS): place \\n\\ points in the plane so
that the distances \\d\_{ij}\\ between them match the given
dissimilarities \\\delta\_{ij}\\ as closely as possible. The usual least
squares criterion is the (raw) *stress* (Kruskal 1964), \\ \text{stress}
= \sum\_{i \< j} (d\_{ij} - \delta\_{ij})^2 . \\

Compare this with the potential energy of the spring network above. With
no repulsion (\\q = 0\\), the energy is \\\sum \tfrac{k}{2} (d\_{ij} -
d_0)^2\\ over the springs. So if we

- join **every pair** of points with a spring (a complete graph),
- make the **rest length** of each spring the given dissimilarity, \\d_0
  = \delta\_{ij}\\, and
- turn the **repulsion off**, \\q = 0\\,

then the energy of the network is just \\\tfrac{k}{2} \times\\ stress.
The network settles where the stress is (locally) smallest: the springs
compute least squares MDS. Each spring pulls its two cities together
when the map puts them too far apart, and pushes them apart when it puts
them too close.

The same idea is used to draw graphs. Kamada and Kawai (1989) joined
every pair of nodes by a spring whose rest length is the number of edges
on the shortest path between them, a close relative of the
force-directed layouts above.

### Simulation

The data set `eurodist` gives the road distances (in km) between 21
European cities. In thousands of km, these are the rest lengths of \\21
\times 20 / 2 = 210\\ springs.
[`combn()`](https://rdrr.io/r/utils/combn.html) lists every pair once.

The network section above used functions written out for that example.
The package has its own versions
([`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)
and friends, which take one `d0` per spring), so remove the local ones
first.

``` r

rm(simulate_network, network_springs, network_masses)

D <- as.matrix(eurodist) / 1000         # 1000s of km
city <- labels(eurodist)
n <- nrow(D)
edges <- t(combn(n, 2))                 # all 210 pairs
delta <- D[edges]                       # their distances: the rest lengths

set.seed(1)
net <- spring_network(edges, x0 = matrix(runif(2 * n, 0, 3), n, 2))
sim <- simulate_network(net, k = 1, d0 = delta, q = 0, damping = 1,
                        steps = 20000, tol = 1e-5)
sim
```

    ## Simulated spring network: 21 masses, 210 springs
    ## Came to rest after 1409 steps (time 28.18); 283 steps recorded

The cities start at random positions in a \\3 \times 3\\ square, and
come to rest after about 1400 steps.

### A map of Europe

Only the distances enter the stress, so the map can come out rotated or
reflected: nothing in the data says which way is north. To draw it the
usual way up, rotate (and if need be reflect) the whole simulation,
every step, by the one rigid motion that best lines the final map up
with the classical MDS solution from
[`cmdscale()`](https://rdrr.io/r/stats/cmdscale.html), itself turned so
that Lisbon is west of Athens and Stockholm north of it. This is a
Procrustes rotation; it moves the map but changes none of its distances.

``` r

target <- cmdscale(eurodist / 1000)
if (target["Lisbon", 1] > target["Athens", 1])    target[, 1] <- -target[, 1]
if (target["Stockholm", 2] < target["Athens", 2]) target[, 2] <- -target[, 2]

last <- as.matrix(network_masses(sim, "last")[c("x", "y")])
ctr <- colMeans(last)
s <- svd(crossprod(sweep(last, 2, ctr), scale(target, scale = FALSE)))
rot <- s$u %*% t(s$v)
xy <- sweep(as.matrix(sim$positions[c("x", "y")]), 2, ctr) %*% rot
sim$positions$x <- xy[, 1]
sim$positions$y <- xy[, 2]
```

How good is the fit? Compare the stress of the spring solution with that
of classical MDS (Torgerson 1952):

``` r

stress <- function(X) sum((dist(X) - eurodist / 1000)^2)
c(springs   = stress(network_masses(sim, "last")[c("x", "y")]),
  classical = stress(cmdscale(eurodist / 1000)))
```

    ##   springs classical 
    ##     3.356     5.238

The springs do much better, and this is not luck. Classical MDS fits a
different criterion: it finds the points from the eigenvectors of a
matrix of inner products computed from the distances, which is quick and
has no local minima, but it is not a least squares fit *to the distances
themselves*. The springs are. In fact, starting the springs from other
random positions, or from the classical solution, gives the same stress,
and so does a general-purpose minimizer,
[`optim()`](https://rdrr.io/r/stats/optim.html). The **smacof** package
(de Leeuw and Mair 2009) is the standard tool for least squares MDS in
R; the springs are a physical way of seeing what it does.

Figure [7](#fig:mds-map) shows the result. It is a recognizable map of
Europe. The springs are drawn as faint lines, except for the most
strained ones, which are drawn as springs coloured by their stretch,
\\d\_{ij} - \delta\_{ij}\\.

``` r

fin <- network_springs(sim, "last")
cities <- network_masses(sim, "last")
cities$city <- city
strained <- fin[abs(fin$stretch) > 0.25, ]

ggplot(fin, aes(x, y)) +
  geom_segment(aes(xend = xend, yend = yend), colour = "grey80", linewidth = 0.3) +
  geom_spring(aes(xend = xend, yend = yend, colour = stretch), data = strained,
              diameter = 2.5, coils = 8, linewidth = 0.8) +
  geom_point(data = cities, size = 2.5) +
  geom_text(aes(label = city), data = cities, vjust = -0.9, size = 3.5) +
  scale_colour_gradient2(low = "blue", mid = "grey40", high = "red",
                         limits = c(-0.85, 0.85), name = "stretch\n(1000 km)") +
  coord_equal(clip = "off") +
  theme_void()
```

![A map of 21 European cities, from Lisbon and Gibraltar in the
southwest to Stockholm in the north and Athens in the southeast, joined
by 210 faint grey lines. Eight springs are highlighted: Athens-Rome,
Lisbon-Lyons and Copenhagen-Hook of Holland are stretched (red);
Cologne-Geneva is strongly compressed (blue); Rome-Vienna,
Cherbourg-Stockholm, Cherbourg-Lisbon and Athens-Gibraltar are slightly
compressed.](animating-springs_files/figure-html/mds-map-1.png)

Figure 7: Least squares MDS of the road distances between European
cities, by springs. Springs with stretch greater than 250 km are drawn
as springs: red when the map puts the cities farther apart than the
data, blue when closer.

### What the springs show

The strained springs are where no flat map can fit the data. Here are
the six most strained, with the distances in km:

``` r

top <- head(fin[order(-abs(fin$stretch)), ], 6)
data.frame(from = city[top$from], to = city[top$to],
           data = 1000 * top$d0, map = round(1000 * top$length),
           stretch = round(1000 * top$stretch))
```

    ##         from              to data  map stretch
    ## 1    Cologne          Geneva 1662  853    -809
    ## 2     Athens            Rome  817 1624     807
    ## 3     Lisbon           Lyons 1178 1765     587
    ## 4 Copenhagen Hook of Holland  269  696     427
    ## 5       Rome          Vienna 1209  892    -317
    ## 6  Cherbourg       Stockholm 2196 1885    -311

Some of these point to errors in the data, not in the map. A road can
never be shorter than the straight line between its ends, yet the
distance given for Copenhagen–Hook of Holland, 269 km, is well under the
great-circle distance of about 690 km; Athens–Rome (817 vs. about 1050
km) and Lisbon–Lyons (1178 vs. about 1390 km) are too short as well.
Cologne–Geneva, at 1662 km, is about three times the straight-line
distance of about 530 km. The other distances pull these cities to where
they belong, and the springs between them are left stretched or
compressed. A spring that cannot relax is a residual you can see.

### Animation

The animation shows the map forming. All 210 springs are drawn, with
their transparency mapped to the size of the stretch, so that the
springs fade as they relax and only the strained ones remain.

Most of the motion is in the first few hundred steps; after about step
300 the map hardly changes. So rather than keep steps at equal
intervals, space them equally on a log scale: take 50 values from 5 to
the last step, round each to the nearest step that was recorded (every
5th), and add step 0. Near the start several values round to the same
step, which leaves 40 steps: close together while the map is forming,
far apart as it settles.

``` r

recorded <- unique(sim$positions$step)
want <- 10^seq(log10(5), log10(sim$steps), length.out = 50)
keep <- unique(c(0, sapply(want, \(s) recorded[which.min(abs(recorded - s))])))
keep
```

    ##  [1]    0    5   10   15   20   25   30   35   40   45   50   55   65   70   80
    ## [16]   90  100  110  125  140  160  175  200  225  250  280  315  355  395  445
    ## [31]  500  560  630  705  790  890 1000 1120 1255 1409

``` r

sp <- network_springs(sim, steps = keep)
ms <- network_masses(sim, steps = keep)
ms$city <- city[ms$node]

p <- ggplot(sp, aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend, colour = stretch, alpha = abs(stretch)),
              diameter = 1.5, coils = 6, linewidth = 0.4) +
  geom_point(data = ms, size = 2.5) +
  geom_text(aes(label = city), data = ms, vjust = -0.9, size = 3.5) +
  scale_colour_gradient2(low = "blue", mid = "grey40", high = "red",
                         limits = c(-1, 1), oob = scales::squish,
                         name = "stretch (1000 km)") +
  scale_alpha(range = c(0.1, 1), limits = c(0, 0.5), oob = scales::squish,
              guide = "none") +
  coord_equal(clip = "off") +
  theme_void(base_size = 14) +
  theme(legend.position = "bottom") +
  labs(title = "step {current_frame}") +
  transition_manual(step)
```

The animation runs slowly, at 5 frames per second, so that you can
follow each change.

``` r

animate(p, nframes = length(keep) + 10, fps = 5, width = 600, height = 650,
        end_pause = 10, units = "px", renderer = gifski_renderer())
```

![Animation. 21 cities start in a tangle of red and blue springs in a
small square, fly apart, and settle into a map of Europe; the springs
fade as they relax, leaving a few strained ones, such as Athens-Rome and
Cologne-Geneva.](animating-springs_files/figure-html/mds-gif-1.gif)

Figure 8: Multidimensional scaling by springs, animated: the cities of
Europe find their places from random starting positions.

### Exercise: Multidimensional scaling

- **Sammon mapping.** Classical stress is dominated by the long
  distances: a 10% error in Athens–Gibraltar costs far more than one in
  Brussels–Cologne. Sammon (1969) weighted each squared error by
  \\1/\delta\_{ij}\\; the related weights \\1/\delta\_{ij}^2\\ (used by
  Kamada and Kawai (1989)) make the criterion depend only on *relative*
  errors, \\\sum ((d\_{ij} - \delta\_{ij}) / \delta\_{ij})^2\\. In the
  springs, a weight is just a stiffness: use `k = 1 / delta^2`. How does
  the map change? Which springs are now the most strained?

- **Fix the data.** Remove the four suspect springs (the rows of `edges`
  for those pairs) and run the simulation again. How much does the
  stress fall? Removing a spring is how the springs handle a *missing*
  distance, something
  [`cmdscale()`](https://rdrr.io/r/stats/cmdscale.html) cannot do.

- **Starting positions.** Try other seeds, or start from
  [`cmdscale()`](https://rdrr.io/r/stats/cmdscale.html). Do you always
  reach the same map? Least squares MDS can have local minima. When
  would you expect them?

- **Other data.** `UScitiesD` gives the distances between 10 US cities.
  Apply the same steps. Is the map better or worse than for Europe, and
  why?

- **Non-metric MDS** (Kruskal 1964) asks only that the map distances be
  in the same *order* as the dissimilarities. In spring terms, the rest
  lengths are no longer fixed: they too are fitted, as the monotone
  (isotonic) regression of the \\d\_{ij}\\ on the \\\delta\_{ij}\\. How
  would you alternate between moving the cities and resetting the rest
  lengths?

## References

de Leeuw, Jan, and Patrick Mair. 2009. “Multidimensional Scaling Using
Majorization: SMACOF in R.” *Journal of Statistical Software* 31 (3):
1–30. <https://doi.org/10.18637/jss.v031.i03>.

Eades, Peter. 1984. “A Heuristic for Graph Drawing.” *Congressus
Numerantium* 42: 149–60.

Fruchterman, Thomas M. J., and Edward M. Reingold. 1991. “Graph Drawing
by Force-Directed Placement.” *Software: Practice and Experience* 21
(11): 1129–64. <https://doi.org/10.1002/spe.4380211102>.

Kamada, Tomihisa, and Satoru Kawai. 1989. “An Algorithm for Drawing
General Undirected Graphs.” *Information Processing Letters* 31 (1):
7–15. <https://doi.org/10.1016/0020-0190(89)90102-6>.

Kruskal, Joseph B. 1964. “Multidimensional Scaling by Optimizing
Goodness of Fit to a Nonmetric Hypothesis.” *Psychometrika* 29 (1):
1–27. <https://doi.org/10.1007/BF02289565>.

Sammon, John W. 1969. “A Nonlinear Mapping for Data Structure Analysis.”
*IEEE Transactions on Computers* C-18 (5): 401–9.
<https://doi.org/10.1109/T-C.1969.222678>.

Torgerson, Warren S. 1952. “Multidimensional Scaling: I. Theory and
Method.” *Psychometrika* 17 (4): 401–19.
<https://doi.org/10.1007/BF02288916>.
