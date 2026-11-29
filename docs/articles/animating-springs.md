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
`examples/animate-pca.R` in the package source.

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
