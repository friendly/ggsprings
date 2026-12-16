# Least Squares by Squares

## Introduction

The name says it: *least squares*. Legendre (1805), who published the
method first (see Stigler 1981 for the history), called it *la méthode
des moindres quarrés*, and the squares he meant were numbers, \\e_i^2\\.
But a squared number is also the area of a square. Draw a square on each
residual, with the residual as one side, and its area is \\e_i^2\\. The
total area of the squares is the residual sum of squares, \\ \text{RSS}
= \sum_i e_i^2 \\ , \\ and the least squares line is the line whose
squares have the smallest total area.

This vignette takes that picture literally. It is the third of three
pictures of a fitting criterion in **ggsprings**:

| picture             | geom                                                                                        | criterion                 | each residual contributes   |
|---------------------|---------------------------------------------------------------------------------------------|---------------------------|-----------------------------|
| springs             | [`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)   | least squares             | energy \\\tfrac12 k e_i^2\\ |
| strings and weights | [`geom_residual_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md) | least absolute deviations | \\T\\\lvert e_i\rvert\\     |
| squares             | [`geom_residual_squares()`](https://friendly.github.io/ggsprings/reference/geom_squares.md) | least squares             | area \\e_i^2\\              |

The springs and the squares show the same criterion, once as energy and
once as area. The squares also lead to a question the springs answer by
physics: how do you *find* the line of least area? The normal equations
give it in one step. Gradient descent finds it by walking downhill, and
an animation of that walk, with the squares shrinking as the line moves,
was the inspiration for this vignette ([an animation by @matheorems on
X](https://x.com/matheorems/status/2131828409051595209)).

## Squares on the residuals

[`geom_residual_squares()`](https://friendly.github.io/ggsprings/reference/geom_squares.md)
fits a line, with any `method` and `formula` as in
[`geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html),
and draws a square on each residual. Figure [1](#fig:squares-intro)
shows the regression of `mpg` on `wt` for the `mtcars` data.

``` r
p <- ggplot(mtcars, aes(wt, mpg)) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
  geom_residual_squares(method = lm, formula = y ~ x) +
  geom_point()
rss <- layer_data(p, 2)$rss[1]
p + labs(subtitle = sprintf("Total area = RSS = %.1f", rss))
```

![A square on each residual from the least squares line. The area of
each square is the squared residual, and the total area is the residual
sum of
squares.](least-squares-squares_files/figure-html/squares-intro-1.png)

Figure 1: A square on each residual from the least squares line. The
area of each square is the squared residual, and the total area is the
residual sum of squares.

A few things about how the squares are drawn:

- Each square is built on its residual, the segment from the fitted
  point to the observation, and opens towards the middle of the panel
  (`side = "inward"`), so that squares rarely run off its edge.
  `side = "right"`, `"left"` and `"alternate"` are the other choices.
- The squares are sized in mm when the plot is drawn, so they are square
  whatever the scales of `x` and `y` and the shape of the plot.
- The largest squares are drawn first, so that the small ones stay
  visible on top. The fill is quite transparent; overlapping squares
  look darker.
- The stat computes the total area as the variable `rss`, which
  [`layer_data()`](https://ggplot2.tidyverse.org/reference/ggplot_build.html)
  returns, here for the subtitle.

The two cars at the top left, the Fiat 128 and the Toyota Corolla, have
the largest squares. Of 32 squares, these two make up 32% of the total
area.

The stat also computes `side`, whether each observation is `"above"` or
`"below"` the line. Mapping it to `color` colors the outline of each
square, and its faded fill, by the side of the line (Figure
[2](#fig:squares-side)). A `fill` mapped instead is faded the same way,
to `fill.alpha`.

``` r
ggplot(mtcars, aes(wt, mpg)) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE, color = "grey30") +
  geom_residual_squares(aes(color = after_stat(side)), method = lm, formula = y ~ x) +
  geom_point() +
  scale_color_manual(values = side_colors)
```

![Squares colored by the side of the least squares line. The sum of the
residuals above the line equals the sum below, but the areas need not
balance: here the squares above the line have more
area.](least-squares-squares_files/figure-html/squares-side-1.png)

Figure 2: Squares colored by the side of the least squares line. The sum
of the residuals above the line equals the sum below, but the areas need
not balance: here the squares above the line have more area.

Above the line, the total area is 166.1, from 15 squares; below, it is
112.2, from 17. What least squares balances is the residuals, \\\sum e_i
= 0\\, not their squares: a few large residuals on one side are balanced
by many small ones on the other.

## Any other line has more area

The least squares line has the smallest total area of any line. Figure
[3](#fig:other-lines) compares it with two other lines for twelve points
with one outlier (the data of the [LAD
vignette](https://friendly.github.io/ggsprings/articles/least-absolute-deviations.md)):
a line that is too flat, and the least absolute deviations line.

``` r
set.seed(1757)
dat <- data.frame(x = 1:12)
dat$y <- 2 + 0.5 * dat$x + rnorm(12, sd = 0.4)
dat$y[11] <- dat$y[11] + 6                     # an outlier

lines <- list("Least squares" = coef(lm(y ~ x, data = dat)),
              "Too flat"      = c(mean(dat$y) - 0.2 * mean(dat$x), 0.2),
              "LAD"           = coef(quantreg::rq(y ~ x, data = dat)))
d3 <- do.call(rbind, lapply(names(lines), function(m)
  data.frame(line = m, x = dat$x, y = dat$y, yhat = lines[[m]][1] + lines[[m]][2] * dat$x)))
area <- tapply((d3$y - d3$yhat)^2, d3$line, sum)[names(lines)]
d3$line <- factor(d3$line, levels = names(lines),
                  labels = sprintf("%s: area = %.1f", names(lines), area))
d3$side <- ifelse(d3$y > d3$yhat, "above", "below")

ggplot(d3, aes(x, yhat, xend = x, yend = y)) +
  geom_line(color = "grey30", linewidth = 1) +
  geom_squares(aes(color = side)) +
  geom_point(aes(y = y)) +
  facet_wrap(~ line) +
  scale_color_manual(values = side_colors, guide = "none") +
  labs(y = "y")
```

![Squares on the residuals from three lines, for the same twelve points.
The least squares line (left) has the smallest total area. The LAD line
(right) leaves the outlier's square huge: least squares pays a little
more on every other point to shrink that one. Orange squares are above
the line, blue
below.](least-squares-squares_files/figure-html/other-lines-1.png)

Figure 3: Squares on the residuals from three lines, for the same twelve
points. The least squares line (left) has the smallest total area. The
LAD line (right) leaves the outlier’s square huge: least squares pays a
little more on every other point to shrink that one. Orange squares are
above the line, blue below.

The squares make the cost of an outlier plain. Its square grows with the
*square* of its residual, so least squares tilts the line towards it to
shrink it, at the price of slightly larger squares everywhere else. The
LAD line, held by strings that pull the same at any length, ignores the
size of the outlier’s residual, and its total area is larger. [Least
Absolute Deviations by Weights and
Strings](https://friendly.github.io/ggsprings/articles/least-absolute-deviations.html#strings-resist-outliers)
tells that story with strings; here it is told with areas.

## Energy and area

A spring stretched by \\e_i\\, with stiffness \\k\\, stores the energy
\\\tfrac12 k e_i^2\\ (see [Hooke’s Law, potential energy and
force](https://friendly.github.io/ggsprings/articles/least-squares.html#hookes-law-potential-energy-and-force)
in “Least Squares by Springs”). That is exactly \\k/2\\ times the area
of the square on the same residual. So the rod held by springs, which
comes to rest where the total energy is least, comes to rest on the line
of least total area. Figure [4](#fig:energy-area) draws both: each
spring lies along one side of its square.

``` r
set.seed(42)
d10 <- data.frame(x = sort(runif(10, 1, 10)))
d10$y <- 2 + 0.8 * d10$x + rnorm(10, sd = 1.2)
ggplot(d10, aes(x, y)) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE, color = "grey20") +
  geom_residual_squares(method = lm, formula = y ~ x) +
  geom_residual_springs(method = lm, formula = y ~ x, color = red) +
  geom_point(size = 2.5)
```

![Springs and squares on the same residuals. The energy stored in each
spring is proportional to the area of its square, so the springs'
resting place, the line of least energy, is the line of least
area.](least-squares-squares_files/figure-html/energy-area-1.png)

Figure 4: Springs and squares on the same residuals. The energy stored
in each spring is proportional to the area of its square, so the
springs’ resting place, the line of least energy, is the line of least
area.

## The surface of total area

Every line has a total area, so the RSS is a surface over the possible
lines. Write a line as \\ y = a + b\\(x - \bar{x}) \\ , \\ so that \\a\\
is its height at \\\bar x\\ and \\b\\ its slope, as in the article
[Animating
Springs](https://friendly.github.io/ggsprings/articles/animating-springs.html#regression-the-physics-of-the-rod).
Then the total area separates into a part that depends only on \\a\\ and
a part that depends only on \\b\\: \\ \text{RSS}(a, b) = n\\(a -
\bar{y})^2 + S\_{xx}\\(b - \hat{b})^2 + \text{RSS}\_{\min} \\ , \\ where
\\S\_{xx} = \sum (x_i - \bar x)^2\\ and \\\hat b\\ is the least squares
slope. The contours of the surface are ellipses with their axes along
\\a\\ and \\b\\ (Figure [5](#fig:rss-surface), left). With the usual
intercept in place of \\a\\ (right), the ellipses are tilted, because a
change of slope moves the line everywhere except at \\x = 0\\.

``` r
xbar <- mean(d10$x); xc <- d10$x - xbar
fit <- lm(y ~ xc, data = d10)
rss_ab <- function(a, b) sum((d10$y - a - b * xc)^2)
g <- expand.grid(a = seq(4, 12, length.out = 150), b = seq(-0.6, 2, length.out = 150))
g$rss <- mapply(rss_ab, g$a, g$b)
g$intercept <- g$a - g$b * xbar
brk <- sum(resid(fit)^2) + c(1, 5, 15, 40, 80, 160, 320)
# filled bands between the contours, more opaque towards the bottom of the surface
shade <- function(data = NULL, mapping = NULL, max_alpha = 0.45) list(
  geom_contour_filled(mapping, data = data, breaks = c(0, brk)),
  scale_fill_manual(values = alpha(green, seq(max_alpha, 0.03, length.out = length(brk))),
                    guide = "none"))
p_a <- ggplot(g, aes(a, b, z = rss)) +
  shade() +
  geom_contour(breaks = brk, color = green) +
  annotate("point", x = coef(fit)[1], y = coef(fit)[2], shape = 4, size = 3.75) +
  labs(x = "height of the line at mean x", y = "slope")
g2 <- expand.grid(intercept = seq(-6, 10, length.out = 150), b = seq(-0.6, 2, length.out = 150))
g2$rss <- mapply(function(i, b) sum((d10$y - i - b * d10$x)^2), g2$intercept, g2$b)
p_i <- ggplot(g2, aes(intercept, b, z = rss)) +
  shade() +
  geom_contour(breaks = brk, color = green) +
  annotate("point", x = coef(fit)[1] - coef(fit)[2] * xbar, y = coef(fit)[2], shape = 4, size = 3.75) +
  labs(x = "intercept", y = "slope")
patchwork::wrap_plots(p_a, p_i)
```

![Contours of the total area (RSS) over the possible lines, for the ten
points of Figure \\ref(fig:energy-area). Left: by the height of the line
at the mean of x, and its slope; the ellipses have their axes along the
two parameters. Right: by the usual intercept and slope; the ellipses
are tilted. The shading deepens towards the bottom of the surface; the
cross is the least squares
line.](least-squares-squares_files/figure-html/rss-surface-1.png)

Figure 5: Contours of the total area (RSS) over the possible lines, for
the ten points of Figure [4](#fig:energy-area). Left: by the height of
the line at the mean of x, and its slope; the ellipses have their axes
along the two parameters. Right: by the usual intercept and slope; the
ellipses are tilted. The shading deepens towards the bottom of the
surface; the cross is the least squares line.

The bottom of the surface is where both slopes of the surface are zero:
\\\sum e_i = 0\\ and \\\sum (x_i - \bar x)\\e_i = 0\\. These are the
normal equations, which give the least squares line in one step, the
same conditions as the balance of force and torque on the rod held by
springs.

## Walking downhill: gradient descent

Gradient descent finds the bottom of the surface without solving the
normal equations. Start with any line. At each step, find the direction
in which the total area falls fastest (the negative of the gradient) and
move the line a little that way. The method is old: Cauchy (1847)
proposed it for astronomical calculations, the same problems that had
led Legendre and Gauss to least squares. It is now the workhorse for
fitting models with millions of parameters, for which the normal
equations are out of reach.

For a line, each step changes \\a\\ and \\b\\ by amounts proportional to
\\ \sum_i e_i \quad \text{and} \quad \sum_i (x_i - \bar x)\\ e_i \\ , \\
the same sums as the force and the torque on the rod. Below, each step
is divided by the curvature of the surface in its direction (\\n\\ for
\\a\\, \\S\_{xx}\\ for \\b\\), times a `rate`. With `rate = 1` a single
step would land on the answer; with a smaller rate, the line creeps
towards it.

``` r
# One row per step: the line (a, b), its total area, and the stage
descend <- function(x, y, a0, b0, path = c("descent", "staged"), rate = 0.25,
                    momentum = 0, tol = 1e-3, max_steps = 1000) {
  path <- match.arg(path)
  momentum <- rep_len(momentum, 2)
  xc <- x - mean(x); n <- length(x); sxx <- sum(xc^2)
  a <- a0; b <- b0; va <- 0; vb <- 0
  stage <- if (path == "staged") "intercept" else "both"
  rows <- list()
  for (s in 0:max_steps) {
    e <- y - (a + b * xc)
    rows[[s + 1]] <- data.frame(step = s, a = a, b = b, rss = sum(e^2), stage = stage)
    ga <- rate * sum(e) / n
    gb <- rate * sum(e * xc) / sxx
    if (stage %in% c("both", "intercept")) { va <- momentum[1] * va + ga; a <- a + va }
    if (stage %in% c("both", "slope"))     { vb <- momentum[2] * vb + gb; b <- b + vb }
    still_a <- abs(ga) < tol && abs(va) < tol
    still_b <- abs(gb) < tol && abs(vb) < tol
    if (stage == "intercept" && still_a) stage <- "slope"
    else if ((stage == "slope" && still_b) || (stage == "both" && still_a && still_b)) break
  }
  do.call(rbind, rows)
}
```

Figure [6](#fig:gd-snapshots) shows six steps of plain gradient descent,
starting from a line that is too high and tilted the wrong way. The
squares shrink at every step, and the line settles on the least squares
line.

``` r
gd <- descend(d10$x, d10$y, a0 = mean(d10$y) + 4, b0 = -0.4)
snaps <- gd[gd$step %in% c(0, 1, 2, 4, 8, max(gd$step)), ]
d5 <- merge(snaps, d10, by = NULL)
d5$yhat <- d5$a + d5$b * (d5$x - xbar)
d5$lab <- sprintf("step %d: area = %.1f", d5$step, d5$rss)
d5$lab <- factor(d5$lab, levels = unique(d5$lab[order(d5$step)]))
d5$side <- ifelse(d5$y > d5$yhat, "above", "below")
ggplot(d5, aes(x, yhat, xend = x, yend = y)) +
  geom_abline(intercept = coef(fit)[1] - coef(fit)[2] * xbar, slope = coef(fit)[2],
              color = "grey50", linetype = "dashed") +
  geom_line(linewidth = 1) +
  geom_squares(aes(color = side)) +
  geom_point(aes(y = y), size = 1.5) +
  facet_wrap(~ lab) +
  scale_color_manual(values = side_colors, guide = "none") +
  coord_cartesian(ylim = range(d10$y) + c(-3, 4)) +
  labs(y = "y")
```

![Gradient descent: six steps of the walk downhill. The total area falls
at every step, to the least squares value. Orange squares are above the
line, blue below: the first line is too high, so every point is below
it; at the end the residuals above and below
balance.](least-squares-squares_files/figure-html/gd-snapshots-1.png)

Figure 6: Gradient descent: six steps of the walk downhill. The total
area falls at every step, to the least squares value. Orange squares are
above the line, blue below: the first line is too high, so every point
is below it; at the end the residuals above and below balance.

### Momentum: overshooting and swinging back

Plain gradient descent creeps. The **heavy-ball** method of Polyak
(1964) adds momentum: each step keeps a fraction `momentum` of the step
before, as a ball rolling downhill keeps its speed. With enough momentum
the line overshoots, swings back, and settles, and the total area can
grow for a while on the way. It is often faster, and it is more fun to
watch.

### One parameter at a time

Because the surface separates into a part in \\a\\ and a part in \\b\\,
the two can also be found *one at a time* (coordinate descent): first
move the line up and down until it passes through the centroid \\(\bar
x, \bar y)\\, then turn it about the centroid. Neither stage disturbs
the other, so each settles on its parameter’s least squares value, and
the second never has to undo the first. Figure [7](#fig:gd-paths) shows
the paths of three walks on the contours of the surface, all with the
default `rate = 0.25` used in Figure [6](#fig:gd-snapshots).

``` r
runs <- list(
  "plain descent"                   = descend(d10$x, d10$y, mean(d10$y) + 4, -0.4),
  "staged, momentum 0.7 / 0.9"      = descend(d10$x, d10$y, mean(d10$y) + 4, -0.4,
                                              path = "staged", momentum = c(0.7, 0.9)),
  "both together, momentum 0.9"     = descend(d10$x, d10$y, mean(d10$y) + 4, -0.4,
                                              momentum = 0.9))
paths <- do.call(rbind, lapply(names(runs), function(m) cbind(walk = m, runs[[m]])))
paths$walk <- factor(paths$walk, levels = names(runs),
                     labels = sprintf("%s (%d steps)", names(runs), sapply(runs, nrow) - 1))
ggplot(paths, aes(a, b)) +
  shade(g, aes(a, b, z = rss), max_alpha = 0.25) +
  geom_contour(data = g, aes(a, b, z = rss), breaks = brk, color = alpha(green, 0.5),
               linewidth = 0.3) +
  geom_path(color = blue) +
  geom_point(size = 0.8, color = blue) +
  annotate("point", x = coef(fit)[1], y = coef(fit)[2], shape = 4, size = 3.75) +
  facet_wrap(~ walk) +
  labs(x = "height of the line at mean x", y = "slope")
```

![Three walks to the same line, on the contours of the total area. Plain
gradient descent goes straight to the bottom (its steps are scaled by
the curvature). Staged descent with momentum first moves the line up and
down, then swings its slope. Descent with momentum on both overshoots
along the straight path and swings
back.](least-squares-squares_files/figure-html/gd-paths-1.png)

Figure 7: Three walks to the same line, on the contours of the total
area. Plain gradient descent goes straight to the bottom (its steps are
scaled by the curvature). Staged descent with momentum first moves the
line up and down, then swings its slope. Descent with momentum on both
overshoots along the straight path and swings back.

An animation of the staged walk with momentum shows the squares, the
path on the surface, and the total area at each step. It is shown below
in the [version of this vignette on the package
website](https://friendly.github.io/ggsprings/articles/least-squares-squares.html#momentum-overshooting-and-swinging-back),
and left out of the installed package to keep it small. The code is in
[`examples/animate-gd-squares.R`](https://github.com/friendly/ggsprings/blob/master/examples/animate-gd-squares.R)
in the package source, where `path` and `momentum` can be changed.

![Animation in three panels. Left: ten red points with a thick black
line, starting too high and tilted down, with a square on each residual,
orange for points above the line and blue for points below; the dashed
least squares line is shown for comparison. The line first moves down
without turning, overshooting and swinging back, then turns about the
centroid, again overshooting, and settles on the dashed line as the
squares shrink; at first every point is below the line, and at the end
the points are on both sides. A label gives the step, the stage, the
height and slope of the line and the total area, which falls from
235.87. Top right: the path of the line on elliptical contours of the
total area, first horizontal, then vertical, ending at the cross marking
the least squares line. Bottom right: the total area against the step
number, falling to the least squares value
(dashed).](figures/gd-squares-staged.gif)

Figure 8: Staged gradient descent with momentum: the line moves up and
down, then swings in slope, and settles on the least squares line.
Orange squares are above the line, blue below.

### Springs or squares?

The rod held by springs and gradient descent with momentum are closer
than they look. In the simulation of the rod in [Animating
Springs](https://friendly.github.io/ggsprings/articles/animating-springs.html#simulating-the-motion),
each time step updates the velocity of the rod by the force (or torque)
and damps it by a factor \\1 - c\\\Delta t\\, then moves the rod by its
velocity. That is the heavy-ball update, with the force as the negative
gradient of the energy and \\\text{momentum} = 1 - c\\\Delta t\\. Light
damping is high momentum: the rod swings, as the line does with momentum
in Figure [7](#fig:gd-paths). So the physics of the springs and the
algorithm of the squares are the same walk downhill, on surfaces that
differ only by the factor \\k/2\\.

## Weighted least squares: rectangles

With case weights, observation \\i\\ contributes \\w_i e_i^2\\.
[`geom_residual_squares()`](https://friendly.github.io/ggsprings/reference/geom_squares.md)
draws it as a rectangle with the residual \\\lvert e_i \rvert\\ as one
side and \\w_i \lvert e_i \rvert\\ as the other, so its area is \\w_i
e_i^2\\ and it still shows the residual (Figure [9](#fig:wls)). In
springs, the weight is the stiffness of the spring (see [Weighted least
squares](https://friendly.github.io/ggsprings/articles/beyond-regression.html#weighted-least-squares)
in “Beyond Simple Regression”).

``` r
set.seed(3)
dw <- data.frame(x = 1:10, w = c(1, 1, 1, 3, 1, 1, 1, 1, 3, 1))
dw$y <- 2 + 0.8 * dw$x + rnorm(10, sd = 1.2)
ggplot(dw, aes(x, y, weight = w)) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
  geom_residual_squares(method = lm, formula = y ~ x) +
  geom_point(aes(color = factor(w)), size = 2.5) +
  scale_color_manual(values = c("1" = "black", "3" = red), name = "weight")
```

![Weighted least squares: two points, at x = 4 and x = 9, have weight 3.
Their rectangles are three times as wide as they are tall, so a weighted
point costs three times as much area for the same residual, and the line
passes closer to
them.](least-squares-squares_files/figure-html/wls-1.png)

Figure 9: Weighted least squares: two points, at x = 4 and x = 9, have
weight 3. Their rectangles are three times as wide as they are tall, so
a weighted point costs three times as much area for the same residual,
and the line passes closer to them.

## Perpendicular squares: principal components

[`geom_squares()`](https://friendly.github.io/ggsprings/reference/geom_squares.md)
works on any segment. With perpendicular residuals, the distances from
each point to a line, the squares tilt with the line, and their total
area is the criterion that the first principal component minimizes
(Figure [10](#fig:pca); compare [Principal
components](https://friendly.github.io/ggsprings/articles/beyond-regression.html#principal-components)
in “Beyond Simple Regression”). The areas are only comparable with
[`coord_equal()`](https://ggplot2.tidyverse.org/reference/coord_fixed.html),
when a unit is the same length on both axes.

``` r
X <- scale(mtcars[, c("wt", "mpg")])
v <- prcomp(X)$rotation[, 1]
proj <- (X %*% v) %*% t(v)
dp <- data.frame(x = proj[, 1], y = proj[, 2], xend = X[, 1], yend = X[, 2])
ggplot(dp, aes(x, y, xend = xend, yend = yend)) +
  geom_abline(slope = v[2] / v[1], intercept = 0, color = blue) +
  geom_squares(color = blue) +
  geom_point(aes(xend, yend)) +
  coord_equal() +
  labs(x = "weight (standardized)", y = "mpg (standardized)")
```

![Squares on the perpendicular distances to the first principal
component of standardized weight and mileage. Their total area is the
smallest of any line through the
centroid.](least-squares-squares_files/figure-html/pca-1.png)

Figure 10: Squares on the perpendicular distances to the first principal
component of standardized weight and mileage. Their total area is the
smallest of any line through the centroid.

## A caution: comparing areas across panels

A residual is drawn with a length set by the y scale of its panel, so
areas compare only when the y scale is the same. Within a panel it
always is; across facets it is only when the scales are fixed. With
`scales = "free_y"` each panel stretches its residuals differently
(Figure [11](#fig:free-scales)).

``` r
set.seed(11)
dg <- data.frame(group = rep(c("A", "B"), each = 15), x = rep(1:15, 2))
dg$y <- with(dg, ifelse(group == "A", 2 + 0.5 * x + rnorm(30, sd = 1),
                                      2 + 0.5 * x + rnorm(30, sd = 4)))
rss_g <- sapply(split(dg, dg$group), function(d) sum(resid(lm(y ~ x, d))^2))
dg$panel <- factor(sprintf("%s: area = %.0f", dg$group, rss_g[dg$group]))
base <- ggplot(dg, aes(x, y)) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
  geom_residual_squares(method = lm, formula = y ~ x) +
  geom_point(size = 1)
patchwork::wrap_plots(base + facet_wrap(~ panel) + labs(title = "fixed scales"),
                      base + facet_wrap(~ panel, scales = "free_y") + labs(title = "free y scales"))
```

![The same two fits with fixed y scales (left pair) and free y scales
(right pair). Group B is four times as noisy, so its total area is many
times that of group A (the panel labels give both). With fixed scales
its squares are much larger; with free scales, each panel stretches to
fit its own data, and the squares look about the same
size.](least-squares-squares_files/figure-html/free-scales-1.png)

Figure 11: The same two fits with fixed y scales (left pair) and free y
scales (right pair). Group B is four times as noisy, so its total area
is many times that of group A (the panel labels give both). With fixed
scales its squares are much larger; with free scales, each panel
stretches to fit its own data, and the squares look about the same size.

So: keep the y scales fixed when areas are to be compared, or put each
panel’s total area in its label, as here.

## Things to try

- Change `rate` in `descend()`. Above 1 the line overshoots; above 2 it
  diverges, and the squares grow without end. With one rate for \\a\\
  and \\b\\, not scaled by the curvature, which parameter limits the
  step size?
- Run gradient descent with the *usual* intercept and slope instead of
  \\a\\ and \\b\\. The contours are tilted (Figure
  [5](#fig:rss-surface), right): what does the path look like?
- Draw squares on the residuals from a LOESS smooth, or a quadratic:
  `geom_residual_squares(method = loess)`. Is the total area still the
  smallest of any curve of its kind?
- Color the squares by the side of the line for other data, or another
  `method`. When are the areas above and below the line nearly equal?
  (Hint: the difference is \\\sum e_i \lvert e_i \rvert\\; what makes it
  large?)

## References

Cauchy, Augustin-Louis. 1847. “Méthode générale pour la résolution des
systèmes d’équations simultanées.” *Comptes Rendus Hebdomadaires des
Séances de l’Académie des Sciences* 25: 536–38.

Legendre, Adrien-Marie. 1805. *Nouvelles méthodes pour la détermination
des orbites des comètes*. Paris: Firmin Didot.

Polyak, Boris T. 1964. “Some Methods of Speeding up the Convergence of
Iteration Methods.” *USSR Computational Mathematics and Mathematical
Physics* 4 (5): 1–17. <https://doi.org/10.1016/0041-5553(64)90137-5>.

Stigler, Stephen M. 1981. “Gauss and the Invention of Least Squares.”
*The Annals of Statistics* 9 (3).
<https://doi.org/10.1214/aos/1176345451>.
