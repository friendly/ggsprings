# Least Absolute Deviations by Weights and Strings

In [Least Squares by
Springs](https://friendly.github.io/ggsprings/articles/least-squares.md),
a rod is pulled towards each observation by a spring, and it comes to
rest on the least squares line. A spring pulls harder the more it is
stretched, so the rod minimizes the sum of *squared* residuals. What if
every observation pulled with the *same* force, however far away it is?
Then the rod minimizes the sum of *absolute* residuals, \\ \sum_i
\|y_i - a - b x_i\| , \\ and comes to rest on the **least absolute
deviations** (LAD) line.

The two criteria are two ways of measuring the size of the vector of
residuals, \\\mathbf{e} = (e_1, \dots, e_n)\\. Least squares makes its
length, the \\L_2\\ norm \\\\ \mathbf{e} \\\_2 = \left( \sum_i e_i^2
\right)^{1/2}\\, as small as possible; LAD makes the \\L_1\\ norm \\\\
\mathbf{e} \\\_1 = \sum_i \|e_i\|\\ as small as possible. So least
squares is also called \\L_2\\ estimation (or \\L_2\\ regression), and
LAD is called \\L_1\\ estimation (or \\L_1\\ regression). Springs give
\\L_2\\; strings give \\L_1\\.

This vignette shows how to build such a pull from a weight, a string and
a ring, and what follows from it: the median, the LAD line, its
resistance to outliers, and its relation to springs. So, in the \\L_1\\
case,

> *Just connect your observations to what you want to estimate with
> **strings**, and bingo!, let the strings give the answer.*

## Some history

Least absolute deviations is *older* than least squares. In 1757, Roger
Boscovich wanted the line that best fitted five measurements of the
length of a degree of latitude, to find the shape of the earth. He asked
that the residuals sum to zero and that the sum of their absolute values
be as small as possible, and he found the solution by a geometric
argument.

Laplace took up the method, and later Edgeworth, who called it the
“plural median” for its link with the median. But it had no formula.
Least squares, published by Legendre in 1805 and by Gauss in 1809, led
to linear equations that anyone could solve, and it took over (Stigler
1986). Least absolute deviations came back in the 20th century, when
linear programming made it easy to compute and robust statistics gave a
reason to prefer it. Farebrother (1987) describes mechanical
representations of both the \\L_1\\ and the \\L_2\\ estimation problems.

## From springs to strings

A spring of stiffness \\k\\, stretched by the residual \\e_i = y_i -
(a + b x_i)\\, pulls the fitted point towards the observation with a
force \\k e_i\\, and stores the energy \\\tfrac{k}{2} e_i^2\\. We want a
connector that pulls with a constant force \\T\\ instead, whatever the
size of \\e_i\\, but always *towards* the observation.

Here is one that you could build. Tie a string to the fitted point, and
run it straight to a small **ring fixed at the observation**, \\(x_i,
y_i)\\. Pass the string through the ring, across to a pulley, and hang a
mass \\m\\ from its end (Figure [1](#fig:mechanism)).

- The tension in the string is the weight of the mass, \\T = m g\\,
  wherever the fitted point is.
- The string leaves the fitted point heading for the ring, so it always
  pulls the fitted point *towards the observation*: up when the fitted
  point is below it, down when it is above.
- The piece of string between the fitted point and the ring is
  \\\|e_i\|\\ long. As the fitted point moves away from the observation,
  it draws \\\|e_i\|\\ of string through the ring, and the mass rises by
  \\\|e_i\|\\ above its lowest position.

![Three panels, each with a vertical guide on which the fitted point, a
blue square, slides; the observation is an open circle on the guide.
Panel a: a blue spring joins the fitted point, below, to the
observation, with an upward arrow labelled force k e. Panel b: the
fitted point is below the observation; a string runs up from it to a
ring at the observation, then horizontally to a pulley and down to a
hanging mass m; an upward arrow is labelled force T = mg, and a double
arrow shows that the mass has risen by \|e\| above a dashed line marking
its lowest position. Panel c: the same, with the fitted point above the
observation and a downward arrow labelled force T = mg; the mass has
risen by the same
amount.](least-absolute-deviations_files/figure-html/mechanism-1.png)

Figure 1: A spring and a string. (a) A spring pulls the fitted point
(blue square) towards the observation (open circle) with a force
proportional to the residual. (b, c) A string runs from the fitted point
through a ring at the observation, over a pulley, to a hanging mass. It
pulls towards the observation with the constant force \\T = mg\\, from
below (b) or from above (c), and the mass rises by \\\|e\|\\ above its
lowest position (dashed line).

Taking the lowest position of the mass as the zero of energy, the
potential energy of connector \\i\\, and the force it exerts on the
fitted point, are \\ U_i = T \\ \|e_i\| , \qquad F_i = T \\
\operatorname{sgn}(e_i) \quad (e_i \ne 0) . \\ Doubling the distance
doubles the energy, but the pull stays the same. At \\e_i = 0\\ the
fitted point sits at the ring, and the energy has a corner. There the
ring itself can push or pull, so the force can take any value in \\\[-T,
T\]\\: whatever is needed to balance the other forces.

Figure [2](#fig:energy-force) compares the energy and force of a spring
and a string. It also shows a third kind of connector, which behaves
like a spring for small residuals and like a string for large ones. This
is Huber’s \\\psi\\ function, used in robust regression; see [Springs to
Try](https://friendly.github.io/ggsprings/articles/springs-to-try.html#robust-regression-springs-that-give-way).
A string is the limit of Huber’s spring as its range of springiness
shrinks to zero.

![Two panels against the residual e from -2.5 to 2.5. Left, energy: the
spring's is a parabola, the string's a V shape, and Huber's a parabola
near zero that becomes straight beyond plus and minus 1. Right, force:
the spring's is a straight line through the origin; the string's is a
step from -1 to +1 at zero, with a dotted vertical segment at zero;
Huber's follows the spring's line between -1 and 1 and is flat
beyond.](least-absolute-deviations_files/figure-html/energy-force-1.png)

Figure 2: Energy (left) and force (right) of a spring (least squares), a
string (least absolute deviations), and Huber’s connector, which is a
spring for \\\|e\| \le 1\\ and a string beyond. At \\e = 0\\ the force
of a string can take any value between \\-T\\ and \\T\\ (dotted).

## A horizontal rod finds the median

First let the rod move up and down while staying horizontal, at height
\\a\\, with a string to each observation. Every string pulls with the
same force \\T\\, up if its observation is above the rod and down if it
is below. So the net force on the rod is \\T\\ times (the number of
observations above \\-\\ the number below). The rod moves until these
balance: until as many observations are above it as below. That is the
**median**.

- With an odd number of observations, the rod comes to rest *at* the
  middle one. For the sample \\1, 3, 9\\, at height 3 the pulls from 1
  and 9 cancel, and the ring at 3 holds the rod in place (Figure
  [3](#fig:median-rod)). Moving 9 out to 13, or to 900, changes nothing:
  its string pulls no harder. Compare springs, whose rod would move from
  the mean, 4.33, to 5.67, or to 301.3.
- With an even number, the rod can rest anywhere between the two middle
  observations, where the pulls up and down cancel exactly. The minimum
  is not unique, just as the median of an even sample is any value
  between the two middle ones.

![Three panels. In each, a thick black horizontal rod slides between two
vertical guides. Strings run vertically from the rod to rings at heights
1, 3 and 9, then sideways over pulleys to small hanging weights. Panel
a: the rod is at 6.5; red arrows show two strings pulling down, to 1 and
3, and one pulling up, to 9. Panel b: the rod is at 3, on the ring at 3,
with one arrow down to 1 and one up to 9; a dashed blue line marks the
mean, 4.33. Panel c: the top ring is moved up to 13; the rod is still at
3 with the same two arrows, and the dashed mean line has moved up to
5.67.](least-absolute-deviations_files/figure-html/median-rod-1.png)

Figure 3: A horizontal rod, free to slide up and down between two
guides, is joined by strings to rings at the observations 1, 3 and 9.
Each string runs through its ring and over a pulley to a weight, so it
pulls the rod towards its ring with the same force \\T\\ (red arrows).
(a) Above the median, two strings pull down and one pulls up: the rod
moves down. (b) At the median, 3, the pulls from 1 and 9 cancel, and the
ring at 3 holds the rod. (c) Moving 9 out to 13 does not change its
pull, so the rod stays at 3. A rod on springs would rest at the mean
(dashed), which moves from 4.33 to 5.67.

The mean balances the *sizes* of the residuals, \\\sum e_i = 0\\; the
median balances only their *signs*. They are the \\L_2\\ and \\L_1\\
estimates of location.

## A tilting rod finds the LAD line

Now let the rod both move and tilt, so that its height at \\x_i\\ is
\\\hat{y}\_i = a + b x_i\\, with a string from each observation to the
rod. As in [Least Squares by
Springs](https://friendly.github.io/ggsprings/articles/least-squares.html#least-squares-regression),
think of the fitted points as collars that slide along the rod, held
vertical by guides, so that each string pulls straight up or down. With
the same mass on every string, the rod comes to rest at the minimum of
the total energy, \\ U(a, b) = T \sum_i \|y_i - a - b x_i\| , \\ which
is the least absolute deviations line.

At rest, both the forces and their torques must balance. Raising the rod
moves every fitted point by the same amount; tilting it moves the point
at \\x_i\\ in proportion to \\x_i\\. So \\ \sum_i F_i = 0 , \qquad
\sum_i x_i F_i = 0 , \\ the same two conditions as for springs (the
normal equations), with \\F_i = T \operatorname{sgn}(e_i)\\ in place of
\\F_i = k e_i\\. For an observation exactly on the line, \\F_i\\ is
whatever its ring supplies, between \\-T\\ and \\T\\. If the rings can
be given forces in that range that satisfy both equations, the line is
at the minimum of \\U\\, because \\U\\ is convex. (In the language of
optimization, these are the subgradient conditions.)

### An example

Take five points, four on the line \\y = 1 + 2x\\ and one far above it,
at \\x = 1\\:

``` r
x <- -2:2
y <- 1 + 2 * x + 6 * (x == 1)
```

Is \\y = 1 + 2x\\ the LAD line? Measure forces in units of \\T\\. The
point above pulls up with force 1. Let the rings at \\x = -2\\ and \\x =
2\\ pull down with forces \\1/4\\ and \\3/4\\, and the other two rings
do nothing. Then the forces sum to zero, \\1 - 1/4 - 3/4 = 0\\, and so
do their torques about \\x = 0\\, \\1 \times 1 + (-2)(-1/4) + 2 \\
(-3/4) = 0\\. Both conditions hold, with every ring force within \\\[-1,
1\]\\, so this is the LAD line. The outlier at \\x = 1\\ does not move
it at all.

### Finding the LAD line

There is no formula for the LAD line, but there is a simple fact that
makes it easy to find for small data sets. Some LAD line always passes
through (at least) **two of the data points**: at least two of the rings
hold the rod. (The minimum of \\U\\ is at a corner of a convex
polygon-shaped surface, and the corners are where two residuals are
zero.) So one way to find it is to try the line through every pair of
points and keep the best:

``` r
lad_line <- function(x, y) {
  pairs <- t(combn(length(x), 2))
  pairs <- pairs[x[pairs[, 1]] != x[pairs[, 2]], , drop = FALSE]
  b <- (y[pairs[, 2]] - y[pairs[, 1]]) / (x[pairs[, 2]] - x[pairs[, 1]])
  a <- y[pairs[, 1]] - b * x[pairs[, 1]]
  sad <- vapply(seq_along(a), function(k) sum(abs(y - a[k] - b[k] * x)), 0)
  c(intercept = a[which.min(sad)], slope = b[which.min(sad)])
}

lad <- lad_line(x, y)
ols <- coef(lm(y ~ x))
sad <- function(ab) sum(abs(y - ab[1] - ab[2] * x))
rbind(LAD = c(lad, sum_abs_resid = sad(lad)),
      OLS = c(ols, sum_abs_resid = sad(ols)))
```

    ##     intercept slope sum_abs_resid
    ## LAD       1.0   2.0           6.0
    ## OLS       2.2   2.6           8.4

With \\n\\ points there are \\n(n-1)/2\\ lines to try, which is fine for
a few hundred points. For larger problems, LAD is solved by linear
programming, as in the **quantreg** package, `quantreg::rq(y ~ x)`.

## Strings resist outliers

A spring pulls harder the farther away its observation is, so one wild
point can drag a least squares line a long way. A string pulls no harder
from far away than from nearby. Figure [4](#fig:ls-lad) shows this for
some made-up data: twelve points scattered about a line, with one
outlier.

``` r
set.seed(1757)
dat <- data.frame(x = 1:12)
dat$y <- 2 + 0.5 * dat$x + rnorm(12, sd = 0.4)
dat$y[11] <- dat$y[11] + 6                     # an outlier

ls_fit  <- coef(lm(y ~ x, data = dat))
lad_fit <- lad_line(dat$x, dat$y)
fits <- data.frame(method = c("Least squares, springs", "Least absolute deviations, strings"),
                   a = c(ls_fit[[1]], lad_fit[[1]]),
                   b = c(ls_fit[[2]], lad_fit[[2]]))
fits
```

    ##                               method     a      b
    ## 1             Least squares, springs 1.500 0.6627
    ## 2 Least absolute deviations, strings 2.018 0.4977

``` r
resid_df <- do.call(rbind, lapply(seq_len(nrow(fits)), function(k) {
  data.frame(method = fits$method[k], x = dat$x, y = dat$y,
             yend = fits$a[k] + fits$b[k] * dat$x)
}))
resid_df$method <- factor(resid_df$method, levels = fits$method)
fits$method <- factor(fits$method, levels = fits$method)
lad_ref <- data.frame(method = factor(fits$method[1], levels = levels(fits$method)),
                      a = fits$a[2], b = fits$b[2])

ggplot(resid_df, aes(x, y)) +
  geom_abline(aes(intercept = a, slope = b), data = lad_ref, color = red, linetype = "dotted") +
  geom_abline(aes(intercept = a, slope = b, color = method), data = fits, linewidth = 1) +
  geom_spring(aes(xend = x, yend = yend), data = subset(resid_df, method == levels(method)[1]),
              color = blue, diameter = 2.5, coils = 8) +
  geom_point(data = subset(resid_df, method == levels(method)[1]), size = 2.5) +
  geom_residual_strings(data = subset(resid_df, method == levels(method)[2]),
                        color = red, linewidth = 0.7) +
  facet_wrap(~ method) +
  scale_color_manual(values = c(blue, red), guide = "none") +
  theme_minimal(base_size = 13)
```

![Two panels of the same twelve points rising from left to right, with
one point, at x = 11, far above the rest. Left: the least squares line,
tilted up towards the outlier, with blue springs from each point to the
line; the outlier's spring is the longest. Right: the least absolute
deviations line, which passes through two of the points and follows the
bulk of the data. Red straight strings run from the line through an open
ring at each point to a small square weight, all the same size; the
outlier's string is long but drawn the same as the others. The rings at
the two points on the line are
filled.](least-absolute-deviations_files/figure-html/ls-lad-1.png)

Figure 4: Least squares (left) and least absolute deviations (right) for
twelve points with one outlier. The outlier’s spring pulls the least
squares line up towards it; its string pulls with no more force than any
other, and the LAD line stays with the bulk of the data. On the right,
each string runs through a ring at its observation to a weight; the
filled rings are the two points on the line, which hold it. The dotted
line on the left is the LAD line, for comparison.

The strings on the right are drawn by
[`geom_residual_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md).
Like
[`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md),
it fits a line to the data of its layer, here by
[`quantreg::rq()`](https://rdrr.io/pkg/quantreg/man/rq.html), which
gives the same LAD line as `lad_line()`, and draws each residual from
the line. Each string runs on through a ring at its observation to a
weight, whose area shows the string’s tension. All the weights here are
the same size, since every string pulls with the same force. A string of
zero length is drawn as a filled ring: that observation holds the line.
With
[`geom_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md)
you can draw strings between any pairs of points, as
[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
does for springs.

[Least Squares by
Squares](https://friendly.github.io/ggsprings/articles/least-squares-squares.html#any-other-line-has-more-area)
shows the same data with a square on each residual: the outlier’s square
grows with the square of its residual, which is why least squares gives
way to it, while the LAD line leaves it large.

There is a limit to this resistance. A string resists an outlier in
\\y\\, but an observation far out in \\x\\ still has a long lever arm:
its pull of \\T\\ has a large torque, and it can tilt the line. Like
least squares, LAD can be dragged by a single point of high leverage.

## Watching the rod settle

Figure [5](#fig:lad-strings-anim) puts the tilting rod in motion, for
the data of Figure [4](#fig:ls-lad). As in the animation in [Least
Squares by
Springs](https://friendly.github.io/ggsprings/articles/least-squares.html#least-squares-regression),
the rod is released from a wrong position, too high and tilted the wrong
way, and a little friction lets it come to rest. Here it is pulled by
strings instead of springs. The weights on the strings are filled orange
for points above the rod and blue for points below, and the label in the
corner keeps count.

Watch what moves the rod. At the start, 10 points are below it and 2
above, so it is pulled down with a net force of \\8T\\, whatever the
distances. That force stays the same as the rod comes down. So the rod
does not slow as it nears the points, as it would with springs, which
pull less as they shorten; it moves at a steady speed, set by the
friction. The net force changes only when the rod passes a point and
that string changes sides. The torque works the same way: it depends on
which side of the rod each point is on, and on its \\x\\, but not on how
far away it is.

The rod comes to rest with 5 points above, 5 below, and 2 on the rod
(the green rings). The ten other strings pull 5 up and 5 down, and here
their torques happen to balance as well. The two rings hold the rod
there: move or tip it, and at least one of their points leaves the rod,
and its string pulls the rod back. In general the ring forces, each
between \\-T\\ and \\T\\, take up whatever the other strings leave
unbalanced, as in the conditions above. The sum of the absolute
residuals falls from 52.4 to 9.16, the minimum. The outlier’s string is
the longest, but its weight is no heavier than the others, and the rod
ends on the LAD line (dashed), far from the least squares line (dotted).

A string’s pull, \\\pm T\\, jumps when its point crosses the rod, so a
rod pulled by perfect strings would chatter back and forth across the
points and never quite stop. In the simulation, each string’s pull is
smoothed to \\T \tanh(e_i / \epsilon)\\, with \\\epsilon = 0.003\\:
Huber’s connector, a string that is a very stiff spring within
\\\epsilon\\ of the rod. This lets the two points on the rod hold it,
with forces anywhere between \\-T\\ and \\T\\. The code for this is in
[`examples/animate-lad.R`](https://github.com/friendly/ggsprings/blob/master/examples/animate-lad.R),
using
[`geom_strings()`](https://friendly.github.io/ggsprings/reference/geom_strings.md)
and **gganimate**.

![Animation of a thick black rod above twelve data points, each shown as
a ring with a string to the rod and a square weight beyond it, orange
for points above the rod and blue for points below. The rod starts high
and tilted down to the right, moves down at a steady speed while
turning, overshoots a little and settles on the dashed least absolute
deviations line, passing through two points shown as green filled rings.
A label in the corner counts the points above, below and on the rod,
gives the net pull and direction of turning, and the sum of absolute
residuals, which falls from 52.38 to 9.16. A dotted red least squares
line, pulled up by an outlier at x = 11, is shown for
comparison.](figures/lad-strings.gif)

Figure 5: Least absolute deviations by strings, animated. The rod
(black) is pulled by strings with equal weights, and settles on the LAD
line (dashed), with two points on the rod (green rings). The label
counts the points above and below the rod, which alone set the net pull.

## Strings are springs that weaken as they stretch

A string’s pull, \\T \operatorname{sgn}(e_i)\\, is the same as the pull
of a spring with stiffness \\k_i = T / \|e_i\|\\: \\ k_i \\ e_i =
\frac{T}{\|e_i\|} \\ e_i = T \operatorname{sgn}(e_i) . \\ So a LAD fit
is a *weighted* least squares fit, with each spring’s stiffness
inversely proportional to its stretch. Distant points get weak springs
and nearby points stiff ones. Of course, the stretches depend on the
fit, so this suggests an iteration, *iteratively reweighted least
squares* (IRLS): fit by least squares, set the weights to \\w_i = 1 /
\|e_i\|\\, refit, and repeat. (A small floor on \\\|e_i\|\\ avoids
dividing by zero for points on the line.)

``` r
irls_lad <- function(x, y, iter = 30, floor = 1e-4) {
  fit <- lm(y ~ x)
  path <- data.frame(iter = 0, t(coef(fit)), sum_abs = sum(abs(resid(fit))))
  for (i in seq_len(iter)) {
    w <- 1 / pmax(abs(resid(fit)), floor)
    fit <- lm(y ~ x, weights = w)
    path <- rbind(path, data.frame(iter = i, t(coef(fit)), sum_abs = sum(abs(resid(fit)))))
  }
  names(path)[2:3] <- c("a", "b")
  list(fit = fit, weights = w, path = path)
}
res <- irls_lad(dat$x, dat$y)
res$path[c(1:4, 11, 31), ]
```

    ##    iter     a      b sum_abs
    ## 1     0 1.500 0.6627  13.309
    ## 2     1 1.859 0.5405   9.586
    ## 3     2 1.930 0.5209   9.269
    ## 4     3 1.948 0.5167   9.237
    ## 11   10 2.012 0.5040   9.186
    ## 31   30 2.018 0.4977   9.161

The sum of absolute residuals falls at each step, and the line converges
to the LAD line found above. Figure [6](#fig:irls-springs) draws the
result with
[`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md),
using the IRLS weights as the stiffness of each spring (the `weight`
aesthetic, relative to a spring of median stretch, and at most 3). The
springs to the two points on the line have zero length. The springs to
points near the line are stiff, drawn thick with few coils; the
outlier’s spring is weak, drawn thin with many coils, and pulls on the
line no harder than the others.

``` r
dat$fit <- fitted(res$fit)
e <- abs(dat$y - dat$fit)
dat$w <- median(e[e > 1e-3]) / pmax(e, 1e-3)    # stiffness relative to a spring of median stretch

ggplot(dat, aes(x, y)) +
  geom_abline(intercept = coef(res$fit)[1], slope = coef(res$fit)[2], color = red, linewidth = 1) +
  geom_spring(aes(xend = x, yend = fit, weight = pmin(w, 3)), color = blue,
              diameter = 2, coils = 4, linewidth = 0.6) +
  geom_point(size = 2.5) +
  theme_minimal(base_size = 13)
```

![Twelve points with the least absolute deviations line. Each point is
joined to the line by a spring: springs to points near the line are
short and thick with few coils, and the spring to the outlier at x = 11,
far above the line, is long, thin and finely
coiled.](least-absolute-deviations_files/figure-html/irls-springs-1.png)

Figure 6: The LAD line as springs of stiffness proportional to
\\1/\|e_i\|\\, after IRLS. Stiffer springs are drawn thicker and with
fewer coils; the spring to the outlier is long but weak, thin and finely
coiled.

## The bivariate median: Varignon’s frame

In [Least Squares by
Springs](https://friendly.github.io/ggsprings/articles/least-squares.html#bivariate-centroid),
springs from points in the plane to a single ring come to rest at the
centroid. Replace the springs with strings. Drill a hole in a table at
each data point \\\mathbf{x}\_i\\, pass a string through each hole, tie
all the strings together on top of the table, and hang a weight \\m_i\\
from each string below (Figure [7](#fig:varignon)). Each string pulls
the knot towards its hole with force \\m_i g\\, whatever its length, and
the knot comes to rest at the point \\\mathbf{v}\\ that minimizes \\
\sum_i m_i \\ \\ \mathbf{v} - \mathbf{x}\_i \\ , \\ the weighted sum of
the *Euclidean* distances to the data points. With equal weights, this
is the **[spatial
median](https://en.wikipedia.org/wiki/Geometric_median)**, or
Fermat–Weber point, a bivariate version of the median.

The device is known as **[Varignon’s
frame](https://en.wikipedia.org/wiki/Varignon_frame)**, after the
mathematician Pierre Varignon (1654–1722), who worked out how forces in
different directions combine. It is a mechanical computer for a problem
of location: where to put a warehouse or a factory so that the total
travel to a set of places it supplies or buys from, weighted by the
amount carried to or from each, is as small as possible. The holes are
the places, and the weights are the amounts. In operations research and
geography this is called the **[Weber
problem](https://en.wikipedia.org/wiki/Weber_problem)**, after the
economist Alfred Weber, who posed it in 1909 for the location of
industry. With three points and equal weights it goes back to Fermat,
who asked for the point whose distances to the corners of a triangle
have the smallest sum.

![Drawing of a green rectangular table seen in perspective, with five
small holes in it. A brown string runs from each hole across the table
top to a common knot, a red point labelled v. Below the table, a string
hangs from each hole with a blue ball on its end, labelled m1 to m5; the
balls are of different sizes.](figures/varignon-frame.png)

Figure 7: Varignon’s frame. Strings through holes at the points
\\\mathbf{x}\_i\\ in a table are tied together at \\\mathbf{v}\\, and
pulled by weights \\m_i\\ hanging below. *Image*: Ag2gaeh,
[Varignon-app.svg](https://commons.wikimedia.org/wiki/File:Varignon-app.svg),
[CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), via
Wikimedia Commons.

## Things to try

- **More data.** Try `lad_line()` on the third data set of Anscombe’s
  quartet (`anscombe$x3`, `anscombe$y3`), which lies on a line except
  for one outlier, and compare it with the least squares line and with
  the robust fits of [Springs to
  Try](https://friendly.github.io/ggsprings/articles/springs-to-try.html#robust-regression-springs-that-give-way).
  Or try `cars`, or `stackloss`.

- **Non-uniqueness.** Find a small data set whose LAD line is not
  unique. (Hint: what happens with the median of an even number of
  observations? Try four points.) What does the rod do then?

- **Quantile regression.** The median is the 50% point; other quantiles
  come from unequal pulls. If points above the line pull with force
  \\\tau\\ and points below with force \\1 - \tau\\, the line comes to
  rest at the \\\tau\\-th *regression quantile* (Koenker and Bassett
  1978): about a fraction \\\tau\\ of the points lie below it. How could
  you build this with weights and strings?

  **Hint**

  The energy to be minimized is \\\sum \rho\_\tau(e_i)\\, with
  \\\rho\_\tau(e) = \tau e\\ for \\e \ge 0\\ and \\(\tau - 1) e\\ for
  \\e \< 0\\. Check that \\\rho\_\tau(e) = \tfrac12 \|e\| + (\tau -
  \tfrac12) \\ e\\. The first term is a string with mass \\\tfrac12\\.
  The second is linear in \\e\\: a force that does not depend on where
  the observation is. What hangs from each fitted point to give a
  constant pull up (for \\\tau \> \tfrac12\\)? Modify `lad_line()` to
  minimize \\\sum \rho\_\tau(e_i)\\; the best line still passes through
  two of the points.

  To draw it, `geom_residual_strings(method.args = list(tau = 0.8))`
  fits the regression quantile with
  [`quantreg::rq()`](https://rdrr.io/pkg/quantreg/man/rq.html), and
  hangs weights of tension \\2\tau\\ on the strings from points above
  the line and \\2(1 - \tau)\\ on those below (doubled, so that \\\tau =
  \tfrac12\\ gives the LAD weights).

- **The spatial median.** Find the spatial median of the points in the
  bivariate centroid example, and compare it with the centroid and with
  the coordinate-wise medians. Then give the points unequal weights.

  **Hint**

  As for the LAD line, each string acts like a spring of stiffness \\m_i
  / d_i\\, where \\d_i\\ is its length. So iterate: start at the
  centroid, and move to the weighted mean of the points, with weights
  \\m_i / d_i\\. This is Weiszfeld’s algorithm (Weiszfeld 1937). Draw
  the strings from the knot to the points with
  `geom_strings(aes(weight = m))`, which hangs a weight of area
  proportional to \\m_i\\ on each, or as springs with `weight = m / d`.
  What happens if the knot lands exactly on a data point? (What would
  happen to the knot on the real table, if one weight were heavier than
  all the others together?)

## References

Farebrother, Richard William. 1987. “Mechanical Representations of the
\\L_1\\ and \\L_2\\ Estimation Problems.” In *Statistical Data Analysis
Based on the L1-Norm and Related Methods*, edited by Y. Dodge, 455–64.
Amsterdam: North-Holland.
<https://doi.org/10.1007/978-3-0348-8201-9_21>.

Koenker, Roger, and Gilbert Bassett. 1978. “Regression Quantiles.”
*Econometrica* 46 (1): 33–50. <https://doi.org/10.2307/1913643>.

Stigler, Stephen M. 1986. *The History of Statistics: The Measurement of
Uncertainty Before 1900*. Cambridge, MA: Belknap Press of Harvard
University Press.

Weiszfeld, Endre. 1937. “Sur Le Point Pour Lequel La Somme Des Distances
de \\n\\ Points Donnés Est Minimum.” *Tôhoku Mathematical Journal* 43:
355–86.
