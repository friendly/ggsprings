# Springs to Try: More Least Squares Problems

The other vignettes show a handful of least squares problems solved by
springs coming to rest: the mean, the centroid and simple regression in
[Least Squares by
Springs](https://friendly.github.io/ggsprings/articles/least-squares.md);
smoothers, weighted least squares and principal components in [Beyond
Simple
Regression](https://friendly.github.io/ggsprings/articles/beyond-regression.md);
and, in the article [Animating
Springs](https://friendly.github.io/ggsprings/articles/animating-springs.html),
a network of springs and multidimensional scaling.

There are many more. This vignette describes some of them, as problems
for you to try. For each one it explains the physical picture, what the
springs are and what they balance, and gives some hints. It does not
give the solutions: working them out, and finding a good way to *show*
them with `ggsprings`, is the fun part. If you solve one, or find
another, please share it in the [ggsprings
issues](https://github.com/friendly/ggsprings/issues) on GitHub.

## The recipe

Every problem here has the same shape. The quantity to be minimized is a
sum of squares, and each squared term is read as the potential energy of
a spring, \\\tfrac{k}{2} e^2\\, with stiffness \\k\\ and stretch \\e\\.
So:

1.  **Find the springs.** Write the criterion as \\\sum \tfrac{k_i}{2}
    e_i^2\\. Each term is a spring: what does it join, how stiff is it
    (\\k_i\\), and how far is it stretched (\\e_i\\)?
2.  **Find what moves.** Some things are fixed (usually the data), and
    some are free to move (a rod, beads, points). The free parts come to
    rest where the forces (and torques) of the springs balance: the
    normal equations.
3.  **Solve it.** Either compute the equilibrium directly, with the
    usual least squares algebra, or simulate the motion, as in
    [Animating
    Springs](https://friendly.github.io/ggsprings/articles/animating-springs.html),
    and watch the system find it.
4.  **Draw it.** Put the springs on the plot with
    [`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md).

The tools in `ggsprings` that you will find useful:

- [`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
  draws a spring between `(x, y)` and `(xend, yend)`. Its `weight`
  aesthetic is the stiffness: a stiffer spring is drawn thicker and with
  fewer coils. The vignette [Drawing
  Springs](https://friendly.github.io/ggsprings/articles/drawing-springs.md)
  shows the other ways to draw them.
- `geom_residual_springs(method = , formula = )` draws springs from the
  data to the fitted values of any model that
  [`geom_smooth()`](https://ggplot2.tidyverse.org/reference/geom_smooth.html)
  can fit.
- [`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)
  follows any network of masses and springs to rest, with a stiffness
  `k` and rest length `d0` for each spring and a `mass` for each node
  (set in
  [`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)).
  [`network_springs()`](https://friendly.github.io/ggsprings/reference/network_springs.md)
  and
  [`network_masses()`](https://friendly.github.io/ggsprings/reference/network_springs.md)
  give data frames for
  [`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
  and
  [`geom_point()`](https://ggplot2.tidyverse.org/reference/geom_point.html).
- [`examples/animate-regression.R`](https://github.com/friendly/ggsprings/blob/master/examples/animate-regression.R)
  simulates a rod pulled by springs, with its height and slope as the
  two things that move. It is a good starting point for problems with a
  rod.

## Smoothing: a chain of springs

Given points \\(x_i, y_i)\\, ordered by \\x\\, find a smooth sequence of
fitted values \\f_i\\ by minimizing \\ \sum_i (y_i - f_i)^2 + \lambda
\sum_i (f\_{i+1} - f_i)^2 . \\ The first sum asks the \\f_i\\ to be
close to the data; the second asks neighbours to be close to each other.
This is *Whittaker–Henderson graduation* (Whittaker 1923), used for a
century to smooth mortality tables, and rediscovered as a “perfect
smoother” (Eilers 2003).

**The physical picture.** Put a bead on a vertical wire at each \\x_i\\,
free to slide up and down. Join each bead to its data point by a spring
of stiffness 1 (the fit), and each bead to its neighbours by springs of
stiffness \\\lambda\\ (the smoothness). The chain of beads settles where
the two kinds of springs balance. \\\lambda\\ is literally a stiffness
knob.

Some questions to explore:

- What does the chain look like as \\\lambda \to 0\\? As \\\lambda \to
  \infty\\?
- Penalize *second* differences, \\\sum (f\_{i+1} - 2 f_i +
  f\_{i-1})^2\\, instead. Now the chain resists *bending* rather than
  stretching, like a flexible strip of wood or steel. What does it tend
  to as \\\lambda \to \infty\\? This is the cubic **smoothing spline**
  (Schoenberg 1964; Reinsch 1967). The name comes from the draftsman’s
  spline, a thin flexible strip held in place by lead weights (“ducks”)
  and used to draw smooth curves.
- Animate the chain over a range of \\\lambda\\, from the data to the
  smoothest curve.

Wood (2017) explains smoothing splines with just this picture: represent
the function \\f\\ by “a flexible strip (e.g. of wood) attached to the
data with vertical springs”, and vary the stiffness of the strip. The
strip settles where its bending energy plus the energy stored in the
springs is smallest, \\ \sum_i \\y_i - f(x_i)\\^2 + \lambda \int
f''(x)^2 \\ dx , \\ the continuous version of the second-difference
penalty above. As he notes, the springs here are idealized ones, with
zero energy at zero length. The penalty also links this problem to the
next one: penalized regression on a spline basis has the same form as
ridge regression, with a penalty matrix in place of the identity.

Data sets to try: `engine` in the **gamair** package (Wood 2017), the
wear of 19 engines against their size, which Wood uses for his strip of
wood; `Nile`, the annual flow of the river Nile from 1871 to 1970; or
`LakeHuron`.

**Hints**

- The neighbour springs have rest length zero. Why does their energy
  then depend only on \\f\_{i+1} - f_i\\, as long as the beads only move
  vertically?
- The equilibrium has a closed form. With \\\mathbf{D}\\ the matrix of
  first differences (try `diff(diag(n))`), setting the gradient to zero
  gives \\(\mathbf{I} + \lambda \mathbf{D}^\top \mathbf{D}) \\
  \mathbf{f} = \mathbf{y}\\. Use
  [`solve()`](https://rdrr.io/r/base/solve.html);
  `diff(diag(n), differences = 2)` gives second differences.
- Draw two layers of springs: the data springs, from \\(x_i, y_i)\\ to
  \\(x_i, f_i)\\, and the neighbour springs, from \\(x_i, f_i)\\ to
  \\(x\_{i+1}, f\_{i+1})\\, perhaps with `weight = lambda`. How do you
  show the stiffness of the neighbour springs when \\\lambda\\ is large?
- In `engine`, several engines have the same `size`, so two data springs
  pull on the same bead. What does a bead with two springs of stiffness
  1 do? (Hint: the mean of a sample.) You can merge tied points into
  one, at their mean, with a spring of stiffness equal to their number:
  the `weight` aesthetic again.
- Challenge: can you do this with
  [`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)?
  The data points would have to stay put while the beads move. (Hint:
  what does a very large `mass` do?) What goes wrong when the beads are
  free to move sideways too?

## Shrinkage: one more spring

**The mean, with a prior.** In [Least Squares by
Springs](https://friendly.github.io/ggsprings/articles/least-squares.html#mean-of-a-sample),
a rod is pulled by springs to each observation and comes to rest at the
mean. Now add one more spring, of stiffness \\\kappa\\, pulling the rod
towards a value \\\mu_0\\ that you believed *before* seeing the data.
Where does the rod come to rest now? This is the Bayesian estimate of a
normal mean with a normal prior: the prior is just one more spring.

- How does the result depend on \\\kappa\\, and on the number of
  observations, \\n\\? What happens as \\n\\ grows?
- In Bayesian terms, \\\kappa\\ is the ratio of two variances. Which
  two?

**Ridge regression** (Hoerl and Kennard 1970) minimizes the residual sum
of squares plus a penalty on the size of the coefficients, \\ \sum_i
(y_i - a - b x_i)^2 + \lambda \\ b^2 . \\ In the rod picture of
regression, the penalty is a *torsion* spring at the pivot: a coiled
spring that resists turning, and pulls the rod’s slope back towards zero
(or towards a prior slope \\b_0\\). The data springs pull the rod
towards the least squares line; the torsion spring pulls it towards
flat. Where do they balance?

**Hints**

- For the mean: write down the total energy, differentiate with respect
  to the rod’s position, and set it to zero. The answer is a weighted
  average. Of what?
- For ridge regression, centre \\x\\ first. The force balance (for
  \\a\\) is unchanged; only the torque balance (for \\b\\) gets a new
  term. Add it to the torque in
  [`examples/animate-regression.R`](https://github.com/friendly/ggsprings/blob/master/examples/animate-regression.R),
  and watch the rod settle on a flatter line than least squares. Compare
  its slope with
  [`MASS::lm.ridge()`](https://rdrr.io/pkg/MASS/man/lm.ridge.html).
- Can you get the same effect with an ordinary spring attached to an
  extra, made-up data point? Where would you put the point? (This
  “pseudo-data” trick is how ridge regression is often computed.)
- A torsion spring is hard to draw. How might you show it: an arc at the
  pivot, a spring from the rod to the horizontal line, a spring on a
  dial?

## Robust regression: springs that give way

Least squares is sensitive to outliers because a spring pulls harder the
more it is stretched, without limit: one wild point can drag the whole
rod. *M-estimation* (Huber 1964) replaces the squared residual \\e^2/2\\
by a function \\\rho(e)\\ that grows more slowly. In spring terms,
\\\rho\\ is the potential energy of a **non-linear spring**, and its
derivative, \\\psi(e) = \rho'(e)\\, is the force it exerts at stretch
\\e\\:

- **Least squares**: a Hooke’s law spring. The force grows in proportion
  to the stretch.
- **Huber**: a Hooke’s law spring up to a stretch \\c\\; beyond that it
  pulls with a constant force, like a spring with a slipping clutch.
- **Bisquare** (Beaton and Tukey 1974): the force rises, then falls back
  to zero; stretched far enough, the spring goes slack, and an outlier
  stops pulling altogether.

``` r
e <- seq(-6, 6, length.out = 401)
huber_c <- 1.345
bisq_c  <- 4.685
springs <- rbind(
  data.frame(e, spring = "least squares", rho = e^2 / 2, psi = e),
  data.frame(e, spring = "Huber",
             rho = ifelse(abs(e) <= huber_c, e^2 / 2, huber_c * abs(e) - huber_c^2 / 2),
             psi = pmax(-huber_c, pmin(huber_c, e))),
  data.frame(e, spring = "bisquare",
             rho = ifelse(abs(e) <= bisq_c, bisq_c^2 / 6 * (1 - (1 - (e / bisq_c)^2)^3), bisq_c^2 / 6),
             psi = ifelse(abs(e) <= bisq_c, e * (1 - (e / bisq_c)^2)^2, 0))
)
springs <- rbind(transform(springs, panel = "energy, rho(e)", value = rho),
                 transform(springs, panel = "force, psi(e)", value = psi))
springs$spring <- factor(springs$spring, levels = c("least squares", "Huber", "bisquare"))

ggplot(springs, aes(e, value, color = spring)) +
  geom_hline(yintercept = 0, color = "grey70") +
  geom_line(linewidth = 1) +
  facet_wrap(~ panel, scales = "free_y") +
  coord_cartesian(ylim = c(-6, 8)) +
  labs(x = "stretch, e", y = NULL, color = NULL) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "bottom")
```

![Two panels. Left: the energy rho(e) against stretch e from -6 to 6;
least squares is a parabola, Huber is a parabola that becomes linear
beyond 1.345, and bisquare rises and levels off beyond 4.685. Right: the
force psi(e); least squares is a straight line through the origin, Huber
is the same line clipped at plus and minus 1.345, and bisquare rises,
then falls back to zero at plus and minus
4.685.](springs-to-try_files/figure-html/rho-psi-1.png)

Figure 1: Potential energy \\\rho(e)\\ (left) and force \\\psi(e)\\
(right) of three kinds of springs, as functions of the stretch \\e\\.
The tuning constants are the usual ones, \\c = 1.345\\ (Huber) and \\c =
4.685\\ (bisquare).

The robust fit is usually computed by *iteratively reweighted least
squares* (IRLS): fit by least squares, give each observation the weight
\\w_i = \psi(e_i) / e_i\\, refit with those weights, and repeat. In
spring terms, each step replaces every non-linear spring by an ordinary
one with the stiffness it has at its current stretch.

A data set to try: the third of Anscombe’s data sets, `y3` against `x3`
in `anscombe`, which lies on a line except for one outlier (see
[Anscombe’s
quartet](https://friendly.github.io/ggsprings/articles/least-squares.html#the-data-ellipse-and-the-geometry-of-least-squares)).

- Draw the residual springs for the least squares fit and for the robust
  fit, side by side. Which springs are stretched in each?
- Show the stiffness of each spring in the robust fit. What happens to
  the outlier’s spring?
- Animate the IRLS iterations: at each step the springs change stiffness
  and the rod moves.

**Hints**

- `geom_residual_springs(method = MASS::rlm)` draws the residual springs
  of a robust fit, using `rlm()`’s default Huber \\\psi\\. For the
  bisquare, pass `method.args = list(psi = MASS::psi.bisquare)`.
- [`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
  draws every spring the same. To show the stiffness, fit the model
  yourself with [`MASS::rlm()`](https://rdrr.io/pkg/MASS/man/rlm.html),
  take the final weights, `fit$w`, and map them to the `weight`
  aesthetic of
  [`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md).
  With the bisquare, one weight is (nearly) zero. How does
  [`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
  draw a spring of (almost) zero stiffness? (It is drawn with
  `coils / weight` coils, but at most `5 * coils`, and with line width
  `linewidth * sqrt(weight)`.) Is that what you want, or would you
  rather show it some other way (color, `alpha`, a dashed line)?
- For the animation, write the IRLS loop yourself
  (`lm(y ~ x, weights = w)` inside a `for` loop), and keep the
  coefficients and weights at each iteration.
  `MASS::psi.bisquare(e / s)` returns the weights \\\psi(u)/u\\, with
  \\u = e/s\\ the residuals divided by a robust scale \\s\\, such as
  `mad(e)`.

## One-way ANOVA: springs within and between groups

In a one-way analysis of variance, the total sum of squares splits into
two parts: \\ \underbrace{\sum\_{j}\sum\_{i} (y\_{ij} -
\bar{y})^2}\_{\text{total}} = \underbrace{\sum\_{j}\sum\_{i} (y\_{ij} -
\bar{y}\_j)^2}\_{\text{within groups}} + \underbrace{\sum\_{j} n_j \\
(\bar{y}\_j - \bar{y})^2}\_{\text{between groups}} . \\

**The physical picture.** Each group has a short rod, pulled by springs
to its observations; it comes to rest at the group mean, \\\bar{y}\_j\\,
as in the mean of a sample. Now join each group’s rod to one long rod,
the grand mean \\\bar{y}\\, by a single spring. The energy in the first
set of springs is the within-group sum of squares; the energy in the
second set is the between-group sum of squares.

A data set to try: `PlantGrowth`, the dried weights of plants under a
control and two treatments, or `InsectSprays`.

- Draw both sets of springs on one plot, with the groups along the
  horizontal axis.
- The \\F\\ statistic compares the energy between groups to the energy
  within (each divided by its degrees of freedom). What does a large
  \\F\\ look like in your plot?

**Hints**

- Why must the spring joining group \\j\\’s rod to the grand mean have
  stiffness \\n_j\\? (Hint: how does the energy of \\n_j\\ springs from
  a rod at \\\bar{y}\_j\\ change if you move the rod to \\\bar{y}\\?)
  Use `weight = n_j` in
  [`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md).
- With equal group sizes the between-group springs all look alike. Try
  unequal groups, e.g. by dropping some observations, and see the
  stiffer springs pull the grand mean towards the larger groups.
- Where is the “total” sum of squares in this picture? Draw springs from
  each observation directly to the grand mean, in a separate panel, and
  compare.
- Two-way ANOVA has rods for rows, columns and cells. What does the
  interaction look like?

## Surveying: finding positions from distances

Before satellites, surveyors mapped a country by measuring distances
(and angles) between survey stations, a few of which had known
positions. The measurements always disagree a little, and the positions
of the unknown stations are found by a least squares *adjustment* of the
whole network. With distances only (*trilateration*), this is the
multidimensional scaling problem of [Animating
Springs](https://friendly.github.io/ggsprings/articles/animating-springs.html#multidimensional-scaling-a-map-from-distances),
with a difference: some points are fixed. A GPS receiver solves a
related problem, finding its own position from its distances to several
satellites.

- Make up a network: four stations with known positions at the corners
  of a square, and several unknown stations inside it. Compute the true
  distances between stations that can “see” each other, and add a little
  random error to each, as the measurements.
- Find the positions of the unknown stations with springs, starting from
  rough guesses.
- Which measured distances fit worst? Add one gross error (a blunder) to
  one distance: can you find it from the springs?
- How does the accuracy of the positions depend on the shape of the
  network? What happens to a station measured from only two others?
  (Draw it.)

**Hints**

- [`spring_network()`](https://friendly.github.io/ggsprings/reference/spring_network.md)
  takes your own `edges` and starting positions `x0`;
  [`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)
  takes the measured distances as `d0`, one for each edge, and `q = 0`
  for no repulsion.
- [`simulate_network()`](https://friendly.github.io/ggsprings/reference/simulate_network.md)
  has no way to hold a mass fixed. But a mass of \\10^6\\ hardly moves
  at all. Give the known stations a huge `mass`.
- The stretch of each spring at rest is the residual for that
  measurement. Color the springs by `stretch`.
- For the shape question: with only two distances, a station has two
  possible positions, mirror images in the line joining the two others.
  Which one do the springs find?

## Your own problem

Many other methods minimize a sum of squares and so have a spring
picture waiting to be drawn: canonical correlation, factor analysis,
least squares with linear constraints (a rod on a track), the Kalman
filter (a chain of springs that grows one bead at a time), Procrustes
rotation (two rigid shapes joined point by point). Some questions to ask
about any of them:

- What is fixed, what moves, and how is it allowed to move (along a
  line, in the plane, by rotating)?
- What are the springs, and what are their stiffnesses and rest lengths?
- Does the minimum have a closed form, or is simulating the springs the
  easiest way to find it?
- Which plot, or animation, makes the balance of forces easiest to
  *see*?

## References

Beaton, Albert E., and John W. Tukey. 1974. “The Fitting of Power
Series, Meaning Polynomials, Illustrated on Band-Spectroscopic Data.”
*Technometrics* 16 (2): 147–85.
<https://doi.org/10.1080/00401706.1974.10489171>.

Eilers, Paul H. C. 2003. “A Perfect Smoother.” *Analytical Chemistry* 75
(14): 3631–36. <https://doi.org/10.1021/ac034173t>.

Hoerl, Arthur E., and Robert W. Kennard. 1970. “Ridge Regression: Biased
Estimation for Nonorthogonal Problems.” *Technometrics* 12 (1): 55–67.
<https://doi.org/10.1080/00401706.1970.10488634>.

Huber, Peter J. 1964. “Robust Estimation of a Location Parameter.” *The
Annals of Mathematical Statistics* 35 (1): 73–101.
<https://doi.org/10.1214/aoms/1177703732>.

Reinsch, Christian H. 1967. “Smoothing by Spline Functions.” *Numerische
Mathematik* 10 (3): 177–83. <https://doi.org/10.1007/BF02162161>.

Schoenberg, I. J. 1964. “Spline Functions and the Problem of
Graduation.” *Proceedings of the National Academy of Sciences* 52 (4):
947–50. <https://doi.org/10.1073/pnas.52.4.947>.

Whittaker, E. T. 1923. “On a New Method of Graduation.” *Proceedings of
the Edinburgh Mathematical Society* 41: 63–75.
<https://doi.org/10.1017/S0013091500077853>.

Wood, Simon N. 2017. *Generalized Additive Models: An Introduction with
R*. 2nd ed. Boca Raton, FL: Chapman; Hall/CRC.
<https://doi.org/10.1201/9781315370279>.
