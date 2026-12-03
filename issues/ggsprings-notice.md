<!-- Draft email to the SCS-seminar group. Edit before sending. -->

**To:** SCS-seminar
**Subject:** ggsprings: least squares as springs coming to rest (a new R package for teaching)

Dear all,

I'd like to tell you about a new R package, **ggsprings**, which I think could be useful in
teaching, and perhaps as a way of thinking about some research problems.

The idea is old. Least squares has a physical analog: attach each observation by a spring to a
fitted point, line or plane, and let go. By Hooke's law, the energy stored in a spring is
proportional to the square of its stretch, so the system comes to rest where the sum of squared
residuals is smallest. At rest the forces and torques of the springs balance, and these balance
equations are exactly the normal equations. The idea goes back to Donkin (1844), who treated
observations as forces pulling on an estimate of location, and Simon Newcomb (1873), who pictured
a rigid rod attracted to each point with a force proportional to its distance; mechanical
curve-fitting machines using springs were built in the 1930s.

**ggsprings** turns this into something you can draw and play with. It is a `ggplot2` extension:
`geom_spring()` draws springs instead of straight lines between pairs of points, so the residuals
in a plot look like springs, and how stretched they are shows their size.

Website: <https://friendly.github.io/ggsprings/>

### Uses in teaching

- **Why least squares?** Students can *see* a fitted line as the equilibrium of a set of springs,
  rather than as the answer to a calculus problem. The mean, the centroid and the regression line
  are all "where the springs come to rest".
- **The normal equations** become balance of forces ($\sum e_i = 0$) and of torques
  ($\sum x_i e_i = 0$).
- **Weighted least squares:** the weights are the stiffness of the springs. A stiff spring pulls
  the line closer to its point.
- **Regression versus principal components:** vertical springs give the regression line;
  springs perpendicular to the line give the first principal component. Animations show a rod
  settling into each.
- **Any smoother:** `geom_residual_springs()` draws springs from the data to the fitted values of
  any model that `geom_smooth()` can fit (`lm`, `glm`, `loess`, `MASS::rlm`, `mgcv::gam`, ...).

### Uses in research

- **Networks of springs:** functions to simulate masses joined by springs as they come to rest.
  This is force-directed graph layout, done as real physics.
- **Multidimensional scaling:** with a spring between every pair of points, the network comes to
  rest at the least squares (metric) MDS solution. Springs that stay stretched are the pairs the
  map can't fit; in R's `eurodist` data, they point to four errors in the road distances.
- **Other problems:** smoothing (a chain of springs), shrinkage (a prior as one more spring) and
  robust regression (springs that give way) all fit the same pattern. These are described as open
  problems, with hints, in the vignette "Springs to Try".

### What's in the documentation

The vignettes:

1. [**Least Squares by Springs**](https://friendly.github.io/ggsprings/articles/least-squares.html)
   - [A mechanical solution](https://friendly.github.io/ggsprings/articles/least-squares.html#a-mechanical-solution)
     and its [early history](https://friendly.github.io/ggsprings/articles/least-squares.html#early-history)
   - [Hooke's law, potential energy and force](https://friendly.github.io/ggsprings/articles/least-squares.html#hookes-law-potential-energy-and-force)
   - [The mean of a sample](https://friendly.github.io/ggsprings/articles/least-squares.html#mean-of-a-sample)
     and the [bivariate centroid](https://friendly.github.io/ggsprings/articles/least-squares.html#bivariate-centroid)
   - [Least squares regression](https://friendly.github.io/ggsprings/articles/least-squares.html#least-squares-regression),
     with an animation, the [geometric solution](https://friendly.github.io/ggsprings/articles/least-squares.html#geometric-solution),
     and [the data ellipse and the geometry of least squares](https://friendly.github.io/ggsprings/articles/least-squares.html#the-data-ellipse-and-the-geometry-of-least-squares)
     (with Anscombe's quartet)
2. [**Beyond Simple Regression**](https://friendly.github.io/ggsprings/articles/beyond-regression.html)
   - [Residual springs from any smoother](https://friendly.github.io/ggsprings/articles/beyond-regression.html#residual-springs-from-any-smoother),
     and a 1932 spring-driven curve-fitting machine
   - [Weighted least squares](https://friendly.github.io/ggsprings/articles/beyond-regression.html#weighted-least-squares)
   - [Principal components](https://friendly.github.io/ggsprings/articles/beyond-regression.html#principal-components),
     with an animation
3. [**Drawing Springs**](https://friendly.github.io/ggsprings/articles/drawing-springs.html):
   how springs look, from a `ggplot2` perspective
   - [The parts of a spring](https://friendly.github.io/ggsprings/articles/drawing-springs.html#the-parts-of-a-spring)
     (`diameter`, `coils`, `weight`)
   - [Shapes](https://friendly.github.io/ggsprings/articles/drawing-springs.html#shapes)
     (zigzag, wave, coil and a 3D helix) and
     [outlines](https://friendly.github.io/ggsprings/articles/drawing-springs.html#outlines)
   - [Springs in data units](https://friendly.github.io/ggsprings/articles/drawing-springs.html#springs-in-data-units)
4. [**Multidimensional Scaling by Springs**](https://friendly.github.io/ggsprings/articles/mds-springs.html)
   - [Background](https://friendly.github.io/ggsprings/articles/mds-springs.html#background-multidimensional-scaling):
     metric versus non-metric MDS
   - [Stress is the energy of a network of springs](https://friendly.github.io/ggsprings/articles/mds-springs.html#stress-is-the-energy-of-a-network-of-springs)
   - [A map of Europe from road distances](https://friendly.github.io/ggsprings/articles/mds-springs.html#example-a-map-of-europe-from-road-distances),
     with an [animation](https://friendly.github.io/ggsprings/articles/mds-springs.html#animation)
     and [the springs left stretched](https://friendly.github.io/ggsprings/articles/mds-springs.html#which-springs-are-left-stretched)
   - [Springs versus classical MDS](https://friendly.github.io/ggsprings/articles/mds-springs.html#springs-versus-classical-mds),
     [weighted springs](https://friendly.github.io/ggsprings/articles/mds-springs.html#weighted-springs) (Sammon mapping)
     and [exercises](https://friendly.github.io/ggsprings/articles/mds-springs.html#exercises)
5. [**Springs to Try: More Least Squares Problems**](https://friendly.github.io/ggsprings/articles/springs-to-try.html),
   problems for readers, with hints
   - [Smoothing: a chain of springs](https://friendly.github.io/ggsprings/articles/springs-to-try.html#smoothing-a-chain-of-springs)
   - [Shrinkage: one more spring](https://friendly.github.io/ggsprings/articles/springs-to-try.html#shrinkage-one-more-spring)
   - [Robust regression: springs that give way](https://friendly.github.io/ggsprings/articles/springs-to-try.html#robust-regression-springs-that-give-way)
   - [One-way ANOVA](https://friendly.github.io/ggsprings/articles/springs-to-try.html#one-way-anova-springs-within-and-between-groups)
     and [surveying](https://friendly.github.io/ggsprings/articles/springs-to-try.html#surveying-finding-positions-from-distances)

On the website only:

6. [**Animating Springs**](https://friendly.github.io/ggsprings/articles/animating-springs.html):
   how the animations are made with `gganimate`
   - [Regression: the physics of the rod](https://friendly.github.io/ggsprings/articles/animating-springs.html#regression-the-physics-of-the-rod),
     [simulating the motion](https://friendly.github.io/ggsprings/articles/animating-springs.html#simulating-the-motion)
     and [animating](https://friendly.github.io/ggsprings/articles/animating-springs.html#animating) it
   - [A network of springs](https://friendly.github.io/ggsprings/articles/animating-springs.html#a-network-of-springs)
     and [force-directed graph layout](https://friendly.github.io/ggsprings/articles/animating-springs.html#force-directed-graph-layout),
     with exercises

The [function reference](https://friendly.github.io/ggsprings/reference/) documents
`geom_spring()`, `geom_residual_springs()`, `create_spring()` and the spring network functions
(`spring_network()`, `simulate_network()`, ...), with examples.

### Installing

Version 0.5.0 has been submitted to CRAN and is waiting for review. Until it appears there, install
it from R-universe:

```r
install.packages("ggsprings",
                 repos = c("https://friendly.r-universe.dev", "https://cloud.r-project.org"))
```

or the development version from GitHub: `remotes::install_github("friendly/ggsprings")`.

I'd be glad to hear about uses in your own courses, and of other statistical problems that springs
might illuminate. Comments and suggestions are welcome, by email or as
[GitHub issues](https://github.com/friendly/ggsprings/issues).

Best,
Michael
