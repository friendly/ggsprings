# ggsprings 0.6.0

## New features

* `geom_squares()` and `geom_residual_squares()`: a square on each residual, with the residual as
  one side, so its area is the squared residual and the total area is the residual sum of
  squares. Squares are sized in mm when the plot is drawn, so they stay square at any aspect
  ratio; the largest are drawn first. The fill, the outline color by default, is quite
  transparent, `fill.alpha = 0.12`, also when `fill` is set or mapped; color the squares by the
  side of the line with `aes(color = after_stat(side))`. `side` puts each square towards the middle of the panel
  (`"inward"`, the default), to the `"right"` or `"left"` of its segment, or `"alternate"`s. With
  case weights, the squares become rectangles $|e|$ by $w|e|$, with area $w e^2$. Squares work on
  any segment, e.g. perpendicular residuals from principal components with `coord_equal()`.

* The residual layers (`geom_residual_squares()`, `geom_residual_springs()`,
  `geom_residual_strings()`, `stat_smooth_fit()`) return a new computed variable, `rss`: the
  (weighted) residual sum of squares of each group, the total area of its squares.

* `geom_strings()` and `geom_residual_strings()`: strings with hanging weights, the $L_1$
  counterpart of springs. A string runs through a ring at each observation to a weight whose
  area shows its tension; it pulls the same at any length, so a fit held by strings is the least
  absolute deviations (LAD) fit. `geom_residual_strings()` draws the residuals from a median
  regression (`quantreg::rq()`, now in Suggests), or, with `tau` in `method.args`, a quantile
  regression, with tensions `2 * tau` above the line and `2 * (1 - tau)` below. Observations on
  the line, which hold it, are drawn as filled rings.

* The residual layers (`geom_residual_strings()`, `geom_residual_springs()`, `stat_smooth_fit()`)
  return a new computed variable, `side`: a factor, `"above"` or `"below"` the fitted line. Map it
  with `after_stat()` to show the sign of each residual, e.g.
  `geom_residual_strings(aes(fill = after_stat(side)))` to fill the weights by side, or
  `geom_residual_springs(aes(color = after_stat(side)))`.

* Spring networks: a small physics engine for masses joined by springs, which settle to
  equilibrium as in force-directed graph layout (Fruchterman & Reingold).
  `spring_network()` and `random_spring_network()` create a network (any edges; a mass for
  each node); `simulate_network()` follows its motion under Hooke's law, pairwise repulsion
  and damping (spring constants and rest lengths per spring; stops when the network is at
  rest); `network_springs()` and `network_masses()` return data frames to draw it with
  `geom_spring()`, or animate it; `network_energy()` gives its kinetic and potential energy.
  
* `geom_spring()` has a new shape, `shape = "helix"`: a wire wound in 3D, with the half of
  each turn behind the axis faded (`back.alpha`). Also in `create_spring()`, which then
  returns a `front` column.
  
* `geom_spring()` can draw an outline under each spring: `outline.colour` (any color; `NA`,
  the default, for none) and `outline.linewidth`. Springs are drawn one at a time, so an
  outline cuts a gap through the springs drawn before it, and you can follow each spring
  through a crossing.

## Bug fixes

* `geom_spring()`: the number of coils drawn for a weak spring, `coils / weight`, is now capped at
  `5 * coils`. A tiny `weight` (such as a robust-regression weight near 0) used to give a spring of
  thousands of coils, drawn as a solid smudge.

## Documentation

* README: a short section on strings, with a `geom_residual_strings()` example for the same data
  as the residual springs. The LAD vignette draws its outlier figure with
  `geom_residual_strings()`.

* "color", not "colour", throughout the documentation, vignettes and examples (the argument
  `outline.colour` is unchanged).

* New vignette "Least Squares by Squares": a square on each residual, whose total area is the
  residual sum of squares (Legendre's *moindres quarrés* taken literally). Squares by side of the
  line, other lines have more area, energy and area, the RSS as a surface over the possible lines,
  gradient descent (Cauchy) with momentum (Polyak's heavy ball) and one parameter at a time, the
  rod on springs as heavy-ball descent, weighted least squares as rectangles, perpendicular
  squares for principal components, and comparing areas across facets. An animation of gradient
  descent is shown on the package website only. Linked from the other vignettes; `patchwork` in
  Suggests.

* New vignette "Least Absolute Deviations by Weights and Strings": a string that runs through a
  ring at the observation to a hanging weight pulls with a constant force, so a rod finds the
  median, or the LAD line. With Boscovich's history, a mechanism figure, energy and force
  compared with springs and Huber's connector, LAD as springs of stiffness 1/|e| (IRLS), and
  exercises on quantile regression and Varignon's frame (the spatial median).

* Vignette "Least Squares By Springs": new section on weighted least squares (spring constants
  as case weights); the data ellipse and the geometry of least squares, with Anscombe's quartet;
  larger figures; corrected normal equations.
  
* The vignette is split in two: "Least Squares by Springs" (mean, centroid, regression,
  geometry) and a new "Beyond Simple Regression" (smoothers, weighted least squares, principal
  components).
  
* PCA animation (`examples/animate-pca.R`): less damping, so the rod swings longer before
  settling on the first principal component.
  
* Article "Animating Springs" (website only): new section "A network of springs", a random
  network of masses and springs settling to equilibrium, related to force-directed graph layout
  (Fruchterman & Reingold). Code in `vignettes/R/spring-network.R`; standalone version in
  `examples/spring-network.R`.

* New vignette "Multidimensional Scaling by Springs": the stress of least squares (metric) MDS
  is the energy of a network with a spring between every pair of points, with the
  dissimilarities as rest lengths, so `simulate_network(d0 = delta, q = 0)` finds the MDS
  solution. The example rebuilds a map of Europe from `eurodist`, compares it with classical
  MDS (`cmdscale()`), and the springs left stretched point to four errors in the road
  distances. Background on metric versus non-metric MDS; non-metric MDS is sketched for later.

* New vignette "Springs to Try: More Least Squares Problems": smoothing (a chain of springs),
  shrinkage (the prior as one more spring), robust regression (non-linear springs), one-way
  ANOVA and survey adjustment, described as problems for readers, with hints.

* In response to the CRAN review of 0.5.0: references for the methods in the `Description`, and the
  class and meaning of the value of every exported object, including the ggproto objects
  (`GeomSpring`, `GeomStrings`, `GeomSquares`, `StatSmoothFit`, `StatStringsFit`).

* The vignettes restore the user's `options()`. Corrected some references.

# ggsprings 0.5.0

Submitted to CRAN; not released there

## Breaking changes

* `geom_spring()` has been redesigned. Coils are now computed when the plot is drawn, in physical
  units, so springs look the same in every group and facet panel, whatever the scales of `x` and
  `y`. This fixes the long-standing problems with grouping and faceting.
  * `diameter` is now in mm (default 3), not data units.
  * `tension` is replaced by `coils`, the number of coils in each spring (default 10). With a fixed
    number of coils, longer springs are drawn more stretched (Hooke's law), so `tension` no longer
    needs to be set by hand.
    
* `stat_spring()` and `StatSpring` have been removed.

* `GeomSmoothSpring` and the exported `qstat*()`, `qlayer()` and `proto_update()` helpers have been
  removed. Use `geom_residual_springs()` instead.

## New features

* New `weight` aesthetic: the stiffness of a spring. As with a real spring, a stiffer spring has
  fewer coils (`coils / weight`, at least 1) and is drawn thicker (`linewidth * sqrt(weight)`).
  In `geom_residual_springs()` it is also used as case weights in the fit, to show weighted least
  squares.
  
* New `shape` argument to `geom_spring()` and `create_spring()`: `"zigzag"` (the default, the
  classic textbook spring), `"wave"`, or `"coil"` (round coils that open into a wave when
  stretched). With `"zigzag"` and `"wave"`, springs of different lengths have the same form, so
  only the spacing of the coils shows how far each is stretched.
* New `draw_key_spring()` legend key.

* `geom_smooth_fit()`, `geom_residuals()`, `geom_residual_springs()`, `stat_smooth_fit()` and
  `layer_smooth_fit()` (from `ggsmoothfit`, thx: @EvaMaeRey) are now exported and documented.

## Bug fixes

* `geom_spring(n = )` is now passed through to the drawing code.
* Zero-length springs are dropped instead of causing an error.

## Documentation

* pkgdown site at <https://friendly.github.io/ggsprings/>.
* The vignette now includes animations of a regression line and of the first principal component
  settling under the forces of the springs (code in `examples/`), and a section on principal
  components.
* README rewritten. All roxygen documentation now uses markdown.
* Added testthat tests.

# ggsprings 0.1.0

* Completed vignette on least squares by springs.
* Added functions from `geomsmoothfit`

# ggsprings 0.0.1

* Under-development version, still trying to pass R Cmd check
* delete tension and diameter from `GeomSpring` proto `default_aes` per PR#1 (thx: @EvaMaeRay)
* work on `vignettes/least-squares.Rmd` nearly done.
* Fix documentation problems for optional parameters per PR#2 (thx: @teunbrand)


