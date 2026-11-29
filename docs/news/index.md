# Changelog

## ggsprings (development version)

### Documentation

- Vignette “Least Squares By Springs”: new section on weighted least
  squares (spring constants as case weights); the data ellipse and the
  geometry of least squares, with Anscombe’s quartet; larger figures;
  corrected normal equations.
- The vignette is split in two: “Least Squares by Springs” (mean,
  centroid, regression, geometry) and a new “Beyond Simple Regression”
  (smoothers, weighted least squares, principal components).
- PCA animation (`examples/animate-pca.R`): less damping, so the rod
  swings longer before settling on the first principal component.

## ggsprings 0.5.0

### Breaking changes

- [`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
  has been redesigned. Coils are now computed when the plot is drawn, in
  physical units, so springs look the same in every group and facet
  panel, whatever the scales of `x` and `y`. This fixes the
  long-standing problems with grouping and faceting.
  - `diameter` is now in mm (default 3), not data units.
  - `tension` is replaced by `coils`, the number of coils in each spring
    (default 10). With a fixed number of coils, longer springs are drawn
    more stretched (Hooke’s law), so `tension` no longer needs to be set
    by hand.
- `stat_spring()` and `StatSpring` have been removed.
- `GeomSmoothSpring` and the exported `qstat*()`, `qlayer()` and
  `proto_update()` helpers have been removed. Use
  [`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
  instead.

### New features

- New `weight` aesthetic: the stiffness of a spring. As with a real
  spring, a stiffer spring has fewer coils (`coils / weight`, at
  least 1) and is drawn thicker (`linewidth * sqrt(weight)`). In
  [`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
  it is also used as case weights in the fit, to show weighted least
  squares.
- New `shape` argument to
  [`geom_spring()`](https://friendly.github.io/ggsprings/reference/geom_spring.md)
  and
  [`create_spring()`](https://friendly.github.io/ggsprings/reference/create_spring.md):
  `"zigzag"` (the default, the classic textbook spring), `"wave"`, or
  `"coil"` (round coils that open into a wave when stretched). With
  `"zigzag"` and `"wave"`, springs of different lengths have the same
  form, so only the spacing of the coils shows how far each is
  stretched.
- New
  [`draw_key_spring()`](https://friendly.github.io/ggsprings/reference/draw_key_spring.md)
  legend key.
- [`geom_smooth_fit()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md),
  [`geom_residuals()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md),
  [`geom_residual_springs()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md),
  [`stat_smooth_fit()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
  and
  [`layer_smooth_fit()`](https://friendly.github.io/ggsprings/reference/smooth_fit.md)
  (from `ggsmoothfit`, thx: [@EvaMaeRey](https://github.com/EvaMaeRey))
  are now exported and documented.

### Bug fixes

- `geom_spring(n = )` is now passed through to the drawing code.
- Zero-length springs are dropped instead of causing an error.

### Documentation

- pkgdown site at <https://friendly.github.io/ggsprings/>.
- The vignette now includes animations of a regression line and of the
  first principal component settling under the forces of the springs
  (code in `examples/`), and a section on principal components.
- README rewritten. All roxygen documentation now uses markdown.
- Added testthat tests.

## ggsprings 0.1.0

- Completed vignette on least squares by springs.
- Added functions from `geomsmoothfit`

## ggsprings 0.0.1

- Under-development version, still trying to pass R Cmd check
- delete tension and diameter from `GeomSpring` proto `default_aes` per
  PR#1 (thx: [@EvaMaeRay](https://github.com/EvaMaeRay))
- work on `vignettes/least-squares.Rmd` nearly done.
- Fix documentation problems for optional parameters per PR#2 (thx:
  [@teunbrand](https://github.com/teunbrand))
