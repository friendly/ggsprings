## Resubmission

This is a resubmission of a new package (0.5.0 was reviewed; this is 0.5.1). In response to the
reviewer's comments:

* References for the mechanical analogy behind the package are now in the Description field, in the
  form requested: Farebrother (1999) <doi:10.1007/978-1-4612-0545-6_12> and Levi (2009,
  ISBN:9780691140209).
* `Spring_protos.Rd` now has a `\value` section, giving the class and meaning of the exported
  ggproto objects. The `\value` sections of `geom_spring.Rd`, `smooth_fit.Rd` and
  `draw_key_spring.Rd` now also describe the class and meaning of the result.

ggsprings is a 'ggplot2' extension that draws springs instead of straight lines between pairs of
points, to illustrate least squares problems (the mean, the centroid, regression, principal
components) by their physical analog.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.

## Test environments

* local: Windows 11, R 4.6.2 (0.5.1)

Version 0.5.0, which differs only in documentation, was also checked on:

* GitHub Actions (check-standard): windows-latest (release), macos-latest (release),
  ubuntu-latest (devel, release, oldrel-1)
* win-builder (x86_64-w64-mingw32):
  * R-release (R 4.6.2): 1 NOTE (New submission)
  * R-devel (2026-11-17 r90926): 1 NOTE (New submission)
