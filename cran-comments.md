## Resubmission

This is a resubmission of a new package. Version 0.5.0 was reviewed in December 2026; this is
0.6.0. In response to the reviewer's comments:

* References describing the methods are now in the Description field, in the form requested:
  Farebrother (1999) <doi:10.1007/978-1-4612-0545-6_12>, Farebrother (2013)
  <doi:10.1007/978-3-642-36300-9_7>, Levi (2009, ISBN:9780691140209), and Fruchterman and
  Reingold (1991) <doi:10.1002/spe.4380211102>.
* `Spring_protos.Rd` now has a `\value` section, giving the class and meaning of the exported
  ggproto objects. The `\value` sections of the other help pages were reviewed too, and those for
  the layers and legend keys now describe the class and meaning of the result.

While 0.5.0 was in the queue, development continued, so this version also has new features.

New functions:

* `geom_strings()` and `geom_residual_strings()`: strings with hanging weights, the least absolute
  deviations (L1) counterpart of springs. `geom_residual_strings()` draws the residuals from a
  median or quantile regression, using 'quantreg' (in Suggests, used conditionally).
* `geom_squares()` and `geom_residual_squares()`: a square on each residual, so that the total area
  is the residual sum of squares. With case weights, the squares become rectangles.
* `spring_network()`, `random_spring_network()`, `simulate_network()`, `network_springs()`,
  `network_masses()` and `network_energy()`: create a network of masses joined by springs, simulate
  its motion until it comes to rest, and extract data frames to plot it.
* Legend keys `draw_key_strings()` and `draw_key_squares()`, and the ggproto objects `GeomStrings`,
  `GeomSquares` and `StatStringsFit`.

Changes to existing functions:

* `geom_spring()` has a new shape, `"helix"` (also in `create_spring()`), and can draw an outline
  under each spring (`outline.colour`, `outline.linewidth`).
* The residual layers return new computed variables: `side` (above or below the fitted line) and
  `rss` (the residual sum of squares of each group).
* Bug fix: the number of coils drawn for a very weak spring is now capped.

Vignettes:

* The original vignette is split in two: "Least Squares By Springs" and "Beyond Simple Regression".
* New: "Drawing Springs", "Least Absolute Deviations by Weights and Strings", "Least Squares by
  Squares", "Multidimensional Scaling by Springs", and "Springs to Try: More Least Squares
  Problems".

ggsprings is a 'ggplot2' extension that draws springs instead of straight lines between pairs of
points, to illustrate least squares problems (the mean, the centroid, regression, principal
components) by their physical analog.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission. The words noted as possibly misspelled in DESCRIPTION (Farebrother,
  Fruchterman, Reingold) are the names of authors of the references.

## Test environments

* local: Windows 11, R 4.6.2; also with suggested packages unavailable (_R_CHECK_DEPENDS_ONLY_=true)
* GitHub Actions (check-standard): windows-latest (release), macos-latest (release),
  ubuntu-latest (devel, release, oldrel-1): Status OK on all five
* win-builder (x86_64-w64-mingw32):
  * R-release (R 4.6.2): 1 NOTE (New submission)
  * R-devel (2026-12-21 r91136): 1 NOTE (New submission; author names as above)
