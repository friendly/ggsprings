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

While 0.5.0 was in the queue, development continued, so this version also has new features:
strings with hanging weights (`geom_strings()`), squares on residuals (`geom_squares()`),
simulated networks of springs (`spring_network()` and related functions), and new vignettes. They
are listed in NEWS.md.

ggsprings is a 'ggplot2' extension that draws springs instead of straight lines between pairs of
points, to illustrate least squares problems (the mean, the centroid, regression, principal
components) by their physical analog.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.
