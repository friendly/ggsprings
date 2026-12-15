# `geom_squares()`: squares on residuals (plan, 2026-12-15)

## The idea

Source: an X post by @matheorems (<https://x.com/matheorems/status/2131828409051595209>),
an animation of a regression line fitted by gradient descent, with a square drawn on each residual to
show its contribution to the least squares criterion.

The post's text (I could not see the animation itself):

> Least squares fitting is about real squares. Each point's distance to the line becomes a square, and
> the best line has the smallest total area Σ r². Gradient descent starts at an area of 1681 and rocks
> the slope until it settles at 52.216. That is the exact line the normal equations give in one step.

What this tells us, for the design:
- **Each square has the residual as one side, and its area is \(r_i^2\).** The total area is the
  criterion, and it is shown as a running number (1681 → 52.216). So the animation should show the
  total area per frame.
- **"Rocks the slope"**: the descent may change only the slope, perhaps about a fixed point such as
  \((\bar x, \bar y)\), so that the line pivots. The prototype moves both the intercept and the slope.
  Pivoting about the means is a clean simplification: the least squares line passes through
  \((\bar x, \bar y)\), so only the slope then needs to be found. See "Animation" below.
- **The normal equations give the same line in one step.** So the animation should end on the
  `lm()` line, shown dashed as the target from the start, as in `animate-regression.R`.

Still unknown, because I couldn't see the animation: which side the squares are drawn on, and
whether they are colored by sign.

## Why it belongs in ggsprings

It completes a trio of physical or geometric pictures of a fitting criterion, one per geom:

| geom | what it shows | criterion | per residual |
|---|---|---|---|
| `geom_spring()` | a spring, pull proportional to its stretch | least squares | energy \(\tfrac12 k e_i^2\) |
| `geom_strings()` | a string, constant pull | least absolute deviations | \(T\,\lvert e_i\rvert\), the string's length |
| `geom_squares()` | a square on the residual | least squares | area \(e_i^2\) |

The squares show the criterion directly. A spring stores energy \(\tfrac12 k e^2\), which is exactly
half the area of its square. So "least squares by springs" and "least squares by squares" are the
same minimization, seen as energy and as area. A short vignette section could make that link.

The squares also show what least squares gives up. In `dev/squares-figs/3-ls-vs-lad.png`, the
outlier's square dominates the total area. Least squares shrinks that one square at the cost of making
all the others a little larger. LAD leaves it huge, and its RSS is larger (43.6 against 36.0).

## Prototype (`dev/geom-squares.R`)

Run it with `pkgload::load_all()`, then source the file into a child environment of the namespace
(see the examples block at the end of the file). It writes `dev/squares-figs/`:

1. `1-ols-squares.png`: `geom_residual_squares()` on mtcars; total area = RSS (278.3).
2. `2-alternate-side.png`: `side = "alternate"`, `fill = after_stat(side)`, in a wide panel. The
   squares stay square at any aspect ratio.
3. `3-ls-vs-lad.png`: squares to the least squares line and to the LAD line, for the LAD vignette's
   outlier data.
4. `4-gradient-descent.png`: six snapshots of gradient descent, RSS 319.8 → 36.0. Each step is
   scaled by the curvature in that direction (\(n\) for the intercept, \(\sum (x_i - \bar x)^2\) for
   the slope). With one step size for both, it diverges.

How it works:
- `GeomSquares` follows `GeomStrings`. Its required aesthetics are `x`, `y`, `xend` and `yend`. The
  square is built on the segment, on one side of it.
- Sizes are computed when the plot is drawn, in mm (`makeContent.squaresGrob`). The square's side on
  screen equals the drawn length of the segment, so squares are always square, whatever the scales
  or the aspect ratio.
- `geom_residual_squares()` is `layer_smooth_fit(geom = GeomSquaresAccent)`, so it gets `method`,
  `formula`, groups, facets and the computed variable `side` for free.
- The outline uses `color`. The fill is `fill`, or, if that is `NA`, `color` faded to `fill.alpha`.

## Decided (2026-12-15)

- **Side:** `"inward"` is the default: each square opens towards the middle of the panel, so it
  rarely runs off the edge. `"right"`, `"left"` and `"alternate"` are the other options.
- **Overlap:** the largest squares are drawn first, so the small ones stay visible on top.
- **Fill:** quite transparent: `fill.alpha = 0.12` by default when `fill` is `NA`.
- **Case weights:** a rectangle with the residual \(\lvert e_i\rvert\) as one side and
  \(w_i \lvert e_i\rvert\) as the other, so its area is \(w_i e_i^2\)
  (`dev/squares-figs/5-weights.png`).

All four are in the prototype.

## Design questions

The decisions above settle questions 2, 4 and 5 below, and mostly question 3 (clipping).

1. **What the areas mean.** On screen, a square's area is proportional to \(e_i^2\) only if all the
   residuals share the same y scale. Within a panel they do. Across facets with `scales = "free_y"`
   they don't, so areas can't be compared between panels. Document this. Perhaps warn when the y
   scale is free.

2. **Which side.** Options: `"right"`, `"left"`, `"alternate"`, and **`"inward"`**, towards the
   middle of the panel. With `"inward"`, squares for points on the right open to the left, and the
   reverse, so they rarely leave the panel. Decided: `"inward"` is the default (it was `"right"` in
   the first prototype).

3. **Clipping.** A square's horizontal size (in x units) depends on the panel's aspect ratio, which
   the scales can't know when they're set up. In the prototype, the squares at the right edge are cut
   off in figures 1 and 4, and they spill into the next facet with `clip = "off"` in figure 3.
   Options:
   - `"inward"` as the default, which mostly avoids the problem;
   - a `room.mm`-style heuristic, as in `geom_strings()`: assume a panel shape (or use
     `theme(aspect.ratio)` if set) and widen the x limits;
   - document `expand` / `coord_cartesian(clip = "off")`.

4. **Overlap.** Big squares cover small ones and other points (mtcars, figure 1). Options:
   - semi-transparent fill (decided: `fill.alpha = 0.12`; the first prototype used 0.25);
   - draw the largest squares first, so the small ones stay visible on top (decided, done);
   - outline only (`fill = NA` together with `fill.alpha = 0`).

5. **Case weights.** For weighted least squares, the contribution is \(w_i e_i^2\). Options:
   - a square of side \(\sqrt{w_i}\,\lvert e_i\rvert\), which no longer has the residual as a side,
     but has the right area;
   - a rectangle, \(\lvert e_i\rvert\) by \(w_i \lvert e_i\rvert\), which keeps the residual as one
     side.

   I suggest the rectangle: it shows both the residual and its weight.

6. **A total.** Users will want to show the RSS. Options:
   - a computed variable, `rss` per group, for `geom_text(stat = ...)` or labels;
   - just an example that computes it.

   Start with the example. Add the variable if it's often wanted.

7. **Perpendicular residuals (PCA, total least squares).** `geom_squares()` works on any segment, so
   with perpendicular residuals (from `xend`/`yend` computed by the user) the squares tilt with the
   line. Their areas are the PCA criterion. This only makes sense with `coord_equal()`. It ties in
   with the planned `direction` argument (TASKS.md section D) and could share its stat.

8. **Naming.** `geom_squares()` and `geom_residual_squares()`, plural like `geom_strings()`. A legend
   key: `draw_key_rect` for now, or a small square on a segment.

## Animation

The real test, as for strings: `examples/animate-gd-squares.R`. Gradient descent on the least squares
criterion, with:
- the squares shrinking;
- a label with the step, the intercept, the slope and the total area (RSS), as in the post's
  1681 → 52.216;
- the `lm()` line dashed from the start: "the exact line the normal equations give in one step";
- perhaps the gradient's two components as arrows, or as a small panel of the RSS against the step.

Two versions to try:
- **Slope only, pivoting about \((\bar x, \bar y)\)**, as the post's "rocks the slope" suggests: one
  parameter, a line that swings like a seesaw, and RSS as a parabola in the slope. A small inset of
  that parabola, with the current slope marked, would show what gradient descent does.
- **Intercept and slope together**, as in the prototype (figure 4).

A side-by-side version would show two different routes to the same answer:
- **springs**: the rod pulled by springs with damping (physics, from `animate-regression.R`);
- **squares**: gradient descent (an algorithm).

Both end on the same line.

Also possible: the same descent with the step size too large, so the squares grow instead of
shrinking. It's a good teaching picture of why the step size matters, and the prototype found it by
accident.

## Steps to move into `R/`

Done 2026-12-15 (version 0.5.0.9700; `R CMD check` clean). Changes from the prototype:
`"inward"` is now the side facing the middle of the panel, computed in mm at draw time, so it
also works for horizontal and tilted (perpendicular) segments; a zero `weight` draws nothing; a
legend key, `draw_key_squares()`; and the computed variable `rss` in `StatSmoothFit`, so the
springs' and strings' layers have it too. The free-y-scales caveat (question 1) and clipping
(question 3: `expand` or `clip = "off"`, no `room.mm` heuristic) are documented in
`?geom_squares`.

- [x] `R/GeomSquares.R` (ggproto, grob, `makeContent` with `@exportS3Method grid::makeContent`) and
      `R/geom_squares.R` (layer, docs); `GeomSquaresAccent` and `geom_residual_squares()` in
      `R/layer_smooth_fit.R`.
- [x] Decide the default for `side` (`"inward"`), how to make room against clipping (documented
      only), weights as rectangles, and the drawing order.
- [x] roxygen docs with examples (OLS with the RSS; fill by side; a worse line; weights;
      perpendicular squares with `coord_equal()`; groups and facets); a pkgdown reference
      section, "Squares".
- [x] Tests (`tests/testthat/test-geom_squares.R`):
  - builds and renders;
  - squares are square in mm at any aspect ratio;
  - zero residuals draw nothing;
  - `side` options;
  - weights;
  - groups and facets.
- [ ] `examples/` scripts and the animation; a vignette section, probably in "Least Squares by
      Springs" (energy = half the area), with figure 3 in the LAD vignette.
- [x] NEWS; a version bump.
