# `geom_strings()`: strings for least absolute deviations

Plan started 2026-12-12, to flesh out. Context: the LAD vignette ("Least Absolute Deviations by
Weights and Strings") and the strings section of the JDSSV article (Physical Models) draw strings
with `geom_segment()` and hand-built pulleys and weights. A geom would make LAD and quantile
regression figures as easy as the spring figures.

## The design question

A taut string is straight, so on its own it is just `geom_segment()`. A spring shows its force
through the stretch of its coils; a string's force, the tension $T$, does **not** depend on its
length, and that is the whole point of LAD. So the geom has to show the constant pull some other
way. Following the vignette's mechanism (string from the fitted point, through a ring at the
observation, over a pulley to a hanging weight):

- **Ring** at the observation end (`xend`, `yend`): a small open circle, in mm.
- **Tail and weight:** the string continues a few mm past the ring and ends in a small block
  (the hanging mass) whose size shows the tension. All blocks in a plot are the same size
  whatever the residual.
- **`weight` aesthetic = tension**, parallel to `weight` = stiffness in `geom_spring()`.
  Quantile regression: `weight = ifelse(e > 0, tau, 1 - tau)` shows the unequal pulls.
- Minimal alternative: no glyphs, only a line style distinct from springs. Adds little over
  `geom_segment()`.

Recommended: ring + tail + weight, with the `weight` aesthetic for tension.

Open:
- Which way does the tail go? Straight on past the ring (simplest, works in any direction), or
  turned to hang down (more literal, but odd for horizontal strings)?
- Weight glyph: square, rectangle or triangle; area or side proportional to tension?
- Parameters: `ring.size`, `tail.length`, `mass.size` (mm), and switches to turn ring and weight
  off (e.g. `ring = TRUE`, `mass = TRUE`).
- Should the string be drawn from the fitted point to the observation, or the reverse? Match
  `geom_residual_springs()` (`x`, `y` = fitted; `xend`, `yend` = observed), so the ring is at
  the `end`.

Suggestions on these (Claude, 2026-12-13):
- **Tail:** straight on past the ring, as the default. For vertical residuals it then hangs down
  below points under the line, which is physically right; above the line it points up, which is
  acceptable for a glyph. A `hang = "down"` option could come later if needed.
- **Weight glyph:** a filled rectangle, like the mass in the LAD vignette's Figure 1, so the
  figures match. Make its *area* proportional to tension (side ∝ √tension), in mm, so it is the
  same size in every facet, like the springs' `diameter`.
- **Parameters:** `ring.size`, `tail.length`, `mass.size` in mm. To turn a piece off, use an `NA`
  size instead of separate `ring =` / `mass =` switches: two fewer arguments.
- **Direction:** fitted point to observation, as above.

## Pieces

| Piece | Effort |
|---|---|
| `GeomStrings`, `stringsGrob` + `makeContent.stringsGrob()`, `draw_key_strings()` | half a day |
| `geom_residual_strings()` (fit with `quantreg::rq`) | an hour; `quantreg` in Suggests |
| Tests, docs, NEWS, pkgdown reference | a couple of hours |
| LAD vignette: use it where strings are plain (outlier figure, IRLS?) | optional |

## Reuse from `GeomSpring` (`R/GeomSpring.R`)

- `draw_panel()`: transform both ends with `coord$transform()` to npc, then a grob that works in
  mm at draw time (`makeContent`), so rings and weights are round and the same size in every
  facet and at any aspect ratio. Copy the pattern; the path is a straight line, so no
  `spring_path()` equivalent is needed, only the ring circle and weight polygon in mm.
- `remove_missing()`, `arrow`, `subset_gp()`, `has_outline()`/outline drawing if wanted.
- Legend key: adapt `draw_key_spring()` (short line, ring, small weight).

## `geom_residual_strings()` (`R/layer_smooth_fit.R`)

- `layer_smooth_fit()` uses `StatSmooth`'s machinery, which takes any `method` with a
  `predict()` method. So `method = quantreg::rq, formula = y ~ x` gives the LAD line, and
  `method.args = list(tau = 0.9)` a quantile line. **Tested 2026-12-13:**
  `geom_residuals(method = quantreg::rq, formula = y ~ x, method.args = list(tau = tau))` gives
  exactly `rq()`'s fitted values at tau = 0.5 and 0.9 (the LAD vignette's outlier data), and a
  mapped `weight` is passed through to `rq()`. In this stat `x`, `y` are the fitted values and
  `xend`, `yend` the observations, so the ring goes at the `end`. No new stat is needed for the
  fit itself.
- One more accent geom: `GeomStringsAccent <- accent("GeomStringsAccent", GeomStrings)`.
- **`weight` means the same thing in fit and drawing.** In `layer_smooth_fit()`, a `weight`
  aesthetic is the case weight passed to the fit. For `lm()` it multiplies a squared residual, so it
  is the spring's stiffness; for `rq()` it multiplies an absolute residual, so it is the string's
  tension. Weighted LAD is strings with different hanging masses. Say this in the docs.
- **Tension for quantile regression, computed in the stat (by default, not optional).** The pull is
  τ above the line and 1 − τ below, so it depends on the sign of the residual and is not a case
  weight. Have the stat add a computed variable,
  `tension = weight * ifelse(e > 0, tau, 1 - tau)`, with τ from `method.args$tau` (default 0.5),
  and have the geom size its weights by `after_stat(tension)` by default.
- **Points on the line.** An LAD fit passes through at least two of the points (p, in general).
  Their strings have zero length, and their tension is undetermined: the ring supplies whatever
  force in [−T, T] balances the rest. Draw only the ring there, or a hollow weight, with no tail.
  This shows "the ring holds the rod" (the LAD vignette's point) and avoids drawing a pull in a
  direction that means nothing. Needs a tolerance for "on the line".
- Several τ values: one layer per τ (`method.args` is fixed within a layer), e.g. τ = 0.1, 0.5,
  0.9 as three layers in three colours.

## Uses

- LAD vignette: the outlier figure and other plain-string figures; the mechanism figures with
  pulleys stay hand-built.
- JDSSV article: redraw Figures 11 and 12 (now PNGs from the vignette) in `R/`; a quantile
  regression figure (tau = 0.1, 0.5, 0.9); Varignon's frame (strings to a knot, weights below).
- "Springs to Try" could get a strings exercise.

## Prototype (2026-12-13)

Moved into the package 2026-12-15: `R/GeomStrings.R`, `R/geom_strings.R`, and
`R/layer_smooth_fit.R`; the notes below describe the prototype as it was.

`dev/geom-strings.R` (`GeomStrings`, `stringsGrob`, `draw_key_strings()`, `geom_strings()`,
`StatStringsFit`, `geom_residual_strings()`); examples in `dev/geom-strings-examples.R`, figures
in `dev/strings-figs/`. Run with `pkgload::load_all()` (uses `subset_gp()`, `fade_colour()`,
`accent()`, `compute_group_smooth_fit()`).

- Drawn: string through a ring at (`xend`, `yend`), tail straight on, square weight of area
  proportional to `weight`; a string under `zero.tol` (0.05 mm) is a filled ring only (holds the
  line). Defaults: `ring.size = 2.5`, `tail.length = 2`, `mass.size = 2.5` mm; the weight is filled
  with `colour` faded to `mass.alpha = 0.35` unless `fill` is set.
- `geom_residual_strings()`: `method = quantreg::rq`, `formula = y ~ x`; tension
  `weight * 2 * tau` above the line and `weight * 2 * (1 - tau)` below (tau = 0.5 gives 1).
- Room for tails and weights: `setup_data()` adds `xmin/xmax/ymin/ymax` at each string's far end,
  pushed out by (ring/2 + tail + weight) mm, converted to data units by assuming a panel about
  `room.mm = 100` mm across. The scales train on these, so weights aren't clipped at usual plot
  sizes. It is a heuristic: in small panels or with large weights, use a larger `room.mm`; with
  `room.mm = NA` it is off.

Decided (2026-12-15):
- Clipping: keep the `room.mm` heuristic in `setup_data()`. Document it, with `room.mm = NA` to
  turn it off and `expand` / `coord_cartesian(clip = "off")` as alternatives.
- Quantile tension scale: keep `2 * tau` above the line and `2 * (1 - tau)` below, so tau = 0.5
  gives 1 and the LAD plot matches the default `weight = 1`.
- The ring is the point marker: no `geom_point()` under it in the examples or docs (users may still
  add one). Points on the line are shown as filled rings.
- Colour: `geom_residual_strings()` uses the `geom_smooth()` accent blue by default, as residual
  springs do (via `accent()`). The weights are filled with that colour faded to `mass.alpha`
  unless `fill` is set. Other colours (the vignette's red) are set by the user.

## Idea: the direction of the residuals (2026-12-13)

Can the strings from the points to the fit be constrained to be vertical (y ~ x), horizontal
(x ~ y), or perpendicular to the line? `geom_strings()` already draws a string in any direction
(from `x, y` to `xend, yend`), so this is a question for the **stat**: which fit, and where the
foot of each string is on the line. A `direction` argument, for example
`geom_residual_strings(direction = c("vertical", "horizontal", "perpendicular"))`:

- **vertical:** what the prototype does: `rq(y ~ x)`, strings parallel to the y axis.
- **horizontal:** `rq(x ~ y)`, the LAD regression of x on y, with horizontal strings. `StatSmooth`
  can already fit with x and y swapped (`orientation = "y"`, `flipped_aes`), so this may come
  nearly free; it is untested here (and for `geom_residual_springs()` too).
- **perpendicular:** minimize the sum of *perpendicular* distances, sum |y - a - b x| / sqrt(1 + b^2).
  Physically, the collars slide freely along the rod, so each string pulls at right angles to it.
  This is the L1 analog of PCA (perpendicular springs give the first principal axis), often called
  the **L1 orthogonal regression line** or **median line**. A known result (Martini & Schöbel on
  median hyperplanes): some optimal line passes through at least two of the data points, so the
  same search over pairs of points as `lad_line()` in the LAD vignette finds it, with
  perpendicular instead of vertical distances. Not available from `quantreg`; it would be a small
  `method` of our own (`lad_orthogonal()`, say) that returns an object with a `predict()`, or a
  separate stat that computes the feet of the perpendiculars directly. (Check the reference before
  citing it.)

Notes:
- Perpendicular distances depend on the scales of x and y, so this only makes sense with x and y
  in the same units, drawn with `coord_equal()`. Otherwise the strings won't look perpendicular.
- The same option would suit **residual springs**: vertical (`lm(y ~ x)`), horizontal
  (`lm(x ~ y)`), perpendicular (the first principal component). That is the "PCA springs as a
  function" item in TASKS.md (section D), so one shared stat with a `direction` argument could
  serve both geoms, and connect with the "Regression vs PCA" animations.
- Worthwhile? For teaching, yes: y on x, x on y, and the orthogonal line, side by side, for
  springs and for strings, is the classic picture of "which residuals do you minimize". It is
  separate from the first release of `geom_strings()`, though: do vertical first, then add
  `direction` for both geoms together.
