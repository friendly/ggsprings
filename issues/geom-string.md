# `geom_string()`: strings for least absolute deviations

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

## Pieces

| Piece | Effort |
|---|---|
| `GeomString`, `stringGrob` + `makeContent.stringGrob()`, `draw_key_string()` | half a day |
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
  `predict()` method. So `method = quantreg::rq, formula = y ~ x` should give the LAD line, and
  `method.args = list(tau = 0.9)` a quantile line. **Untested**: check that `StatSmooth` passes
  `rq` fits through (`se = FALSE` is already set).
- One more accent geom: `GeomStringAccent <- accent("GeomStringAccent", GeomString)`.
- Tension for quantile regression could be computed in the stat from the sign of the residual and
  `tau`, so the user doesn't have to map it.

## Uses

- LAD vignette: the outlier figure and other plain-string figures; the mechanism figures with
  pulleys stay hand-built.
- JDSSV article: redraw Figures 11 and 12 (now PNGs from the vignette) in `R/`; a quantile
  regression figure (tau = 0.1, 0.5, 0.9); Varignon's frame (strings to a knot, weights below).
- "Springs to Try" could get a strings exercise.
