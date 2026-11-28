# ggsprings — TASKS toward CRAN

Survey done 2026-11-28 against ggplot2 4.0.4 / R 4.6.2. Last code activity: Apr–Sep 2025 (v0.1.0).

**Current state in brief:** `R CMD check --as-cran` on the built tarball gives 0 errors, 0 warnings, 3 NOTEs.
That's misleading, though. The `NAMESPACE` is stale, so none of the smooth-fit functions
(`geom_residual_springs()` etc.) are exported. There are no tests, and the core geom has a design problem
that shows up with grouping and faceting (§1).

Background thread: ggplot2-extenders discussion #83, "ggSprings package: Help wanted"
<https://github.com/ggplot2-extenders/ggplot-extension-club/discussions/83>
(teunbrand helped with the docs, EvaMaeRey contributed the smooth-fit code, corybrunson suggested the
`geom_gas()` / log-linear analog). I couldn't find a separate thread on grouping or faceting. The behavior
below is what I reproduced.

## Progress log

**2026-11-28 — redesign done (§1, most of §2).** Decisions: `diameter` in mm; fixed number of `coils`
(default 10) instead of `tension`, so stretch shows length (Hooke's law); new `weight` aesthetic =
stiffness, drawn as `linewidth * sqrt(weight)` and passed to the smoother as case weights.
Coils are computed at draw time by `makeContent.springGrob()` (option B below). `stat_spring()`/
`StatSpring`, `GeomSmoothSpring`, `R/qstat.R` and the duplicate smooth-fit files were removed; smooth-fit
code is consolidated in `R/layer_smooth_fit.R`. Added `draw_key_spring()`, testthat tests (39 passing),
pkgdown site. `R CMD check --as-cran`: 0 E / 0 W / 1 NOTE (pkgdown URL 404 until Pages is on).
Vignette examples are updated to the new API. **README.Rmd is not updated** (see §5).

**2026-11-28 (later): version bumped to 0.5.0** with a NEWS.md entry. Since the first log entry:
stretched springs drawn as waves; README rewritten (home page rebuilt); gapminder example recreated
with `geom_residual_springs()`; gganimate animations of the regression line and of PC1 settling,
both in the vignette (new "Principal components" section).

Open visual question (**resolved: they're waves now**): very stretched springs (few coils, long length) draw as cusped arcs rather than
a gentle wave. A real stretched spring seen from the side looks more like a sine wave. Could fade the
looping as pitch/diameter grows.

---

## 1. Core design bug: grouping / faceting (the "unresolved issue")

Reproduced with `mtcars`, `aes(colour = cyl)` and with `facet_wrap(~cyl)` + `geom_residual_springs()`.

- [x] **Spring coils are computed in data units, not on screen.** `create_spring()` runs inside
  `draw_panel()` *before* `coord$transform()`, so the circle generating each coil is a circle in (x, y)
  data space. When the x and y scales differ (e.g. `wt` ≈ 1.5–5.5 vs `mpg` ≈ 10–35), coils turn into flat
  zig-zags or near-straight lines. They only look right with `coord_equal()` and comparable ranges.
  The ggplot2-book version has the same limitation.
  - Fix option A: in `draw_panel()`, call `coord$transform(data, panel_params)` first, then build the
    spring in normalised [0,1] panel coordinates (diameter in npc), then hand it to
    `GeomPath$draw_panel()` with an identity-style coord, or build a `polylineGrob` directly.
  - Fix option B (most robust): return a custom grob with a `makeContent()` method so the coils are
    computed in absolute units (mm) at draw time. This survives resizing and aspect changes, the way
    `ggforce`/`ggrepel` do it. Then `diameter` could be given in mm, like `linewidth`.
- [x] **Default `diameter` depends on the panel.** `data$diameter %||% (.025 * diff(range(data$x)))` is
  evaluated in `draw_panel()`, i.e. per facet panel and from the x range of the spring endpoints only.
  So springs differ in size from facet to facet (very visible with `scales = "free_x"`). A single
  vertical spring (x == xend, as in every residual spring) gives `diameter = 0` and errors in
  `create_spring()`. This goes away once option A or B above is in place (default in npc/mm).
- [x] **`setup_data()` makes character groups.** It pastes `group` with the row number (`"1-3"`, and
  `"-1-3"` when there is no grouping), giving character groups. Simpler and safer: `data$group <-
  seq_len(nrow(data))` per panel, or keep the integer group and split on row index inside `draw_panel()`.
- [x] **No spring legend key.** `GeomSpring` has no `draw_key`, so the legend shows the default (point).
  Set `draw_key = draw_key_path`, or write a small `draw_key_spring()`.
- [ ] (testthat tests added; still TODO) Add a `vdiffr` snapshot test for: grouped colour, `facet_wrap` with fixed and free scales,
  `coord_flip`, and a single vertical spring.

## 2. Broken / non-functional code

- [x] **`stat_spring()` is broken.** `diameter`/`tension` are passed as params, but
  `StatSpring$compute_panel()` doesn't accept them ("Ignoring unknown parameters"), so `data$tension` is
  NULL and `create_spring()` fails (`argument is of length zero`). Decide whether to keep `StatSpring`
  (EvaMaeRey suggested dropping it in favour of geom-only). If kept, add the params to `compute_panel()`
  and fill in the aesthetics when they're missing.
- [x] **`geom_spring(n = )` is ignored.** `n` is a formal argument but isn't put into `params`, so it
  never reaches `draw_panel()`. `linemitre` isn't exposed either.
- [x] **`GeomSmoothSpring` fails under ggplot2 4.0.** `default_aes` has no `colour`, giving the error
  "Cannot recycle `colour` and `alpha`". It duplicates `GeomSpringAccent`, so delete it
  (`R/GeomSmoothSpring.R`) and update `examples/anscombe.R`.
- [x] **Duplicate definitions.** `compute_group_smooth_fit()` is in both `R/compute_group_smooth_fit.R`
  and `R/stat_smooth_fit.R`. `StatSmoothFit`, `stat_smooth_fit()` and `geom_smooth_fit()` are each
  defined twice (`R/layer_smooth_fit.R` and `R/stat_smooth_fit.R`). Which one wins depends on collation
  order, and today the `qlayer()` version in `stat_smooth_fit.R` does. Merge into one file.
- [ ] **`compute_group_smooth_fit()`:**
  - uses `dplyr::mutate()`, but dplyr is only in Suggests → rewrite in base R (`data$xend <- ...`);
  - hard-codes `n = 80, span = 0.75, level = .95` and ignores the `level`/`span` arguments;
  - the `xseq` branch never sets `xend`/`yend`, so springs/residuals can't be drawn with it;
  - assumes `StatSmooth$compute_group()` returns rows in the same order as `data` with no NA rows
    dropped. Check `na.rm` and duplicated `x`.
  - `flipped_aes` / `orientation = "y"` is untested.
- [x] **`R/qstat.R`** contains the `statexpress` helpers (`qstat*`, `qlayer`, `proto_update`,
  `qproto_update`), all marked `@export`. They aren't part of this package's purpose, they produce the
  check NOTEs, and `qstat_group()` is wrong (sets a field called `qstat_group` instead of
  `compute_group`). Inline what's needed and delete the rest; don't export them.
- [x] `create_spring()` validation: `diameter < 0` is accepted; `n < 0` passes the `n == 0` check;
  a zero-length spring (residual exactly 0) gives `n_points = 0`, which is OK but worth a test; `n_points`
  isn't an integer (`seq(length.out=)` rounds up silently).

## 3. Design decisions to settle (the API)

- [x] **What does `tension` mean?** In `create_spring()` it's really the coil *pitch* factor
  (`n_revolutions = length / (diameter * tension)`). The default `tension = springlength` means
  `n_revolutions = 1/diameter`: a fixed number of coils, so longer springs look more stretched. That's
  the physically right picture, but the name and the docs ("calibrated as the total distance moved …
  divided by the size of the generating circle") are confusing. Consider renaming it/adding a `coils`
  argument (number of turns) and documenting the physics in the vignette.
- [x] **Add a `weight` aesthetic** (spring constant *k*, default 1) to show weighted least squares —
  TODO in `R/GeomSpring.R:40` and in the vignette. It could map to `linewidth` or to coil density, and
  pass through as `weight` to `StatSmooth` in `stat_smooth_fit()`.
- [ ] Public API for the smooth-fit family. Currently `layer_smooth_fit()`, `stat_smooth_fit()`,
  `geom_smooth_fit()`, `geom_residuals()`, `geom_residual_springs()`, plus the leftover
  `geom_smooth_residuals()`. Pick final names, document them, check that `method = glm/loess/MASS::rlm/
  mgcv::gam` and `formula = y ~ poly(x, 2)` / `splines::ns()` all work (discussion #83 goal).
- [ ] `aes_color_accent <- GeomSmooth$default_aes["colour"]` is captured when the package is built
  (in ggplot2 4.x this is `from_theme(accent)`). Fine with ggplot2 ≥ 4.0, but then require
  `ggplot2 (>= 4.0.0)` explicitly, or use `from_theme(accent)` directly.
- [ ] Possible later work (corybrunson): convenience `autoplot`-style functions for `lm`/`prcomp`; a
  `geom_gas()` for the log-linear pressure analog (`examples/mosaics.R`, discussion #134). Out of scope
  for the first CRAN release.

## 4. Packaging / CRAN hygiene

- [x] Run `devtools::document()`: `NAMESPACE` is stale and doesn't export `geom_residual_springs`,
  `geom_residuals`, `geom_smooth_fit`, `stat_smooth_fit`, `layer_smooth_fit`, `qstat*` …. The installed
  package therefore can't run its own README/vignette examples. (`load_all()` hides this.)
- [ ] `Depends: ggplot2` → move to `Imports: ggplot2 (>= 4.0.0)` with `@importFrom ggplot2 ggproto Geom
  GeomPath GeomPoint GeomSegment GeomSmooth Stat StatSmooth aes layer draw_key_path …`, or keep Depends,
  but still import explicitly. Add `grid` if option B in §1 is used.
- [ ] Imports/Suggests: drop `dplyr` from code; vignette uses `broom::` (undeclared — check NOTE),
  `here`, `matlib`, `tinytable`, `bookdown`. Trim heavy Suggests; replace `here` in the vignette.
- [ ] DESCRIPTION: Description must not start with the package name (check NOTE); quote 'ggplot2';
  fix `"geom_path""` and "mutivariate"; Title in title case without "ggplot2 Extension" redundancy
  e.g. "Draw Springs in 'ggplot2' to Illustrate Least Squares". Bump `RoxygenNote`.
- [ ] Roxygen: convert Rd macros to markdown in `R/geom_spring.R` (`\code{}`, `\link[ggplot2]{}`,
  `\describe{}`); `stat_spring` docs; document the smooth-fit family; fix `qlayer` title ("title Quickly…").
  Replace every `# None yet` with real `@examples`.
- [ ] Remove tracked build artifacts: `doc/` (2 MB HTML), `Meta/`, `vignettes/least-squares_files/`.
  Add `inst/doc`, `doc`, `Meta` to `.gitignore` (`/Meta/` is listed but `doc/` isn't).
- [ ] `.Rbuildignore`: add `^issues$`, `^examples$` (current `examples/` pattern is not anchored regex),
  `^README\.Rmd$`, `^\.Rhistory$`.
- [x] Add `testthat` (3e) tests (done; vdiffr snapshots still TODO): `create_spring()` edge cases, layer data for `geom_spring()` /
  `geom_residual_springs()` with groups and facets, `vdiffr` snapshots.
- [ ] Add a GitHub Actions R-CMD-check workflow (`usethis::use_github_action("check-standard")`) and
  check on win-builder / R-devel / macOS before submitting.
- [ ] `cran-comments.md`, `NEWS.md` entry for 0.2.0 (or 1.0.0), `usethis::use_cran_badge()`.

## 5. README / vignette / docs

- [x] README.Rmd rewritten (2026-11-28) as a user-facing README: motivation, install, live examples
  (mean, centroid, residual springs, groups, weights), aesthetics, learn more, inspiration (Loftus
  images, PCA animation), acknowledgments. Dropped "What's inside" source dumps, `knitrExtra::`
  packaging notes, the vignette-as-child, and the TODO list (folded in below). The potential-energy
  figure is now generated from `vignettes/potential-diagram.R` (its label was fixed: F(x) = -X, not 2X).
  - [x] README figures had been knitted in RStudio with the *installed* ggsprings 0.1.0 (old
    data-unit diameter → quarter-turn arcs). Re-knitted with `devtools::build_readme()`. **Reinstall
    the package before knitting in RStudio.**
  - [x] (2026-11-28) Spring shapes: added `shape = c("zigzag", "wave", "coil")`, default zigzag, so
    springs of different lengths have the same form and only spacing shows stretch (the "coil" look
    changed style with length, which made the mean example look wrong). Remaining: short, stiff
    springs in the weighted-LS example are still dense.
  - [ ] **Later (was):** revisit the spring-shape examples in the README ("Spring aesthetics" chunk: lengths
    vs. coils, and the weighted-LS example where stiff, short springs become dense blobs). The
    `aesthetics` chunk in README.Rmd was edited but README.md has **not** been re-knit since.
  - [ ] Check the acknowledgment names (EvaMaeRey = Gina Reynolds; teunbrand = Teun van den Brand).
- [ ] Vignette `least-squares.Rmd`: verify that it builds from the installed package (it currently
  relies on functions that aren't exported). Resolve the in-text `**TODO**` (weights, line 584). Replace the
  "ggsmoothfit / statexpress" paragraph (now in-package). Consider a second, short "Getting started"
  vignette on aesthetics (diameter/coils/weight/colour, groups, facets).
- [ ] Hex logo (`man/figures/spring-icon.png` exists; make a proper `logo.png`).
- [ ] **Think about splitting the vignette.** `least-squares.Rmd` now covers history, Hooke's law,
  mean, centroid, regression (with animation), residual springs for smoothers, and PCA (with
  animation). Possibly too much for one vignette, e.g. (a) physics + mean/centroid, (b) regression
  and smoothers, (c) PCA; or a short "Getting started" plus the long "Least squares by springs".

From the **old README TODO list** (Apr 2025):

- [x] Finish documenting the package (ggproto docs, `@inheritParams`); now done, all roxygen markdown.
- [ ] Add more examples illustrating spring aesthetics and features (see README "Later" item above
  and the "Getting started" vignette idea).
- [x] Use the package to re-create the [gapminder example](../examples/gapminder-ex.R) (Loftus
  plot): done 2026-11-28 with `geom_residual_springs()` + `scale_x_log10()`; no model fitting or
  `tension` needed. Could replace the static `loftus-springs-ex1.png` in the README (later, with the
  spring-shape pass).
- [x] (2026-11-28: `examples/animate-regression.R` simulates a damped rod pulled by Hooke's-law
  springs; it settles on the LS line. GIF in `man/figures/least-squares-springs.gif`, added to the vignette
  (Figure 5). Next: README; maybe the PCA version with perpendicular springs.) Try `gganimate` for an animated example (e.g. the line/rod settling to the LS solution, or
  the PCA line rotating as in the Matlab animation).
- [ ] Make a hex logo (same as above).
- [ ] Vignette: explain the connection between least squares and springs better.
  - [x] Illustrate a sample mean by springs: $\Sigma (x - \bar{x}) = 0$ and minimizes $\Sigma (x - \bar{x})^2$
    (in vignette and README).
  - [ ] Illustrate least squares regression in relation to the normal equations (the vignette
    derives them from force/torque balance around line 410; a figure showing the two balances
    would complete this).
- [ ] PCA by springs (perpendicular springs to the major axis). Animation done 2026-11-28:
  `examples/animate-pca.R` (rod pivoting at the centroid, perpendicular springs; settles on PC1,
  checked against `prcomp()`), GIF `man/figures/pca-springs.gif`, added to the vignette (new "Principal components" section).
  No *function* yet. Would need a stat
  computing orthogonal projections onto the first PC (e.g. `geom_pca_springs()`), cf. the Loftus
  image and discussion #83.
- [x] pkgdown site: `_pkgdown.yml` (house style: BS5, Roboto/Roboto Slab/JetBrains Mono), built to
  `docs/` (2026-11-28). Vignette gets `pkgdown: as_is: true` so bookdown cross-refs work.
  Still to do:
  - [x] Turn on GitHub Pages (from `master` /docs) so <https://friendly.github.io/ggsprings> is live
    (done 2026-11-28 via `gh api`).
  - [x] README referenced a missing `man/figures/potential-energy.png`; the new README generates
    the figure from `vignettes/potential-diagram.R` instead.
  - [ ] Add alt text to README/vignette images (pkgdown accessibility warnings).
  - [x] Vignette figure refs: all resolve in the rendered article. The "label(s) not found"
    warnings come from pkgdown's asset-finding pre-render (`vignettes/--find-assets.html`), not the
    final render -- harmless. Still TODO: replace `here::here("man/figures/...")` with paths that
    work in R CMD check.
  - [ ] Add a logo (`man/figures/logo.png`) → pkgdown favicons via `pkgdown::build_favicons()`.
  - [ ] Drop the "Internal helpers" (`qlayer`) section once `R/qstat.R` is removed.
- [ ] Clean up `examples/`: `gapminder-ex.R` (README TODO: recreate it), `spring-network.R` (new,
  Sep 2025), `mosaics.R` (belongs to a gas/mosaic project, not here), `springs.R`/`test-springs.R`
  (fold into tests). `gganimate` example (README TODO).

## 6. Suggested order

1. §1 redesign of `GeomSpring` drawing (screen-space coils) + `draw_key` + group fix — the blocker.
2. §2 clean-ups: delete `GeomSmoothSpring.R`, `qstat.R`; merge the smooth-fit files; fix `stat_spring`,
   `n`. Settle §3 names/semantics at the same time.
3. `document()`, imports, DESCRIPTION, tests, GHA check (§4).
4. README/vignette/pkgdown/logo (§5), then CRAN submission.
