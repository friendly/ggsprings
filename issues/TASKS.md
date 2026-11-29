# ggsprings — TASKS toward CRAN

**Status: 0.5.0 SUBMITTED to CRAN 2026-11-28** (confirmation email clicked). **CRAN incoming
pretest passed** (2026-11-28,
<https://win-builder.r-project.org/incoming_pretest/ggsprings_0.5.0_20261128_232100/>): Windows
(R-devel 2026-11-17 r90926) and Debian (R-devel 2026-11-27 r91004) each `Status: 1 NOTE`, "New
submission" only; no WARNINGs or ERRORs; examples, tests, vignettes and manual OK. Next: the
"newbies" queue for manual review (new packages; typically a few days to a couple of weeks).
**Queue status 2026-11-29** (`foghorn::cran_incoming()`): in `newbies/` since 2026-11-28 23:21;
532 packages in `newbies/`, ggsprings 525th oldest; oldest waiting was submitted 2026-11-09
(20 days). Review not strictly first in, first out, but expect roughly 2–3 weeks (mid-December).
Before submitting: `R CMD check --as-cran` 0 E / 0 W / 1 NOTE ("New
submission"); 58 testthat tests; GitHub Actions `check-standard` on five platforms; win-builder
release and devel (each 1 NOTE, New submission); R-universe builds pass on all platforms
(<https://friendly.r-universe.dev/ggsprings>). No replies yet on the discussion #83 update
(<https://github.com/ggplot2-extenders/ggplot-extension-club/discussions/83#discussioncomment-19984309>);
follow-up comment (on R-universe, submitted to CRAN, pretest passed) posted 2026-11-28
(<https://github.com/ggplot2-extenders/ggplot-extension-club/discussions/83#discussioncomment-19989020>).
Site: <https://friendly.github.io/ggsprings/>.

**Checking the submission's progress:**
- CRAN's incoming folders: <https://cran.r-project.org/incoming/>. A submission moves through
  sub-folders such as `pretest/` → `newbies/` (manual review of new packages) → `pending/` or
  `waiting/` (waiting on the maintainer or CRAN) → `publish/` → `archive/`. Look for
  `ggsprings_0.5.0.tar.gz`.
- The same as a dashboard: cransays, <https://r-hub.github.io/cransays/articles/dashboard.html>
  (refreshed hourly; search for ggsprings).
- From R: `foghorn::cran_incoming("ggsprings")` (install foghorn first).
- A reply from a CRAN reviewer comes by email; answer it by email, and resubmit with an increased
  version number only if they ask for changes.

Background thread: ggplot2-extenders discussion #83, "ggSprings package: Help wanted"
<https://github.com/ggplot2-extenders/ggplot-extension-club/discussions/83>
(teunbrand helped with the docs, EvaMaeRey contributed the smooth-fit code, corybrunson suggested the
`geom_gas()` / log-linear analog).

**Reminder:** the copy installed in RStudio may be old. Run `devtools::install()` before knitting the
README or running examples there; otherwise the old package is used. (This produced broken
README figures once.) `devtools::build_readme()` avoids the problem.

---

## Open

### A. Before CRAN submission

Done 2026-11-28: vignette images moved to `vignettes/figures/` (relative paths, no `here`);
`doc/` untracked and ignored; `.Rbuildignore` anchored (`^examples$`, `^README\.Rmd$`, plus
`cran-comments.md`, `.github`, `.Rhistory`); `cran-comments.md`; GitHub Actions `check-standard`
workflow + badge; Title quotes 'ggplot2'; `Depends: R (>= 4.1.0), ggplot2 (>= 4.0.0)` (kept Depends
so ggplot2 is attached); vignette rewritten in base R, so `tibble`, `dplyr`, `here` dropped from
Suggests; 18 stale `README-*.png` removed from `man/figures`. Local `--as-cran`: 0 E / 0 W / 1 NOTE.

Still to do before submitting:
- [x] GitHub Actions run passes on all five platforms (macOS, Windows, Ubuntu devel/release/oldrel-1).
- [x] `devtools::check_win_devel()` and `check_win_release()` submitted 2026-11-28.
  - [x] R-release result (R 4.6.2): Status 1 NOTE, "New submission" only; in `cran-comments.md`.
  - [x] R-devel result (2026-11-17 r90926): Status 1 NOTE, "New submission" only; in `cran-comments.md`.
  - [ ] Optionally `devtools::check_mac_release()`.
- [x] Submitted 2026-11-28 (`devtools::submit_cran()`; confirmation email clicked). Didn't wait
  for replies on #83; any suggestions there can go into a later version.
  - [x] CRAN incoming pretest (Windows + Debian, R-devel): 1 NOTE each, "New submission" only.
  - [ ] Manual review (newbies queue); answer any reviewer email.
- [ ] **After acceptance:** CRAN badge (`usethis::use_cran_badge()`) and the CRAN install line
  (`install.packages("ggsprings")`) in the README; tag the release
  (`usethis::use_github_release()`); bump to the development version (`usethis::use_dev_version()`,
  0.5.0.9000) with a new NEWS heading.
- [x] (done 2026-11-28: registry commit 61be92c; README has the install line) **Put it on R-universe now** (no need to wait for CRAN): add
  `{"package": "ggsprings", "url": "https://github.com/friendly/ggsprings"}` to `packages.json` in
  <https://github.com/friendly/friendly.r-universe.dev> (it has 20 packages, not yet ggsprings).
  Then add the R-universe install line to the README
  (`install.packages("ggsprings", repos = c("https://friendly.r-universe.dev", "https://cloud.r-project.org"))`).
- [x] Unused images in `man/figures` (`spring-diagram.png`, `horizontal-spring.jpg`,
  `least-squares-geometry.gif`, `least-squares-geometry2.webp`, `spring-icon.png`): **kept on
  purpose**, as candidates for vignettes. If one is used in a vignette, put it (or a copy) in
  `vignettes/figures/` and use a relative path; vignettes can't rely on `man/figures`.
- [x] (reworded) Description still says "with properties of length and tension"; `tension` is now `coils` and
  `weight`. Reword, e.g. "springs whose stretch shows the size of each residual".
- [ ] After acceptance: `usethis::use_cran_badge()`.

### B. Logo and visual polish

- [x] **Hex logo** (2026-11-28): variant A (regression), name in Cooper Black, transparent outside
  the hex. Source `dev/hex-logo.R` (drafts `dev/logo-[ABC].png`); final `man/figures/logo.png`
  (the only `logo.*` there, for hexsession); in the README heading; pkgdown favicons built.
- [x] Weighted-LS example: short, stiff springs were dense blocks. Fixed 2026-11-28 by making
  `weight` divide the number of coils (at least 1) as well as thicken the line (a real spring's
  stiffness is inversely proportional to its coils), plus a new README example (two heavy points
  off the trend; unweighted fit dashed for comparison; colour by weight).
- [ ] Alt text for vignette images (pkgdown accessibility warnings); the README already has it.
- [ ] `vdiffr` snapshot tests: grouped colour, `facet_wrap` with fixed/free scales, `coord_flip`, a
  single vertical spring, each `shape`.
- [ ] Check the acknowledgment names in the README (EvaMaeRey = Gina Reynolds; teunbrand = Teun
  van den Brand).

### C. Vignette and documentation

- [ ] **Think about splitting the vignette.** `least-squares.Rmd` now covers history, Hooke's law,
  mean, centroid, regression (with animation), residual springs for smoothers, and PCA (with
  animation). E.g. (a) physics + mean/centroid, (b) regression and smoothers, (c) PCA; or a short
  "Getting started" (aesthetics, shapes, groups, facets) plus the long "Least squares by springs".
- [ ] Resolve the in-text `**TODO**` about weights (vignette line ~590): `weight` now exists, so
  show a weighted-LS example there.
- [ ] Normal equations: the vignette derives them from force and torque balance; a figure showing
  the two balances would complete this. (The regression animation is now Figure 5, next to it.)
- [ ] Optionally put one of the animations in the README (it currently shows the Matlab PCA GIF
  under "Inspiration"); the recreated gapminder plot could replace the static Loftus image.

### D. Code (can wait until after a first release)

- [ ] `compute_group_smooth_fit()`: with `xseq = ...` it returns predictions only (no `xend`/`yend`),
  so springs/residuals can't be drawn at arbitrary x; `orientation = "y"` / `flipped_aes` untested.
- [ ] Check the smooth-fit family with `glm`, `loess`, `MASS::rlm`, `mgcv::gam`, and
  `formula = y ~ poly(x, 2)` / `splines::ns()` (discussion #83 goal); add tests.
- [ ] PCA springs as a function (e.g. `geom_pca_springs()`, a stat projecting points onto the
  first PC). Only the animation exists (`examples/animate-pca.R`).
- [ ] Later ideas (corybrunson): `autoplot`-style helpers for `lm`/`prcomp`; `geom_gas()` for the
  log-linear "gas pressure" analog (`examples/mosaics.R`, discussion #134).

### E. `examples/` clean-up

- [ ] Sort the scripts: keep `animate-regression.R`, `animate-pca.R`, `gapminder-ex.R`;
  `anscombe.R`, `means-by-springs.R`, `normal-eqns.R`, `spring-hex.R` may be obsolete (check against
  the new API, or delete); `springs.R`/`test-springs.R` are the old ggplot2-book code (now covered by
  tests); `mosaics.R` belongs to the gas/mosaic idea; `spring-network.R` is an unrelated physics
  simulation (Mastodon link), maybe a fun extra example.

---

## Done — log

**2026-11-28.** Survey, then:

- **Redesign of `geom_spring()`** (fixes the long-standing grouping/faceting bug). Coils were
  computed in data units before the coord transform, so they were distorted when the x and y scales
  differed, and their default size changed from panel to panel. Now `makeContent.springGrob()`
  computes them at draw time in mm. API: `diameter` (mm, default 3), `coils` (default 10; replaces
  `tension`, so a longer spring looks more stretched — Hooke's law), `weight` (stiffness: line width
  × `sqrt(weight)`, and case weights in `geom_residual_springs()`), `shape = "zigzag"` (default),
  `"wave"` or `"coil"`. Zigzag/wave keep the same form at every length, so only spacing shows
  stretch; the coil look changed style with length. New `draw_key_spring()`. `n` is passed through;
  zero-length springs are dropped.
- **Removed:** `stat_spring()`/`StatSpring` (broken), `GeomSmoothSpring` (broken under ggplot2 4.0),
  the exported statexpress helpers (`R/qstat.R`), and duplicate smooth-fit definitions (now all in
  `R/layer_smooth_fit.R`, base R, `span`/`level` passed through).
- **Packaging:** NAMESPACE regenerated (smooth-fit family exported and documented); all roxygen in
  markdown; DESCRIPTION Description fixed; `grid`, `utils` imported; `broom` declared; testthat tests;
  `.Rbuildignore` for `_pkgdown.yml`, `docs`, `issues`, `dev`. Version 0.5.0, NEWS.md entry.
- **pkgdown site** (house style: BS5, Roboto/Roboto Slab/JetBrains Mono) on GitHub Pages. The
  vignette uses `pkgdown: as_is: true` so bookdown cross-references work. (The "label(s) not
  found" warnings during builds come from pkgdown's asset-finding pre-render and are harmless.)
- **README** rewritten for users: motivation, install, examples (mean, centroid, residual springs,
  groups, weights), aesthetics and shapes, learn more, inspiration, acknowledgments. The
  potential-energy figure is generated from `vignettes/potential-diagram.R` (its force label was
  fixed: F(x) = −X, not 2X).
- **Examples and vignette:** `examples/gapminder-ex.R` recreated with `geom_residual_springs()`;
  gganimate animations of the rod settling on the regression line (`examples/animate-regression.R`,
  checked against `lm()`) and on the first PC (`examples/animate-pca.R`, checked against
  `prcomp()`), both in the vignette (new "Principal components" section). Their scripts use
  `shape = "coil"`.
- **Hex logo drafts** in `dev/`.
