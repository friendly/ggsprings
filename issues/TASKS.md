# ggsprings — TASKS toward CRAN

**Status 2026-12-23: CRAN reviewed 0.5.0 and asked for changes** (references in the Description;
`\value` in `Spring_protos.Rd`). Decision: resubmit as **0.6.0, with everything on `master`**, rather
than a minimal 0.5.1 (branch `cran-fix`, merged into `master`). CRAN submissions are closed
2026-12-22 to 2027-01-07 (<https://cran.r-project.org/submit.html>).
- [x] `\value` for every exported object; references with verified DOIs/ISBN in the Description.
- [x] Vignettes restore `options()`; README no longer says "not yet on CRAN"; unused images in
  `man/figures` kept, but left out of the package by `.Rbuildignore`.
- [x] Local `--as-cran`: 0 E / 0 W / 1 NOTE (New submission); also OK with suggested packages hidden.
- [x] GitHub Actions (five platforms: OK) and win-builder (release, devel: 1 NOTE each, New submission)
  for 0.6.0; results in `cran-comments.md`.
- [ ] **CRAN is closed until 2027-01-07** (Dec 22 to Jan 7, resubmissions too; checked 2026-12-23: the
  form at <https://xmpalantir.wu.ac.at/cransubmit/> is offline). 0.6.0 is ready; don't change the
  package code before then, or rerun the checks. When it reopens:
  - [ ] a day or so before: `devtools::check_win_devel()` again (R-devel will have moved on);
  - [ ] `devtools::submit_cran()` from `master`, and click the link in the confirmation email;
  - [ ] tag the submitted commit `v0.6.0`.

**Status: 0.5.0 SUBMITTED to CRAN 2026-11-28** (confirmation email clicked). **CRAN incoming
pretest passed** (2026-11-28,
<https://win-builder.r-project.org/incoming_pretest/ggsprings_0.5.0_20261128_232100/>): Windows
(R-devel 2026-11-17 r90926) and Debian (R-devel 2026-11-27 r91004) each `Status: 1 NOTE`, "New
submission" only; no WARNINGs or ERRORs; examples, tests, vignettes and manual OK. Next: the
"newbies" queue for manual review (new packages; typically a few days to a couple of weeks).
**Queue status 2026-11-29** (`foghorn::cran_incoming()`): in `newbies/` since 2026-11-28 23:21;
532 packages in `newbies/`, ggsprings 525th oldest; oldest waiting was submitted 2026-11-09
(20 days). Review not strictly first in, first out, but expect roughly 2–3 weeks (mid-December).
**Queue status 2026-12-16:** still in `newbies/`; 697 packages there, ggsprings 180th oldest;
oldest waiting submitted 2026-11-22 (so the queue moved from 2026-11-09 to 2026-11-22 in 17 days).
Before submitting: `R CMD check --as-cran` 0 E / 0 W / 1 NOTE ("New
submission"); 58 testthat tests; GitHub Actions `check-standard` on five platforms; win-builder
release and devel (each 1 NOTE, New submission); R-universe builds pass on all platforms
(<https://friendly.r-universe.dev/ggsprings>). No replies yet on the discussion #83 update
(<https://github.com/ggplot2-extenders/ggplot-extension-club/discussions/83#discussioncomment-19984309>);
follow-up comment (on R-universe, submitted to CRAN, pretest passed) posted 2026-11-28
(<https://github.com/ggplot2-extenders/ggplot-extension-club/discussions/83#discussioncomment-19989020>).
Site: <https://friendly.github.io/ggsprings/>.

**Development while waiting (since 2026-11-29):** tag `v0.5.0` marks the commit actually submitted
(`be0264a`, the SHA in `CRAN-SUBMISSION`); `master` is now `0.5.0.9000` and carries new vignette work,
so the site shows it. **If the CRAN reviewer asks for changes**, do not resubmit `master`: branch from
the tag (`git switch -c cran-fix v0.5.0`), fix, bump to 0.5.1, resubmit, then merge the fix back into
`master`.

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
  (`install.packages("ggsprings")`) in the README; make a GitHub release from the existing `v0.5.0`
  tag (`usethis::use_github_release()`, or by hand on GitHub). (Already done 2026-11-29: tag
  `v0.5.0`; dev version 0.5.0.9000 with a NEWS heading.)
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
- [x] (2026-12-01) `least-squares`: `fig-alt` added to `mean-springs`, `centroid-springs`,
  `anscombe1`, `anscombe2`, the opening spring image and the Levi figure. Then
  `beyond-regression`: `residual-springs` and `anscombe3`. pkgdown now reports no missing alt text
  for any article. Remaining: perhaps short `fig-alt`s for the long captions.
- [ ] (older note) Alt text for vignette images (pkgdown accessibility warnings, in `least-squares` and
  `beyond-regression`); the README already has it. knitr uses `fig-cap` as the alt text when there is
  no `fig-alt`, so captioned figures are covered; pkgdown only flags the uncaptioned chunks
  (`mean-springs`, `centroid-springs`, `anscombe1`, `anscombe2`, `residual-springs`, `anscombe3`,
  and the opening `horizontal-spring2.png`). Either add `fig-alt` to these or give them captions
  (which also numbers them). Also: the Levi figure's caption is only "_Source_: ...", so it needs a
  real `fig-alt`; and long captions make poor alt text, so a short `fig-alt` can help there too.
- [ ] `vdiffr` snapshot tests: grouped colour, `facet_wrap` with fixed/free scales, `coord_flip`, a
  single vertical spring, each `shape`.
- [ ] Check the acknowledgment names in the README (EvaMaeRey = Gina Reynolds; teunbrand = Teun
  van den Brand).

### C. Vignette and documentation

- [x] Split the vignette (2026-11-29): "Least Squares by Springs" (`least-squares.Rmd`: history,
  Hooke's law, mean, centroid, regression, geometry, data ellipse/Anscombe) and "Beyond Simple
  Regression" (`beyond-regression.Rmd`: residual springs for smoothers, Gaines' machine, weighted LS,
  PCA). Still possible: a short "Getting started" vignette (aesthetics, shapes, groups, facets).
- [x] Weights `**TODO**` resolved: new "Weighted least squares" section (2026-11-29).
- [x] Animation article "Animating Springs" (2026-11-29), pkgdown only.
- [x] "A network of springs", final section of "Animating Springs" (2026-12-01): physics, relation
  to force-directed layout, snapshots and GIF. Code in `vignettes/R/spring-network.R`.
- [ ] The network GIF is 1.4 MB (the PCA one is 454 KB); keeping every 25th step instead of every
  15th in the `network-anim` chunk would shrink it.
- [ ] Notes for articles that read external files (pkgdown 2.2.1): pkgdown also knits a purl copy
  from the package root, so a `knitr::read_chunk()` chunk needs `purl = FALSE`, and the purl
  parser stops at the first `)` in the call, so keep it a plain string path. A chunk must not
  `<<ref>>` a code chunk of its own label. A `bibliography:` relative path fails (pandoc runs in a
  temp dir); use `` "`r normalizePath('../references.bib', '/')`" ``.
- [ ] Normal equations: the vignette derives them from force and torque balance; a figure showing
  the two balances would complete this. (The regression animation is Figure 5, next to it.)
- [ ] `examples/animate-*.R` now duplicate the code in `vignettes/articles/animating-springs.Rmd`;
  could be cut down to the code, pointing to the article for the explanation.
- [ ] Anscombe quartet figure (`least-squares`, Fig 8): the 10 short springs at x = 8 in set IV
  crowd into a blob; maybe a smaller `diameter` for the faceted plot.
- [ ] Math: keep pkgdown `math-rendering: mathjax`. KaTeX breaks the bookdown equation labels
  (`(\#eq:...)` become `\tag{}` only under MathJax). After changing math or the template, check
  the built pages in headless Chrome (`chrome --headless=new --dump-dom`): every `.math` span should
  contain an `mjx-container`.
- [ ] **Package size:** the source tarball is 4.0 MB (2026-12-02), close to CRAN's 5 MB limit.
  The installed vignettes `least-squares` (1.05 MB) and `beyond-regression` (0.80 MB) are large
  because they embed their GIFs. If needed, do what `mds-springs` does: show the GIF only on the
  website (`eval: !expr identical(Sys.getenv("IN_PKGDOWN"), "true")`) and `.Rbuildignore` the GIF
  file.
- [ ] `\boldsymbol` is not defined in the site's MathJax (it shows as red text); use `\mathbf`.
  (Fixed 2026-12-02 in `least-squares` and `mds-springs`; check new math for it.)
- [ ] Optionally put one of the animations in the README (it currently shows the Matlab PCA GIF
  under "Inspiration"); the recreated gapminder plot could replace the static Loftus image.

### D. Code (can wait until after a first release)

- [x] More least squares problems as springs (notes in `issues/more-least-squares.md`): MDS is now
  its own vignette, "Multidimensional Scaling by Springs" (2026-12-02); the others are problems
  with hints in the vignette "Springs to Try" (2026-12-01). Still open:
  - non-metric MDS (only sketched in the MDS vignette: rest lengths reset by isotonic regression,
    and the map's size fixed);
  - perhaps an `mds_springs(d)` helper that builds the complete network from a `dist` object;
  - perhaps a fully worked smoothing example (chain of springs at a few λ, or animated over λ).

- [ ] Prettier springs (design notes in `issues/pretty-springs.md`). Outline and `"helix"` are
  done (2026-12-01); still open:
  - end leads and loops;
  - perhaps a `spring_style()` object with presets (for now the options are plain arguments to
    `geom_spring()`);
  - perhaps a wider default `outline.linewidth` for thick springs.

- [ ] `compute_group_smooth_fit()`: with `xseq = ...` it returns predictions only (no `xend`/`yend`),
  so springs/residuals can't be drawn at arbitrary x; `orientation = "y"` / `flipped_aes` untested.
- [ ] Check the smooth-fit family with `glm`, `loess`, `MASS::rlm`, `mgcv::gam`, and
  `formula = y ~ poly(x, 2)` / `splines::ns()` (discussion #83 goal); add tests.
- [ ] PCA springs as a function (e.g. `geom_pca_springs()`, a stat projecting points onto the
  first PC). Only the animation exists (`examples/animate-pca.R`).
- [ ] Later ideas (corybrunson): `autoplot`-style helpers for `lm`/`prcomp`.
- [ ] `geom_strings()` and `geom_residual_strings()`: **moved into `R/` 2026-12-15** (plan in
  `issues/geom-strings.md`; decisions: `room.mm` heuristic, `2 * tau`, ring as the point marker,
  accent blue). Still to do:
  - horizontal residuals (`orientation = "y"`) are not supported (documented); see the
    `direction` idea below;
  - perhaps a strings exercise in "Springs to Try";
  - perhaps `outline.color` as an alias of `geom_spring(outline.colour =)`.
- [ ] `geom_squares()` and `geom_residual_squares()`: a square on each residual, area = e^2, the
  total area = RSS (after an X post by @matheorems, gradient descent shown by shrinking squares).
  Plan `dev/geom-squares.md`, prototype `dev/geom-squares.R`, figures `dev/squares-figs/`
  (2026-12-15). Decided: `side = "inward"` default, largest drawn first, quite transparent fill
  (0.12), case weights as rectangles |e| by w|e|. **In `R/` (2026-12-15, 0.5.0.9700):** free-y
  caveat documented, computed `rss` (all residual layers), `draw_key_squares()`, PCA example.
  **Animation done** (`examples/animate-gd-squares.R`, 3 panels). `fill.alpha` fades any fill;
  color by side with `aes(color = after_stat(side))`. **Vignette "Least Squares by Squares"
  in `vignettes/` (2026-12-15).** Still to do:
  - try the animation's other settings (`path = "descent"` with momentum 0 or 0.9; a shorter
    first stage); side by side with springs;
  - perhaps a `direction`-based stat for perpendicular squares (`animate-pca-squares.R` computes
    the feet of the perpendiculars by hand).
  - perhaps the X at the least squares line in the GD animation's contour panel 25% larger
    (size 3 to 3.75), as in the vignette's Figures 5 and 7 (regenerating the GIF takes ~4 min).
  - (done 2026-12-16) squares colored by side in the GD animation (Figure 8); the perpendicular
    squares animated (`examples/animate-pca-squares.R`, in the Example Scripts article).
- [ ] Later: a `direction` argument (`"vertical"`, `"horizontal"`, `"perpendicular"`) for residual
  strings **and** springs: y ~ x, x ~ y, and the perpendicular fit (PCA for springs; the L1
  orthogonal "median line" for strings, which may pass through two data points, so a search over
  pairs finds it). One shared stat; this also covers "PCA springs as a function" below. Notes at
  the end of `issues/geom-strings.md`.
- [x] ~~`geom_gas()` for the log-linear "gas pressure" analog (`dev/old-examples/mosaics.R`, discussion
  #134).~~ Done in **ggmosaic2** instead (0.6.0, 2026-12-06), not here: vignette "Visualizing
  loglinear models: the pressure model", `geom_mosaic(area = "expected", jitter = TRUE)`, and IPF
  animated with `ipf_steps()` / `ipf_gif()`.
  <https://friendly.github.io/ggmosaic2/articles/pressure-model.html>

### E. `examples/` clean-up

- [x] (done 2026-12-16) Sort the scripts. Kept 11 in `examples/`, each listed with its figure or
  GIF in the new pkgdown article "Example Scripts" (`vignettes/articles/examples.Rmd`, under "How
  it works"). Moved 7 to `dev/old-examples/` (`springs.R`, `test-springs.R`, `means-by-springs.R`,
  `anscombe.R`, `normal-eqns.R`, `spring-hex.R`, `mosaics.R`): old API (`tension`,
  `GeomSmoothSpring`), the ggplot2-book code, or other projects.
- [ ] `spring-network.R` could be cut down to point to `vignettes/R/spring-network.R`.
- [x] (fixed 2026-12-16) `strings-weber.R`: `annotation_borders(color = )` gave a "Duplicated
  aesthetics" warning; it has its own `colour` argument.
- [x] (2026-12-16) `docs/articles/articles/*.html` are not stale: pkgdown writes them as redirects
  from the old paths of the website-only articles, on every full build. Keep them.

---

## Done — log

**2026-12-16.** README, example scripts and an Articles page on the website, two squares animations.

- **README** (`b69257f`, `1cecd71`, `ca4ccc1`):
  - **Version line** after the `# ggsprings` heading, as in heplots and vcdExtra:
    `` Version `r getNamespaceVersion("ggsprings")`; documentation built for `pkgdown` `r Sys.Date()` ``.
    It reads the *installed* version, so install before knitting (see the reminder above).
  - **Badges:** lifecycle "experimental" removed; R-universe badge added. Now R-CMD-check,
    R-universe, Last Commit, Docs. Not wanted: DeepWiki. Later: CRAN and downloads badges after
    acceptance; perhaps a Zenodo DOI with a GitHub release.
  - **Learn more:** a "Least Squares by Squares" entry, before the package website link.
  - `README-mean` figure height changed (`fig.height = 3.5`).
  - Development notes: strings and `geom_squares()` (total area = RSS) in their own paragraph;
    the sentence with the development version dropped (the version line has it).
- **Example scripts on the website** (`d32da37`):
  - New pkgdown article "Example Scripts" (`vignettes/articles/examples.Rmd`, website only; now
    under "Drawing and animating"): the scripts in `examples/` by topic (springs, networks,
    `geom_residual_springs()`, strings, squares). Each heading links to the script on GitHub,
    followed by a short description and its GIF (from `vignettes/figures/`) or a figure drawn by
    running the script when the article is built (animation code skipped; `fig.keep` picks the
    plot).
  - 7 old scripts moved to `dev/old-examples/`.
  - The vignettes' mentions of `examples/*.R` are now links to GitHub; Animating Springs points
    to the new article.
  - Full site rebuild, which also added the `geom_squares()` reference pages to `docs/`.
  - `docs/articles/articles/animating-springs.html` deleted as stale (`e1506b1`); it is in fact a
    pkgdown redirect, recreated by the next full build.
- **Squares animations** (`6b8a399`):
  - New `examples/animate-pca-squares.R`: the perpendicular squares figure of the squares
    vignette (`mtcars` wt and mpg, standardized), animated. The line moves as the rod of
    `animate-pca.R` (springs perpendicular to it; torque = sum(d * p)), from 75 degrees off PC1,
    damping 0.3. Squares orange above the line, blue below. Right panels: the total area for a
    line at each angle (a sinusoid, "PC1: least area", "PC2: most area") and over time. GIF
    `vignettes/figures/pca-squares.gif` (2.2 MB, in `.Rbuildignore`), in the Example Scripts
    article only. No package changes needed.
  - `animate-gd-squares.R`: the same side colors; the vignette's Figure 8 re-rendered, caption
    and alt text updated.
  - `strings-weber.R`: `annotation_borders(colour = )`; `color =` gave a "Duplicated aesthetics"
    warning, and the borders were drawn in the default grey50.
- **Articles page** (`14f749b`): "Articles" in the navbar links to `articles/index.html` (no
  dropdown). Four sections with a `desc:` (`_pkgdown.yml`): Least squares by springs; Other
  pictures of a fit; Networks of springs; Drawing and animating. Each vignette and article has a
  one-line `description:` in its YAML header, shown on the index page (and in its meta tags).
  Full site rebuild.
- **pkgdown notes:** `build_home()` doesn't refresh `docs/reference/figures/`, and
  `build_article()` doesn't copy a new image from `vignettes/figures/` to `docs/articles/figures/`;
  copy these by hand, or run `build_site()`.
- `dev/least-squares-squares.html` (untracked render of the old draft) deleted.

**2026-12-15 (later).** "Least Squares by Squares" is a vignette.

- **Review of the draft:** Figure 5's cross-reference (was "Figure 3"), no hard-coded areas in
  the free-scales caption, coordinate descent in its own subsection ("One parameter at a time"),
  one `rate` (0.25) for the snapshots and the paths, WLS weights on x = 4 and x = 9, squares by
  side of the line (no legend) in the three-lines and gradient-descent figures, the
  @matheorems post linked; `patchwork` in Suggests (`ef96f47`, `0f870d8`).
- **Moved** `dev/least-squares-squares.Rmd` to `vignettes/`, the GIF to
  `vignettes/figures/gd-squares-staged.gif`. As for the MDS GIF, it is shown on the pkgdown site
  only (`eval` on `IN_PKGDOWN`) and in `.Rbuildignore` (1.1 MB). `examples/animate-gd-squares.R`
  writes the vignette's GIF there. pkgdown articles: after least-squares. Draft notes and to-dos
  removed; mentions of the other vignettes are links.
- **Links to it** from least-squares ("What next?"), beyond-regression (WLS, PCA), the LAD
  vignette ("Strings resist outliers") and animating-springs ("Damping": the rod is heavy-ball
  descent). Site pages for these rebuilt. `R CMD check`: 0 errors, 0 warnings (`beeccb9`).
- **Figures after the move:** the RSS contours of Figures 5 and 7 shaded in green, filled bands
  more opaque towards the bottom of the surface, lighter behind the walks of Figure 7 (a shared
  `shade()` helper and a `green` color in the setup chunk; `993cdc2`). The X at the least
  squares line 25% larger in Figures 5 and 7; the moving blue point 50% larger in the side panels
  of the GD animation (`1318f5a`).
- **Also:** `dev/strings-with-springs.R` kept from the old `strings` branch's dev script
  (springs and strings on one plot, `dev/strings-figs/6b-with-springs.png`; `e805dfa`); the
  local `strings` branch deleted, as everything on it was on master.

**2026-12-15.** `geom_strings()` moved into the package.

- **Decisions** on the open questions in `issues/geom-strings.md`: keep the `room.mm` heuristic;
  keep tensions `2 * tau` / `2 * (1 - tau)`; the ring is the point marker (no `geom_point()`);
  accent blue as the default colour of `geom_residual_strings()` (`83219bf`).
- **Into `R/`:** `R/GeomStrings.R` (`GeomStrings`, `stringsGrob` with `makeContent()`, its children
  named `string`, `mass`, `ring`; `draw_key_strings()`), `R/geom_strings.R` (`geom_strings()`, docs
  and examples: Varignon's frame, LAD, tau = 0.8, by group); `StatStringsFit`,
  `GeomStringsAccent` and `geom_residual_strings()` in `R/layer_smooth_fit.R`, the latter
  documented with `geom_strings()`. `method = NULL` uses `quantreg::rq()`
  (`rlang::check_installed()`); `quantreg` in Suggests. pkgdown "Strings" section; NEWS;
  DESCRIPTION mentions strings. The dev prototype `dev/geom-strings.R` is removed;
  `dev/geom-strings-examples.R` now uses the package.
- **Tests** `test-geom_strings.R`: builds and renders (groups, facets, legend key); zero-length
  strings are filled rings only; `room.mm` widens the limits and `NA` turns it off; fit equals
  `quantreg::rq()` and tensions are `2 * tau` / `2 * (1 - tau)` for tau = 0.5, 0.2, 0.8; case
  weights in the fit and the tensions; any `method`. 139 tests pass; R CMD check 0 errors,
  0 warnings, 0 notes. Site rebuilt (`fd29196`).
- **LAD vignette** uses it: the right panel of the outlier figure (`ls-lad`) is now
  `geom_residual_strings()` (`quantreg::rq()` gives the same, unique, line as `lad_line()`), with a
  paragraph introducing it and `geom_strings()`; the quantile-regression hint shows
  `method.args = list(tau = 0.8)`; the spatial-median hint suggests `geom_strings(aes(weight = m))`.
  `dev/geom-strings-examples.R` now uses the default colours (accent blue).
- **Version 0.5.0.9600.** Computed variable `side` ("above"/"below" the fit) in the smooth-fit
  stat, for `aes(fill = after_stat(side))` on residual strings or `aes(color = after_stat(side))` on
  springs; docs, examples, test (146 tests pass). "Colors" section and color examples in
  `?geom_strings`; `dev/strings-figs/6-colours.png`, `7-fill-by-side.png`.
- **`examples/`:** `strings-regression.R` (Anscombe 3, Engel quantiles filled by side, groups,
  case weights), `strings-weber.R` (population-weighted spatial median of the 48 states, Weiszfeld),
  `strings-colors.R` (color options). Old scripts that fail, unrelated: `anscombe.R`
  (`GeomSmoothSpring`), `means-by-springs.R` (needs dplyr), `mosaics.R` (needs ggmosaic).
- **"color", not "colour"** in all text, roxygen, vignettes, README, NEWS, `examples/`, `dev/`
  (code there too); `outline.colour`, internal code, tests and `issues/` unchanged.
- **README:** new section "Strings: least absolute deviations" after "Spring aesthetics"; "Going
  further" mentions strings and gives the current development version, read from DESCRIPTION when
  the README is knitted. R CMD check 0/0/0. Commits `2929fe5`; site rebuilt at 0.5.0.9600 with
  the README (`7f1eb5f`).
- **LAD animation** `examples/animate-lad.R` (developed in `dev/`), the strings counterpart of
  `animate-regression.R`: the vignette's outlier data; a rod released too high and tilted, pulled
  by strings of constant tension, `T * tanh(e / eps)` with `eps = 0.003` (Huber's connector, so
  the rod can come to rest); drawn with `geom_strings()`, weights filled by side, the two points
  that hold the rod as green rings; a label per frame with the counts above / below / on the rod,
  net pull, turning direction and sum of |residuals| (52.4 down to 9.16). Ends exactly on the
  `quantreg::rq()` line: 5 above, 5 below, 2 on the rod (free strings balance in both force and
  torque). GIF `vignettes/figures/lad-strings.gif`.
- **LAD vignette:** new section "Watching the rod settle" (Figure 5), after "Strings resist
  outliers": the setup, what moves the rod (only signs: constant pull, steady speed, changes only
  when a point changes sides), the end state, and the tanh smoothing (`da32bd6`). Site rebuilt
  (`94b1421`).
- **CRAN queue** (`newbies`): ggsprings 0.5.0 at 180 of 647 (221 on 12-13), milestoneR 0.4.2 at
  233; the oldest waiting was submitted 2026-11-22. About 20 places a day: the front around
  Dec 24-26 at that pace, more likely early January over the holidays.
- **`geom_squares()` plan and prototype** (`dev/geom-squares.{md,R}`, `92a0cab`, `b71a5b8`):
  squares on residuals drawn in mm at draw time (always square), `geom_residual_squares()` via
  `layer_smooth_fit()`; figures: OLS on mtcars (area = RSS 278.3), alternate side with fill by side,
  least squares vs LAD on the outlier data (RSS 36.0 vs 43.6), gradient descent snapshots (319.8
  to 36.0; one step size for intercept and slope diverges, so each is scaled by its curvature),
  weighted rectangles. Decisions as in section D.
- **`geom_squares()` into the package** (version 0.5.0.9700): `R/GeomSquares.R`,
  `R/geom_squares.R`, `geom_residual_squares()` in `R/layer_smooth_fit.R`; computed variable `rss`
  (weighted RSS per group) in `StatSmoothFit`; "inward" now faces the panel centre in mm (works for
  tilted segments); docs on comparing areas across facets (free y scales) and on clipping; pkgdown
  section "Squares"; tests; `R CMD check` clean (`cf8ccce`).
- **Gradient descent animation** `examples/animate-gd-squares.R`, GIF
  `dev/squares-figs/gd-squares-staged.gif`: residual squares, the path on the RSS contours (height
  at mean x by slope), and the total area by step. `path = "descent"` (both together) or
  `"staged"` (intercept, then slope: coordinate descent, exact as the RSS separates); `momentum`
  (heavy ball) gives the X post's swings. Default staged, momentum c(0.7, 0.9): 149 steps to
  RSS 17.758 (`lm()` 17.757). Same data as `animate-regression.R` (`e3c3027`).
- **`geom_squares()` fill** (`c40a58c`): `fill.alpha` (0.12) now fades a set or mapped `fill`
  too, unless the `alpha` aesthetic is set, so `aes(fill = after_stat(side))` no longer draws
  opaque squares; legend key the same. Help example now `aes(color = after_stat(side))`.
- **Draft vignette "Least Squares by Squares"** (`dev/least-squares-squares.Rmd`, `c40a58c`):
  squares as the criterion; any other line has more area (LS, too flat, LAD); squares colored by
  side (areas above and below need not balance: 166.1 vs 112.2 for mtcars, only sum(e) = 0);
  energy = k/2 x area; the RSS surface, aligned ellipses in (height at mean x, slope) vs tilted
  in (intercept, slope); gradient descent, momentum and staged walks, the GIF; the damped rod in
  "Animating Springs" is the heavy-ball update (momentum = 1 - c dt); WLS rectangles; PCA
  squares; the free-y-scales caution (simulated groups, areas 143 vs 11).
- **References** (`ab282da`): Legendre (1805) and Cauchy (1847) added to `timeref.bib`, Polyak
  (1964) to `statistics.bib` (canonical files, verified online; `langid = {french}` keeps the
  French titles' case), and copied to `vignettes/references.bib`; cited in the draft.
- **CI failure** in run 49588829834 (ubuntu-latest, release): `setup-r` could not install R, a 403
  from packages.microsoft.com on the runner; transient, later runs pass. Nothing to fix.

**2026-12-13.** `geom_strings()` prototype; version 0.5.0.9500.

- **Earlier, not logged:** 2026-12-06, LAD vignette cites Farebrother (1987), its publisher fixed
  in `references.bib`, site rebuilt (`43e5a30`, `48fbbd6`). 2026-12-09, `geom_spring()` example
  "spring shapes" uses five lengths, `xend = c(1, 2, 4, 7, 10)`, to show each shape from
  compressed to stretched (`db86346`).
- **Plan** (written on the laptop 2026-12-12 as `geom-string.md`): renamed to plural,
  `issues/geom-strings.md`, `geom_strings()` / `geom_residual_strings()`. Added: fitting with
  `quantreg::rq` through `layer_smooth_fit()` tested (exactly `rq()`'s fitted values at tau = 0.5,
  0.9; `weight` reaches `rq()`); `weight` is stiffness for `lm()` and tension for `rq()`; quantile
  tension computed in the stat; points on the line; suggestions on the open questions.
- **Prototype** `dev/geom-strings.R`, examples `dev/geom-strings-examples.R`, figures
  `dev/strings-figs/` (`79807b2`):
  - a string through a ring at (`xend`, `yend`), straight on to a square weight whose area is
    proportional to the tension; sizes in mm at draw time; a zero-length string (a point on the
    line) is a filled ring; rings 2.5 mm so filled and open differ clearly;
  - `setup_data()` makes room for tails and weights (`room.mm = 100` heuristic), so they are
    not clipped;
  - `geom_residual_strings()`: `quantreg::rq` by default; tension `2 * tau` above the line,
    `2 * (1 - tau)` below;
  - examples: LAD vs least squares, quantile regression (tau = 0.1, 0.5, 0.9), Varignon's frame
    with `aes(weight = m)`, groups/facets with the legend key, size parameters.
- **Version 0.5.0.9500.** Site rebuilt (`de4db7d`). `build_site(install = TRUE)` segfaulted at
  startup (nothing in the log); it worked with `R CMD INSTALL` first, then
  `build_site(install = FALSE, new_process = FALSE)`. The installed ggsprings had been stale
  (0.5.0.9100).
- **GitHub Actions:** the ubuntu-latest (release) job failed while installing R (Microsoft's
  apt repository for Ubuntu 26.04 returned 403 Forbidden): a runner problem, not ours. Re-running
  the failed job passed; all five jobs green.
- **CRAN queue** (`newbies`): ggsprings 0.5.0 at 221 of 634 (387 on 12-06), milestoneR 0.4.2 at
  274; the oldest waiting was submitted 2026-11-20.
- **`geom_strings()` status reviewed:** what's left before moving to `R/` is now listed under
  section D, with recommendations on the open decisions in the conversation (keep `room.mm`;
  keep `2 * tau`; ring as the point marker; colour still to explore). New idea added to the plan:
  a `direction` argument (vertical, horizontal, perpendicular), shared with residual springs
  (`abdd2d5`).

**2026-12-03.** Least absolute deviations vignette revised; email notice drafted.

- **Evening of 2026-12-02 (on another machine; pulled today):** new vignette "Least Absolute
  Deviations by Weights and Strings" (`least-absolute-deviations.Rmd`, rewritten from a ChatGPT
  draft): a string through a ring at the observation to a hanging weight pulls with constant force,
  so a rod finds the median or the LAD line. Boscovich's history; mechanism figure drawn in R;
  energy and force vs springs and Huber; `lad_line()` by trying every pair of points; springs vs
  strings with an outlier; LAD as IRLS springs of stiffness 1/|e|; Figure 3, a horizontal rod
  finding the median; exercises (quantile regression, Varignon's frame). Listed in `_pkgdown.yml`,
  README and NEWS. Version 0.5.0.9400 (`67301e4` ... `b22e123`).
- **LAD vignette revised today** (commit `44a969e`, pushed):
  - Introduction: least squares and LAD as $L_2$ and $L_1$ estimation (norms of the residual
    vector); the mean and median as the $L_2$ and $L_1$ estimates of location (MF edited further).
  - Figures 1 and 3: larger strip titles (`rel(1.35)`, `rel(1.3)`) and in-figure text; Figure 3's
    titles shortened and put on two lines; labels moved to clear arrows and guides.
  - "The bivariate median: Varignon's frame" is now a section before "Things to try", with context:
    Varignon, the location (Weber) problem, Fermat; Wikipedia links for spatial (geometric) median,
    Varignon frame and Weber problem. The spatial-median exercise stays in "Things to try".
  - Site rebuilt. Knitting warns "label(s) fig:mechanism / median-rod / irls-springs not found",
    but all six figure references resolve; harmless.
- **`issues/ggsprings-notice.md`:** draft email to the SCS-seminar group (the idea and its history,
  uses in teaching and research, the vignettes with section links to the site, installing).
  Sent as is (five vignettes, before the LAD one); kept as a record.
- Varignon, Weber and Fermat in the LAD vignette: no published references found; the Wikipedia
  links serve as the references.

**2026-12-02.** Multidimensional scaling vignette; merge with the evening's work; MDS skeet as a video; version 0.5.0.9300.

- **Evening of 2026-12-01 (on another machine; merged today):** an MDS section in "Animating
  Springs"; the new vignette "Springs to Try: More Least Squares Problems"
  (`springs-to-try.Rmd`: smoothing with Wood's flexible strip, shrinkage, robust regression,
  ANOVA, surveying, as problems with hints); `geom_spring()` caps the coils of weak springs at
  `5 * coils`; `examples/network-masses.R` (unequal masses); version 0.5.0.9200.
- **New vignette "Multidimensional Scaling by Springs"** (`vignettes/mds-springs.Rmd`):
  - Background: metric MDS (classical/Torgerson, which fits strain on inner products; least squares,
    which fits stress on the distances) versus non-metric MDS (Shepard, Kruskal; rank order only).
  - Stress is the energy of a complete spring network with rest lengths δ and `q = 0`; the force
    balance is the MDS counterpart of the normal equations; local minima; Kamada & Kawai.
  - `eurodist` example: snapshots, stress over time, the map rotated north up (Procrustes onto
    `cmdscale()`), the eight worst springs, a Shepard diagram, stress 3.36 vs 5.24 for `cmdscale()`,
    and the same minimum from the `cmdscale()` start (arrows show the moves).
  - The stretched springs point to **errors in `eurodist`**: Athens–Rome 817 km,
    Copenhagen–Hook of Holland 269 km and Lisbon–Lyons 1178 km are shorter than the straight lines
    (about 1050, 690, 1390 km); Cologne–Geneva 1662 km is three times the straight line (530 km).
  - Weighted springs (Sammon `k = 1/delta`; Kamada–Kawai `k = 1/delta^2`), a sketch of non-metric
    MDS, and exercises (taking in the article's missing-distances and relative-error ones).
  - Animation: frames spaced evenly on a log scale of the step, 8 fps. Pre-rendered by
    `examples/animate-mds.R` to `vignettes/figures/mds-springs.gif` (1 MB). It is shown only on the
    website and `.Rbuildignore`d, so the installed vignette is 366 KB.
  - References added to `vignettes/references.bib` (keys like `Kruskal:1964`; `Shepard:1962a`,
    `Kruskal:1964b`, `BorgGroenen:2005` are new). Kruskal 1964b, Sammon, Kamada & Kawai and de Leeuw
    & Mair are not in the canonical `statistics.bib`.
- **"Animating Springs":** its MDS section is now a short pointer to the vignette.
- **Math:** `\boldsymbol` (undefined in the site's MathJax) replaced by `\mathbf`, also in
  `least-squares` (`\mathbf{b} = (a, b)`). Checked in headless Chrome: no math errors.
- **README:** "Learn more" lists all the vignettes and the article, with links to the site.
- **`issues/more-least-squares.md`:** corrected (the Rome–Athens explanation was wrong; Sammon
  weights are 1/δ); MDS and the MF note marked done.
- Site rebuilt; commits `3e7583f`, `380eb2b` (merge), `bf8098a`, all pushed.
- **R CMD check** (0.5.0.9200): 0 errors, 0 warnings, 0 notes; five vignettes rebuild in 28 s;
  tarball 4.0 MB.
- **Skeet on the MDS vignette** (`tweets.txt` lines 5375-5378), with the animation as a video.
  Posted: https://bsky.app/profile/datavisfriendly.bsky.social/post/3n3p4utr7bg2b
- **Video posting in the Bluesky scripts (`C:\Dropbox\R\bluesky`, outside this repo):**
  - GIFs posted as images don't animate on Bluesky, and one over 950 KB was shrunk to a still of
    its first frame. So GIFs are now converted to MP4 and posted as videos.
  - `gif_to_mp4()` (ffmpeg, from PATH or the ImageMagick folder; keeps the GIF's timing). The MDS
    video is `C:\Dropbox\Twitter\BlueSky\video\mds-springs.mp4` (745 KB, 600x560, 10.7 s).
  - atrrr 0.2.0's `post(video =)` fails for local files and has no alt text, so
    `post_video_skeet()` uploads the MP4 as a blob and builds the video embed (alt text, aspect
    ratio) itself. A line ending in `.mp4`/`.mov`/`.webm` in a skeet block is a video, with an
    `ALT:` line; checks: one video, no images with it, under 50 MB, has ALT.
  - The first attempt failed before posting anything (atrrr's request builder needs `do.call()`);
    no duplicate. `README-posting.md` updated.
- **Next:** other ggsprings GIFs (regression, PCA, network) can now go out as videos the same way.
- **README** (edited by MF): new sections "Goals" and "Going further" (the spring networks and
  the new vignettes since the CRAN submission). Knitted with `devtools::build_readme()`.
- **Version 0.5.0.9300.** Site rebuilt (shows 0.5.0.9300); committed `1c83472` and pushed.

**2026-12-01.** A network of springs:

- **`examples/spring-network.R`** (from a Mastodon post) got working. The "Main simulation loop" line
  was uncommented code. Added a seed, an edge list with all spring forces computed at once, damping,
  a finite run and axis limits that follow the network. The live base-graphics animation now runs
  only when the script is run interactively. Added a weak pairwise repulsion (q/d²): without it, the
  masses folded onto each other at equilibrium (only ~9 of 20 visible). Snapshots and a GIF are drawn
  with `geom_spring()`, coloured by stretch (saturating at ±1).
- **Article "Animating Springs":** new final section "A network of springs". It covers the physics
  (Hooke springs, repulsion, damping; the potential energy U whose local minimum damping finds) and a
  subsection "Force-directed graph layout", citing Eades (1984) and Fruchterman & Reingold (1991).
  Both references are new in `vignettes/references.bib`; they are not in the canonical .bib files.
  It also has a snapshot figure (Fig 5) and the animated GIF. The code lives in
  `vignettes/R/spring-network.R` (`.Rbuildignore`d) and is read into the article with
  `read_chunk()`. NEWS bullet added.
- **Skeet** drafted in `C:\Dropbox\Twitter\tweets.txt`, as a follow-up to the ggsprings 0.5.0
  post. It links to the article section and attaches the GIF.
- Committed `c5f3201` and pushed; GitHub Pages rebuilt.
- **Article exercise:** "unequal masses", with masses drawn from U[1, 5], plus a link to the code on
  GitHub.
- **Package functions in `R/network.R`:** `spring_network()` (its help page is the overview of the
  family: create, then simulate, then extract), `random_spring_network()`, `simulate_network()`,
  `network_springs()`, `network_masses()` and `network_energy()`, with print methods. Spring
  constants and rest lengths can differ per spring, and each mass can differ. Damping is a drag
  force (−c v, divided by the mass), and the run stops early once the network is at rest.
  `tests/testthat/test-network.R` includes the two-mass equilibrium k(d − d0) = q/d². `stats` was
  added to Imports, with a pkgdown reference section and a NEWS entry. R CMD check: 0/0/0. Version
  is 0.5.0.9100.
- **Not yet:** the article's network section still uses its own `vignettes/R/spring-network.R`. It
  could switch to the package functions and add an energy plot; if it does, the exercise needs
  rewording, since `mass` is then just an argument.
- **Prettier springs:** design notes in `issues/pretty-springs.md`, for a later session.
- **Prettier springs, first pass:**
  - **Outline:** `geom_spring(outline.colour =, outline.linewidth =)`, in any colour (none by
    default). `makeContent.springGrob()` now draws the springs one at a time (outline, then wire)
    as one polyline with one id per piece, so an outline cuts a gap through the springs drawn
    before it. Arrows are drawn as a separate grob on each spring's last segment.
  - **`shape = "helix"`:** each turn is a tilted loop. The back half of each turn is faded
    (`back.alpha`, default 0.5), and with an outline the front runs get a thin halo, so the front
    crosses over the back.
  - **`create_spring(shape = "helix")`** returns a `front` column.
  - The legend key handles both. Tests were updated and added (the polyline is now the child named
    `"spring"`). Docs, examples and NEWS done. R CMD check: 0/0/0.
  - **New vignette "Drawing Springs"** (`vignettes/drawing-springs.Rmd`): the parts of a spring
    (`diameter`, `coils`, `weight`), a shape gallery, `back.alpha`, outlines (white, grey30, red),
    the network with zigzag and helix styles, and `create_spring()` with the helix `front` column.
    Added to `_pkgdown.yml`. It renders in about 5 s.
  - Full pkgdown site rebuilt; committed `7d186c4` and pushed. The build's "label(s) not found"
    warnings come from pkgdown's extra knit pass from the package root; the figure references on
    the pages still resolve.
- **Alt text, `least-squares.Rmd`:** `fig-alt` for `mean-springs`, `centroid-springs`,
  `anscombe1`, `anscombe2`, the opening spring image and the Levi figure (see section C). pkgdown
  reports no more missing alt text for that vignette. Committed `b633019` and pushed. Later,
  `beyond-regression` (`residual-springs`, `anscombe3`) too, which leaves none missing.
- **Skeet on the "Drawing Springs" vignette:** in `tweets.txt`, with the Shapes and Outlines
  figures and ALT text. Trimmed to 297 characters (the posting script counts the URL in full).
  Posted to Bluesky:
  https://bsky.app/profile/datavisfriendly.bsky.social/post/3n3nbtiszml2b
- **Bluesky posting scripts (`C:\Dropbox\R\bluesky`, outside this repo), fixed for every
  machine:**
  - Paths are now `C:/Dropbox/...` (`dropbox_dir()`), not the laptop-only
    `C:/Users/friendly/Dropbox`.
  - `bsky_login()` finds `.Renviron` in any of the home folders (here it is in
    `OneDrive - York University\Documents`). It tests the cached token, and if that has expired
    it logs in again from `BSKY_APP_PASS` with `overwrite = TRUE`.
  - `README-posting.md` updated.
  - On this machine the first post attempt failed with `ExpiredToken`; nothing was posted twice.
- **Next:** the remaining pretty-springs ideas (end leads and loops, perhaps `spring_style()`
  presets); the network GIF and article could use the helix/outline styles.

**2026-11-29.** Moved the working copy from Dropbox to `C:\R\Projects\ggsprings` (fresh clone; the
Dropbox copy had no unique work). Then:

- **README:** thicker springs in the mean, centroid, aesthetics and shapes figures, rendered with
  ragg; quote from Gina Reynolds.
- **CRAN queue:** in `newbies/`, 525th of 532 (see status above); `foghorn` installed.
- **Branching for development:** tag `v0.5.0` on the submitted commit `be0264a`; a `vignettes` branch
  was merged into `master` and deleted; version 0.5.0.9000 with a NEWS heading.
- **Vignette `least-squares`:** new subsection "The data ellipse and the geometry of least squares":
  the standard data ellipse for Anscombe `x1, y1`, the LS line through the centroid and the points of
  vertical tangency (Fig 7), and the whole quartet with the same ellipse and line but different
  springs (Fig 8). Potential-energy figure 50% → 75%, Levi figure 70% → 100%. Fixed: normal
  equations (`a`, `b` swapped), `(X'X)^{-1}` in the geometric derivation, a missing `$`.
  `eqnarray` → `align`; force and torque are separate labelled equations. Physics table via
  `knitr::kable()`; `tinytable` dropped from Suggests. Cites Friendly, Monette & Fox (2013) and
  Anscombe (1973) (copied from `vita.bib`, `graphics.bib`).
- **Weighted least squares** section: spring constants k_i = w_i give the weighted normal
  equations; heteroscedastic example (σ ∝ x, w ∝ 1/x²) with weighted vs unweighted fits.
- **Vignette split** into `least-squares` and `beyond-regression` (cross-references become links
  between the two).
- **PCA animation:** damping 0.4 → 0.15, steps 600 → 1100, so the rod swings longer
  (GIF ~12 s, 454 KB).
- **New pkgdown-only article** `vignettes/articles/animating-springs.Rmd` ("How it works" in the
  navbar; `.Rbuildignore`d; `Config/Needs/website: gganimate, gifski`): physics of the rod,
  simulation (semi-implicit Euler), traces of a(t), b(t), damping regimes, laying out frames,
  `transition_manual()`, the PCA rod, things to try. GIFs rendered live (`animate(units = "px")`
  is needed inside knitr).
- **Math rendering:** the new articles loaded no math engine (pkgdown drops a vignette's own MathJax
  script with `as_is: true`). Tried KaTeX; it broke the equation labels, so the site now uses pkgdown
  `math-rendering: mathjax`. Verified with headless Chrome: all math renders on every page.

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
