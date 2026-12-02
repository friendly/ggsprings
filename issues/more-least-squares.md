# More least squares problems as springs: ideas

Notes from 2026-12-01. The vignettes already show these as springs at rest:

- the mean;
- the centroid;
- simple regression;
- weighted least squares (spring constants as weights);
- PCA (the rod at its first principal component).

The article "Animating Springs" adds a network of springs (force-directed layout). Here are more
least squares problems with a natural spring analogue, in suggested order. Nothing here is
implemented except the MDS prototype below.

**DONE (2026-12-01):** the MF note below became the vignette "Springs to Try: More Least Squares
Problems" (`vignettes/springs-to-try.Rmd`): smoothing (#2) with Wood's flexible strip (#5),
shrinkage (#3), robust regression (#4), ANOVA and surveying, as problems with hints. Still open: a
fully worked smoothing example with figures (or an animation over λ), if wanted.

MF: This would make a good vignette as a sketch of other problems that could be solved by springs.
Title: "Other Springy Thingies"
- Ignore MDS, as now done
- Do #2 (also related: #5)
- No need to completely solve a problem, just enough to get the idea across and how to think of these
  as spring problems.

## 1. Multidimensional scaling (recommended first; almost free) [**DONE**]

**Done (2026-12-01):** a section "Multidimensional scaling: a map from distances" in
"Animating Springs", with a static map (strained springs highlighted), a table of the most strained
springs, an animation, and exercises (Sammon, missing distances, starting positions, `UScitiesD`,
non-metric).

**Moved (2026-12-02)** to its own vignette, `vignettes/mds-springs.Rmd` ("Multidimensional Scaling
by Springs"), with background on metric vs non-metric MDS, a Shepard diagram and a comparison with
`cmdscale()`. The section in "Animating Springs" is now a short pointer to it. Still open:
non-metric MDS (only sketched), and maybe an `mds_springs(d)` helper. Findings:

- The minimum (stress 3.3565) is the same from seeds 1–6, from the `cmdscale()` start, and from
  `optim(method = "BFGS")`.
- The strained springs flag **errors in `eurodist`**, not just the flat-map misfit. Copenhagen–Hook
  of Holland (269 km), Athens–Rome (817) and Lisbon–Lyons (1178) are all shorter than the
  great-circle distances (about 690, 1050, 1390 km), which no road can be. Cologne–Geneva (1662) is
  about three times the straight line (about 530). So the note below that Rome–Athens "goes around
  the Adriatic" is wrong: the given distance is too *short*.
- The map is turned north-up by a Procrustes rotation of every step onto sign-fixed `cmdscale()`.

Metric MDS places n points in the plane so that their distances d_ij match given dissimilarities
δ_ij, by minimizing the **stress** Σ (d_ij − δ_ij)². That is exactly the potential energy of a
network with a spring between every pair of points, with rest length δ_ij. So the network in
"Animating Springs" becomes MDS when you:

- join every pair (a complete graph);
- set the rest lengths to the dissimilarities: `d0 = δ` (`simulate_network()` already takes one
  `d0` per spring);
- turn the repulsion off: `q = 0`.

It is also the Kamada & Kawai (1989) graph layout, a close relative of the Fruchterman–Reingold
layout the article already cites.

**Prototype (it works):** `eurodist`, the road distances between 21 European cities, in 1000 km;
210 springs, random starting positions, `damping = 1`.

```r
D <- as.matrix(eurodist) / 1000
n <- nrow(D)
edges <- t(combn(n, 2))
delta <- D[edges]
set.seed(1)
net <- spring_network(edges, x0 = matrix(runif(2 * n, 0, 3), n, 2))
sim <- simulate_network(net, k = 1, d0 = delta, q = 0, damping = 1, steps = 20000, tol = 1e-5)
```

- It came to rest after 1409 steps and gives a recognizable map of Europe. The map can come out
  rotated or mirrored, because only distances matter.
- Stress was **3.36**, against **5.24** for classical MDS, `cmdscale()`. Classical MDS minimizes
  a different criterion (strain, on the inner products), so this is a nice point: the springs
  are "least squares on the distances".
- Colouring the springs by stretch shows where the flat map can't fit the data. (Corrected
  2026-12-02.) The four worst springs point to errors in `eurodist`: Athens–Rome 817 km,
  Copenhagen–Hook of Holland 269 km and Lisbon–Lyons 1178 km are all shorter than the straight-line
  distances (about 1050, 690 and 1390 km), and Cologne–Geneva 1662 km is three times the
  straight-line 530 km.
- Extensions:
  - Sammon mapping weights the springs by 1/δ, `k = 1 / delta`; Kamada–Kawai uses 1/δ².
  - Non-metric MDS doesn't fit as directly; it would need rest lengths fitted by isotonic
    regression.
  - Other data sets: the distances between US cities (`UScitiesD`), or a dissimilarity matrix from
    a survey.
- **Where:** a section in "Animating Springs" (an animation of the map forming from random starting
  positions would be striking), or an example in `?simulate_network`. Maybe later a small helper,
  `mds_springs(d)`, that builds the complete network from a `dist` object.

## 2. Smoothing: a chain of springs (richest new story)

Fit values f_i at the ordered x_i by minimizing Σ (y_i − f_i)² + λ Σ (f_{i+1} − f_i)². This is
Whittaker–Henderson graduation (Whittaker 1923). The physics:

- a bead on a vertical rod at each x_i;
- a spring of stiffness 1 from each bead to its data point (fit);
- a spring of stiffness λ between neighbouring beads (smoothness).

With zero rest length and the beads limited to vertical motion, the energy of a neighbour spring
is (Δx)² + (Δf)², so it is exactly the first-difference penalty.

- Penalizing **second differences** instead turns the chain into a bending elastic beam: the
  cubic **smoothing spline**. The name comes from the draftsman's spline, a flexible strip held by
  weights (Schoenberg 1964; Reinsch 1967), which is a good history link.
- λ is literally a stiffness knob. An animation over λ goes from the data (λ = 0) to the least
  squares line (λ → ∞, for second differences) or to the mean (for first differences).
- Check the equilibrium against the exact solution, f = (I + λ D'D)⁻¹ y.
- **Where:** "Beyond Simple Regression", next to the smoothers already there.
- **Needs:** a small simulation with vertical-only motion (or just the exact solution, drawn with
  `geom_spring()`, for the static figures).

## 3. Shrinkage: ridge regression and Bayesian priors

Ridge regression minimizes RSS + λΣβ². The penalty is one more spring, pulling the rod's slope
(a torsion spring at the pivot) toward 0, or toward a prior mean. "Least squares with a prior is
one more spring" explains shrinkage compactly. A small extension of the regression-rod animation
in `examples/animate-regression.R`.

## 4. Robust regression: springs that give way

M-estimation replaces the squared residual with ρ(e), and ρ is the potential energy of a
non-linear spring:

- least squares: a Hooke spring, ρ = e²/2;
- Huber: a spring up to c, then a constant force, like a spring with a slipping clutch;
- bisquare: a spring that goes slack when stretched far, so outliers stop pulling.

Iteratively reweighted least squares then amounts to updating each spring's stiffness,
w_i = ψ(e_i)/e_i, which ties to the `weight` aesthetic. This is the best story conceptually, but
it is more work: `geom_spring()` draws only linear springs, so the spring types would have to be
shown through how they are drawn (e.g. `weight` from the IRLS weights). `MASS::rlm()` gives the
fits; `geom_residual_springs(method = MASS::rlm)` already draws the residuals.

## 5. Spline bases for smoothing

Simon Wood, in C:\Dropbox\Documents\papers\Wood-smoothing.pdf, slide 20, uses springs in an animation
to justify penalized basis expansions, B-splines, representing f() by a flexible
strip (e.g. of wood) attached to the data with vertical springs.

Maybe this fits in with 2. Smoothing: a chain of springs


## Other possibilities (lower priority)

- **Least squares adjustment of a survey network** (geodesy): trilateration, where measured
  distances between survey stations are springs. This is MDS again, with some points fixed.
  
- **One-way ANOVA:** springs to the group means, then to the grand mean. The sums of squares
  between and within groups are the energies of the two sets of springs.
  
- **Maximum likelihood:** Is there any physical analog of this?
