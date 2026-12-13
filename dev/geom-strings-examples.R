# Examples for the geom_strings() prototype (dev/geom-strings.R).
# Writes PNGs to dev/strings-figs/.

pkgload::load_all(quiet = TRUE)        # internals: subset_gp(), fade_colour(), ...
library(ggplot2)
source("dev/geom-strings.R")
dir.create("dev/strings-figs", showWarnings = FALSE)
save <- function(p, file, w = 7, h = 4.5) {
  ggsave(file.path("dev/strings-figs", file), p, width = w, height = h, dpi = 110, bg = "white")
}
blue <- "#28678F"; red <- "#A94727"

# the LAD vignette's data: twelve points about a line, one outlier
set.seed(1757)
dat <- data.frame(x = 1:12)
dat$y <- 2 + 0.5 * dat$x + rnorm(12, sd = 0.4)
dat$y[11] <- dat$y[11] + 6

# 1. Residual strings for the LAD line, next to residual springs for least squares
p1 <- ggplot(dat, aes(x, y)) +
  geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE, colour = red) +
  geom_residual_strings(colour = red) +
  labs(title = "1. geom_residual_strings(): LAD line, strings",
       subtitle = "Every weight the same size; the two points on the line hold it (filled rings)") +
  theme_minimal(base_size = 12)
save(p1, "1-lad-strings.png")

p1b <- ggplot(dat, aes(x, y)) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE, colour = blue) +
  geom_residual_springs(method = lm, formula = y ~ x, colour = blue, diameter = 2.5, coils = 8) +
  geom_point() +
  labs(title = "1b. For comparison: geom_residual_springs(), least squares") +
  theme_minimal(base_size = 12)
save(p1b, "1b-ls-springs.png")

# 2. Quantile regression: tau = 0.1, 0.5, 0.9. Above the line, weights of
#    tension 2 * tau; below, 2 * (1 - tau)
set.seed(3)
qd <- data.frame(x = runif(30, 0, 10))
qd$y <- 1 + 0.6 * qd$x + rnorm(30, sd = 0.3 + 0.25 * qd$x)
quant <- function(tau) {
  ggplot(qd, aes(x, y)) +
    geom_smooth(method = quantreg::rq, formula = y ~ x, method.args = list(tau = tau),
                se = FALSE, colour = red) +
    geom_residual_strings(method.args = list(tau = tau), colour = red) +
    labs(title = sprintf("tau = %.1f", tau)) +
    theme_minimal(base_size = 11)
}
p2 <- gridExtra::arrangeGrob(quant(0.1), quant(0.5), quant(0.9), ncol = 3,
  top = "2. Quantile regression: points above pull with tau, below with 1 - tau")
ggsave("dev/strings-figs/2-quantiles.png", p2, width = 11, height = 4, dpi = 110, bg = "white")

# 3. geom_strings() directly, with a weight aesthetic: Varignon's frame.
#    Strings from a knot to rings at the points; weights m hang beyond the rings.
#    The knot is at the weighted spatial median (Weiszfeld's algorithm).
set.seed(7)
pts <- data.frame(x = runif(6, 0, 10), y = runif(6, 0, 8), m = c(1, 1, 2, 1, 3, 1.5))
v <- colMeans(pts[, 1:2])
for (it in 1:200) {
  d <- sqrt((pts$x - v[1])^2 + (pts$y - v[2])^2)
  w <- pts$m / pmax(d, 1e-9)
  v <- c(sum(w * pts$x), sum(w * pts$y)) / sum(w)
}
p3 <- ggplot(pts, aes(x = v[1], y = v[2], xend = x, yend = y)) +
  geom_strings(aes(weight = m), colour = "grey20", fill = "#6A8EC7",
               mass.size = 3, tail.length = 3) +
  annotate("point", v[1], v[2], colour = red, size = 3) +
  annotate("text", v[1], v[2], label = "knot", colour = red, vjust = -1) +
  coord_equal() +
  labs(x = "x", y = "y", title = "3. geom_strings(aes(weight = m)): Varignon's frame",
       subtitle = "Weight area proportional to m; the knot rests at the weighted spatial median") +
  theme_minimal(base_size = 12)
save(p3, "3-varignon.png", w = 6.5, h = 5.5)

# 4. Groups and facets, with a legend key: LAD lines by number of cylinders
p4 <- ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
  geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE) +
  geom_residual_strings() +
  facet_wrap(~ am, labeller = label_both) +
  labs(colour = "cyl", title = "4. Groups and facets; legend key") +
  theme_minimal(base_size = 12)
save(p4, "4-groups-facets.png", w = 9, h = 4.5)

# 5. Size parameters: defaults, then larger rings and weights, then no tail
p5 <- function(...) {
  ggplot(dat, aes(x, y)) +
    geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE, colour = "grey50") +
    geom_residual_strings(colour = red, ...) +
    theme_minimal(base_size = 10)
}
p5 <- gridExtra::arrangeGrob(
  p5() + labs(title = "defaults (ring 2.5, tail 2, mass 2.5 mm)"),
  p5(ring.size = 3.5, mass.size = 4, tail.length = 3) + labs(title = "ring 3.5, mass 4, tail 3"),
  p5(tail.length = 0, ring.fill = "white") + labs(title = "tail 0, white rings"),
  ncol = 3, top = "5. Size parameters")
ggsave("dev/strings-figs/5-sizes.png", p5, width = 11, height = 3.8, dpi = 110, bg = "white")
cat("done\n")
