# Color options for geom_strings() and geom_residual_strings()
#
# The parts of a string and what colors them:
#   string, ring and weight outline   `color` (default: the geom_smooth() accent
#                                     blue in geom_residual_strings(), black in
#                                     geom_strings())
#   weight fill                       `fill`; if NA (the default), `color` faded
#                                     to `mass.alpha` (0.35)
#   open rings                        `ring.fill` (default NA: open)
#   rings of points on the line       `held.fill` ("auto": `color`)
# `fill` and `color` can be mapped; the computed variable `side` ("above" or
# "below" the line) maps the side of each residual: aes(fill = after_stat(side)).

library(ggplot2)
library(ggsprings)

# twelve points about a line, one outlier (as in the LAD vignette)
set.seed(1757)
dat <- data.frame(x = 1:12)
dat$y <- 2 + 0.5 * dat$x + rnorm(12, sd = 0.4)
dat$y[11] <- dat$y[11] + 6

base <- function(title, ...) {
  ggplot(dat, aes(x, y)) +
    geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE, color = "grey40") +
    geom_residual_strings(...) +
    labs(title = title) +
    theme_minimal(base_size = 10)
}

panels <- list(
  base("a. default: accent blue, weights faded"),
  base("b. solid weights: mass.alpha = 1", mass.alpha = 1),
  base("c. fill = \"grey60\"", fill = "grey60"),
  base("d. contrasting fill = \"#E69F00\"", fill = "#E69F00"),
  base("e. color = \"grey30\", fill = \"#3366FF\"", color = "grey30", fill = "#3366FF"),
  base("f. ring.fill = \"white\", held.fill = \"red\"", ring.fill = "white", held.fill = "red")
)
if (requireNamespace("patchwork", quietly = TRUE)) {
  print(patchwork::wrap_plots(panels, ncol = 3))
} else {
  for (p in panels) print(p)
}

# Fill by side of the line. For quantile regression the fill and the weight size
# tell the same story: at tau = 0.8, big weights above, small below.
set.seed(3)
qd <- data.frame(x = runif(30, 0, 10))
qd$y <- 1 + 0.6 * qd$x + rnorm(30, sd = 0.3 + 0.25 * qd$x)

by_side <- function(tau) {
  qa <- list(tau = tau)
  ggplot(qd, aes(x, y)) +
    geom_smooth(method = quantreg::rq, formula = y ~ x, method.args = qa,
                se = FALSE, color = "grey40") +
    geom_residual_strings(aes(fill = after_stat(side)), method.args = qa, color = "grey30") +
    scale_fill_manual(values = c(above = "#E69F00", below = "#56B4E9")) +
    labs(title = paste("tau =", tau), fill = NULL) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom")
}
by_side(0.5)
by_side(0.8)

# Color by group: string, ring and outline take the group color; the weights
# are filled with it, faded
ggplot(mtcars, aes(wt, mpg, color = factor(cyl))) +
  geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE) +
  geom_residual_strings() +
  labs(color = "Cylinders") +
  theme_minimal()
