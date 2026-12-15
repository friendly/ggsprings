# Strings for least absolute deviations (LAD) and quantile regression
#
# geom_residual_strings() fits a line with quantreg::rq() (median regression by
# default) and draws each residual as a string, running through a ring at the
# observation to a hanging weight. A string pulls with the same force at any
# length, so the line held by strings is the LAD line; the area of each weight
# shows its tension. Observations on the line hold it: filled rings.
# Compare geom_residual_springs(), whose springs pull in proportion to their
# length: least squares.

library(ggplot2)
library(ggsprings)

# ---- 1. One outlier: Anscombe's third data set ---------------------------------
# Ten points on a line, one far off it. Least squares is pulled towards the
# outlier; the strings let it go, and the LAD line runs through the other ten.

a3 <- data.frame(x = anscombe$x3, y = anscombe$y3)

ggplot(a3, aes(x, y)) +
  geom_smooth(method = lm, formula = y ~ x, se = FALSE, color = "grey50", linetype = "dashed") +
  geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE) +
  geom_residual_strings() +
  labs(title = "Anscombe 3: the LAD line ignores the outlier",
       subtitle = "dashed: least squares") +
  theme_minimal()

# side by side: springs for least squares, strings for LAD
both <- rbind(cbind(a3, fit = "Least squares, springs"),
              cbind(a3, fit = "LAD, strings"))
both$fit <- factor(both$fit, levels = unique(both$fit))
ls_side  <- subset(both, fit == levels(fit)[1])
lad_side <- subset(both, fit == levels(fit)[2])

ggplot(both, aes(x, y)) +
  geom_smooth(data = ls_side, method = lm, formula = y ~ x, se = FALSE) +
  geom_residual_springs(data = ls_side, method = lm, formula = y ~ x) +
  geom_point(data = ls_side) +
  geom_smooth(data = lad_side, method = quantreg::rq, formula = y ~ x, se = FALSE) +
  geom_residual_strings(data = lad_side) +
  facet_wrap(~ fit) +
  theme_minimal()

# ---- 2. Quantile regression: Engel's food expenditure data ----------------------
# Household food expenditure against income (Koenker & Bassett, 1982). For the
# tau-th regression quantile, points above the line pull with tension 2 * tau
# and points below with 2 * (1 - tau). Fill the weights by side of the line.

data(engel, package = "quantreg")
taus <- c(0.1, 0.5, 0.9)
eng <- do.call(rbind, lapply(taus, function(tau) cbind(engel, tau = tau)))

p <- ggplot(eng, aes(income, foodexp)) +
  facet_wrap(~ tau, labeller = label_both) +
  scale_fill_manual(values = c(above = "#E69F00", below = "#56B4E9")) +
  labs(x = "Household income", y = "Food expenditure", fill = "Side of line",
       title = "Regression quantiles held by strings") +
  theme_minimal() +
  theme(legend.position = "bottom")
for (tau in taus) {
  qa <- list(tau = tau)
  p <- p +
    geom_smooth(data = subset(eng, tau == qa$tau), method = quantreg::rq, formula = y ~ x,
                method.args = qa, se = FALSE, color = "grey30") +
    geom_residual_strings(aes(fill = after_stat(side)), data = subset(eng, tau == qa$tau),
                          method.args = qa, color = "grey40", linewidth = 0.3,
                          ring.size = 1.5, mass.size = 1.8, tail.length = 1)
}
p

# The same, on log scales, where the spread is more even; the fit is on the scale
# of the axes, as with geom_smooth()
p + scale_x_log10() + scale_y_log10()

# ---- 3. Groups and facets -------------------------------------------------------
# A separate LAD line for each number of cylinders, by transmission type.

ggplot(mtcars, aes(wt, mpg, color = factor(cyl))) +
  geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE) +
  geom_residual_strings() +
  facet_wrap(~ am, labeller = label_both) +
  labs(color = "Cylinders") +
  theme_minimal()

# ---- 4. Case weights --------------------------------------------------------------
# A `weight` aesthetic is used as case weights in the fit, and multiplies the
# tension: heavier observations hang heavier weights, and pull the line harder.

set.seed(42)
cw <- data.frame(x = 1:15)
cw$y <- 1 + 0.4 * cw$x + rnorm(15, sd = 0.8)
cw$w <- sample(c(1, 4), 15, replace = TRUE)

ggplot(cw, aes(x, y, weight = w)) +
  geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE) +
  geom_residual_strings() +
  labs(title = "Weighted LAD: weight area proportional to the case weight") +
  theme_minimal()
