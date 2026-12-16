# Strings and springs together: least squares (springs, dashed line) and LAD
# (strings, solid line) on one plot, in three palettes.
# Writes dev/strings-figs/6b-with-springs.png.
# Run from the package root: Rscript dev/strings-with-springs.R
# (Kept from the dev prototype's dev/strings-colours.R; its six colour options
# are now examples/strings-colors.R.)

pkgload::load_all(quiet = TRUE)
library(ggplot2)

accent <- "#3366FF"                       # geom_smooth() default, used by residual springs
vblue <- "#28678F"; vred <- "#A94727"     # LAD vignette
ablue <- "#2166AC"; ared <- "#B2182B"     # JDSSV article (Figures 2, 10)

# twelve points about a line, one outlier (as in the LAD vignette)
set.seed(1757)
dat <- data.frame(x = 1:12)
dat$y <- 2 + 0.5 * dat$x + rnorm(12, sd = 0.4)
dat$y[11] <- dat$y[11] + 6

both <- function(title, sp, st, fill = NA) {
  ggplot(dat, aes(x, y)) +
    geom_smooth(method = lm, formula = y ~ x, se = FALSE, color = sp, linewidth = 0.8,
                linetype = "dashed") +
    geom_residual_springs(method = lm, formula = y ~ x, color = sp, diameter = 2,
                          coils = 8, linewidth = 0.4) +
    geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE, color = st,
                linewidth = 0.8) +
    geom_residual_strings(color = st, fill = fill) +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(plot.title = element_text(size = 9.5))
}

p <- gridExtra::arrangeGrob(
  both("vignette blue / red", vblue, vred),
  both("article blue / red", ablue, ared),
  both("accent blue / dark strings, red weights", accent, "grey20", fill = vred),
  ncol = 3,
  top = "6b. Springs (least squares, dashed) and strings (LAD) together")
ggsave("dev/strings-figs/6b-with-springs.png", p, width = 11, height = 3.8, dpi = 110,
       bg = "white")
cat("done\n")
