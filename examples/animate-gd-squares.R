# Least squares by squares: gradient descent, animated
#
# A square is drawn on each residual, so its area is e_i^2 and the total area
# is the residual sum of squares. Gradient descent moves the line downhill on
# the RSS until the total area is as small as it can be: the least squares line,
# which the normal equations (lm()) give in one step. After an X post by
# @matheorems ("Least squares fitting is about real squares").
#
# Write the line as y = a + b * (x - xbar): `a` is its height at xbar. Then
#
#   RSS(a, b) = n * (a - ybar)^2 + Sxx * (b - bhat)^2 + RSS_min,
#
# a sum of one term in `a` and one in `b`. So the two parameters can be found
# together or one at a time, and the contours of the RSS are ellipses with
# their axes along `a` and `b`. Each step below is scaled by the curvature of
# the RSS in its direction (n for `a`, Sxx for `b`); with one step size for both,
# the steeper direction overshoots and the descent diverges.
#
# HOW THE LINE MOVES -- two settings:
#
# * `path`:
#   - "descent": gradient descent on `a` and `b` together. The line moves up or
#     down and turns at the same time; the total area falls at every step.
#   - "staged": first `a` alone (the line moves up and down, without turning,
#     until it passes through the centroid), then `b` alone (the line turns
#     about the centroid). Coordinate descent: as the RSS separates into a term
#     in `a` and one in `b`, each stage finds its parameter exactly.
#
# * `momentum` (the heavy-ball method, Polyak 1964): each step keeps a fraction
#   `momentum` of the step before, as a rolling ball keeps its speed. With 0,
#   plain gradient descent: the line creeps to the answer. With a larger value
#   (0.8 or more), the line overshoots, swings back and forth, and settles: much
#   more dramatic, and still a real method of descent (the total area can grow
#   for a while, though). One value for both parameters, or two, c(a, b).
#
# The X animation looks like path = "staged" with momentum: the line moves up
# and down first, then swings in slope, and settles. Try:
#
#   path = "descent", momentum = 0           # plain gradient descent
#   path = "staged",  momentum = c(0.7, 0.9)  # up and down, then swing (default)
#   path = "descent", momentum = 0.9          # both at once, with swings
#
# Compare examples/animate-regression.R: the same data, and the same line,
# reached by a rod held by springs (physics, not an algorithm).

library(ggplot2)
library(ggsprings)
library(patchwork)

# ---- settings ---------------------------------------------------------------
path     <- "staged"        # "descent" or "staged"
momentum <- c(0.7, 0.9)     # for a and b; 0 = plain gradient descent
rate     <- 0.25            # step, as a fraction of the way to the minimum
# the "staged" GIF is the one in vignettes/least-squares-squares.Rmd; others go to dev/squares-figs/
out_file <- if (path == "staged" && identical(momentum, c(0.7, 0.9))) "vignettes/figures/gd-squares-staged.gif" else
  sprintf("dev/squares-figs/gd-squares-%s.gif", path)

# ---- data: as in animate-regression.R ---------------------------------------
set.seed(42)
n <- 10
df <- data.frame(x = sort(runif(n, 1, 10)))
df$y <- 2 + 0.8 * df$x + rnorm(n, sd = 1.2)
xbar <- mean(df$x)

# ---- the descent ------------------------------------------------------------
# Returns one row per step: a, b, the total area (rss), and the stage.
descend <- function(x, y, a0, b0, path = c("descent", "staged"), rate = 0.25,
                    momentum = 0, tol = 1e-3, max_steps = 1000) {
  path <- match.arg(path)
  momentum <- rep_len(momentum, 2)
  xc <- x - mean(x)
  n <- length(x)
  sxx <- sum(xc^2)
  a <- a0; b <- b0; va <- 0; vb <- 0
  stage <- if (path == "staged") "intercept" else "both"
  rows <- vector("list", max_steps + 1)
  for (s in 0:max_steps) {
    e <- y - (a + b * xc)
    rows[[s + 1]] <- data.frame(step = s, a = a, b = b, rss = sum(e^2), stage = stage)
    # steps scaled by the curvature: rate = 1 would jump to the minimum at once
    ga <- rate * sum(e) / n
    gb <- rate * sum(e * xc) / sxx
    if (stage %in% c("both", "intercept")) {
      va <- momentum[1] * va + ga
      a <- a + va
    }
    if (stage %in% c("both", "slope")) {
      vb <- momentum[2] * vb + gb
      b <- b + vb
    }
    still_a <- abs(ga) < tol && abs(va) < tol
    still_b <- abs(gb) < tol && abs(vb) < tol
    if (stage == "intercept" && still_a) stage <- "slope"
    else if ((stage == "slope" && still_b) || (stage == "both" && still_a && still_b)) break
  }
  do.call(rbind, rows)
}

# start: too high, and tilted the wrong way (as in animate-regression.R)
gd <- descend(df$x, df$y, a0 = mean(df$y) + 4, b0 = -0.4,
              path = path, rate = rate, momentum = momentum)
fit <- lm(y ~ I(x - xbar), data = df)
cat(sprintf("%d steps; final a = %.4f, b = %.4f, RSS = %.3f\n",
            nrow(gd) - 1, tail(gd$a, 1), tail(gd$b, 1), tail(gd$rss, 1)))
cat(sprintf("lm():          a = %.4f, b = %.4f, RSS = %.3f\n",
            coef(fit)[1], coef(fit)[2], sum(resid(fit)^2)))

# ---- frames -----------------------------------------------------------------
# a few still frames at the start and end
frames <- c(rep(1, 10), seq_len(nrow(gd)), rep(nrow(gd), 30))

ls_ab <- unname(coef(fit))
xr <- range(df$x) + c(-0.6, 0.6)
yr <- range(df$y) + c(-3, 4)

# RSS contours, in (a, b), for the path panel
ar <- range(gd$a, ls_ab[1]) + c(-0.6, 0.6)
br <- range(gd$b, ls_ab[2]) + c(-0.15, 0.15)
grid_ab <- expand.grid(a = seq(ar[1], ar[2], length.out = 120),
                       b = seq(br[1], br[2], length.out = 120))
xc <- df$x - xbar
grid_ab$rss <- vapply(seq_len(nrow(grid_ab)), function(i)
  sum((df$y - grid_ab$a[i] - grid_ab$b[i] * xc)^2), numeric(1))
rss_min <- sum(resid(fit)^2)
contour_breaks <- rss_min + c(0.5, 2, 5, 10, 20, 40, 80, 160, 320)

stage_label <- c(both = "intercept and slope together",
                 intercept = "stage 1: the intercept (up and down)",
                 slope = "stage 2: the slope (turning about the centroid)")
method_label <- sprintf("%s, momentum %s. Dashed: lm()\nSquares above the line orange, below blue",
                        if (path == "staged") "Staged descent" else "Gradient descent",
                        paste(unique(momentum), collapse = " / "))
blue <- "#3366FF"
side_colors <- c(above = "#E69F00", below = "#0072B2")   # as in the vignette

frame_plot <- function(k) {
  g <- gd[k, ]
  d <- df
  d$yhat <- g$a + g$b * (d$x - xbar)
  line <- data.frame(x = xr, y = g$a + g$b * (xr - xbar))
  label <- sprintf("step %d: %s\nheight at mean x = %.2f, slope = %.3f (intercept %.2f)\ntotal area = RSS = %.2f",
                   g$step, stage_label[g$stage], g$a, g$b, g$a - g$b * xbar, g$rss)

  main <- ggplot(d) +
    geom_abline(intercept = ls_ab[1] - ls_ab[2] * xbar, slope = ls_ab[2],
                color = "grey50", linetype = "dashed") +
    geom_squares(aes(x, yhat, xend = x, yend = y,
                     color = factor(ifelse(y > yhat, "above", "below"), levels = c("above", "below"))),
                 fill.alpha = 0.18) +
    scale_color_manual(values = side_colors, guide = "none", drop = FALSE) +
    geom_line(data = line, aes(x, y), linewidth = 1.4, color = "grey15") +
    geom_point(aes(x, y), size = 2.5, color = "#D9534F") +
    annotate("label", x = xr[1], y = yr[2], label = label, hjust = 0, vjust = 1,
             size = 3.6, lineheight = 1.05, linewidth = 0, fill = "white", alpha = 0.85) +
    coord_cartesian(xlim = xr, ylim = yr, expand = FALSE) +
    labs(title = "Least squares by squares",
         subtitle = method_label,
         x = "x", y = "y") +
    theme_bw(base_size = 13)

  sofar <- gd[seq_len(k), ]
  path_plot <- ggplot() +
    geom_contour(data = grid_ab, aes(a, b, z = rss), breaks = contour_breaks,
                 color = "grey70", linewidth = 0.3) +
    (if (k > 1) geom_path(data = sofar, aes(a, b), color = blue, linewidth = 0.6)) +
    geom_point(data = g, aes(a, b), color = blue, size = 3.75) +
    annotate("point", x = ls_ab[1], y = ls_ab[2], shape = 4, size = 3) +
    labs(subtitle = "The path, on the contours of the RSS",
         x = "height of the line at mean x", y = "slope") +
    theme_bw(base_size = 11)

  rss_plot <- ggplot(sofar, aes(step, rss)) +
    geom_hline(yintercept = rss_min, color = "grey50", linetype = "dashed") +
    (if (k > 1) geom_line(color = blue)) +
    geom_point(data = g, color = blue, size = 3) +
    scale_x_continuous(limits = c(0, max(gd$step))) +
    scale_y_continuous(limits = c(0, max(gd$rss))) +
    labs(subtitle = "Total area of the squares", x = "step", y = "RSS") +
    theme_bw(base_size = 11)

  main + (path_plot / rss_plot) + plot_layout(widths = c(2, 1))
}

# ---- render -----------------------------------------------------------------
dir <- tempfile("gd-squares-")
dir.create(dir)
files <- file.path(dir, sprintf("frame-%04d.png", seq_along(frames)))
for (i in seq_along(frames)) {
  ragg::agg_png(files[i], width = 1000, height = 560, res = 96)
  print(frame_plot(frames[i]))
  dev.off()
}
gifski::gifski(files, out_file, width = 1000, height = 560, delay = 1 / 15, progress = FALSE)
cat("wrote", out_file, "\n")
