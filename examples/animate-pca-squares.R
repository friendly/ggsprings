# Principal components by squares, animated
#
# A line pivots about the centroid of standardized weight and mileage (mtcars),
# as in the figure "Perpendicular squares" of the vignette "Least Squares by
# Squares". A square is drawn on the perpendicular distance d_i from each point
# to the line, so the total area of the squares is
#
#   A(theta) = sum(d_i^2),   d_i = -x_i sin(theta) + y_i cos(theta)
#
# for a line at angle theta. A(theta) is smallest along the first principal
# component and largest along the second, and in between it is a sinusoid in
# 2 * theta:
#
#   A(theta) = (n - 1) * (lambda1 + lambda2) / 2 - (n - 1) * (lambda1 - lambda2) / 2 * cos(2 * (theta - theta_pc1))
#
# where lambda1, lambda2 are the eigenvalues of the covariance matrix.
#
# The line moves as the rod of examples/animate-pca.R: a rigid rod pulled by
# springs perpendicular to it. Each spring's energy is proportional to the area
# of its square, so the torque on the rod is the downhill slope of A(theta),
#
#   torque = -dA/dtheta / 2 = sum(d_i * p_i),   p_i = x_i cos(theta) + y_i sin(theta)
#
# (p_i is the position of the foot of the perpendicular along the line). With
# some damping, the rod swings past the first principal component, back, and
# settles there: where the total area is least.
#
# The left panel shows the squares, orange for points above the line and blue
# below. Top right: the curve A(theta), the total area for a line at each angle
# through the centroid, with the current line as a moving point. Its lowest point
# is the direction of PC1, its highest (at both ends, 180 degrees apart: the same
# line) the direction of PC2, at right angles to PC1. A(PC1) = (n - 1) * lambda2,
# what PC1 leaves unexplained; A(PC2) = (n - 1) * lambda1. (With two standardized
# variables, PC1 is always at +/-45 degrees.) Bottom right: the total area over time.
#
# Run from the package root.

library(ggplot2)
library(ggsprings)
library(patchwork)

# ---- settings ---------------------------------------------------------------
start    <- 75      # starting angle of the line, degrees away from PC1
damping  <- 0.3     # friction; smaller swings longer
out_file <- "vignettes/figures/pca-squares.gif"

# ---- data: as in the vignette ------------------------------------------------
X <- scale(mtcars[, c("wt", "mpg")])
df <- data.frame(x = X[, 1], y = X[, 2])
n <- nrow(df)

pc <- prcomp(X)
theta_pc1 <- atan2(pc$rotation[2, 1], pc$rotation[1, 1])
theta_pc1 <- (theta_pc1 + pi / 2) %% pi - pi / 2   # same line, angle in [-pi/2, pi/2)

area <- function(theta) {
  vapply(theta, function(t) sum((-df$x * sin(t) + df$y * cos(t))^2), numeric(1))
}

# ---- simulate the rod -------------------------------------------------------
simulate_rod <- function(x, y, theta0, damping = 0.3, dt = 0.05, steps = 900) {
  inertia <- mean(x^2 + y^2)          # the rod's moment of inertia, per point
  theta <- theta0; omega <- 0
  out <- data.frame(step = 0:steps, theta = NA_real_)
  for (s in 0:steps) {
    out$theta[s + 1] <- theta
    p <-  x * cos(theta) + y * sin(theta)    # foot of the perpendicular, along the rod
    d <- -x * sin(theta) + y * cos(theta)    # perpendicular distance
    torque <- sum(d * p)
    omega <- omega + dt * (torque / (length(x) * inertia) - damping * omega)
    theta <- theta + dt * omega
  }
  out
}

rod <- simulate_rod(df$x, df$y, theta0 = theta_pc1 + start * pi / 180, damping = damping)
rod$area <- area(rod$theta)
cat("final angle:", round(tail(rod$theta, 1) * 180 / pi, 2), "degrees;",
    "PC1:", round(theta_pc1 * 180 / pi, 2), "degrees\n")
cat("total area: start", round(rod$area[1], 2), "; at rest", round(tail(rod$area, 1), 2),
    "; least possible", round(area(theta_pc1), 2), "\n")

# one frame every 6 steps; hold the first and last
keep <- rod$step %% 6 == 0
frames <- c(rep(1, 10), which(keep), rep(nrow(rod), 30))

# ---- one frame --------------------------------------------------------------
blue <- "#3366FF"
side_colors <- c(above = "#E69F00", below = "#0072B2")   # as in the vignette
deg <- function(theta) theta * 180 / pi
lim <- c(-1, 1) * 1.08 * max(sqrt(df$x^2 + df$y^2))     # the panel, a square
# angles from PC2 to PC2, centred on PC1, so the swinging line stays on the curve
curve <- data.frame(theta = theta_pc1 + seq(-pi / 2, pi / 2, length.out = 361))
curve$area <- area(curve$theta)

frame_plot <- function(k) {
  r <- rod[k, ]
  th <- r$theta
  p <- df$x * cos(th) + df$y * sin(th)
  d <- -df$x * sin(th) + df$y * cos(th)
  sq <- data.frame(x = p * cos(th), y = p * sin(th), xend = df$x, yend = df$y,
                   side = factor(ifelse(d > 0, "above", "below"), levels = c("above", "below")))
  line <- data.frame(x = c(-2, 2) * lim[2] * cos(th), y = c(-2, 2) * lim[2] * sin(th))
  label <- sprintf("step %d\nangle of the line = %.1f° (PC1: %.1f°)\ntotal area = %.2f",
                   r$step, deg(th), deg(theta_pc1), r$area)

  main <- ggplot(sq) +
    geom_abline(slope = tan(theta_pc1), intercept = 0, color = "grey50", linetype = "dashed") +
    geom_squares(aes(x, y, xend = xend, yend = yend, color = side), fill.alpha = 0.18) +
    scale_color_manual(values = side_colors, guide = "none", drop = FALSE) +
    geom_path(data = line, aes(x, y), linewidth = 1.4, color = "grey15") +
    geom_point(aes(xend, yend), size = 2.2, color = "#D9534F") +
    annotate("point", x = 0, y = 0, size = 3.5, shape = 21, fill = "white", stroke = 1.2) +
    annotate("label", x = lim[1], y = lim[2], label = label, hjust = 0, vjust = 1,
             size = 3.6, lineheight = 1.05, linewidth = 0, fill = "white", alpha = 0.85) +
    coord_equal(xlim = lim, ylim = lim, expand = FALSE) +
    labs(title = "Principal components by squares",
         subtitle = "Squares above the line orange, below blue. Dashed: PC1",
         x = "weight (standardized)", y = "mpg (standardized)") +
    theme_bw(base_size = 13)

  angle_plot <- ggplot(curve, aes(deg(theta), area)) +
    geom_line(color = "grey60") +
    geom_vline(xintercept = deg(theta_pc1), color = "grey50", linetype = "dashed") +
    annotate("text", x = deg(theta_pc1), y = min(curve$area), label = "PC1: least area",
             vjust = 2.6, size = 3.4, color = "grey30") +
    annotate("text", x = deg(range(curve$theta)), y = max(curve$area),
             label = "PC2: most area", hjust = c(-0.05, 1.05), vjust = -0.7, size = 3.4,
             color = "grey30") +
    geom_point(data = data.frame(theta = th, area = r$area),
               color = blue, size = 3.75) +
    scale_x_continuous(breaks = round(deg(theta_pc1)) + seq(-90, 90, by = 45)) +
    scale_y_continuous(limits = c(-9, max(curve$area) * 1.12)) +
    labs(subtitle = "Total area for a line at each angle through the centroid",
         x = "angle of the line (degrees)", y = "total area") +
    theme_bw(base_size = 11)

  sofar <- rod[seq_len(k), ]
  area_plot <- ggplot(sofar, aes(step, area)) +
    geom_hline(yintercept = area(theta_pc1), color = "grey50", linetype = "dashed") +
    (if (k > 1) geom_line(color = blue)) +
    geom_point(data = r, color = blue, size = 3) +
    scale_x_continuous(limits = c(0, max(rod$step))) +
    scale_y_continuous(limits = c(0, max(rod$area))) +
    labs(subtitle = "Total area over time", x = "step", y = "total area") +
    theme_bw(base_size = 11)

  main + (angle_plot / area_plot) + plot_layout(widths = c(1.3, 1))
}

# ---- render -----------------------------------------------------------------
dir <- tempfile("pca-squares-")
dir.create(dir)
files <- file.path(dir, sprintf("frame-%04d.png", seq_along(frames)))
for (i in seq_along(frames)) {
  ragg::agg_png(files[i], width = 1000, height = 600, res = 96)
  print(frame_plot(frames[i]))
  dev.off()
}
gifski::gifski(files, out_file, width = 1000, height = 600, delay = 1 / 15, progress = FALSE)
cat("wrote", out_file, "\n")
