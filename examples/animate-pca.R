# Principal components by springs, animated
#
# A rigid rod pivots about the centroid of the data. Each point is attached
# to the rod by a spring that stays perpendicular to it (its foot slides
# freely along the rod). The spring for point i is stretched by d_i, the
# perpendicular distance of the point to the rod, and stores potential
# energy (k/2) d_i^2. If the rod makes angle theta with the x axis, and p_i is
# the position of the foot of spring i along the rod, then the springs exert
# a torque
#
#   torque = k * sum(d_i * p_i)
#
# about the centroid. This is zero only when the rod lies along an
# eigenvector of the covariance matrix, and the stable rest position is the
# one with least total energy, sum(d_i^2): the first principal component.
# (The springs' net force on the rod is zero when it passes through the
# centroid, so it's enough to let the rod rotate.)
#
# Compare animate-regression.R, where the springs are vertical, so the rod
# settles on the least squares regression line instead.

library(ggplot2)
library(ggsprings)
library(gganimate)

# ---- data -----------------------------------------------------------------
set.seed(1234)
n <- 15
z1 <- rnorm(n)
df <- data.frame(x = 5 + 2 * z1 + 0.6 * rnorm(n),
                 y = 4 + 1.2 * z1 + 0.6 * rnorm(n))
xbar <- mean(df$x)
ybar <- mean(df$y)
xc <- df$x - xbar
yc <- df$y - ybar

# ---- simulate the rod -------------------------------------------------------
simulate_pca_rod <- function(xc, yc, theta0, k = 1, inertia = NULL,
                             damping = 0.15, dt = 0.05, steps = 1100) {
  if (is.null(inertia)) inertia <- mean(xc^2 + yc^2)  # rod's moment of inertia
  theta <- theta0; omega <- 0
  out <- data.frame(step = 0:steps, theta = NA_real_)
  for (s in 0:steps) {
    out$theta[s + 1] <- theta
    p <-  xc * cos(theta) + yc * sin(theta)    # position of the foot along the rod
    d <- -xc * sin(theta) + yc * cos(theta)    # perpendicular stretch of each spring
    torque <- k * sum(d * p)
    # semi-implicit Euler, with damping
    omega <- omega + dt * (torque / (length(xc) * inertia) - damping * omega)
    theta <- theta + dt * omega
  }
  out
}

# first principal component, for checking
pc1 <- prcomp(cbind(xc, yc))$rotation[, 1]
theta_pc1 <- atan2(pc1[2], pc1[1])
theta_pc1 <- (theta_pc1 + pi / 2) %% pi - pi / 2   # same line, angle in [-pi/2, pi/2)

# start: rod tilted well away from PC1 (but not exactly on PC2, where it would
# be balanced, unstably)
rod <- simulate_pca_rod(xc, yc, theta0 = theta_pc1 + 1.3)

cat("final rod angle:", round(tail(rod$theta, 1) * 180 / pi, 2), "degrees\n")
cat("PC1 angle:      ", round(theta_pc1 * 180 / pi, 2), "degrees\n")

# keep every 5th step as an animation frame
rod <- rod[rod$step %% 5 == 0, ]
rod$frame <- seq_len(nrow(rod))

# ---- springs: from each point to the foot of its perpendicular -------------
springs <- merge(rod, df, by = NULL)
p <- (springs$x - xbar) * cos(springs$theta) + (springs$y - ybar) * sin(springs$theta)
springs$xend <- xbar + p * cos(springs$theta)
springs$yend <- ybar + p * sin(springs$theta)

half <- 1.15 * max(sqrt(xc^2 + yc^2))           # half-length of the rod
rods <- data.frame(frame = rod$frame,
                   x = xbar - half * cos(rod$theta), xend = xbar + half * cos(rod$theta),
                   y = ybar - half * sin(rod$theta), yend = ybar + half * sin(rod$theta))

# ---- animate ----------------------------------------------------------------
p <- ggplot() +
  geom_abline(intercept = ybar - tan(theta_pc1) * xbar, slope = tan(theta_pc1),
              colour = "grey70", linetype = "dashed") +
  geom_spring(data = springs, aes(x = x, y = y, xend = xend, yend = yend),
              colour = "blue", diameter = 3, shape = "coil") +
  geom_segment(data = rods, aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 2, lineend = "round") +
  geom_point(data = df, aes(x, y), size = 3, colour = "red") +
  annotate("point", x = xbar, y = ybar, size = 4, shape = 21, fill = "white", stroke = 1.5) +
  coord_equal(xlim = xbar + c(-1, 1) * half, ylim = ybar + c(-1, 1) * half * 0.75) +
  labs(title = "Principal components by springs",
       subtitle = "With springs perpendicular to the rod, it settles on the first PC",
       x = "x", y = "y") +
  theme_bw(base_size = 14) +
  transition_manual(frame)

anim <- animate(p, nframes = nrow(rod) + 30, fps = 20, width = 600, height = 500,
                end_pause = 30, renderer = gifski_renderer())
anim
# anim_save("vignettes/figures/pca-springs.gif", anim)
