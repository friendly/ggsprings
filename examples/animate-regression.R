# Least squares by springs, animated
#
# A rigid rod (the regression line) is attached to each data point by a
# vertical spring. By Hooke's law, each spring pulls on the rod with a force
# proportional to its stretch, the residual e_i = yhat_i - y_i. The springs
# exert a net force (moving the rod up/down) and a net torque about the
# rod's centre at xbar (rotating it):
#
#   force  = -k * sum(e_i)
#   torque = -k * sum(e_i * (x_i - xbar))
#
# Setting both to zero gives the normal equations, so the rod comes to rest
# at the least squares line. Here we release the rod from a wrong position
# and let it settle, with some damping (friction) so the motion dies out.

library(ggplot2)
library(ggsprings)
library(gganimate)

# ---- data -----------------------------------------------------------------
set.seed(42)
n <- 10
df <- data.frame(x = sort(runif(n, 1, 10)))
df$y <- 2 + 0.8 * df$x + rnorm(n, sd = 1.2)
xbar <- mean(df$x)
xc <- df$x - xbar

# ---- simulate the rod -------------------------------------------------------
# State: height of the rod at xbar (a), slope (b), and their velocities.
# The line is y = a + b * (x - xbar).
simulate_rod <- function(x, y, a0, b0, k = 1, mass = 1, inertia = NULL,
                         damping = 0.35, dt = 0.05, steps = 600) {
  xc <- x - mean(x)
  inertia <- inertia %||% (mass * mean(xc^2))  # rod's moment of inertia
  a <- a0; b <- b0; va <- 0; vb <- 0
  out <- data.frame(step = 0:steps, a = NA_real_, b = NA_real_)
  for (s in 0:steps) {
    out$a[s + 1] <- a
    out$b[s + 1] <- b
    e <- (a + b * xc) - y                 # spring stretches (residuals)
    force  <- -k * sum(e)
    torque <- -k * sum(e * xc)
    # semi-implicit Euler, with damping
    va <- va + dt * (force / (length(x) * mass) - damping * va)
    vb <- vb + dt * (torque / (length(x) * inertia) - damping * vb)
    a <- a + dt * va
    b <- b + dt * vb
  }
  out
}

`%||%` <- function(x, y) if (is.null(x)) y else x

# start: a horizontal rod, too high
rod <- simulate_rod(df$x, df$y, a0 = mean(df$y) + 3, b0 = -0.4)

# keep every 5th step as an animation frame
rod <- rod[rod$step %% 5 == 0, ]
rod$frame <- seq_len(nrow(rod))

# least squares solution, for checking
fit <- lm(y ~ I(x - xbar), data = df)
cat("final rod:      a =", round(tail(rod$a, 1), 3), " b =", round(tail(rod$b, 1), 3), "\n")
cat("least squares:  a =", round(coef(fit)[1], 3), " b =", round(coef(fit)[2], 3), "\n")

# ---- one row per (frame, point) for the springs, one per frame for the rod --
springs <- merge(rod, df, by = NULL)
springs$yend <- springs$a + springs$b * (springs$x - xbar)

xr <- range(df$x) + c(-0.5, 0.5)
rods <- data.frame(frame = rod$frame,
                   x = xr[1], xend = xr[2],
                   y = rod$a + rod$b * (xr[1] - xbar),
                   yend = rod$a + rod$b * (xr[2] - xbar))

# ---- animate ----------------------------------------------------------------
p <- ggplot() +
  geom_abline(intercept = coef(fit)[1] - coef(fit)[2] * xbar,
              slope = coef(fit)[2], colour = "grey70", linetype = "dashed") +
  geom_spring(data = springs, aes(x = x, y = y, xend = x, yend = yend),
              colour = "blue", diameter = 3, shape = "coil") +
  geom_segment(data = rods, aes(x = x, y = y, xend = xend, yend = yend),
               linewidth = 2, lineend = "round") +
  geom_point(data = df, aes(x, y), size = 3, colour = "red") +
  labs(title = "Least squares by springs",
       subtitle = "The rod settles where the forces and torques of the springs balance",
       x = "x", y = "y") +
  theme_bw(base_size = 14) +
  transition_manual(frame)

anim <- animate(p, nframes = nrow(rod) + 30, fps = 20, width = 600, height = 450,
                end_pause = 30,
                renderer = gifski_renderer())
anim
# anim_save("vignettes/figures/least-squares-springs.gif", anim)
