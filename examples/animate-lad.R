# Least absolute deviations by strings, animated
#
# A rigid rod is attached to each data point by a string, which runs through a
# ring at the point to a hanging weight. A string pulls with a constant force T,
# whatever its length: towards its point, up if the point is above the rod and
# down if below. So the net force and torque on the rod depend only on the SIGNS
# of the residuals, not their sizes:
#
#   force  = T * sum(sign(y_i - yhat_i))          = T * (n_above - n_below)
#   torque = T * sum(sign(y_i - yhat_i) * (x_i - xbar))
#
# The rod settles where both balance, with (at least) two points on the rod: the
# least absolute deviations line. A point on the rod can pull with any force
# between -T and T (its ring holds the rod), so in the simulation the sign is
# smoothed, sign(e) ~ tanh(e / eps): a string that acts as a stiff spring for
# |e| < eps (Huber's connector), which lets the rod come to rest.
#
# Compare examples/animate-regression.R: least squares by springs.

library(ggplot2)
library(ggsprings)
library(gganimate)

# ---- data: the LAD vignette's twelve points, one outlier --------------------
set.seed(1757)
df <- data.frame(x = 1:12)
df$y <- 2 + 0.5 * df$x + rnorm(12, sd = 0.4)
df$y[11] <- df$y[11] + 6
xbar <- mean(df$x)

# ---- simulate the rod ---------------------------------------------------------
# State: height of the rod at xbar (a), slope (b), and their velocities.
eps <- 0.003
simulate_rod_l1 <- function(x, y, a0, b0, tension = 1, eps = 0.003, mass = 1,
                            damping = 1, dt = 0.02, steps = 3000) {
  xc <- x - mean(x)
  n <- length(x)
  inertia <- mass * mean(xc^2)
  a <- a0; b <- b0; va <- 0; vb <- 0
  out <- data.frame(step = 0:steps, a = NA_real_, b = NA_real_)
  for (s in 0:steps) {
    out$a[s + 1] <- a
    out$b[s + 1] <- b
    pull <- tension * tanh((y - (a + b * xc)) / eps)   # +T above, -T below
    force  <- sum(pull)
    torque <- sum(pull * xc)
    va <- va + dt * (force / (n * mass) - damping * va)
    vb <- vb + dt * (torque / (n * inertia) - damping * vb)
    a <- a + dt * va
    b <- b + dt * vb
  }
  out
}

# start: a horizontal rod, too high, tilted the wrong way (as for least squares)
rod <- simulate_rod_l1(df$x, df$y, a0 = mean(df$y) + 3, b0 = -0.4, eps = eps)

# LAD solution, for checking (quantreg::rq), and least squares for comparison
lad <- coef(quantreg::rq(y ~ I(x - xbar), data = df))
ls  <- coef(lm(y ~ I(x - xbar), data = df))
cat("final rod: a =", round(tail(rod$a, 1), 4), " b =", round(tail(rod$b, 1), 4), "\n")
cat("LAD (rq):  a =", round(lad[1], 4), " b =", round(lad[2], 4), "\n")

# frames: every 10th step, then stop once the rod is still
rod <- rod[rod$step %% 10 == 0, ]
moving <- c(TRUE, abs(diff(rod$a)) + abs(diff(rod$b)) > 1e-4)
rod <- rod[seq_len(max(which(moving)) + 1), ]
rod$frame <- seq_len(nrow(rod))
cat(nrow(rod), "frames\n")

# ---- one row per (frame, point) for the strings, one per frame for the rod ------
strings <- merge(rod, df, by = NULL)
strings$yhat <- strings$a + strings$b * (strings$x - xbar)
strings$e <- strings$y - strings$yhat
on_tol <- 2 * eps                                    # |e| within 2 eps: on the rod
strings$side <- factor(ifelse(abs(strings$e) < on_tol, "on the rod",
                              ifelse(strings$e > 0, "above", "below")),
                       levels = c("above", "below", "on the rod"))

xr <- range(df$x) + c(-0.6, 0.6)
rods <- data.frame(frame = rod$frame, x = xr[1], xend = xr[2],
                   y = rod$a + rod$b * (xr[1] - xbar),
                   yend = rod$a + rod$b * (xr[2] - xbar))

# the forces, per frame: only the counts above and below matter
counts <- do.call(rbind, lapply(split(strings, strings$frame), function(d) {
  up <- sum(d$side == "above"); down <- sum(d$side == "below"); on <- sum(d$side == "on the rod")
  free <- d$side != "on the rod"
  net <- up - down
  torque <- sum(sign(d$e[free]) * (d$x[free] - xbar))
  pull <- if (net == 0) "no net pull" else
    sprintf("net pull %s %dT", if (net > 0) "up" else "down", abs(net))
  turn <- if (on >= 2 && net == 0) "held" else if (abs(torque) < 1e-9) "no turn" else
    sprintf("turning %s", if (torque > 0) "counterclockwise" else "clockwise")
  data.frame(frame = d$frame[1],
             label = sprintf("above: %d   below: %d   on the rod: %d\n%s, %s\nsum of |residuals| = %.2f",
                             up, down, on, pull, turn, sum(abs(d$e))))
}))

lad_line <- c(a = unname(lad[1] - lad[2] * xbar), b = unname(lad[2]))
ls_line  <- c(a = unname(ls[1] - ls[2] * xbar),  b = unname(ls[2]))
side_fill <- c(above = "#E69F00", below = "#56B4E9", "on the rod" = "grey30")

make_plot <- function(frames = rod$frame) {
  s <- strings[strings$frame %in% frames, ]
  ggplot() +
    geom_abline(intercept = ls_line["a"], slope = ls_line["b"], color = "#D9534F",
                linetype = "dotted", linewidth = 0.7) +
    geom_abline(intercept = lad_line["a"], slope = lad_line["b"], color = "grey60",
                linetype = "dashed") +
    geom_segment(data = rods[rods$frame %in% frames, ],
                 aes(x = x, y = y, xend = xend, yend = yend),
                 linewidth = 1.6, color = "grey15", lineend = "round") +
    geom_strings(data = s, aes(x = x, y = yhat, xend = x, yend = y, fill = side),
                 color = "grey25", ring.size = 3, mass.size = 3, tail.length = 2.5,
                 held.fill = "#009E73") +
    geom_label(data = counts[counts$frame %in% frames, ], aes(x = 0.4, y = 15.2, label = label),
               hjust = 0, vjust = 1, size = 4, lineheight = 1.05, linewidth = 0,
               fill = "white", alpha = 0.85) +
    scale_fill_manual(values = side_fill, breaks = c("above", "below"), name = "point is") +
    scale_x_continuous(limits = c(0.3, 12.9), breaks = seq(2, 12, 2)) +
    labs(title = "Least absolute deviations by strings",
         subtitle = "Every string pulls with the same force, at any length: only the counts above and below move the rod",
         caption = "Green rings: points on the rod, which hold it.  Dashed: the LAD line.  Dotted: least squares.",
         x = "x", y = "y") +
    theme_bw(base_size = 14) +
    theme(legend.position = "bottom", plot.subtitle = element_text(size = 10.5),
          plot.caption = element_text(size = 10))
}

# ---- animate --------------------------------------------------------------------
anim <- animate(make_plot() + transition_manual(frame),
                nframes = nrow(rod) + 45, fps = 15, width = 700, height = 560,
                end_pause = 45, device = "ragg_png", renderer = gifski_renderer())
anim
# anim_save("vignettes/figures/lad-strings.gif", anim)
