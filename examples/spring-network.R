# A small physics simulation of masses randomly connected by springs, moving
# around under the influence of Hooke's law.
# Adapted from https://mastodon.social/@safest_integer/115128042642307128
#
# Changes from the original:
#  * a seed, so the network is reproducible
#  * springs stored once each, as an edge list, and the forces computed for all
#    springs at once
#  * a weak repulsion between every pair of masses, so they spread out
#    instead of folding onto each other at equilibrium
#  * damping, so the network settles into an equilibrium rather than
#    oscillating forever
#  * a finite number of steps; the axis limits follow the network
#  * the live base-graphics animation runs only in an interactive session
#  * the result is drawn with ggsprings: a row of snapshots, and an animated
#    GIF made with gganimate

library(ggplot2)
library(ggsprings)
library(gganimate)

set.seed(42)

k  <- 1      # spring constant
m  <- 1      # mass
d0 <- 1      # rest length
n  <- 20     # number of masses
q  <- 0.05   # strength of the repulsion between masses (0 = none)
damping <- 0.5   # velocity damping (0 = none: oscillates forever)
dt    <- 0.02    # time step
steps <- 2500    # number of time steps

# init random positions in an n x 2 matrix (springs of length ~1 fit in a
# 3 x 3 square); velocities all zero
xx <- matrix(runif(2 * n, 0, 3), n, 2)
vv <- 0 * xx

# random connections: keep adding springs until every mass has at least 2
cc <- replicate(n, integer(0), simplify = FALSE)
while (any(lengths(cc) < 2)) {
  i <- sample(n, 1)
  j <- sample((1:n)[-i], 1)
  cc[[i]] <- unique(c(cc[[i]], j))
  cc[[j]] <- unique(c(cc[[j]], i))
}
# the same springs as an edge list, one row per spring (i < j)
edges <- do.call(rbind, lapply(seq_len(n), \(i) cbind(i = i, j = cc[[i]])))
edges <- edges[edges[, "i"] < edges[, "j"], , drop = FALSE]

# Forces via Hooke's law: F[i] = sum_j -k * (d_ij - d0) * e_ij,
# where d_ij is the distance and e_ij the unit vector from j to i.
# Every pair of masses also repels, with force q / d^2 (like charges);
# without it, the network can satisfy its springs by folding masses together.
# Acceleration via F[i] = m * a[i], less a damping term.
calc_accel <- function(xx, vv) {
  # repulsion, all pairs: dx[i, j] = x[i] - x[j]; force on i = q * dx / d^3
  dx <- outer(xx[, 1], xx[, 1], "-")
  dy <- outer(xx[, 2], xx[, 2], "-")
  d3 <- (dx^2 + dy^2)^1.5
  diag(d3) <- Inf
  frep <- q * cbind(rowSums(dx / d3), rowSums(dy / d3))
  # springs
  vd <- xx[edges[, "i"], , drop = FALSE] - xx[edges[, "j"], , drop = FALSE]
  dd <- sqrt(rowSums(vd^2))
  ff <- -k * (dd - d0) * vd / dd          # force on i; j gets the opposite
  ftot <- rowsum(rbind(ff, -ff), c(edges[, "i"], edges[, "j"]), reorder = TRUE)
  fspr <- matrix(0, n, 2)
  fspr[as.integer(rownames(ftot)), ] <- ftot
  (fspr + frep) / m - damping * vv
}

# Base-graphics plot: masses as points, springs as lines
plot_them <- function(xx) {
  lim <- range(xx) + c(-0.2, 0.2)
  par(mar = rep(0, 4))
  plot(xx, xlim = lim, ylim = lim, asp = 1, pch = 16, cex = 2, axes = FALSE, ann = FALSE)
  segments(xx[edges[, "i"], 1], xx[edges[, "i"], 2],
           xx[edges[, "j"], 1], xx[edges[, "j"], 2])
  invisible(NULL)
}

# Main simulation loop: semi-implicit Euler (update velocity, then position
# with the new velocity), keeping snapshots of the positions along the way:
# a few for the static plot, and one every `every` steps for the animation
keep  <- c(0, 50, 150, 400, steps)
every <- 15
snaps  <- list(`0` = xx)
frames <- list(`0` = xx)
live <- interactive()
for (step in seq_len(steps)) {
  aa <- calc_accel(xx, vv)
  vv <- vv + dt * aa
  xx <- xx + dt * vv
  if (step %in% keep)      snaps[[as.character(step)]]  <- xx
  if (step %% every == 0 || step == steps) frames[[as.character(step)]] <- xx
  if (live && step %% 2 == 0) {
    # dev.hold / dev.flush for smoother animation
    dev.hold(); plot_them(xx); dev.flush(); Sys.sleep(0.01)
  }
}

# How close to equilibrium? the largest remaining acceleration
max(abs(calc_accel(xx, 0 * vv)))

# ---- Draw the network with ggsprings --------------------------------------
# Each spring is coloured by its stretch, d - d0: red when stretched, blue
# when compressed. At equilibrium the forces at every mass balance; with the
# repulsion pushing the masses apart, the springs end up somewhat stretched.

spring_df <- function(xx, step) {
  d <- sqrt(rowSums((xx[edges[, "i"], ] - xx[edges[, "j"], ])^2))
  data.frame(step = step,
             x = xx[edges[, "i"], 1], y = xx[edges[, "i"], 2],
             xend = xx[edges[, "j"], 1], yend = xx[edges[, "j"], 2],
             stretch = d - d0)
}
mass_df <- function(xx, step) data.frame(step = step, x = xx[, 1], y = xx[, 2])

# colours saturate beyond |stretch| = 1, so the small stretches at
# equilibrium are still visible
stretch_scale <- function(lim)
  scale_colour_gradient2(low = "blue", mid = "grey40", high = "red",
                         limits = c(-lim, lim), oob = scales::squish,
                         name = "stretch (d - d0)")
stretch_guide <- guides(colour = guide_colourbar(
  direction = "horizontal",
  theme = theme(legend.title.position = "top", legend.key.width = unit(4, "cm"))))

# -- snapshots, side by side
lab <- function(s) factor(s, levels = names(snaps), labels = paste("step", names(snaps)))
springs <- do.call(rbind, Map(spring_df, snaps, names(snaps)))
masses  <- do.call(rbind, Map(mass_df,   snaps, names(snaps)))
springs$step <- lab(springs$step)
masses$step  <- lab(masses$step)

ggplot(springs, aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend, colour = stretch),
              diameter = 2, coils = 5, linewidth = 0.6) +
  geom_point(data = masses, size = 3) +
  stretch_scale(1) +
  stretch_guide +
  facet_wrap(~ step, nrow = 1) +
  coord_equal() +
  theme_void() +
  theme(strip.text = element_text(size = 12),
        legend.position = "bottom")

# ---- Animate with gganimate -------------------------------------------------
# One frame per `every` steps; transition_manual() shows them in order. The
# scales are shared by all frames, so the view stays fixed.

aspring <- do.call(rbind, Map(spring_df, frames, as.integer(names(frames))))
amass   <- do.call(rbind, Map(mass_df,   frames, as.integer(names(frames))))

p <- ggplot(aspring, aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend, colour = stretch),
              diameter = 2.5, coils = 6, linewidth = 0.7) +
  geom_point(data = amass, size = 4) +
  stretch_scale(1) +
  stretch_guide +
  coord_equal() +
  theme_void(base_size = 14) +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5)) +
  labs(title = "step {current_frame}") +
  transition_manual(step)

anim <- animate(p, nframes = length(frames), fps = 15, width = 600, height = 650,
                end_pause = 30, renderer = gifski_renderer())
anim
# anim_save("vignettes/figures/spring-network.gif", anim)
