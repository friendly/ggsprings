# A spring network with unequal masses, drawn with point size ~ mass.
#
# The same random network (same springs, same starting positions) is simulated
# twice: with equal masses (m = 1) and with masses drawn from U[1, 5]. The
# masses are drawn as points whose *area* is proportional to the mass
# (scale_size_area()), so a mass of 5 looks five times as heavy as a mass of 1.
#
# Questions this shows: do heavy masses move more slowly? Does the network
# take longer to settle? Does it come to rest in the same place?

library(ggsprings)
library(ggplot2)

# the same network, twice: only the masses differ
set.seed(42)
edges <- random_spring_network(n = 20)$edges
x0 <- matrix(runif(2 * 20, 0, 3), 20, 2)
mass <- round(runif(20, 1, 5), 1)

nets <- list(
  "equal masses"      = spring_network(edges, x0 = x0, mass = 1),
  "masses ~ U[1, 5]"  = spring_network(edges, x0 = x0, mass = mass)
)
sims <- lapply(nets, simulate_network, steps = 10000)
sims

# ---- snapshots: springs coloured by stretch, points sized by mass -----------

show <- c(0, 50, 150, 400)
get <- function(f, steps) {
  do.call(rbind, Map(function(sim, label) {
    d <- f(sim, steps = c(steps, sim$steps))
    d$network <- label
    d$when <- ifelse(d$step == sim$steps, "at rest", paste("step", d$step))
    d
  }, sims, names(sims)))
}
springs <- get(network_springs, show)
masses  <- get(network_masses, show)
lev <- c(paste("step", show), "at rest")
springs$when <- factor(springs$when, levels = lev)
masses$when  <- factor(masses$when, levels = lev)

ggplot(springs, aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend, colour = stretch),
              diameter = 2, coils = 5, linewidth = 0.5) +
  geom_point(aes(size = mass), data = masses,
             shape = 21, fill = "grey30", colour = "white") +
  scale_colour_gradient2(low = "blue", mid = "grey40", high = "red",
                         limits = c(-1, 1), oob = scales::squish) +
  scale_size_area(max_size = 5, limits = c(0, 5), breaks = c(1, 3, 5)) +
  facet_grid(network ~ when) +
  coord_equal() +
  theme_void(base_size = 12) +
  theme(legend.position = "bottom",
        strip.text.y = element_text(angle = -90))

# ---- how fast does each network settle? -------------------------------------

energy <- do.call(rbind, Map(function(sim, label) {
  transform(network_energy(sim), network = label)
}, sims, names(sims)))

ggplot(energy, aes(time, total, colour = network)) +
  geom_line(linewidth = 1) +
  scale_y_log10() +
  labs(y = "total energy (log scale)", colour = NULL) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "bottom")

# ---- the two equilibria, overlaid -------------------------------------------
# Heavier masses take a different path, and can end in a different local
# minimum of the energy. The energy at rest is lower or higher, not the same:
sapply(sims, function(sim) tail(network_energy(sim, "last")$total, 1))

# Only the relative positions matter, so before comparing, rotate (and maybe
# reflect) the unequal-mass network to line up best with the equal-mass one
# (a Procrustes rotation, about the centroids).
rest <- masses[masses$when == "at rest", ]
eq   <- as.matrix(rest[rest$network == "equal masses", c("x", "y")])
uneq <- as.matrix(rest[rest$network != "equal masses", c("x", "y")])
eq   <- scale(eq, scale = FALSE)
uneq <- scale(uneq, scale = FALSE)
s <- svd(crossprod(uneq, eq))
uneq <- uneq %*% s$u %*% t(s$v)
moved <- data.frame(x = eq[, 1], y = eq[, 2], xend = uneq[, 1], yend = uneq[, 2],
                    mass = mass)

ggplot(moved, aes(x, y)) +
  geom_segment(aes(xend = xend, yend = yend), colour = "grey60",
               arrow = arrow(length = unit(2, "mm"))) +
  geom_point(colour = "grey60", size = 2) +
  geom_point(aes(xend, yend, size = mass)) +
  scale_size_area(max_size = 5, limits = c(0, 5), breaks = c(1, 3, 5)) +
  coord_equal() +
  labs(title = "Where each mass comes to rest",
       subtitle = "grey: equal masses; black: unequal masses (area ~ mass), after rotation") +
  theme_void(base_size = 12)

# ---- animation of the unequal-mass network ----------------------------------

if (requireNamespace("gganimate", quietly = TRUE)) {
  library(gganimate)
  sim <- sims[["masses ~ U[1, 5]"]]
  keep <- unique(c(seq(0, 2000, by = 10), seq(2000, sim$steps, by = 50), sim$steps))
  sp <- network_springs(sim, steps = keep)
  ms <- network_masses(sim, steps = keep)
  p <- ggplot(sp, aes(x, y)) +
    geom_spring(aes(xend = xend, yend = yend, colour = stretch),
                diameter = 2.5, coils = 6, linewidth = 0.7) +
    geom_point(aes(size = mass), data = ms,
               shape = 21, fill = "grey30", colour = "white") +
    scale_colour_gradient2(low = "blue", mid = "grey40", high = "red",
                           limits = c(-1, 1), oob = scales::squish) +
    scale_size_area(max_size = 7, limits = c(0, 5), breaks = c(1, 3, 5)) +
    coord_equal() +
    theme_void(base_size = 14) +
    theme(legend.position = "bottom") +
    labs(title = "step {current_frame}") +
    transition_manual(step)
  anim <- animate(p, nframes = length(keep) + 20, fps = 15, width = 600,
                  height = 650, end_pause = 20, units = "px",
                  renderer = gifski_renderer())
  anim
  # anim_save("network-masses.gif", anim)
}
