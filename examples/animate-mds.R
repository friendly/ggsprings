# Multidimensional scaling by springs, animated
#
# Makes vignettes/figures/mds-springs.gif for the vignette "Multidimensional
# Scaling by Springs". 21 European cities (eurodist) start at random
# positions, joined by a spring for every pair, with rest length equal to the
# road distance. With no repulsion (q = 0), the network comes to rest at the
# least squares (stress) MDS solution. The map is rotated to classical MDS,
# north up, so it looks like a map of Europe.
#
# Most of the motion happens in the first few hundred steps, so the frames
# are spaced evenly on a log scale of the step.
#
# Run from the package root.

library(ggplot2)
library(ggsprings)
library(gganimate)

# ---- simulate ---------------------------------------------------------------
D <- as.matrix(eurodist) / 1000
city <- rownames(D)
n <- nrow(D)
edges <- t(combn(n, 2))
delta <- D[edges]

set.seed(1)
net <- spring_network(edges, x0 = matrix(runif(2 * n, 0, 3), n, 2))
sim <- simulate_network(net, k = 1, d0 = delta, q = 0,
                        damping = 1, steps = 20000, tol = 1e-5)
sim

# ---- rotate to classical MDS, north up ----------------------------------------
cmd <- cmdscale(eurodist / 1000)
cmd[, 2] <- -cmd[, 2]
last <- network_masses(sim, steps = "last")
centre <- colMeans(last[c("x", "y")])
X <- scale(as.matrix(last[c("x", "y")]), center = centre, scale = FALSE)
s <- svd(t(X) %*% cmd)
R <- s$u %*% t(s$v)

align <- function(df, x = "x", y = "y") {
  xy <- scale(as.matrix(df[c(x, y)]), center = centre, scale = FALSE) %*% R
  df[[x]] <- xy[, 1]
  df[[y]] <- xy[, 2]
  df
}
springs <- align(align(network_springs(sim)), "xend", "yend")
masses  <- align(network_masses(sim))
masses$city <- city[masses$node]

stretch_colours <- scale_colour_gradient2(low = "blue", mid = "grey70", high = "red",
                                          limits = c(-3.5, 3.5))

# ---- animate ------------------------------------------------------------------
# recorded steps (every 5), spaced evenly on a log scale
keep <- 5 * round(expm1(seq(0, log1p(sim$steps), length.out = 120)) / 5)
keep <- unique(c(keep, sim$steps))
length(keep)

p <- ggplot(springs[springs$step %in% keep, ], aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend, colour = stretch),
              diameter = 1.2, coils = 4, linewidth = 0.3) +
  geom_point(data = masses[masses$step %in% keep, ], size = 3) +
  geom_text(aes(label = city), data = masses[masses$step %in% keep, ],
            size = 3.5, vjust = -0.9) +
  stretch_colours +
  coord_equal() +
  theme_void(base_size = 14) +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5)) +
  labs(title = "step {current_frame}") +
  transition_manual(step)

anim <- animate(p, nframes = length(keep) + 20, fps = 8, width = 600, height = 560,
                end_pause = 20, units = "px", renderer = gifski_renderer())
anim_save("vignettes/figures/mds-springs.gif", anim)
