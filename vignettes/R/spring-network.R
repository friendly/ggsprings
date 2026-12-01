# A network of masses connected by springs, settling under Hooke's law.
# Used by the article vignettes/articles/animating-springs.Rmd, which reads the
# chunks below with knitr::read_chunk(). It can also be run on its own.
#
# Adapted from a small R simulation posted at
# https://mastodon.social/@safest_integer/115128042642307128

## ---- network-make
# n masses at random positions in a `size` x `size` square, joined by random
# springs until every mass has at least two. Each spring is one row of
# `edges`, with i < j.
make_network <- function(n = 20, size = 3, seed = 42) {
  set.seed(seed)
  x0 <- matrix(runif(2 * n, 0, size), n, 2)
  cc <- replicate(n, integer(0), simplify = FALSE)
  while (any(lengths(cc) < 2)) {
    i <- sample(n, 1)
    j <- sample((1:n)[-i], 1)
    cc[[i]] <- unique(c(cc[[i]], j))
    cc[[j]] <- unique(c(cc[[j]], i))
  }
  edges <- do.call(rbind, lapply(seq_len(n), \(i) cbind(i = i, j = cc[[i]])))
  edges <- edges[edges[, "i"] < edges[, "j"], , drop = FALSE]
  list(x0 = x0, edges = edges)
}

## ---- network-accel
# Acceleration of every mass: spring forces (Hooke's law), repulsion between
# all pairs of masses, and damping.
network_accel <- function(xx, vv, edges,
                          k = 1, d0 = 1, q = 0.05, m = 1, damping = 0.5) {
  n <- nrow(xx)
  # springs: force on i is -k (d - d0) times the unit vector from j to i;
  # j gets the opposite force
  vd <- xx[edges[, "i"], , drop = FALSE] - xx[edges[, "j"], , drop = FALSE]
  dd <- sqrt(rowSums(vd^2))
  ff <- -k * (dd - d0) * vd / dd
  ftot <- rowsum(rbind(ff, -ff), c(edges[, "i"], edges[, "j"]), reorder = TRUE)
  fspring <- matrix(0, n, 2)
  fspring[as.integer(rownames(ftot)), ] <- ftot
  # repulsion, all pairs: force q / d^2 along the line joining them
  dx <- outer(xx[, 1], xx[, 1], "-")
  dy <- outer(xx[, 2], xx[, 2], "-")
  d3 <- (dx^2 + dy^2)^1.5
  diag(d3) <- Inf
  frepel <- q * cbind(rowSums(dx / d3), rowSums(dy / d3))
  (fspring + frepel) / m - damping * vv
}

## ---- network-simulate
# Semi-implicit Euler: update the velocities, then the positions with the new
# velocities. Keep the positions every `every` steps, and at the last step.
simulate_network <- function(net, dt = 0.02, steps = 2500, every = 5, ...) {
  xx <- net$x0
  vv <- 0 * xx
  frames <- list(`0` = xx)
  for (step in seq_len(steps)) {
    vv <- vv + dt * network_accel(xx, vv, net$edges, ...)
    xx <- xx + dt * vv
    if (step %% every == 0 || step == steps) frames[[as.character(step)]] <- xx
  }
  frames
}

## ---- network-data
# Data frames for plotting: one row per spring, and one row per mass, for each
# kept step. `stretch` is how far each spring is from its rest length.
network_springs <- function(frames, edges, d0 = 1) {
  do.call(rbind, Map(function(xx, step) {
    xi <- xx[edges[, "i"], , drop = FALSE]
    xj <- xx[edges[, "j"], , drop = FALSE]
    data.frame(step = as.integer(step),
               x = xi[, 1], y = xi[, 2], xend = xj[, 1], yend = xj[, 2],
               stretch = sqrt(rowSums((xi - xj)^2)) - d0)
  }, frames, names(frames)))
}
network_masses <- function(frames) {
  do.call(rbind, Map(function(xx, step)
    data.frame(step = as.integer(step), x = xx[, 1], y = xx[, 2]),
    frames, names(frames)))
}

# Springs coloured by stretch: red stretched, blue compressed. The colours
# saturate beyond |stretch| = 1, so the small stretches at the end still show.
stretch_colours <- list(
  scale_colour_gradient2(low = "blue", mid = "grey40", high = "red",
                         limits = c(-1, 1), oob = scales::squish,
                         name = "stretch (d - d0)"),
  guides(colour = guide_colourbar(
    direction = "horizontal",
    theme = theme(legend.title.position = "top",
                  legend.key.width = unit(4, "cm"))))
)

## ---- network-run
net <- make_network(n = 20, seed = 42)
frames <- simulate_network(net, steps = 2500)
springs <- network_springs(frames, net$edges)
masses  <- network_masses(frames)

## ---- network-snapshots-code
show <- c(0, 50, 150, 400, 2500)
snap <- function(d) transform(d[d$step %in% show, ],
                              step = factor(step, levels = show,
                                            labels = paste("step", show)))
ggplot(snap(springs), aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend, colour = stretch),
              diameter = 2, coils = 5, linewidth = 0.6) +
  geom_point(data = snap(masses), size = 2.5) +
  stretch_colours +
  facet_wrap(~ step, nrow = 1) +
  coord_equal() +
  theme_void() +
  theme(strip.text = element_text(size = 12),
        legend.position = "bottom")

## ---- network-anim
# every third kept step (every 15 time steps), and the last
keep <- unique(c(seq(0, 2500, by = 15), 2500))
p <- ggplot(springs[springs$step %in% keep, ], aes(x, y)) +
  geom_spring(aes(xend = xend, yend = yend, colour = stretch),
              diameter = 2.5, coils = 6, linewidth = 0.7) +
  geom_point(data = masses[masses$step %in% keep, ], size = 4) +
  stretch_colours +
  coord_equal() +
  theme_void(base_size = 14) +
  theme(legend.position = "bottom",
        plot.title = element_text(hjust = 0.5)) +
  labs(title = "step {current_frame}") +
  transition_manual(step)
