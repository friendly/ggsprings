# Networks of masses connected by springs ------------------------------------
#
# A small physics engine: masses in the plane, joined by springs obeying
# Hooke's law, repelling each other weakly, and slowed by damping. Released
# from any starting positions, the network settles into an equilibrium, as in
# force-directed graph layout. The results are returned as data frames, for
# plotting with geom_spring() (and animating with gganimate).

#' Create a network of masses connected by springs
#'
#' @description
#' A spring network is a set of `n` masses (nodes) at positions in the plane,
#' some pairs of which are joined by springs (edges). Released from their
#' starting positions, the masses move under the pull and push of the springs
#' (Hooke's law), a weak repulsion between every pair of masses, and damping,
#' until the network comes to rest in an equilibrium where the forces on every
#' mass balance. This is a physical version of force-directed graph layout,
#' the method commonly used to draw network graphs.
#'
#' The spring network functions work together, in three steps:
#'
#' 1. **Create** a network: `spring_network()` from a given set of springs
#'    (edges), with starting positions and masses; or
#'    [random_spring_network()], with random springs.
#' 2. **Simulate** its motion: [simulate_network()] follows the masses through
#'    time and records their positions. Its help page describes the physics.
#' 3. **Extract** data frames from the simulation: [network_springs()] (one row
#'    per spring, for [geom_spring()]) and [network_masses()] (one row per
#'    mass, for [ggplot2::geom_point()]), at any recorded steps, to plot the
#'    network, facet by step, or animate with `gganimate`; and
#'    [network_energy()], the kinetic and potential energy over time.
#'
#' The article "Animating Springs" on the package website shows an example,
#' with an animation.
#'
#' @details
#' Each spring is stored once, as a row (`from`, `to`) of `edges` with
#' `from < to`; duplicated springs are dropped.
#'
#' @param edges A two-column matrix or data frame of whole numbers. Each row
#'   gives the indices (in `1:n`) of the two masses joined by a spring.
#' @param n Number of masses. The default is the largest index in `edges`;
#'   give a larger value to include masses with no springs.
#' @param x0 Starting positions: an `n` x 2 numeric matrix or data frame of
#'   x and y coordinates, no two the same. If `NULL` (the default), the masses
#'   are placed at random, uniformly in a `size` x `size` square.
#' @param mass The mass of each mass: a single positive number, or one for each
#'   of the `n` masses. Heavier masses respond more slowly to the same force.
#' @param size Side of the square in which random starting positions are
#'   drawn. Springs have rest length 1 by default (see [simulate_network()]),
#'   so a `size` of about `sqrt(n) / 1.5` gives them room.
#'
#' @return An object of class `"spring_network"`: a list with components
#'   `n`, `edges` (an integer matrix with columns `from` and `to`), `x0` (the
#'   starting positions, an `n` x 2 matrix with columns `x` and `y`), and
#'   `mass` (a vector of length `n`).
#' @references
#' Fruchterman, T. M. J., & Reingold, E. M. (1991). Graph drawing by
#' force-directed placement. *Software: Practice and Experience*, 21(11),
#' 1129--1164. \doi{10.1002/spe.4380211102}
#' @family spring networks
#' @export
#'
#' @examples
#' # a square with one diagonal
#' sq <- spring_network(edges = rbind(c(1, 2), c(2, 3), c(3, 4), c(4, 1), c(1, 3)),
#'                      x0 = rbind(c(0, 0), c(2, 0.2), c(1.8, 2), c(0.3, 1.5)))
#' sq
#' sq$edges
#'
#' # the three steps: create, simulate, extract and plot
#' sim <- simulate_network(sq)
#' sim
#' library(ggplot2)
#' ggplot(network_springs(sim, steps = c(0, sim$steps)), aes(x, y)) +
#'   geom_spring(aes(xend = xend, yend = yend, colour = stretch)) +
#'   geom_point(data = network_masses(sim, steps = c(0, sim$steps)), size = 3) +
#'   scale_colour_gradient2(low = "blue", mid = "grey40", high = "red") +
#'   facet_wrap(~ step, labeller = label_both) +
#'   coord_equal()
spring_network <- function(edges, n = NULL, x0 = NULL, mass = 1, size = 3) {
  edges <- as.matrix(edges)
  if (!is.numeric(edges) || length(dim(edges)) != 2 || ncol(edges) != 2 ||
      nrow(edges) < 1 || anyNA(edges) || any(edges != round(edges)) ||
      any(edges < 1)) {
    rlang::abort(paste("`edges` must be a two-column matrix or data frame of",
                       "positive whole numbers, the indices of the masses."))
  }
  if (any(edges[, 1] == edges[, 2])) {
    rlang::abort("A spring cannot join a mass to itself.")
  }
  n <- n %||% max(edges)
  check_whole(n, "n", min = 2)
  if (any(edges > n)) {
    rlang::abort(sprintf("`edges` refers to a mass larger than `n` = %d.", n))
  }
  e <- cbind(from = pmin(edges[, 1], edges[, 2]), to = pmax(edges[, 1], edges[, 2]))
  storage.mode(e) <- "integer"
  e <- unique(e)
  e <- e[order(e[, "from"], e[, "to"]), , drop = FALSE]
  rownames(e) <- NULL

  check_number(size, "size", min = 0, strict = TRUE)
  if (is.null(x0)) {
    x0 <- matrix(stats::runif(2 * n, 0, size), n, 2)
  } else {
    x0 <- as.matrix(x0)
    if (!is.numeric(x0) || !identical(dim(x0), c(as.integer(n), 2L)) ||
        !all(is.finite(x0))) {
      rlang::abort(sprintf("`x0` must be a %d x 2 matrix of finite numbers.", n))
    }
    if (anyDuplicated(x0)) {
      rlang::abort("Two masses cannot start at the same position (`x0`).")
    }
  }
  dimnames(x0) <- list(NULL, c("x", "y"))

  mass <- recycle_param(mass, n, "mass", "n")
  if (any(mass <= 0)) rlang::abort("`mass` must be positive.")

  structure(list(n = as.integer(n), edges = e, x0 = x0, mass = mass),
            class = "spring_network")
}

#' Create a random network of springs
#'
#' Places `n` masses at random positions and joins random pairs of them with
#' springs, until every mass has at least `min_degree` springs. This is step 1
#' of the spring network functions; see [spring_network()] for an overview.
#'
#' The result is random: call [set.seed()] first to make it reproducible.
#'
#' @param n Number of masses.
#' @param min_degree Minimum number of springs attached to each mass.
#' @param ... Other arguments passed to [spring_network()]: `x0`, `mass`,
#'   `size`.
#'
#' @inherit spring_network return
#' @family spring networks
#' @export
#'
#' @examples
#' set.seed(42)
#' net <- random_spring_network(n = 20)
#' net
#' # number of springs attached to each mass
#' table(net$edges)
#'
#' # masses drawn from U[1, 5]
#' net5 <- random_spring_network(n = 20, mass = runif(20, 1, 5))
random_spring_network <- function(n = 20, min_degree = 2, ...) {
  check_whole(n, "n", min = 2)
  check_whole(min_degree, "min_degree", min = 1)
  if (min_degree > n - 1) {
    rlang::abort("`min_degree` must be less than `n`.")
  }
  adj <- matrix(FALSE, n, n)
  while (any(rowSums(adj) < min_degree)) {
    i <- sample.int(n, 1)
    j <- sample.int(n - 1, 1)
    if (j >= i) j <- j + 1L
    adj[i, j] <- adj[j, i] <- TRUE
  }
  edges <- which(adj & upper.tri(adj), arr.ind = TRUE)
  spring_network(edges, n = n, ...)
}

#' @export
print.spring_network <- function(x, ...) {
  m <- range(x$mass)
  cat(sprintf("A spring network: %d masses, %d springs\n", x$n, nrow(x$edges)))
  cat("Mass: ", if (m[1] == m[2]) format(m[1]) else
    paste(format(m, digits = 3), collapse = " to "), "\n", sep = "")
  invisible(x)
}

#' Simulate the motion of a spring network
#'
#' @description
#' Releases the masses of a [spring_network()] from their starting positions,
#' at rest, and follows their motion until they come to rest, recording their
#' positions along the way. This is step 2 of the spring network functions;
#' see [spring_network()] for an overview, and [network_springs()],
#' [network_masses()] and [network_energy()] to extract the results.
#'
#' @details
#' Three forces act on the masses:
#'
#' - **Springs** (Hooke's law). The spring joining masses \eqn{i} and \eqn{j},
#'   with length \eqn{d_{ij}}, pulls them together when it is stretched
#'   (\eqn{d_{ij} > d_0}) and pushes them apart when it is compressed, with
#'   force \eqn{k (d_{ij} - d_0)}{k (d_ij - d0)}.
#' - **Repulsion.** Every pair of masses, joined or not, pushes apart with force
#'   \eqn{q / d_{ij}^2}{q / d_ij^2}, like electric charges. Without it, a
#'   network can satisfy its springs by folding masses on top of each other.
#' - **Damping**, a drag force \eqn{-c\, v}{-c v} on each mass, proportional to
#'   its velocity \eqn{v}, so that the network comes to rest.
#'
#' The acceleration of each mass is its total force divided by its mass
#' (Newton's second law). The motion is integrated by the semi-implicit Euler
#' method: at each time step `dt`, update the velocities from the
#' accelerations, then the positions from the new velocities.
#'
#' The spring and repulsion forces are the downhill gradient of the potential
#' energy
#' \deqn{U = \sum_{\rm springs} \frac{k}{2} (d_{ij} - d_0)^2 + \sum_{\rm pairs} \frac{q}{d_{ij}},}{U = sum over springs of k/2 (d_ij - d0)^2 + sum over pairs of q / d_ij,}
#' and damping steadily removes energy (see [network_energy()]), so the network
#' comes to rest at a (local) minimum of \eqn{U}, where the forces on every
#' mass balance. This is the idea of force-directed graph layout (Eades, 1984;
#' Fruchterman & Reingold, 1991). Which minimum it reaches depends on where the
#' masses start and, through the path they take, on their masses and on the
#' damping.
#'
#' @param net A `"spring_network"` object, from [spring_network()] or
#'   [random_spring_network()].
#' @param k Spring constant (stiffness): a single positive number, or one for
#'   each spring (row of `net$edges`).
#' @param d0 Rest length of the springs: a single non-negative number, or one
#'   for each spring.
#' @param q Strength of the repulsion between all pairs of masses. `0` for none.
#' @param damping Damping constant \eqn{c}. `0` for none, in which case the
#'   network never comes to rest.
#' @param dt Time step. Smaller is more accurate; if the simulation becomes
#'   unstable, make it smaller.
#' @param steps Maximum number of time steps.
#' @param every Record the positions every `every` steps (and at the first and
#'   last steps).
#' @param tol Stop early when every velocity and acceleration component is
#'   smaller than `tol` in absolute value: the network is at rest. `0` to always
#'   run all `steps`.
#'
#' @return An object of class `"spring_network_sim"`: a list with components
#'   - `positions`: a data frame with one row per mass per recorded step, with
#'     columns `step`, `time`, `node` (the index of the mass), `x`, `y`, `vx`,
#'     `vy` (velocity) and `mass`.
#'   - `network`: the `"spring_network"` simulated.
#'   - `k`, `d0`: the spring constants and rest lengths, one per spring.
#'   - `q`, `damping`, `dt`: the other parameters.
#'   - `steps`: the number of steps taken.
#'   - `converged`: `TRUE` if the network came to rest (within `tol`) before
#'     `steps` ran out.
#'
#'   Use [network_springs()], [network_masses()] and [network_energy()] to
#'   extract data frames from it.
#' @references
#' Eades, P. (1984). A heuristic for graph drawing. *Congressus Numerantium*,
#' 42, 149--160.
#'
#' Fruchterman, T. M. J., & Reingold, E. M. (1991). Graph drawing by
#' force-directed placement. *Software: Practice and Experience*, 21(11),
#' 1129--1164. \doi{10.1002/spe.4380211102}
#' @family spring networks
#' @export
#'
#' @examples
#' set.seed(42)
#' net <- random_spring_network(n = 20)
#' sim <- simulate_network(net)
#' sim
#'
#' # the network at a few steps, springs coloured by stretch
#' library(ggplot2)
#' show <- c(0, 50, 150, 400, sim$steps)
#' ggplot(network_springs(sim, steps = show), aes(x, y)) +
#'   geom_spring(aes(xend = xend, yend = yend, colour = stretch),
#'               diameter = 2, coils = 5) +
#'   geom_point(data = network_masses(sim, steps = show), size = 2) +
#'   scale_colour_gradient2(low = "blue", mid = "grey40", high = "red") +
#'   facet_wrap(~ step, nrow = 1) +
#'   coord_equal() +
#'   theme_void() +
#'   theme(legend.position = "bottom")
#'
#' # unequal masses: slower to settle, and maybe a different equilibrium
#' set.seed(42)
#' net5 <- random_spring_network(n = 20, mass = runif(20, 1, 5))
#' sim5 <- simulate_network(net5, steps = 8000)
#' sim5
#' ggplot(network_springs(sim5, steps = "last"), aes(x, y)) +
#'   geom_spring(aes(xend = xend, yend = yend), diameter = 2, coils = 5) +
#'   geom_point(aes(size = mass), data = network_masses(sim5, steps = "last")) +
#'   coord_equal() +
#'   theme_void()
simulate_network <- function(net, k = 1, d0 = 1, q = 0.05, damping = 0.5,
                             dt = 0.02, steps = 5000, every = 5, tol = 1e-4) {
  if (!inherits(net, "spring_network")) {
    rlang::abort("`net` must be a spring network, from `spring_network()` or `random_spring_network()`.")
  }
  ns <- nrow(net$edges)
  k  <- recycle_param(k, ns, "k", "the number of springs")
  d0 <- recycle_param(d0, ns, "d0", "the number of springs")
  if (any(k <= 0)) rlang::abort("`k` must be positive.")
  if (any(d0 < 0)) rlang::abort("`d0` must be non-negative.")
  check_number(q, "q", min = 0)
  check_number(damping, "damping", min = 0)
  check_number(dt, "dt", min = 0, strict = TRUE)
  check_whole(steps, "steps", min = 1)
  check_whole(every, "every", min = 1)
  check_number(tol, "tol", min = 0)

  x <- net$x0
  v <- 0 * x
  frames <- vector("list", steps %/% every + 2)
  nf <- 1
  frames[[1]] <- list(step = 0L, x = x, v = v)
  converged <- FALSE
  for (step in seq_len(steps)) {
    a <- network_accel(x, v, net$edges, net$mass, k = k, d0 = d0, q = q,
                       damping = damping)
    v <- v + dt * a
    x <- x + dt * v
    if (!all(is.finite(x))) {
      rlang::abort(sprintf(paste("The simulation became unstable at step %d;",
                                 "try a smaller `dt`, or more `damping`."), step))
    }
    converged <- tol > 0 && max(abs(v)) < tol && max(abs(a)) < tol
    if (step %% every == 0 || step == steps || converged) {
      nf <- nf + 1
      frames[[nf]] <- list(step = step, x = x, v = v)
    }
    if (converged) break
  }

  positions <- do.call(rbind, lapply(frames[seq_len(nf)], function(f) {
    data.frame(step = f$step, time = f$step * dt, node = seq_len(net$n),
               x = f$x[, 1], y = f$x[, 2], vx = f$v[, 1], vy = f$v[, 2],
               mass = net$mass)
  }))
  structure(list(positions = positions, network = net, k = k, d0 = d0, q = q,
                 damping = damping, dt = dt, steps = frames[[nf]]$step,
                 converged = converged),
            class = "spring_network_sim")
}

#' @export
print.spring_network_sim <- function(x, ...) {
  cat(sprintf("Simulated spring network: %d masses, %d springs\n",
              x$network$n, nrow(x$network$edges)))
  cat(if (x$converged) "Came to rest after " else "Still moving after ",
      x$steps, " steps (time ", format(x$steps * x$dt), "); ",
      length(unique(x$positions$step)), " steps recorded\n", sep = "")
  invisible(x)
}

#' Acceleration of the masses in a spring network
#'
#' Computes the acceleration of every mass from the spring, repulsion and
#' damping forces described in [simulate_network()]. Used internally by
#' [simulate_network()].
#'
#' @param x,v Positions and velocities: `n` x 2 matrices.
#' @param edges Two-column integer matrix of springs, as in [spring_network()].
#' @param mass Masses, a vector of length `n` (or 1).
#' @param k,d0 Spring constants and rest lengths, one per spring (or 1).
#' @param q,damping Repulsion and damping constants.
#'
#' @return An `n` x 2 matrix of accelerations.
#' @keywords internal
network_accel <- function(x, v, edges, mass, k = 1, d0 = 1, q = 0.05,
                          damping = 0.5) {
  n <- nrow(x)
  i <- edges[, 1]
  j <- edges[, 2]
  # springs: the force on i is -k (d - d0) along the unit vector from j to i;
  # j gets the opposite force
  dxy <- x[i, , drop = FALSE] - x[j, , drop = FALSE]
  d <- sqrt(rowSums(dxy^2))
  f <- -k * (d - d0) * dxy / d
  fsum <- rowsum(rbind(f, -f), c(i, j), reorder = TRUE)
  force <- matrix(0, n, 2)
  force[as.integer(rownames(fsum)), ] <- fsum
  # repulsion between all pairs: q / d^2 along the line joining them
  if (q > 0) {
    dx <- outer(x[, 1], x[, 1], "-")
    dy <- outer(x[, 2], x[, 2], "-")
    d3 <- (dx^2 + dy^2)^1.5
    diag(d3) <- Inf
    force <- force + q * cbind(rowSums(dx / d3), rowSums(dy / d3))
  }
  (force - damping * v) / mass
}

#' Data frames of the springs and masses of a simulated network
#'
#' Extract data frames for plotting a simulated spring network: one row per
#' spring, ready for [geom_spring()] (aesthetics `x`, `y`, `xend`, `yend`), or
#' one row per mass, ready for [ggplot2::geom_point()]. Each has a `step`
#' column, for faceting, or for animating with `gganimate::transition_manual()`.
#' This is step 3 of the spring network functions, after [simulate_network()];
#' see [spring_network()] for an overview.
#'
#' @param sim A `"spring_network_sim"` object, from [simulate_network()].
#' @param steps Which of the recorded steps to return: `NULL` (the default) for
#'   all of them, a numeric vector of steps, or `"last"` for the final
#'   positions. Steps that were not recorded are dropped, with a warning.
#'
#' @return For `network_springs()`, a data frame with columns `step`, `time`,
#'   `spring` (the row of `edges`), `from`, `to`, `x`, `y`, `xend`, `yend`,
#'   `k`, `d0`, `length` and `stretch` (`length - d0`: positive when the
#'   spring is stretched, negative when it is compressed).
#'
#'   For `network_masses()`, a data frame with columns `step`, `time`, `node`,
#'   `x`, `y`, `vx`, `vy` and `mass`.
#' @family spring networks
#' @export
#'
#' @examples
#' set.seed(1)
#' sim <- simulate_network(random_spring_network(n = 8), steps = 1000)
#' head(network_springs(sim, steps = "last"))
#' head(network_masses(sim, steps = "last"))
#'
#' # how the stretch of each spring changes over time
#' library(ggplot2)
#' ggplot(network_springs(sim), aes(time, stretch, group = spring)) +
#'   geom_hline(yintercept = 0, linetype = "dashed") +
#'   geom_line(alpha = 0.6)
network_springs <- function(sim, steps = NULL) {
  pos <- select_steps(sim, steps)
  e <- sim$network$edges
  out <- lapply(split(pos, pos$step), function(p) {
    p <- p[order(p$node), ]
    len <- sqrt((p$x[e[, 1]] - p$x[e[, 2]])^2 + (p$y[e[, 1]] - p$y[e[, 2]])^2)
    data.frame(step = p$step[1], time = p$time[1], spring = seq_len(nrow(e)),
               from = e[, 1], to = e[, 2],
               x = p$x[e[, 1]], y = p$y[e[, 1]],
               xend = p$x[e[, 2]], yend = p$y[e[, 2]],
               k = sim$k, d0 = sim$d0, length = len, stretch = len - sim$d0)
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

#' @rdname network_springs
#' @export
network_masses <- function(sim, steps = NULL) {
  pos <- select_steps(sim, steps)
  rownames(pos) <- NULL
  pos
}

#' Energy of a simulated spring network
#'
#' Computes, for each recorded step of a simulation, the kinetic energy of the
#' masses and the potential energy stored in the springs and in the repulsion
#' between masses (see [simulate_network()]). With damping, the total energy
#' falls steadily as the network comes to rest; without damping, it stays
#' (nearly) constant, and the network never settles. See [spring_network()]
#' for an overview of the spring network functions.
#'
#' @inheritParams network_springs
#'
#' @return A data frame with columns `step`, `time`, `kinetic`
#'   (\eqn{\sum \frac12 m v^2}{sum of m v^2 / 2}), `spring`
#'   (\eqn{\sum \frac{k}{2} (d - d_0)^2}{sum of k/2 (d - d0)^2}), `repulsion`
#'   (\eqn{\sum q / d}{sum of q / d}, over all pairs of masses) and `total`.
#' @family spring networks
#' @export
#'
#' @examples
#' set.seed(42)
#' sim <- simulate_network(random_spring_network(n = 20))
#' en <- network_energy(sim)
#' head(en)
#'
#' library(ggplot2)
#' en_long <- stack(en[c("kinetic", "spring", "repulsion", "total")])
#' en_long$time <- en$time
#' ggplot(en_long, aes(time, values, colour = ind)) +
#'   geom_line() +
#'   labs(y = "energy", colour = NULL)
network_energy <- function(sim, steps = NULL) {
  pos <- select_steps(sim, steps)
  sp <- network_springs(sim, steps)
  spring <- tapply(sim$k / 2 * sp$stretch^2, sp$step, sum)
  out <- lapply(split(pos, pos$step), function(p) {
    rep <- if (sim$q > 0) sum(sim$q / stats::dist(p[c("x", "y")])) else 0
    data.frame(step = p$step[1], time = p$time[1],
               kinetic = sum(p$mass * (p$vx^2 + p$vy^2) / 2),
               repulsion = rep)
  })
  out <- do.call(rbind, out)
  out$spring <- as.vector(spring[as.character(out$step)])
  out$total <- out$kinetic + out$spring + out$repulsion
  rownames(out) <- NULL
  out[c("step", "time", "kinetic", "spring", "repulsion", "total")]
}

# helpers --------------------------------------------------------------------

select_steps <- function(sim, steps) {
  if (!inherits(sim, "spring_network_sim")) {
    rlang::abort("`sim` must be a simulated spring network, from `simulate_network()`.")
  }
  pos <- sim$positions
  if (is.null(steps)) return(pos)
  if (identical(steps, "last")) return(pos[pos$step == max(pos$step), ])
  if (!is.numeric(steps)) {
    rlang::abort('`steps` must be `NULL`, a numeric vector, or "last".')
  }
  missing <- setdiff(steps, pos$step)
  if (length(missing) > 0) {
    rlang::warn(sprintf("Steps not recorded, dropped: %s.",
                        paste(utils::head(missing, 5), collapse = ", ")))
  }
  pos <- pos[pos$step %in% steps, ]
  if (nrow(pos) == 0) rlang::abort("None of `steps` were recorded.")
  pos
}

recycle_param <- function(v, len, arg, what) {
  if (!is.numeric(v) || !all(is.finite(v)) || !length(v) %in% c(1, len)) {
    rlang::abort(sprintf("`%s` must be a single finite number, or one for each of %s.",
                         arg, what))
  }
  rep_len(as.numeric(v), len)
}

check_number <- function(v, arg, min = -Inf, strict = FALSE) {
  ok <- is.numeric(v) && length(v) == 1 && is.finite(v) &&
    (if (strict) v > min else v >= min)
  if (!ok) {
    rlang::abort(sprintf("`%s` must be a single number %s %s.", arg,
                         if (strict) ">" else ">=", format(min)))
  }
}

check_whole <- function(v, arg, min = 1) {
  if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v != round(v) || v < min) {
    rlang::abort(sprintf("`%s` must be a whole number >= %d.", arg, min))
  }
}
