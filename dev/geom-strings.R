# geom_strings(): strings for least absolute deviations -- DEV PROTOTYPE
#
# Plan: issues/geom-strings.md. Run with the package loaded by
# pkgload::load_all(), which gives access to internals reused from GeomSpring.R
# (subset_gp(), fade_colour()); examples in dev/geom-strings-examples.R.
#
# Design (after the LAD vignette's mechanism: a string from the fitted point,
# through a ring at the observation, over a pulley to a hanging weight):
# * The string runs straight from (x, y) to a ring at (xend, yend), and on past
#   the ring for `tail.length` mm, where a weight hangs. The string is the same
#   at every length: a string's pull, its tension, does not depend on its length.
# * The weight is a square whose AREA is proportional to the tension, the
#   `weight` aesthetic (parallel to `weight` = stiffness in geom_spring()), so
#   all weights in a plot are the same size, whatever the residual.
# * Sizes are in mm, computed at draw time (makeContent), as in GeomSpring: rings
#   are round and weights square at any aspect ratio, and the same in every facet.
# * A string of (near) zero length -- an observation on the line, which an LAD
#   fit always has -- has no direction and an undetermined tension: the ring
#   itself holds the line. It is drawn as a ring only, filled (`held.fill`).
# * The string, ring and weight outline use `colour`; the weight is filled with
#   `fill`, or, if `fill` is NA, with `colour` faded to `mass.alpha`.

GeomStrings <- ggplot2::ggproto("GeomStrings", ggplot2::Geom,

  required_aes = c("x", "y", "xend", "yend"),

  default_aes = ggplot2::aes(
    colour = "black",
    fill = NA,
    linewidth = 0.5,
    linetype = 1L,
    alpha = NA,
    weight = 1
  ),

  draw_key = function(data, params, size) {
    draw_key_strings(data, params, size)
  },

  # Make room for the tails and weights. They are drawn in mm, which the scales
  # can't know about when they are trained, so estimate them: assume a panel about
  # `room.mm` mm across, convert the ring + tail + weight to a fraction of the data
  # range, and extend each string's far end by that much in its direction (in
  # range-scaled units). The extended ends go into xmin/xmax/ymin/ymax, which the
  # position scales train on; the geom itself doesn't use them.
  setup_data = function(data, params) {
    room <- params$room.mm %||% 100
    if (is.null(room) || is.na(room) || room <= 0 || nrow(data) == 0) return(data)
    rx <- diff(range(c(data$x, data$xend), na.rm = TRUE)); if (!(rx > 0)) rx <- 1
    ry <- diff(range(c(data$y, data$yend), na.rm = TRUE)); if (!(ry > 0)) ry <- 1
    dx <- (data$xend - data$x) / rx
    dy <- (data$yend - data$y) / ry
    len <- sqrt(dx^2 + dy^2)
    w <- data$weight %||% 1
    extra <- ((params$ring.size %||% 2.5) / 2 + (params$tail.length %||% 2) +
                (params$mass.size %||% 2.5) * sqrt(pmax(w, 0))) / room
    f <- ifelse(len > 0, extra / len, 0)
    fx <- data$xend + f * dx * rx
    fy <- data$yend + f * dy * ry
    data$xmin <- pmin(data$x, data$xend, fx)
    data$xmax <- pmax(data$x, data$xend, fx)
    data$ymin <- pmin(data$y, data$yend, fy)
    data$ymax <- pmax(data$y, data$yend, fy)
    data
  },

  draw_panel = function(data, panel_params, coord,
                        room.mm = 100,
                        ring.size = 2.5,
                        tail.length = 2,
                        mass.size = 2.5,
                        mass.alpha = 0.35,
                        ring.fill = NA,
                        held.fill = "auto",
                        zero.tol = 0.05,
                        lineend = "butt",
                        na.rm = FALSE) {
    data <- ggplot2::remove_missing(
      data, na.rm = na.rm,
      vars = c("x", "y", "xend", "yend", "weight", "linetype", "linewidth"),
      name = "geom_strings"
    )
    if (nrow(data) == 0) return(grid::nullGrob())

    starts <- coord$transform(data, panel_params)
    ends <- data
    ends$x <- ends$xend
    ends$y <- ends$yend
    ends <- coord$transform(ends, panel_params)

    col <- ggplot2::alpha(data$colour, data$alpha)
    fill <- ifelse(is.na(data$fill), fade_colour(data$colour, mass.alpha),
                   ggplot2::alpha(data$fill, data$alpha))
    stringsGrob(
      x0 = starts$x, y0 = starts$y, x1 = ends$x, y1 = ends$y,
      weight = data$weight,
      ring.size = ring.size, tail.length = tail.length, mass.size = mass.size,
      ring.fill = ring.fill,
      held.fill = if (identical(held.fill, "auto")) col else held.fill,
      mass.fill = fill, zero.tol = zero.tol,
      gp = grid::gpar(col = col, lwd = data$linewidth * ggplot2::.pt,
                      lty = data$linetype, lineend = lineend)
    )
  }
)

# ---- grob -------------------------------------------------------------------

stringsGrob <- function(x0, y0, x1, y1, weight = 1,
                        ring.size = 2.5, tail.length = 2, mass.size = 2.5,
                        ring.fill = NA, held.fill = "black", mass.fill = "grey70",
                        zero.tol = 0.05, default.units = "npc",
                        gp = grid::gpar(), name = NULL, vp = NULL) {
  as_unit <- function(v) if (grid::is.unit(v)) v else grid::unit(v, default.units)
  k <- length(x0)
  grid::gTree(
    x0 = as_unit(x0), y0 = as_unit(y0), x1 = as_unit(x1), y1 = as_unit(y1),
    weight = rep_len(weight, k),
    ring.size = ring.size, tail.length = tail.length, mass.size = mass.size,
    ring.fill = rep_len(ring.fill, k), held.fill = rep_len(held.fill, k),
    mass.fill = rep_len(mass.fill, k), zero.tol = zero.tol,
    gp = gp, name = name, vp = vp, cl = "stringsGrob"
  )
}

makeContent.stringsGrob <- function(x) {
  x0 <- grid::convertX(x$x0, "mm", valueOnly = TRUE)
  y0 <- grid::convertY(x$y0, "mm", valueOnly = TRUE)
  x1 <- grid::convertX(x$x1, "mm", valueOnly = TRUE)
  y1 <- grid::convertY(x$y1, "mm", valueOnly = TRUE)
  k <- length(x0)
  gp <- x$gp
  col <- rep_len(gp$col %||% "black", k)
  lwd <- rep_len(gp$lwd %||% 1, k)
  lty <- rep_len(gp$lty %||% 1, k)

  len <- sqrt((x1 - x0)^2 + (y1 - y0)^2)
  held <- len < x$zero.tol
  live <- !held & is.finite(len)
  r <- x$ring.size / 2

  children <- list()
  if (any(live)) {
    i <- which(live)
    ux <- (x1[i] - x0[i]) / len[i]; uy <- (y1[i] - y0[i]) / len[i]
    px <- -uy; py <- ux
    # the string, through the ring and on to the weight
    tx <- x1[i] + ux * (r + x$tail.length)
    ty <- y1[i] + uy * (r + x$tail.length)
    children$string <- grid::segmentsGrob(
      x0[i], y0[i], tx, ty, default.units = "mm",
      gp = grid::gpar(col = col[i], lwd = lwd[i], lty = lty[i],
                      lineend = gp$lineend %||% "butt"))
    # the weight: a square of area proportional to the tension, hanging from
    # the end of the tail, with its sides along and across the string
    s <- x$mass.size * sqrt(pmax(x$weight[i], 0))
    cx <- c(0, 1, 1, 0); cy <- c(-0.5, -0.5, 0.5, 0.5)
    mx <- unlist(lapply(seq_along(i), function(j) tx[j] + s[j] * (cx * ux[j] + cy * px[j])))
    my <- unlist(lapply(seq_along(i), function(j) ty[j] + s[j] * (cx * uy[j] + cy * py[j])))
    children$mass <- grid::polygonGrob(
      mx, my, id = rep(seq_along(i), each = 4), default.units = "mm",
      gp = grid::gpar(col = col[i], fill = x$mass.fill[i], lwd = lwd[i] * 0.8))
  }
  # rings at the observations; a ring that holds the line is filled
  ok <- is.finite(x1) & is.finite(y1)
  children$ring <- grid::circleGrob(
    x1[ok], y1[ok], r = r, default.units = "mm",
    gp = grid::gpar(col = col[ok], lwd = lwd[ok],
                    fill = ifelse(held, x$held.fill, x$ring.fill)[ok]))
  x$gp <- grid::gpar()
  grid::setChildren(x, do.call(grid::gList, children))
}
registerS3method("makeContent", "stringsGrob", makeContent.stringsGrob,
                 envir = asNamespace("grid"))

# ---- legend key ---------------------------------------------------------------

draw_key_strings <- function(data, params, size) {
  stringsGrob(
    x0 = 0.05, y0 = 0.5, x1 = 0.45, y1 = 0.5,
    weight = min(data$weight %||% 1, 1.5),
    ring.size = 1.8, tail.length = 0.6, mass.size = 1.8,
    ring.fill = NA,
    mass.fill = if (is.na(data$fill %||% NA)) fade_colour(data$colour %||% "black",
                                                          params$mass.alpha %||% 0.35)
                else data$fill,
    gp = grid::gpar(col = ggplot2::alpha(data$colour %||% "black", data$alpha),
                    lwd = (data$linewidth %||% 0.5) * ggplot2::.pt,
                    lty = data$linetype %||% 1)
  )
}

# ---- layer functions ------------------------------------------------------------

geom_strings <- function(mapping = NULL, data = NULL, stat = "identity",
                         position = "identity", ...,
                         room.mm = 100, ring.size = 2.5, tail.length = 2, mass.size = 2.5,
                         mass.alpha = 0.35, ring.fill = NA, held.fill = "auto",
                         zero.tol = 0.05,
                         na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(
    data = data, mapping = mapping, stat = stat, geom = GeomStrings,
    position = position, show.legend = show.legend, inherit.aes = inherit.aes,
    params = rlang::list2(room.mm = room.mm, ring.size = ring.size, tail.length = tail.length,
                          mass.size = mass.size, mass.alpha = mass.alpha,
                          ring.fill = ring.fill, held.fill = held.fill,
                          zero.tol = zero.tol, na.rm = na.rm, ...)
  )
}

# The stat: the smooth fit, then the tension of each string. For a quantile fit
# (quantreg::rq with tau in method.args), a point above the line pulls with tau
# and one below with 1 - tau; both are scaled by 2 so that tau = 0.5 (LAD) gives
# the case weight itself. The result replaces `weight`, which the geom draws.
StatStringsFit <- ggplot2::ggproto("StatStringsFit", StatSmoothFit,
  compute_group = function(data, scales, method = NULL, formula = NULL,
                           span = 0.75, xseq = NULL, level = 0.95,
                           method.args = list(), na.rm = FALSE,
                           flipped_aes = NA) {
    fit <- compute_group_smooth_fit(data, scales, method = method, formula = formula,
                                    span = span, xseq = xseq, level = level,
                                    method.args = method.args, na.rm = na.rm,
                                    flipped_aes = flipped_aes)
    if (!is.null(fit$yend)) {
      tau <- method.args$tau %||% 0.5
      e <- fit$yend - fit$y
      w <- fit$weight %||% 1
      fit$weight <- w * 2 * ifelse(e > 0, tau, 1 - tau)
    }
    fit
  }
)

GeomStringsAccent <- accent("GeomStringsAccent", GeomStrings)

geom_residual_strings <- function(..., method = quantreg::rq, formula = y ~ x) {
  layer_smooth_fit(stat = StatStringsFit, geom = GeomStringsAccent,
                   method = method, formula = formula, ...)
}
