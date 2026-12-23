# GeomStrings: strings and hanging weights, for least absolute deviations
#
# Design (plan in issues/geom-strings.md; after the LAD vignette's mechanism: a
# string from the fitted point, through a ring at the observation, over a pulley
# to a hanging weight):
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
#   The ring is the point marker; no geom_point() is needed under it.
# * The string, ring and weight outline use `color`; the weight is filled with
#   `fill`, or, if `fill` is NA, with `color` faded to `mass.alpha`.
# * setup_data() makes room for the tails and weights, which the scales can't
#   see (the `room.mm` heuristic).

#' @rdname Spring_protos
#' @format NULL
#' @usage NULL
#' @export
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
    if (length(room) != 1 || is.na(room) || room <= 0 || nrow(data) == 0) return(data)
    rx <- diff(range(c(data$x, data$xend), na.rm = TRUE)); if (!isTRUE(rx > 0)) rx <- 1
    ry <- diff(range(c(data$y, data$yend), na.rm = TRUE)); if (!isTRUE(ry > 0)) ry <- 1
    dx <- (data$xend - data$x) / rx
    dy <- (data$yend - data$y) / ry
    len <- sqrt(dx^2 + dy^2)
    w <- data$weight %||% 1
    extra <- ((params$ring.size %||% 2.5) / 2 + (params$tail.length %||% 2) +
                (params$mass.size %||% 2.5) * sqrt(pmax(w, 0))) / room
    f <- ifelse(is.finite(len) & len > 0, extra / len, 0)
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

#' Strings as a grid grob
#'
#' The string, ring and weight sizes are in mm and are computed at draw time
#' by `makeContent()`, so they are correct after the device is resized.
#'
#' @param x0,y0,x1,y1 Start (fitted point) and end (observation) coordinates.
#' @param weight Tension of each string: the weight's area is proportional to it.
#' @param ring.size,tail.length,mass.size,ring.fill,held.fill,zero.tol See [geom_strings()].
#' @param mass.fill Fill color of each weight.
#' @param default.units Units for `x0`, `y0`, `x1`, `y1` when they are numeric.
#' @param gp A [grid::gpar()] object; vectors of length > 1 apply per string.
#' @param name,vp Passed to [grid::gTree()].
#' @return A grob of class `stringsGrob`.
#' @keywords internal
#' @noRd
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

#' @exportS3Method grid::makeContent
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
      x0[i], y0[i], tx, ty, default.units = "mm", name = "string",
      gp = grid::gpar(col = col[i], lwd = lwd[i], lty = lty[i],
                      lineend = gp$lineend %||% "butt"))
    # the weight: a square of area proportional to the tension, hanging from
    # the end of the tail, with its sides along and across the string
    s <- x$mass.size * sqrt(pmax(x$weight[i], 0))
    cx <- c(0, 1, 1, 0); cy <- c(-0.5, -0.5, 0.5, 0.5)
    mx <- unlist(lapply(seq_along(i), function(j) tx[j] + s[j] * (cx * ux[j] + cy * px[j])))
    my <- unlist(lapply(seq_along(i), function(j) ty[j] + s[j] * (cx * uy[j] + cy * py[j])))
    children$mass <- grid::polygonGrob(
      mx, my, id = rep(seq_along(i), each = 4), default.units = "mm", name = "mass",
      gp = grid::gpar(col = col[i], fill = x$mass.fill[i], lwd = lwd[i] * 0.8))
  }
  # rings at the observations; a ring that holds the line is filled
  ok <- is.finite(x1) & is.finite(y1)
  if (any(ok)) {
    children$ring <- grid::circleGrob(
      x1[ok], y1[ok], r = r, default.units = "mm", name = "ring",
      gp = grid::gpar(col = col[ok], lwd = lwd[ok],
                      fill = ifelse(held, x$held.fill, x$ring.fill)[ok]))
  }
  x$gp <- grid::gpar()
  grid::setChildren(x, do.call(grid::gList, children))
}

# ---- legend key ---------------------------------------------------------------

#' Legend key for strings
#'
#' Draws a short horizontal string, with its ring and weight, as the legend key
#' for [geom_strings()] and [geom_residual_strings()].
#'
#' @param data,params,size See [ggplot2::draw_key_path()].
#' @return A grid graphical object (grob) of class `stringsGrob`: a short
#'   string with its ring and weight, which ggplot2 draws as the key for one
#'   entry in the legend.
#' @export
#' @examples
#' library(ggplot2)
#' df <- data.frame(x = 0, y = 1:3, xend = c(2, 3, 4), yend = 1:3, g = c("a", "b", "c"))
#' ggplot(df, aes(x, y, xend = xend, yend = yend, color = g)) +
#'   geom_strings(key_glyph = draw_key_strings)
draw_key_strings <- function(data, params, size) {
  colour <- data$colour %||% "black"
  stringsGrob(
    x0 = 0.05, y0 = 0.5, x1 = 0.45, y1 = 0.5,
    weight = min(data$weight %||% 1, 1.5),
    ring.size = 1.8, tail.length = 0.6, mass.size = 1.8,
    ring.fill = NA,
    mass.fill = if (is.na(data$fill %||% NA)) fade_colour(colour, params$mass.alpha %||% 0.35)
                else data$fill,
    gp = grid::gpar(col = ggplot2::alpha(colour, data$alpha),
                    lwd = (data$linewidth %||% 0.5) * ggplot2::.pt,
                    lty = data$linetype %||% 1)
  )
}
