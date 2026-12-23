# GeomSpring: springs drawn in screen space
#
# Design (2026-11 redesign, see issues/TASKS.md section 1):
# * The endpoints are transformed by the coord in draw_panel(), but the coils
#   themselves are computed at draw time, in mm, by makeContent.springGrob().
#   This makes the coils round regardless of the x/y scales, identical across
#   facet panels and groups, and correct after the device is resized.
# * `diameter` is in mm (like `linewidth`), and `coils` is the number of turns.
#   With a fixed number of coils, a longer spring looks more stretched -- the
#   visual analog of Hooke's law -- with no tuning needed.
# * `weight` is the spring constant (stiffness). As in a real spring, whose
#   stiffness is inversely proportional to its number of coils, a stiffer spring
#   has fewer coils (coils / weight, at least 1), and it is drawn thicker
#   (linewidth * sqrt(weight)). So short, stiff springs stay readable.
# * `shape` (a layer parameter) chooses how a spring is drawn: "zigzag" (default),
#   "coil" or "wave". Zigzag and wave have the same form at every length, so
#   only their spacing shows the stretch.

#' @name ggSpring
#'
#' @title ggSprings extensions to ggplot2
#'
#' @description
#' `GeomSpring` is the ggproto class behind [geom_spring()]. It is
#' used for extending ggplot2 and is not intended to be used directly.
#' `StatSmoothFit` is the ggproto class behind [stat_smooth_fit()] and the
#' other residual layers.
#'
#' @return These are ggproto objects, not functions, so they do not return a
#'   value themselves. `GeomSpring` is an object of class
#'   `c("GeomSpring", "Geom", "ggproto", "gg")`, which tells ggplot2 how to draw
#'   each row of the layer data as a spring. `StatSmoothFit` is an object of class
#'   `c("StatSmoothFit", "StatSmooth", "Stat", "ggproto", "gg")`, which tells
#'   ggplot2 how to compute the fitted value of a smoother for each observation.
#'   They are used as the `geom` or `stat` of a layer.
#'
#' @format NULL
#' @usage NULL
#' @importFrom rlang `%||%`
#' @rdname Spring_protos
#' @export
GeomSpring <- ggplot2::ggproto("GeomSpring", ggplot2::Geom,

  required_aes = c("x", "y", "xend", "yend"),

  default_aes = ggplot2::aes(
    colour = "black",
    linewidth = 0.5,
    linetype = 1L,
    alpha = NA,
    diameter = 3,
    coils = 10,
    weight = 1
  ),

  draw_key = function(data, params, size) {
    draw_key_spring(data, params, size)
  },

  draw_panel = function(data, panel_params, coord,
                        shape = "zigzag",
                        n = 50,
                        arrow = NULL,
                        lineend = "butt",
                        linejoin = "round",
                        linemitre = 10,
                        na.rm = FALSE) {

    data <- ggplot2::remove_missing(
      data, na.rm = na.rm,
      vars = c("x", "y", "xend", "yend", "diameter", "coils", "weight",
               "linetype", "linewidth"),
      name = "geom_spring"
    )
    if (nrow(data) == 0) return(grid::nullGrob())

    # transform both ends to npc
    starts <- coord$transform(data, panel_params)
    ends <- data
    ends$x <- ends$xend
    ends$y <- ends$yend
    ends <- coord$transform(ends, panel_params)

    springGrob(
      x0 = starts$x, y0 = starts$y,
      x1 = ends$x, y1 = ends$y,
      diameter = data$diameter,
      coils = spring_coils(data$coils, data$weight),
      shape = shape,
      n = n,
      default.units = "npc",
      arrow = arrow,
      gp = grid::gpar(
        col = ggplot2::alpha(data$colour, data$alpha),
        lwd = data$linewidth * sqrt(data$weight) * ggplot2::.pt,
        lty = data$linetype,
        lineend = lineend,
        linejoin = linejoin,
        linemitre = linemitre
      )
    )
  }
)

# ---- grob ---------------------------------------------------------------

#' Spring grob
#'
#' Create a grid grob that draws springs between pairs of points. The coils
#' are computed at drawing time, in absolute units, so they remain round
#' whatever the aspect ratio of the viewport.
#'
#' @param x0,y0,x1,y1 Start and end coordinates (numeric or units).
#' @param diameter Diameter of each spring, in mm.
#' @param coils Number of coils (turns) in each spring.
#' @param shape One of `"zigzag"`, `"coil"` or `"wave"`.
#' @param n Number of points used to draw each coil.
#' @param default.units Units for `x0`, `y0`, `x1`, `y1` when they are numeric.
#' @param arrow An optional [grid::arrow()].
#' @param gp A [grid::gpar()] object; vectors of length > 1 apply per spring.
#' @param name,vp Passed to [grid::gTree()].
#'
#' @return A grob of class `springGrob`.
#' @keywords internal
#' @noRd
springGrob <- function(x0, y0, x1, y1, diameter = 3, coils = 10,
                       shape = "zigzag", n = 50,
                       default.units = "npc", arrow = NULL,
                       gp = grid::gpar(), name = NULL, vp = NULL) {
  as_unit <- function(v) if (grid::is.unit(v)) v else grid::unit(v, default.units)
  k <- length(x0)
  grid::gTree(
    x0 = as_unit(x0), y0 = as_unit(y0), x1 = as_unit(x1), y1 = as_unit(y1),
    diameter = rep_len(diameter, k), coils = rep_len(coils, k),
    shape = shape, n = n,
    arrow = arrow, gp = gp, name = name, vp = vp, cl = "springGrob"
  )
}

#' @exportS3Method grid::makeContent
makeContent.springGrob <- function(x) {
  to_mm_x <- function(u) grid::convertX(u, "mm", valueOnly = TRUE)
  to_mm_y <- function(u) grid::convertY(u, "mm", valueOnly = TRUE)
  x0 <- to_mm_x(x$x0); y0 <- to_mm_y(x$y0)
  x1 <- to_mm_x(x$x1); y1 <- to_mm_y(x$y1)

  paths <- lapply(seq_along(x0), function(i) {
    spring_path(x0[i], y0[i], x1[i], y1[i],
                diameter = x$diameter[i], coils = x$coils[i],
                shape = x$shape, n = x$n)
  })
  len <- vapply(paths, function(p) if (is.null(p)) 0L else nrow(p), integer(1))
  keep <- len > 0
  if (!any(keep)) return(grid::setChildren(x, grid::gList()))

  # per-spring graphical parameters, dropping zero-length springs
  gp <- x$gp
  gp <- lapply(unclass(gp), function(v) {
    if (length(v) == length(x0)) v[keep] else v
  })
  class(gp) <- "gpar"

  coords <- do.call(rbind, paths[keep])
  line <- grid::polylineGrob(
    x = coords$x, y = coords$y,
    id.lengths = len[keep],
    default.units = "mm",
    arrow = x$arrow,
    gp = gp
  )
  x$gp <- grid::gpar()
  grid::setChildren(x, grid::gList(line))
}

# ---- geometry -------------------------------------------------------------

# Path of a single spring from (x0, y0) to (x1, y1), in whatever (isotropic)
# units the coordinates are given. The spring has `coils` turns of width
# `diameter`; the first and last half-coil taper so the spring starts and ends
# exactly at its endpoints. Shapes:
# * "zigzag": the textbook spring, straight segments between the turning points.
# * "wave":   a coil seen exactly from the side, a sine wave.
# * "coil":   a compressed coil is a circle rolled along the axis; a stretched
#             one becomes a wave of the same width.
# Zigzag and wave have the same form at every length; only the spacing changes.
# Returns NULL for a zero-length (or non-finite) spring.
spring_path <- function(x0, y0, x1, y1, diameter = 1, coils = 10, n = 50,
                        shape = c("zigzag", "coil", "wave")) {
  shape <- match.arg(shape)
  dx <- x1 - x0
  dy <- y1 - y0
  len <- sqrt(dx^2 + dy^2)
  if (!is.finite(len) || len <= 0 || !is.finite(coils) || coils <= 0) {
    return(NULL)
  }
  ux <- dx / len; uy <- dy / len     # unit vector along the spring
  px <- -uy;      py <- ux           # unit vector perpendicular to it

  # a zigzag needs only its turning points (4 per coil); curves need n per coil
  per_coil <- if (shape == "zigzag") 4 else n
  npts <- max(2L, as.integer(ceiling(per_coil * coils))) + 1L
  t <- seq(0, 1, length.out = npts)
  theta <- 2 * pi * coils * t
  r <- diameter / 2
  env <- pmin(1, 2 * coils * t, 2 * coils * (1 - t))

  wiggle <- switch(shape,
    zigzag = 2 / pi * asin(sin(theta)),   # triangle wave in [-1, 1]
    sin(theta)
  )
  perp <- env * r * wiggle
  along <- t * len

  if (shape == "coil") {
    # How much the coil loops back on itself. A compressed spring (pitch at
    # most pi * diameter / 2) is drawn with full circular loops; a stretched
    # spring (pitch at least pi * diameter / 1.4) as a sine wave. In between,
    # blend smoothly; the narrow ramp keeps the transition free of cusps.
    pitch <- len / coils
    loopiness <- pi * diameter / pitch
    s <- min(1, max(0, (loopiness - 1.4) / 0.6))
    s <- s * s * (3 - 2 * s)
    along <- along + env * s * r * (cos(theta) - 1)
  }

  data.frame(
    x = x0 + along * ux + perp * px,
    y = y0 + along * uy + perp * py
  )
}

# Number of coils drawn for a spring of the given stiffness: a stiffer spring
# has fewer coils (a spring's stiffness is inversely proportional to its number
# of coils), but always at least one.
spring_coils <- function(coils, weight = 1) {
  pmax(1, coils / weight)
}

# ---- legend key -----------------------------------------------------------

#' Legend key for springs
#'
#' Draws a short horizontal spring as the legend key for [geom_spring()].
#'
#' @param data,params,size See [ggplot2::draw_key_path()].
#' @return A grid graphical object (grob) of class `springGrob`: a short
#'   horizontal spring, which ggplot2 draws as the key for one entry in the legend.
#' @export
#' @examples
#' library(ggplot2)
#' df <- data.frame(x = 1:3, y = 1, xend = 1:3, yend = 2:4, g = c("a", "b", "c"))
#' ggplot(df, aes(x, y, xend = xend, yend = yend, colour = g)) +
#'   geom_spring(key_glyph = draw_key_spring)
draw_key_spring <- function(data, params, size) {
  springGrob(
    x0 = 0.1, y0 = 0.5, x1 = 0.9, y1 = 0.5,
    diameter = min(data$diameter %||% 3, 3),
    coils = spring_coils(4, data$weight %||% 1), n = 20,
    shape = params$shape %||% "zigzag",
    gp = grid::gpar(
      col = ggplot2::alpha(data$colour %||% "black", data$alpha),
      lwd = (data$linewidth %||% 0.5) * sqrt(data$weight %||% 1) * ggplot2::.pt,
      lty = data$linetype %||% 1,
      lineend = params$lineend %||% "butt"
    )
  )
}
