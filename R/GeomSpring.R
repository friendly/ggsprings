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
#   has fewer coils (coils / weight, at least 1 and at most 5 * coils), and it
#   is drawn thicker
#   (linewidth * sqrt(weight)). So short, stiff springs stay readable.
# * `shape` (a layer parameter) chooses how a spring is drawn: "zigzag" (default),
#   "coil", "wave" or "helix". Zigzag and wave have the same form at every length, so
#   only their spacing shows the stretch.
# * `outline.colour` draws a wider line under each spring; springs are drawn
#   one at a time (outline, then wire), so an outline cuts through the springs
#   drawn before it. A helix is split into back runs (faded) and front runs.

#' @name ggSpring
#'
#' @title ggSprings extensions to ggplot2
#'
#' @description
#' `GeomSpring`, `GeomStrings` and `GeomSquares` are the ggproto classes behind
#' [geom_spring()], [geom_strings()] and [geom_squares()]. `StatSmoothFit` is the
#' ggproto class behind [stat_smooth_fit()] and the residual layers, and
#' `StatStringsFit` the one behind [geom_residual_strings()]. They are used for
#' extending ggplot2 and are not intended to be used directly.
#'
#' @return These are ggproto objects, not functions, so they do not return a
#'   value themselves. They are used as the `geom` or `stat` of a layer:
#'   - `GeomSpring`, `GeomStrings` and `GeomSquares` are objects of class
#'     `"Geom"` (and `"ggproto"`), which tell ggplot2 how to draw each row of the
#'     layer data as a spring, a string with a hanging weight, or a square.
#'   - `StatSmoothFit` is an object of class `"Stat"` (and `"ggproto"`), which
#'     tells ggplot2 how to compute the fitted value of a smoother for each
#'     observation. `StatStringsFit` inherits from it, and also computes the
#'     tension of each string.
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
                        outline.colour = NA,
                        outline.linewidth = 0.3,
                        back.alpha = 0.5,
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
      outline.colour = outline.colour,
      outline.linewidth = outline.linewidth,
      back.alpha = back.alpha,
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
#' @param shape One of `"zigzag"`, `"coil"`, `"wave"` or `"helix"`.
#' @param n Number of points used to draw each coil.
#' @param outline.colour,outline.linewidth,back.alpha See [geom_spring()].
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
                       outline.colour = NA, outline.linewidth = 0.3,
                       back.alpha = 0.5,
                       default.units = "npc", arrow = NULL,
                       gp = grid::gpar(), name = NULL, vp = NULL) {
  as_unit <- function(v) if (grid::is.unit(v)) v else grid::unit(v, default.units)
  k <- length(x0)
  grid::gTree(
    x0 = as_unit(x0), y0 = as_unit(y0), x1 = as_unit(x1), y1 = as_unit(y1),
    diameter = rep_len(diameter, k), coils = rep_len(coils, k),
    shape = shape, n = n,
    outline.colour = outline.colour, outline.linewidth = outline.linewidth,
    back.alpha = back.alpha,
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
  k <- sum(keep)
  gp <- subset_gp(x$gp, keep, length(x0))
  paths <- paths[keep]
  outline <- has_outline(x$outline.colour)
  helix <- x$shape == "helix"

  # The springs are drawn one after another, each as a sequence of pieces:
  #   outline: a wider line in the outline color under the whole spring, so a
  #            spring cuts through the springs drawn before it;
  #   back:    (helix) the runs of wire behind the axis, faded;
  #   halo:    (helix, with an outline) a thin outline under each front run,
  #            so the front of the wire visibly crosses over its back;
  #   wire:    the spring itself (for a helix, the runs in front of the axis).
  # All pieces go in a single polyline, one id per piece, in drawing order.
  pieces <- vector("list", k)
  for (i in seq_len(k)) {
    p <- paths[[i]]
    pp <- list()
    if (outline) pp <- c(pp, list(piece(p$x, p$y, "outline", i)))
    if (helix) {
      runs <- helix_runs(p)
      back <- runs[!vapply(runs, `[[`, logical(1), "front")]
      front <- runs[vapply(runs, `[[`, logical(1), "front")]
      pp <- c(pp, lapply(back, function(r) piece(r$x, r$y, "back", i)))
      if (outline) pp <- c(pp, lapply(front, function(r) piece(r$x, r$y, "halo", i)))
      pp <- c(pp, lapply(front, function(r) piece(r$x, r$y, "wire", i)))
    } else {
      pp <- c(pp, list(piece(p$x, p$y, "wire", i)))
    }
    pieces[[i]] <- pp
  }
  pieces <- unlist(pieces, recursive = FALSE)
  kind <- vapply(pieces, `[[`, character(1), "kind")
  spring <- vapply(pieces, `[[`, integer(1), "spring")
  npts <- vapply(pieces, function(p) length(p$x), integer(1))

  # graphical parameters per piece
  pgp <- subset_gp(gp, spring, k)
  col <- rep_len(pgp$col %||% "black", length(pieces))
  lwd <- rep_len(pgp$lwd %||% 1, length(pieces))
  lty <- rep_len(pgp$lty %||% 1, length(pieces))
  wider <- 2 * x$outline.linewidth * ggplot2::.pt
  is_out <- kind == "outline"
  col[is_out] <- rep_len(x$outline.colour, k)[spring[is_out]]
  lwd[is_out] <- lwd[is_out] + wider
  lty[is_out] <- 1
  is_halo <- kind == "halo"
  col[is_halo] <- rep_len(x$outline.colour, k)[spring[is_halo]]
  lwd[is_halo] <- lwd[is_halo] + wider / 2
  lty[is_halo] <- 1
  is_back <- kind == "back"
  col[is_back] <- fade_colour(col[is_back], x$back.alpha)
  pgp$col <- col
  pgp$lwd <- lwd
  pgp$lty <- lty

  children <- list(grid::polylineGrob(
    x = unlist(lapply(pieces, `[[`, "x")),
    y = unlist(lapply(pieces, `[[`, "y")),
    id = rep(seq_along(pieces), npts),
    default.units = "mm", gp = pgp, name = "spring"
  ))

  # arrow heads, on the last segment of each spring
  if (!is.null(x$arrow)) {
    last <- lapply(paths, function(p) p[nrow(p) - 1:0, ])
    children[[2]] <- grid::polylineGrob(
      x = unlist(lapply(last, `[[`, "x")),
      y = unlist(lapply(last, `[[`, "y")),
      id.lengths = rep(2L, k),
      default.units = "mm", arrow = x$arrow, gp = gp, name = "arrow"
    )
  }
  x$gp <- grid::gpar()
  grid::setChildren(x, do.call(grid::gList, children))
}

piece <- function(x, y, kind, spring) {
  list(x = x, y = y, kind = kind, spring = spring)
}

# Keep the per-spring elements of a gpar (those of length `k`) at index `i`.
subset_gp <- function(gp, i, k) {
  gp <- lapply(unclass(gp), function(v) if (length(v) == k) v[i] else v)
  class(gp) <- "gpar"
  gp
}

has_outline <- function(colour) {
  !is.null(colour) && length(colour) > 0 && !all(is.na(colour))
}

# Multiply the alpha channel of colors by `f`.
fade_colour <- function(col, f) {
  rgba <- grDevices::col2rgb(col, alpha = TRUE)
  grDevices::rgb(rgba[1, ], rgba[2, ], rgba[3, ], rgba[4, ] * f,
                 maxColorValue = 255)
}

# Split the path of a helix into runs of segments on the same side (front or
# back) of its axis. A segment is in front when the mean depth of its ends is
# positive. Consecutive runs share their end point, so the wire is continuous.
# Returns a list of runs, each list(x, y, front).
helix_runs <- function(p) {
  m <- nrow(p)
  seg_front <- (p$depth[-1] + p$depth[-m]) / 2 > 0
  r <- rle(seg_front)
  ends <- cumsum(r$lengths)             # last segment of each run
  starts <- ends - r$lengths + 1
  lapply(seq_along(ends), function(j) {
    idx <- starts[j]:(ends[j] + 1)      # segment s joins points s and s + 1
    list(x = p$x[idx], y = p$y[idx], front = r$values[j])
  })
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
# * "helix":  a 3D helix seen a little off its side; `depth` (cos theta) says
#             whether the wire is in front of (> 0) or behind the axis.
# Zigzag and wave have the same form at every length; only the spacing changes.
# Returns NULL for a zero-length (or non-finite) spring.
spring_path <- function(x0, y0, x1, y1, diameter = 1, coils = 10, n = 50,
                        shape = c("zigzag", "coil", "wave", "helix"),
                        tilt = 0.5) {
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

  # depth: how far the wire is in front of (> 0) or behind (< 0) the axis
  depth <- 0
  if (shape == "helix") {
    # a helix seen a little off its side: each turn projects to an ellipse,
    # leaning forward in front of the axis and back behind it
    depth <- cos(theta)
    along <- along + env * tilt * r * depth
  }

  data.frame(
    x = x0 + along * ux + perp * px,
    y = y0 + along * uy + perp * py,
    depth = depth
  )
}

# Number of coils drawn for a spring of the given stiffness: a stiffer spring
# has fewer coils (a spring's stiffness is inversely proportional to its number
# of coils), but always at least one. A very weak spring would have a huge
# number of coils, drawn as a solid smudge (and a spring of weight 0, an
# infinite number), so the number is capped at 5 times `coils`: every weight
# below 0.2 gets the same coils.
spring_coils <- function(coils, weight = 1) {
  pmin(pmax(1, coils / weight), 5 * coils)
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
#' ggplot(df, aes(x, y, xend = xend, yend = yend, color = g)) +
#'   geom_spring(key_glyph = draw_key_spring)
draw_key_spring <- function(data, params, size) {
  springGrob(
    x0 = 0.1, y0 = 0.5, x1 = 0.9, y1 = 0.5,
    diameter = min(data$diameter %||% 3, 3),
    coils = spring_coils(4, data$weight %||% 1), n = 20,
    shape = params$shape %||% "zigzag",
    outline.colour = params$outline.colour %||% NA,
    outline.linewidth = params$outline.linewidth %||% 0.3,
    back.alpha = params$back.alpha %||% 0.5,
    gp = grid::gpar(
      col = ggplot2::alpha(data$colour %||% "black", data$alpha),
      lwd = (data$linewidth %||% 0.5) * sqrt(data$weight %||% 1) * ggplot2::.pt,
      lty = data$linetype %||% 1,
      lineend = params$lineend %||% "butt"
    )
  )
}
