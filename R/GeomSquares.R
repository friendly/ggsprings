# GeomSquares: squares on residuals, for least squares
#
# Design (plan in dev/geom-squares.md; after an X post by @matheorems, a regression
# line fitted by gradient descent with a square drawn on each residual):
# * A square is built on the segment from (x, y) to (xend, yend) -- for a
#   residual, from the fitted point to the observation -- on one side of it.
#   Its area is the squared length of the segment: for residuals, e_i^2, the
#   contribution of observation i to the least squares criterion. The total area
#   is the residual sum of squares.
# * Sizes are computed at draw time in mm (makeContent), as for springs and
#   strings: the side of each square on screen equals the drawn length of its
#   segment, so squares are square at any aspect ratio. Within a panel, all
#   residuals share one y scale, so their areas compare correctly; across panels
#   with free y scales they do not (documented in geom_squares()).
# * `side`: "right" or "left" of the segment as seen on the screen (for a
#   vertical residual, towards larger or smaller x; for a horizontal one, "right"
#   is up), "alternate" between them, or "inward" (default): the side facing the
#   middle of the panel, so that squares rarely run off its edge.
# * Squares are drawn largest first, so small ones stay visible on top.
# * The outline uses `colour`; the square is filled with `fill`, or, if `fill`
#   is NA, with `colour`. Squares overlap a lot, so the fill, given or not, is
#   faded to `fill.alpha` (quite transparent, 0.12), unless the `alpha`
#   aesthetic is set, which then applies to the outline and the fill.
# * `weight` (case weights, for weighted least squares): the contribution is
#   w * e^2, drawn as a rectangle with the residual |e| as one side and w * |e|
#   as the other; w = 1 gives the square.

#' @rdname Spring_protos
#' @format NULL
#' @usage NULL
#' @export
GeomSquares <- ggplot2::ggproto("GeomSquares", ggplot2::Geom,

  required_aes = c("x", "y", "xend", "yend"),

  default_aes = ggplot2::aes(
    colour = "black",
    fill = NA,
    linewidth = 0.4,
    linetype = 1L,
    alpha = NA,
    weight = 1
  ),

  draw_key = function(data, params, size) {
    draw_key_squares(data, params, size)
  },

  draw_panel = function(data, panel_params, coord, side = "inward",
                        fill.alpha = 0.12, na.rm = FALSE) {
    data <- ggplot2::remove_missing(
      data, na.rm = na.rm,
      vars = c("x", "y", "xend", "yend", "weight", "linetype", "linewidth"),
      name = "geom_squares"
    )
    if (nrow(data) == 0) return(grid::nullGrob())
    side <- rlang::arg_match0(side, c("inward", "right", "left", "alternate"))

    starts <- coord$transform(data, panel_params)
    ends <- data
    ends$x <- ends$xend
    ends$y <- ends$yend
    ends <- coord$transform(ends, panel_params)

    col <- ggplot2::alpha(data$colour, data$alpha)
    fill <- square_fill(data$colour, data$fill, data$alpha, fill.alpha)
    sgn <- switch(side, inward = 0, right = 1, left = -1,
                  alternate = ifelse(seq_len(nrow(data)) %% 2 == 1, 1, -1))
    squaresGrob(starts$x, starts$y, ends$x, ends$y, side = sgn, weight = data$weight,
                gp = grid::gpar(col = col, fill = fill, lwd = data$linewidth * ggplot2::.pt,
                                lty = data$linetype))
  }
)

# The fill of each square: `fill`, or `colour` where `fill` is NA; faded to
# `fill.alpha`, unless the `alpha` aesthetic is set.
square_fill <- function(colour, fill, alpha, fill.alpha) {
  k <- max(length(colour), length(fill), length(alpha))
  base <- rep_len(fill, k)
  colour <- rep_len(colour, k)
  base[is.na(base)] <- colour[is.na(base)]
  alpha <- rep_len(alpha, k)
  out <- fade_colour(base, fill.alpha)
  set <- !is.na(alpha)
  if (any(set)) out[set] <- ggplot2::alpha(base[set], alpha[set])
  out
}

# ---- grob -------------------------------------------------------------------

#' Squares as a grid grob
#'
#' Sizes are computed at draw time by `makeContent()`, in mm, so the squares are
#' square at any aspect ratio, and after the device is resized.
#'
#' @param x0,y0,x1,y1 Start (fitted point) and end (observation) coordinates.
#' @param side Per segment: `1` (right), `-1` (left) or `0` (inward, the side
#'   facing the middle of the viewport).
#' @param weight Per segment: the side across the segment is `weight` times
#'   its length.
#' @param default.units Units for `x0`, `y0`, `x1`, `y1` when they are numeric.
#' @param gp A [grid::gpar()] object; vectors of length > 1 apply per square.
#' @param name,vp Passed to [grid::gTree()].
#' @return A grob of class `squaresGrob`.
#' @keywords internal
#' @noRd
squaresGrob <- function(x0, y0, x1, y1, side = 0, weight = 1, default.units = "npc",
                        gp = grid::gpar(), name = NULL, vp = NULL) {
  as_unit <- function(v) if (grid::is.unit(v)) v else grid::unit(v, default.units)
  k <- length(x0)
  grid::gTree(x0 = as_unit(x0), y0 = as_unit(y0), x1 = as_unit(x1), y1 = as_unit(y1),
              side = rep_len(side, k), weight = rep_len(weight, k),
              gp = gp, name = name, vp = vp, cl = "squaresGrob")
}

#' @exportS3Method grid::makeContent
makeContent.squaresGrob <- function(x) {
  x0 <- grid::convertX(x$x0, "mm", valueOnly = TRUE)
  y0 <- grid::convertY(x$y0, "mm", valueOnly = TRUE)
  x1 <- grid::convertX(x$x1, "mm", valueOnly = TRUE)
  y1 <- grid::convertY(x$y1, "mm", valueOnly = TRUE)
  k <- length(x0)
  dx <- x1 - x0
  dy <- y1 - y0
  len <- sqrt(dx^2 + dy^2)
  w <- pmax(x$weight, 0)
  ok <- is.finite(len) & len > 0 & is.finite(w) & w > 0
  if (!any(ok)) return(grid::setChildren(x, grid::gList()))

  # largest area first, so that small squares are drawn on top
  i <- which(ok)
  i <- i[order(-(w[i] * len[i]^2))]

  # unit normal to each segment, pointing right (+x) for side = 1 and left for
  # side = -1; for a horizontal segment, "right" is taken as up
  nx <- -dy[i] / len[i]
  ny <- dx[i] / len[i]
  flip <- ifelse(abs(nx) > 1e-9, sign(nx), sign(ny)) < 0
  nx[flip] <- -nx[flip]
  ny[flip] <- -ny[flip]
  s <- x$side[i]
  # inward (side = 0): the side facing the middle of the viewport (the panel)
  inward <- s == 0
  if (any(inward)) {
    cx <- grid::convertX(grid::unit(0.5, "npc"), "mm", valueOnly = TRUE)
    cy <- grid::convertY(grid::unit(0.5, "npc"), "mm", valueOnly = TRUE)
    mx <- (x0[i] + x1[i]) / 2
    my <- (y0[i] + y1[i]) / 2
    toward <- nx * (cx - mx) + ny * (cy - my)
    s[inward] <- ifelse(toward[inward] < 0, -1, 1)
  }
  nx <- nx * s
  ny <- ny * s

  a <- w[i] * len[i]                       # the other side: w * |e|
  px <- c(rbind(x0[i], x1[i], x1[i] + a * nx, x0[i] + a * nx))
  py <- c(rbind(y0[i], y1[i], y1[i] + a * ny, y0[i] + a * ny))
  gp <- x$gp
  pick <- function(v, d) rep_len(v %||% d, k)[i]
  sq <- grid::polygonGrob(
    px, py, id = rep(seq_along(i), each = 4), default.units = "mm", name = "square",
    gp = grid::gpar(col = pick(gp$col, "black"), fill = pick(gp$fill, NA),
                    lwd = pick(gp$lwd, 1), lty = pick(gp$lty, 1)))
  x$gp <- grid::gpar()
  grid::setChildren(x, grid::gList(sq))
}

# ---- legend key ---------------------------------------------------------------

#' Legend key for squares
#'
#' Draws a small square, outlined in `color` and filled with `fill` (or
#' `color`), faded as in the squares, as the legend key for [geom_squares()] and
#' [geom_residual_squares()].
#'
#' @param data,params,size See [ggplot2::draw_key_rect()].
#' @return A grid graphical object (grob) of class `rect`: a small
#'   square, which ggplot2 draws as the key for one entry in the legend.
#' @export
#' @examples
#' library(ggplot2)
#' df <- data.frame(x = 1:3, y = 0, xend = 1:3, yend = c(1, 2, 1.5), g = c("a", "b", "c"))
#' ggplot(df, aes(x, y, xend = xend, yend = yend, color = g)) +
#'   geom_squares(key_glyph = draw_key_squares)
draw_key_squares <- function(data, params, size) {
  colour <- data$colour %||% "black"
  # a little stronger than the squares (at least 0.25), so the key is visible
  fill <- square_fill(colour, data$fill %||% NA, data$alpha %||% NA,
                      max(params$fill.alpha %||% 0.12, 0.25))
  grid::rectGrob(
    width = grid::unit(0.7, "snpc"), height = grid::unit(0.7, "snpc"),
    gp = grid::gpar(col = ggplot2::alpha(colour, data$alpha), fill = fill,
                    lwd = (data$linewidth %||% 0.4) * ggplot2::.pt,
                    lty = data$linetype %||% 1)
  )
}
