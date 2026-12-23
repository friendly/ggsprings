#' Strings with hanging weights, for least absolute deviations
#'
#' `geom_strings()` connects a start point (`x`, `y`) to an end point (`xend`,
#' `yend`) with a string. The string runs through a ring at the end point and
#' on for a short tail, where a weight hangs. `geom_residual_strings()` draws
#' the residuals from a fitted line as strings: by default a least absolute
#' deviations (LAD, \eqn{L_1}{L1}) fit, the median regression line from
#' [quantreg::rq()].
#'
#' Strings are the \eqn{L_1}{L1} counterpart of springs. A spring pulls in
#' proportion to how far it is stretched, so a fit held by springs minimizes the
#' sum of squared residuals: least squares ([geom_residual_springs()]). A string
#' pulled by a hanging weight pulls with the same force, its tension, at every
#' length. A fit held by strings therefore minimizes the sum of the absolute
#' residuals, each multiplied by its tension. So every string is drawn the same,
#' whatever its length, and the weight at its end shows its tension: the
#' **area** of each weight is proportional to the `weight` aesthetic.
#'
#' A string of (nearly) zero length has no direction, and its tension is not
#' determined: an observation on the line can pull with any force up to its
#' weight, and it holds the line in place. An LAD line always passes through
#' (at least) two of the observations. These are drawn as a filled ring only,
#' with no string or weight. The rings serve as the point markers, so there is
#' no need for [ggplot2::geom_point()] under them.
#'
#' Sizes (`ring.size`, `tail.length`, `mass.size`) are in mm and are computed
#' when the plot is drawn, so the rings are round and the weights square
#' whatever the scales of `x` and `y`, and the same in every facet panel.
#'
#' @section Quantile regression:
#' In `geom_residual_strings()`, a `tau` given in `method.args` (as for
#' [quantreg::rq()]) sets the tensions for the quantile regression with that
#' `tau`: an observation above the line pulls with `2 * tau` and one below with
#' `2 * (1 - tau)` (each multiplied by its case weight). With `tau = 0.5`, the
#' default, every string pulls with 1. The scale of 2 makes the weights in a
#' median regression the same size as in a plain `geom_strings()`. With a
#' `method` other than [quantreg::rq()] and no `tau`, every string pulls with its
#' case weight.
#'
#' To show which strings pull up and which pull down, fill the weights by the
#' computed variable `side` (`"above"` or `"below"` the line):
#' `geom_residual_strings(aes(fill = after_stat(side)))`. A point on the line
#' has no weight drawn, so its `side` does not show.
#'
#' Only vertical residuals (`y` on `x`) are supported in
#' `geom_residual_strings()`.
#'
#' @section Colors:
#' The string, its ring and the outline of its weight are drawn in `color`
#' (in `geom_residual_strings()`, the accent color of [ggplot2::geom_smooth()]
#' by default). The weight is filled with `fill`, or, if `fill` is `NA` (the
#' default), with `color` faded to `mass.alpha`. Rings are open (`ring.fill =
#' NA`), except those of the points on the line, filled with `held.fill`. Some
#' useful choices:
#' - `mass.alpha = 1`: solid weights in the string color.
#' - A contrasting `fill`, such as `fill = "#E69F00"`: the weights, which show
#'   the tensions, stand out from the strings.
#' - A quiet `color` with a strong `fill`, such as `color = "grey30", fill =
#'   "#3366FF"`: the eye goes to the weights.
#' - `aes(fill = after_stat(side))`: weights filled by the side of the line.
#'
#' See `examples/strings-colors.R` in the package's GitHub repository for a
#' comparison of these.
#'
#' @section Room for the weights:
#' The tails and weights are drawn in mm, outside the range of the data, which
#' the position scales cannot know about. So that they are not cut off at the
#' edge of the panel, `geom_strings()` extends the range the scales are trained
#' on, assuming a panel about `room.mm` mm across. This is a heuristic: in small
#' panels, or with large weights, use a larger `room.mm`. With `room.mm = NA`
#' it is off; you can then use the `expand` argument of the position scales, or
#' `coord_cartesian(clip = "off")`.
#'
#' @inheritParams ggplot2::geom_segment
#' @param room.mm Approximate width of the panel in mm, used to make room for
#'   the tails and weights (see "Room for the weights"). `NA` turns this off.
#' @param ring.size Diameter of the ring at each end point, in mm.
#' @param tail.length Length of the string beyond the ring, to the weight, in mm.
#' @param mass.size Side of the square weight for a tension of 1, in mm. A
#'   weight's side is `mass.size * sqrt(weight)`, so its area is proportional to
#'   the tension.
#' @param mass.alpha When `fill` is `NA` (the default), the weights are filled
#'   with `color`, faded to this opacity.
#' @param ring.fill Fill color of the rings (default `NA`, open rings).
#' @param held.fill Fill color of the rings of zero-length strings, the
#'   observations that hold the line. `"auto"` (the default) uses `color`.
#' @param zero.tol Strings shorter than this, in mm, are treated as having zero
#'   length.
#'
#' @section Aesthetics:
#' `geom_strings()` understands the following aesthetics (required aesthetics are in bold):
#'
#' - **`x`**
#' - **`y`**
#' - **`xend`**
#' - **`yend`**
#' - `color`
#' - `fill`
#' - `linewidth`
#' - `linetype`
#' - `alpha`
#' - `weight`
#'
#' `weight` is the tension of each string (default `1`), shown by the area of
#' the weight hanging from it. `fill` is the fill of the weights. In
#' `geom_residual_strings()`, `weight` is also used as the case weights in the
#' fit, and the default `color` is the accent color of
#' [ggplot2::geom_smooth()].
#'
#' @return A ggplot2 layer: an object of class `Layer` (a ggproto object), to be
#'   added to a plot with `+`. `geom_strings()` draws one string with its ring and
#'   hanging weight for each row of the data. `geom_residual_strings()` first fits
#'   the line, and draws one for the residual of each observation.
#' @seealso [geom_spring()] and [geom_residual_springs()] for the least squares
#'   counterparts; the vignette "Least Absolute Deviations by Weights and
#'   Strings", `vignette("least-absolute-deviations", package = "ggsprings")`.
#' @export
#' @examples
#' library(ggplot2)
#'
#' # Varignon's frame: strings from a knot to rings at the points, with
#' # weights m hanging below. The knot rests at the weighted spatial median.
#' pts <- data.frame(x = c(1, 8, 9, 3, 5), y = c(2, 1, 7, 8, 4), m = c(1, 2, 1, 3, 1))
#' dist <- function(v) sum(pts$m * sqrt((pts$x - v[1])^2 + (pts$y - v[2])^2))
#' knot <- optim(colMeans(pts[, 1:2]), dist)$par
#' ggplot(pts, aes(x = knot[1], y = knot[2], xend = x, yend = y)) +
#'   geom_strings(aes(weight = m), fill = "steelblue") +
#'   annotate("point", knot[1], knot[2], color = "red", size = 3) +
#'   coord_equal() +
#'   labs(x = "x", y = "y")
#'
#' if (requireNamespace("quantreg", quietly = TRUE)) {
#'   # Median (LAD) regression: every string pulls the same; two points
#'   # hold the line (filled rings)
#'   p <- ggplot(mtcars, aes(wt, mpg)) +
#'     geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE)
#'   print(p + geom_residual_strings())
#'
#'   # Colors: quiet strings, strong weights; or a contrasting fill
#'   print(p + geom_residual_strings(color = "grey30", fill = "#3366FF"))
#'   print(p + geom_residual_strings(fill = "#E69F00", ring.fill = "white"))
#'
#'   # Quantile regression, tau = 0.8: points above the line pull with
#'   # tension 1.6, points below with 0.4; the weights filled by side
#'   q8 <- list(tau = 0.8)
#'   print(ggplot(mtcars, aes(wt, mpg)) +
#'     geom_smooth(method = quantreg::rq, formula = y ~ x, method.args = q8, se = FALSE) +
#'     geom_residual_strings(aes(fill = after_stat(side)), method.args = q8) +
#'     scale_fill_manual(values = c(above = "#E69F00", below = "#56B4E9")))
#'
#'   # By group, with a legend
#'   print(ggplot(mtcars, aes(wt, mpg, color = factor(cyl))) +
#'     geom_smooth(method = quantreg::rq, formula = y ~ x, se = FALSE) +
#'     geom_residual_strings() +
#'     labs(color = "cyl"))
#' }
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
