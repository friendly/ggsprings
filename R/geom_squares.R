#' Squares on residuals, for least squares
#'
#' `geom_squares()` draws a square on the segment from a start point (`x`, `y`)
#' to an end point (`xend`, `yend`), on one side of it. The segment is one side
#' of the square, so the square's area is the squared length of the segment.
#' `geom_residual_squares()` draws a square on each residual from a fitted line
#' (any `method` and `formula`, as in [ggplot2::geom_smooth()]). The area of
#' each square is then the squared residual \eqn{e_i^2}, the contribution of
#' observation \eqn{i} to the least squares criterion, and the total area of the
#' squares is the residual sum of squares, \eqn{RSS = \sum e_i^2}{RSS = sum(e^2)}.
#' The least squares line is the line with the smallest total area.
#'
#' Squares are the geometric picture of least squares, and springs are its
#' physical picture: a spring with stiffness \eqn{k}, stretched by \eqn{e_i},
#' stores the energy \eqn{\frac{1}{2} k e_i^2}{k * e^2 / 2}, which is half the
#' area of its square ([geom_residual_springs()]). Strings, which pull the same
#' at any length, give the least absolute deviations fit instead
#' ([geom_residual_strings()]).
#'
#' Sizes are computed when the plot is drawn, in mm: on the screen, the side of
#' each square is the drawn length of its segment, so squares are square at any
#' aspect ratio and whatever the scales of `x` and `y`. The largest squares are
#' drawn first, so the small ones stay visible on top of them.
#'
#' @section Comparing areas:
#' A vertical residual of \eqn{e_i} is drawn \eqn{c\,|e_i|}{c * |e|} mm long,
#' where \eqn{c} is the number of mm per unit of the y scale, so its square has
#' an area of \eqn{c^2 e_i^2}{c^2 * e^2} square mm. Within a panel, \eqn{c} is the
#' same for every square, so the areas are proportional to the squared
#' residuals and can be compared. The same holds between the panels of a
#' faceted plot with fixed scales, whose panels are the same height.
#'
#' They **cannot** be compared between panels when the y scales differ:
#' `facet_wrap(scales = "free_y")` or `"free"`, or `facet_grid()` with free
#' scales or `space = "free"`, or between separate plots. A residual of 1 is then
#' drawn with a different length, and its square with a different area, in each
#' panel: two panels whose squares look the same size can have very different
#' RSS. Keep the y scales fixed when the total areas are to be compared, or show
#' the RSS of each panel in a label (see the computed variable `rss`, below).
#'
#' For segments that are not vertical, such as perpendicular residuals from
#' principal components, the length of a segment on the screen depends on both
#' scales, so the areas are only proportional to the squared distances with
#' [ggplot2::coord_equal()].
#'
#' @section Which side:
#' `side` chooses the side of the segment the square is drawn on:
#' - `"inward"` (the default): the side facing the middle of the panel. Squares
#'   for points on the right of the panel open to the left, and the reverse, so
#'   they rarely run off its edge.
#' - `"right"`, `"left"`: the side to the right or left of the segment as seen on
#'   the screen (for a vertical residual, towards larger or smaller `x`; for a
#'   horizontal segment, `"right"` is up).
#' - `"alternate"`: right and left in turn, in the order of the data.
#'
#' Squares are drawn in mm, outside the range of the data, which the position
#' scales can't know about, so a square can still be cut off at the edge of the
#' panel. If one is, use the `expand` argument of [ggplot2::scale_x_continuous()],
#' or `coord_cartesian(clip = "off")` and a wider plot margin.
#'
#' @section Case weights:
#' For weighted least squares, the contribution of observation \eqn{i} is
#' \eqn{w_i e_i^2}{w * e^2}. With a `weight` aesthetic, each square becomes a
#' rectangle with the residual \eqn{|e_i|}{|e|} as one side and
#' \eqn{w_i |e_i|}{w * |e|} as the other, so its area is \eqn{w_i e_i^2}{w * e^2}
#' and it still shows the residual. In `geom_residual_squares()`, `weight` is
#' also used as the case weights in the fit.
#'
#' @section Computed variables:
#' `geom_residual_squares()` uses the stat of [stat_smooth_fit()]. Besides `x`,
#' the fitted `y`, and the observation as `xend`, `yend`, it computes:
#' - `side`: `"above"` or `"below"` the fitted line, e.g. for
#'   `aes(color = after_stat(side))`, which colors the outline and the faded
#'   fill of each square by the side of the line it is on. (Not to be confused
#'   with the `side` parameter, which says where each square is drawn.)
#' - `rss`: the residual sum of squares of each group, \eqn{\sum w_i e_i^2}{sum(w
#'   * e^2)} (with \eqn{w_i = 1} without weights), the same in every row: the
#'   total area of the group's squares. Get it with [ggplot2::layer_data()] for a
#'   title or label, as in the examples.
#'
#' @inheritParams ggplot2::geom_segment
#' @param side Which side of each segment its square is drawn on: `"inward"`
#'   (default), `"right"`, `"left"` or `"alternate"`. See "Which side".
#' @param fill.alpha The opacity of the fill of the squares (default 0.12:
#'   quite transparent, as squares overlap). It applies to `fill`, whether set
#'   or mapped, or, when `fill` is `NA` (the default), to `color`. Use
#'   `fill.alpha = 1` for solid squares, or `fill.alpha = 0` for outlines only.
#'   If the `alpha` aesthetic is set, it is used instead, for both the outline
#'   and the fill.
#'
#' @section Aesthetics:
#' `geom_squares()` understands the following aesthetics (required aesthetics are in bold):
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
#' `color` is the outline of each square, and `fill` its fill (by default,
#' `color`), faded to `fill.alpha`. `weight` (default
#' `1`) makes the side across the segment `weight` times as long (see "Case
#' weights"). In `geom_residual_squares()`, the default `color` is the accent
#' color of [ggplot2::geom_smooth()].
#'
#' @return A ggplot2 layer: an object of class `Layer` (a ggproto object), to be
#'   added to a plot with `+`. `geom_squares()` draws one square (or rectangle, with
#'   `weight`) for each row of the data. `geom_residual_squares()` first fits the
#'   line, and draws one for the residual of each observation.
#' @seealso [geom_residual_springs()] for the springs that show the same least
#'   squares fit, and [geom_residual_strings()] for least absolute deviations.
#' @export
#' @examples
#' library(ggplot2)
#'
#' # A square on each residual from the least squares line: the total area
#' # of the squares is the residual sum of squares
#' p <- ggplot(mtcars, aes(wt, mpg)) +
#'   geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
#'   geom_residual_squares(method = lm, formula = y ~ x) +
#'   geom_point()
#' rss <- layer_data(p, 2)$rss[1]
#' p + labs(subtitle = sprintf("Total area = RSS = %.1f", rss))
#'
#' # Color by the side of the line: the outline and the faded fill
#' ggplot(mtcars, aes(wt, mpg)) +
#'   geom_smooth(method = lm, formula = y ~ x, se = FALSE, color = "grey30") +
#'   geom_residual_squares(aes(color = after_stat(side)), method = lm, formula = y ~ x) +
#'   geom_point() +
#'   scale_color_manual(values = c(above = "#E69F00", below = "#0072B2"))
#'
#' # Or a fill by side, under grey outlines, a little stronger
#' ggplot(mtcars, aes(wt, mpg)) +
#'   geom_smooth(method = lm, formula = y ~ x, se = FALSE, color = "grey30") +
#'   geom_residual_squares(aes(fill = after_stat(side)), method = lm, formula = y ~ x,
#'                         color = "grey40", fill.alpha = 0.3) +
#'   geom_point() +
#'   scale_fill_manual(values = c(above = "#E69F00", below = "#0072B2"))
#'
#' # Any other line has a larger total area: squares on the residuals from a
#' # line that is too flat, with geom_squares() and the residuals computed
#' d <- transform(mtcars, flat = 30 - 3 * wt)
#' ggplot(d, aes(wt, flat, xend = wt, yend = mpg)) +
#'   geom_line(color = "#3366FF", linewidth = 1) +
#'   geom_squares(color = "#3366FF") +
#'   geom_point(aes(y = mpg)) +
#'   labs(y = "mpg", subtitle = sprintf("Total area = %.1f", sum((d$mpg - d$flat)^2)))
#'
#' # Weighted least squares: rectangles |e| by w|e|, with area w e^2
#' set.seed(3)
#' dw <- data.frame(x = 1:10, w = c(1, 1, 1, 3, 1, 1, 3, 1, 1, 1))
#' dw$y <- 2 + 0.8 * dw$x + rnorm(10, sd = 1.2)
#' ggplot(dw, aes(x, y, weight = w)) +
#'   geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
#'   geom_residual_squares(method = lm, formula = y ~ x) +
#'   geom_point(aes(color = factor(w)), size = 2) +
#'   labs(color = "weight")
#'
#' # Perpendicular residuals to the first principal component: the total area
#' # is the criterion that the principal component minimizes. Compare areas only
#' # with coord_equal().
#' X <- scale(mtcars[, c("wt", "mpg")])
#' v <- prcomp(X)$rotation[, 1]
#' proj <- (X %*% v) %*% t(v)
#' dp <- data.frame(x = proj[, 1], y = proj[, 2], xend = X[, 1], yend = X[, 2])
#' ggplot(dp, aes(x, y, xend = xend, yend = yend)) +
#'   geom_abline(slope = v[2] / v[1], intercept = 0, color = "#3366FF") +
#'   geom_squares(color = "#3366FF") +
#'   geom_point(aes(xend, yend)) +
#'   coord_equal() +
#'   labs(x = "wt (standardized)", y = "mpg (standardized)")
#'
#' # By group, with a legend; the areas compare across the panels, as the
#' # scales are fixed
#' ggplot(mtcars, aes(wt, mpg, color = factor(cyl))) +
#'   geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
#'   geom_residual_squares(method = lm, formula = y ~ x) +
#'   geom_point() +
#'   facet_wrap(~ am) +
#'   labs(color = "cyl")
geom_squares <- function(mapping = NULL, data = NULL, stat = "identity",
                         position = "identity", ...,
                         side = "inward", fill.alpha = 0.12,
                         na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(
    data = data, mapping = mapping, stat = stat, geom = GeomSquares,
    position = position, show.legend = show.legend, inherit.aes = inherit.aes,
    params = rlang::list2(side = side, fill.alpha = fill.alpha, na.rm = na.rm, ...)
  )
}
