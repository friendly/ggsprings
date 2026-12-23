# Fitted values, residuals and residual springs from a smoother.
# Originally from https://github.com/EvaMaeRey/ggsmoothfit (PR #4).

# Compute smooth predictions at the observed values of x (or at `xseq`).
# The observed y is kept as `yend` so that residuals can be drawn, and
# `weight` is kept so that spring stiffness can show the case weights.
# `rss` is the (weighted) residual sum of squares of the group, the same in
# every row: the total area of the squares in geom_residual_squares().
compute_group_smooth_fit <- function(data, scales, method = NULL, formula = NULL,
                                     span = 0.75, xseq = NULL,
                                     level = 0.95, method.args = list(),
                                     na.rm = FALSE, flipped_aes = NA) {
  at_obs <- is.null(xseq)
  fit <- ggplot2::StatSmooth$compute_group(
    data = data, scales = scales,
    method = method, formula = formula,
    se = FALSE, n = 80, span = span, fullrange = FALSE,
    xseq = if (at_obs) data$x else xseq,
    level = level, method.args = method.args,
    na.rm = na.rm, flipped_aes = flipped_aes
  )
  if (at_obs && nrow(fit) == nrow(data)) {
    fit$xend <- data$x
    fit$yend <- data$y
    if (!is.null(data$weight)) fit$weight <- data$weight
    # which side of the fit each observation is on, for after_stat(side)
    fit$side <- factor(ifelse(fit$yend > fit$y, "above", "below"),
                       levels = c("above", "below"))
    fit$rss <- sum((data$weight %||% 1) * (fit$yend - fit$y)^2)
  }
  fit
}

#' @rdname Spring_protos
#' @format NULL
#' @usage NULL
#' @export
StatSmoothFit <- ggplot2::ggproto("StatSmoothFit", ggplot2::StatSmooth,
  compute_group = compute_group_smooth_fit,
  required_aes = c("x", "y")
)

# Geoms whose default color is the same accent color used by geom_smooth()
aes_color_accent <- ggplot2::GeomSmooth$default_aes["colour"]

accent <- function(class, parent) {
  ggplot2::ggproto(class, parent,
    default_aes = utils::modifyList(parent$default_aes, aes_color_accent)
  )
}
GeomPointAccent <- accent("GeomPointAccent", ggplot2::GeomPoint)
GeomSegmentAccent <- accent("GeomSegmentAccent", ggplot2::GeomSegment)
GeomSpringAccent <- accent("GeomSpringAccent", GeomSpring)
GeomStringsAccent <- accent("GeomStringsAccent", GeomStrings)
GeomSquaresAccent <- accent("GeomSquaresAccent", GeomSquares)

# The stat for residual strings: the smooth fit, then the tension of each
# string. For a quantile fit (quantreg::rq with tau in method.args), a point
# above the line pulls with tau and one below with 1 - tau; both are scaled by 2
# so that tau = 0.5 (LAD) gives the case weight itself. The result replaces
# `weight`, which GeomStrings draws as the area of the hanging weight.
#' @rdname Spring_protos
#' @format NULL
#' @usage NULL
#' @export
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


#' Fitted values, residuals and residual springs from a smoother
#'
#' These layers use the same fitting machinery as [ggplot2::geom_smooth()],
#' but return the fitted values at the observed `x` values (or at `xseq`),
#' keeping the observed `y` as `yend`. This makes it easy to draw the residuals
#' from any smoothing `method` and `formula` as points, segments or springs.
#'
#' * `geom_smooth_fit()` draws the fitted values as points.
#' * `geom_residuals()` draws the residuals as line segments.
#' * `geom_residual_springs()` draws the residuals as springs.
#' * [geom_residual_strings()] draws the residuals as strings with hanging
#'   weights, for least absolute deviations and quantile regression.
#' * [geom_residual_squares()] draws a square on each residual, whose area is
#'   the squared residual.
#' * `stat_smooth_fit()` and `layer_smooth_fit()` are the general constructors.
#'
#' A `weight` aesthetic is used as case weights in the fit (as in
#' [ggplot2::geom_smooth()]) and, in `geom_residual_springs()`, as the
#' stiffness of each spring (fewer, thicker coils; see [geom_spring()]), so
#' that a weighted least squares fit can be shown.
#'
#' @section Computed variables:
#' Besides `x` and the fitted `y`, the stat returns, when the fit is at the
#' observed `x` values:
#' - `xend`, `yend`: the observation.
#' - `side`: a factor, `"above"` or `"below"`, saying which side of the fit the
#'   observation is on. Map it with [ggplot2::after_stat()], e.g.
#'   `aes(color = after_stat(side))`, to show the sign of the residuals.
#' - `rss`: the residual sum of squares of the group (weighted by `weight`, if
#'   given), \eqn{\sum w_i e_i^2}{sum(w * e^2)}, the same in every row. It is
#'   the total area of the squares drawn by [geom_residual_squares()]; see the
#'   examples there for a label that shows it.
#'
#' @param mapping,data,position,show.legend,inherit.aes See [ggplot2::layer()].
#' @param stat The stat; defaults to `StatSmoothFit`.
#' @param geom The geom used to draw the result.
#' @param ... Other arguments passed to the layer, e.g. `method`, `formula`,
#'   `method.args`, `span`, `xseq`, and fixed aesthetics.
#'
#' @return A ggplot2 layer: an object of class `Layer` (a ggproto object), to be
#'   added to a plot with `+`. The layer computes the fitted value of the smoother
#'   for each observation (or at each value of `xseq`), and draws these as points
#'   (`geom_smooth_fit()`, and by default `stat_smooth_fit()`), or draws the
#'   residuals as line segments (`geom_residuals()`) or as springs
#'   (`geom_residual_springs()`). `layer_smooth_fit()` draws them with the `geom`
#'   it is given.
#' @name smooth_fit
#' @examples
#' library(ggplot2)
#' p <- ggplot(mtcars, aes(wt, mpg)) +
#'   geom_point() +
#'   geom_smooth(method = lm, formula = y ~ x, se = FALSE)
#'
#' p + geom_residual_springs(method = lm, formula = y ~ x)
#' p + geom_residuals(method = lm, formula = y ~ x)
#'
#' # color the springs by the sign of the residual
#' p + geom_residual_springs(aes(color = after_stat(side)), method = lm, formula = y ~ x)
#'
#' # by group
#' ggplot(mtcars, aes(wt, mpg, color = factor(cyl))) +
#'   geom_point() +
#'   geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
#'   geom_residual_springs(method = lm, formula = y ~ x)
NULL

#' @rdname smooth_fit
#' @export
layer_smooth_fit <- function(mapping = NULL, data = NULL,
                             stat = StatSmoothFit, geom = GeomPointAccent,
                             position = "identity", ...,
                             show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(
    data = data, mapping = mapping, stat = stat, geom = geom,
    position = position, show.legend = show.legend,
    inherit.aes = inherit.aes,
    params = rlang::list2(na.rm = FALSE, ...)
  )
}

#' @rdname smooth_fit
#' @export
stat_smooth_fit <- function(..., geom = GeomPointAccent) {
  layer_smooth_fit(stat = StatSmoothFit, geom = geom, ...)
}

#' @rdname smooth_fit
#' @export
geom_smooth_fit <- function(...) layer_smooth_fit(geom = GeomPointAccent, ...)

#' @rdname smooth_fit
#' @export
geom_residuals <- function(...) layer_smooth_fit(geom = GeomSegmentAccent, ...)

#' @rdname smooth_fit
#' @export
geom_residual_springs <- function(...) layer_smooth_fit(geom = GeomSpringAccent, ...)

#' @rdname geom_squares
#' @export
geom_residual_squares <- function(mapping = NULL, data = NULL, ...) {
  layer_smooth_fit(mapping = mapping, data = data, geom = GeomSquaresAccent, ...)
}

#' @rdname geom_strings
#' @param method,formula The smoothing method and formula, as in
#'   [ggplot2::geom_smooth()]. The default `method = NULL` uses [quantreg::rq()],
#'   which needs the quantreg package.
#' @export
geom_residual_strings <- function(mapping = NULL, data = NULL, ...,
                                  method = NULL, formula = y ~ x) {
  if (is.null(method)) {
    rlang::check_installed("quantreg", reason = "for `geom_residual_strings()` with `method = NULL`.")
    method <- quantreg::rq
  }
  layer_smooth_fit(mapping = mapping, data = data,
                   stat = StatStringsFit, geom = GeomStringsAccent,
                   method = method, formula = formula, ...)
}
