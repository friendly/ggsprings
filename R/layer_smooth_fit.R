# Fitted values, residuals and residual springs from a smoother.
# Originally from https://github.com/EvaMaeRey/ggsmoothfit (PR #4).

# Compute smooth predictions at the observed values of x (or at `xseq`).
# The observed y is kept as `yend` so that residuals can be drawn, and
# `weight` is kept so that spring stiffness can show the case weights.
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

# Geoms whose default colour is the same accent colour used by geom_smooth()
aes_color_accent <- ggplot2::GeomSmooth$default_aes["colour"]

accent <- function(class, parent) {
  ggplot2::ggproto(class, parent,
    default_aes = utils::modifyList(parent$default_aes, aes_color_accent)
  )
}
GeomPointAccent <- accent("GeomPointAccent", ggplot2::GeomPoint)
GeomSegmentAccent <- accent("GeomSegmentAccent", ggplot2::GeomSegment)
GeomSpringAccent <- accent("GeomSpringAccent", GeomSpring)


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
#' * `stat_smooth_fit()` and `layer_smooth_fit()` are the general constructors.
#'
#' A `weight` aesthetic is used as case weights in the fit (as in
#' [ggplot2::geom_smooth()]) and, in `geom_residual_springs()`, as the
#' stiffness of each spring (fewer, thicker coils; see [geom_spring()]), so
#' that a weighted least squares fit can be shown.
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
#' # by group
#' ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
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
