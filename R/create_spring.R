#' Create the path of a spring
#'
#' Computes the coordinates of a spring from (`x`, `y`) to (`xend`, `yend`),
#' in the same units as the coordinates. This is the geometry used by
#' [geom_spring()], which however computes it in mm on the screen. Use
#' `create_spring()` to draw a spring in data coordinates, e.g. with
#' [ggplot2::geom_path()] and [ggplot2::coord_equal()].
#'
#' @param x,y Starting coordinates.
#' @param xend,yend Ending coordinates.
#' @param diameter Diameter of the coils, in the units of `x` and `y`.
#' @param coils Number of coils (turns) in the spring.
#' @param n Number of points used to draw each coil.
#' @param shape How the spring is drawn: `"zigzag"`, `"wave"`, `"coil"` or
#'   `"helix"`. See [geom_spring()].
#'
#' @return A data frame with columns `x` and `y`. For `shape = "helix"` it also
#'   has a logical column `front`: `TRUE` where the wire is in front of the
#'   axis of the spring, `FALSE` where it is behind. It has zero rows when the
#'   spring has zero length.
#' @export
#'
#' @examples
#' spring <- create_spring(x = 4, y = 2, xend = 10, yend = 6,
#'                         diameter = 1, coils = 8)
#'
#' library(ggplot2)
#' ggplot(spring, aes(x, y)) +
#'   geom_path() +
#'   coord_equal()
create_spring <- function(x, y, xend, yend,
                          diameter = 1,
                          coils = 10,
                          n = 50,
                          shape = c("zigzag", "wave", "coil", "helix")) {
  shape <- match.arg(shape)
  check_scalar_number <- function(v, arg) {
    if (!is.numeric(v) || length(v) != 1 || !is.finite(v)) {
      rlang::abort(sprintf("`%s` must be a single finite number.", arg))
    }
  }
  for (arg in c("x", "y", "xend", "yend", "diameter", "coils", "n")) {
    check_scalar_number(get(arg), arg)
  }
  if (diameter <= 0) rlang::abort("`diameter` must be larger than zero.")
  if (coils <= 0)    rlang::abort("`coils` must be larger than zero.")
  if (n < 1)         rlang::abort("`n` must be at least 1.")

  path <- spring_path(x, y, xend, yend, diameter = diameter, coils = coils, n = n,
                      shape = shape)
  path <- path %||% data.frame(x = numeric(0), y = numeric(0), depth = numeric(0))
  if (shape == "helix") {
    path$front <- path$depth > 0
  }
  path$depth <- NULL
  path
}
