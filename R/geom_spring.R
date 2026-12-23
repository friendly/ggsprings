#' Connect observations with springs
#'
#' `geom_spring()` is similar to [ggplot2::geom_segment()] in that it connects
#' a start point (`x`, `y`) to an end point (`xend`, `yend`), but it draws a
#' spring instead of a straight line.
#'
#' Each spring has a fixed number of `coils`, so a longer spring is drawn more
#' stretched out than a shorter one. This is the visual analog of Hooke's law:
#' the force exerted by a spring is proportional to how far it is stretched.
#' Springs connecting data points to a fitted line or point therefore show,
#' directly, the forces whose balance gives the least squares solution.
#'
#' The coils are computed when the plot is drawn, in physical units (mm), so
#' they are always round and look the same in every facet panel and group,
#' whatever the scales of `x` and `y`. Only the endpoints are transformed by
#' the coordinate system; in non-linear coordinate systems such as
#' [ggplot2::coord_polar()] the axis of each spring is a straight line on the
#' screen.
#'
#' @inheritParams ggplot2::geom_segment
#' @param shape How each spring is drawn:
#'   - `"zigzag"` (the default): the classic textbook spring.
#'   - `"wave"`: a smooth wave, a coil seen exactly from the side.
#'   - `"coil"`: round coils when compressed, opening into a wave when stretched.
#'
#'   With `"zigzag"` and `"wave"` every spring has the same form, so only the
#'   spacing of its coils shows how far it is stretched. This makes springs of
#'   different lengths easy to compare.
#' @param n Number of points used to draw each coil of a spring (ignored for
#'   `"zigzag"`, which needs only its turning points).
#'
#' @section Aesthetics:
#' `geom_spring()` understands the following aesthetics (required aesthetics are in bold):
#'
#' - **`x`**
#' - **`y`**
#' - **`xend`**
#' - **`yend`**
#' - `colour`
#' - `linewidth`
#' - `linetype`
#' - `alpha`
#' - `diameter`
#' - `coils`
#' - `weight`
#'
#' The spring-specific aesthetics are:
#'
#' - `diameter`: Diameter of the spring coils, in mm (default `3`).
#' - `coils`: Number of coils (turns) in each spring (default `10`). Need not
#'   be a whole number.
#' - `weight`: The stiffness (spring constant) of each spring (default `1`).
#'   As with a real spring, whose stiffness is inversely proportional to its
#'   number of coils, a stiffer spring is drawn with fewer coils
#'   (`coils / weight`, but at least 1), and thicker (`linewidth * sqrt(weight)`).
#'   Used with a weighted fit, this shows weighted least squares: the heavily
#'   weighted observations have short residuals, drawn as short, stiff springs.
#'
#' @return A ggplot2 layer: an object of class `Layer` (a ggproto object), to be
#'   added to a plot with `+`. It draws one spring for each row of the data, from
#'   (`x`, `y`) to (`xend`, `yend`).
#' @seealso [geom_residual_springs()] to draw springs from the observations to
#'   a fitted smooth.
#' @export
#'
#' @examples
#' library(ggplot2)
#'
#' # springs connecting points to their mean
#' set.seed(1234)
#' df <- data.frame(x = runif(10, 0, 10), y = runif(10, 0, 10))
#' xbar <- mean(df$x)
#' ybar <- mean(df$y)
#'
#' ggplot(df, aes(x, y)) +
#'   geom_spring(aes(xend = xbar, yend = ybar), colour = "blue") +
#'   geom_point(size = 3, colour = "red") +
#'   annotate("point", x = xbar, y = ybar, size = 5, shape = 15)
#'
#' # spring aesthetics, with groups and facets
#' df <- data.frame(
#'   x = runif(6, max = 10), y = runif(6, max = 10),
#'   xend = runif(6, max = 10), yend = runif(6, max = 10),
#'   class = rep(c("a", "b"), 3),
#'   coils = c(5, 10, 15, 5, 10, 15)
#' )
#'
#' ggplot(df, aes(x, y, xend = xend, yend = yend, colour = class)) +
#'   geom_spring(aes(coils = coils), diameter = 4) +
#'   facet_wrap(~class)
#'
#' # spring shapes
#' df <- data.frame(x = 0, xend = c(2, 5, 10), y = 1:3)
#' p <- ggplot(df, aes(x, y, xend = xend, yend = y))
#' p + geom_spring(diameter = 5)
#' p + geom_spring(diameter = 5, shape = "wave")
#' p + geom_spring(diameter = 5, shape = "coil")
geom_spring <- function(mapping = NULL,
                        data = NULL,
                        stat = "identity",
                        position = "identity",
                        ...,
                        shape = c("zigzag", "wave", "coil"),
                        n = 50,
                        arrow = NULL,
                        lineend = "butt",
                        linejoin = "round",
                        na.rm = FALSE,
                        show.legend = NA,
                        inherit.aes = TRUE) {
  shape <- match.arg(shape)
  ggplot2::layer(
    data = data,
    mapping = mapping,
    stat = stat,
    geom = GeomSpring,
    position = position,
    show.legend = show.legend,
    inherit.aes = inherit.aes,
    params = rlang::list2(
      shape = shape,
      n = n,
      arrow = arrow,
      lineend = lineend,
      linejoin = linejoin,
      na.rm = na.rm,
      ...
    )
  )
}
