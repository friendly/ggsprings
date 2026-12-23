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
#'   - `"helix"`: a wire wound in 3D, seen a little off its side. The half of
#'     each turn behind the axis is faded (see `back.alpha`), so the front of
#'     the wire seems to cross over its back.
#'
#'   With `"zigzag"` and `"wave"` every spring has the same form, so only the
#'   spacing of its coils shows how far it is stretched. This makes springs of
#'   different lengths easy to compare.
#' @param n Number of points used to draw each coil of a spring (ignored for
#'   `"zigzag"`, which needs only its turning points).
#' @param outline.colour Color of an outline drawn under each spring, or `NA`
#'   (the default) for none. The springs are drawn one at a time, each on top
#'   of its own outline, so an outline cuts a gap through the springs drawn
#'   before it. Where springs cross, you can then follow each one through the
#'   crossing. An outline in the background color (e.g. `"white"`) gives just
#'   the gaps; a contrasting color (e.g. `"red"`, `"grey30"`) gives each spring
#'   a colored edge. With `shape = "helix"`, the front of the wire also gets a
#'   thin outline, so it visibly crosses over the back.
#' @param outline.linewidth Width of the outline on each side of the wire, in
#'   mm (default `0.3`).
#' @param back.alpha For `shape = "helix"`, the opacity of the half of each turn
#'   behind the axis, relative to the front (default `0.5`).
#'
#' @section Aesthetics:
#' `geom_spring()` understands the following aesthetics (required aesthetics are in bold):
#'
#' - **`x`**
#' - **`y`**
#' - **`xend`**
#' - **`yend`**
#' - `color`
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
#'   The number of coils is capped at `5 * coils`, so that a very weak spring
#'   is not drawn as a solid smudge: every weight below 0.2 gets the same coils
#'   (a weight of 0 draws nothing, as its line width is 0).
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
#'   geom_spring(aes(xend = xbar, yend = ybar), color = "blue") +
#'   geom_point(size = 3, color = "red") +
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
#' ggplot(df, aes(x, y, xend = xend, yend = yend, color = class)) +
#'   geom_spring(aes(coils = coils), diameter = 4) +
#'   facet_wrap(~class)
#'
#' # spring shapes
#' df <- data.frame(x = 0, xend = c(1, 2, 4, 7, 10), y = 1:5)
#' p <- ggplot(df, aes(x, y, xend = xend, yend = y))
#' p + geom_spring(diameter = 5)
#' p + geom_spring(diameter = 5, shape = "wave")
#' p + geom_spring(diameter = 5, shape = "coil")
#' p + geom_spring(diameter = 5, shape = "helix", linewidth = 1)
#'
#' # outlines separate springs that cross
#' set.seed(2)
#' df <- data.frame(x = runif(12), y = runif(12), xend = runif(12), yend = runif(12))
#' p <- ggplot(df, aes(x, y, xend = xend, yend = yend)) + coord_equal()
#' p + geom_spring(linewidth = 1, color = "steelblue4")
#' p + geom_spring(linewidth = 1, color = "steelblue4", outline.colour = "white")
#' p + geom_spring(linewidth = 1, color = "steelblue4", outline.colour = "red")
#' p + geom_spring(linewidth = 1, color = "steelblue4", shape = "helix",
#'                 outline.colour = "white")
geom_spring <- function(mapping = NULL,
                        data = NULL,
                        stat = "identity",
                        position = "identity",
                        ...,
                        shape = c("zigzag", "wave", "coil", "helix"),
                        n = 50,
                        outline.colour = NA,
                        outline.linewidth = 0.3,
                        back.alpha = 0.5,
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
      outline.colour = outline.colour,
      outline.linewidth = outline.linewidth,
      back.alpha = back.alpha,
      arrow = arrow,
      lineend = lineend,
      linejoin = linejoin,
      na.rm = na.rm,
      ...
    )
  )
}
