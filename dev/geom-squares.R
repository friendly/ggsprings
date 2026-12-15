# geom_squares(): squares on residuals, for least squares -- DEV PROTOTYPE
#
# Plan: dev/geom-squares.md. Run with the package loaded by pkgload::load_all(),
# which gives access to internals (fade_colour(), accent(), StatSmoothFit, ...).
# Examples at the end write PNGs to dev/squares-figs/.
#
# Design:
# * A square is built on the segment from (x, y) to (xend, yend) -- for a
#   residual, from the fitted point to the observation -- on one side of it.
#   Its area is the squared length of the segment: for residuals, e_i^2, the
#   contribution of observation i to the least squares criterion. The total area
#   of the squares is the residual sum of squares.
# * Sizes are computed at draw time in mm (makeContent), as for springs and
#   strings: the side of each square on screen equals the drawn length of its
#   segment, so squares are square at any aspect ratio. Within a panel, all
#   residuals share one y scale, so the areas compare correctly.
# * `side` puts the square to the "right" or "left" of the segment (as seen on
#   the screen; for a vertical residual, towards larger or smaller x), or
#   "alternate"s between them. The default, "inward", opens each square towards
#   the middle of the panel, so squares rarely run off its edge.
# * Squares are drawn largest first, so small ones stay visible on top.
# * The outline uses `colour`; the square is filled with `fill`, or, if `fill`
#   is NA, with `colour` faded to `fill.alpha` (quite transparent, 0.12).
# * `weight` (case weights, for weighted least squares): the contribution is
#   w * e^2, drawn as a rectangle with the residual |e| as one side and
#   w * |e| as the other; w = 1 gives the square.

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

  draw_key = ggplot2::draw_key_rect,

  draw_panel = function(data, panel_params, coord, side = "inward",
                        fill.alpha = 0.12, na.rm = FALSE) {
    data <- ggplot2::remove_missing(data, na.rm = na.rm,
                                    vars = c("x", "y", "xend", "yend"), name = "geom_squares")
    if (nrow(data) == 0) return(grid::nullGrob())
    side <- match.arg(side, c("inward", "right", "left", "alternate"))
    starts <- coord$transform(data, panel_params)
    ends <- data
    ends$x <- ends$xend
    ends$y <- ends$yend
    ends <- coord$transform(ends, panel_params)

    col <- ggplot2::alpha(data$colour, data$alpha)
    fill <- ifelse(is.na(data$fill), fade_colour(data$colour, fill.alpha),
                   ggplot2::alpha(data$fill, data$alpha))
    sgn <- switch(side, right = 1, left = -1,
                  inward = ifelse((starts$x + ends$x) / 2 > 0.5, -1, 1),   # npc: panel middle
                  alternate = ifelse(seq_len(nrow(data)) %% 2 == 1, 1, -1))
    squaresGrob(starts$x, starts$y, ends$x, ends$y, side = sgn, weight = data$weight,
                gp = grid::gpar(col = col, fill = fill, lwd = data$linewidth * ggplot2::.pt,
                                lty = data$linetype))
  }
)

squaresGrob <- function(x0, y0, x1, y1, side = 1, weight = 1, default.units = "npc",
                        gp = grid::gpar(), name = NULL, vp = NULL) {
  as_unit <- function(v) if (grid::is.unit(v)) v else grid::unit(v, default.units)
  grid::gTree(x0 = as_unit(x0), y0 = as_unit(y0), x1 = as_unit(x1), y1 = as_unit(y1),
              side = rep_len(side, length(x0)), weight = rep_len(weight, length(x0)),
              gp = gp, name = name, vp = vp, cl = "squaresGrob")
}

makeContent.squaresGrob <- function(x) {
  x0 <- grid::convertX(x$x0, "mm", valueOnly = TRUE)
  y0 <- grid::convertY(x$y0, "mm", valueOnly = TRUE)
  x1 <- grid::convertX(x$x1, "mm", valueOnly = TRUE)
  y1 <- grid::convertY(x$y1, "mm", valueOnly = TRUE)
  dx <- x1 - x0; dy <- y1 - y0
  len <- sqrt(dx^2 + dy^2)
  ok <- is.finite(len) & len > 0
  if (!any(ok)) return(grid::setChildren(x, grid::gList()))
  # largest area first, so small squares are drawn on top
  i <- which(ok)
  i <- i[order(-(x$weight[i] * len[i]^2))]
  # unit normal, chosen to point right (+x) for side = 1, left for side = -1;
  # for a horizontal segment, "right" is taken as up
  nx <- -dy[i] / len[i]; ny <- dx[i] / len[i]
  flip <- ifelse(abs(nx) > 1e-9, sign(nx), sign(ny)) != x$side[i]
  nx[flip] <- -nx[flip]; ny[flip] <- -ny[flip]
  w <- pmax(x$weight[i], 0) * len[i]          # the other side: w * |e|
  px <- c(rbind(x0[i], x1[i], x1[i] + w * nx, x0[i] + w * nx))
  py <- c(rbind(y0[i], y1[i], y1[i] + w * ny, y0[i] + w * ny))
  gp <- x$gp
  k <- length(x0)
  pick <- function(v, d) rep_len(v %||% d, k)[i]
  sq <- grid::polygonGrob(px, py, id = rep(seq_along(i), each = 4), default.units = "mm",
                          name = "square",
                          gp = grid::gpar(col = pick(gp$col, "black"), fill = pick(gp$fill, NA),
                                          lwd = pick(gp$lwd, 1), lty = pick(gp$lty, 1)))
  x$gp <- grid::gpar()
  grid::setChildren(x, grid::gList(sq))
}
registerS3method("makeContent", "squaresGrob", makeContent.squaresGrob,
                 envir = asNamespace("grid"))

geom_squares <- function(mapping = NULL, data = NULL, stat = "identity", position = "identity",
                         ..., side = "inward", fill.alpha = 0.12,
                         na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  ggplot2::layer(data = data, mapping = mapping, stat = stat, geom = GeomSquares,
                 position = position, show.legend = show.legend, inherit.aes = inherit.aes,
                 params = rlang::list2(side = side, fill.alpha = fill.alpha, na.rm = na.rm, ...))
}

GeomSquaresAccent <- accent("GeomSquaresAccent", GeomSquares)

geom_residual_squares <- function(...) layer_smooth_fit(geom = GeomSquaresAccent, ...)

# ---- examples -------------------------------------------------------------------
if (sys.nframe() == 0L || isTRUE(getOption("squares.examples"))) {
  library(ggplot2)
  dir.create("dev/squares-figs", showWarnings = FALSE)
  save <- function(p, file, w = 7, h = 5)
    ggsave(file.path("dev/squares-figs", file), p, width = w, height = h, dpi = 100, bg = "white")

  # 1. Residual squares for the least squares line
  p1 <- ggplot(mtcars, aes(wt, mpg)) +
    geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
    geom_residual_squares(method = lm, formula = y ~ x) +
    geom_point() +
    labs(title = "1. geom_residual_squares(): area of each square = squared residual",
         subtitle = sprintf("Total area = RSS = %.1f",
                            sum(resid(lm(mpg ~ wt, data = mtcars))^2))) +
    theme_minimal()
  save(p1, "1-ols-squares.png")

  # 2. side = "left" / "alternate", fill by side of the line; and the aspect ratio
  #    does not matter: squares stay square
  p2 <- ggplot(mtcars, aes(wt, mpg)) +
    geom_smooth(method = lm, formula = y ~ x, se = FALSE, colour = "grey40") +
    geom_residual_squares(aes(fill = after_stat(side)), method = lm, formula = y ~ x,
                          side = "alternate", colour = "grey30") +
    geom_point(size = 1) +
    scale_fill_manual(values = c(above = "#E69F00", below = "#56B4E9")) +
    labs(title = "2. side = \"alternate\", fill = after_stat(side); wide panel") +
    theme_minimal()
  save(p2, "2-alternate-side.png", w = 10, h = 4)

  # 3. Least squares vs a worse line, and vs LAD: the squares are always larger
  #    in total for any other line
  set.seed(1757)
  dat <- data.frame(x = 1:12)
  dat$y <- 2 + 0.5 * dat$x + rnorm(12, sd = 0.4)
  dat$y[11] <- dat$y[11] + 6
  fits <- list("Least squares" = coef(lm(y ~ x, data = dat)),
               "LAD" = coef(quantreg::rq(y ~ x, data = dat)))
  d3 <- do.call(rbind, lapply(names(fits), function(m) {
    ab <- fits[[m]]
    data.frame(fit = m, x = dat$x, y = dat$y, yhat = ab[1] + ab[2] * dat$x)
  }))
  d3$fit <- factor(d3$fit, levels = names(fits))
  rss <- tapply((d3$y - d3$yhat)^2, d3$fit, sum)
  levels(d3$fit) <- sprintf("%s: RSS = %.1f", levels(d3$fit), rss)
  p3 <- ggplot(d3, aes(x, yhat, xend = x, yend = y)) +
    geom_line(aes(y = yhat), linewidth = 1, colour = "#3366FF") +
    geom_squares(colour = "#3366FF") +
    geom_point(aes(y = y)) +
    facet_wrap(~ fit) +
    coord_cartesian(clip = "off") +
    labs(title = "3. Squares to the least squares line and to the LAD line", y = "y") +
    theme_minimal()
  save(p3, "3-ls-vs-lad.png", w = 10, h = 4.5)

  # 4. Gradient descent on the least squares criterion: snapshots
  # each step scaled by the curvature of the criterion in that direction
  # (n for the intercept, sum(xc^2) for the slope); rate < 1 converges
  gd <- function(x, y, a = 9, b = -0.4, rate = 0.08, steps = 100) {
    xc <- x - mean(x)
    out <- data.frame(step = 0:steps, a = NA, b = NA, rss = NA)
    for (s in 0:steps) {
      e <- y - (a + b * xc)
      out[s + 1, 2:4] <- c(a, b, sum(e^2))
      a <- a + rate * sum(e) / length(x)
      b <- b + rate * sum(e * xc) / sum(xc^2)
    }
    out
  }
  path <- gd(dat$x, dat$y)
  snaps <- path[path$step %in% c(0, 3, 8, 15, 30, 100), ]
  d4 <- merge(snaps, dat, by = NULL)
  d4$yhat <- d4$a + d4$b * (d4$x - mean(dat$x))
  d4$lab <- factor(sprintf("step %d: RSS = %.1f", d4$step, d4$rss))
  d4$lab <- factor(d4$lab, levels = unique(d4$lab[order(d4$step)]))
  p4 <- ggplot(d4, aes(x, yhat, xend = x, yend = y)) +
    geom_line(linewidth = 1) +
    geom_squares(colour = "#3366FF") +
    geom_point(aes(y = y), size = 1) +
    facet_wrap(~ lab, ncol = 3) +
    labs(title = "4. Gradient descent: the squares shrink to the least squares fit", y = "y") +
    theme_minimal()
  save(p4, "4-gradient-descent.png", w = 10, h = 6.5)

  # 5. Case weights: rectangles |e| by w * |e|, area w * e^2
  set.seed(3)
  d5 <- data.frame(x = 1:10, w = c(1, 1, 1, 3, 1, 1, 3, 1, 1, 1))
  d5$y <- 2 + 0.8 * d5$x + rnorm(10, sd = 1.2)
  p5 <- ggplot(d5, aes(x, y, weight = w)) +
    geom_smooth(method = lm, formula = y ~ x, se = FALSE) +
    geom_residual_squares(method = lm, formula = y ~ x) +
    geom_point(aes(color = factor(w)), size = 2.5) +
    scale_color_manual(values = c("1" = "black", "3" = "#D9534F"), name = "weight") +
    labs(title = "5. Weighted least squares: rectangles |e| by w|e|, area w e^2") +
    theme_minimal()
  save(p5, "5-weights.png")
  cat("done\n")
}
