library(ggplot2)

d <- data.frame(x = 1:9, y = c(1.2, 2.9, 2.1, 5.3, 4.4, 6.8, 6.0, 9.1, 8.3))

# the squaresGrob in the first panel, with its children made at draw time in a
# viewport of the given size (mm)
squares_grob <- function(p, width = 100, height = 80) {
  g <- ggplotGrob(p)
  panel <- g$grobs[[which(g$layout$name == "panel-1-1" | g$layout$name == "panel")[1]]]
  find <- function(x) {
    if (inherits(x, "squaresGrob")) return(x)
    for (ch in x$children) { r <- find(ch); if (!is.null(r)) return(r) }
    NULL
  }
  sg <- find(panel)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(width = grid::unit(width, "mm"),
                                    height = grid::unit(height, "mm")))
  out <- grid::makeContent(sg)
  grid::popViewport()
  out
}

# the corners of each polygon drawn, as a list of 4 x 2 matrices (mm)
corners <- function(sg) {
  sq <- sg$children$square
  x <- grid::convertX(sq$x, "mm", valueOnly = TRUE)
  y <- grid::convertY(sq$y, "mm", valueOnly = TRUE)
  unname(lapply(split(seq_along(x), sq$id), function(j) cbind(x[j], y[j])))
}
side_lengths <- function(m) {
  m2 <- rbind(m[-1, ], m[1, ])
  sqrt(rowSums((m2 - m)^2))
}

test_that("geom_squares() builds and renders, with a legend key", {
  df <- data.frame(x = 1:3, y = 0, xend = 1:3, yend = c(1, 2, 1.5), g = c("a", "b", "c"))
  p <- ggplot(df, aes(x, y, xend = xend, yend = yend, colour = g)) + geom_squares()
  expect_no_error(ggplotGrob(p))
  key <- draw_key_squares(data.frame(colour = "red", alpha = NA, linewidth = 0.4,
                                     linetype = 1, fill = NA), list(), NULL)
  expect_s3_class(key, "rect")
  for (s in c("inward", "right", "left", "alternate")) {
    expect_no_error(ggplotGrob(ggplot(df, aes(x, y, xend = xend, yend = yend)) +
                                 geom_squares(side = s)))
  }
  expect_error(ggplotGrob(ggplot(df, aes(x, y, xend = xend, yend = yend)) +
                            geom_squares(side = "up")))
})

test_that("squares are square in mm, at any aspect ratio", {
  df <- data.frame(x = c(1, 5, 9), y = c(0, 0, 0), xend = c(1, 5, 9), yend = c(10, -40, 25))
  p <- ggplot(df, aes(x, y, xend = xend, yend = yend)) + geom_squares()
  for (size in list(c(100, 80), c(200, 40), c(40, 150))) {
    sg <- squares_grob(p, size[1], size[2])
    for (m in corners(sg)) {
      L <- side_lengths(m)
      expect_equal(L, rep(L[1], 4), tolerance = 1e-8)
      # right angles: the diagonals are equal
      expect_equal(sqrt(sum((m[3, ] - m[1, ])^2)), sqrt(sum((m[4, ] - m[2, ])^2)),
                   tolerance = 1e-8)
    }
  }
})

test_that("areas are proportional to the squared residuals; largest drawn first", {
  df <- data.frame(x = c(2, 5, 8), y = 0, xend = c(2, 5, 8), yend = c(1, -3, 2))
  sg <- squares_grob(ggplot(df, aes(x, y, xend = xend, yend = yend)) + geom_squares())
  area <- vapply(corners(sg), function(m) prod(side_lengths(m)[1:2]), numeric(1))
  expect_equal(area / area[1], c(9, 4, 1) / 9, tolerance = 1e-8)
})

test_that("zero residuals and zero weights draw nothing", {
  df <- data.frame(x = 1:3, y = 0, xend = 1:3, yend = c(1, 0, 2), w = c(1, 1, 0))
  sg <- squares_grob(ggplot(df, aes(x, y, xend = xend, yend = yend, weight = w)) +
                       geom_squares())
  expect_length(corners(sg), 1)
  df$yend <- 0
  sg <- squares_grob(ggplot(df, aes(x, y, xend = xend, yend = yend)) + geom_squares())
  expect_length(sg$children, 0)
})

test_that("side: right, left, and inward towards the middle of the panel", {
  df <- data.frame(x = c(1, 9), y = 0, xend = c(1, 9), yend = c(2, 2))
  p <- ggplot(df, aes(x, y, xend = xend, yend = yend))
  # x of the far side of each square, relative to its segment (drawn order: equal
  # areas, so data order)
  far_dx <- function(sg) vapply(corners(sg), function(m) m[3, 1] - m[2, 1], numeric(1))
  expect_true(all(far_dx(squares_grob(p + geom_squares(side = "right"))) > 0))
  expect_true(all(far_dx(squares_grob(p + geom_squares(side = "left"))) < 0))
  inw <- far_dx(squares_grob(p + geom_squares()))
  expect_gt(inw[1], 0)    # left point opens right
  expect_lt(inw[2], 0)    # right point opens left
  alt <- far_dx(squares_grob(p + geom_squares(side = "alternate")))
  expect_equal(sign(alt), c(1, -1))
  # a horizontal segment opens towards the middle, up or down
  dh <- data.frame(x = c(0, 0), y = c(0, 10), xend = c(3, 3), yend = c(0, 10))
  sg <- squares_grob(ggplot(dh, aes(x, y, xend = xend, yend = yend)) + geom_squares())
  far_dy <- vapply(corners(sg), function(m) m[3, 2] - m[2, 2], numeric(1))
  expect_equal(sign(far_dy), c(1, -1))
})

test_that("weights give rectangles |e| by w|e|", {
  df <- data.frame(x = c(2, 8), y = 0, xend = c(2, 8), yend = c(1, 1), w = c(1, 3))
  sg <- squares_grob(ggplot(df, aes(x, y, xend = xend, yend = yend, weight = w)) +
                       geom_squares())
  L <- lapply(corners(sg), side_lengths)   # w = 3 drawn first (larger)
  expect_equal(L[[1]][2] / L[[1]][1], 3, tolerance = 1e-8)
  expect_equal(L[[2]][2] / L[[2]][1], 1, tolerance = 1e-8)
  expect_equal(L[[1]][1], L[[2]][1], tolerance = 1e-8)
})

test_that("geom_residual_squares() gives lm's fit, and rss is the (weighted) RSS", {
  ld <- layer_data(ggplot(d, aes(x, y)) + geom_residual_squares(method = lm, formula = y ~ x))
  fit <- lm(y ~ x, data = d)
  expect_equal(ld$y, unname(fitted(fit)))
  expect_equal(ld$yend, d$y)
  expect_equal(ld$rss, rep(sum(resid(fit)^2), nrow(d)))

  d$w <- rep(c(1, 3), length.out = 9)
  ld <- layer_data(ggplot(d, aes(x, y, weight = w)) +
                     geom_residual_squares(method = lm, formula = y ~ x))
  fit <- lm(y ~ x, data = d, weights = w)
  expect_equal(ld$y, unname(fitted(fit)))
  expect_equal(ld$rss[1], sum(d$w * resid(fit)^2))
  expect_equal(ld$weight, d$w)
})

test_that("rss is computed per group and per panel; squares work in facets", {
  p <- ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
    geom_residual_squares(method = lm, formula = y ~ x) + facet_wrap(~am)
  expect_no_error(ggplotGrob(p))
  ld <- layer_data(p)
  by_hand <- sapply(split(mtcars, list(mtcars$cyl, mtcars$am)), function(s)
    sum(resid(lm(mpg ~ wt, data = s))^2))
  got <- tapply(ld$rss, list(ld$group, ld$PANEL), unique)
  expect_equal(sort(as.vector(got[!is.na(got)])), sort(unname(by_hand)))
  # the springs' and strings' stats have rss too
  ld <- layer_data(ggplot(d, aes(x, y)) + geom_residual_springs(method = lm, formula = y ~ x))
  expect_equal(ld$rss[1], sum(resid(lm(y ~ x, data = d))^2))
})

test_that("fill.alpha fades a given fill too; the alpha aesthetic overrides it", {
  df <- data.frame(x = 1, y = 0, xend = 1, yend = 1)
  p <- ggplot(df, aes(x, y, xend = xend, yend = yend))
  fill_rgba <- function(...) {
    sg <- squares_grob(p + geom_squares(...))
    unname(grDevices::col2rgb(sg$children$square$gp$fill, alpha = TRUE)[, 1])
  }
  expect_equal(fill_rgba(fill = "blue", fill.alpha = 0.5), c(0, 0, 255, 128), tolerance = 1)
  expect_equal(fill_rgba(fill = "blue"), c(0, 0, 255, round(0.12 * 255)), tolerance = 1)
  expect_equal(fill_rgba(fill = "blue", fill.alpha = 1), c(0, 0, 255, 255))
  expect_equal(fill_rgba(fill = "blue", alpha = 0.8), c(0, 0, 255, 204), tolerance = 1)
  expect_equal(fill_rgba(colour = "red", alpha = 0.8), c(255, 0, 0, 204), tolerance = 1)
  # a mapped fill is faded too
  ld_fill <- function(q) {
    sg <- squares_grob(q)
    grDevices::col2rgb(sg$children$square$gp$fill, alpha = TRUE)["alpha", ]
  }
  q <- ggplot(d, aes(x, y)) +
    geom_residual_squares(aes(fill = after_stat(side)), method = lm, formula = y ~ x)
  expect_true(all(abs(ld_fill(q) - 0.12 * 255) <= 1))
  # the legend key follows the same rule, at least 0.25
  key <- draw_key_squares(data.frame(colour = "black", fill = "blue", alpha = NA,
                                     linewidth = 0.4, linetype = 1), list(fill.alpha = 0.5), NULL)
  expect_equal(unname(grDevices::col2rgb(key$gp$fill, alpha = TRUE)[, 1]), c(0, 0, 255, 128),
               tolerance = 1)
})

test_that("fill: NA gives colour faded to fill.alpha; fill by side", {
  df <- data.frame(x = 1, y = 0, xend = 1, yend = 1)
  sg <- squares_grob(ggplot(df, aes(x, y, xend = xend, yend = yend)) +
                       geom_squares(colour = "red", fill.alpha = 0.5))
  rgba <- grDevices::col2rgb(sg$children$square$gp$fill, alpha = TRUE)
  expect_equal(unname(rgba[, 1]), c(255, 0, 0, 128), tolerance = 1)
  p <- ggplot(d, aes(x, y)) +
    geom_residual_squares(aes(fill = after_stat(side)), method = lm, formula = y ~ x)
  expect_equal(length(unique(layer_data(p)$fill)), 2)
  expect_no_error(ggplotGrob(p))
})
