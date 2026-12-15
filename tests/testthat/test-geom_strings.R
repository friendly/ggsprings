library(ggplot2)

# a small data set whose LAD line passes through two observations (n = 9, so
# that tau * n is not a whole number for the taus used: unique rq solutions)
d <- data.frame(x = 1:9, y = c(1.2, 2.9, 2.1, 5.3, 4.4, 6.8, 6.0, 9.1, 8.3))

strings_grob <- function(p) {
  # the stringsGrob in the first panel, with its children made at draw time
  g <- ggplotGrob(p)
  panel <- g$grobs[[which(g$layout$name == "panel-1-1" | g$layout$name == "panel")[1]]]
  find <- function(x) {
    if (inherits(x, "stringsGrob")) return(x)
    for (ch in x$children) { r <- find(ch); if (!is.null(r)) return(r) }
    NULL
  }
  sg <- find(panel)
  grid::grid.newpage()
  vp <- grid::viewport(width = grid::unit(100, "mm"), height = grid::unit(80, "mm"))
  grid::pushViewport(vp)
  out <- grid::makeContent(sg)
  grid::popViewport()
  out
}

test_that("geom_strings() builds and renders, with a legend key", {
  df <- data.frame(x = 0, y = 1:3, xend = c(2, 3, 4), yend = 1:3, g = c("a", "b", "c"))
  p <- ggplot(df, aes(x, y, xend = xend, yend = yend, colour = g)) + geom_strings()
  expect_no_error(ggplotGrob(p))
  p2 <- ggplot(df, aes(x, y, xend = xend, yend = yend, weight = y)) +
    geom_strings(fill = "steelblue") + facet_wrap(~g)
  expect_no_error(ggplotGrob(p2))
  key <- draw_key_strings(data.frame(colour = "red", alpha = NA, linewidth = 0.5,
                                     linetype = 1, fill = NA, weight = 1), list(), NULL)
  expect_s3_class(key, "stringsGrob")
})

test_that("zero-length strings are drawn as filled rings, with no string or weight", {
  df <- data.frame(x = c(0, 0, 0), y = 1:3, xend = c(2, 0, 4), yend = 1:3)
  p <- ggplot(df, aes(x, y, xend = xend, yend = yend)) + geom_strings(colour = "black")
  sg <- strings_grob(p)
  expect_named(sg$children, c("string", "mass", "ring"), ignore.order = TRUE)
  expect_length(sg$children$string$x0, 2)
  ring_fill <- sg$children$ring$gp$fill
  expect_length(ring_fill, 3)
  expect_equal(sum(!is.na(ring_fill)), 1)
  expect_equal(grDevices::col2rgb(ring_fill[2]), grDevices::col2rgb("black"))
})

test_that("room.mm widens the scale limits; NA turns it off", {
  df <- data.frame(x = 0, y = 0, xend = 10, yend = 0)
  lim <- function(...) {
    b <- ggplot_build(ggplot(df, aes(x, y, xend = xend, yend = yend)) + geom_strings(...))
    b$layout$panel_params[[1]]$x.range
  }
  expect_gt(lim()[2], lim(room.mm = NA)[2])
  expect_gt(lim(room.mm = 50)[2], lim()[2])
})

test_that("geom_residual_strings() gives quantreg::rq's fit and tensions 2 * tau, 2 * (1 - tau)", {
  skip_if_not_installed("quantreg")
  for (tau in c(0.5, 0.2, 0.8)) {
    p <- ggplot(d, aes(x, y)) + geom_residual_strings(method.args = list(tau = tau))
    ld <- layer_data(p)
    fit <- quantreg::rq(y ~ x, tau = tau, data = d)
    expect_equal(ld$y, unname(fitted(fit)), tolerance = 1e-8)
    expect_equal(ld$yend, d$y)
    e <- ld$yend - ld$y
    expect_equal(ld$weight, ifelse(e > 0, 2 * tau, 2 * (1 - tau)))
  }
  # LAD: the default method, and every string pulls with 1
  ld <- layer_data(ggplot(d, aes(x, y)) + geom_residual_strings())
  expect_equal(ld$weight, rep(1, nrow(d)))
  # the line passes through (at least) two observations
  expect_gte(sum(abs(ld$yend - ld$y) < 1e-8), 2)
})

test_that("geom_residual_strings() uses case weights in the fit and in the tensions", {
  skip_if_not_installed("quantreg")
  d$w <- rep(c(1, 3), length.out = 9)
  ld <- layer_data(ggplot(d, aes(x, y, weight = w)) +
                     geom_residual_strings(method.args = list(tau = 0.25)))
  fit <- quantreg::rq(y ~ x, tau = 0.25, data = d, weights = w)
  expect_equal(ld$y, unname(fitted(fit)), tolerance = 1e-8)
  e <- ld$yend - ld$y
  expect_equal(ld$weight, d$w * ifelse(e > 0, 0.5, 1.5))
})

test_that("geom_residual_strings() works by group and in facets, with any method", {
  skip_if_not_installed("quantreg")
  p <- ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
    geom_residual_strings() + facet_wrap(~am)
  expect_no_error(ggplotGrob(p))
  ld <- layer_data(ggplot(mtcars, aes(wt, mpg)) + geom_residual_strings(method = lm))
  expect_equal(ld$weight, rep(1, nrow(mtcars)))
  expect_no_error(ggplotGrob(ggplot(mtcars, aes(wt, mpg)) + geom_residual_strings(method = lm)))
})

test_that("the computed variable side gives the sign of the residual, for strings and springs", {
  skip_if_not_installed("quantreg")
  p <- ggplot(d, aes(x, y)) +
    geom_residual_strings(aes(fill = after_stat(side)), method.args = list(tau = 0.8))
  ld <- layer_data(p)
  side <- layer_data(ggplot(d, aes(x, y)) + stat_smooth_fit(method = lm, formula = y ~ x))$side
  expect_s3_class(side, "factor")
  expect_equal(levels(side), c("above", "below"))
  ld2 <- layer_data(ggplot(d, aes(x, y)) + stat_smooth_fit(method = lm, formula = y ~ x))
  expect_equal(as.character(side), ifelse(ld2$yend > ld2$y, "above", "below"))
  # fill by side: two colours, matching the tensions (tau = 0.8: 1.6 above, 0.4 below)
  expect_equal(length(unique(ld$fill)), 2)
  expect_equal(tapply(ld$weight, ld$fill, unique) |> sort() |> unname() |> as.vector(),
               c(0.4, 1.6))
  expect_no_error(ggplotGrob(p))
  expect_no_error(ggplotGrob(ggplot(d, aes(x, y)) +
    geom_residual_springs(aes(colour = after_stat(side)), method = lm, formula = y ~ x)))
})
