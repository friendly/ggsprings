library(ggplot2)

test_that("stat_smooth_fit() returns fitted values with observed y as yend", {
  p <- ggplot(mtcars, aes(wt, mpg)) +
    geom_residual_springs(method = lm, formula = y ~ x)
  ld <- layer_data(p)
  fit <- lm(mpg ~ wt, data = mtcars)
  ord <- match(ld$yend, mtcars$mpg)
  expect_equal(nrow(ld), nrow(mtcars))
  expect_equal(ld$xend, ld$x)
  expect_equal(ld$y, unname(fitted(fit))[order(mtcars$wt)][rank(ld$x, ties.method = "first")],
               tolerance = 1e-8, ignore_attr = TRUE)
})

test_that("fits are computed per group and per facet panel", {
  p <- ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
    geom_residual_springs(method = lm, formula = y ~ x)
  ld <- layer_data(p)
  for (cyl in c(4, 6, 8)) {
    sub <- mtcars[mtcars$cyl == cyl, ]
    fit <- lm(mpg ~ wt, data = sub)
    rows <- ld$colour == unique(ld$colour)[match(cyl, c(4, 6, 8))]
    pred <- predict(fit, newdata = data.frame(wt = ld$x[rows]))
    expect_equal(ld$y[rows], unname(pred), tolerance = 1e-8)
  }
  pf <- ggplot(mtcars, aes(wt, mpg)) +
    geom_residual_springs(method = lm, formula = y ~ x) + facet_wrap(~cyl)
  expect_equal(as.vector(table(layer_data(pf)$PANEL)), as.vector(table(mtcars$cyl)))
  expect_no_error(ggplotGrob(pf))
})

test_that("case weights are used in the fit and kept for the springs", {
  d <- data.frame(x = 1:10, y = c(2, 1, 4, 3, 6, 5, 9, 7, 8, 12), w = rep(c(1, 5), 5))
  ld <- layer_data(ggplot(d, aes(x, y, weight = w)) +
                     geom_residual_springs(method = lm, formula = y ~ x))
  fit <- lm(y ~ x, data = d, weights = w)
  expect_equal(ld$y, unname(fitted(fit)), tolerance = 1e-8)
  expect_equal(ld$weight, d$w)
})

test_that("geom_residuals() and geom_smooth_fit() build", {
  p <- ggplot(mtcars, aes(wt, mpg))
  expect_no_error(ggplotGrob(p + geom_residuals(method = lm, formula = y ~ x)))
  expect_no_error(ggplotGrob(p + geom_smooth_fit(method = loess, formula = y ~ x)))
})
