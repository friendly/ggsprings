library(ggplot2)

spring_children <- function(p, layer = 1, panel = 1) {
  # draw the panel grob through the layer (so its params are used) and
  # return the polyline built by makeContent()
  b <- ggplot_build(p)
  g <- b$plot$layers[[layer]]$draw_geom(b$data[[layer]], b$layout)[[panel]]
  grid::makeContent(g)$children[["spring"]]
}

# number of points in each piece of the polyline (one id per piece)
piece_lengths <- function(line) rle(as.vector(line$id))$lengths

df <- data.frame(
  x = c(1, 2, 3), y = c(1, 5, 2),
  xend = c(2, 2, 6), yend = c(4, 1, 2),
  g = c("a", "b", "a")
)

test_that("geom_spring() has the expected defaults and aesthetics", {
  expect_equal(GeomSpring$default_aes$diameter, 3)
  expect_equal(GeomSpring$default_aes$coils, 10)
  expect_equal(GeomSpring$default_aes$weight, 1)
  ld <- layer_data(ggplot(df, aes(x, y, xend = xend, yend = yend)) +
                     geom_spring(aes(coils = c(2, 4, 6)), diameter = 5))
  expect_equal(ld$coils, c(2, 4, 6))
  expect_equal(ld$diameter, rep(5, 3))
})

test_that("geom_spring() passes n through to the drawing", {
  p <- ggplot(df, aes(x, y, xend = xend, yend = yend)) +
    geom_spring(n = 10, coils = 3, shape = "wave")
  expect_equal(piece_lengths(spring_children(p)), rep(31L, 3))
})

test_that("zero-length springs are dropped, not an error", {
  d0 <- rbind(df[1:2, ], data.frame(x = 4, y = 4, xend = 4, yend = 4, g = "a"))
  p <- ggplot(d0, aes(x, y, xend = xend, yend = yend)) + geom_spring()
  expect_length(piece_lengths(spring_children(p)), 2)
  expect_no_error(ggplotGrob(p))
})

test_that("geom_spring() works with groups, facets and coord_flip", {
  p <- ggplot(df, aes(x, y, xend = xend, yend = yend, colour = g)) +
    geom_spring(aes(weight = c(1, 2, 4)))
  expect_no_error(ggplotGrob(p))
  expect_no_error(ggplotGrob(p + facet_wrap(~g, scales = "free")))
  expect_no_error(ggplotGrob(p + coord_flip()))
})

test_that("coils have the same physical size in every facet panel", {
  # Different x ranges per panel: the coil diameter in mm must not depend on them.
  d2 <- data.frame(x = c(0, 0), y = c(0, 0), xend = c(1, 100), yend = c(1, 100),
                   f = c("narrow", "wide"))
  p <- ggplot(d2, aes(x, y, xend = xend, yend = yend)) +
    geom_spring(diameter = 4) + facet_wrap(~f, scales = "free")
  b <- ggplot_build(p)
  widths <- vapply(1:2, function(i) {
    g <- b$plot$layers[[1]]$draw_geom(b$data[[1]], b$layout)[[i]]
    grid::pushViewport(grid::viewport(width = grid::unit(50, "mm"),
                                      height = grid::unit(50, "mm")))
    on.exit(grid::popViewport())
    line <- grid::makeContent(g)$children[["spring"]]
    x <- grid::convertX(line$x, "mm", valueOnly = TRUE)
    y <- grid::convertY(line$y, "mm", valueOnly = TRUE)
    # distance of each point from the spring axis (the line y = x in mm here)
    max(abs(x - y)) / sqrt(2)
  }, numeric(1))
  expect_equal(widths[1], widths[2], tolerance = 0.05)
  expect_lte(widths[1], 2 + 1e-6)
})

test_that("geom_spring() checks its shape", {
  expect_error(geom_spring(shape = "spiral"), "should be one of")
  for (shape in c("zigzag", "wave", "coil")) {
    p <- ggplot(df, aes(x, y, xend = xend, yend = yend)) + geom_spring(shape = shape)
    expect_no_error(ggplotGrob(p))
  }
})

test_that("the legend key is a spring", {
  key <- draw_key_spring(data.frame(colour = "red", linewidth = 1, alpha = NA),
                         list(), c(10, 10))
  expect_s3_class(key, "springGrob")
})

test_that("stiffer springs (larger weight) have fewer coils, at least one", {
  expect_equal(ggsprings:::spring_coils(10, c(1, 2, 5, 20)), c(10, 5, 2, 1))
  # weak springs: capped at 5 * coils
  expect_equal(ggsprings:::spring_coils(10, c(0.5, 0.2, 0.01, 0)), c(20, 50, 50, 50))
  d1 <- data.frame(x = 0, y = c(0, 1), xend = 10, yend = c(0, 1), w = c(1, 5))
  p <- ggplot(d1, aes(x, y, xend = xend, yend = yend)) +
    geom_spring(aes(weight = w), coils = 10, shape = "zigzag")
  # zigzag has 4 points per coil: 10 coils -> 41 points; 2 coils -> 9 points
  expect_equal(piece_lengths(spring_children(p)), c(41L, 9L))
})

test_that("an outline is drawn under each spring, just before it", {
  p <- ggplot(df, aes(x, y, xend = xend, yend = yend)) +
    geom_spring(n = 10, coils = 3, shape = "wave", linewidth = 1,
                outline.colour = "red", outline.linewidth = 0.5)
  line <- spring_children(p)
  # outline, spring, outline, spring, ...: the same path twice per spring
  expect_equal(piece_lengths(line), rep(31L, 6))
  expect_equal(line$gp$col[c(1, 3, 5)], rep("red", 3))
  expect_equal(line$gp$lwd[1] - line$gp$lwd[2], 2 * 0.5 * .pt)
  # no outline by default
  p0 <- ggplot(df, aes(x, y, xend = xend, yend = yend)) + geom_spring()
  expect_length(piece_lengths(spring_children(p0)), 3)
})

test_that("a helix is split into faded back runs and front runs", {
  p <- ggplot(df[1, ], aes(x, y, xend = xend, yend = yend)) +
    geom_spring(shape = "helix", coils = 4, colour = "black", back.alpha = 0.5)
  line <- spring_children(p)
  col <- line$gp$col
  # back runs faded to half alpha, front runs in full colour
  alpha <- grDevices::col2rgb(col, alpha = TRUE)[4, ]
  expect_setequal(unique(alpha), c(255, 127))
  expect_gt(length(col), 6)
  # all the back runs of a spring are drawn before its front runs
  nback <- sum(alpha == 127)
  expect_true(all(alpha[seq_len(nback)] == 127))
})

test_that("arrows are drawn on the end of each spring", {
  p <- ggplot(df, aes(x, y, xend = xend, yend = yend)) +
    geom_spring(arrow = grid::arrow(), outline.colour = "white")
  b <- ggplot_build(p)
  g <- b$plot$layers[[1]]$draw_geom(b$data[[1]], b$layout)[[1]]
  kids <- grid::makeContent(g)$children
  expect_named(kids, c("spring", "arrow"))
  expect_null(kids$spring$arrow)
  expect_s3_class(kids$arrow$arrow, "arrow")
})
