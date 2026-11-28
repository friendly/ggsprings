test_that("create_spring() starts and ends at its endpoints", {
  s <- create_spring(1, 2, 7, 10, diameter = 0.5, coils = 6)
  expect_s3_class(s, "data.frame")
  expect_named(s, c("x", "y"))
  expect_equal(unname(unlist(s[1, ])), c(1, 2))
  expect_equal(unname(unlist(s[nrow(s), ])), c(7, 10))
})

test_that("coils stay within the spring diameter of its axis", {
  s <- create_spring(0, 0, 10, 0, diameter = 2, coils = 5)
  expect_true(all(abs(s$y) <= 1 + 1e-12))
})

test_that("number of points scales with coils and n", {
  expect_equal(nrow(create_spring(0, 0, 1, 1, coils = 4, n = 10)), 41)
})

test_that("zero-length springs give an empty data frame", {
  s <- create_spring(1, 1, 1, 1)
  expect_equal(nrow(s), 0)
  expect_named(s, c("x", "y"))
})

test_that("create_spring() validates its arguments", {
  expect_error(create_spring(0, 0, 1, 1, diameter = 0), "diameter")
  expect_error(create_spring(0, 0, 1, 1, diameter = -1), "diameter")
  expect_error(create_spring(0, 0, 1, 1, coils = 0), "coils")
  expect_error(create_spring(0, 0, 1, 1, n = 0), "`n`")
  expect_error(create_spring(0, 0, 1, c(1, 2)), "single")
})

test_that("stretched springs are waves; compressed springs loop back", {
  # along a horizontal spring, x never decreases once the pitch is large
  stretched <- create_spring(0, 0, 100, 0, diameter = 2, coils = 5)
  expect_true(all(diff(stretched$x) >= -1e-9))
  # a compressed spring doubles back on itself
  compressed <- create_spring(0, 0, 5, 0, diameter = 2, coils = 5)
  expect_true(any(diff(compressed$x) < 0))
})
