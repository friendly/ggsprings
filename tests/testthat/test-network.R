test_that("spring_network() normalizes and checks edges", {
  net <- spring_network(rbind(c(2, 1), c(1, 2), c(3, 2)),
                        x0 = rbind(c(0, 0), c(1, 0), c(0, 1)))
  expect_s3_class(net, "spring_network")
  expect_equal(net$n, 3L)
  expect_equal(unname(net$edges), rbind(c(1L, 2L), c(2L, 3L)))
  expect_equal(net$mass, c(1, 1, 1))
  expect_output(print(net), "3 masses, 2 springs")

  expect_error(spring_network(rbind(c(1, 1))), "itself")
  expect_error(spring_network(rbind(c(1, 2.5))), "whole numbers")
  expect_error(spring_network(rbind(c(1, 4)), n = 3), "larger than")
  expect_error(spring_network(rbind(c(1, 2)), x0 = rbind(c(0, 0), c(0, 0))), "same position")
  expect_error(spring_network(rbind(c(1, 2)), mass = c(1, -1)), "positive")
  expect_error(spring_network(rbind(c(1, 2)), mass = 1:3), "one for each")
})

test_that("random_spring_network() gives every mass at least min_degree springs", {
  set.seed(1)
  net <- random_spring_network(n = 15, min_degree = 3, size = 2)
  deg <- tabulate(net$edges, nbins = 15)
  expect_true(all(deg >= 3))
  expect_true(all(net$x0 >= 0 & net$x0 <= 2))
  expect_error(random_spring_network(n = 3, min_degree = 3), "less than")
})

test_that("two masses on a spring settle where the spring balances the repulsion", {
  x0 <- rbind(c(0, 0), c(3, 0))
  net <- spring_network(rbind(c(1, 2)), x0 = x0)
  # no repulsion: the spring comes to its rest length
  sim <- simulate_network(net, q = 0, steps = 20000, tol = 1e-8)
  expect_true(sim$converged)
  expect_equal(network_springs(sim, "last")$length, 1, tolerance = 1e-6)
  # with repulsion: k (d - d0) = q / d^2
  q <- 0.05
  d <- uniroot(function(d) (d - 1) - q / d^2, c(1, 2), tol = 1e-12)$root
  sim <- simulate_network(net, q = q, steps = 20000, tol = 1e-8)
  expect_equal(network_springs(sim, "last")$length, d, tolerance = 1e-6)
  # unequal masses: the same equilibrium length
  net2 <- spring_network(rbind(c(1, 2)), x0 = x0, mass = c(1, 4))
  sim2 <- simulate_network(net2, q = q, steps = 40000, tol = 1e-8)
  expect_true(sim2$converged)
  expect_equal(network_springs(sim2, "last")$length, d, tolerance = 1e-6)
})

test_that("simulate_network() records steps and the energy falls", {
  set.seed(42)
  net <- random_spring_network(n = 10)
  sim <- simulate_network(net, steps = 500, every = 10, tol = 0)
  expect_s3_class(sim, "spring_network_sim")
  expect_false(sim$converged)
  expect_equal(sim$steps, 500)
  expect_equal(unique(sim$positions$step), seq(0, 500, by = 10))
  expect_output(print(sim), "Still moving after 500 steps")

  sp <- network_springs(sim, steps = c(0, 500))
  expect_equal(nrow(sp), 2 * nrow(net$edges))
  expect_named(sp, c("step", "time", "spring", "from", "to", "x", "y", "xend", "yend",
                     "k", "d0", "length", "stretch"))
  expect_equal(sp$stretch, sp$length - 1)
  expect_equal(nrow(network_masses(sim, "last")), 10)
  expect_warning(network_springs(sim, steps = c(0, 5)), "not recorded")
  expect_error(network_springs(sim, steps = 5) |> suppressWarnings(), "None")

  en <- network_energy(sim)
  expect_equal(en$total, en$kinetic + en$spring + en$repulsion)
  expect_lt(en$total[nrow(en)], en$total[1])
  expect_true(all(diff(en$total) < 1e-6))
})

test_that("simulate_network() checks its arguments", {
  net <- spring_network(rbind(c(1, 2)), x0 = rbind(c(0, 0), c(1, 0)))
  expect_error(simulate_network(list()), "spring network")
  expect_error(simulate_network(net, k = 0), "positive")
  expect_error(simulate_network(net, k = 1:2), "one for each")
  expect_error(simulate_network(net, dt = 0), "dt")
  expect_error(simulate_network(net, steps = 1.5), "whole number")
  expect_error(simulate_network(net, dt = 10, steps = 200, damping = 0), "unstable")
})
