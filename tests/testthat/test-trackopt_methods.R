test_that("summary of a track works", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  track <- nlm_track(f = himmelblau, p = c(0, 0), tolerance = 0)
  out <- summary(track)
  expect_s3_class(out, "summary.trackopt")
  expect_identical(out$iterations, nrow(track) - 1)
  expect_identical(out$start_value, 170)
  expect_identical(out$end_value, track$value[nrow(track)])
  expect_identical(out$start_parameter, c(0, 0))
  expect_equal(out$end_parameter, c(3, 2), tolerance = 1e-4)
  expect_identical(out$seconds_total, sum(track$seconds))
  expect_output(print(out), paste("Iterations:", nrow(track) - 1))
  expect_output(print(out), "Initial parameter: 0, 0")
  expect_output(print(out), "Final parameter: 3, 2")
  expect_error(summary.trackopt(1), "Input `object` is bad")
})

test_that("summary of a track of evaluations works", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  track <- trackopt(
    f = himmelblau,
    p = c(0, 0),
    optimizer = optimizeR::Optimizer$new("stats::optim"),
    track = "evaluations"
  )
  out <- summary(track)
  expect_identical(out$iterations, nrow(track) - 1)
  expect_identical(out$evaluations, track$evaluation[nrow(track)])
  expect_output(print(out), paste("Evaluations:", out$evaluations))
  expect_null(summary(nlm_track(f = himmelblau, p = c(0, 0)))$evaluations)
})

test_that("autoplot of a two-dim track works", {
  skip_if_not_installed("ggplot2")
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  track <- nlm_track(f = himmelblau, p = c(0, 0), tolerance = 0)
  plot <- ggplot2::autoplot(track)
  expect_s3_class(plot, "ggplot")
  expect_silent(ggplot2::ggplot_build(plot))
  expect_identical(plot$labels$x, "x[1]")
  expect_identical(plot$labels$y, "x[2]")
  expect_identical(plot$labels$fill, "himmelblau(x)")
  expect_match(
    plot$labels$subtitle,
    paste0("Iteration: ", nrow(track) - 1, "\nGradient norm: ")
  )
  expect_match(plot$labels$subtitle, "\nHessian determinant: ")
  plot <- ggplot2::autoplot(track, iteration = 2)
  expect_identical(nrow(plot$data), 3L)
  expect_match(plot$labels$subtitle, "Iteration: 2\n")
  expect_identical(
    ggplot2::autoplot(track, iteration = 0)$labels$subtitle,
    "Iteration: 0"
  )
  plot <- ggplot2::autoplot(track, xlim = c(-1, 4), xlim2 = c(-2, 5))
  expect_silent(ggplot2::ggplot_build(plot))
  expect_identical(ggplot2::layer_scales(plot)$x$limits, c(-1, 4))
  expect_identical(ggplot2::layer_scales(plot)$y$limits, c(-2, 5))
  expect_error(
    ggplot2::autoplot(track, xlim = c(1, 0)),
    "Input `xlim` is bad"
  )
  expect_error(
    ggplot2::autoplot(track, xlim2 = c(1, 1)),
    "Input `xlim2` is bad"
  )
  expect_error(
    ggplot2::autoplot(track, iteration = 99),
    "Input `iteration` is bad"
  )
})

test_that("autoplot of a one-dim track works", {
  skip_if_not_installed("ggplot2")
  sphere <- function(x) sum((x - 1)^2)
  track <- nlm_track(f = sphere, p = 3, tolerance = 0)
  plot <- ggplot2::autoplot(track)
  expect_silent(ggplot2::ggplot_build(plot))
  expect_identical(plot$labels$x, "x")
  expect_identical(plot$labels$y, "sphere(x)")
  expect_match(plot$labels$subtitle, "\nGradient: ")
  expect_match(plot$labels$subtitle, "\nHessian: 2")
  track <- optim_track(f = sphere, p = 3, method = "BFGS")
  plot <- ggplot2::autoplot(track)
  expect_silent(ggplot2::ggplot_build(plot))
  expect_false(grepl("Gradient", plot$labels$subtitle))
  expect_match(plot$labels$subtitle, "\nHessian: 2")
  track <- nlm_track(f = function(x) sum((x - 1)^2), p = 3)
  expect_identical(ggplot2::autoplot(track)$labels$y, "f(x)")
})

test_that("autoplot of a track of evaluations works", {
  skip_if_not_installed("ggplot2")
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  track <- trackopt(
    f = himmelblau,
    p = c(0, 0),
    optimizer = optimizeR::Optimizer$new("stats::optim"),
    track = "evaluations"
  )
  plot <- ggplot2::autoplot(track)
  expect_silent(ggplot2::ggplot_build(plot))
  expect_identical(nrow(plot$data), nrow(track))
  expect_identical(plot$labels$fill, "himmelblau(x)")
  expect_identical(
    plot$labels$subtitle,
    paste("Iteration:", nrow(track) - 1)
  )
  expect_identical(nrow(ggplot2::autoplot(track, iteration = 4)$data), 5L)
})

test_that("autoplot of a track with a single point works", {
  skip_if_not_installed("ggplot2")
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  track <- nlm_track(f = himmelblau, p = c(3, 2))
  expect_identical(nrow(track), 1L)
  plot <- ggplot2::autoplot(track)
  expect_silent(ggplot2::ggplot_build(plot))
  expect_identical(ggplot2::layer_scales(plot)$x$limits, c(2, 4))
  expect_identical(ggplot2::layer_scales(plot)$y$limits, c(1, 3))
  track <- nlm_track(f = himmelblau, p = c(1, 1), iterations_max = 0)
  expect_identical(nrow(track), 1L)
  expect_silent(ggplot2::ggplot_build(ggplot2::autoplot(track)))
  track <- nlm_track(f = function(x) sum((x - 1)^2), p = 1)
  expect_identical(nrow(track), 1L)
  plot <- ggplot2::autoplot(track)
  expect_silent(ggplot2::ggplot_build(plot))
  expect_identical(ggplot2::layer_scales(plot)$x$limits, c(0, 2))
})

test_that("autoplot of a track with several target arguments works", {
  skip_if_not_installed("ggplot2")
  separate <- function(a, b) (a - 1)^2 + (b + 2)^2
  track <- nlm_track(
    f = separate, p = c(0, 0), target = c("a", "b"), npar = c(1, 1)
  )
  plot <- ggplot2::autoplot(track)
  expect_identical(plot$labels$x, "a")
  expect_identical(plot$labels$y, "b")
  expect_identical(plot$labels$fill, "separate(a, b)")
  expect_silent(ggplot2::ggplot_build(plot))
})

test_that("autoplot of a track with more than two parameters fails", {
  skip_if_not_installed("ggplot2")
  sphere <- function(x) sum((x - 1)^2)
  track <- nlm_track(f = sphere, p = c(0, 0, 0))
  expect_warning(
    plot <- ggplot2::autoplot(track),
    "not available for more than two parameters"
  )
  expect_null(plot)
})
