test_that("one-dim nlm track works", {
  f <- function(x) 5*x^4 + 4*x^3 + x^2 + 3*x + 2
  gradient <- function(x) 20*x^3 + 12*x^2 + 2*x + 3
  hessian <- function(x) matrix(60*x^2 + 24*x + 2, 1, 1)
  track <- nlm_track(f = f, p = 2, gradient = gradient, hessian = hessian)
  checkmate::expect_tibble(track, ncols = 7)
  checkmate::expect_class(summary(track), "summary.trackopt")
  skip_if_not_installed("ggplot2")
  checkmate::expect_class(ggplot2::autoplot(track), "ggplot")
})

test_that("two-dim nlm track works", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  oeli::quiet(
    track <- nlm_track(f = himmelblau, p = c(0, 0), verbose = TRUE)
  )
  checkmate::expect_tibble(track, ncols = 7)
  checkmate::expect_class(summary(track), "summary.trackopt")
  skip_if_not_installed("ggplot2")
  checkmate::expect_class(ggplot2::autoplot(track), "ggplot")
})

test_that("deals gracefully with errors", {
  f <- function(x) {
    if (x < -1) stop("my error")
    x
  }
  expect_warning(
    track <- nlm_track(f = f, p = 2, minimize = TRUE),
    "Optimization failed: Function evaluation threw an error: my error"
  )
  checkmate::expect_tibble(track, ncols = 7)
  checkmate::expect_class(summary(track), "summary.trackopt")
  expect_gt(nrow(track), 1)
  expect_false(anyNA(track$value))
  expect_false(anyNA(track$parameter))
  expect_true(all(track$parameter >= -1))
  expect_identical(summary(track)$end_value, track$value[nrow(track)])
  skip_if_not_installed("ggplot2")
  checkmate::expect_class(ggplot2::autoplot(track), "ggplot")
  expect_silent(ggplot2::ggplot_build(ggplot2::autoplot(track)))
})

test_that("nlm track is the path of nlm", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  rosenbrock <- function(x) 100 * (x[2] - x[1]^2)^2 + (1 - x[1])^2
  functions <- list(himmelblau, rosenbrock)
  initials <- list(c(0, 0), c(-1.2, 1))
  for (i in 1:2) {
    f <- functions[[i]]
    p <- initials[[i]]
    track <- nlm_track(f = f, p = p, tolerance = 0)
    out <- stats::nlm(f, p)
    expect_identical(track$iteration, as.numeric(0:out$iterations))
    for (iteration in seq_len(out$iterations)) {
      expect_identical(
        track$parameter[[iteration + 1]],
        stats::nlm(f, p, iterlim = iteration)$estimate
      )
    }
    expect_identical(track$parameter[[1]], p)
    expect_identical(track$gradient[[nrow(track)]], out$gradient)
    expect_identical(track$value, sapply(track$parameter, f))
    expect_equal(track$value[nrow(track)], out$minimum)
    expect_equal(track$step, c(0, diff(track$value)))
    expect_true(all(track$seconds >= 0))
  }
})

test_that("nlm track ends by tolerance or iteration limit", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  complete <- nlm_track(f = himmelblau, p = c(0, 0), tolerance = 0)
  track <- nlm_track(f = himmelblau, p = c(0, 0), tolerance = 1)
  n <- nrow(track)
  expect_lt(n, nrow(complete))
  expect_identical(track$parameter, complete$parameter[seq_len(n)])
  expect_lt(abs(track$step[n]), 1)
  expect_true(all(abs(track$step[-c(1, n)]) >= 1))
  track <- nlm_track(f = himmelblau, p = c(0, 0), iterations_max = 3)
  expect_identical(track$parameter, complete$parameter[1:4])
  track <- nlm_track(f = himmelblau, p = c(0, 0), iterations_max = 0)
  expect_identical(nrow(track), 1L)
  expect_identical(summary(track)$iterations, 0)
  track <- nlm_track(f = himmelblau, p = c(3, 2))
  expect_identical(nrow(track), 1L)
  expect_identical(track$parameter[[1]], c(3, 2))
})

test_that("nlm track for maximization works", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  gradient <- function(x) {
    c(
      4 * x[1] * (x[1]^2 + x[2] - 11) + 2 * (x[1] + x[2]^2 - 7),
      2 * (x[1]^2 + x[2] - 11) + 4 * x[2] * (x[1] + x[2]^2 - 7)
    )
  }
  hessian <- function(x) {
    matrix(
      c(
        12 * x[1]^2 + 4 * x[2] - 42, 4 * x[1] + 4 * x[2],
        4 * x[1] + 4 * x[2], 12 * x[2]^2 + 4 * x[1] - 26
      ),
      nrow = 2
    )
  }
  negative <- function(x) -himmelblau(x)
  minimized <- nlm_track(f = himmelblau, p = c(0, 0), iterations_max = 3)
  maximized <- nlm_track(
    f = negative, p = c(0, 0), iterations_max = 3, minimize = FALSE
  )
  expect_identical(maximized$parameter, minimized$parameter)
  expect_identical(maximized$value, -minimized$value)
  for (row in 2:4) {
    x <- maximized$parameter[[row]]
    expect_equal(maximized$gradient[[row]], -gradient(x), tolerance = 1e-4)
    expect_equal(maximized$hessian[[row]], -hessian(x), tolerance = 1e-2)
    expect_equal(minimized$gradient[[row]], gradient(x), tolerance = 1e-4)
    expect_equal(minimized$hessian[[row]], hessian(x), tolerance = 1e-2)
  }
  track <- nlm_track(
    f = negative, p = c(0, 0), iterations_max = 2, minimize = FALSE,
    gradient = function(x) -gradient(x), hessian = function(x) -hessian(x)
  )
  expect_identical(track$gradient[[1]], -gradient(c(0, 0)))
  expect_identical(track$hessian[[1]], -hessian(c(0, 0)))
  x <- track$parameter[[3]]
  expect_equal(track$gradient[[3]], -gradient(x))
  expect_equal(track$hessian[[3]], -hessian(x), tolerance = 1e-2)
})

test_that("nlm track prints progress", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  messages <- capture_messages(
    output <- utils::capture.output(
      track <- nlm_track(
        f = himmelblau, p = c(0, 0), iterations_max = 2, verbose = TRUE
      )
    )
  )
  expect_identical(
    output[which(output == "Parameter:") + 1],
    sapply(track$parameter, function(x) utils::capture.output(print(x)))
  )
  expect_identical(
    output[which(output == "Function value:") + 1],
    sapply(track$value, function(x) utils::capture.output(print(x)))
  )
  expect_identical(
    output[which(output == "Step:") + 1],
    sapply(track$step, function(x) utils::capture.output(print(x)))
  )
  expect_match(messages, "Start tracing `nlm\\(\\)`", all = FALSE)
  expect_match(messages, "Iteration limit of 2 reached", all = FALSE)
  messages <- capture_messages(
    utils::capture.output(
      nlm_track(
        f = himmelblau, p = c(0, 0), iterations_max = 0, verbose = TRUE
      )
    )
  )
  expect_match(messages, "Iteration limit of 0 reached", all = FALSE)
  messages <- capture_messages(
    utils::capture.output(
      nlm_track(f = himmelblau, p = c(0, 0), tolerance = 0, verbose = TRUE)
    )
  )
  expect_match(messages, "`nlm\\(\\)` has finished", all = FALSE)
  messages <- capture_messages(
    utils::capture.output(
      nlm_track(f = himmelblau, p = c(0, 0), verbose = TRUE)
    )
  )
  expect_match(
    messages, "Absolute change in function value < 1e-06",
    all = FALSE
  )
})

test_that("input checks for nlm_track work", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  expect_error(nlm_track(p = c(0, 0)), "Input `f` is bad")
  expect_error(nlm_track(f = himmelblau), "Input `p` is bad")
  expect_error(nlm_track(f = himmelblau, p = c(0, NA)), "Input `p` is bad")
  expect_error(nlm_track(f = himmelblau, p = "a"), "Input `p` is bad")
  expect_error(
    nlm_track(f = himmelblau, p = c(0, 0), gradient = 1),
    "Input `gradient` is bad"
  )
  expect_error(
    nlm_track(f = himmelblau, p = c(0, 0), iterations_max = -1),
    "Input `iterations_max` is bad"
  )
  expect_error(
    nlm_track(f = himmelblau, p = c(0, 0), tolerance = -1),
    "Input `tolerance` is bad"
  )
  expect_error(
    nlm_track(f = himmelblau, p = c(0, 0), minimize = NA),
    "Input `minimize` is bad"
  )
  expect_error(
    suppressWarnings(nlm_track(f = function(x) log(x), p = -1)),
    "The function value at `p` is bad"
  )
  expect_error(
    nlm_track(f = function(x) c(x, x), p = 1),
    "The function value at `p` is bad"
  )
})

test_that("nlm track with additional parameters works", {
  sphere <- function(x) sum(x^2)
  track <- nlm_track(f = sphere, p = c(a = 2L, b = 1L), iterations_max = 2)
  expect_identical(track$parameter[[1]], c(2, 1))
  expect_identical(nrow(track), 3L)
  track <- nlm_track(f = sphere, p = 2L, iterations_max = 2)
  expect_type(track$parameter, "double")
  expect_identical(track$parameter[1], 2)
  shifted <- function(shift, x) sum((x - shift)^2)
  track <- nlm_track(
    f = shifted, p = c(0, 0), target = "x", shift = c(1, -2), tolerance = 0
  )
  expect_equal(track$parameter[[nrow(track)]], c(1, -2), tolerance = 1e-4)
  separate <- function(a, b) (a - 1)^2 + (b + 2)^2
  expect_error(
    nlm_track(f = separate, p = c(0, 0), target = c("a", "b")),
    "Input `npar` is bad"
  )
  track <- nlm_track(
    f = separate, p = c(0, 0), target = c("a", "b"), npar = c(1, 1),
    tolerance = 0
  )
  expect_equal(track$parameter[[nrow(track)]], c(1, -2), tolerance = 1e-4)
})
