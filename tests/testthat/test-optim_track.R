test_that("one-dim optim track works", {
  f <- function(x) 5*x^4 + 4*x^3 + x^2 + 3*x + 2
  gradient <- function(x) 20*x^3 + 12*x^2 + 2*x + 3
  track <- optim_track(
    f = f,
    p = 5,
    gradient = gradient,
    method = "Brent",
    lower = -10,
    upper = 10
  )
  checkmate::expect_tibble(track, ncols = 6)
  checkmate::expect_class(summary(track), "summary.trackopt")
  skip_if_not_installed("ggplot2")
  checkmate::expect_class(ggplot2::autoplot(track), "ggplot")
})

test_that("two-dim optim track works", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  oeli::quiet(
    track <- optim_track(f = himmelblau, p = c(0, 0), verbose = TRUE)
  )
  checkmate::expect_tibble(track, ncols = 6)
  checkmate::expect_class(summary(track), "summary.trackopt")
  skip_if_not_installed("ggplot2")
  checkmate::expect_class(ggplot2::autoplot(track), "ggplot")
})

test_that("optim track is the path of optim", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  for (method in c("Nelder-Mead", "BFGS", "CG", "L-BFGS-B")) {
    track <- optim_track(
      f = himmelblau, p = c(0, 0), method = method, tolerance = 0
    )
    out <- stats::optim(c(0, 0), himmelblau, method = method, hessian = TRUE)
    expect_identical(track$parameter[[nrow(track)]], out$par)
    expect_identical(track$hessian[[nrow(track)]], out$hessian)
    expect_identical(track$iteration, as.numeric(seq_len(nrow(track)) - 1))
    expect_identical(track$value, sapply(track$parameter, himmelblau))
    expect_equal(track$value[nrow(track)], out$value)
    expect_true(all(diff(track$value) < 0))
    path <- list(c(0, 0))
    for (limit in 1:12) {
      out <- stats::optim(
        par = c(0, 0),
        fn = himmelblau,
        method = method,
        control = list(maxit = limit)
      )
      path <- c(path, list(out$par))
    }
    path <- path[!duplicated(path)]
    expect_identical(track$parameter[seq_along(path)], path)
  }
})

test_that("optim track with method SANN works", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  set.seed(1)
  track <- optim_track(
    f = himmelblau, p = c(0, 0), method = "SANN", iterations_max = 50
  )
  set.seed(1)
  again <- optim_track(
    f = himmelblau, p = c(0, 0), method = "SANN", iterations_max = 50
  )
  expect_identical(track$parameter, again$parameter)
  expect_gt(nrow(track), 2)
  expect_true(all(diff(track$value) < 0))
  expect_equal(track$value, sapply(track$parameter, himmelblau))
})

test_that("optim track with method Brent works", {
  sphere <- function(x) sum((x - 1)^2)
  track <- optim_track(
    f = sphere, p = 5, method = "Brent", lower = -10, upper = 10
  )
  out <- stats::optim(5, sphere, method = "Brent", lower = -10, upper = 10)
  expect_identical(track$parameter, c(5, out$par))
  expect_equal(track$value, c(16, out$value))
  expect_warning(
    track <- optim_track(f = sphere, p = 5, method = "Brent"),
    "Optimization failed"
  )
  expect_identical(nrow(track), 1L)
  expect_identical(track$value, 16)
})

test_that("optim track for maximization works", {
  negative_sphere <- function(x) -sum(c(1, 2) * (x - c(1, -1))^2)
  track <- optim_track(
    f = negative_sphere, p = c(0, 0), method = "BFGS", minimize = FALSE,
    tolerance = 0
  )
  expect_equal(track$parameter[[nrow(track)]], c(1, -1), tolerance = 1e-4)
  expect_true(all(diff(track$value) > 0))
  for (row in 2:nrow(track)) {
    expect_equal(track$hessian[[row]], diag(c(-2, -4)), tolerance = 1e-4)
  }
})

test_that("optim track with bounds works", {
  sphere <- function(x) sum((x - 1)^2)
  track <- optim_track(
    f = sphere, p = c(0, 0), method = "L-BFGS-B", lower = -1, upper = 0.5,
    tolerance = 0
  )
  expect_equal(track$parameter[[nrow(track)]], c(0.5, 0.5))
})

test_that("optim track issues warnings once", {
  sphere <- function(x) sum((x - 1)^2)
  warnings <- capture_warnings(
    track <- optim_track(f = sphere, p = 5, method = "Nelder-Mead")
  )
  expect_gt(nrow(track), 3)
  expect_length(warnings, 1)
})

test_that("input checks for optim_track work", {
  sphere <- function(x) sum((x - 1)^2)
  expect_error(
    optim_track(f = sphere, p = c(0, 0), method = "L-BFGS-B", lower = NA),
    "Input `lower` is bad"
  )
  expect_error(
    optim_track(f = sphere, p = c(0, 0), method = "L-BFGS-B", upper = NA),
    "Input `upper` is bad"
  )
  expect_error(
    optim_track(f = sphere, p = c(0, 0), method = "L-BFGS-B", lower = 1:3),
    "Input `lower` is bad"
  )
  expect_error(
    optim_track(f = sphere, p = c(0, 0), method = "L-BFGS-B", lower = 1),
    "Must respect lower limit"
  )
  expect_error(
    optim_track(f = sphere, p = c(0, 0), method = "L-BFGS-B", upper = -1),
    "Must respect upper limit"
  )
  expect_error(
    optim_track(f = sphere, p = c(0, 0), method = "Newton"),
    "Input `method` is bad"
  )
  expect_error(
    optim_track(f = sphere, p = c(0, 0), method = c("BFGS", "CG")),
    "Input `method` is bad"
  )
  expect_error(
    optim_track(f = sphere, p = c(0, 0), control = 1),
    "Input `control` is bad"
  )
  expect_identical(
    optim_track(f = sphere, p = c(0, 0), method = "BF")$parameter,
    optim_track(f = sphere, p = c(0, 0), method = "BFGS")$parameter
  )
  expect_identical(
    optim_track(f = sphere, p = c(0, 0))$parameter,
    optim_track(f = sphere, p = c(0, 0), method = "Nelder-Mead")$parameter
  )
})
