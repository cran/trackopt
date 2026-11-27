test_that("trackopt works", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  optimizer <- optimizeR::Optimizer$new("stats::nlminb")
  oeli::quiet(
    track <- trackopt(
      f = himmelblau, p = c(0, 0), optimizer = optimizer, verbose = TRUE
    )
  )
  checkmate::expect_tibble(track, ncols = 7)
  checkmate::expect_class(summary(track), "summary.trackopt")
  expect_identical(optimizer$arguments, list())
  skip_if_not_installed("ggplot2")
  checkmate::expect_class(ggplot2::autoplot(track), "ggplot")
})

test_that("trackopt iterations are the path of nlminb", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  track <- trackopt(
    f = himmelblau,
    p = c(0, 0),
    optimizer = optimizeR::Optimizer$new("stats::nlminb"),
    tolerance = 0
  )
  iterations <- stats::nlminb(c(0, 0), himmelblau)$iterations
  expect_identical(track$iteration, as.numeric(0:iterations))
  for (iteration in seq_len(iterations)) {
    out <- stats::nlminb(
      start = c(0, 0),
      objective = himmelblau,
      control = list(iter.max = iteration)
    )
    expect_identical(track$parameter[[iteration + 1]], out$par)
  }
  expect_identical(track$value, sapply(track$parameter, himmelblau))
  expect_equal(track$step, c(0, diff(track$value)))
  expect_identical(track$gradient, rep(NA_real_, nrow(track)))
  expect_identical(track$hessian, rep(NA_real_, nrow(track)))
})

test_that("trackopt iterations are the path of ucminf", {
  skip_if_not_installed("ucminf")
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  track <- trackopt(
    f = himmelblau,
    p = c(0, 0),
    optimizer = optimizeR::Optimizer$new("ucminf::ucminf"),
    tolerance = 0
  )
  path <- list(c(0, 0))
  for (limit in 1:20) {
    out <- ucminf::ucminf(c(0, 0), himmelblau, control = list(maxeval = limit))
    path <- c(path, list(out$par))
  }
  expect_identical(track$parameter, path[!duplicated(path)])
  expect_identical(
    track$parameter[[nrow(track)]],
    ucminf::ucminf(c(0, 0), himmelblau)$par
  )
})

test_that("trackopt iterations are the path of lbfgsb3c", {
  skip_if_not_installed("lbfgsb3c")
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  gradient <- function(x) {
    c(
      4 * x[1] * (x[1]^2 + x[2] - 11) + 2 * (x[1] + x[2]^2 - 7),
      2 * (x[1]^2 + x[2] - 11) + 4 * x[2] * (x[1] + x[2]^2 - 7)
    )
  }
  track <- trackopt(
    f = himmelblau,
    p = c(0, 0),
    optimizer = optimizeR::Optimizer$new("lbfgsb3c::lbfgsb3c"),
    gradient = gradient,
    tolerance = 0
  )
  path <- list(c(0, 0))
  for (limit in 1:30) {
    out <- lbfgsb3c::lbfgsb3c(
      par = c(0, 0),
      fn = himmelblau,
      gr = gradient,
      control = list(maxit = limit)
    )
    path <- c(path, list(out$par))
  }
  expect_identical(track$parameter, path[!duplicated(path)])
  expect_identical(
    track$parameter[[nrow(track)]],
    lbfgsb3c::lbfgsb3c(c(0, 0), himmelblau, gradient)$par
  )
  expect_identical(track$gradient, lapply(track$parameter, gradient))
})

test_that("trackopt iterations are the path of ao", {
  skip_if_not_installed("ao")
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  track <- trackopt(
    f = himmelblau,
    p = c(0, 0),
    optimizer = optimizeR::Optimizer$new("ao::ao"),
    tolerance = 0
  )
  expect_gt(nrow(track), 2)
  for (iteration in seq_len(nrow(track) - 1)) {
    expect_identical(
      track$parameter[[iteration + 1]],
      ao::ao(
        f = himmelblau, initial = c(0, 0), iteration_limit = iteration
      )$estimate
    )
  }
  expect_identical(
    track$parameter[[nrow(track)]],
    ao::ao(f = himmelblau, initial = c(0, 0))$estimate
  )
})

test_that("trackopt iterations can be tracked via iterations_arg", {
  skip_if_not_installed("DEoptim")
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  optimizer <- optimizeR::Optimizer$new("DEoptim::DEoptim")
  expect_error(
    trackopt(
      f = himmelblau, p = c(0, 0), optimizer = optimizer, lower = -5,
      upper = 5, track = "iterations"
    ),
    "Input `iterations_arg` is bad"
  )
  set.seed(1)
  track <- trackopt(
    f = himmelblau, p = c(0, 0), optimizer = optimizer, lower = -5, upper = 5,
    iterations_arg = c("control", "itermax"), iterations_max = 20,
    tolerance = 0
  )
  expect_gt(nrow(track), 2)
  set.seed(1)
  seed <- sample.int(.Machine$integer.max, 1)
  path <- list(c(0, 0))
  for (limit in 1:20) {
    set.seed(seed)
    out <- DEoptim::DEoptim(
      fn = himmelblau, lower = c(-5, -5), upper = c(5, 5),
      control = DEoptim::DEoptim.control(itermax = limit, trace = FALSE)
    )
    path <- c(path, list(unname(out$optim$bestmem)))
  }
  expect_identical(track$parameter, path[!duplicated(path)])
})

test_that("trackopt iterations of nlm and optim work", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  track <- trackopt(
    f = himmelblau,
    p = c(0, 0),
    optimizer = optimizeR::Optimizer$new("stats::nlm")
  )
  expect_identical(
    track$parameter,
    nlm_track(f = himmelblau, p = c(0, 0))$parameter
  )
  expect_identical(
    track$hessian,
    nlm_track(f = himmelblau, p = c(0, 0))$hessian
  )
  track <- trackopt(
    f = himmelblau,
    p = c(0, 0),
    optimizer = optimizeR::Optimizer$new("stats::optim", method = "BFGS")
  )
  checkmate::expect_tibble(track, ncols = 6)
  expect_identical(
    track$parameter,
    optim_track(f = himmelblau, p = c(0, 0), method = "BFGS")$parameter
  )
  expect_identical(
    track$hessian,
    optim_track(f = himmelblau, p = c(0, 0), method = "BFGS")$hessian
  )
})

test_that("trackopt iterations end by tolerance or iteration limit", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  optimizer <- optimizeR::Optimizer$new("stats::nlminb")
  complete <- trackopt(
    f = himmelblau, p = c(0, 0), optimizer = optimizer, tolerance = 0
  )
  track <- trackopt(
    f = himmelblau, p = c(0, 0), optimizer = optimizer, tolerance = 1
  )
  expect_lt(nrow(track), nrow(complete))
  expect_identical(track$parameter, complete$parameter[seq_len(nrow(track))])
  expect_lt(abs(track$step[nrow(track)]), 1)
  track <- trackopt(
    f = himmelblau, p = c(0, 0), optimizer = optimizer, iterations_max = 3
  )
  expect_identical(track$parameter, complete$parameter[1:4])
  track <- trackopt(
    f = himmelblau, p = c(0, 0), optimizer = optimizer, iterations_max = 0
  )
  expect_identical(nrow(track), 1L)
  track <- trackopt(f = himmelblau, p = c(3, 2), optimizer = optimizer)
  expect_identical(nrow(track), 1L)
  optimizer <- optimizeR::Optimizer$new(
    which = "stats::nlminb",
    control = list(iter.max = 3)
  )
  track <- trackopt(
    f = himmelblau, p = c(0, 0), optimizer = optimizer, tolerance = 0
  )
  expect_identical(track$parameter, complete$parameter[1:4])
  expect_identical(optimizer$arguments, list("control" = list(iter.max = 3)))
})

test_that("trackopt iterations print progress", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  optimizer <- optimizeR::Optimizer$new("stats::nlminb")
  messages <- capture_messages(
    output <- utils::capture.output(
      track <- trackopt(
        f = himmelblau, p = c(0, 0), optimizer = optimizer, tolerance = 0,
        verbose = TRUE
      )
    )
  )
  expect_match(messages, "Start tracing `nlminb\\(\\)`", all = FALSE)
  expect_match(messages, "`nlminb\\(\\)` has finished", all = FALSE)
  expect_identical(
    output[which(output == "Function value:") + 1],
    sapply(track$value, function(value) utils::capture.output(print(value)))
  )
})

test_that("trackopt iterations work for maximization and with bounds", {
  f <- function(x) -sum(c(1, 2) * (x - c(1, -1))^2)
  gradient <- function(x) -2 * c(1, 2) * (x - c(1, -1))
  hessian <- function(x) diag(c(-2, -4))
  optimizer <- optimizeR::Optimizer$new("stats::nlminb")
  track <- trackopt(
    f = f, p = c(0, 0), optimizer = optimizer, gradient = gradient,
    hessian = hessian, tolerance = 0, minimize = FALSE
  )
  expect_equal(track$parameter[[nrow(track)]], c(1, -1))
  expect_true(all(diff(track$value) > 0))
  expect_identical(track$gradient, lapply(track$parameter, gradient))
  expect_identical(track$hessian, lapply(track$parameter, hessian))
  track <- trackopt(
    f = f, p = c(0, 0), optimizer = optimizer, tolerance = 0, lower = -1,
    upper = 0.5, minimize = FALSE
  )
  expect_equal(track$parameter[[nrow(track)]], c(0.5, -1))
})

test_that("trackopt iterations deal gracefully with errors", {
  f <- function(x) {
    if (x < -1) stop("my error")
    x
  }
  expect_warning(
    track <- trackopt(
      f = f, p = 2, optimizer = optimizeR::Optimizer$new("stats::nlminb")
    ),
    "Optimization failed: Function evaluation threw an error: my error"
  )
  checkmate::expect_tibble(track, ncols = 7)
  expect_false(anyNA(track$value))
  expect_true(all(track$parameter >= -1))
})

test_that("trackopt evaluations work with a custom optimizer", {
  skip_if_not_installed("pracma")
  rosenbrock <- function(x) 100 * (x[2] - x[1]^2)^2 + (1 - x[1])^2
  optimizer <- optimizeR::Optimizer$new("custom", .verbose = FALSE)
  optimizer$definition(
    algorithm = pracma::nelder_mead,
    arg_objective = "fn",
    arg_initial = "x0",
    out_value = "fmin",
    out_parameter = "xmin",
    direction = "min"
  )
  evaluations <- list()
  f <- function(x) {
    evaluations <<- c(evaluations, list(x))
    rosenbrock(x)
  }
  out <- pracma::nelder_mead(f, c(-1.2, 1))
  values <- sapply(evaluations, rosenbrock)
  improved <- which(diff(cummin(c(rosenbrock(c(-1.2, 1)), values))) < 0)
  track <- trackopt(
    f = rosenbrock, p = c(-1.2, 1), optimizer = optimizer,
    iterations_max = 1000
  )
  checkmate::expect_tibble(track, ncols = 8)
  expect_identical(track$iteration, as.numeric(seq_len(nrow(track)) - 1))
  expect_identical(track$evaluation, c(0, as.numeric(improved)))
  expect_identical(track$parameter, c(list(c(-1.2, 1)), evaluations[improved]))
  expect_identical(track$value, sapply(track$parameter, rosenbrock))
  expect_equal(track$step, c(0, diff(track$value)))
  expect_equal(track$parameter[[nrow(track)]], out$xmin)
  expect_identical(track$value[nrow(track)], out$fmin)
  expect_true(all(track$seconds >= 0))
})

test_that("trackopt evaluations work with global optimizers", {
  skip_if_not_installed("DEoptim")
  skip_if_not_installed("GenSA")
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  optimizer <- optimizeR::Optimizer$new(
    which = "DEoptim::DEoptim",
    control = list(itermax = 50)
  )
  set.seed(1)
  track <- trackopt(
    f = himmelblau, p = c(0, 0), optimizer = optimizer, lower = -5, upper = 5,
    iterations_max = 1000
  )
  set.seed(1)
  out <- optimizer$minimize(himmelblau, c(0, 0), lower = -5, upper = 5)
  checkmate::expect_tibble(track, ncols = 8)
  expect_true(all(diff(track$value) < 0))
  expect_true(all(diff(track$evaluation) > 0))
  expect_lte(track$evaluation[nrow(track)], out$evaluations)
  expect_identical(track$parameter[[nrow(track)]], out$parameter)
  expect_identical(track$value[nrow(track)], out$value)
  optimizer <- optimizeR::Optimizer$new(
    which = "GenSA::GenSA",
    control = list(maxit = 50)
  )
  set.seed(1)
  track <- trackopt(
    f = himmelblau, p = c(0, 0), optimizer = optimizer, lower = -5, upper = 5,
    iterations_max = 1000
  )
  set.seed(1)
  out <- optimizer$minimize(himmelblau, c(0, 0), lower = -5, upper = 5)
  checkmate::expect_tibble(track, ncols = 8)
  expect_true(all(diff(track$value) < 0))
  expect_lte(track$evaluation[nrow(track)], out$evaluations)
  expect_equal(track$parameter[[nrow(track)]], out$parameter)
  expect_equal(track$value[nrow(track)], out$value)
  expect_warning(
    track <- trackopt(f = himmelblau, p = c(0, 0), optimizer = optimizer),
    "Optimization failed"
  )
  expect_identical(nrow(track), 1L)
})

test_that("trackopt evaluations can be selected for any optimizer", {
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
  track <- trackopt(
    f = himmelblau,
    p = c(0, 0),
    optimizer = optimizeR::Optimizer$new("stats::nlm"),
    gradient = gradient,
    hessian = hessian,
    track = "evaluations"
  )
  f <- function(x) {
    structure(himmelblau(x), gradient = gradient(x), hessian = hessian(x))
  }
  out <- stats::nlm(f, c(0, 0))
  checkmate::expect_tibble(track, ncols = 8)
  expect_equal(track$parameter[[nrow(track)]], out$estimate)
  expect_identical(track$gradient, lapply(track$parameter, gradient))
  expect_identical(track$hessian, lapply(track$parameter, hessian))
  track <- trackopt(
    f = function(x) -himmelblau(x),
    p = c(0, 0),
    optimizer = optimizeR::Optimizer$new("stats::optim"),
    track = "evaluations",
    minimize = FALSE
  )
  expect_true(all(diff(track$value) > 0))
  expect_equal(
    track$parameter[[nrow(track)]],
    stats::optim(c(0, 0), himmelblau)$par
  )
})

test_that("trackopt evaluations end by iteration limit", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  optimizer <- optimizeR::Optimizer$new("stats::optim")
  complete <- trackopt(
    f = himmelblau, p = c(0, 0), optimizer = optimizer, track = "evaluations"
  )
  evaluations <- 0
  f <- function(x) {
    evaluations <<- evaluations + 1
    himmelblau(x)
  }
  track <- trackopt(
    f = f, p = c(0, 0), optimizer = optimizer, track = "evaluations",
    iterations_max = 5
  )
  expect_identical(track$parameter, complete$parameter[1:6])
  expect_identical(evaluations, track$evaluation[6] + 1)
  track <- trackopt(
    f = himmelblau, p = c(0, 0), optimizer = optimizer,
    track = "evaluations", iterations_max = 0
  )
  expect_identical(nrow(track), 1L)
})

test_that("trackopt evaluations deal gracefully with errors", {
  f <- function(x) {
    if (x < -1) stop("my error")
    x
  }
  expect_warning(
    track <- trackopt(
      f = f, p = 2, optimizer = optimizeR::Optimizer$new("stats::nlminb"),
      track = "evaluations"
    ),
    "Optimization failed: Function evaluation threw an error: my error"
  )
  checkmate::expect_tibble(track, ncols = 8)
  expect_gt(nrow(track), 1)
  expect_true(all(track$parameter >= -1))
})

test_that("trackopt evaluations print progress", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  optimizer <- optimizeR::Optimizer$new("stats::optim")
  messages <- capture_messages(
    output <- utils::capture.output(
      track <- trackopt(
        f = himmelblau, p = c(0, 0), optimizer = optimizer,
        track = "evaluations", iterations_max = 3, verbose = TRUE
      )
    )
  )
  expect_match(messages, "Start tracing `optim\\(\\)`", all = FALSE)
  expect_match(messages, paste("Evaluation", track$evaluation[4]), all = FALSE)
  expect_match(messages, "Iteration limit of 3 reached", all = FALSE)
  expect_identical(
    output[which(output == "Function value:") + 1],
    sapply(track$value, function(value) utils::capture.output(print(value)))
  )
  messages <- capture_messages(
    utils::capture.output(
      trackopt(
        f = himmelblau, p = c(0, 0), optimizer = optimizer,
        track = "evaluations", verbose = TRUE
      )
    )
  )
  expect_match(messages, "`optim\\(\\)` has finished", all = FALSE)
})

test_that("input checks for trackopt work", {
  himmelblau <- function(x) (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
  optimizer <- optimizeR::Optimizer$new("stats::nlminb")
  expect_error(
    trackopt(p = c(0, 0), optimizer = optimizer),
    "Input `f` is bad"
  )
  expect_error(
    trackopt(f = himmelblau, optimizer = optimizer),
    "Input `p` is bad"
  )
  expect_error(
    trackopt(f = himmelblau, p = c(0, 0)),
    "Input `optimizer` is bad"
  )
  expect_error(
    trackopt(f = himmelblau, p = c(0, 0), optimizer = stats::nlminb),
    "Input `optimizer` is bad"
  )
  expect_error(
    trackopt(f = himmelblau, p = c(0, NA), optimizer = optimizer),
    "Input `p` is bad"
  )
  expect_error(
    trackopt(f = himmelblau, p = c(0, 0), optimizer = optimizer, gradient = 1),
    "Input `gradient` is bad"
  )
  expect_error(
    trackopt(f = himmelblau, p = c(0, 0), optimizer = optimizer, hessian = 1),
    "Input `hessian` is bad"
  )
  expect_error(
    trackopt(f = himmelblau, p = c(0, 0), optimizer = optimizer, track = "x"),
    "Input `track` is bad"
  )
  expect_error(
    trackopt(
      f = himmelblau, p = c(0, 0), optimizer = optimizer, iterations_arg = 1
    ),
    "Input `iterations_arg` is bad"
  )
  expect_error(
    trackopt(
      f = himmelblau, p = c(0, 0), optimizer = optimizer, iterations_max = -1
    ),
    "Input `iterations_max` is bad"
  )
  expect_error(
    trackopt(
      f = himmelblau, p = c(0, 0), optimizer = optimizer, tolerance = -1
    ),
    "Input `tolerance` is bad"
  )
  expect_error(
    trackopt(f = himmelblau, p = c(0, 0), optimizer = optimizer, lower = NA),
    "Input `lower` is bad"
  )
  expect_error(
    trackopt(f = himmelblau, p = c(0, 0), optimizer = optimizer, lower = 1),
    "Must respect lower limit"
  )
  expect_error(
    trackopt(f = himmelblau, p = c(0, 0), optimizer = optimizer, upper = 1:3),
    "Input `upper` is bad"
  )
  expect_error(
    trackopt(f = himmelblau, p = c(0, 0), optimizer = optimizer, upper = -1),
    "Must respect upper limit"
  )
  expect_error(
    trackopt(
      f = himmelblau, p = c(0, 0), optimizer = optimizer, minimize = NA
    ),
    "Input `minimize` is bad"
  )
  expect_error(
    trackopt(
      f = himmelblau, p = c(0, 0), optimizer = optimizer, verbose = "yes"
    ),
    "Input `verbose` is bad"
  )
  expect_error(
    trackopt(f = function(x) c(x, x), p = 1, optimizer = optimizer),
    "The function value at `p` is bad"
  )
  expect_error(
    trackopt(
      f = function(x) c(x, x), p = 1, optimizer = optimizer,
      track = "evaluations"
    ),
    "The function value at `p` is bad"
  )
})

test_that("trackopt with additional parameters works", {
  f <- function(shift, x) sum((x - shift)^2)
  optimizer <- optimizeR::Optimizer$new("stats::nlminb")
  track <- trackopt(
    f = f, p = c(0, 0), optimizer = optimizer, target = "x",
    shift = c(1, -2), tolerance = 0
  )
  expect_equal(track$parameter[[nrow(track)]], c(1, -2))
  f <- function(a, b) (a - 1)^2 + (b + 2)^2
  expect_error(
    trackopt(f = f, p = c(0, 0), optimizer = optimizer, target = c("a", "b")),
    "Input `npar` is bad"
  )
  track <- trackopt(
    f = f, p = c(0L, 0L), optimizer = optimizer, target = c("a", "b"),
    npar = c(1, 1), track = "evaluations"
  )
  expect_identical(track$parameter[[1]], c(0, 0))
  expect_equal(track$parameter[[nrow(track)]], c(1, -2))
})
