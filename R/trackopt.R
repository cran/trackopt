#' Track numerical optimization
#'
#' @description
#' This function tracks the path of a numerical optimizer, i.e., the
#' parameter values, function values, gradients, and Hessians on the way from
#' the starting values to the optimum.
#'
#' The following methods are available for the output:
#'
#' - `summary()`: summarize an optimization track
#' - `autoplot()`: visualize a track with one or two parameters
#'
#' @details
#' # Tracking iterations
#'
#' Numerical optimizers usually only return their final result. To obtain the
#' points in between, the optimizer is run several times from the starting
#' values `p`, with an iteration limit of one, two, three, and so on. Since a
#' run with an iteration limit ends at a point that a single call of the
#' optimizer also passes, the track is the path of a single call of the
#' optimizer. Note that every run starts from the beginning, such that the
#' computation time grows quadratically with the number of iterations.
#'
#' To this end, the argument of the optimizer that limits its iterations is
#' required. It is known for the following optimizers:
#'
#' - \code{\link[stats]{nlm}} (`"iterlim"`),
#' - \code{\link[stats]{nlminb}} (`c("control", "iter.max")`),
#' - \code{\link[stats]{optim}} (`c("control", "maxit")`),
#' - `lbfgsb3c::lbfgsb3c()`, `lbfgsb3c::lbfgsb3()`, `lbfgsb3c::lbfgsb3f()`,
#'   and `lbfgsb3c::lbfgsb3x()` (`c("control", "maxit")`),
#' - `ucminf::ucminf()` (`c("control", "maxeval")`),
#' - and `ao::ao()` (`"iteration_limit"`).
#'
#' For any other optimizer, it can be specified via `iterations_arg`. Note
#' that the limit must only stop the optimizer, i.e., a run with an iteration
#' limit must follow the path of a run without the limit.
#'
#' A row is added to the track whenever a larger iteration limit leads to a
#' new point. Tracking ends
#'
#' - when the optimizer stops before it reaches the iteration limit, which
#'   usually means that it has converged,
#' - when the function value changes by less than `tolerance` between two
#'   iterations,
#' - when the iteration limit `iterations_max` is reached,
#' - or when the optimizer fails, in which case a warning is issued and the
#'   track ends with the last iteration before the failure.
#'
#' # Tracking evaluations
#'
#' Alternatively, any optimizer can be tracked via the evaluations of `f`,
#' which is the default if the argument that limits its iterations is neither
#' known nor specified. In this case, the optimizer is run only once and every
#' evaluation of `f` is recorded. The track then consists of the starting
#' point and the evaluations that improved the function value, i.e., the
#' points at which the optimizer found a new best function value, where the
#' column `evaluation` numbers the evaluations of `f`. Tracking ends when the
#' optimizer stops or when the track has `iterations_max` rows after the
#' starting point, in which case the optimizer is interrupted.
#'
#' @param f \[`function`\]\cr
#' A `function` to optimize. It must return a single `numeric` value.
#'
#' By default, the first argument of `f` is optimized. That argument should
#' be a `numeric` vector of the same length as `p`. Additional arguments can
#' be supplied through `...`.
#'
#' Use `target` when `f` should be optimized over another argument or over
#' multiple arguments.
#'
#' @param p \[`numeric()`\]\cr
#' The starting parameter values for the target argument(s).
#'
#' @param optimizer \[`Optimizer`\]\cr
#' An `Optimizer` object, which can be created via
#' \code{\link[optimizeR]{Optimizer}}.
#'
#' @param target \[`character()` | `NULL`\]\cr
#' The names of the numeric argument(s) to optimize.
#'
#' If `NULL` (default), the first argument of `f` is used.
#'
#' @param npar \[`integer()`\]\cr
#' The length of each target argument.
#'
#' Specify `npar` when optimizing over multiple target arguments so `p` can
#' be split correctly.
#'
#' If `target` contains a single argument and `npar` is `NULL`, `length(p)`
#' is used.
#'
#' @param gradient \[`function` | `NULL`\]\cr
#' Optionally a `function` that returns the gradient of `f`.
#'
#' Its arguments must match the arguments of `f`.
#'
#' @param hessian \[`function` | `NULL`\]\cr
#' Optionally a `function` that returns the Hessian of `f`.
#'
#' Its arguments must match the arguments of `f`.
#'
#' @param ...
#' Additional arguments passed to `f`, and to `gradient` and `hessian` when
#' they are specified.
#'
#' @param track \[`character(1)` | `NULL`\]\cr
#' Either:
#'
#' - `"iterations"` to track the iterations of the optimizer,
#' - `"evaluations"` to track the evaluations of `f` that improved the
#'   function value.
#'
#' Can be `NULL` (default), then iterations are tracked if `iterations_arg`
#' is specified or known for `optimizer`, and evaluations otherwise.
#'
#' @param iterations_arg \[`character()` | `NULL`\]\cr
#' Only relevant if iterations are tracked.
#'
#' The argument of the optimizer that limits its iterations, either:
#'
#' - the name of the argument (e.g., `"iterlim"` for
#'   \code{\link[stats]{nlm}}),
#' - the name of a `list` argument and the name of its element (e.g.,
#'   `c("control", "maxit")` for \code{\link[stats]{optim}}).
#'
#' Can be `NULL` (default) for the optimizers listed in the details.
#'
#' @param iterations_max \[`integer(1)`\]\cr
#' The largest iteration limit for the optimizer (if iterations are tracked)
#' or the maximum number of rows in the track after the starting point (if
#' evaluations are tracked).
#'
#' @param tolerance \[`numeric(1)`\]\cr
#' Only relevant if iterations are tracked.
#'
#' Tracking stops when the absolute change in function value between two
#' consecutive iterations is less than this value.
#'
#' Can be `0` for no value threshold.
#'
#' @param lower,upper \[`numeric()` | `NULL`\]\cr
#' Optional lower and upper parameter bounds. Scalars are recycled to the
#' number of parameters.
#'
#' @param minimize \[`logical(1)`\]\cr
#' If `TRUE`, minimize `f`; otherwise maximize it.
#'
#' @param verbose \[`logical(1)`\]\cr
#' If `TRUE`, print progress after each iteration.
#'
#' @param object \[`trackopt`\]\cr
#' A `trackopt` object.
#'
#' @return
#' `trackopt()` returns a `tibble` of class `trackopt` with one row for the
#' starting point and one row for each tracked iteration or evaluation. It
#' has the columns
#'
#' - `iteration`, the number of the row (`0` for the starting point),
#' - `evaluation`, the number of the evaluation of `f` (only if evaluations
#'   are tracked),
#' - `value`, the function value,
#' - `step`, the change in function value compared to the previous row,
#' - `parameter`, the parameter values,
#' - `gradient`, the gradient,
#' - `hessian`, the Hessian,
#' - `seconds`, the computation time in seconds between the previous row and
#'   this row. If iterations are tracked, this is the time of the runs of the
#'   optimizer that were needed to get to this row. Since these runs start
#'   from the beginning, the times tend to increase along the track.
#'
#' Gradient and Hessian are the values of the functions `gradient` and
#' `hessian`, or `NA` if these functions are not supplied. As an exception,
#' if iterations are tracked, the gradient and the Hessian for
#' \code{\link[stats]{nlm}} and the Hessian for \code{\link[stats]{optim}}
#' are the ones that the optimizer returns, and the functions `gradient` and
#' `hessian` are only used for the starting point. In this case, the track
#' for \code{\link[stats]{optim}} has no column `gradient`. Parameter,
#' gradient, and Hessian are stored in list columns if there is more than
#' one parameter.
#'
#' `summary()` returns a `list` of class `summary.trackopt` with the number
#' of iterations, the function value and the parameter at the start and at
#' the end, and the total computation time. For a track of evaluations, it
#' also contains the number of the evaluation in the last row.
#'
#' `autoplot()` returns a `ggplot` object. For more than two parameters, it
#' returns `NULL` with a warning.
#'
#' @export
#'
#' @examples
#' himmelblau <- function(x) {
#'   (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
#' }
#'
#' # Example 1: Track the iterations of stats::nlminb() ------------------------
#'
#' track <- trackopt(
#'   f = himmelblau,
#'   p = c(0, 0),
#'   optimizer = optimizeR::Optimizer$new("stats::nlminb")
#' )
#' summary(track)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   ggplot2::autoplot(track)
#' }
#'
#' # Example 2: Track the evaluations of the Nelder-Mead method ----------------
#'
#' track <- trackopt(
#'   f = himmelblau,
#'   p = c(0, 0),
#'   optimizer = optimizeR::Optimizer$new("stats::optim"),
#'   track = "evaluations"
#' )
#' summary(track)

trackopt <- function(
    f, p, optimizer, target = NULL, npar = NULL, gradient = NULL,
    hessian = NULL, ..., track = NULL, iterations_arg = NULL,
    iterations_max = 100, tolerance = 1e-6, lower = NULL, upper = NULL,
    minimize = TRUE, verbose = FALSE
  ) {

  ### input checks and building of objects
  oeli::input_check_response(
    check = oeli::check_missing(f),
    var_name = "f"
  )
  oeli::input_check_response(
    check = oeli::check_missing(p),
    var_name = "p"
  )
  oeli::input_check_response(
    check = oeli::check_missing(optimizer),
    var_name = "optimizer"
  )
  oeli::input_check_response(
    check = oeli::check_numeric_vector(p, any.missing = FALSE),
    var_name = "p"
  )
  oeli::input_check_response(
    check = if (is.null(npar) && length(target) > 1) {
      "Must be specified if there are several target arguments"
    } else {
      TRUE
    },
    var_name = "npar"
  )
  if (is.null(npar)) {
    npar <- length(p)
  }
  objective <- optimizeR::Objective$new(
    f = f,
    target = target,
    npar = npar,
    ...
  )
  objective$objective_name <- ifelse(
    is.name(substitute(f)), deparse(substitute(f)), "f"
  )
  if (!is.null(gradient)) {
    oeli::input_check_response(
      check = checkmate::check_function(gradient),
      var_name = "gradient"
    )
    objective$set_gradient(gradient = gradient, .verbose = FALSE)
  }
  if (!is.null(hessian)) {
    oeli::input_check_response(
      check = checkmate::check_function(hessian),
      var_name = "hessian"
    )
    objective$set_hessian(hessian = hessian, .verbose = FALSE)
  }
  npar <- sum(objective$npar)
  oeli::input_check_response(
    check = oeli::check_numeric_vector(p, len = npar),
    var_name = "p"
  )
  oeli::input_check_response(
    check = checkmate::check_class(optimizer, "Optimizer"),
    var_name = "optimizer"
  )
  oeli::input_check_response(
    check = checkmate::check_choice(
      track, c("iterations", "evaluations"), null.ok = TRUE
    ),
    var_name = "track"
  )
  oeli::input_check_response(
    check = checkmate::check_character(
      iterations_arg, any.missing = FALSE, min.len = 1, max.len = 2,
      null.ok = TRUE
    ),
    var_name = "iterations_arg"
  )
  oeli::input_check_response(
    check = checkmate::check_count(iterations_max, positive = FALSE),
    var_name = "iterations_max"
  )
  oeli::input_check_response(
    check = checkmate::check_number(tolerance, lower = 0),
    var_name = "tolerance"
  )
  if (!is.null(lower)) {
    if (length(lower) == 1) {
      lower <- rep(lower, npar)
    }
    oeli::input_check_response(
      check = oeli::check_numeric_vector(
        lower, len = npar, any.missing = FALSE
      ),
      var_name = "lower"
    )
    oeli::input_check_response(
      check = if (any(p < lower)) "Must respect lower limit" else TRUE,
      var_name = "p"
    )
  }
  if (!is.null(upper)) {
    if (length(upper) == 1) {
      upper <- rep(upper, npar)
    }
    oeli::input_check_response(
      check = oeli::check_numeric_vector(
        upper, len = npar, any.missing = FALSE
      ),
      var_name = "upper"
    )
    oeli::input_check_response(
      check = if (any(p > upper)) "Must respect upper limit" else TRUE,
      var_name = "p"
    )
  }
  oeli::input_check_response(
    check = checkmate::check_flag(minimize),
    var_name = "minimize"
  )
  oeli::input_check_response(
    check = checkmate::check_flag(verbose),
    var_name = "verbose"
  )

  ### argument of the optimizer that limits its iterations
  if (is.null(iterations_arg)) {
    iterations_arg <- switch(
      optimizer$label,
      "stats::nlm" = "iterlim",
      "stats::nlminb" = c("control", "iter.max"),
      "stats::optim" = c("control", "maxit"),
      "lbfgsb3c::lbfgsb3c" = ,
      "lbfgsb3c::lbfgsb3" = ,
      "lbfgsb3c::lbfgsb3f" = ,
      "lbfgsb3c::lbfgsb3x" = c("control", "maxit"),
      "ucminf::ucminf" = c("control", "maxeval"),
      "ao::ao" = "iteration_limit"
    )
  }
  if (is.null(track)) {
    track <- ifelse(is.null(iterations_arg), "evaluations", "iterations")
  }
  oeli::input_check_response(
    check = if (track == "iterations" && is.null(iterations_arg)) {
      "Must be specified to track the iterations of this optimizer"
    } else {
      TRUE
    },
    var_name = "iterations_arg"
  )

  ### track iterations or evaluations
  if (track == "iterations") {
    trackopt_iterations(
      objective = objective,
      p = p,
      optimizer = optimizer,
      iterations_arg = iterations_arg,
      iterations_max = iterations_max,
      tolerance = tolerance,
      lower = lower,
      upper = upper,
      minimize = minimize,
      verbose = verbose
    )
  } else {
    trackopt_evaluations(
      objective = objective,
      p = p,
      optimizer = optimizer,
      iterations_max = iterations_max,
      lower = lower,
      upper = upper,
      minimize = minimize,
      verbose = verbose
    )
  }

}

#' @keywords internal
#' @noRd

trackopt_iterations <- function(
    objective, p, optimizer, iterations_arg, iterations_max, tolerance,
    lower, upper, minimize, verbose
  ) {

  ### start values
  optimizer_name <- sub("^.*::", "", optimizer$label)
  initial <- as.numeric(p)
  current_parameter <- initial
  current_value <- objective$evaluate(.at = initial)
  current_step <- 0
  oeli::input_check_response(
    check = checkmate::check_number(current_value, finite = TRUE),
    prefix = "The function value at {.var p} is bad:"
  )
  if (verbose) {
    cli::cli_h1("Start tracing {.fun {optimizer_name}}")
    cli::cli_h3("Iteration {0}")
    cli::cat_line("Step:")
    cli::cat_print(current_step)
    cli::cat_line("Parameter:")
    cli::cat_print(current_parameter)
    cli::cat_line("Function value:")
    cli::cat_print(current_value)
  }

  ### prepare output tibble
  current_gradient <- if (isTRUE(objective$gradient_specified)) {
    objective$evaluate_gradient(.at = initial)
  } else {
    NA_real_
  }
  current_hessian <- if (isTRUE(objective$hessian_specified)) {
    objective$evaluate_hessian(.at = initial)
  } else {
    NA_real_
  }
  out <- tibble::tibble(iteration = 0) |>
    assign_to_cell(1, "value", current_value) |>
    assign_to_cell(1, "step", current_step) |>
    assign_to_cell(1, "parameter", current_parameter) |>
    assign_to_cell(1, "gradient", current_gradient) |>
    assign_to_cell(1, "hessian", current_hessian) |>
    assign_to_cell(1, "seconds", 0)

  ### prepare optimizer
  optimizer <- optimizer$clone()
  is_nlm <- optimizer$label == "stats::nlm"
  is_optim <- optimizer$label == "stats::optim"
  is_sann <- is_optim && identical(optimizer$arguments[["method"]], "SANN")
  if (is_nlm || is_optim) {
    optimizer$set_arguments(hessian = TRUE)
  }
  arguments <- optimizer$arguments
  if (length(iterations_arg) == 2 && is.null(arguments[[iterations_arg[1]]])) {
    arguments[[iterations_arg[1]]] <- list()
  }

  ### same random numbers in each run
  seed <- NULL
  if (is_sann || !(is_nlm || is_optim)) {
    seed <- sample.int(.Machine$integer.max, 1)
  }

  ### solution of the optimizer with its own settings
  if (!(is_nlm || is_optim) && iterations_max > 0) {
    set.seed(seed)
    solution <- suppressWarnings(
      optimizer$optimize(
        objective = objective,
        initial = initial,
        lower = if (!is.null(lower)) lower else NA,
        upper = if (!is.null(upper)) upper else NA,
        direction = ifelse(minimize, "min", "max")
      )
    )
  }

  ### start optimization
  iteration <- 0
  limit <- 0
  seconds <- 0
  optimizer_warnings <- character()
  while (TRUE) {

    ### check iteration limit
    if (limit == iterations_max) {
      if (verbose) {
        cli::cli_h3("Termination")
        cli::cli_alert_warning("Iteration limit of {iterations_max} reached")
      }
      break
    }
    limit <- limit + 1

    ### optimize with iteration limit
    arguments[[iterations_arg]] <- limit
    optimizer$arguments <- arguments
    if (!is.null(seed)) {
      set.seed(seed)
    }
    step <- withCallingHandlers(
      optimizer$optimize(
        objective = objective,
        initial = initial,
        lower = if (!is.null(lower)) lower else NA,
        upper = if (!is.null(upper)) upper else NA,
        direction = ifelse(minimize, "min", "max")
      ),
      warning = function(w) {
        ### each warning of the optimizer is issued once
        if (conditionMessage(w) %in% optimizer_warnings) {
          invokeRestart("muffleWarning")
        }
        optimizer_warnings <<- c(optimizer_warnings, conditionMessage(w))
      }
    )
    if (isTRUE(step$error)) {
      cli::cli_warn("Optimization failed: {step$error_message}")
      if (verbose) {
        cli::cli_h3("Termination")
        cli::cli_alert_warning("An error occurred")
        cli::cli_alert_info("{step$error_message}")
      }
      break
    }
    seconds <- seconds + step$seconds

    ### save results if the optimizer reached a new point
    if (!identical(as.numeric(step$parameter), current_parameter)) {
      iteration <- iteration + 1
      current_parameter <- as.numeric(step$parameter)
      previous_value <- current_value
      current_value <- objective$evaluate(.at = current_parameter)
      current_step <- current_value - previous_value

      ### the optimizer has negated its gradient and Hessian for maximization
      current_gradient <- if (is_nlm) {
        ifelse(minimize, 1, -1) * step$gradient
      } else if (isTRUE(objective$gradient_specified)) {
        objective$evaluate_gradient(.at = current_parameter)
      } else {
        NA_real_
      }
      current_hessian <- if (is_nlm || is_optim) {
        ifelse(minimize, 1, -1) * step$hessian
      } else if (isTRUE(objective$hessian_specified)) {
        objective$evaluate_hessian(.at = current_parameter)
      } else {
        NA_real_
      }

      ### progress status
      if (verbose) {
        cli::cli_h3("Iteration {iteration}")
        cli::cat_line("Step:")
        cli::cat_print(current_step)
        cli::cat_line("Parameter:")
        cli::cat_print(current_parameter)
        cli::cat_line("Function value:")
        cli::cat_print(current_value)
      }

      out <- out |>
        assign_to_cell(iteration + 1, "iteration", iteration) |>
        assign_to_cell(iteration + 1, "value", current_value) |>
        assign_to_cell(iteration + 1, "step", current_step) |>
        assign_to_cell(iteration + 1, "parameter", current_parameter) |>
        assign_to_cell(iteration + 1, "gradient", current_gradient) |>
        assign_to_cell(iteration + 1, "hessian", current_hessian) |>
        assign_to_cell(iteration + 1, "seconds", seconds)
      seconds <- 0

      ### check termination
      if (abs(current_step) < tolerance) {
        if (verbose) {
          cli::cli_h3("Termination")
          cli::cli_alert_success(
            "Absolute change in function value < {tolerance}"
          )
        }
        break
      }
    }

    ### check if optimizer stopped before iteration limit
    stopped <- if (is_nlm) {
      !identical(as.integer(step$code), 4L)
    } else if (is_optim) {
      !is_sann && !identical(as.integer(step$convergence), 1L)
    } else {
      identical(as.numeric(step$parameter), as.numeric(solution$parameter))
    }
    if (stopped) {
      if (verbose) {
        cli::cli_h3("Termination")
        cli::cli_alert_success("{.fun {optimizer_name}} has finished")
      }
      break
    }
  }

  ### return
  if (is_optim) {
    out[["gradient"]] <- NULL
  }
  structure(
    out,
    class = c("trackopt", class(out)),
    objective = objective,
    npar = sum(objective$npar)
  )
}

#' @keywords internal
#' @noRd

trackopt_evaluations <- function(
    objective, p, optimizer, iterations_max, lower, upper, minimize, verbose
  ) {

  ### start values
  optimizer_name <- sub("^.*::", "", optimizer$label)
  initial <- as.numeric(p)
  current_value <- objective$evaluate(.at = initial)
  oeli::input_check_response(
    check = checkmate::check_number(current_value, finite = TRUE),
    prefix = "The function value at {.var p} is bad:"
  )
  if (verbose) {
    cli::cli_h1("Start tracing {.fun {optimizer_name}}")
    cli::cli_h3("Evaluation {0}")
    cli::cat_line("Step:")
    cli::cat_print(0)
    cli::cat_line("Parameter:")
    cli::cat_print(initial)
    cli::cat_line("Function value:")
    cli::cat_print(current_value)
  }

  ### prepare output tibble
  current_gradient <- if (isTRUE(objective$gradient_specified)) {
    objective$evaluate_gradient(.at = initial)
  } else {
    NA_real_
  }
  current_hessian <- if (isTRUE(objective$hessian_specified)) {
    objective$evaluate_hessian(.at = initial)
  } else {
    NA_real_
  }
  out <- tibble::tibble(iteration = 0) |>
    assign_to_cell(1, "evaluation", 0) |>
    assign_to_cell(1, "value", current_value) |>
    assign_to_cell(1, "step", 0) |>
    assign_to_cell(1, "parameter", initial) |>
    assign_to_cell(1, "gradient", current_gradient) |>
    assign_to_cell(1, "hessian", current_hessian) |>
    assign_to_cell(1, "seconds", 0)

  ### build objective function that records its evaluations
  evaluation <- 0
  start_time <- Sys.time()
  recorded_f <- function(x) {
    value <- objective$evaluate(.at = x)
    evaluation <<- evaluation + 1

    ### save results if the function value improved
    improved <- ifelse(minimize, value < current_value, value > current_value)
    if (isTRUE(improved)) {
      iteration <- nrow(out)
      current_parameter <- as.numeric(x)
      current_step <- value - current_value
      current_value <<- value
      current_gradient <- if (isTRUE(objective$gradient_specified)) {
        objective$evaluate_gradient(.at = current_parameter)
      } else {
        NA_real_
      }
      current_hessian <- if (isTRUE(objective$hessian_specified)) {
        objective$evaluate_hessian(.at = current_parameter)
      } else {
        NA_real_
      }
      seconds <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))

      ### progress status
      if (verbose) {
        cli::cli_h3("Evaluation {evaluation}")
        cli::cat_line("Step:")
        cli::cat_print(current_step)
        cli::cat_line("Parameter:")
        cli::cat_print(current_parameter)
        cli::cat_line("Function value:")
        cli::cat_print(current_value)
      }
      out <<- out |>
        assign_to_cell(iteration + 1, "iteration", iteration) |>
        assign_to_cell(iteration + 1, "evaluation", evaluation) |>
        assign_to_cell(iteration + 1, "value", current_value) |>
        assign_to_cell(iteration + 1, "step", current_step) |>
        assign_to_cell(iteration + 1, "parameter", current_parameter) |>
        assign_to_cell(iteration + 1, "gradient", current_gradient) |>
        assign_to_cell(iteration + 1, "hessian", current_hessian) |>
        assign_to_cell(iteration + 1, "seconds", seconds - sum(out$seconds))

      ### interrupt optimizer at iteration limit
      if (iteration == iterations_max) {
        stop(
          structure(
            class = c("trackopt_limit", "condition"),
            list(message = "Iteration limit reached", call = NULL)
          )
        )
      }
    }
    value
  }
  recorded_objective <- optimizeR::Objective$new(
    f = recorded_f,
    npar = length(initial)
  )
  if (isTRUE(objective$gradient_specified)) {
    recorded_objective$set_gradient(
      gradient = function(x) objective$evaluate_gradient(.at = x),
      .verbose = FALSE
    )
  }
  if (isTRUE(objective$hessian_specified)) {
    recorded_objective$set_hessian(
      hessian = function(x) objective$evaluate_hessian(.at = x),
      .verbose = FALSE
    )
  }

  ### start optimization
  step <- if (iterations_max > 0) {
    tryCatch(
      optimizer$optimize(
        objective = recorded_objective,
        initial = initial,
        lower = if (!is.null(lower)) lower else NA,
        upper = if (!is.null(upper)) upper else NA,
        direction = ifelse(minimize, "min", "max")
      ),
      trackopt_limit = function(condition) NULL
    )
  }

  ### check termination
  if (isTRUE(step$error)) {

    ### both objective functions have added a prefix to the error message
    error_message <- sub(
      "Function evaluation threw an error: ", "", step$error_message,
      fixed = TRUE
    )
    cli::cli_warn("Optimization failed: {error_message}")
    if (verbose) {
      cli::cli_h3("Termination")
      cli::cli_alert_warning("An error occurred")
      cli::cli_alert_info("{error_message}")
    }
  } else if (is.null(step)) {
    if (verbose) {
      cli::cli_h3("Termination")
      cli::cli_alert_warning("Iteration limit of {iterations_max} reached")
    }
  } else {
    if (verbose) {
      cli::cli_h3("Termination")
      cli::cli_alert_success("{.fun {optimizer_name}} has finished")
    }
  }

  ### return
  structure(
    out,
    class = c("trackopt", class(out)),
    objective = objective,
    npar = sum(objective$npar)
  )
}
