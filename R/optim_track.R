#' @rdname nlm_track
#'
#' @param method,control
#' Arguments passed on to \code{\link[stats]{optim}}.
#'
#' Elements `trace` and `maxit` are ignored in `control` because
#' `optim_track()` controls tracing and iteration limits directly.
#'
#' @export

optim_track <- function(
    f, p, target = NULL, npar = NULL, gradient = NULL,
    ..., iterations_max = 100, tolerance = 1e-6,
    lower = NULL, upper = NULL,
    method = c("Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent"),
    control = list(), minimize = TRUE, verbose = FALSE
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
  npar <- sum(objective$npar)
  oeli::input_check_response(
    check = oeli::check_numeric_vector(p, len = npar),
    var_name = "p"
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
  methods <- c("Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent")
  method <- tryCatch(match.arg(method, methods), error = function(e) NULL)
  oeli::input_check_response(
    check = if (is.null(method)) {
      paste0("Must be one of '", paste(methods, collapse = "', '"), "'")
    } else {
      TRUE
    },
    var_name = "method"
  )
  oeli::input_check_response(
    check = checkmate::check_list(control, names = "strict"),
    var_name = "control"
  )
  control[["trace"]] <- NULL
  optimizer <- optimizeR::Optimizer$new(
    which = "stats::optim",
    method = method, control = control, hessian = TRUE,
    .verbose = FALSE
  )
  oeli::input_check_response(
    check = checkmate::check_flag(minimize),
    var_name = "minimize"
  )
  oeli::input_check_response(
    check = checkmate::check_flag(verbose),
    var_name = "verbose"
  )

  ### track iterations
  trackopt_iterations(
    objective = objective,
    p = p,
    optimizer = optimizer,
    iterations_arg = c("control", "maxit"),
    iterations_max = iterations_max,
    tolerance = tolerance,
    lower = lower,
    upper = upper,
    minimize = minimize,
    verbose = verbose
  )
}

