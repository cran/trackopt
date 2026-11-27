#' Track nlm and optim iterations
#'
#' @description
#' - `nlm_track()`: track \code{\link[stats]{nlm}} iterations
#' - `optim_track()`: track \code{\link[stats]{optim}} iterations
#'
#' Any other optimizer can be tracked via \code{\link{trackopt}}.
#'
#' @inheritParams trackopt
#'
#' @param iterations_max \[`integer(1)`\]\cr
#' The largest iteration limit for the optimizer.
#'
#' @param tolerance \[`numeric(1)`\]\cr
#' Tracking stops when the absolute change in function value between two
#' consecutive iterations is less than this value.
#'
#' Can be `0` for no value threshold.
#'
#' @param typsize,fscale,ndigit,stepmax,steptol
#' Arguments passed on to \code{\link[stats]{nlm}}.
#'
#' @return
#' A `tibble` of class `trackopt`, see \code{\link{trackopt}} for its columns
#' and methods. The column `gradient` is only available for `nlm_track()`.
#'
#' @export
#'
#' @examples
#' himmelblau <- function(x) {
#'   (x[1]^2 + x[2] - 11)^2 + (x[1] + x[2]^2 - 7)^2
#' }
#' track <- nlm_track(f = himmelblau, p = c(0, 0))
#' summary(track)
#' if (requireNamespace("ggplot2", quietly = TRUE)) {
#'   ggplot2::autoplot(track)
#' }
#' optim_track(f = himmelblau, p = c(0, 0), method = "CG")

nlm_track <- function(
    f, p, target = NULL, npar = NULL, gradient = NULL, hessian = NULL,
    ..., iterations_max = 100, tolerance = 1e-6,
    typsize = rep(1, length(p)), fscale = 1, ndigit = 12,
    stepmax = max(1000 * sqrt(sum((p/typsize)^2)), 1000), steptol = 1e-6,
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
    check = checkmate::check_count(iterations_max, positive = FALSE),
    var_name = "iterations_max"
  )
  oeli::input_check_response(
    check = checkmate::check_number(tolerance, lower = 0),
    var_name = "tolerance"
  )
  optimizer <- optimizeR::Optimizer$new(
    which = "stats::nlm",
    typsize = typsize, fscale = fscale, ndigit = ndigit, stepmax = stepmax,
    steptol = steptol, hessian = TRUE,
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
    iterations_arg = "iterlim",
    iterations_max = iterations_max,
    tolerance = tolerance,
    lower = NULL,
    upper = NULL,
    minimize = minimize,
    verbose = verbose
  )
}

