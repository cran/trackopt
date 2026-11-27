#' @rdname trackopt
#' @exportS3Method summary trackopt

summary.trackopt <- function(object, ...) {

  ### input checks
  oeli::input_check_response(
    check = oeli::check_missing(object),
    var_name = "object"
  )
  oeli::input_check_response(
    check = checkmate::check_class(object, "trackopt"),
    var_name = "object"
  )
  oeli::input_check_response(
    check = checkmate::check_tibble(object, min.rows = 1, min.cols = 1),
    var_name = "object"
  )

  ### build summary
  n <- nrow(object)
  summary <- list(
    "iterations" = n - 1,
    "start_value" = object[[1, "value"]],
    "end_value" = object[[n, "value"]],
    "seconds_total" = sum(object[["seconds"]], na.rm = TRUE),
    "start_parameter" = object[[1, "parameter"]][[1]],
    "end_parameter" = object[[n, "parameter"]][[1]]
  )
  if ("evaluation" %in% colnames(object)) {
    summary[["evaluations"]] <- object[[n, "evaluation"]]
  }

  ### return
  structure(summary, class = c("summary.trackopt", "list"))

}

#' @keywords internal
#' @exportS3Method print summary.trackopt

print.summary.trackopt <- function(x, ...) {
  value_change <- sprintf("%.4g -> %.4g", x$start_value, x$end_value)
  initial_parameter <- paste(
    sprintf("%.4g", x$start_parameter),
    collapse = ", "
  )
  final_parameter <- paste(
    sprintf("%.4g", x$end_parameter),
    collapse = ", "
  )
  evaluations <- if (!is.null(x$evaluations)) {
    paste0("\nEvaluations: ", x$evaluations)
  }
  cli::cat_line(
    "Iterations: ", x$iterations,
    evaluations,
    "\nFunction improvement: ", value_change,
    "\nComputation time: ", sprintf("%.4g seconds", x$seconds_total),
    "\nInitial parameter: ", initial_parameter,
    "\nFinal parameter: ", final_parameter
  )
  invisible(x)
}

#' @rdname trackopt
#'
#' @param xlim,xlim2 \[`numeric(2)`\]\cr
#' Ranges for the first and second parameter to plot.
#'
#' If `NULL`, they are derived from the parameter ranges in `object`.
#'
#' @param iteration \[`integer(1)`\]\cr
#' The iteration to plot.
#'
#' If `NULL`, the last iteration is plotted.
#'
#' This option is useful for creating animations, e.g., via the chunk option
#' `fig.show = "animate"` of `{knitr}`.
#'
#' @exportS3Method ggplot2::autoplot

autoplot.trackopt <- function(
    object, iteration = NULL, xlim = NULL, xlim2 = NULL, ...
  ) {

  ### input checks
  oeli::input_check_response(
    check = oeli::check_missing(object),
    var_name = "object"
  )
  oeli::input_check_response(
    check = checkmate::check_class(object, "trackopt"),
    var_name = "object"
  )
  npar <- attr(object, "npar")
  oeli::input_check_response(
    check = checkmate::check_count(npar, positive = TRUE),
    prefix = "Attribute {.var npar} of {.var object} is bad:"
  )
  iterations <- object$iteration
  oeli::input_check_response(
    check = checkmate::check_integerish(
      iterations, lower = 0, any.missing = FALSE, min.len = 0, unique = TRUE,
      sorted = TRUE
    ),
    prefix = "Element {.var object$iteration} is bad:"
  )
  if (is.null(iteration)) {
    iteration <- max(iterations)
  }
  oeli::input_check_response(
    check = checkmate::check_int(
      iteration,
      lower = 0,
      upper = max(iterations)
    ),
    var_name = "iteration"
  )
  oeli::input_check_response(
    check = checkmate::check_numeric(
      xlim, any.missing = FALSE, len = 2, sorted = TRUE, unique = TRUE,
      null.ok = TRUE, finite = TRUE
    ),
    var_name = "xlim"
  )
  oeli::input_check_response(
    check = checkmate::check_numeric(
      xlim2, any.missing = FALSE, len = 2, sorted = TRUE, unique = TRUE,
      null.ok = TRUE, finite = TRUE
    ),
    var_name = "xlim2"
  )

  ### call 1D or 2D autoplot
  if (npar == 1) {
    autoplot_trackopt_1d(
      object,
      iteration = iteration,
      xlim = xlim,
      ...
    )
  } else if (npar == 2) {
    autoplot_trackopt_2d(
      object,
      iteration = iteration,
      xlim = xlim,
      xlim2 = xlim2,
      ...
    )
  } else {
    cli::cli_warn("Currently not available for more than two parameters")
    return(NULL)
  }

}

#' @keywords internal
#' @noRd

autoplot_trackopt_1d <- function(object, iteration, xlim, ...) {
  if (is.null(xlim)) {
    range <- range(object$parameter)
    xlim <- c(floor(range[1]), ceiling(range[2]))
    if (xlim[1] == xlim[2]) {
      xlim <- xlim + c(-1, 1)
    }
  }
  objective <- attr(object, "objective")
  objective_name <- objective$objective_name
  target_name <- objective$target
  f <- function(x) objective$evaluate(x)
  data <- object[seq_len(iteration + 1), ]
  iteration_info <- paste("Iteration:", iteration)
  gradient_info <- NULL
  hessian_info <- NULL
  if ("gradient" %in% colnames(data)) {
    gradient_value <- data[[iteration + 1, "gradient"]]
    if (checkmate::test_number(gradient_value)) {
      gradient_value <- format(
        round(gradient_value, 2),
        scientific = FALSE
      )
      gradient_info <- paste("\nGradient:", gradient_value)
    }
  }
  hessian_value <- data[[iteration + 1, "hessian"]]
  if (checkmate::test_number(hessian_value)) {
    hessian_value <- format(
      round(hessian_value, 2),
      scientific = FALSE
    )
    hessian_info <- paste("\nHessian:", hessian_value)
  }
  ggplot2::ggplot(
    data = data,
    mapping = ggplot2::aes(x = parameter, y = value)
  ) +
    ggplot2::geom_function(fun = function(x) sapply(x, f), xlim = xlim) +
    ggplot2::geom_point(color = "red", size = 2) +
    ggplot2::geom_path(color = "red") +
    ggplot2::scale_x_continuous(limits = xlim) +
    ggplot2::labs(
      x = target_name,
      y = paste0(objective_name, "(", target_name, ")"),
      title = "Optimization path",
      subtitle = paste0(iteration_info, gradient_info, hessian_info)
    )
}

#' @keywords internal
#' @noRd

autoplot_trackopt_2d <- function(object, iteration, xlim, xlim2, ...) {
  if (is.null(xlim)) {
    range <- range(sapply(object$parameter, `[`, 1))
    xlim <- c(floor(range[1]), ceiling(range[2]))
    if (xlim[1] == xlim[2]) {
      xlim <- xlim + c(-1, 1)
    }
  }
  if (is.null(xlim2)) {
    range <- range(sapply(object$parameter, `[`, 2))
    xlim2 <- c(floor(range[1]), ceiling(range[2]))
    if (xlim2[1] == xlim2[2]) {
      xlim2 <- xlim2 + c(-1, 1)
    }
  }
  objective <- attr(object, "objective")
  objective_name <- objective$objective_name
  target_name <- objective$target
  parameter_name <- if (length(target_name) == 1) {
    paste0(target_name, "[", 1:2, "]")
  } else {
    target_name
  }
  f <- function(x, y) objective$evaluate(c(x, y))
  data <- object[seq_len(iteration + 1), ]
  x_seq <- seq(xlim[1], xlim[2], length.out = 100)
  y_seq <- seq(xlim2[1], xlim2[2], length.out = 100)
  grid <- expand.grid(x = x_seq, y = y_seq)
  grid$z <- apply(grid, 1, function(row) f(row["x"], row["y"]))
  param_matrix <- do.call(rbind, data$parameter)
  data_plot <- data.frame(
    x = param_matrix[, 1],
    y = param_matrix[, 2],
    value = data$value
  )
  iteration_info <- paste("Iteration:", iteration)
  gradient_info <- NULL
  hessian_info <- NULL
  if ("gradient" %in% colnames(data)) {
    gradient_value <- data[[iteration + 1, "gradient"]][[1]]
    if (checkmate::test_numeric(gradient_value, len = 2, any.missing = FALSE)) {
      grad_norm <- sqrt(sum(gradient_value^2))
      grad_norm <- format(
        round(grad_norm, 2),
        scientific = FALSE
      )
      gradient_info <- paste("\nGradient norm:", grad_norm)
    }
  }
  hessian_value <- data[[iteration + 1, "hessian"]][[1]]
  if (
    checkmate::test_matrix(
      hessian_value, nrows = 2, ncols = 2, any.missing = FALSE
    )
  ) {
    hessian_det <- format(
      round(det(hessian_value), 2),
      scientific = FALSE
    )
    hessian_info <- paste("\nHessian determinant:", hessian_det)
  }
  ggplot2::ggplot(data = data_plot, mapping = ggplot2::aes(x = x, y = y)) +
    ggplot2::geom_contour_filled(
      data = grid, mapping = ggplot2::aes(x = x, y = y, z = z)
    ) +
    ggplot2::geom_point() +
    ggplot2::geom_path() +
    ggplot2::scale_x_continuous(limits = xlim) +
    ggplot2::scale_y_continuous(limits = xlim2) +
    ggplot2::labs(
      x = parameter_name[1],
      y = parameter_name[2],
      fill = paste0(
        objective_name, "(", paste(target_name, collapse = ", "), ")"
      ),
      title = "Optimization path",
      subtitle = paste0(iteration_info, gradient_info, hessian_info)
    )
}
