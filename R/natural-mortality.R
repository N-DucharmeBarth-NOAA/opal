#' Plot natural mortality
#'
#' Plot natural mortality (M) by age.
#'
#' @details For a model built with [opal_setup()] age is in years and natural
#'   mortality is a rate for a year, that of the first step when it changes over
#'   time. A data list and its RTMB object plot in the engine's age classes and
#'   steps.
#'
#' @param data An `opal_obj`, or a model data list passed to \code{MakeADFun}.
#' @param object Omit for Opal objects. The AD object created using \code{MakeADFun}.
#' @return A \code{ggplot2} object.
#' @import ggplot2
#' @export
#'
plot_natural_mortality <- function(data, object = NULL) {
  .opal_refuse_new_objective(data, object)
  input <- .opal_plot_model(data, object)
  dt <- input$meta$dt %||% 1
  mortality <- if (input$new) {
    # Without the walk: a model may have no finite start.
    inputs <- .opal_object_inputs(data)
    parameters <- .opal_fit_or(data$fit$parameters, data$parameters)
    M <- .opal_engine_curves(parameters, inputs)$biology[[
      .opal_engine_first_biology(inputs$events)]]$natural_mortality
    data.frame(age = rep(.opal_output_ages(data[["config"]], inputs$options), ncol(M)),
               value = as.vector(M) / dt,
               partition = rep(inputs$partitions$name, each = nrow(M)))
  } else {
    data.frame(age = .opal_plot_age_classes(input$data) * dt,
               value = input$object$report()$M_a / dt, partition = "all")
  }

  ggplot(mortality, aes(x = .data$age, y = .data$value)) +
    geom_line(linetype = "dashed") +
    labs(x = if (is.null(input$meta)) "Age" else "Age (years)",
         y = if (is.null(input$meta)) "Natural mortality" else "Natural mortality (per year)") +
    .opal_theme() +
    scale_x_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    scale_y_continuous(
      limits = c(0, NA),
      expand = expansion(mult = c(0, 0.05))
    ) +
    .opal_plot_by_partition(mortality)
}
