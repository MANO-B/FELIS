CGP_valid_followup <- function(data) {
  dplyr::filter(data, is.finite(time_enroll_final), time_enroll_final > 0, is.finite(censor))
}

publish_CGP_summary <- function(followup, cohort) {
  competing <- prepare_competing_risk_data(followup)
  OUTPUT_DATA$CGP_cr_data <- competing
  OUTPUT_DATA$CGP_cr_summary <- summarize_competing_risk_data(competing)
  OUTPUT_DATA$CGP_cr_cif <- tryCatch(estimate_treatment_cif(competing), error = identity)
  OUTPUT_DATA$CGP_summary_OS_data <- dplyr::filter(followup, censor %in% c(0, 1)) %>%
    dplyr::select(time_enroll_final, censor)
  OUTPUT_DATA$CGP_summary_cohort <- cohort
}

cgp_summary_months <- seq(0, 24, by = 6)

output$cgp_summary_selection <- renderUI({
  cohort_overview(OUTPUT_DATA$CGP_summary_cohort)
})

output$cgp_summary_metrics <- renderUI({
  cohort <- req(OUTPUT_DATA$CGP_summary_cohort)
  if (cohort$count == 0L) return(NULL)
  competing <- req(OUTPUT_DATA$CGP_cr_summary)$summary
  values <- c("Overall survival cohort" = nrow(OUTPUT_DATA$CGP_summary_OS_data),
              "Competing-risk cohort" = competing$N_valid,
              "Excluded before competing-risk checks" = cohort$count - competing$N_total,
              "Excluded at competing-risk checks" = competing$N_excluded)
  tags$dl(class = "cgp-summary-metrics", lapply(names(values), function(label) {
    div(tags$dt(label), tags$dd(format(values[[label]], big.mark = ",", trim = TRUE)))
  }))
})

cgp_summary_table <- function(data) {
  div(class = "cgp-summary-table",
      tags$table(class = "table table-striped table-condensed",
                 tags$thead(tags$tr(lapply(names(data), function(label) tags$th(scope = "col", label)))),
                 tags$tbody(lapply(seq_len(nrow(data)), function(i) {
                   tags$tr(tags$th(scope = "row", data[[1L]][i]),
                           lapply(data[-1L], function(column) tags$td(column[i])))
                 }))))
}

cgp_summary_horizon_table <- function(values, months, items) {
  table <- as.data.frame(lapply(as.data.frame(values), function(column) {
    format(column, big.mark = ",", scientific = FALSE, trim = TRUE)
  }), check.names = FALSE)
  names(table) <- paste(format(months, trim = TRUE, digits = 4), "months")
  cgp_summary_table(data.frame(Measure = items, table, check.names = FALSE))
}

cgp_summary_plot_style <- function(y_label) {
  list(
    ggplot2::scale_x_continuous(breaks = cgp_summary_months),
    ggplot2::scale_y_continuous(labels = scales::label_percent(), breaks = seq(0, 1, by = 0.25)),
    ggplot2::coord_cartesian(xlim = range(cgp_summary_months), ylim = c(0, 1)),
    ggplot2::labs(x = "Months after CGP enrollment", y = y_label, colour = NULL),
    ggplot2::theme_classic(base_size = 13),
    ggplot2::theme(legend.position = "bottom")
  )
}

output$figure_CGP_summary_OS <- shiny::renderPlot({
  data <- req(OUTPUT_DATA$CGP_summary_OS_data)
  shiny::validate(shiny::need(nrow(data) > 0, "No valid overall survival observations."))
  fit <- survival::survfit(survival::Surv(time_enroll_final, censor) ~ 1, data = data)
  curve <- data.frame(Months = c(0, fit$time / 365.25 * 12),
                      Survival = c(1, fit$surv), Censored = c(0L, fit$n.censor))
  ggplot2::ggplot(curve, ggplot2::aes(Months, Survival)) +
    ggplot2::geom_step(colour = "#176e66", linewidth = 1) +
    ggplot2::geom_point(data = curve[curve$Censored > 0, ], shape = 3, colour = "#176e66") +
    cgp_summary_plot_style("Overall survival probability")
})

output$cgp_summary_OS_risk <- renderUI({
  data <- req(OUTPUT_DATA$CGP_summary_OS_data)
  req(nrow(data) > 0L)
  times <- cgp_summary_months * 365.25 / 12
  at_risk <- vapply(times, function(time) sum(data$time_enroll_final >= time), integer(1))
  tagList(h4("Overall survival risk set"),
          cgp_summary_horizon_table(rbind(at_risk), cgp_summary_months, "Number at risk"))
})

output$figure_CGP_survival_summary_CIF <- shiny::renderPlot({
  cif <- req(OUTPUT_DATA$CGP_cr_cif)
  shiny::validate(shiny::need(!inherits(cif, "error"), "Cumulative incidence estimates are unavailable."))
  event_labels <- c(`1 1` = "Recommended therapy started", `1 2` = "Death before therapy")
  events <- intersect(names(event_labels), names(cif$fit))
  curve <- dplyr::bind_rows(lapply(events, function(event) {
    d <- cif$fit[[event]]
    data.frame(Months = d$time / 365.25 * 12, CIF = d$est, Event = event_labels[[event]])
  }))
  shiny::validate(shiny::need(nrow(curve) > 0, "No cumulative incidence curves available."))
  colours <- setNames(c("#3979A8", "#bf503a"), event_labels)
  ggplot2::ggplot(curve, ggplot2::aes(Months, CIF, colour = Event)) +
    ggplot2::geom_step(linewidth = 1) +
    ggplot2::scale_colour_manual(values = colours, breaks = unname(event_labels)) +
    cgp_summary_plot_style("Cumulative incidence")
})

output$cgp_summary_CIF_risk <- renderUI({
  data <- req(OUTPUT_DATA$CGP_cr_data)
  req(any(data$cr_valid %in% TRUE))
  counts <- summarize_CGP_cr_followup(data, cgp_summary_months)
  tagList(
    h4("Competing-risk set and cumulative observed counts"),
    cgp_summary_horizon_table(
      rbind(counts$Number_at_risk, counts$Treatment_events, counts$Competing_deaths, counts$Right_censored),
      counts$Months,
      c("Number at risk", "Recommended therapy started", "Deaths before therapy", "Right censored")
    )
  )
})

output$cgp_summary_estimates <- renderUI({
  cif <- req(OUTPUT_DATA$CGP_cr_cif)
  req(!inherits(cif, "error"))
  data <- req(OUTPUT_DATA$CGP_cr_data)
  estimates <- round(100 * cif$timepoints$est, 2)
  items <- sub("^1 1$", "Recommended therapy started", rownames(estimates))
  items <- sub("^1 2$", "Death before therapy", items)
  months <- cif$times / 365.25 * 12
  counts <- summarize_CGP_cr_followup(data, months)
  tagList(
    h4("Estimated cumulative incidence (%)"),
    cgp_summary_horizon_table(estimates, months, items),
    tags$details(
      class = "cgp-summary-guide",
      tags$summary("Observed counts at estimation horizons"),
      p(lang = "ja", "Crude treatment uptakeは観測された治療開始数を最初の解析対象数で割った割合です。"),
      cgp_summary_horizon_table(
        rbind(counts$Initial_N, counts$Number_at_risk, counts$Treatment_events,
              counts$Competing_deaths, counts$Right_censored, counts$Event_free_observed,
              round(counts$Crude_treatment_pct, 2)),
        months,
        c("Initial cohort", "Number at risk", "Recommended therapy started", "Deaths before therapy",
          "Right censored", "Event-free and observed after this time", "Crude treatment uptake (%)")
      )
    )
  )
})

output$CGP_survival_summary <- renderUI({
  summary <- req(OUTPUT_DATA$CGP_cr_summary)
  fields <- c(N_total = "Entered competing-risk checks", N_valid = "Included in competing-risk analysis",
              N_excluded = "Excluded at competing-risk checks", N_treatment = "Recommended therapy started",
              N_death = "Death before therapy", N_censored = "Right censored",
              N_followup_extended = "Follow-up extended to documented therapy start",
              N_zero_time = "Valid event at enrollment")
  tagList(
    cgp_summary_table(data.frame(Measure = unname(fields),
                                Cases = format(as.numeric(summary$summary[names(fields)]),
                                               big.mark = ",", trim = TRUE))),
    h4("Exclusion reasons"),
    if (nrow(summary$exclusions)) {
      cgp_summary_table(data.frame(Reason = summary$exclusions$cr_exclusion_reason,
                                  Cases = format(summary$exclusions$N, big.mark = ",", trim = TRUE)))
    } else p("No cases were excluded at the competing-risk checks.")
  )
})
