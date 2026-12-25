cgp_curve_group_choices <- list(
  "Cohort" = c("Entire cohort" = "entire"),
  "Treatment after CGP" = c(
    "Expert panel recommendation" = "treat_option",
    "Treatment among cases with a recommendation" = "treat_option_pos",
    "Recommendation and treatment status" = "treat_group",
    "Recommended, other, or no treatment" = "treat_group_2",
    "Any treatment vs no treatment" = "treat_group_3",
    "Recommended vs other treatment among treated cases" = "treat_group_6"
  ),
  "Clinical characteristics" = c(
    "Treatment lines before CGP" = "treat_group_4",
    "Best treatment response before CGP" = "treat_group_5",
    "ECOG performance status" = "treat_group_7",
    "ECOG performance status (known only)" = "treat_group_8",
    "Most frequent diagnoses and overall cohort" = "treat_group_9",
    "Testing panel" = "treat_group_10",
    "Highest evidence level" = "treat_group_11",
    "CGP registration year" = "treat_group_12"
  )
)

cgp_curve_group_data <- function(data, choice) {
  data <- dplyr::filter(data, is.finite(time_enroll_final), time_enroll_final > 0, censor %in% c(0, 1))
  cases <- data$C.CAT調査結果.基本項目.ハッシュID
  overlapping <- identical(choice, "treat_group_9")
  group <- switch(
    choice,
    entire = rep("Entire cohort", nrow(data)),
    treat_option = unname(c(`0` = "Not recommended", `1` = "Recommended")[as.character(data$EP_option)]),
    treat_option_pos = ifelse(data$EP_option == 1, as.character(data$treat_group_2), NA_character_),
    treat_group = data$treat_group,
    treat_group_2 = data$treat_group_2,
    treat_group_3 = data$treat_group_3,
    treat_group_4 = ifelse(data$CTx_lines_before_CGP %in% c("0", "1", "2", "3"), as.character(data$CTx_lines_before_CGP), "4+"),
    treat_group_5 = data$pre_CGP_best_RECIST,
    treat_group_6 = ifelse(data$treat_group_2 != "No treatment done", as.character(data$treat_group_2), NA_character_),
    treat_group_7 = data$症例.背景情報.ECOG.PS.名称.,
    treat_group_8 = {
      ps <- data$症例.背景情報.ECOG.PS.名称.
      dplyr::case_when(is.na(ps) | ps == "Unknown" ~ NA_character_,
                       ps %in% c("0", "1") ~ as.character(ps), TRUE ~ "2–4")
    },
    treat_group_9 = data$Cancers,
    treat_group_10 = data$症例.検体情報.パネル.名称.,
    treat_group_11 = data$Best_Evidence_Level,
    treat_group_12 = data$year
  )
  grouped <- data.frame(Case = cases, Time = data$time_enroll_final, Death = data$censor, Group = group)
  if (overlapping) {
    frequent <- head(names(sort(table(group), decreasing = TRUE)), 7)
    grouped <- rbind(grouped[group %in% frequent, ], transform(grouped, Group = "Entire cohort"))
  }
  grouped <- grouped[!is.na(grouped$Group), , drop = FALSE]
  grouped$Group <- factor(grouped$Group)
  list(data = grouped, count = dplyr::n_distinct(grouped$Case), overlapping = overlapping)
}

cgp_curve_selection <- reactive({
  data <- req(OUTPUT_DATA$figure_surv_CGP_Data_survival_interactive)
  choice <- req(input$color_var_surv_CGP)
  req(choice %in% unlist(cgp_curve_group_choices, use.names = FALSE))
  cgp_curve_group_data(data, choice)
})

output$cgp_curves_selection <- renderUI({
  cohort_overview(OUTPUT_DATA$CGP_summary_cohort)
})

output$cgp_curves_grouping <- renderUI({
  selectInput("color_var_surv_CGP", "Group curves by", choices = cgp_curve_group_choices,
              selected = "entire", selectize = FALSE)
})

output$cgp_curves_coverage <- renderUI({
  selected <- cgp_curve_selection()
  p(class = "cgp-curve-coverage",
    sprintf("%s unique cases in this view · %s curves",
            format(selected$count, big.mark = ","), nlevels(selected$data$Group)),
    if (selected$overlapping) span(" · Includes an overall reference curve"))
})

cgp_curve_fit <- reactive({
  data <- cgp_curve_selection()$data
  shiny::validate(shiny::need(nrow(data) > 0L, "No cases can be plotted for this grouping."))
  survival::survfit(survival::Surv(Time, Death) ~ Group, data = data, conf.type = "log-log")
})

cgp_curve_months <- reactive({
  maximum <- max(cgp_curve_selection()$data$Time) / 365.25 * 12
  req(is.finite(maximum), maximum > 0)
  months <- pretty(c(0, min(maximum, 120)), n = 5)
  months[months >= 0 & months <= min(maximum, 120)]
})

output$figure_surv_CGP <- shiny::renderPlot({
  data <- cgp_curve_selection()$data
  fit <- cgp_curve_fit()
  groups <- levels(data$Group)
  sizes <- if (is.null(fit$strata)) length(fit$time) else as.integer(fit$strata)
  curve <- data.frame(Group = rep(groups, sizes), Months = fit$time / 365.25 * 12,
                      Survival = fit$surv, Censored = fit$n.censor)
  curve <- rbind(data.frame(Group = groups, Months = 0, Survival = 1, Censored = 0), curve)
  curve$Group <- factor(curve$Group, levels = groups)
  ggplot2::ggplot(curve, ggplot2::aes(Months, Survival, colour = Group)) +
    ggplot2::geom_step(linewidth = 0.9) +
    ggplot2::geom_point(data = curve[curve$Censored > 0, ], shape = 3, size = 1.5) +
    (if (length(groups) <= 8L) ggplot2::scale_colour_brewer(palette = "Dark2") else ggplot2::scale_colour_hue()) +
    ggplot2::scale_x_continuous(breaks = cgp_curve_months()) +
    ggplot2::scale_y_continuous(labels = scales::label_percent()) +
    ggplot2::coord_cartesian(ylim = c(0, 1), xlim = c(0, min(120, max(curve$Months)))) +
    ggplot2::labs(x = "Months after CGP enrollment", y = "Overall survival probability", colour = NULL) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(legend.position = "bottom")
})

output$cgp_curves_risk <- renderUI({
  data <- cgp_curve_selection()$data
  req(nrow(data) > 0L)
  months <- cgp_curve_months()
  rows <- split(data$Time, data$Group)
  risks <- vapply(months * 365.25 / 12, function(t) {
    vapply(rows, function(times) sum(times >= t), integer(1))
  }, integer(length(rows)))
  tagList(
    h4("Number at risk"),
    cgp_summary_horizon_table(matrix(risks, nrow = length(rows)), months, names(rows))
  )
})

cgp_curve_rmst <- reactive({
  selection <- cgp_curve_selection()
  data <- selection$data
  groups <- unique(as.character(data$Group))
  if (selection$overlapping || length(groups) != 2L) return(NULL)
  requested <- req(input$RMST_CGP)
  tau <- floor(min(requested, vapply(groups, function(group) {
    max(data$Time[data$Group == group]) / 365.25
  }, numeric(1))) * 10) / 10
  if (tau <= 0) return(NULL)
  fit <- tryCatch(
    survRM2::rmst2(data$Time, data$Death, as.integer(data$Group == groups[2L]), tau = tau * 365.25),
    error = function(error) NULL
  )
  if (is.null(fit)) return(NULL)
  list(groups = groups, tau = tau, fit = fit)
})

output$cgp_curves_rmst <- renderUI({
  selected <- cgp_curve_selection()
  requested <- req(input$RMST_CGP)
  rmst <- cgp_curve_rmst()
  tagList(
    p(sprintf("RMST horizon requested in Settings is %g years.", requested)),
    if (is.null(rmst)) {
      if (selected$overlapping || nlevels(selected$data$Group) != 2L) {
        p("An RMST difference is available for two non-overlapping groups.")
      } else {
        p("An RMST difference could not be estimated at a common follow-up horizon.")
      }
    } else {
      fit <- rmst$fit
      values <- c(fit$RMST.arm0$rmst[[1L]], fit$RMST.arm1$rmst[[1L]], fit$unadjusted.result[1L, 1L])
      tagList(
        p(sprintf("The comparison uses a horizon of %g years.", rmst$tau)),
        cgp_summary_table(data.frame(
          Measure = c(rmst$groups, paste(rmst$groups[2L], "minus", rmst$groups[1L])),
          Days = sprintf("%.1f", values),
          `95% CI` = sprintf("%.1f to %.1f", c(fit$RMST.arm0$rmst[[3L]], fit$RMST.arm1$rmst[[3L]], fit$unadjusted.result[1L, 2L]),
                              c(fit$RMST.arm0$rmst[[4L]], fit$RMST.arm1$rmst[[4L]], fit$unadjusted.result[1L, 3L])),
          check.names = FALSE
        ))
      )
    }
  )
})

output$cgp_curves_comparisons <- renderUI({
  data <- cgp_curve_selection()$data
  fit <- cgp_curve_fit()
  estimates <- summary(fit)$table
  estimates <- if (is.null(dim(estimates))) t(estimates) else estimates
  to_months <- function(days) ifelse(is.finite(days), sprintf("%.1f", days / 365.25 * 12), "—")
  group_summary <- cgp_summary_table(data.frame(
    Group = levels(data$Group), Cases = as.integer(estimates[, "records"]),
    `Median survival (months)` = to_months(estimates[, "median"]),
    `95% CI lower` = to_months(estimates[, "0.95LCL"]), `95% CI upper` = to_months(estimates[, "0.95UCL"]),
    check.names = FALSE
  ))
  if (cgp_curve_selection()$overlapping || nlevels(data$Group) < 2L || !any(data$Death == 1L)) {
    return(group_summary)
  }
  formula <- survival::Surv(Time, Death) ~ Group
  tests <- lapply(c(0, 1), function(rho) tryCatch(survival::survdiff(formula, data, rho = rho), error = function(e) NULL))
  p_values <- vapply(tests, function(test) {
    if (is.null(test)) NA_real_ else stats::pchisq(test$chisq, length(test$n) - 1, lower.tail = FALSE)
  }, numeric(1))
  model <- tryCatch(survival::coxph(formula, data), error = function(e) NULL)
  ratios <- if (!is.null(model)) broom::tidy(model, exponentiate = TRUE, conf.int = TRUE)
  tagList(
    group_summary,
    cgp_summary_table(data.frame(Test = c("Log-rank", "Generalized Wilcoxon"),
                                 `p-value` = format.pval(p_values, digits = 3), check.names = FALSE)),
    if (!is.null(ratios) && nrow(ratios)) {
      cgp_summary_table(data.frame(
        Comparison = paste(levels(data$Group)[-1L], "vs", levels(data$Group)[1L]),
        `Hazard ratio` = sprintf("%.2f", ratios$estimate),
        `95% CI` = sprintf("%.2f to %.2f", ratios$conf.low, ratios$conf.high),
        `p-value` = format.pval(ratios$p.value, digits = 3), check.names = FALSE
      ))
    }
  )
})
