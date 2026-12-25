output$targeted_therapy_selection <- renderUI({
  cohort <- OUTPUT_DATA$basic_data_cohort
  if (!is.null(cohort)) {
    names(cohort$filters)[names(cohort$filters) == "Variant scope"] <- "Variants used for clustering"
  }
  cohort_overview(cohort)
})

output$targeted_therapy_status <- renderUI({
  cohort <- req(OUTPUT_DATA$basic_data_cohort)
  if (cohort$count > 0L && is.null(OUTPUT_DATA$clustering_y)) {
    p(class = "case-summary-pending", "No therapy evidence results are available for this cohort and clustering selection.")
  } else if (cohort$included < cohort$count) {
    p(class = "targeted-therapy-coverage",
      sprintf("%s of %s selected cases matched the clustering data",
              format(cohort$included, big.mark = ",", trim = TRUE),
              format(cohort$count, big.mark = ",", trim = TRUE)))
  }
})

targeted_therapy_results <- reactive({
  by_cluster <- identical(input$figure_drug_evidence_var, "cluster")
  data <- if (by_cluster) OUTPUT_DATA$clustering_z else OUTPUT_DATA$clustering_y
  req(data, nrow(data) > 0L)
  group <- if (by_cluster) "Clusters" else "Cancers"
  data <- dplyr::rename(data, Group = dplyr::all_of(group))
  list(data = data, label = if (by_cluster) "Mutation cluster" else "Histology")
})

output$figure_drug_evidence <- ggiraph::renderGirafe({
  results <- targeted_therapy_results()
  data <- results$data
  data$Group <- factor(data$Group, levels = rev(levels(data$Group)))
  data$Level <- factor(data$Level, levels = LETTERS[1:5])
  data <- dplyr::mutate(
    data,
    bar_help = sprintf("%s · レベル %s\n該当 %s／対象 %s症例\n割合 %s",
                       Group, Level, format(Patients_with_evidence_level, big.mark = ",", trim = TRUE),
                       format(Patients, big.mark = ",", trim = TRUE),
                       scales::percent(weight, accuracy = 0.1))
  )
  groups <- dplyr::distinct(data, Group, Patients)
  groups$size <- sprintf("n = %s", format(groups$Patients, big.mark = ",", trim = TRUE))
  graph <- ggplot(data, aes(x = Group)) +
    geom_col(data = groups, aes(y = 1), fill = "#edf1f4", width = 0.7) +
    ggiraph::geom_col_interactive(
      data = data[data$weight > 0, , drop = FALSE],
      aes(y = weight, fill = Level, tooltip = bar_help),
      position = position_stack(reverse = TRUE), width = 0.7
    ) +
    geom_text(data = groups, aes(y = 1.02, label = size), hjust = 0, colour = "#435565", size = 3.5) +
    scale_fill_manual(
      name = "Evidence level", breaks = LETTERS[1:5], limits = LETTERS[1:5], drop = FALSE,
      values = c(A = "#155d91", B = "#007d72", C = "#6f53a4", D = "#ae6410", E = "#9d4366")
    ) +
    scale_y_continuous(limits = c(0, 1.18), breaks = seq(0, 1, 0.25),
                       labels = scales::label_percent()) +
    labs(x = results$label, y = "Cases with A–E evidence (%)") +
    coord_flip() +
    theme_classic(base_size = 12) +
    theme(legend.position = "bottom", axis.ticks.y = element_blank(), axis.line.y = element_blank())
  ggiraph::girafe(ggobj = graph, width_svg = 10, height_svg = max(3.8, 1.4 + 0.28 * nrow(groups)))
})

output$table_targeted_therapy <- DT::renderDataTable(server = TRUE, {
  results <- targeted_therapy_results()
  data <- results$data
  display <- data %>%
    dplyr::transmute(Group, `Evidence level` = Level, `Cases at this level` = Patients_with_evidence_level,
                     `Denominator (cases)` = Patients, `Share (%)` = round(100 * weight, 2))
  by_histology <- results$label == "Histology"
  if (by_histology) {
    display[["Treatment recommended (n)"]] <- data$Patients_with_treatment_option
    display[["Recommended treatment received (n)"]] <- data$Patients_received_recommended_treatment
  }
  names(display)[1L] <- results$label
  audit_message <- if (by_histology) {
    "FELIS downloaded disease data in Frequency of patients with targeted therapy tab"
  } else {
    "FELIS downloaded mutation data in Frequency of patients with targeted therapy tab"
  }
  create_datatable_with_confirm(
    display, audit_message,
    page_length = 25L, scroll_y = "55vh",
    table_options = list(lengthMenu = c(25, 50, 100),
                         language = list(search = "Search results", searchPlaceholder = "Group or level"))
  )
})
