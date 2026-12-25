output$basic_data_selection <- renderUI({
  cohort_overview(OUTPUT_DATA$basic_data_cohort)
})

output$basic_data_coverage <- renderUI({
  cohort <- req(OUTPUT_DATA$basic_data_cohort)
  if (cohort$count == 0L) return(NULL)
  if (cohort$included == 0L) {
    return(p(class = "case-summary-pending", "No results are available for this cohort and clustering selection."))
  }
  if (cohort$included < cohort$count) {
    p(class = "basic-data-coverage",
      sprintf("%s of %s selected cases matched the clustering data",
              format(cohort$included, big.mark = ",", trim = TRUE),
              format(cohort$count, big.mark = ",", trim = TRUE)))
  }
})

output$table_basic_data <- DT::renderDataTable(server = TRUE, {
  data <- req(OUTPUT_DATA$clustering_Summary_Table)
  labels <- c(
    Diseases = "Histology",
    sample_is_primary_tumor = "Primary specimens (n)",
    sample_is_metastatic_tumor = "Metastatic specimens (n)",
    sample_is_unknown_tumor = "Unknown specimen site (n)",
    tumor_purity_0_25 = "Tumor purity <25% (n)",
    tumor_purity_25_50 = "Tumor purity 25–<50% (n)",
    tumor_purity_50_75 = "Tumor purity 50–<75% (n)",
    tumor_purity_75_100 = "Tumor purity 75–100% (n)",
    tumor_purity_NA = "Unknown tumor purity (n)",
    age_median = "Median age",
    age_lowest = "Minimum age",
    age_highest = "Maximum age",
    age_range_25 = "Age Q1",
    age_range_75 = "Age Q3",
    male = "Male (n)",
    female = "Female (n)",
    sex_unknown = "Unknown sex (n)",
    oncogenic_driver_plus = "Oncogenic alterations detected (n)",
    oncogenic_driver_minus = "No oncogenic alterations detected (n)",
    TMB_median = "Median TMB",
    TMB_lowest = "Minimum TMB",
    TMB_highest = "Maximum TMB",
    TMB_range_25 = "TMB Q1",
    TMB_range_75 = "TMB Q3",
    entropy = "Cluster entropy",
    brain = "Brain metastasis (n)",
    brain_no = "No brain metastasis (n)",
    bone = "Bone metastasis (n)",
    bone_no = "No bone metastasis (n)",
    lung = "Lung metastasis (n)",
    lung_no = "No lung metastasis (n)",
    liver = "Liver metastasis (n)",
    liver_no = "No liver metastasis (n)",
    option = "Treatment recommended (%)",
    treat = "Recommended treatment received (%)",
    time_before_CGP = "Median days from first-line treatment to CGP",
    time_after_CGP = "Median survival after CGP (days)"
  )
  names(data) <- dplyr::coalesce(unname(labels[names(data)]), names(data))
  create_datatable_with_confirm(
    data, "FELIS downloaded forest plot data in Basic data tab",
    page_length = 25L, scroll_y = "55vh",
    table_options = list(lengthMenu = c(25, 50, 100),
                         language = list(search = "Search summary", searchPlaceholder = "Histology or value"))
  )
})

basic_data_table <- reactive({
  data <- req(OUTPUT_DATA$clustering_Summary_Table)
  data$Diseases <- factor(data$Diseases, levels = sort(as.character(data$Diseases), decreasing = TRUE))
  data
})

basic_data_plot_height <- function() {
  data <- OUTPUT_DATA$clustering_Summary_Table
  max(510, 150 + 33 * NROW(data))
}

basic_data_plot_style <- function() {
  list(coord_flip(), theme_classic(base_size = 12),
       theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(),
             legend.position = "bottom", plot.title = element_text(face = "bold", size = 13)))
}

basic_data_boxplot <- function(data, metric, title, axis) {
  finite <- data[is.finite(data[[metric]]), , drop = FALSE]
  ggplot(finite, aes(diagnosis, .data[[metric]])) +
    geom_boxplot(outlier.shape = NA, fill = "#dcefee", colour = "#235d64") +
    scale_x_discrete(drop = FALSE) +
    labs(title = title, x = NULL, y = axis) +
    basic_data_plot_style()
}

basic_data_share_plot <- function(data, columns, labels, colours, title, legend) {
  shares <- data %>%
    dplyr::select(Diseases, dplyr::all_of(columns)) %>%
    tidyr::pivot_longer(-Diseases, names_to = "category", values_to = "count") %>%
    dplyr::mutate(category = factor(category, levels = columns, labels = labels))
  ggplot(shares, aes(Diseases, count, fill = category)) +
    geom_col(position = position_fill(reverse = TRUE)) +
    scale_x_discrete(drop = FALSE) +
    scale_y_continuous(labels = scales::label_percent()) +
    scale_fill_manual(values = stats::setNames(colours, labels), drop = FALSE) +
    labs(title = title, x = NULL, y = "Share of cases", fill = legend) +
    basic_data_plot_style()
}

basic_data_metric_plot <- function(data, metric, title, percent = FALSE) {
  measured <- data[is.finite(data[[metric]]) & data[[metric]] >= 0, , drop = FALSE]
  graph <- ggplot(measured, aes(Diseases, .data[[metric]])) +
    scale_x_discrete(drop = FALSE) +
    labs(title = title, x = NULL, y = if (percent) "Share of cases" else "Median days") +
    basic_data_plot_style()
  if (percent) {
    graph + geom_point(colour = "#176f68", size = 2.6) +
      scale_y_continuous(limits = c(0, 100), labels = scales::label_percent(scale = 1))
  } else {
    graph + geom_col(fill = "#287988", width = 0.6) +
      scale_y_continuous(limits = c(0, NA))
  }
}

output$figure_base <- renderPlot({
  data <- basic_data_table()
  cases <- req(OUTPUT_DATA$clustering_Data_case_target)
  cases$diagnosis <- factor(cases$diagnosis, levels = levels(data$Diseases))
  gridExtra::grid.arrange(
    basic_data_boxplot(cases, "症例.基本情報.年齢", "Age at CGP", "Years"),
    basic_data_share_plot(data, c("female", "male", "sex_unknown"), c("Female", "Male", "Unknown"),
                          c("#347eaa", "#74528f", "#a4b1b5"), "Sex", NULL),
    basic_data_boxplot(cases, "TMB", "Tumor mutational burden", "Mutations per megabase"),
    basic_data_share_plot(data, c("oncogenic_driver_plus", "oncogenic_driver_minus"),
                          c("Detected", "None detected"), c("#287988", "#a4b1b5"),
                          "Oncogenic alterations", NULL),
    ncol = 2
  )
}, height = basic_data_plot_height)

output$figure_base_metastasis <- renderPlot({
  data <- basic_data_table()
  sites <- c(Brain = "brain", Bone = "bone", Lung = "lung", Liver = "liver")
  graphs <- lapply(names(sites), function(site) {
    column <- sites[[site]]
    basic_data_share_plot(data, c(column, paste0(column, "_no")), c("Yes", "No"),
                          c("#287988", "#a4b1b5"), paste(site, "metastasis"), NULL)
  })
  gridExtra::grid.arrange(grobs = graphs, ncol = 2)
}, height = basic_data_plot_height)

output$figure_base_treatment <- renderPlot({
  data <- basic_data_table()
  gridExtra::grid.arrange(
    basic_data_metric_plot(data, "option", "Treatment recommended", percent = TRUE),
    basic_data_metric_plot(data, "treat", "Recommended treatment received", percent = TRUE),
    basic_data_metric_plot(data, "time_before_CGP", "First-line treatment to CGP"),
    basic_data_metric_plot(data, "time_after_CGP", "Median survival after CGP"),
    ncol = 2
  )
}, height = basic_data_plot_height)
