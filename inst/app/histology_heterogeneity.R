output$heterogeneity_selection <- renderUI({
  cohort_overview(OUTPUT_DATA$basic_data_cohort)
})

heterogeneity_results <- reactive({
  counts <- req(OUTPUT_DATA$clustering_Data_entropy)
  summary <- req(OUTPUT_DATA$clustering_Summary_Table)
  composition <- counts %>%
    dplyr::filter(samples > 0) %>%
    dplyr::group_by(Disease) %>%
    dplyr::mutate(clustered_cases = sum(samples), share = samples / clustered_cases) %>%
    dplyr::ungroup()
  totals <- dplyr::distinct(composition, Disease, clustered_cases)
  entropy <- summary %>%
    dplyr::select(Disease = Diseases, entropy) %>%
    dplyr::inner_join(totals, by = "Disease")
  list(composition = composition, entropy = entropy)
})

output$heterogeneity_status <- renderUI({
  cohort <- req(OUTPUT_DATA$basic_data_cohort)
  if (cohort$count == 0L) return(NULL)
  if (is.null(OUTPUT_DATA$clustering_Data_entropy)) {
    return(p(class = "case-summary-pending", "No cluster composition is available for this cohort and clustering selection."))
  }
  result <- heterogeneity_results()
  if (!nrow(result$entropy)) {
    return(p(class = "case-summary-pending", "No histology groups have cases with cluster assignments."))
  }
  p(class = "heterogeneity-coverage",
    sprintf("%s cases in the charts · %s histology groups",
            format(sum(result$entropy$clustered_cases), big.mark = ",", trim = TRUE),
            format(nrow(result$entropy), big.mark = ",", trim = TRUE)))
})

output$figure_entropy <- ggiraph::renderGirafe({
  result <- heterogeneity_results()
  entropy <- result$entropy
  req(nrow(entropy) > 0L)
  histology_order <- sort(as.character(entropy$Disease), decreasing = TRUE)
  labels <- setNames(sprintf("%s (n = %s)", entropy$Disease,
                             format(entropy$clustered_cases, big.mark = ",", trim = TRUE)),
                     entropy$Disease)
  composition <- result$composition %>%
    dplyr::mutate(
      Disease = factor(Disease, levels = histology_order),
      cluster = factor(cluster),
      tooltip = sprintf("%s · クラスター %s\n%s／%s症例（%s）",
                        Disease, cluster, format(samples, big.mark = ",", trim = TRUE),
                        format(clustered_cases, big.mark = ",", trim = TRUE),
                        scales::percent(share, accuracy = 0.1))
    )
  entropy <- entropy %>%
    dplyr::mutate(
      Disease = factor(Disease, levels = histology_order),
      value = sprintf("%.2f", ifelse(entropy == 0, 0, entropy)),
      tooltip = sprintf("%s\nShannon entropy  %s bits\n対象 %s症例",
                        Disease, value, format(clustered_cases, big.mark = ",", trim = TRUE))
    )
  n_clusters <- nlevels(composition$cluster)
  legend_rows <- max(1L, ceiling(n_clusters / 8))
  plot_theme <- theme_classic(base_size = 12) +
    theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          plot.title = element_text(face = "bold", size = 13))
  bars <- ggplot(composition, aes(x = share, y = Disease, fill = cluster)) +
    ggiraph::geom_col_interactive(aes(tooltip = tooltip), width = 0.72,
                                  position = position_stack(reverse = TRUE)) +
    scale_fill_discrete(name = "Mutation cluster", guide = guide_legend(nrow = legend_rows, byrow = TRUE)) +
    scale_x_continuous(breaks = seq(0, 1, 0.25), labels = scales::label_percent(),
                       expand = expansion(mult = c(0, 0.02))) +
    scale_y_discrete(labels = labels, drop = FALSE) +
    labs(title = "Cluster composition", x = "Share of assigned cases", y = NULL) +
    plot_theme + theme(legend.position = "bottom")
  points <- ggplot(entropy, aes(x = entropy, y = Disease)) +
    ggiraph::geom_point_interactive(aes(tooltip = tooltip), size = 2.7, colour = "#166963") +
    geom_text(aes(label = value), hjust = -0.35, size = 3.4, colour = "#183140") +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0.04, 0.24))) +
    scale_y_discrete(drop = FALSE) +
    labs(title = "Shannon entropy", x = "Entropy (bits)", y = NULL) +
    plot_theme + theme(axis.text.y = element_blank())

  panels <- cowplot::plot_grid(bars + theme(legend.position = "none"), points, nrow = 1,
                             align = "h", axis = "tb", rel_widths = c(1.75, 1))
  panels_height <- max(3, 1.35 + nrow(entropy) * 0.25)
  legend_height <- 0.35 + 0.25 * legend_rows
  graph <- cowplot::plot_grid(panels, cowplot::get_legend(bars), ncol = 1,
                            rel_heights = c(panels_height, legend_height))
  ggiraph::girafe(ggobj = graph, width_svg = 11, height_svg = panels_height + legend_height)
})
