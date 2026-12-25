umap_colour_labels <- c(
  cluster = "Mutation cluster", Cancers = "Histology", YoungOld = "Age group",
  EP_option = "Treatment recommended", EP_treat = "Recommended treatment received"
)

output$umap_selection <- renderUI({
  cohort_overview(OUTPUT_DATA$basic_data_cohort)
})

umap_points <- reactive({
  points <- req(OUTPUT_DATA$clustering_Data_mutation_cord)
  dplyr::filter(points, is.finite(V1), is.finite(V2))
})

output$umap_status <- renderUI({
  cohort <- req(OUTPUT_DATA$basic_data_cohort)
  if (cohort$count == 0L) return(NULL)
  if (is.null(OUTPUT_DATA$clustering_Data_mutation_cord) || !nrow(umap_points())) {
    return(p(class = "case-summary-pending", "No UMAP points are available for this cohort and clustering selection."))
  }
  points <- umap_points()
  p(class = "umap-coverage",
    sprintf("%s cases plotted · %s mutation clusters",
            format(dplyr::n_distinct(points$C.CAT調査結果.基本項目.ハッシュID), big.mark = ",", trim = TRUE),
            dplyr::n_distinct(points$cluster, na.rm = TRUE)))
})

output$figure_cluster_subtype <- ggiraph::renderGirafe({
  colour_by <- req(input$color_var_cluster)
  req(colour_by %in% names(umap_colour_labels))
  points <- umap_points()
  req(nrow(points) > 0L)
  flag <- c(`0` = "No", `1` = "Yes")
  points <- points %>%
    dplyr::mutate(
      EP_option = dplyr::coalesce(unname(flag[as.character(EP_option)]), "Unknown"),
      EP_treat = dplyr::coalesce(unname(flag[as.character(EP_treat)]), "Unknown"),
      tooltip_text = sprintf(
        "クラスター  %s\n組織型  %s\n年齢群  %s\n治療推奨  %s\n推奨治療を実施  %s",
        cluster, Cancers, YoungOld, EP_option, EP_treat
      )
    )
  category_count <- dplyr::n_distinct(points[[colour_by]])
  plot <- ggplot(points, aes(V1, V2, colour = .data[[colour_by]])) +
    ggiraph::geom_point_interactive(aes(tooltip = tooltip_text), size = 1.25, alpha = 0.7) +
    labs(x = "UMAP 1", y = "UMAP 2", colour = umap_colour_labels[[colour_by]]) +
    guides(colour = guide_legend(ncol = max(1L, ceiling(category_count / 12)),
                                 override.aes = list(size = 2.6, alpha = 1))) +
    theme_classic(base_size = 12) +
    theme(legend.position = if (category_count <= 6L) "right" else "bottom",
          legend.text = element_text(size = 9))
  ggiraph::girafe(ggobj = plot, width_svg = 10, height_svg = if (category_count <= 6L) 6 else 8)
})

output$umap_cluster_highlights <- renderUI({
  selected <- req(OUTPUT_DATA$clustering_selected_genes)
  clusters <- sort(unique(as.integer(as.character(umap_points()$cluster))))
  clusters <- clusters[!is.na(clusters) & clusters %in% seq_along(selected)]
  req(length(clusters))
  tags$ul(
    class = "umap-highlight-list",
    lapply(clusters, function(cluster) {
      summary <- sub("^[^:]*:", "", selected[[cluster]])
      histology <- sub("/.*$", "", summary)
      variants <- sub("^[^/]*/", "", summary)
      tags$li(strong(sprintf("Cluster %s", cluster)),
              paste("· Histology", if (nzchar(histology)) gsub(";", ", ", histology, fixed = TRUE) else "—",
                    "· Genes", if (nzchar(variants)) gsub(";", ", ", variants, fixed = TRUE) else "—"))
    })
  )
})

umap_summary_table <- function(data, category, label, message) {
  display <- data %>%
    dplyr::transmute(
      Cluster = factor(Cluster), Category = .data[[category]],
      `Cluster denominator` = All_patients, `Cases with feature` = Positive_patients,
      `Share in cluster (%)` = ifelse(All_patients > 0, round(100 * Positive_patients / All_patients, 2), NA_real_),
      `Odds ratio` = OddsRatio, `Fisher p-value` = Pvalue
    )
  names(display)[2L] <- label
  create_datatable_with_confirm(
    display, message, page_length = 25L, scroll_y = "55vh",
    table_options = list(lengthMenu = c(25, 50, 100),
                         language = list(search = "Search results", searchPlaceholder = "Cluster or feature"))
  )
}

output$table_mutation <- DT::renderDataTable(server = TRUE, {
  data <- req(OUTPUT_DATA$clustering_testSummary_mutation)
  umap_summary_table(data, "mutation", "Gene or marker",
                     "FELIS downloaded mutation cluster data in UMAP clustering based on mutations tab")
})

output$table_disease <- DT::renderDataTable(server = TRUE, {
  data <- req(OUTPUT_DATA$clustering_testSummary_disease)
  umap_summary_table(data, "Histology", "Histology",
                     "FELIS downloaded disease data in UMAP clustering based on mutations tab")
})

output$table_basic_data_raw <- DT::renderDataTable(server = TRUE, {
  data <- req(OUTPUT_DATA$clustering_Data_evidence_table)
  display <- dplyr::transmute(
    data, `Gene or marker` = Hugo_Symbol, `Amino acid change` = amino.acid.change,
    `Evidence level` = Evidence_level, Drug, Histology = Cancers, `Cases (n)` = Frequency
  )
  create_datatable_with_confirm(
    display, "FELIS downloaded raw data in UMAP clustering based on mutations tab",
    page_length = 25L, scroll_y = "55vh",
    table_options = list(lengthMenu = c(25, 50, 100))
  )
})
