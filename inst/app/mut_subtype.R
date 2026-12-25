mut_subtype_logic <- function() {
  req(input$gene_group_analysis, input$patho, input$gene_no)
  clear_reactive_data(OUTPUT_DATA)

  withProgress(message = "Preparing variant rates by histology…", {
    selected_cases <- Data_case()
    if (input$gene_group_analysis %in% c("Only cases with mutations in the gene set are analyzed",
                                         "Only cases without mutations in the gene set are analyzed")) {
      selected_cases <- dplyr::filter(
        selected_cases, C.CAT調査結果.基本項目.ハッシュID %in% Data_report()$Tumor_Sample_Barcode
      )
    }
    case_ids <- unique(selected_cases$C.CAT調査結果.基本項目.ハッシュID)
    filters <- case_summary_filters(input, Data_case_raw())
    filters[["Variant scope"]] <- if (input$patho == "Only pathogenic muts") "Pathogenic variants only" else "All variants"
    use_organ_group <- dplyr::n_distinct(selected_cases$症例.基本情報.がん種.OncoTree.) > 50L
    cohort <- list(count = length(case_ids), filters = filters, use_organ_group = use_organ_group)
    if (!length(case_ids)) {
      OUTPUT_DATA$variant_histology_cohort <- cohort
      return(invisible(NULL))
    }

    histology_column <- if (use_organ_group) {
      "症例.基本情報.がん種.OncoTree.LEVEL1."
    } else {
      "症例.基本情報.がん種.OncoTree."
    }
    histologies <- selected_cases %>%
      dplyr::distinct(Tumor_Sample_Barcode = C.CAT調査結果.基本項目.ハッシュID,
                      Disease = .data[[histology_column]]) %>%
      dplyr::filter(!is.na(Disease), Disease != "")

    variants <- Data_report() %>%
      dplyr::filter(
        Tumor_Sample_Barcode %in% case_ids,
        !stringr::str_detect(Hugo_Symbol, ","),
        Hugo_Symbol != "", Evidence_level %in% c("", "A", "B", "C", "D", "E", "F"),
        Variant_Classification != "expression"
      ) %>%
      dplyr::arrange(dplyr::desc(Evidence_level)) %>%
      dplyr::distinct(Tumor_Sample_Barcode, Hugo_Symbol, Start_Position, .keep_all = TRUE)
    variants <- if (input$patho == "Only pathogenic muts") {
      dplyr::filter(variants, Evidence_level == "F")
    } else {
      dplyr::filter(variants, !Hugo_Symbol %in% c("TMB", "MSI") | Evidence_level == "F")
    }
    variants <- dplyr::distinct(variants, Tumor_Sample_Barcode, Hugo_Symbol)
    gene_counts <- table(variants$Hugo_Symbol)
    ranked_genes <- names(sort(gene_counts[gene_counts > 0L], decreasing = TRUE))
    genes <- head(unique(c(intersect(input$gene, ranked_genes), ranked_genes)), input$gene_no)

    if (length(genes) && nrow(histologies)) {
      denominators <- dplyr::count(histologies, Disease, name = "cases")
      numerators <- variants %>%
        dplyr::filter(Hugo_Symbol %in% genes) %>%
        dplyr::inner_join(histologies, by = "Tumor_Sample_Barcode", relationship = "many-to-many") %>%
        dplyr::count(Disease, Gene = Hugo_Symbol, name = "altered")
      rates <- tidyr::expand_grid(Disease = sort(denominators$Disease), Gene = genes) %>%
        dplyr::left_join(denominators, by = "Disease") %>%
        dplyr::left_join(numerators, by = c("Disease", "Gene")) %>%
        dplyr::mutate(
          altered = dplyr::coalesce(altered, 0L),
          freq = altered / cases * 100
        )
      OUTPUT_DATA$figure_mut_subtype_plot_Data_tmp <- rates
    }
    OUTPUT_DATA$variant_histology_cohort <- cohort
  })
}

output$variant_histology_selection <- renderUI({
  cohort_overview(OUTPUT_DATA$variant_histology_cohort)
})

output$variant_histology_status <- renderUI({
  cohort <- req(OUTPUT_DATA$variant_histology_cohort)
  if (cohort$count == 0L) return(NULL)
  rates <- OUTPUT_DATA$figure_mut_subtype_plot_Data_tmp
  if (is.null(rates)) {
    return(p(class = "case-summary-pending", "No variant rates can be shown for these filters."))
  }

  p(class = "variant-histology-coverage",
    sprintf("%s histology groups · %s genes and markers",
            dplyr::n_distinct(rates$Disease), dplyr::n_distinct(rates$Gene)),
    if (cohort$use_organ_group) span(" · Grouped by OncoTree organ group"))
})

output$figure_mut_subtype_plot <- ggiraph::renderGirafe({
  rates <- req(OUTPUT_DATA$figure_mut_subtype_plot_Data_tmp)
  histology_labels <- rates %>%
    dplyr::distinct(Disease, cases) %>%
    dplyr::mutate(label = sprintf("%s (n = %s)", Disease, format(cases, big.mark = ",", trim = TRUE)))
  rates <- rates %>%
    dplyr::mutate(
      Gene = factor(Gene, levels = unique(Gene)),
      Disease = factor(Disease, levels = rev(histology_labels$Disease)),
      rate_label = ifelse(freq > 0 & freq < 0.1, "<0.1%", sprintf("%.1f%%", freq)),
      text_colour = ifelse(freq >= 78, "#ffffff", "#0b1520"),
      tooltip = sprintf("%s · %s\n変異あり %s／対象 %s症例\n変異率 %s",
                        Disease, Gene, format(altered, big.mark = ",", trim = TRUE),
                        format(cases, big.mark = ",", trim = TRUE), rate_label)
    )
  n_genes <- nlevels(rates$Gene)
  n_histologies <- nlevels(rates$Disease)
  graph <- ggplot(rates, aes(Gene, Disease)) +
    ggiraph::geom_tile_interactive(aes(fill = freq, tooltip = tooltip), colour = "#dce7eb", linewidth = 0.3) +
    scale_fill_gradient(low = "#ffffff", high = "#13548a", limits = c(0, 100),
                        breaks = seq(0, 100, 25), labels = scales::label_percent(scale = 1),
                        name = "Variant rate") +
    scale_y_discrete(labels = setNames(histology_labels$label, histology_labels$Disease)) +
    labs(x = "Gene or marker", y = "Histology group") +
    theme_classic(base_size = 12) +
    theme(axis.text.x = element_text(face = "italic", angle = 45, hjust = 1),
          axis.ticks = element_blank(), axis.line = element_blank(), legend.position = "bottom")
  if (n_genes <= 60L) {
    graph <- graph +
      geom_text(aes(label = rate_label, colour = text_colour), size = 3) +
      scale_colour_identity()
  }
  ggiraph::girafe(
    ggobj = graph, width_svg = max(7.5, min(50, 3 + 0.55 * n_genes)),
    height_svg = max(3, 1.9 + 0.32 * n_histologies),
    options = list(ggiraph::opts_sizing(rescale = FALSE))
  )
})
