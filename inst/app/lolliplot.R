lolliplot_variant_rows <- function(maf) {
  maf %>%
    dplyr::filter(
      !is.na(Hugo_Symbol), Hugo_Symbol != "", !Hugo_Symbol %in% c("TMB", "MSI"),
      !Variant_Classification %in% c("rearrangement", "truncation", "amplification", "fusion",
                                     "TMB_MSI_high", "duplication", "exon_skipping", "deletion",
                                     "inversion", "loss"),
      !stringr::str_detect(amino.acid.change, "c\\.|_")
    ) %>%
    dplyr::distinct(Chromosome, Start_Position, End_Position, Reference_Allele, Tumor_Seq_Allele2,
                    Tumor_Sample_Barcode, Hugo_Symbol, Variant_Classification, amino.acid.change) %>%
    dplyr::mutate(position = as.numeric(stringr::str_extract(amino.acid.change, "[0-9]+"))) %>%
    dplyr::filter(is.finite(position), position > 0)
}

lolliplot_cohort_variants <- reactive({
  variants <- lolliplot_variant_rows(req(OUTPUT_DATA$oncoprint_Data_MAF_target))
  list(variants = variants, by_gene = split(seq_len(nrow(variants)), variants$Hugo_Symbol))
})

lolliplot_selected_variants <- reactive({
  rows <- lolliplot_cohort_variants()
  shiny::validate(shiny::need(length(rows$by_gene) > 0L, "No plottable variants match these filters."))
  gene <- req(input$lolliplot_gene)
  indices <- req(rows$by_gene[[gene]])
  variants <- rows$variants[indices, ]
  points <- variants %>%
    dplyr::count(position, amino.acid.change, Variant_Classification, name = "frequency")
  list(gene = gene, case_count = dplyr::n_distinct(variants$Tumor_Sample_Barcode),
       variant_count = nrow(variants), points = points)
})

output$lolliplot_selection <- renderUI({
  cohort_overview(OUTPUT_DATA$oncoprint_cohort)
})

output$lolliplot_gene_counts <- renderUI({
  req(length(lolliplot_cohort_variants()$by_gene))
  selected <- lolliplot_selected_variants()
  tags$dl(
    class = "lolliplot-metrics",
    div(tags$dt("Cases with plotted variants"),
        tags$dd(format(selected$case_count, big.mark = ",", trim = TRUE))),
    div(tags$dt("Plotted variant occurrences"),
        tags$dd(format(selected$variant_count, big.mark = ",", trim = TRUE)))
  )
})

lolliplot_protein_annotations <- function(response) {
  if (!inherits(response, "response") || httr::http_error(response)) return(NULL)
  tryCatch({
    proteins <- httr::content(response, as = "parsed", encoding = "UTF-8")
    dplyr::bind_rows(lapply(proteins, function(protein) {
      if (is.list(protein) && length(protein$features)) drawProteins::extract_feat_acc(protein)
    }))
  }, error = function(error) NULL)
}

lolliplot_accessions <- reactive({
  path <- app_path("source", "UniProt.txt")
  if (file.exists(path)) {
    utils::read.delim(path, fileEncoding = "UTF-8-BOM", colClasses = "character")
  }
})

lolliplot_protein <- reactive({
  gene <- req(input$lolliplot_gene)
  if (!gene %in% c("NKX2_1", "NKX3_1", "H1_2", "H3_4", "H3_5", "H3_3A", "H3_3B")) {
    gene <- sub("_.*$", "", gene)
  }
  if (!grepl("^[[:alnum:]_.-]+$", gene)) return(NULL)
  filename <- paste0(gene, ".rda")
  cache_file <- file.path(tempdir(), filename)
  candidates <- c(app_path("source", "lolliplot", filename), cache_file,
                  file.path("source", "lolliplot", filename))
  for (file in candidates[file.exists(candidates)]) {
    cached <- new.env(parent = emptyenv())
    response <- tryCatch({
      load(file, envir = cached)
      cached$prots_feat
    }, error = function(error) NULL)
    annotations <- lolliplot_protein_annotations(response)
    if (NROW(annotations)) return(annotations)
  }

  accessions <- lolliplot_accessions()
  accession <- accessions$UniProt_ID[which(accessions$Hugo_Symbol == gene)]
  if (length(accession) != 1L || !nzchar(accession)) return(NULL)
  response <- tryCatch(
    httr::GET("https://www.ebi.ac.uk/proteins/api/features", httr::accept_json(),
              httr::timeout(5), query = list(offset = 0, size = 100, accession = gsub(" ", ",", accession))),
    error = function(error) NULL
  )
  annotations <- lolliplot_protein_annotations(response)
  if (NROW(annotations)) {
    # Write a complete cache file before replacing any previous response.
    temp_file <- tempfile(tmpdir = dirname(cache_file))
    on.exit(unlink(temp_file))
    prots_feat <- response
    tryCatch({
      save(prots_feat, file = temp_file)
      file.rename(temp_file, cache_file)
    }, error = function(error) NULL)
  }
  annotations
})

output$figure_lolliplot2 <- ggiraph::renderGirafe({
  selected <- lolliplot_selected_variants()
  threshold <- req(input$lolliplot_no)
  points <- selected$points
  points$tooltip <- sprintf("アミノ酸変化: %s\n変異の出現回数: %s",
                            points$amino.acid.change, points$frequency)
  points$highlight <- points$frequency >= threshold
  max_frequency <- max(points$frequency)
  g <- ggplot(points, aes(x = position, y = frequency)) +
    ggiraph::geom_segment_interactive(
      data = points[!points$highlight, ], aes(xend = position, y = 0, yend = frequency, tooltip = tooltip),
      colour = "grey50", linewidth = 0.65
    ) +
    ggiraph::geom_segment_interactive(
      data = points[points$highlight, ], aes(xend = position, y = 0, yend = frequency, tooltip = tooltip),
      colour = "#b45309", linewidth = 1.2
    ) +
    ggplot2::scale_x_continuous(breaks = scales::breaks_pretty(n = 8)) +
    ggplot2::scale_y_continuous(breaks = function(limits) pretty(c(0, limits[2]))) +
    labs(title = selected$gene, x = "Amino acid position", y = "Variant occurrences") +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

  annotations <- lolliplot_protein()
  if (NROW(annotations)) {
    annotations <- dplyr::filter(annotations, is.finite(begin), is.finite(end))
    chain <- dplyr::filter(annotations, type == "CHAIN")
    domains <- annotations %>%
      dplyr::filter(type %in% c("DNA_BIND", "DOMAIN", "MOTIF", "REPEAT")) %>%
      dplyr::mutate(description = if_else(type == "DNA_BIND", "DNA binding", description))
    if (nrow(chain)) {
      g <- g + ggplot2::geom_rect(
        data = chain, aes(xmin = begin, xmax = end, ymin = -0.10 * max_frequency, ymax = -0.04 * max_frequency),
        fill = "grey72", inherit.aes = FALSE
      )
    }
    if (nrow(domains)) {
      g <- g + ggiraph::geom_rect_interactive(
        data = domains,
        aes(xmin = begin, xmax = end, ymin = -0.12 * max_frequency, ymax = -0.02 * max_frequency,
            fill = description, tooltip = description),
        inherit.aes = FALSE
      ) + labs(fill = "Protein features")
    }
  }

  g <- g + ggiraph::geom_point_interactive(
    aes(colour = Variant_Classification, tooltip = tooltip, data_id = amino.acid.change), size = 3
  ) +
    scale_colour_discrete(name = "Variant type",
                          labels = function(types) stringr::str_to_sentence(gsub("_", " ", types, fixed = TRUE))) +
    ggrepel::geom_text_repel(
      data = points[points$highlight, ], aes(label = amino.acid.change),
      nudge_y = 0.2, colour = "#92400e", fontface = "bold", size = 3, max.overlaps = Inf, seed = 42
    )
  ggiraph::girafe(ggobj = g, width_svg = 11, height_svg = 5,
                 options = list(ggiraph::opts_sizing(rescale = TRUE)))
})
