oncoprint_logic <- function(include_patient_table = FALSE) {
  analysis_env <- new.env()
  prepare_cohort <- is.null(OUTPUT_DATA$oncoprint_Data_oncoprint)
  if (prepare_cohort) clear_reactive_data(OUTPUT_DATA)
  with(analysis_env, {
    withProgress(message = "Preparing Oncoprint data…", {
      req(input$gene_group_analysis, input$patho)
      Data_case_target = Data_case()
      reports <- Data_report()
      if(input$gene_group_analysis %in% c("Only cases with mutations in the gene set are analyzed", "Only cases without mutations in the gene set are analyzed")){
        Data_case_target = Data_case_target %>%
          dplyr::filter(C.CAT調査結果.基本項目.ハッシュID %in%
                          reports$Tumor_Sample_Barcode)
      }
      if(length(unique(Data_case_target$症例.基本情報.がん種.OncoTree.)) > 50){
        Data_case_target$症例.基本情報.がん種.OncoTree. = Data_case_target$症例.基本情報.がん種.OncoTree.LEVEL1.
        Data_case_target$症例.基本情報.がん種.OncoTree..名称. = Data_case_target$症例.基本情報.がん種.OncoTree.LEVEL1.
      }
      Data_oncoprint = Data_case_target %>%
        dplyr::select(C.CAT調査結果.基本項目.ハッシュID,
                      症例.基本情報.がん種.OncoTree.,
                      YoungOld,
                      Lymph_met,
                      Brain_met,
                      Lung_met,
                      Bone_met,
                      Liver_met,
                      Other_met) %>%
        dplyr::distinct(C.CAT調査結果.基本項目.ハッシュID, .keep_all=TRUE) %>%
        dplyr::arrange(C.CAT調査結果.基本項目.ハッシュID)
      case_ids <- Data_oncoprint$C.CAT調査結果.基本項目.ハッシュID
      Data_MAF <- reports %>%
        dplyr::filter(
          Tumor_Sample_Barcode %in% case_ids,
          !str_detect(Hugo_Symbol, ","),
          Hugo_Symbol != "",
          Evidence_level %in% c("", "A", "B", "C", "D", "E", "F"),
          Variant_Classification != "expression"
        ) %>%
        dplyr::arrange(desc(Evidence_level)) %>%
        dplyr::distinct(Tumor_Sample_Barcode, Hugo_Symbol, Start_Position, .keep_all = TRUE)
      Data_MAF$TMB <- pmin(Data_MAF$TMB, 30)
      Data_MAF_target <- Data_MAF
      if(input$patho == "Only pathogenic muts"){
        Data_MAF_target = Data_MAF_target %>%
          dplyr::filter(Evidence_level == "F")
      } else {
        Data_MAF_target = Data_MAF_target %>%
          dplyr::filter(!Hugo_Symbol %in% c("TMB", "MSI") | Evidence_level == "F")
      }
      Data_MAF_target_tmp = Data_MAF_target %>%
        dplyr::distinct(Tumor_Sample_Barcode, Hugo_Symbol, amino.acid.change, .keep_all = T) %>%
        dplyr::arrange(Tumor_Sample_Barcode, Hugo_Symbol, amino.acid.change)
      incProgress(1 / 8)

      if (prepare_cohort) {
        filters <- case_summary_filters(input, Data_case_raw())
        filters[["Variant scope"]] <- if (input$patho == "Only pathogenic muts") "Pathogenic variants only" else "All variants"
        OUTPUT_DATA$oncoprint_cohort <- list(count = nrow(Data_oncoprint), filters = filters)
        OUTPUT_DATA$oncoprint_age_cutoff <- input$mid_age
        OUTPUT_DATA$oncoprint_Data_oncoprint <- Data_oncoprint
        OUTPUT_DATA$oncoprint_Data_MAF_target <- Data_MAF_target_tmp
      }
      if (!include_patient_table) return(invisible(NULL))

      Data_case_target = Data_case_target %>%
        dplyr::select(C.CAT調査結果.基本項目.ハッシュID,
                      症例.基本情報.年齢,
                      #YoungOld,
                      Lymph_met,
                      Brain_met,
                      Lung_met,
                      Bone_met,
                      Liver_met,
                      Other_met,
                      EP_option,
                      EP_treat,
                      症例.基本情報.性別.名称.,
                      症例.背景情報.初回治療前のステージ分類.名称.,
                      症例.背景情報.病理診断名,
                      症例.背景情報.臨床診断名,
                      症例.検体情報.病理診断名,
                      症例.基本情報.がん種.OncoTree.,
                      症例.基本情報.がん種.OncoTree..名称.,
                      症例.基本情報.がん種.OncoTree.LEVEL1.,
                      症例.検体情報.パネル.名称.,
                      症例.背景情報.ECOG.PS.名称.,
                      症例.背景情報.喫煙歴有無.名称.,
                      症例.背景情報.アルコール多飲有無.名称.,
                      症例.背景情報.重複がん有無.異なる臓器..名称.,
                      症例.背景情報.多発がん有無.同一臓器..名称.,
                      症例.がん種情報.登録時転移部位.名称.,
                      症例.検体情報.腫瘍細胞含有割合,
                      症例.検体情報.検体採取部位.名称.,
                      症例.背景情報.診断日,
                      症例.管理情報.登録日,
                      症例.転帰情報.転帰.名称.,
                      症例.転帰情報.最終生存確認日,
                      症例.転帰情報.死亡日,
                      症例.検体情報.検体採取日.腫瘍組織.
        )
      Data_Best_Evidence_Level = reports %>%
        dplyr::filter(
          Tumor_Sample_Barcode %in% case_ids,
          !str_detect(Hugo_Symbol, ",") &
            Hugo_Symbol != "" &
            Evidence_level %in% c("A","B","C","D","E") &
            Variant_Classification != "expression"
        ) %>%
        dplyr::arrange(Evidence_level) %>%
        dplyr::distinct(Tumor_Sample_Barcode,
                        .keep_all = TRUE) %>%
        dplyr::select(Tumor_Sample_Barcode, Evidence_level)
      colnames(Data_Best_Evidence_Level) = c("C.CAT調査結果.基本項目.ハッシュID", "Best Evidence Level")
      Data_case_target = left_join(Data_case_target, Data_Best_Evidence_Level,
                               by = "C.CAT調査結果.基本項目.ハッシュID")
      Data_case_target$`Best Evidence Level`[is.na(Data_case_target$`Best Evidence Level`)] = "None"

      Data_drug = Data_drug_raw()
      filtered_data <- Data_drug %>%
        dplyr::select(ID, 投与開始日, Drug)
      filtered_data = filtered_data %>%
        dplyr::left_join((Data_case_target %>%
                            dplyr::select(C.CAT調査結果.基本項目.ハッシュID, 症例.検体情報.検体採取日.腫瘍組織.) %>%
                            dplyr::distinct( C.CAT調査結果.基本項目.ハッシュID,.keep_all = T)),
                         by=c("ID" = "C.CAT調査結果.基本項目.ハッシュID")) %>%
        dplyr::filter(投与開始日 < 症例.検体情報.検体採取日.腫瘍組織.)
      filtered_data$Drug[is.na(filtered_data$Drug)] = ""
      filtered_data <- filtered_data %>%
        dplyr::filter(Drug != "") %>%
        dplyr::select(ID, Drug)
      summarized_data <- filtered_data %>%
        group_by(ID) %>%
        summarise(
          検査前使用薬剤 = paste(unique(Drug), collapse = ","),
          .groups = "drop"
        )
      Data_case_target <- Data_case_target %>%
        distinct(C.CAT調査結果.基本項目.ハッシュID, .keep_all = TRUE) %>%
        left_join(summarized_data, by = c("C.CAT調査結果.基本項目.ハッシュID" = "ID")) %>%
        dplyr::arrange(C.CAT調査結果.基本項目.ハッシュID)
      Data_case_target$検査前使用薬剤[is.na(Data_case_target$検査前使用薬剤)] <- ""
      incProgress(1 / 8)
      Data_TMB = (Data_MAF %>%
                    dplyr::distinct(Tumor_Sample_Barcode, TMB))
      colnames(Data_TMB) = c("C.CAT調査結果.基本項目.ハッシュID", "TMB_raw")
      Data_case_target = left_join(Data_case_target,
                                   Data_TMB,
                                   by = "C.CAT調査結果.基本項目.ハッシュID")
      Data_case_target$TMB_raw[is.na(Data_case_target$TMB_raw)] <- 0
      Data_MAF_target_tmp = Data_MAF_target_tmp %>%
        dplyr::mutate(
          Evidence = case_when(
            Evidence_level == "F" ~ "Oncogenic",
            TRUE ~ ""
          ))
      gene_list = unique(c(input$gene,
                           names(sort(table(Data_MAF_target$Hugo_Symbol),
                                      decreasing = T))))
      gene_list = gene_list[gene_list %in% unique(Data_MAF_target$Hugo_Symbol)]
      gene_list = head(gene_list, input$gene_no)
      # ② Data_MAF_target_tmp から gene_list に含まれる遺伝子について、
      #    サンプルごとに amino.acid.change をカンマ区切りでまとめる
      gene_data <- Data_MAF_target_tmp %>%
        filter(Hugo_Symbol %in% gene_list) %>%
        group_by(Tumor_Sample_Barcode, Hugo_Symbol) %>%
        summarise(Variant_mut = paste(amino.acid.change, collapse = ","), .groups = "drop") %>%
        pivot_wider(names_from = Hugo_Symbol,
                    values_from = Variant_mut,
                    values_fill = list(Variant_mut = ""))

      # ③ gene_table の初期化：各サンプル（Data_case_target のハッシュID）を行とし、
      #     gene_list の各遺伝子を列とする。gene_table$target_gene_sequence は別途追加。
      gene_table <- Data_case_target %>%
        select(Tumor_Sample_Barcode = `C.CAT調査結果.基本項目.ハッシュID`)

      # gene_data のサンプルIDと gene_table の ID をキーに left_join
      gene_table <- gene_table %>%
        left_join(gene_data, by = c("Tumor_Sample_Barcode" = "Tumor_Sample_Barcode"))

      # gene_table に不足している列（gene_list に存在するが、gene_data にないサンプル）を空文字に補完
      if (!is.null(gene_list) && length(gene_list) > 0 && !all(is.na(gene_list))) {
        gene_table <- gene_table %>%
          mutate(across(all_of(gene_list), ~ replace_na(.x, ""))) %>%
          mutate(target_gene_sequence = "")
      } else {
        gene_table <- gene_table %>%
          mutate(target_gene_sequence = "")
      }
      # 1. 最頻出の Hugo_Symbol を取得
      if(!is.null(input$special_gene) && input$special_gene != ""){
        gene_name = input$special_gene[[1]]
      } else {
        gene_name = names(sort(table(Data_MAF_target_tmp$Hugo_Symbol),decreasing = T))
        gene_name = gene_name[!is.na(gene_name)]
        gene_name = gene_name[gene_name %in% gene_list][1L]
      }
      # 2. 該当遺伝子のデータを抽出し Variant_mut を作成
      tmp_mut <- Data_MAF_target_tmp %>%
        filter(Hugo_Symbol == gene_name) %>%
        mutate(Variant_mut = paste0("chr", Chromosome, ":", Start_Position, "_",
                                    Reference_Allele, ">", Tumor_Seq_Allele2, "_", Evidence))
      # 3. サンプルごとに Variant_mut を結合（カンマ区切り）
      mutations_summary <- tmp_mut %>%
        group_by(Tumor_Sample_Barcode) %>%
        summarise(variants = paste(Variant_mut, collapse = ","), .groups = "drop")
      # 4. gene_table に、すでに target_gene_sequence が空なら variants を、そうでなければ既存と結合した文字列に更新
      gene_table <- gene_table %>%
        left_join(mutations_summary, by = "Tumor_Sample_Barcode") %>%
        mutate(target_gene_sequence = if_else(
          is.na(target_gene_sequence) | target_gene_sequence == "",
          variants,
          paste(target_gene_sequence, variants, sep = ",")
        )) %>%
        select(-variants)  # 不要な列は削除
      incProgress(1 / 8)

      Data_case_target = left_join(Data_case_target,
                                   gene_table,
                                   by = c("C.CAT調査結果.基本項目.ハッシュID" = "Tumor_Sample_Barcode"))
      Data_case_target_table = Data_case_target %>% dplyr::select(-症例.基本情報.がん種.OncoTree.)
      replacements <- c(
        "症例\\.検体情報\\.病理診断名" = "症例.検体情報.提出検体の病理診断名",
        "C.CAT調査結果\\.基本項目\\." = "",
        "症例\\.EP後レジメン情報\\." = "",
        "症例\\.基本情報\\." = "",
        "症例\\.検体情報\\." = "",
        "症例\\.背景情報\\." = "",
        "症例\\.がん種情報\\." = "",
        "症例\\.転帰情報\\." = "",
        "症例\\.管理情報\\." = "",
        "\\.名称\\." = "",
        "target_gene_sequence" = paste0(gene_name, "_sequence (set Gene to analyze)"),
        "ハッシュID" = "ID",
        "年齢" = "Age",
        "性別" = "Sex",
        "初回治療前のステージ分類" = "Stage at diagnosis",
        "提出検体の病理診断名" = "Diagnosis with CGP test specimen",
        "病理診断名" = "Pathological diagnosis",
        "臨床診断名" = "Clinical diagnosis",
        "がん種.OncoTree." = "OncoTree classification",
        "がん種.OncoTree.LEVEL1." = "OncoTree LEVEL 1",
        "パネル" = "Panel",
        "喫煙歴有無" = "Smoking history",
        "アルコール多飲有無" = "Heavy alcohol drinking",
        "重複がん有無.異なる臓器." = "Multiple cancer in multiple organ",
        "多発がん有無.同一臓器." = "Multiple tumor nodules in a organ",
        "登録時転移部位" = "Metastasis site at CGP test timing",
        "腫瘍細胞含有割合" = "Tumor content rate",
        "検体採取部位" = "Sampling site",
        "診断日" = "Diagnosis date",
        "登録日" = "Enrollment date",
        "転帰" = "Final survival status",
        "最終生存確認日" = "Last survival confirmation date",
        "死亡日" = "Date of death",
        "検体採取日.腫瘍組織." = "Sampling date of tumor tissue",
        "検査前使用薬剤" = "Drugs used before CGP test"
      )

      # 一括置換
      new_names <- str_replace_all(colnames(Data_case_target_table), replacements)
      colnames(Data_case_target_table) <- new_names
      OUTPUT_DATA$oncoprint_Data_case_target_table = Data_case_target_table
      incProgress(1 / 30)
    })
  })
  rm(analysis_env)
}

output$download_mutation_data = downloadHandler(
  filename = "table_mutation_data.csv",
  content = function(file) {
    req(OUTPUT_DATA$oncoprint_Data_case_target_table)
    write_excel_csv(OUTPUT_DATA$oncoprint_Data_case_target_table, file)
  }
)
output$table_patient = DT::renderDataTable(server = TRUE,{
  req(OUTPUT_DATA$oncoprint_Data_case_target_table)
  create_datatable_with_confirm(OUTPUT_DATA$oncoprint_Data_case_target_table, "FELIS downloaded raw data in Table of clinical and mutation information per patient tab")
})

output$figure_lolliplot2 = renderGirafe({
  req(input$lolliplot_gene, input$lolliplot_no,
      OUTPUT_DATA$oncoprint_Data_MAF_target)
  withProgress(message = "Internet access may be necessary", {
    lolliplot_gene = input$lolliplot_gene
    if(lolliplot_gene == ""){
      lolliplot_gene = oncoprint_gene_rank()[1L]
      req(!is.na(lolliplot_gene))
    }
    data_lolliplot = OUTPUT_DATA$oncoprint_Data_MAF_target %>%
      dplyr::select(Chromosome,
                    Start_Position,
                    End_Position,
                    Reference_Allele,
                    Tumor_Seq_Allele2,
                    Tumor_Sample_Barcode,
                    Hugo_Symbol,
                    Variant_Classification,
                    amino.acid.change) %>%
      dplyr::filter(!Variant_Classification %in% c("rearrangement",
                                                   "truncation",
                                                   "amplification",
                                                   "fusion",
                                                   "TMB_MSI_high",
                                                   "duplication",
                                                   "exon_skipping",
                                                   "deletion",
                                                   "inversion",
                                                   "loss")) %>%
      dplyr::filter(!str_detect(amino.acid.change, "c.")) %>%
      dplyr::filter(!str_detect(amino.acid.change, "_")) %>%
      dplyr::filter(Hugo_Symbol == lolliplot_gene)
    if(nrow(data_lolliplot) == 0){
      g = gg_empty()
    } else {
      var<-unique(data_lolliplot[!duplicated(data_lolliplot),])#remove duplicates
      var[order(var$Hugo_Symbol,gsub("([A-Z]+)([0-9]+)","\\2",var$amino.acid.change)),]#order
      var.freq<-plyr::count(var,c("Hugo_Symbol","amino.acid.change","Variant_Classification"))
      var.aanum<-unlist(lapply(regmatches(var.freq$amino.acid.change,gregexpr(pattern="*(\\d+)",var.freq$amino.acid.change)),function(x) x[[1]]))
      var.plot.data<-cbind(var.freq,as.numeric(as.character(var.aanum)))#hard way to remove factor
      colnames(var.plot.data)[5]<-"var.aanum"
      var.plot.data = var.plot.data[var.plot.data$var.aanum >=1 & is.finite(var.plot.data$var.aanum) & !is.na(var.plot.data$var.aanum),]

      var.plot<-isolate(var.plot.data)
      var.plot<-var.plot[var.plot$Hugo_Symbol==lolliplot_gene,]
      var.plot<-var.plot[order(var.plot$var.aanum),]
      var.plot$amino.acid.change<-as.character(var.plot$amino.acid.change)
      var.plot$tooltip_text <- paste0(
        "Amino acid: ", var.plot$amino.acid.change, "\n",
        "Frequency: ", var.plot$freq
      )
      incProgress(1 / 4)

      g<-ggplot(var.plot,aes(var.aanum,freq,color=Variant_Classification,tooltip = tooltip_text,label=amino.acid.change)) +
        geom_segment_interactive(aes(x=var.aanum,y=0,xend=var.aanum,yend=freq),
                                 color=ifelse(var.plot$freq>=input$lolliplot_no,"orange","grey50"),
                                 linewidth=ifelse(var.plot$freq>=input$lolliplot_no,1.3,0.7)) +
        geom_point_interactive(aes(color = Variant_Classification,
                                   tooltip = tooltip_text,
                                   data_id = amino.acid.change), size = 3) +
        geom_text_repel_interactive(nudge_y=0.2,
                                    color=ifelse(var.plot$freq>=input$lolliplot_no,"orange",NA),
                                    size=ifelse(var.plot$freq>=input$lolliplot_no,3,3),
                                    fontface="bold", max.overlaps=Inf) +
        theme_classic() +
        theme(plot.title=element_text(face="bold",size=(15),hjust=0),axis.text.x=element_text(angle=90,hjust=1)) +
        labs(y="Mutation frequency in our dataset",
             title=paste(nrow(data_lolliplot), " small scale variants of ",lolliplot_gene," in the dataset",sep="")) +
        scale_y_continuous(breaks=seq(0,max(var.plot$freq),max(floor(max(var.plot$freq)/100)*10,5)),name="Frequency")
      proteins_acc<-read.table(file(app_path("source/UniProt.txt"),
                                    encoding='UTF-8-BOM'),header=T)
      if(!lolliplot_gene %in% c("NKX2_1", "NKX3_1","H1_2", "H3_4","H3_5","H3_3A","H3_3B")){
        lolliplot_gene_raw = str_split(lolliplot_gene, "_",simplify = T)[[1]]
      } else {
        lolliplot_gene_raw = lolliplot_gene
      }
      if(length(proteins_acc[proteins_acc$Hugo_Symbol==lolliplot_gene_raw,2]) == 1){
        proteins_acc<-proteins_acc[proteins_acc$Hugo_Symbol==lolliplot_gene_raw,2]
        proteins_acc_url<-gsub(" ","%2C",proteins_acc)
        baseurl<-"https://www.ebi.ac.uk/proteins/api/features?offset=0&size=100&accession="
        URL<-paste0(baseurl,proteins_acc_url)
        incProgress(1 / 6)
        flag_lolliplot = 0
        if(file.exists(paste0(app_path("source/lolliplot/", lolliplot_gene_raw, ".rda")))){
          load(paste0(app_path("source/lolliplot/", lolliplot_gene_raw, ".rda")))
          flag_lolliplot = 1
        } else if(file.exists(paste0(tempdir(), "/", lolliplot_gene_raw, ".rda"))){
          load(paste0(tempdir(), "/", lolliplot_gene_raw, ".rda"))
          flag_lolliplot = 1
        } else if(file.exists(paste0("source/lolliplot/", lolliplot_gene_raw, ".rda"))){
          load(paste0("source/lolliplot/", lolliplot_gene_raw, ".rda"))
          flag_lolliplot = 1
        } else {
          prots_feat<-try(GET(URL,accept_json()), silent = FALSE)
          if (class(prots_feat) != "try-error"){
            flag_lolliplot = 1
            save(prots_feat, file=paste0(tempdir(), "/", lolliplot_gene_raw, ".rda"))
          }
        }
        if (flag_lolliplot == 1){
          prots_feat_red<-(httr::content(prots_feat))
          incProgress(1 / 6)
          features_total_plot<-NULL
          for(i in 1:length(prots_feat_red)){
            features_temp<-drawProteins::extract_feat_acc(prots_feat_red[[i]])
            features_temp$order<-i
            features_total_plot<-rbind(features_total_plot,features_temp)
          }
          plot_start<-0
          plot_end<-max(features_total_plot$end)
          if(nrow(features_total_plot)>0){
            g <- g +
              geom_rect_interactive(data=features_total_plot[1,],
                                    mapping=aes(xmin=plot_start,xmax=plot_end,ymin=-0.08*max(var.plot$freq),ymax=-0.06*max(var.plot$freq)),
                                    colour="grey",
                                    fill="grey",
                                    inherit.aes=F)
          }
          if("CHAIN"%in%(unique(features_total_plot$type))){
            g <- g +
              geom_rect_interactive(data=features_total_plot[features_total_plot$type=="CHAIN",],
                                    mapping=aes(xmin=begin,xmax=end,ymin=-0.1*max(var.plot$freq),ymax=-0.04*max(var.plot$freq)),
                                    colour="grey",
                                    fill="grey",
                                    inherit.aes=F)
          }
          incProgress(1 / 6)
          if("DNA_BIND"%in%(unique(features_total_plot$type))) {
            features_total_plot[features_total_plot$type=="DNA_BIND","description"] <- features_total_plot[features_total_plot$type=="DNA_BIND","type"]
            g <- g +
              geom_rect_interactive(data=features_total_plot[features_total_plot$type=="DNA_BIND",],
                                    mapping=aes(xmin=begin,xmax=end,ymin=-0.12*max(var.plot$freq),ymax=-0.02*max(var.plot$freq),fill=description),
                                    inherit.aes=F)
          }
          if("DOMAIN"%in%(unique(features_total_plot$type))){
            g <- g +
              geom_rect_interactive(data=features_total_plot[features_total_plot$type=="DOMAIN",],
                                    mapping=aes(xmin=begin,xmax=end,ymin=-0.12*max(var.plot$freq),ymax=-0.02*max(var.plot$freq),fill=description),
                                    inherit.aes=F)
          }
          if("MOTIF"%in%(unique(features_total_plot$type))){
            g <- g +
              geom_rect_interactive(data=features_total_plot[features_total_plot$type=="MOTIF",],
                                    mapping=aes(xmin=begin,xmax=end,ymin=-0.12*max(var.plot$freq),ymax=-0.02*max(var.plot$freq),fill=description),
                                    inherit.aes=F)
          }
          if("REPEAT"%in%(unique(features_total_plot$type))){
            g <- g +
              geom_rect_interactive(data=features_total_plot[features_total_plot$type=="REPEAT",],
                                    mapping=aes(xmin=begin,xmax=end,ymin=-0.12*max(var.plot$freq),ymax=-0.02*max(var.plot$freq),fill=description),
                                    inherit.aes=F)
          }
          g <- g +
            scale_x_continuous(breaks=round(seq(plot_start,plot_end,by=50), digits = 0),name="Amino acid number")
        }
      }
      incProgress(1 / 6)
    }
  })
  ggiraph::girafe(ggobj = g,width_svg = 15,height_svg = 5, options = list(opts_sizing(rescale = FALSE)))
})


oncoprint_gene_rank <- reactive({
  maf <- req(OUTPUT_DATA$oncoprint_Data_MAF_target)
  names(sort(table(maf$Hugo_Symbol), decreasing = TRUE))
})

oncoprint_display_genes <- reactive({
  gene_count <- input$oncoprint_gene_no
  req(length(gene_count) == 1L, is.finite(gene_count), gene_count >= 1)
  ranked <- oncoprint_gene_rank()
  head(unique(c(intersect(input$oncoprint_gene, ranked), ranked)), floor(gene_count))
})

oncoprint_ordered_genes <- reactive({
  genes <- oncoprint_display_genes()
  unique(c(intersect(input$gene_order, genes), genes))
})

oncoprint_sampled_cases <- reactive({
  cases <- req(OUTPUT_DATA$oncoprint_Data_oncoprint)
  limit <- oncoprint_sampling()$limit
  if (nrow(cases) > limit) cases <- cases[sample.int(nrow(cases), limit), , drop = FALSE]
  cases
})

output$oncoprint_selection <- renderUI({
  cohort <- OUTPUT_DATA$oncoprint_cohort
  sampled_count <- if (!is.null(cohort)) nrow(oncoprint_sampled_cases())
  cohort_overview(cohort, if (!is.null(sampled_count) && sampled_count < cohort$count) sampled_count)
})

oncoprint_mutation_matrices <- function(maf, samples, genes, mutation_types) {
  gene <- match(maf$Hugo_Symbol, genes)
  sample <- match(maf$Tumor_Sample_Barcode, samples)
  shown <- !is.na(gene) & !is.na(sample)
  positions <- split(which(shown), maf$Variant_Classification[shown], drop = TRUE)
  types <- intersect(mutation_types, names(positions))
  matrices <- lapply(types, function(type) {
    mat <- matrix(FALSE, nrow = length(genes), ncol = length(samples),
                  dimnames = list(genes, samples))
    hits <- positions[[type]]
    mat[cbind(gene[hits], sample[hits])] <- TRUE
    mat
  })
  setNames(matrices, types)
}

oncoprint_case_order <- function(mutations) {
  altered <- Reduce(`|`, mutations)
  keys <- lapply(seq_len(nrow(altered)), function(i) altered[i, ])
  do.call(order, c(keys, list(decreasing = TRUE, method = "radix")))
}

oncoprint_plot_data <- reactive({
  cases <- oncoprint_sampled_cases()
  shiny::validate(shiny::need(nrow(cases) > 0L, "No cases match these filters."))
  genes <- oncoprint_ordered_genes()
  shiny::validate(shiny::need(length(genes) > 0L, "No gene alterations are available for these filters."))
  ids <- cases$C.CAT調査結果.基本項目.ハッシュID
  maf <- OUTPUT_DATA$oncoprint_Data_MAF_target %>%
    dplyr::filter(Tumor_Sample_Barcode %in% ids, Variant_Classification %in% names(color_mut))
  tmb <- maf$TMB[match(ids, maf$Tumor_Sample_Barcode)]
  tmb[is.na(tmb)] <- 0
  mutations <- oncoprint_mutation_matrices(maf, ids, genes, names(color_mut))
  shiny::validate(
    shiny::need(length(mutations) > 0L, "No alterations were found for the plotted cases and selected genes.")
  )
  list(cases = cases, tmb = tmb, mutations = mutations, case_order = oncoprint_case_order(mutations))
})

output$figure_oncoprint <- renderPlot({
  oncoprint_option <- req(input$oncoprint_option)
  plot_data <- oncoprint_plot_data()
  Data_oncoprint <- plot_data$cases
  Data_TMB <- plot_data$tmb
  column_title <- sprintf("Oncoprint (%s cases)", format(nrow(Data_oncoprint), big.mark = ",", trim = TRUE))
  mid_age <- OUTPUT_DATA$oncoprint_age_cutoff
  withProgress(message = "Drawing Oncoprint…", {
    colPal3 <- colorRampPalette(brewer.pal(11, "Spectral"))
    anno_diag = Data_oncoprint$症例.基本情報.がん種.OncoTree.
    anno_age = Data_oncoprint$YoungOld
    Data_oncoprint = Data_oncoprint %>%
      dplyr::mutate(anno_meta = case_when(
        Lymph_met == "Yes" ~ "(+)",
        Brain_met == "Yes" ~ "(+)",
        Lung_met == "Yes" ~ "(+)",
        Bone_met == "Yes" ~ "(+)",
        Liver_met == "Yes" ~ "(+)",
        Other_met == "Yes" ~ "(+)",
        TRUE ~ "(-)"))
    anno_meta = Data_oncoprint$anno_meta
    diag_list = names(sort(table(anno_diag),decreasing = TRUE))
    diag_list = factor(diag_list, levels = diag_list)
    diag_col = colPal3(length(diag_list))
    names(diag_col) = diag_list
    diag_list2 = sort(unique(anno_diag))
    diag_col2 = diag_col
    names(diag_col2) = diag_list2
    sample_order <- plot_data$case_order
    groups <- switch(
      oncoprint_option,
      "Sort by pathology" = match(anno_diag, diag_list),
      "Sort by age" = match(anno_age, c("Younger", "Older")),
      "Sort by metastasis status at CGP" = match(anno_meta, c("(+)", "(-)"))
    )
    if (!is.null(groups)) sample_order <- sample_order[order(groups[sample_order], method = "radix")]
    incProgress(1 / 2)
    # 縦に並べる凡例: Mutation Types, Age, Metastasis
    lgd_mut <- Legend(
      at = names(color_mut),
      labels = names(color_mut),
      title = "Mutation Types",
      legend_gp = gpar(fill = unlist(color_mut)),
      direction = "vertical"
    )
    lgd_age <- Legend(
      at = c("Older", "Younger"),
      labels = c("Older", "Younger"),
      title = paste0("Age <= ", mid_age, ", or older"),
      legend_gp = gpar(fill = c("green", "blue")),
      direction = "vertical"
    )
    lgd_meta <- Legend(
      at = c("(+)", "(-)"),
      labels = c("Positive", "Negative"),
      title = "Metastasis",
      legend_gp = gpar(fill = c("purple1", "orange")),
      direction = "vertical"
    )
    if(length(diag_col2) > 100){
      wrap_every <- max(14, ceiling(length(diag_col2) / 7))
      lgd_diag_chunks <- split(names(diag_col2), ceiling(seq_along(names(diag_col2)) / wrap_every))
      lgd_diag_rows <- lapply(seq_along(lgd_diag_chunks), function(i) {
        chunk <- lgd_diag_chunks[[i]]
        if (i == 1) {
          # 1つ目にタイトルを追加
          Legend(
            at = chunk,                          # 凡例項目
            labels = chunk,                      # ラベル
            legend_gp = gpar(fill = diag_col2[chunk]),  # 色設定
            title = "Diagnosis"                  # タイトル
          )
        } else {
          # 2つ目以降はタイトルなし
          Legend(
            at = chunk,                          # 凡例項目
            labels = chunk,                      # ラベル
            legend_gp = gpar(fill = diag_col2[chunk]),   # 色設定
            title = "\u200B"
          )
        }
      })
      # 横方向で分割された凡例をパッキング
      final_lgd_diag_with_title <- do.call(packLegend, c(lgd_diag_rows, list(direction = "horizontal", gap = unit(3, "mm"))))
      # 縦方向に並べる凡例を統合
      vertical_legends <- packLegend(
        lgd_mut,
        lgd_age,
        lgd_meta,
        direction = "vertical",  # 縦に並べる
        gap = unit(3, "mm")
      )
      final_legends = list(vertical_legends, final_lgd_diag_with_title)
    } else {
      wrap_every <- max(10, ceiling(length(diag_col2) / 6))
      lgd_diag_chunks <- split(names(diag_col2), ceiling(seq_along(names(diag_col2)) / wrap_every))
      lgd_diag_rows <- lapply(seq_along(lgd_diag_chunks), function(i) {
        chunk <- lgd_diag_chunks[[i]]
        if (i == 1) {
          # 1つ目にタイトルを追加
          Legend(
            at = chunk,                          # 凡例項目
            labels = chunk,                      # ラベル
            legend_gp = gpar(fill = diag_col2[chunk]),  # 色設定
            title = "Diagnosis"                  # タイトル
          )
        } else {
          # 2つ目以降はタイトルなし
          Legend(
            at = chunk,                          # 凡例項目
            labels = chunk,                      # ラベル
            legend_gp = gpar(fill = diag_col2[chunk]),   # 色設定
            title = "\u200B"
          )
        }
      })
      # 横方向で分割された凡例をパッキング
      final_lgd_diag_with_title <- do.call(packLegend, c(lgd_diag_rows, list(direction = "horizontal", gap = unit(3, "mm"))))
      # 縦方向に並べる凡例を統合
      vertical_legends <- packLegend(
        lgd_age,
        lgd_meta,
        direction = "vertical",  # 縦に並べる
        gap = unit(3, "mm")
      )
      final_legends = list(lgd_mut, vertical_legends, final_lgd_diag_with_title)
    }
    ha = HeatmapAnnotation(
      Diagnosis = anno_diag,
      Age = anno_age,
      Metastasis = anno_meta,
      col = list(Diagnosis = diag_col2,
                 Age = c("Older" = "green", "Younger" = "blue"),
                 Metastasis = c("(+)" = "purple1", "(-)" = "orange")),
      annotation_height = unit(15, "mm"),
      show_legend = FALSE
    )
    hb = HeatmapAnnotation(TMB = anno_points(Data_TMB, size = unit(0.6, "mm"),
                                             ylim = c(0, 30),
                                             axis_param = list(
                                               side = "right",
                                               at = c(0, 10, 20, 30),
                                               labels = c("0", "10", "20", ">30")
                                             )),
                           annotation_height = unit(15, "mm"),
                           show_legend = FALSE)
    ht <- oncoPrint(
      plot_data$mutations,
      column_order = sample_order,
      row_order = seq_len(nrow(plot_data$mutations[[1L]])),
      alter_fun = alter_fun,
      col = color_mut,
      pct_gp = gpar(fontsize = 10),
      column_title = column_title,
      bottom_annotation = ha,
      top_annotation = hb,
      alter_fun_is_vectorized = TRUE
    )
    draw(
      ht,
      show_heatmap_legend = FALSE,
      annotation_legend_list = final_legends,  # 凡例を縦・横に配置
      annotation_legend_side = "bottom",  # 凡例を下部に配置
      heatmap_legend_side = "bottom"      # ヒートマップの凡例も下部に配置
    )
    incProgress(1 / 2)
  })
})


output$dynamic_order <- renderUI({
  display_genes <- oncoprint_display_genes()
  if (!length(display_genes)) return(p("No genes are available for these filters."))
  genes <- isolate(oncoprint_ordered_genes())
  tagList(
    p(class = "oncoprint-help",
      sprintf("%d / %d genes shown", length(genes), length(oncoprint_gene_rank()))),
    p(class = "oncoprint-help", lang = "ja",
      "左からの順が図の上からの順になります。ドラッグするか、遺伝子を選んで左右の矢印キーで移動できます。"),
    div(class = "oncoprint-genes",
        lapply(genes, function(gene) tags$button(type = "button", draggable = "true", gene)))
  )
})

color_mut = c("amplification" = "red",
              "loss" = "blue",
              "nonsense_frameshift" = "green4",
              "TMB_MSI_high" = "orange",
              "exon_skipping" = "red4",
              "small_scale_variant" = "green",
              "duplication" = "pink",
              "rearrangement" = "purple",
              "fusion" = "gray",
              "truncation" = "black",
              "inversion" = "coral2",
              "deletion" = "yellow")
height_ratios <- c(
  amplification = 1.0,
  loss = 0.95,
  nonsense_frameshift = 0.9,
  TMB_MSI_high = 0.85,
  exon_skipping = 0.8,
  small_scale_variant = 0.75,
  duplication = 0.7,
  rearrangement = 0.65,
  fusion = 0.6,
  truncation = 0.55,
  inversion = 0.45,
  deletion = 0.5
)
alter_fun = list(
  background = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0.5, "mm"), h - unit(0.5, "mm"), gp = gpar(fill = "#F4F4F4", col = NA))
  },
  amplification = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0, "pt"), h * height_ratios["amplification"],
              gp = gpar(fill = color_mut["amplification"], col = NA))
  },
  loss = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0, "pt"), h * height_ratios["loss"],
              gp = gpar(fill = color_mut["loss"], col = NA))
  },
  nonsense_frameshift = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0, "pt"), h * height_ratios["nonsense_frameshift"],
              gp = gpar(fill = color_mut["nonsense_frameshift"], col = NA))
  },
  TMB_MSI_high = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0, "pt"), h * height_ratios["TMB_MSI_high"],
              gp = gpar(fill = color_mut["TMB_MSI_high"], col = NA))
  },
  exon_skipping = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0, "pt"), h * height_ratios["exon_skipping"],
              gp = gpar(fill = color_mut["exon_skipping"], col = NA))
  },
  small_scale_variant = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0, "pt"), h * height_ratios["small_scale_variant"],
              gp = gpar(fill = color_mut["small_scale_variant"], col = NA))
  },
  duplication = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0, "pt"), h * height_ratios["duplication"],
              gp = gpar(fill = color_mut["duplication"], col = NA))
  },
  rearrangement = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0, "pt"), h * height_ratios["rearrangement"],
              gp = gpar(fill = color_mut["rearrangement"], col = NA))
  },
  fusion = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0, "pt"), h * height_ratios["fusion"],
              gp = gpar(fill = color_mut["fusion"], col = NA))
  },
  truncation = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0, "pt"), h * height_ratios["truncation"],
              gp = gpar(fill = color_mut["truncation"], col = NA))
  },
  inversion = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0, "pt"), h * height_ratios["inversion"],
              gp = gpar(fill = color_mut["inversion"], col = NA))
  },
  deletion = function(x, y, w, h) {
    grid.rect(x, y, w - unit(0, "pt"), h * height_ratios["deletion"],
              gp = gpar(fill = color_mut["deletion"], col = NA))
  }
)
