CGP_benefit_analysis_logic <- function() {
  analysis_env <- new.env()
  clear_reactive_data(OUTPUT_DATA)
  OUTPUT_DATA$CGP_competing_risk_ui <- NULL
  OUTPUT_DATA$CGP_cr_auc_boot <- NULL
  OUTPUT_DATA$CGP_revision_input <- NULL
  OUTPUT_DATA$CGP_revision_temporal <- NULL
  OUTPUT_DATA$CGP_revision_breast <- NULL
  gc()
  with(analysis_env, {
    withProgress(message = sample(nietzsche)[1], {
      Data_case_target = Data_case()
      N_CGP_input <- nrow(Data_case_target)
      if(input$gene_group_analysis %in% c("Only cases with mutations in the gene set are analyzed", "Only cases without mutations in the gene set are analyzed")){
        Data_case_target = Data_case_target %>%
          dplyr::filter(C.CAT調査結果.基本項目.ハッシュID %in%
                          Data_report()$Tumor_Sample_Barcode)
      }
      Data_case_target = Data_case_target %>%
        dplyr::select(C.CAT調査結果.基本項目.ハッシュID,
                      症例.基本情報.年齢,
                      Lymph_met,
                      Brain_met,
                      Lung_met,
                      Bone_met,
                      Liver_met,
                      Other_met,
                      EP_option,
                      EP_treat,
                      YoungOld,
                      症例.基本情報.性別.名称.,
                      症例.基本情報.がん種.OncoTree.,
                      症例.基本情報.がん種.OncoTree..名称.,
                      症例.基本情報.がん種.OncoTree.LEVEL1.,
                      症例.検体情報.パネル.名称.,
                      症例.背景情報.ECOG.PS.名称.,
                      症例.背景情報.喫煙歴有無.名称.,
                      症例.背景情報.アルコール多飲有無.名称.,
                      症例.背景情報.重複がん有無.異なる臓器..名称.,
                      症例.背景情報.多発がん有無.同一臓器..名称.,
                      症例.管理情報.登録日,
                      HER2_IHC,
                      MSI_PCR,
                      MMR_IHC,
                      final_observe,
                      censor,
                      CTx_lines_before_CGP,
                      pre_CGP_best_RECIST,
                      treat_group,
                      treat_group_2,
                      treat_group_3,
                      time_enroll_final,
                      time_palliative_final,
                      time_palliative_enroll,
                      time_2L_final,
                      time_diagnosis_enroll,
                      time_diagnosis_final,
                      time_2L_enroll,
                      time_enroll_treat
        )
      if(input$HER2 == "No"){
        Data_case_target = Data_case_target %>%
          dplyr::select(-HER2_IHC)
      } else {
        Data_case_target = Data_case_target %>%
          dplyr::filter(
            HER2_IHC != "Unknown"
          )
      }
      if(input$MSI == "No"){
        Data_case_target = Data_case_target %>%
          dplyr::select(-MSI_PCR)
      } else {
        Data_case_target = Data_case_target %>%
          dplyr::filter(
            MSI_PCR != "Unknown"
          )
      }
      if(input$MMR == "No"){
        Data_case_target = Data_case_target %>%
          dplyr::select(-MMR_IHC)
      } else {
        Data_case_target = Data_case_target %>%
          dplyr::filter(
            MMR_IHC != "Unknown"
          )
      }
      Data_case_target$Cancers = Data_case_target$症例.基本情報.がん種.OncoTree.
      Data_drug = Data_drug_raw()
      if(nrow(Data_case_target)>0){
        Data_case_target = Data_case_target %>%
          dplyr::distinct(.keep_all = TRUE, C.CAT調査結果.基本項目.ハッシュID)
        N_CGP_before_sampling <- nrow(Data_case_target)
        max_samples = isolate(input$nomogram_max_samples)
        max_samples = ifelse(is.null(max_samples), 200000, max_samples)
        if (nrow(Data_case_target) > max_samples){
          sample_indices = sample(nrow(Data_case_target),max_samples)
          Data_case_target = Data_case_target[sample_indices, ]
        } else {
          Data_case_target = Data_case_target
        }

        N_CGP_after_sampling <- nrow(Data_case_target)
        Data_MAF = Data_report() %>%
          dplyr::filter(
            !str_detect(Hugo_Symbol, ",") &
              Hugo_Symbol != "" &
              Evidence_level %in% c("","A","B","C","D","E","F") &
              Variant_Classification != "expression"
          ) %>%
          dplyr::arrange(desc(Evidence_level)) %>%
          dplyr::distinct(Tumor_Sample_Barcode,
                          Hugo_Symbol,
                          Start_Position,
                          .keep_all = TRUE)
        if(length(Data_MAF[Data_MAF$TMB > 30,]$TMB) > 0){
          Data_MAF[Data_MAF$TMB > 30,]$TMB = 30
        }
        ID_evidence_ABC = unique((Data_report() %>%
                                    dplyr::filter(
                                      Evidence_level %in% input$evidence_level) %>%
                                    dplyr::arrange(Tumor_Sample_Barcode))$Tumor_Sample_Barcode)
        Data_report_TMB = Data_MAF %>%
          dplyr::filter(Tumor_Sample_Barcode %in%
                          Data_case_target$C.CAT調査結果.基本項目.ハッシュID) %>%
          dplyr::select(Tumor_Sample_Barcode, TMB) %>%
          dplyr::distinct(Tumor_Sample_Barcode, .keep_all=T)
        colnames(Data_report_TMB) = c("C.CAT調査結果.基本項目.ハッシュID", "TMB")
        Data_case_target = left_join(Data_case_target, Data_report_TMB,
                                     by = "C.CAT調査結果.基本項目.ハッシュID")

        Data_MAF_target = Data_MAF %>%
          dplyr::filter(Tumor_Sample_Barcode %in%
                          Data_case_target$C.CAT調査結果.基本項目.ハッシュID)
        if(input$patho == "Only pathogenic muts"){
          Data_MAF_target = Data_MAF_target %>%
            dplyr::filter(Evidence_level == "F")
        }
        Data_MAF_target = Data_MAF_target %>%
          dplyr::distinct(Tumor_Sample_Barcode, Hugo_Symbol, .keep_all = T)
        Gene_list = unique(names(sort(table(Data_MAF_target$Hugo_Symbol),
                                      decreasing = T)))

        # ============================================================
        # Competing risk data for Outcome 3
        # ============================================================

        Data_outcome3 <- Data_case_target %>%
          prepare_competing_risk_data() %>%
          dplyr::transmute(
            ID = C.CAT調査結果.基本項目.ハッシュID,
            cr_time,
            cr_status,
            cr_valid,
            cr_exclusion_reason
          )

        # ============================================================
        # Revision analysis cohort
        # ============================================================

        revision_cutoff <- as.Date(
          "2030-12-31"
        )

        Data_revision_cohort <-
          prepare_revision_cohort(

            case_data = Data_case_target,

            outcome3 = Data_outcome3,

            evidence_ids = ID_evidence_ABC,

            cutoff = revision_cutoff
          )

        # ============================================================
        # Competing risk exclusion reasons
        # ============================================================

        OUTPUT_DATA$CGP_cr_exclusion_reasons <-
          Data_outcome3 %>%

          dplyr::filter(
            !cr_valid
          ) %>%

          dplyr::count(

            cr_exclusion_reason,

            name = "N",

            sort = TRUE
          ) %>%

          dplyr::mutate(

            Pct_all =
              100 * N / nrow(Data_outcome3),

            Pct_excluded =
              100 * N / sum(N)
          )

        # Exclusions according to recorded treatment status
        # This is important for assessment of selection bias.

        OUTPUT_DATA$CGP_cr_exclusion_by_treatment <-
          Data_outcome3 %>%

          dplyr::left_join(

            Data_case_target %>%

              dplyr::transmute(

                ID =
                  C.CAT調査結果.基本項目.ハッシュID,

                EP_treat = as.character(EP_treat),

                EP_option = as.character(EP_option)
              ),

            by = "ID"

          ) %>%

          dplyr::group_by(

            EP_option,

            EP_treat

          ) %>%

          dplyr::summarise(

            N = dplyr::n(),

            Valid = sum(
              cr_valid %in% TRUE
            ),

            Excluded = sum(
              !cr_valid
            ),

            Excluded_pct =
              100 * Excluded / N,

            .groups = "drop"
          )

        stopifnot(

          sum(
            OUTPUT_DATA$CGP_cr_exclusion_reasons$N
          ) == sum(
            !Data_outcome3$cr_valid
          )
        )

        # Check patient ID uniqueness
        if (anyDuplicated(Data_outcome3$ID) > 0L) {
          stop(
            "Duplicated patient IDs in competing risk data."
          )
        }

        if(length(Data_case_target$censor[is.na(Data_case_target$censor)])> 0){
          Data_case_target$censor[is.na(Data_case_target$censor)] = 0
        }
        incProgress(1 / 13)

        Data_survival = Data_case_target %>%
          dplyr::filter(time_enroll_final > 0 & !is.na(time_enroll_final) & is.finite(time_enroll_final))
        Cancername = sort(unique(Data_survival$Cancers))
        Data_MAF_target = Data_MAF_target %>%
          dplyr::filter(Tumor_Sample_Barcode %in%
                          Data_case_target$C.CAT調査結果.基本項目.ハッシュID)
        incProgress(1 / 13)

        Data_forest = Data_case_target %>%
          dplyr::select(C.CAT調査結果.基本項目.ハッシュID,
                        YoungOld,
                        Lymph_met,
                        Brain_met,
                        Lung_met,
                        Bone_met,
                        Liver_met,
                        #Other_met,
                        EP_option,
                        EP_treat,
                        症例.基本情報.性別.名称.,
                        症例.基本情報.がん種.OncoTree.,
                        症例.基本情報.がん種.OncoTree.LEVEL1.,
                        症例.背景情報.ECOG.PS.名称.,
                        症例.背景情報.喫煙歴有無.名称.,
                        症例.背景情報.アルコール多飲有無.名称.,
                        症例.管理情報.登録日,
                        time_enroll_final,
                        time_diagnosis_enroll,
                        censor,
                        CTx_lines_before_CGP,
                        pre_CGP_best_RECIST,
                        症例.検体情報.パネル.名称.,
                        症例.基本情報.年齢)
        colnames(Data_forest) =
          c('ID', 'Age',
            'Lymph_met',
            'Brain_met',
            'Lung_met',
            'Bone_met',
            'Liver_met',
            #'Other_met',
            'EP_option',
            'EP_treat',
            'Sex', 'Histology', 'Histology_dummy', 'PS',
            'Smoking_history', 'Alcoholic_history',
            'Enroll_date',
            'time_enroll_final',
            'time_diagnosis_enroll',
            'censor', "Lines", "Best_effect", "Panel","Age_raw")
        # ============================================================
        # Missing data before predictor preprocessing
        # ============================================================

        missing_variables <- c(

          "Age",
          "Age_raw",
          "Sex",
          "Histology",
          "Histology_dummy",
          "PS",
          "Panel",

          "Lymph_met",
          "Brain_met",
          "Lung_met",
          "Bone_met",
          "Liver_met",

          "Smoking_history",
          "Alcoholic_history",

          "Enroll_date",
          "time_diagnosis_enroll",

          "Lines",
          "Best_effect"
        )

        OUTPUT_DATA$CGP_missing_predictors <-
          summarize_cgp_missing(

            data = Data_forest,

            variables = missing_variables
          )

        # Also summarize missingness among valid
        # competing-risk observations

        OUTPUT_DATA$CGP_missing_predictors_valid <-
          summarize_cgp_missing(

            data = Data_forest %>%

              dplyr::semi_join(

                Data_outcome3 %>%

                  dplyr::filter(
                    cr_valid %in% TRUE
                  ),

                by = "ID"
              ),

            variables = missing_variables
          )

        #Data_forest$Histology_dummy = paste0(Data_forest$Histology_dummy,"_NOS")
        Data_forest$time_diagnosis_enroll = ifelse(Data_forest$time_diagnosis_enroll > 365.25*1, ">1-year", "<=1-year")
        Data_forest$Enroll_date <- format(as.Date(Data_forest$Enroll_date), "%Y")
        col_added = 4
        if(input$HER2 != "No"){
          Data_forest$HER2_IHC = Data_case_target$HER2_IHC
          Data_forest = Data_forest %>%
            dplyr::filter(
              HER2_IHC != "Unknown"
            )
          col_added = col_added + 1
        }
        if(input$MSI != "No"){
          Data_forest$MSI_PCR = Data_case_target$MSI_PCR
          Data_forest = Data_forest %>%
            dplyr::filter(
              MSI_PCR != "Unknown"
            )
          col_added = col_added + 1
        }
        if(input$MMR != "No"){
          Data_forest$MMR_IHC = Data_case_target$MMR_IHC
          Data_forest = Data_forest %>%
            dplyr::filter(
              MMR_IHC != "Unknown"
            )
          col_added = col_added + 1
        }
        # Predictor-based exclusion flow

        OUTPUT_DATA$CGP_predictor_exclusions <-
          summarize_cgp_predictor_exclusions(
            Data_forest
          )

        OUTPUT_DATA$CGP_predictor_exclusions_valid <-
          summarize_cgp_predictor_exclusions(

            Data_forest %>%

              dplyr::semi_join(

                Data_outcome3 %>%

                  dplyr::filter(
                    cr_valid %in% TRUE
                  ),

                by = "ID"
              )
          )
        Data_forest = Data_forest %>%
          dplyr::filter(PS != "Unknown" & Sex != "Unknown" & Smoking_history != "Unknown" & Alcoholic_history != "Unknown" & !is.na(time_diagnosis_enroll) & !is.na(Enroll_date)) %>%
          dplyr::mutate(
            PS = case_when(
              PS == 0 ~ "0",
              PS == 1 ~ "1",
              TRUE ~ "2_4"
            ),
            Panel = case_when(
              Panel %in% c("NCC OncoPanel", "FoundationOne CDx", "GenMineTOP") ~ Panel,
              TRUE ~ "Liquid"
            ),
            Lines = case_when(
              Lines == "0" ~ "0",
              Lines == "1" ~ "1",
              TRUE ~ "2~"
            )
          )
        Data_forest[Data_forest$Best_effect == "NE"]$Best_effect = "Unknown"
        Data_forest$Best_effect = factor(Data_forest$Best_effect, levels = c("SD","CR","PR","PD","Unknown","CTx_naive"))

        # ============================================================
        # OncoTree classification mapping
        # ============================================================

        frequent_organs <- sort(

          table(Data_forest$Histology),

          decreasing = TRUE
        )

        histology_minimum_n <-
          max(
            50,
            input$minimum_pts
          )

        frequent_organs_names <-
          names(

            frequent_organs[
              frequent_organs >= histology_minimum_n
            ]
          )

        # Preserve the original classification locally
        # without adding columns to Data_forest

        histology_mapping_patient <-
          Data_forest %>%

          dplyr::transmute(

            ID,

            Original_histology =
              as.character(Histology),

            OncoTree_LEVEL1 =
              as.character(Histology_dummy),

            Retained_as_individual =
              Histology %in% frequent_organs_names,

            Final_histology =
              dplyr::case_when(

                Histology %in% frequent_organs_names ~
                  as.character(Histology),

                TRUE ~
                  as.character(Histology_dummy)
              )
          )

        # Original model preprocessing: unchanged

        Data_forest <- Data_forest %>%

          dplyr::mutate(

            Histology = dplyr::case_when(

              Histology %in% frequent_organs_names ~
                Histology,

              TRUE ~ Histology_dummy
            )
          )

        # Save actual classification threshold

        OUTPUT_DATA$CGP_histology_minimum_n <-
          histology_minimum_n

        # Aggregate mapping before CR exclusions

        OUTPUT_DATA$CGP_histology_mapping <-
          histology_mapping_patient %>%

          dplyr::count(

            Original_histology,

            OncoTree_LEVEL1,

            Final_histology,

            Retained_as_individual,

            name = "N"

          ) %>%

          dplyr::arrange(

            Final_histology,

            dplyr::desc(N)
          )

        # LEVEL1 classification

        OUTPUT_DATA$CGP_oncotree_level1 <-
          histology_mapping_patient %>%

          dplyr::count(

            OncoTree_LEVEL1,

            name = "N",

            sort = TRUE
          )

        # ============================================================
        # Fine-Gray model: predictor preparation
        # ============================================================

        fg_predictors <- c(
          "Age",
          "Sex",
          "Histology",
          "PS",
          "Panel",
          "Lymph_met",
          "Brain_met",
          "Lung_met",
          "Bone_met",
          "Liver_met",
          "Smoking_history",
          "Alcoholic_history",
          "time_diagnosis_enroll",
          "Lines",
          "Best_effect"
        )

        # Optional biomarkers
        if (input$HER2 != "No") {
          fg_predictors <- c(
            fg_predictors,
            "HER2_IHC"
          )
        }

        if (input$MSI != "No") {
          fg_predictors <- c(
            fg_predictors,
            "MSI_PCR"
          )
        }

        if (input$MMR != "No") {
          fg_predictors <- c(
            fg_predictors,
            "MMR_IHC"
          )
        }

        fg_predictors <- intersect(
          fg_predictors,
          names(Data_forest)
        )

        # Create model dataset
        Data_fg <- Data_forest %>%
          dplyr::select(
            ID,
            dplyr::all_of(fg_predictors)
          ) %>%
          dplyr::left_join(
            Data_outcome3,
            by = "ID"
          )


        # ============================================================
        # Preserve inputs for on-demand revision analyses
        # ============================================================

        revision_breast_ids <-
          Data_revision_cohort %>%

          dplyr::filter(

            OncoTree_LEVEL1 == "BREAST" |

              Histology_original == "BREAST"
          ) %>%

          dplyr::pull(ID)

        # Audit source evidence before FELIS transformations

        OUTPUT_DATA$CGP_breast_source_biomarker_audit <-

          Data_report_raw_original() %>%

          dplyr::filter(

            C.CAT調査結果.基本項目.ハッシュID %in%
              revision_breast_ids,

            C.CAT調査結果.変異情報.マーカー %in%
              c("TMB", "MSI"),

            C.CAT調査結果.エビデンス.エビデンスレベル %in%
              c("A", "B")
          ) %>%

          dplyr::group_by(

            Marker =
              C.CAT調査結果.変異情報.マーカー,

            Evidence =
              C.CAT調査結果.エビデンス.エビデンスレベル,

            Alteration =
              C.CAT調査結果.変異情報.変異内容
          ) %>%

          dplyr::summarise(

            N = dplyr::n_distinct(

              C.CAT調査結果.基本項目.ハッシュID
            ),

            .groups = "drop"
          )

        # Preserve actionable breast cancer records only.
        # This avoids keeping the entire mutation database
        # in the additional analysis object.

        revision_breast_report <- Data_report() %>%

          dplyr::filter(

            Tumor_Sample_Barcode %in%
              revision_breast_ids,

            Evidence_level %in% c("A", "B")
          ) %>%

          dplyr::select(

            Tumor_Sample_Barcode,

            Hugo_Symbol,

            Variant_Classification,

            amino.acid.change,

            Evidence_level,

            Drug,

            Chromosome,

            Start_Position,

            Reference_Allele,

            Tumor_Seq_Allele2
          ) %>%

          dplyr::distinct()

        OUTPUT_DATA$CGP_revision_input <- list(

          cohort = as.data.frame(
            Data_revision_cohort
          ),

          data_fg = as.data.frame(
            Data_fg
          ),

          predictors = fg_predictors,

          histology_mapping = as.data.frame(

            histology_mapping_patient %>%

              dplyr::select(

                ID,

                Original_histology,

                OncoTree_LEVEL1
              )
          ),

          histology_minimum_n =
            histology_minimum_n,

          breast_report =
            as.data.frame(revision_breast_report),

          evidence_levels =
            as.character(input$evidence_level),

          cutoff = revision_cutoff
        )

        # ============================================================
        # OncoTree mapping in the final competing-risk model cohort
        # ============================================================

        histology_mapping_model <-
          histology_mapping_patient %>%

          dplyr::inner_join(

            Data_fg %>%

              dplyr::filter(
                cr_valid %in% TRUE
              ) %>%

              dplyr::filter(

                complete.cases(

                  dplyr::select(
                    .,
                    dplyr::all_of(fg_predictors)
                  )
                )
              ) %>%

              dplyr::select(
                ID,
                cr_status
              ),

            by = "ID"
          )

        OUTPUT_DATA$CGP_histology_mapping_model <-
          histology_mapping_model %>%

          dplyr::group_by(

            Original_histology,

            OncoTree_LEVEL1,

            Final_histology,

            Retained_as_individual
          ) %>%

          dplyr::summarise(

            N = dplyr::n(),

            Treatment = sum(
              cr_status == 1L
            ),

            Death = sum(
              cr_status == 2L
            ),

            Censored = sum(
              cr_status == 0L
            ),

            .groups = "drop"

          ) %>%

          dplyr::arrange(

            Final_histology,

            dplyr::desc(N)
          )

        OUTPUT_DATA$CGP_oncotree_level1_model <-
          histology_mapping_model %>%

          dplyr::group_by(
            OncoTree_LEVEL1
          ) %>%

          dplyr::summarise(

            N = dplyr::n(),

            Treatment = sum(
              cr_status == 1L
            ),

            .groups = "drop"

          ) %>%

          dplyr::arrange(
            dplyr::desc(N)
          )

        OUTPUT_DATA$CGP_fg_histology_events <-
          Data_fg %>%
          dplyr::filter(cr_valid %in% TRUE) %>%
          dplyr::group_by(Histology) %>%
          dplyr::summarise(

            N = dplyr::n(),

            Treatment = sum(cr_status == 1L),

            Death = sum(cr_status == 2L),

            Censored = sum(cr_status == 0L),

            Treatment_pct = round(
              100 * Treatment / N,
              2
            ),

            .groups = "drop"

          ) %>%
          dplyr::arrange(dplyr::desc(N))

        OUTPUT_DATA$CGP_fg_flow <- data.frame(

          Stage = c(
            "Initial input",
            "Eligible before sampling",
            "After sampling",
            "Valid competing risk data",
            "After predictor preprocessing",
            "Valid model observations",
            "Complete model observations"
          ),

          N = c(
            N_CGP_input,
            N_CGP_before_sampling,
            N_CGP_after_sampling,
            sum(Data_outcome3$cr_valid %in% TRUE),
            nrow(Data_fg),
            sum(Data_fg$cr_valid %in% TRUE),
            sum(
              Data_fg$cr_valid %in% TRUE &
                complete.cases(
                  dplyr::select(
                    Data_fg,
                    dplyr::all_of(fg_predictors)
                  )
                )
            )
          )
        )

        # ============================================================
        # Fine-Gray regression: model fitting
        # ============================================================

        # Clear results from previous analysis
        OUTPUT_DATA$CGP_fg_result <- NULL
        OUTPUT_DATA$CGP_fg_model <- NULL
        OUTPUT_DATA$CGP_fg_coefficients <- NULL
        OUTPUT_DATA$CGP_fg_calibration <- NULL
        OUTPUT_DATA$CGP_fg_compact <- NULL
        OUTPUT_DATA$CGP_fg_compact_check <- NULL
        OUTPUT_DATA$CGP_fg_compact_error <- NULL

        fg_result <- tryCatch(

          shiny::withProgress(
            message = "Fine-Gray regression",
            detail = "Estimating treatment reach probability",
            value = 0.3,
            {
              fit_fg_model(
                data = Data_fg,
                predictors = fg_predictors
              )
            }
          ),

          error = function(e) e

        )

        # Clear old nomogram
        OUTPUT_DATA$CGP_fg_nomogram <- NULL

        if (!inherits(fg_result, "error")) {

          OUTPUT_DATA$CGP_fg_result <- fg_result

          OUTPUT_DATA$CGP_fg_model <-
            fg_result$model


          # ============================================================
          # Create compact Fine-Gray model for individual prediction
          # ============================================================

          compact_result <- tryCatch({

            compact_model <-
              create_fg_prediction_model(
                fg_result
              )

            compact_check <-
              validate_fg_compact(
                fg_result = fg_result,
                compact_model = compact_model,
                n = 1000L
              )

            if (!all(compact_check$Passed)) {
              stop(
                "Compact prediction validation failed."
              )
            }

            list(
              model = compact_model,
              check = compact_check
            )

          }, error = function(e) e)

          if (inherits(compact_result, "error")) {

            OUTPUT_DATA$CGP_fg_compact_error <-
              conditionMessage(compact_result)

          } else {

            OUTPUT_DATA$CGP_fg_compact <-
              compact_result$model

            OUTPUT_DATA$CGP_fg_compact_check <-
              compact_result$check
          }

          OUTPUT_DATA$CGP_fg_coefficients <-
            fg_result$coefficients

          OUTPUT_DATA$CGP_fg_calibration <-
            fg_result$calibration

          # Create Fine-Gray nomogram
          fg_nomogram <- tryCatch(

            create_fg_nomogram(
              fg_result
            ),

            error = function(e) e
          )

          OUTPUT_DATA$CGP_fg_nomogram <-
            fg_nomogram

          OUTPUT_DATA$CGP_fg_nomogram_check <- NULL

          if (!inherits(fg_nomogram, "error")) {

            OUTPUT_DATA$CGP_fg_nomogram_check <-
              tryCatch(
                validate_fg_nomogram(
                  fg_result,
                  fg_nomogram
                ),
                error = function(e) e
              )
          }
        }


        # ============================================================
        # Fine-Gray regression: Cross-validation
        # ============================================================

        OUTPUT_DATA$CGP_fg_cv <- NULL
        OUTPUT_DATA$CGP_fg_cv_predictions <- NULL
        OUTPUT_DATA$CGP_fg_cv_error <- NULL

        if (!inherits(fg_result, "error")) {

          fg_cv <- tryCatch(

            shiny::withProgress(

              message = "Fine-Gray cross-validation",
              value = 0,

              {

                cross_validate_fg(
                  data = Data_fg,

                  predictors = fg_predictors,

                  times = seq_len(24) * 365.25 / 12,

                  v = 5L,

                  seed = 12345L,

                  progress = function(k, v) {

                    shiny::setProgress(
                      value = (k - 1) / v,

                      detail = paste0(
                        "Fitting fold ",
                        k,
                        " of ",
                        v
                      )
                    )
                  }
                )
              }
            ),

            error = function(e) e
          )

          if (inherits(fg_cv, "error")) {

            OUTPUT_DATA$CGP_fg_cv_error <-
              conditionMessage(fg_cv)

          } else {

            OUTPUT_DATA$CGP_fg_cv <- fg_cv

            OUTPUT_DATA$CGP_fg_cv_predictions <-
              fg_cv$predictions
          }
        }


        # ============================================================
        # Fine-Gray regression: Performance evaluation
        # ============================================================

        OUTPUT_DATA$CGP_fg_performance <- NULL
        OUTPUT_DATA$CGP_fg_performance_error <- NULL

        if (!is.null(OUTPUT_DATA$CGP_fg_cv)) {

          fg_performance <- tryCatch(

            shiny::withProgress(

              message = "Fine-Gray performance evaluation",

              detail = paste(
                "Time-dependent AUC, Brier score",
                "and calibration"
              ),

              value = 0.5,

              {
                evaluate_fg_cv(
                  subset_fg_cv(
                    OUTPUT_DATA$CGP_fg_cv,
                    months = c(3, 6, 12, 24)
                  )
                )
              }
            ),

            error = function(e) e
          )

          if (inherits(fg_performance, "error")) {

            OUTPUT_DATA$CGP_fg_performance_error <-
              conditionMessage(fg_performance)

          } else {

            OUTPUT_DATA$CGP_fg_performance <-
              fg_performance
          }
        }


        # ============================================================
        # Additional calibration and IBS
        # ============================================================

        OUTPUT_DATA$CGP_fg_calibration_metrics <- NULL
        OUTPUT_DATA$CGP_fg_ibs <- NULL

        if (!is.null(OUTPUT_DATA$CGP_fg_cv)) {

          OUTPUT_DATA$CGP_fg_calibration_metrics <-
            tryCatch(

              calculate_fg_calibration(
                subset_fg_cv(
                  OUTPUT_DATA$CGP_fg_cv,
                  months = c(3, 6, 12, 24)
                )
              ),

              error = function(e) e
            )

          OUTPUT_DATA$CGP_fg_ibs <-
            tryCatch(

              calculate_fg_ibs(
                OUTPUT_DATA$CGP_fg_cv,
                horizons = c(12, 24)
              ),

              error = function(e) e
            )
        }


        # ============================================================
        # Competing risks random forest
        # ============================================================

        OUTPUT_DATA$CGP_cr_rf_cv <- NULL
        OUTPUT_DATA$CGP_cr_rf_error <- NULL
        OUTPUT_DATA$CGP_cr_comparison <- NULL

        if (!is.null(OUTPUT_DATA$CGP_fg_cv)) {

          rf_cv <- tryCatch(

            shiny::withProgress(

              message = "Competing risks random forest",
              value = 0,

              {
                cross_validate_cr_rf(
                  data = Data_fg,

                  fg_cv = OUTPUT_DATA$CGP_fg_cv,

                  predictors = fg_predictors,

                  ntree = 500L,

                  nodesize = 30L,

                  nsplit = 10L,

                  seed = 12345L,

                  progress = function(k, v) {

                    shiny::setProgress(
                      value = (k - 1) / v,

                      detail = paste0(
                        "Training RF fold ",
                        k,
                        " of ",
                        v
                      )
                    )
                  }
                )
              }
            ),

            error = function(e) e
          )

          if (inherits(rf_cv, "error")) {

            OUTPUT_DATA$CGP_cr_rf_error <-
              conditionMessage(rf_cv)

          } else {

            OUTPUT_DATA$CGP_cr_rf_cv <- rf_cv

            OUTPUT_DATA$CGP_cr_comparison <-
              tryCatch(

                compare_cr_models(
                  fg_cv = OUTPUT_DATA$CGP_fg_cv,
                  rf_cv = rf_cv
                ),

                error = function(e) e
              )
          }
        }


        # ============================================================
        # Competing risks DCA and economic trade-off
        # ============================================================

        OUTPUT_DATA$CGP_cr_dca <- NULL
        OUTPUT_DATA$CGP_cr_tradeoff <- NULL
        OUTPUT_DATA$CGP_cr_tradeoff_summary <- NULL
        OUTPUT_DATA$CGP_cr_dca_error <- NULL

        if (!is.null(OUTPUT_DATA$CGP_fg_cv)) {

          cr_dca_result <- tryCatch(

            shiny::withProgress(

              message = "Competing risks decision curve analysis",

              value = 0,

              {

                # Prepare OOF predictions
                dca_data <- prepare_cr_dca_data(
                  fg_cv = OUTPUT_DATA$CGP_fg_cv,
                  rf_cv = OUTPUT_DATA$CGP_cr_rf_cv,
                  months = 12L
                )
                dca_data <- prepare_cr_ipcw(dca_data)

                shiny::setProgress(
                  value = 0.2,
                  detail = "Decision curve analysis"
                )

                # Standard DCA
                cr_dca <- calculate_cr_dca(
                  dca_data,
                  thresholds = seq(
                    0.001, 0.50, by = 0.001
                  )
                )

                shiny::setProgress(
                  value = 0.5,
                  detail = "Clinical and economic trade-off"
                )

                # Threshold-specific results
                tradeoff <- calculate_cr_tradeoff_curve(
                  dca_data,
                  thresholds = seq(
                    0.001, 0.50, by = 0.001
                  ),
                  test_cost = 3730,
                  annual_tests = 25000
                )

                shiny::setProgress(
                  value = 0.9,
                  detail = "Sensitivity-constrained scenarios"
                )

                # Extract representative scenarios
                tradeoff_summary <- summarize_cr_tradeoff(
                  dca_data = dca_data,
                  tradeoff = tradeoff,
                  sensitivities = c(
                    0.90, 0.95, 0.99
                  ),
                  test_cost = 3730,
                  annual_tests = 25000
                )

                list(
                  dca = cr_dca,
                  tradeoff = tradeoff,
                  summary = tradeoff_summary
                )
              }
            ),

            error = function(e) e
          )

          if (inherits(cr_dca_result, "error")) {

            OUTPUT_DATA$CGP_cr_dca_error <-
              conditionMessage(cr_dca_result)

          } else {

            OUTPUT_DATA$CGP_cr_dca <-
              cr_dca_result$dca

            OUTPUT_DATA$CGP_cr_tradeoff <-
              cr_dca_result$tradeoff

            OUTPUT_DATA$CGP_cr_tradeoff_summary <-
              cr_dca_result$summary
          }
        }


        # ============================================================
        # Life-year-based health economic evaluation
        # ============================================================

        OUTPUT_DATA$CGP_cr_health_economics <- NULL
        OUTPUT_DATA$CGP_cr_health_summary <- NULL
        OUTPUT_DATA$CGP_cr_wtp_analysis <- NULL
        OUTPUT_DATA$CGP_cr_health_error <- NULL

        if (!is.null(OUTPUT_DATA$CGP_cr_tradeoff)) {

          health_result <- tryCatch({

            health_curve <-
              calculate_cr_health_economics(
                tradeoff =
                  OUTPUT_DATA$CGP_cr_tradeoff,
                test_cost = 3730,
                treatment_cost = 21300,
                survival_gain_months = 2,
                wtp = 50000,
                annual_tests = 25000
              )

            health_summary <-
              calculate_cr_health_economics(
                tradeoff =
                  OUTPUT_DATA$CGP_cr_tradeoff_summary,
                test_cost = 3730,
                treatment_cost = 21300,
                survival_gain_months = 2,
                wtp = 50000,
                annual_tests = 25000
              )

            wtp_analysis <-
              calculate_cr_wtp_analysis(
                tradeoff =
                  OUTPUT_DATA$CGP_cr_tradeoff_summary,
                test_cost = 3730,
                treatment_cost = 21300,
                survival_gain_months = 2,
                annual_tests = 25000
              )

            list(
              curve = health_curve,
              summary = health_summary,
              wtp = wtp_analysis
            )

          }, error = function(e) e)

          if (inherits(health_result, "error")) {

            OUTPUT_DATA$CGP_cr_health_error <-
              conditionMessage(health_result)

          } else {

            OUTPUT_DATA$CGP_cr_health_economics <-
              health_result$curve

            OUTPUT_DATA$CGP_cr_health_summary <-
              health_result$summary

            OUTPUT_DATA$CGP_cr_wtp_analysis <-
              health_result$wtp
          }
        }

        OUTPUT_DATA$CGP_cr_icer_horizons <-
          tryCatch(

            dplyr::bind_rows(

              calculate_universal_cr_icer(
                data = Data_outcome3,
                cohort = "All valid CR observations"
              ),

              calculate_universal_cr_icer(
                data = Data_fg %>%
                  dplyr::filter(
                    complete.cases(
                      dplyr::select(
                        .,
                        dplyr::all_of(fg_predictors)
                      )
                    )
                  ),
                cohort = "Prediction model population"
              )
            ),

            error = function(e) e
          )


        # ============================================================
        # Probabilistic sensitivity analysis
        # ============================================================

        OUTPUT_DATA$CGP_cr_psa <- NULL
        OUTPUT_DATA$CGP_cr_ceac <- NULL
        OUTPUT_DATA$CGP_cr_psa_error <- NULL
        OUTPUT_DATA$CGP_cr_pairwise_ceac <- NULL

        if (
          !is.null(OUTPUT_DATA$CGP_cr_dca) &&
          !is.null(OUTPUT_DATA$CGP_cr_health_summary)
        ) {

          psa_result <- tryCatch(

            shiny::withProgress(

              message = "Probabilistic sensitivity analysis",

              value = 0,

              {

                shiny::setProgress(
                  value = 0,
                  detail = "Patient-level bootstrap"
                )

                boot <- bootstrap_cr_strategies(

                  dca_data =
                    OUTPUT_DATA$CGP_cr_dca$data,

                  scenarios =
                    OUTPUT_DATA$CGP_cr_health_summary,

                  n_boot = 1000L,

                  seed = 12345L,

                  progress = function(b, B) {

                    shiny::setProgress(
                      value = 0.8 * b / B,

                      detail = paste0(
                        "Bootstrap ",
                        b,
                        " / ",
                        B
                      )
                    )
                  }
                )

                shiny::setProgress(
                  value = 0.8,

                  detail = "Monte Carlo simulation"
                )

                psa <- simulate_cr_psa(

                  boot = boot,

                  n_sim = 10000L,

                  test_cost = 3730,

                  treatment_cost_mean = 21300,

                  treatment_cost_sd = 7900,

                  survival_gain_mean = 2,

                  survival_gain_sd = 0.37,

                  annual_tests = 25000,

                  wtp = 50000,

                  seed = 12346L
                )

                shiny::setProgress(
                  value = 0.9,
                  detail = "Calculating CEAC"
                )

                ceac <- calculate_cr_ceac(psa)

                list(
                  psa = psa,
                  ceac = ceac
                )
              }
            ),

            error = function(e) e
          )

          if (inherits(psa_result, "error")) {

            OUTPUT_DATA$CGP_cr_psa_error <-
              conditionMessage(psa_result)

          } else {

            OUTPUT_DATA$CGP_cr_psa <-
              psa_result$psa

            OUTPUT_DATA$CGP_cr_ceac <-
              psa_result$ceac

            # Pairwise CEAC and WTP thresholds

            OUTPUT_DATA$CGP_cr_pairwise_ceac <-
              tryCatch(

                calculate_cr_pairwise_ceac(
                  psa_result$psa
                ),

                error = function(e) e
              )
          }
        }


        # ============================================================
        # Fine-Gray regression: Shiny results UI
        # ============================================================

        if (inherits(fg_result, "error")) {

          OUTPUT_DATA$CGP_competing_risk_ui <-
            shiny::tagList(

              shiny::tags$h4(
                "Fine-Gray regression: Error"
              ),

              shiny::tags$pre(
                conditionMessage(fg_result),
                style = "color: red;"
              )
            )

        } else {

          fg_table <- fg_result$coefficients %>%
            dplyr::mutate(
              sHR = round(sHR, 3),

              CI = sprintf(
                "%.3f - %.3f",
                CI_lower,
                CI_upper
              ),

              p_value = format.pval(
                p_value,
                digits = 3,
                eps = 0.001
              ),

              q_value = format.pval(
                q_value,
                digits = 3,
                eps = 0.001
              )
            ) %>%
            dplyr::select(
              Variable,
              sHR,
              CI,
              p_value,
              q_value
            )

          fg_calibration_table <- fg_result$calibration %>%
            dplyr::mutate(
              Observed = round(Observed * 100, 2),
              Predicted = round(Predicted * 100, 2),
              Difference = round(Difference * 100, 2)
            )

          OUTPUT_DATA$CGP_competing_risk_ui <-
            shiny::tabsetPanel(

              id = "CGP_cr_result_tabs",
              type = "tabs",
              selected = "regression",

              shiny::tabPanel(
                title = "Regression",
                value = "regression",

                shiny::tags$br(),

                shiny::tags$h4("1. Sample summary"),
                shiny::tags$h5("Patient selection"),

                shiny::tags$pre(
                  paste(
                    capture.output(
                      print(
                        OUTPUT_DATA$CGP_fg_flow,
                        row.names = FALSE
                      )
                    ),
                    collapse = "\n"
                  )
                ),

                shiny::tags$h5("Model population"),
                shiny::tags$pre(
                paste(
                  capture.output(
                    print(
                      fg_result$summary,
                      row.names = FALSE
                    )
                  ),
                  collapse = "\n"
                )
              ),
              shiny::tags$h5(
                "1.1. Data quality and histology classification"
              ),

              shiny::uiOutput(
                "CGP_cr_data_quality"
              ),

              shiny::downloadButton(

                "download_CGP_cr_supplementary_tables",

                "Download supplementary tables (CSV ZIP)"
              ),

              shiny::tags$h4("2. Model formula"),

              shiny::tags$pre(
                paste(
                  deparse(fg_result$formula),
                  collapse = "\n"
                )
              ),

              shiny::tags$h4("3. Regression results"),
              shiny::tags$h5("Treatment events by histology"),

              shiny::tags$pre(
                paste(
                  capture.output(
                    print(
                      as.data.frame(
                        OUTPUT_DATA$CGP_fg_histology_events
                      ),
                      row.names = FALSE
                    )
                  ),
                  collapse = "\n"
                )
              ),

              shiny::tags$h5("Subdistribution hazard ratios"),

              shiny::tags$div(
                style = paste(
                  "max-height: 400px;",
                  "overflow-y: auto;",
                  "overflow-x: auto;"
                ),

                shiny::tags$pre(
                  paste(
                    capture.output(
                      print(
                        fg_table,
                        row.names = FALSE
                      )
                    ),
                    collapse = "\n"
                  )
                )
              ),

              shiny::tags$h4(
                "4. Observed vs predicted CIF (%)"
              ),

              shiny::tags$pre(
                paste(
                  capture.output(
                    print(
                      fg_calibration_table,
                      row.names = FALSE
                    )
                  ),
                  collapse = "\n"
                )
              ),

              shiny::tags$h4("5. Removed predictors"),

              shiny::tags$pre(
                if (nrow(fg_result$removed_details) == 0L) {
                  "None"
                } else {
                  paste(
                    capture.output(
                      print(
                        fg_result$removed_details,
                        row.names = FALSE
                      )
                    ),
                    collapse = "\n"
                  )
                }
              ),

              shiny::tags$h4("6. Fine-Gray nomogram"),

              shiny::plotOutput(
                "figure_CGP_fg_nomogram",

                height = paste0(
                  180 +
                    45 * length(fg_result$predictors) +
                    45 * length(fg_result$times),
                  "px"
                )
              ),
              shiny::tags$h5(
                "6.1. Histology-specific nomogram points"
              ),

              shiny::tags$p(
                paste(
                  "Histology-specific points are displayed separately",
                  "to avoid overlapping labels.",
                  "Add the histology points to the points assigned",
                  "to the other predictors before calculating",
                  "the total score."
                )
              ),

              shiny::verbatimTextOutput(
                "CGP_fg_histology_points"
              ),

              shiny::plotOutput(
                "figure_CGP_fg_histology_points",
                height = "800px"
              ),

              shiny::downloadButton(
                "download_CGP_fg_nomogram",
                "Download nomogram (PDF)"
              ),

              shiny::downloadButton(
                "download_CGP_fg_histology_points",
                "Download histology points (PDF)"
              ),


              shiny::tags$h4(
                "7. Nomogram calculation validation"
              ),

              shiny::tags$pre({

                check <- OUTPUT_DATA$CGP_fg_nomogram_check

                if (is.null(check)) {

                  "Validation not available."

                } else if (inherits(check, "error")) {

                  conditionMessage(check)

                } else {

                  paste(
                    capture.output(
                      print(
                        check,
                        row.names = FALSE
                      )
                    ),
                    collapse = "\n"
                  )
                }
              })
              ),

              shiny::tabPanel(
                title = "Performance",
                value = "performance",

                shiny::tags$br(),

                shiny::tags$h4(
                  "8. Fine-Gray cross-validation"
                ),
              if (!is.null(OUTPUT_DATA$CGP_fg_cv_error)) {

                shiny::tags$pre(
                  OUTPUT_DATA$CGP_fg_cv_error,
                  style = "color: red;"
                )

              } else if (is.null(OUTPUT_DATA$CGP_fg_cv)) {

                shiny::tags$p(
                  "Cross-validation not available."
                )

              } else {

                cv <- OUTPUT_DATA$CGP_fg_cv

                cv_calibration <- cv$calibration %>%
                  dplyr::mutate(
                    Observed = round(
                      Observed * 100, 2
                    ),
                    Predicted = round(
                      Predicted * 100, 2
                    ),
                    Difference = round(
                      Difference * 100, 2
                    )
                  )

                shiny::tagList(

                  shiny::tags$h5(
                    "8.1. Sample summary"
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          cv$summary,
                          row.names = FALSE
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  shiny::tags$h5(
                    "8.2. Fold summary"
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          cv$fold_summary,
                          row.names = FALSE
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  shiny::tags$h5(
                    "8.3. Observed vs OOF predicted CIF (%)"
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          cv_calibration,
                          row.names = FALSE
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  shiny::tags$h5(
                    "8.4. Removed predictors by fold"
                  ),

                  shiny::tags$pre(
                    if (nrow(cv$fold_removed) == 0L) {
                      "None"
                    } else {
                      paste(
                        capture.output(
                          print(
                            cv$fold_removed,
                            row.names = FALSE
                          )
                        ),
                        collapse = "\n"
                      )
                    }
                  )
                )
              },


              shiny::tags$h4(
                "9. Fine-Gray predictive performance"
              ),

              if (!is.null(
                OUTPUT_DATA$CGP_fg_performance_error
              )) {

                shiny::tags$pre(
                  OUTPUT_DATA$CGP_fg_performance_error,
                  style = "color: red;"
                )

              } else if (is.null(
                OUTPUT_DATA$CGP_fg_performance
              )) {

                shiny::tags$p(
                  "Performance evaluation not available."
                )

              } else {

                perf <- OUTPUT_DATA$CGP_fg_performance

                shiny::tagList(

                  # --------------------------------------------------------
                  # AUC
                  # --------------------------------------------------------

                  shiny::tags$h5(
                    "9.1. Time-dependent AUC"
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          perf$auc,
                          row.names = FALSE,
                          digits = 4
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  # --------------------------------------------------------
                  # Brier score
                  # --------------------------------------------------------

                  shiny::tags$h5(
                    "9.2. Brier score and IPA"
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          perf$brier,
                          row.names = FALSE,
                          digits = 4
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  # --------------------------------------------------------
                  # Calibration-in-the-large
                  # --------------------------------------------------------

                  shiny::tags$h5(
                    "9.3. Calibration-in-the-large"
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          perf$calibration,
                          row.names = FALSE,
                          digits = 4
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  # --------------------------------------------------------
                  # Follow-up
                  # --------------------------------------------------------

                  shiny::tags$h5(
                    "9.4. Follow-up by prediction horizon"
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          perf$followup,
                          row.names = FALSE
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  # --------------------------------------------------------
                  # Calibration plot
                  # --------------------------------------------------------

                  shiny::tags$h5(
                    "9.5. Calibration plot at 12 months"
                  ),

                  shiny::plotOutput(
                    "figure_CGP_fg_calibration",
                    height = "450px"
                  ),

                  # --------------------------------------------------------
                  # ROC
                  # --------------------------------------------------------

                  shiny::tags$h5(
                    "9.6. Time-dependent ROC at 12 months"
                  ),

                  shiny::plotOutput(
                    "figure_CGP_fg_ROC",
                    height = "450px"
                  )
                )
              },


              shiny::tags$h4(
                "10. Additional predictive performance"
              ),

              shiny::tags$h5(
                "10.1. Calibration intercept and slope"
              ),

              shiny::tags$pre({

                z <- OUTPUT_DATA$CGP_fg_calibration_metrics

                if (is.null(z)) {

                  "Calibration metrics not available."

                } else if (inherits(z, "error")) {

                  conditionMessage(z)

                } else {

                  paste(
                    capture.output(
                      print(
                        z,
                        row.names = FALSE,
                        digits = 4
                      )
                    ),
                    collapse = "\n"
                  )
                }
              }),

              shiny::tags$h5(
                "10.2. Integrated Brier score"
              ),

              shiny::tags$pre({

                z <- OUTPUT_DATA$CGP_fg_ibs

                if (is.null(z)) {

                  "IBS not available."

                } else if (inherits(z, "error")) {

                  conditionMessage(z)

                } else {

                  paste(
                    capture.output(
                      print(
                        z$ibs,
                        row.names = FALSE,
                        digits = 4
                      )
                    ),
                    collapse = "\n"
                  )
                }
              }),

              shiny::tags$h4(
                "11. Competing risks random forest"
              ),

              if (!is.null(OUTPUT_DATA$CGP_cr_rf_error)) {

                shiny::tags$pre(
                  OUTPUT_DATA$CGP_cr_rf_error
                )

              } else if (is.null(OUTPUT_DATA$CGP_cr_rf_cv)) {

                shiny::tags$p(
                  "Random forest not performed."
                )

              } else {

                rf <- OUTPUT_DATA$CGP_cr_rf_cv
                comparison <- OUTPUT_DATA$CGP_cr_comparison

                shiny::tagList(

                  shiny::tags$h5(
                    "11.1. Fold summary"
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          rf$fold_summary,
                          row.names = FALSE
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  shiny::tags$h5(
                    "11.2. Observed vs predicted CIF"
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          rf$calibration,
                          row.names = FALSE,
                          digits = 4
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  shiny::tags$h5(
                    "11.3. Time-dependent AUC"
                  ),

                  shiny::tags$pre({

                    if (inherits(comparison, "error")) {

                      conditionMessage(comparison)

                    } else {

                      paste(
                        capture.output(
                          print(
                            comparison$auc,
                            row.names = FALSE,
                            digits = 4
                          )
                        ),
                        collapse = "\n"
                      )
                    }
                  }),

                  shiny::tags$h5(
                    "11.4. Brier score and IPA"
                  ),

                  shiny::tags$pre({

                    if (inherits(comparison, "error")) {

                      conditionMessage(comparison)

                    } else {

                      paste(
                        capture.output(
                          print(
                            comparison$brier,
                            row.names = FALSE,
                            digits = 4
                          )
                        ),
                        collapse = "\n"
                      )
                    }
                  }),

                  shiny::tags$h5(
                    "11.5. AUC contrasts"
                  ),

                  shiny::tags$pre({

                    if (inherits(comparison, "error")) {

                      conditionMessage(comparison)

                    } else {

                      paste(
                        capture.output(
                          print(
                            comparison$auc_contrasts,
                            digits = 4
                          )
                        ),
                        collapse = "\n"
                      )
                    }
                  }),

                  shiny::tags$h5(
                    "11.6. Model comparison: ROC"
                  ),

                  shiny::plotOutput(
                    "figure_CGP_cr_comparison_ROC",
                    height = "450px"
                  ),

                  shiny::tags$h5(
                    "11.7. Model comparison: calibration"
                  ),

                  shiny::plotOutput(
                    "figure_CGP_cr_comparison_calibration",
                    height = "450px"
                  ),
                  shiny::tags$hr(),

                  shiny::tags$h4(
                    "11.8. Independent bootstrap validation of AUC"
                  ),

                  shiny::tags$p(
                    paste(
                      "Patient-level paired bootstrap with",
                      "re-estimation of censoring weights.",
                      "Out-of-fold predictions are held fixed;",
                      "models are not refitted."
                    )
                  ),

                  shiny::actionButton(
                    "CGP_cr_auc_boot_run",
                    "Run AUC bootstrap validation"
                  ),

                  shiny::verbatimTextOutput(
                    "CGP_cr_auc_boot_table"
                  )
                )
              }
              ),

              shiny::tabPanel(
                title = "DCA",
                value = "dca",

                shiny::tags$br(),

                shiny::tags$h4(
                  "12. Competing risks decision curve analysis"
                ),
              if (!is.null(
                OUTPUT_DATA$CGP_cr_dca_error
              )) {

                shiny::tags$pre(
                  OUTPUT_DATA$CGP_cr_dca_error
                )

              } else if (is.null(
                OUTPUT_DATA$CGP_cr_dca
              )) {

                shiny::tags$p(
                  "Decision curve analysis unavailable."
                )

              } else {

                z <- OUTPUT_DATA$CGP_cr_tradeoff_summary

                clinical_table <- z %>%

                  dplyr::transmute(
                    Model,
                    Scenario,

                    Threshold_pct =
                      Threshold * 100,

                    Tests_avoided_pct =
                      Tests_avoided * 100,

                    Sensitivity_pct =
                      Sensitivity * 100,

                    Missed_rate_pct =
                      Missed_rate * 100,

                    TP_pct = TP * 100,

                    FP_pct = FP * 100,

                    FN_pct = FN * 100,

                    NB_pct = NB * 100
                  )

                economic_table <- z %>%

                  dplyr::transmute(
                    Model,
                    Scenario,

                    Annual_tests_avoided =
                      round(Annual_tests_avoided),

                    Annual_missed_cases =
                      round(Annual_missed_cases),

                    NMB_vs_all_USD =
                      round(NMB_vs_all_per_patient),

                    Annual_NMB_vs_all_MUSD =
                      Annual_NMB_vs_all / 1e6,

                    Gross_savings_MUSD =
                      Annual_gross_savings / 1e6
                  )

                shiny::tagList(

                  shiny::tags$h5(
                    "12.1. Clinical trade-off"
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          clinical_table,
                          row.names = FALSE,
                          digits = 4
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  shiny::tags$h5(
                    "12.2. Economic trade-off"
                  ),

                  shiny::tags$p(
                    paste(
                      "Illustrative scenario:",
                      "25,000 annual CGP tests;",
                      "US$3,730 per test."
                    )
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          economic_table,
                          row.names = FALSE,
                          digits = 4
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  shiny::tags$h5(
                    "12.3. Decision curve analysis"
                  ),

                  shiny::plotOutput(
                    "figure_CGP_cr_DCA",
                    height = "450px"
                  ),

                  shiny::tags$h5(
                    "12.4. Tests avoided and missed cases"
                  ),

                  shiny::plotOutput(
                    "figure_CGP_cr_tradeoff",
                    height = "450px"
                  ),

                  shiny::tags$h5(
                    "12.5. Tests avoided versus sensitivity"
                  ),

                  shiny::plotOutput(
                    "figure_CGP_cr_sensitivity",
                    height = "450px"
                  ),
                  shiny::tags$h5(
                    "12.6. Patient-centered trade-off"
                  ),

                  shiny::tags$p(
                    paste(
                      "The proportion of tests avoided is calculated",
                      "among all eligible patients, whereas missed",
                      "treatment opportunities are calculated among",
                      "patients who would receive recommended",
                      "therapy within 12 months."
                    )
                  ),

                  shiny::plotOutput(
                    "figure_CGP_cr_tradeoff_publication",
                    height = "420px"
                  ),

                  shiny::downloadButton(
                    "download_CGP_cr_tradeoff_publication",
                    "Download publication figure (PDF)"
                  )
                )
              }
              ),

              shiny::tabPanel(
                title = "Health economics",
                value = "economics",

                shiny::tags$br(),

                shiny::tags$h4(
                  "13. Life-year-based health economic analysis"
                ),
              if (!is.null(
                OUTPUT_DATA$CGP_cr_health_error
              )) {

                shiny::tags$pre(
                  OUTPUT_DATA$CGP_cr_health_error
                )

              } else if (is.null(
                OUTPUT_DATA$CGP_cr_health_summary
              )) {

                shiny::tags$p(
                  "Health economic analysis unavailable."
                )

              } else {

                z <- OUTPUT_DATA$CGP_cr_health_summary

                health_table <- z %>%
                  dplyr::transmute(

                    Model,
                    Scenario,

                    CGP_saved_MUSD =
                      Annual_CGP_cost_saved / 1e6,

                    Drug_saved_MUSD =
                      Annual_drug_cost_saved / 1e6,

                    Total_saved_MUSD =
                      Annual_total_cost_saved / 1e6,

                    LY_all =
                      Annual_LY_all,

                    LY_selective =
                      Annual_LY_selective,

                    LY_lost =
                      Annual_LY_lost,

                    NMB_vs_all_MUSD =
                      Annual_health_NMB_vs_all / 1e6,

                    NHB_vs_all =
                      Annual_NHB_vs_all
                  )

                icer_table <- z %>%
                  dplyr::transmute(
                    Model,
                    Scenario,

                    ICER_all_vs_none =
                      round(ICER_all_vs_none),

                    ICER_selective_vs_none =
                      round(ICER_selective_vs_none),

                    ICER_all_vs_selective =
                      round(ICER_all_vs_selective)
                  )

                shiny::tagList(

                  shiny::tags$p(
                    paste(
                      "Illustrative assumptions:",
                      "CGP cost = USD 3,730;",
                      "incremental drug cost = USD 21,300;",
                      "survival gain = 2 months;",
                      "WTP = USD 50,000 per LY."
                    )
                  ),

                  shiny::tags$h5(
                    "13.1. Costs and life-years"
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          health_table,
                          row.names = FALSE,
                          digits = 4
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  shiny::tags$h5(
                    "13.2. Incremental cost-effectiveness ratios"
                  ),

                  shiny::tags$pre(
                    paste(
                      capture.output(
                        print(
                          icer_table,
                          row.names = FALSE
                        )
                      ),
                      collapse = "\n"
                    )
                  ),

                  shiny::tags$h5(
                    "13.3. Cost savings versus life-years lost"
                  ),

                  shiny::plotOutput(
                    "figure_CGP_cr_health_tradeoff",
                    height = "450px"
                  ),

                  shiny::tags$h5(
                    "13.4. Net monetary benefit"
                  ),

                  shiny::plotOutput(
                    "figure_CGP_cr_health_NMB",
                    height = "450px"
                  ),

                  shiny::tags$h5(
                    "13.5. Net health benefit"
                  ),

                  shiny::plotOutput(
                    "figure_CGP_cr_health_NHB",
                    height = "450px"
                  ),
                  shiny::tags$h5(
                    "13.6. Comparison of testing strategies"
                  ),

                  shiny::plotOutput(
                    "figure_CGP_cr_strategy_NMB",
                    height = "500px"
                  ),
                  shiny::tags$h5(
                    "13.7. Internal consistency check"
                  ),

                  shiny::tags$pre({

                    z <- tryCatch(
                      validate_cr_health_economics(
                        OUTPUT_DATA$CGP_cr_health_summary
                      ),
                      error = function(e) e
                    )

                    if (inherits(z, "error")) {

                      conditionMessage(z)

                    } else {

                      paste(
                        capture.output(
                          print(
                            z,
                            row.names = FALSE,
                            digits = 6
                          )
                        ),
                        collapse = "\n"
                      )
                    }
                  }),
                  shiny::tags$h5(
                    "13.8. Universal CGP: ICER by time horizon"
                  ),

                  shiny::tags$p(
                    paste(
                      "Treatment uptake is estimated using the",
                      "Aalen-Johansen cumulative incidence function,",
                      "accounting for death as a competing event.",
                      "The assumed five-year RMST difference is",
                      "held constant across prediction horizons."
                    )
                  ),

                  shiny::tags$pre({

                    z <- OUTPUT_DATA$CGP_cr_icer_horizons

                    if (inherits(z, "error")) {

                      conditionMessage(z)

                    } else {

                      paste(
                        capture.output(
                          print(
                            z,
                            digits = 5,
                            row.names = FALSE
                          )
                        ),
                        collapse = "\n"
                      )
                    }
                  })
                )
              }
              ),

              shiny::tabPanel(
                title = "PSA / CEAC",
                value = "psa",

                shiny::tags$br(),

                shiny::tags$h4(
                  "14. Probabilistic sensitivity analysis"
                ),

                if (!is.null(
                  OUTPUT_DATA$CGP_cr_psa_error
                )) {
                    shiny::tags$pre(
                      OUTPUT_DATA$CGP_cr_psa_error
                    )

                  } else if (is.null(
                    OUTPUT_DATA$CGP_cr_psa
                  )) {

                    shiny::tags$p(
                      "PSA unavailable."
                    )

                  } else {

                    psa <- OUTPUT_DATA$CGP_cr_psa

                    ceac <- OUTPUT_DATA$CGP_cr_ceac

                    psa_summary <- psa$summary %>%

                      dplyr::filter(
                        Metric %in% c(
                          "Cost saved",
                          "Life-years lost",
                          "Incremental NMB vs all",
                          "Missed treatment opportunities"
                        )
                      ) %>%

                      dplyr::mutate(

                        Mean = dplyr::if_else(
                          Metric %in% c(
                            "Cost saved",
                            "Incremental NMB vs all"
                          ),
                          Mean / 1e6,
                          Mean
                        ),

                        Lower = dplyr::if_else(
                          Metric %in% c(
                            "Cost saved",
                            "Incremental NMB vs all"
                          ),
                          Lower / 1e6,
                          Lower
                        ),

                        Upper = dplyr::if_else(
                          Metric %in% c(
                            "Cost saved",
                            "Incremental NMB vs all"
                          ),
                          Upper / 1e6,
                          Upper
                        )
                      ) %>%

                      dplyr::select(
                        Strategy,
                        Metric,
                        Mean,
                        Lower,
                        Upper
                      )

                    ceac_summary <- ceac %>%

                      dplyr::filter(
                        WTP %in% c(
                          30000,
                          50000,
                          100000,
                          500000,
                          1000000
                        )
                      ) %>%

                      dplyr::transmute(
                        WTP,
                        Strategy,

                        Probability_pct =
                          Probability_optimal * 100,

                        Expected_NMB_MUSD =
                          Expected_NMB / 1e6,

                        MCSE_pct =
                          MCSE * 100
                      )

                    shiny::tagList(

                      shiny::tags$h5(
                        "14.1. Simulation parameters"
                      ),

                      shiny::tags$pre(
                        paste(
                          capture.output(
                            print(
                              data.frame(

                                Parameter = c(
                                  "Incremental drug cost",
                                  "RMST gain (months)",
                                  "Treatment CIF"
                                ),

                                Mean = c(
                                  mean(psa$drug_cost),
                                  mean(psa$gain_months),
                                  mean(psa$prevalence)
                                ),

                                SD = c(
                                  sd(psa$drug_cost),
                                  sd(psa$gain_months),
                                  sd(psa$prevalence)
                                )
                              ),
                              row.names = FALSE
                            )
                          ),
                          collapse = "\n"
                        )
                      ),

                      shiny::tags$h5(
                        "14.2. PSA summary with 95% UI"
                      ),

                      shiny::tags$p(
                        "Monetary values in million USD."
                      ),

                      shiny::tags$pre(
                        paste(
                          capture.output(
                            print(
                              psa_summary,
                              row.names = FALSE,
                              digits = 4
                            )
                          ),
                          collapse = "\n"
                        )
                      ),

                      shiny::tags$h5(
                        "14.3. Probability of meeting sensitivity targets"
                      ),

                      shiny::tags$pre(
                        paste(
                          capture.output(
                            print(
                              psa$target_summary,
                              row.names = FALSE,
                              digits = 4
                            )
                          ),
                          collapse = "\n"
                        )
                      ),
                      shiny::tags$p(
                        paste(
                          "These probabilities represent the proportion",
                          "of bootstrap evaluations in which the fixed",
                          "threshold achieved its prespecified sensitivity",
                          "target. Models and thresholds were not refitted",
                          "within bootstrap samples."
                        )
                      ),

                      shiny::plotOutput(

                        "figure_CGP_cr_bootstrap_sensitivity",

                        height = "400px"
                      ),

                      shiny::downloadButton(

                        "download_CGP_cr_bootstrap_sensitivity",

                        "Download supplementary figure (PDF)"
                      ),

                      shiny::tags$h5(
                        "14.4. Cost-effectiveness probabilities"
                      ),

                      shiny::tags$pre(
                        paste(
                          capture.output(
                            print(
                              ceac_summary,
                              row.names = FALSE,
                              digits = 4
                            )
                          ),
                          collapse = "\n"
                        )
                      ),

                      shiny::tags$h5(
                        "14.5. Cost-effectiveness acceptability curves"
                      ),

                      shiny::plotOutput(
                        "figure_CGP_cr_CEAC",
                        height = "550px"
                      ),

                      shiny::tags$hr(),

                      shiny::tags$h5(
                        "14.5.1. Pairwise cost-effectiveness thresholds"
                      ),

                      shiny::tags$p(
                        paste(
                          "Willingness-to-pay thresholds corresponding",
                          "to 5%, 50%, and 95% probabilities of positive",
                          "incremental net monetary benefit were",
                          "estimated from the probabilistic simulations.",
                          "These pairwise probabilities differ from",
                          "the probabilities of being optimal among",
                          "all competing strategies."
                        )
                      ),

                      shiny::verbatimTextOutput(
                        "CGP_cr_wtp_thresholds"
                      ),

                      shiny::tags$h5(
                        "14.5.2. Pairwise cost-effectiveness acceptability curve"
                      ),

                      shiny::uiOutput(
                        "CGP_cr_pairwise_comparison_select"
                      ),

                      shiny::plotOutput(
                        "figure_CGP_cr_pairwise_CEAC",
                        height = "500px"
                      ),

                      shiny::downloadButton(
                        "download_CGP_cr_pairwise_CEAC",
                        "Download pairwise CEAC (PDF)"
                      ),

                      shiny::tags$details(

                        shiny::tags$summary(
                          "Pairwise simulation diagnostics"
                        ),

                        shiny::verbatimTextOutput(
                          "CGP_cr_pairwise_diagnostics"
                        )
                      ),

                      shiny::tags$h5(
                        "14.6. Cost-effectiveness plane"
                      ),

                      shiny::plotOutput(
                        "figure_CGP_cr_CEplane",
                        height = "600px"
                      ),

                      shiny::tags$h5(
                        "14.7. Incremental NMB with 95% UI"
                      ),

                      shiny::plotOutput(
                        "figure_CGP_cr_PSA_NMB",
                        height = "500px"
                      )
                    )
                  }
              ),

              shiny::tabPanel(

                title = "Temporal analysis",

                value = "temporal",

                shiny::tags$br(),

                shiny::tags$h3(
                  "15. Temporal analysis"
                ),

                shiny::tags$p(
                  paste(
                    "Enrollment periods are compared",
                    "using crude outcomes and competing",
                    "risk estimates. Temporal validation",
                    "uses patients enrolled before 2024",
                    "for model development."
                  )
                ),

                shiny::actionButton(

                  "CGP_revision_temporal_run",

                  "Run temporal analysis"
                ),

                shiny::tags$hr(),

                shiny::uiOutput(
                  "CGP_revision_temporal_results"
                )
              ),

              shiny::tabPanel(

                title =
                  "Incremental utility in breast cancer",

                value = "breast_utility",

                shiny::tags$br(),

                shiny::tags$h3(
                  "16. Incremental utility in breast cancer"
                ),

                shiny::tags$p(
                  paste(
                    "Actionable alterations are compared",
                    "with hypothetical focused biomarker",
                    "panels. This analysis evaluates",
                    "gene coverage rather than actual",
                    "companion diagnostic performance."
                  )
                ),

                shiny::actionButton(

                  "CGP_revision_breast_run",

                  "Run breast cancer analysis"
                ),

                shiny::tags$hr(),

                shiny::uiOutput(
                  "CGP_revision_breast_results"
                )
              )
            )
        }

        oncogenic_genes = Data_MAF_target %>%
          dplyr::select(Tumor_Sample_Barcode, Hugo_Symbol) %>%
          dplyr::distinct() %>%
          dplyr::count(Hugo_Symbol) %>%
          dplyr::arrange(-n)
        colnames(oncogenic_genes) = c("gene_mutation", "all_patients")
        oncogenic_genes = rbind(oncogenic_genes %>% dplyr::filter(gene_mutation %in% input$gene),
                                oncogenic_genes %>% dplyr::filter(!gene_mutation %in% input$gene))
        oncogenic_genes = oncogenic_genes[1:min(length(oncogenic_genes$all_patients), input$gene_no),]
        Gene_data = data.frame(oncogenic_genes$gene_mutation)
        colnames(Gene_data) = c("Gene")


        Data_forest =  Data_forest %>%
          dplyr::select(-Age_raw)
        gene_names = unique(c(input$gene,
                              as.character(Gene_data$Gene)))
        gene_names = gene_names[gene_names %in% unique(Data_MAF_target$Hugo_Symbol)]
        gene_names = gene_names[1:min(input$gene_no, length(gene_names))]
        for(i in 1:length(gene_names)){
          ID_mutation = unique((Data_MAF_target %>% dplyr::filter(Hugo_Symbol == gene_names[i]))$Tumor_Sample_Barcode)
          Data_forest_tmp = Data_forest %>%
            dplyr::select(ID) %>%
            dplyr::distinct() %>%
            dplyr::mutate(
              XXX = case_when(
                ID %in% ID_mutation ~ "mut(+)",
                TRUE ~ "mut(-)"
              )
            )
          colnames(Data_forest_tmp) = c("ID", gene_names[i])
          Data_forest = left_join(Data_forest, Data_forest_tmp, by=c("ID"))
        }
        incProgress(1 / 13)

        Data_forest_tmp__ = Data_forest %>%
          dplyr::select(-time_enroll_final, -censor, -EP_option, -ID)
        Disease_tmp = unique(sort(Data_forest_tmp__$Histology))
        for(i in 1:length(Disease_tmp)){
          Data_forest_tmp_2_ = Data_forest_tmp__ %>% dplyr::filter(Histology == Disease_tmp[i])
          if(sum(Data_forest_tmp_2_$EP_treat == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::mutate(Histology = case_when(
                Histology == Disease_tmp[i] ~ Histology_dummy,
                TRUE ~ Histology
              )
              )
          }
        }
        for(i in length(gene_names):1){
          kk = 14+col_added+i
          if(sum(Data_forest_tmp__[[kk]] == "mut(+)" & Data_forest_tmp__$EP_treat == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__[,-..kk]
          } else if(sum(Data_forest_tmp__[[kk]] != "mut(+)" & Data_forest_tmp__$EP_treat == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__[,-..kk]
          }
        }
        if(sum(Data_forest_tmp__$time_diagnosis_enroll == ">1-year" & Data_forest_tmp__$EP_treat == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-time_diagnosis_enroll)
        } else if(sum(Data_forest_tmp__$time_diagnosis_enroll != ">1-year" & Data_forest_tmp__$EP_treat == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-time_diagnosis_enroll)
        }
        if(sum(Data_forest_tmp__$PS == "0" & Data_forest_tmp__$EP_treat == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-PS)
        } else if(sum(Data_forest_tmp__$PS != "0" & Data_forest_tmp__$EP_treat == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-PS)
        } else if(sum(Data_forest_tmp__$PS == "2_4" & Data_forest_tmp__$EP_treat == 1) < 3){
          Data_forest_tmp__$PS[Data_forest_tmp__$PS == "1"] = "1_4"
          Data_forest_tmp__$PS[Data_forest_tmp__$PS == "2_4"] = "1_4"
        }
        if((sum(Data_forest_tmp__$Panel == "NCC OncoPanel" & Data_forest_tmp__$EP_treat == 1) < 3) |
           (sum(Data_forest_tmp__$Panel == "FoundationOne CDx" & Data_forest_tmp__$EP_treat == 1) < 3) |
           (sum(Data_forest_tmp__$Panel == "GenMineTOP" & Data_forest_tmp__$EP_treat == 1) < 3)){
          Data_forest_tmp__$Panel[Data_forest_tmp__$Panel == "NCC OncoPanel"] = "Solid"
          Data_forest_tmp__$Panel[Data_forest_tmp__$Panel == "FoundationOne CDx"] = "Solid"
          Data_forest_tmp__$Panel[Data_forest_tmp__$Panel == "GenMineTOP"] = "Solid"
          if(length(unique(Data_forest_tmp__$Panel))>1){
            Data_forest_tmp__$Panel = factor(Data_forest_tmp__$Panel)
            Data_forest_tmp__$Panel = relevel(Data_forest_tmp__$Panel, ref=names(sort(table(Data_forest_tmp__$Panel),decreasing = T))[[1]])
          }
          if(sum(Data_forest_tmp__$Panel == "Solid" & Data_forest_tmp__$EP_treat == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-Panel)
          } else if(sum(Data_forest_tmp__$Panel != "Solid" & Data_forest_tmp__$EP_treat == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-Panel)
          }
        }
        if("Panel" %in% colnames(Data_forest_tmp__)){
          Panel_data = data.frame(sort(unique(Data_forest_tmp__$Panel)))
          colnames(Panel_data) = c("Panel_type")
          save(file = file.path(tempdir(), "Panel_data.rda"), Panel_data)
        }
        if(sum(Data_forest_tmp__$Lines == "1" & Data_forest_tmp__$EP_treat == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Lines)
        } else if(sum(Data_forest_tmp__$Lines != "1" & Data_forest_tmp__$EP_treat == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Lines)
        } else if(sum(Data_forest_tmp__$Lines == "0" & Data_forest_tmp__$EP_treat == 1) < 3){
          Data_forest_tmp__$Lines[Data_forest_tmp__$Lines == "0"] = "0~1"
          Data_forest_tmp__$Lines[Data_forest_tmp__$Lines == "1"] = "0~1"
        } else if(sum(Data_forest_tmp__$Lines == "2~" & Data_forest_tmp__$EP_treat == 1) < 3){
          Data_forest_tmp__$Lines[Data_forest_tmp__$Lines == "2~"] = "1~"
          Data_forest_tmp__$Lines[Data_forest_tmp__$Lines == "1"] = "1~"
        }
        if(sum(Data_forest_tmp__$Enroll_date == "2019" & Data_forest_tmp__$EP_treat == 1,na.rm = T) < 3){
          Data_forest_tmp__$Enroll_date[Data_forest_tmp__$Enroll_date == "2019"] = "2019/20"
          Data_forest_tmp__$Enroll_date[Data_forest_tmp__$Enroll_date == "2020"] = "2019/20"
          if(sum(Data_forest_tmp__$Enroll_date == "2019/20" & Data_forest_tmp__$EP_treat == 1,na.rm = T) < 3){
            Data_forest_tmp__$Enroll_date[Data_forest_tmp__$Enroll_date == "2019/20"] = "2019-21"
            Data_forest_tmp__$Enroll_date[Data_forest_tmp__$Enroll_date == "2021"] = "2019-21"
            if(sum(Data_forest_tmp__$Enroll_date == "2019-21" & Data_forest_tmp__$EP_treat == 1,na.rm = T) < 3){
              Data_forest_tmp__ = Data_forest_tmp__ %>%
                dplyr::select(-Enroll_date)
            } else if(sum(Data_forest_tmp__$Enroll_date != "2019-21" & Data_forest_tmp__$EP_treat == 1,na.rm = T) < 3){
              Data_forest_tmp__ = Data_forest_tmp__ %>%
                dplyr::select(-Enroll_date)
            }
          } else if(sum(Data_forest_tmp__$Enroll_date != "2019/20" & Data_forest_tmp__$EP_treat == 1,na.rm = T) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-Enroll_date)
          }
        } else if(sum(Data_forest_tmp__$Enroll_date != "2019" & Data_forest_tmp__$EP_treat == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Enroll_date)
        }
        if("Enroll_date" %in% colnames(Data_forest_tmp__)){
          Enroll_date_data = data.frame(sort(unique(Data_forest_tmp__$Enroll_date)))
          colnames(Enroll_date_data) = c("Enroll_date_type")
          save(file = file.path(tempdir(), "Enroll_date_data.rda"), Enroll_date_data)
        }
        if(sum(Data_forest_tmp__$Best_effect == "SD" & Data_forest_tmp__$EP_treat == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Best_effect)
        } else if(sum(Data_forest_tmp__$Best_effect != "SD" & Data_forest_tmp__$EP_treat == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Best_effect)
        }
        if(sum(Data_forest_tmp__$Age == "Younger" & Data_forest_tmp__$EP_treat == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Age)
        } else if(sum(Data_forest_tmp__$Age == "Older" & Data_forest_tmp__$EP_treat == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Age)
        }
        if(sum(Data_forest_tmp__$Sex == "Male" & Data_forest_tmp__$EP_treat == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Sex)
        } else if(sum(Data_forest_tmp__$Sex != "Male" & Data_forest_tmp__$EP_treat == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Sex)
        }
        metastasis_columns <- c("Smoking_history", "Alcoholic_history", "Lymph_met", "Lung_met", "Brain_met", "Bone_met", "Liver_met")
        metastasis_columns = metastasis_columns[metastasis_columns %in% Data_forest_tmp__]

        # 削除対象の列名を取得（EP_treat == 1 の行において、"Yes" の数または "Yes" でない数が3未満なら削除）
        if(length(metastasis_columns > 0)){
          cols_to_drop <- metastasis_columns[
            sapply(metastasis_columns, function(col) {
              yes_count <- Data_forest_tmp__[EP_treat == 1, sum(get(col) == "Yes", na.rm = TRUE)]
              no_count  <- Data_forest_tmp__[EP_treat == 1, sum(get(col) != "Yes", na.rm = TRUE)]
              (yes_count < 3 || no_count < 3)
            })
          ]
        } else {
          cols_to_drop = NULL
        }

        # 削除対象の列がある場合、一括削除
        if (length(cols_to_drop) > 0) {
          Data_forest_tmp__[, (cols_to_drop) := NULL]
        }
        if(input$HER2 != "No"){
          if(sum(Data_forest_tmp__$HER2_IHC == "Positive" & Data_forest_tmp__$EP_treat == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-HER2_IHC)
          } else if(sum(Data_forest_tmp__$HER2_IHC != "Positive" & Data_forest_tmp__$EP_treat == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-HER2_IHC)
          }
        }
        if(input$MSI != "No"){
          if(sum(Data_forest_tmp__$MSI_PCR == "Positive" & Data_forest_tmp__$EP_treat == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-MSI_PCR)
          } else if(sum(Data_forest_tmp__$MSI_PCR != "Positive" & Data_forest_tmp__$EP_treat == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-MSI_PCR)
          }
        }
        if(input$MMR != "No"){
          if(sum(Data_forest_tmp__$MMR_IHC == "dMMR" & Data_forest_tmp__$EP_treat == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-MMR_IHC)
          } else if(sum(Data_forest_tmp__$MMR_IHC != "dMMR" & Data_forest_tmp__$EP_treat == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-MMR_IHC)
          }
        }
        Data_forest_tmp__$Histology = factor(Data_forest_tmp__$Histology)
        if(length(unique(Data_forest_tmp__$Histology))<2){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Histology)
        } else {
          Data_forest_tmp__$Histology = relevel(Data_forest_tmp__$Histology,
                                                ref=names(sort(table(Data_forest_tmp__$Histology),decreasing = T))[[1]])
        }
        Data_forest_tmp__ = Data_forest_tmp__ %>%
          dplyr::select(-Histology_dummy)

        if(length(colnames(Data_forest_tmp__)) > 1){
          Factor_names_tmp__ = colnames(Data_forest_tmp__)
          Factor_names_tmp__ = Factor_names_tmp__[Factor_names_tmp__ != "EP_treat"]
          for(i in length(Factor_names_tmp__):1){
            if(all(as.character(Data_forest_tmp__[[Factor_names_tmp__[i]]]) ==
                   as.character(Data_forest_tmp__[[Factor_names_tmp__[i]]][1]))){
              Data_forest_tmp__ = Data_forest_tmp__ %>%
                dplyr::select(-Factor_names_tmp__[i])
            }
          }
        }
        Data_forest_tmp__univariant = Data_forest_tmp__
        if(length(colnames(Data_forest_tmp__)) > 2){
          Factor_names_tmp__ = colnames(Data_forest_tmp__)
          Factor_names_tmp__ = Factor_names_tmp__[Factor_names_tmp__ != "EP_treat"]
          for(i in 1:(length(Factor_names_tmp__) - 1)){
            for(j in (i+1):length(Factor_names_tmp__)){
              if(Factor_names_tmp__[i] %in% colnames(Data_forest_tmp__) &
                 Factor_names_tmp__[j] %in% colnames(Data_forest_tmp__)){
                if(abs(cor(as.numeric(as.factor(Data_forest_tmp__[[Factor_names_tmp__[i]]])),
                           as.numeric(as.factor(Data_forest_tmp__[[Factor_names_tmp__[j]]])))) > 0.95){
                  Data_forest_tmp__ = Data_forest_tmp__ %>%
                    dplyr::select(-Factor_names_tmp__[j])
                }
              }
            }
          }
        }
        incProgress(1 / 13)

        Data_forest_tmp_7 = data.frame(Data_forest_tmp__)
        Data_forest_tmp_7__univariant = data.frame(Data_forest_tmp__univariant)
        Data_forest_tmp_7 = Data_forest_tmp_7[,colnames(Data_forest_tmp_7) %in%
                                                c("Age","Lymph_met","Brain_met","Lung_met","Bone_met","Liver_met","Sex","Histology","PS","Lines","Best_effect","EP_treat","Panel",
                                                  "HER2_IHC", "MSI_PCR", "MMR_IHC","time_diagnosis_enroll", "Smoking_history", "Alcoholic_history"), drop=FALSE]
        Data_forest_tmp_7__univariant = Data_forest_tmp_7__univariant[,colnames(Data_forest_tmp_7__univariant) %in%
                                                                        c("Age","Lymph_met","Brain_met","Lung_met","Bone_met","Liver_met","Sex","Histology","PS","Lines","Best_effect","EP_treat","Panel",
                                                                          "HER2_IHC", "MSI_PCR", "MMR_IHC","time_diagnosis_enroll", "Smoking_history", "Alcoholic_history", "Enroll_date"), drop=FALSE]
        OUTPUT_DATA$table_prediction_Data_forest_tmp_7__univariant = Data_forest_tmp_7__univariant

        Data_forest_tmp__ = Data_forest %>%
          dplyr::select(-time_enroll_final, -censor, -EP_treat, -ID)
        Disease_tmp = unique(sort(Data_forest_tmp__$Histology))
        for(i in 1:length(Disease_tmp)){
          Data_forest_tmp_2_ = Data_forest_tmp__ %>% dplyr::filter(Histology == Disease_tmp[i])
          if(sum(Data_forest_tmp_2_$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::mutate(Histology = case_when(
                Histology == Disease_tmp[i] ~ Histology_dummy,
                TRUE ~ Histology
              )
              )
          }
        }
        for(i in length(gene_names):1){
          kk = 14+col_added+i
          if(sum(Data_forest_tmp__[[kk]] == "mut(+)" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__[,-..kk]
          } else if(sum(Data_forest_tmp__[[kk]] != "mut(+)" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__[,-..kk]
          }
        }

        if(sum(Data_forest_tmp__$time_diagnosis_enroll == ">1-year" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-time_diagnosis_enroll)
        } else if(sum(Data_forest_tmp__$time_diagnosis_enroll != ">1-year" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-time_diagnosis_enroll)
        }

        if(sum(Data_forest_tmp__$PS == "0" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-PS)
        } else if(sum(Data_forest_tmp__$PS != "0" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-PS)
        } else if(sum(Data_forest_tmp__$PS == "2_4" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__$PS[Data_forest_tmp__$PS == "1"] = "1_4"
          Data_forest_tmp__$PS[Data_forest_tmp__$PS == "2_4"] = "1_4"
        }
        if((sum(Data_forest_tmp__$Panel == "NCC OncoPanel" & Data_forest_tmp__$EP_option == 1) < 3) |
           (sum(Data_forest_tmp__$Panel == "FoundationOne CDx" & Data_forest_tmp__$EP_option == 1) < 3) |
           (sum(Data_forest_tmp__$Panel == "GenMineTOP" & Data_forest_tmp__$EP_option == 1) < 3)){
          Data_forest_tmp__$Panel[Data_forest_tmp__$Panel == "NCC OncoPanel"] = "Solid"
          Data_forest_tmp__$Panel[Data_forest_tmp__$Panel == "FoundationOne CDx"] = "Solid"
          Data_forest_tmp__$Panel[Data_forest_tmp__$Panel == "GenMineTOP"] = "Solid"
          if(length(unique(Data_forest_tmp__$Panel))>1){
            Data_forest_tmp__$Panel = factor(Data_forest_tmp__$Panel)
            Data_forest_tmp__$Panel = relevel(Data_forest_tmp__$Panel, ref=names(sort(table(Data_forest_tmp__$Panel),decreasing = T))[[1]])
          }
          if(sum(Data_forest_tmp__$Panel == "Solid" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-Panel)
          } else if(sum(Data_forest_tmp__$Panel != "Solid" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-Panel)
          }
        }
        if("Panel" %in% colnames(Data_forest_tmp__)){
          Panel_data_rec = data.frame(sort(unique(Data_forest_tmp__$Panel)))
          colnames(Panel_data_rec) = c("Panel_type")
          save(file = file.path(tempdir(), "Panel_data_rec.rda"), Panel_data_rec)
        }

        if(sum(Data_forest_tmp__$Enroll_date == "2019" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
          Data_forest_tmp__$Enroll_date[Data_forest_tmp__$Enroll_date == "2019"] = "2019/20"
          Data_forest_tmp__$Enroll_date[Data_forest_tmp__$Enroll_date == "2020"] = "2019/20"
          if(sum(Data_forest_tmp__$Enroll_date == "2019/20" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
            Data_forest_tmp__$Enroll_date[Data_forest_tmp__$Enroll_date == "2019/20"] = "2019-21"
            Data_forest_tmp__$Enroll_date[Data_forest_tmp__$Enroll_date == "2021"] = "2019-21"
            if(sum(Data_forest_tmp__$Enroll_date == "2019-21" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
              Data_forest_tmp__ = Data_forest_tmp__ %>%
                dplyr::select(-Enroll_date)
            } else if(sum(Data_forest_tmp__$Enroll_date != "2019-21" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
              Data_forest_tmp__ = Data_forest_tmp__ %>%
                dplyr::select(-Enroll_date)
            }
          } else if(sum(Data_forest_tmp__$Enroll_date != "2019/20" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-Enroll_date)
          }
        } else if(sum(Data_forest_tmp__$Enroll_date != "2019" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Enroll_date)
        }
        if("Enroll_date" %in% colnames(Data_forest_tmp__)){
          Enroll_date_data_rec = data.frame(sort(unique(Data_forest_tmp__$Enroll_date)))
          colnames(Enroll_date_data_rec) = c("Enroll_date_type")
          save(file = file.path(tempdir(), "Enroll_date_data_rec.rda"), Enroll_date_data_rec)
        }
        if(sum(Data_forest_tmp__$Lines == "1" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Lines)
        } else if(sum(Data_forest_tmp__$Lines != "1" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Lines)
        } else if(sum(Data_forest_tmp__$Lines == "0" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__$Lines[Data_forest_tmp__$Lines == "0"] = "0~1"
          Data_forest_tmp__$Lines[Data_forest_tmp__$Lines == "1"] = "0~1"
        } else if(sum(Data_forest_tmp__$Lines == "2~" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__$Lines[Data_forest_tmp__$Lines == "2~"] = "1~"
          Data_forest_tmp__$Lines[Data_forest_tmp__$Lines == "1"] = "1~"
        }
        if(sum(Data_forest_tmp__$Best_effect == "SD" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Best_effect)
        } else if(sum(Data_forest_tmp__$Best_effect != "SD" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Best_effect)
        }
        if(sum(Data_forest_tmp__$Age == "Younger" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Age)
        } else if(sum(Data_forest_tmp__$Age == "Older" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Age)
        }
        if(sum(Data_forest_tmp__$Sex == "Male" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Sex)
        } else if(sum(Data_forest_tmp__$Sex != "Male" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Sex)
        }
        metastasis_columns <- c("Smoking_history", "Alcoholic_history", "Lymph_met", "Lung_met", "Brain_met", "Bone_met", "Liver_met")
        metastasis_columns = metastasis_columns[metastasis_columns %in% Data_forest_tmp__]

        # 削除対象の列名を取得（EP_option == 1 の行において、"Yes" の数または "Yes" でない数が3未満なら削除）
        if(length(metastasis_columns > 0)){
          cols_to_drop <- metastasis_columns[
            sapply(metastasis_columns, function(col) {
              yes_count <- Data_forest_tmp__[EP_option == 1, sum(get(col) == "Yes", na.rm = TRUE)]
              no_count  <- Data_forest_tmp__[EP_option == 1, sum(get(col) != "Yes", na.rm = TRUE)]
              (yes_count < 3 || no_count < 3)
            })
          ]
        } else {
          cols_to_drop = NULL
        }

        # 削除対象の列がある場合、一括削除
        if (length(cols_to_drop) > 0) {
          Data_forest_tmp__[, (cols_to_drop) := NULL]
        }
        if(input$HER2 != "No"){
          if(sum(Data_forest_tmp__$HER2_IHC == "Positive" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-HER2_IHC)
          } else if(sum(Data_forest_tmp__$HER2_IHC != "Positive" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-HER2_IHC)
          }
        }
        if(input$MSI != "No"){
          if(sum(Data_forest_tmp__$MSI_PCR == "Positive" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-MSI_PCR)
          } else if(sum(Data_forest_tmp__$MSI_PCR != "Positive" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-MSI_PCR)
          }
        }
        if(input$MMR != "No"){
          if(sum(Data_forest_tmp__$MMR_IHC == "dMMR" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-MMR_IHC)
          } else if(sum(Data_forest_tmp__$MMR_IHC != "dMMR" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-MMR_IHC)
          }
        }
        Data_forest_tmp__$Histology = factor(Data_forest_tmp__$Histology)
        if(length(unique(Data_forest_tmp__$Histology))<2){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Histology)
        } else {
          Data_forest_tmp__$Histology = relevel(Data_forest_tmp__$Histology,
                                                ref=names(sort(table(Data_forest_tmp__$Histology),decreasing = T))[[1]])
        }
        Data_forest_tmp__ = Data_forest_tmp__ %>%
          dplyr::select(-Histology_dummy)

        if(length(colnames(Data_forest_tmp__)) > 1){
          Factor_names_tmp__ = colnames(Data_forest_tmp__)
          Factor_names_tmp__ = Factor_names_tmp__[Factor_names_tmp__ != "EP_option"]
          for(i in length(Factor_names_tmp__):1){
            if(all(as.character(Data_forest_tmp__[[Factor_names_tmp__[i]]]) ==
                   as.character(Data_forest_tmp__[[Factor_names_tmp__[i]]][1]))){
              Data_forest_tmp__ = Data_forest_tmp__ %>%
                dplyr::select(-Factor_names_tmp__[i])
            }
          }
        }
        Data_forest_tmp__univariant = Data_forest_tmp__
        if(length(colnames(Data_forest_tmp__)) > 2){
          Factor_names_tmp__ = colnames(Data_forest_tmp__)
          Factor_names_tmp__ = Factor_names_tmp__[Factor_names_tmp__ != "EP_option"]
          for(i in 1:(length(Factor_names_tmp__) - 1)){
            for(j in (i+1):length(Factor_names_tmp__)){
              if(Factor_names_tmp__[i] %in% colnames(Data_forest_tmp__) &
                 Factor_names_tmp__[j] %in% colnames(Data_forest_tmp__)){
                if(abs(cor(as.numeric(as.factor(Data_forest_tmp__[[Factor_names_tmp__[i]]])),
                           as.numeric(as.factor(Data_forest_tmp__[[Factor_names_tmp__[j]]])))) > 0.95){
                  Data_forest_tmp__ = Data_forest_tmp__ %>%
                    dplyr::select(-Factor_names_tmp__[j])
                }
              }
            }
          }
        }
        Data_forest_tmp_7_rec = data.frame(Data_forest_tmp__)
        Data_forest_tmp_7__univariant_rec = data.frame(Data_forest_tmp__univariant)
        Data_forest_tmp_7_rec = Data_forest_tmp_7_rec[,colnames(Data_forest_tmp_7_rec) %in%
                                                        c("Age","Lymph_met","Brain_met","Lung_met","Bone_met","Liver_met","Sex","Histology","PS","Lines","Best_effect","EP_option","Panel",
                                                          "HER2_IHC", "MSI_PCR", "MMR_IHC", "Smoking_history", "Alcoholic_history", "time_diagnosis_enroll"), drop=FALSE]
        Data_forest_tmp_7__univariant_rec = Data_forest_tmp_7__univariant_rec[,colnames(Data_forest_tmp_7__univariant_rec) %in%
                                                                                c("Age","Lymph_met","Brain_met","Lung_met","Bone_met","Liver_met","Sex","Histology","PS","Lines","Best_effect","EP_option","Panel",
                                                                                  "HER2_IHC", "MSI_PCR", "MMR_IHC", "Smoking_history", "Alcoholic_history", "time_diagnosis_enroll", "Enroll_date"), drop=FALSE]
        OUTPUT_DATA$table_prediction_Data_forest_tmp_7__univariant_rec = Data_forest_tmp_7__univariant_rec

        incProgress(1 / 13)

        Data_forest_tmp__ = Data_forest %>%
          dplyr::mutate(EP_option = case_when(
            ID %in% ID_evidence_ABC ~ 1,
            TRUE ~ 0
          )) %>%
          dplyr::select(-time_enroll_final, -censor, -EP_treat, -ID)
        Disease_tmp = unique(sort(Data_forest_tmp__$Histology))
        for(i in 1:length(Disease_tmp)){
          Data_forest_tmp_2_ = Data_forest_tmp__ %>% dplyr::filter(Histology == Disease_tmp[i])
          if(sum(Data_forest_tmp_2_$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::mutate(Histology = case_when(
                Histology == Disease_tmp[i] ~ Histology_dummy,
                TRUE ~ Histology
              )
              )
          }
        }
        for(i in length(gene_names):1){
          kk = 14+col_added+i
          if(sum(Data_forest_tmp__[[kk]] == "mut(+)" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__[,-..kk]
          } else if(sum(Data_forest_tmp__[[kk]] != "mut(+)" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__[,-..kk]
          }
        }
        if(sum(Data_forest_tmp__$PS == "0" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-PS)
        } else if(sum(Data_forest_tmp__$PS != "0" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-PS)
        } else if(sum(Data_forest_tmp__$PS == "2_4" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__$PS[Data_forest_tmp__$PS == "1"] = "1_4"
          Data_forest_tmp__$PS[Data_forest_tmp__$PS == "2_4"] = "1_4"
        }
        if(sum(Data_forest_tmp__$time_diagnosis_enroll == ">1-year" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-time_diagnosis_enroll)
        } else if(sum(Data_forest_tmp__$time_diagnosis_enroll != ">1-year" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-time_diagnosis_enroll)
        }
        if((sum(Data_forest_tmp__$Panel == "NCC OncoPanel" & Data_forest_tmp__$EP_option == 1) < 3) |
           (sum(Data_forest_tmp__$Panel == "FoundationOne CDx" & Data_forest_tmp__$EP_option == 1) < 3) |
           (sum(Data_forest_tmp__$Panel == "GenMineTOP" & Data_forest_tmp__$EP_option == 1) < 3)){
          Data_forest_tmp__$Panel[Data_forest_tmp__$Panel == "NCC OncoPanel"] = "Solid"
          Data_forest_tmp__$Panel[Data_forest_tmp__$Panel == "FoundationOne CDx"] = "Solid"
          Data_forest_tmp__$Panel[Data_forest_tmp__$Panel == "GenMineTOP"] = "Solid"
          if(length(unique(Data_forest_tmp__$Panel))>1){
            Data_forest_tmp__$Panel = factor(Data_forest_tmp__$Panel)
            Data_forest_tmp__$Panel = relevel(Data_forest_tmp__$Panel, ref=names(sort(table(Data_forest_tmp__$Panel),decreasing = T))[[1]])
          }
          if(sum(Data_forest_tmp__$Panel == "Solid" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-Panel)
          } else if(sum(Data_forest_tmp__$Panel != "Solid" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-Panel)
          }
        }
        if("Panel" %in% colnames(Data_forest_tmp__)){
          Panel_data_GMT = data.frame(sort(unique(Data_forest_tmp__$Panel)))
          colnames(Panel_data_GMT) = c("Panel_type")
          save(file = file.path(tempdir(), "Panel_data_GMT.rda"), Panel_data_GMT)
        }
        if(sum(Data_forest_tmp__$Enroll_date == "2019" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
          Data_forest_tmp__$Enroll_date[Data_forest_tmp__$Enroll_date == "2019"] = "2019/20"
          Data_forest_tmp__$Enroll_date[Data_forest_tmp__$Enroll_date == "2020"] = "2019/20"
          if(sum(Data_forest_tmp__$Enroll_date == "2019/20" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
            Data_forest_tmp__$Enroll_date[Data_forest_tmp__$Enroll_date == "2019/20"] = "2019-21"
            Data_forest_tmp__$Enroll_date[Data_forest_tmp__$Enroll_date == "2021"] = "2019-21"
            if(sum(Data_forest_tmp__$Enroll_date == "2019-21" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
              Data_forest_tmp__ = Data_forest_tmp__ %>%
                dplyr::select(-Enroll_date)
            } else if(sum(Data_forest_tmp__$Enroll_date != "2019-21" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
              Data_forest_tmp__ = Data_forest_tmp__ %>%
                dplyr::select(-Enroll_date)
            }
          } else if(sum(Data_forest_tmp__$Enroll_date != "2019/20" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-Enroll_date)
          }
        } else if(sum(Data_forest_tmp__$Enroll_date != "2019" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Enroll_date)
        }
        if("Enroll_date" %in% colnames(Data_forest_tmp__)){
          Enroll_date_data_GMT = data.frame(sort(unique(Data_forest_tmp__$Enroll_date)))
          colnames(Enroll_date_data_GMT) = c("Enroll_date_type")
          save(file = file.path(tempdir(), "Enroll_date_data_GMT.rda"), Enroll_date_data_GMT)
        }

        if(sum(Data_forest_tmp__$Lines == "1" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Lines)
        } else if(sum(Data_forest_tmp__$Lines != "1" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Lines)
        } else if(sum(Data_forest_tmp__$Lines == "0" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__$Lines[Data_forest_tmp__$Lines == "0"] = "0~1"
          Data_forest_tmp__$Lines[Data_forest_tmp__$Lines == "1"] = "0~1"
        } else if(sum(Data_forest_tmp__$Lines == "2~" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__$Lines[Data_forest_tmp__$Lines == "2~"] = "1~"
          Data_forest_tmp__$Lines[Data_forest_tmp__$Lines == "1"] = "1~"
        }
        if(sum(Data_forest_tmp__$Best_effect == "SD" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Best_effect)
        } else if(sum(Data_forest_tmp__$Best_effect != "SD" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Best_effect)
        }
        if(sum(Data_forest_tmp__$Age == "Younger" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Age)
        } else if(sum(Data_forest_tmp__$Age == "Older" & Data_forest_tmp__$EP_option == 1) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Age)
        }
        if(sum(Data_forest_tmp__$Sex == "Male" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Sex)
        } else if(sum(Data_forest_tmp__$Sex != "Male" & Data_forest_tmp__$EP_option == 1,na.rm = T) < 3){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Sex)
        }
        metastasis_columns <- c("Smoking_history", "Alcoholic_history", "Lymph_met", "Lung_met", "Brain_met", "Bone_met", "Liver_met")
        metastasis_columns = metastasis_columns[metastasis_columns %in% Data_forest_tmp__]

        # 削除対象の列名を取得（EP_option == 1 の行において、"Yes" の数または "Yes" でない数が3未満なら削除）
        if(length(metastasis_columns > 0)){
          cols_to_drop <- metastasis_columns[
            sapply(metastasis_columns, function(col) {
              yes_count <- Data_forest_tmp__[EP_option == 1, sum(get(col) == "Yes", na.rm = TRUE)]
              no_count  <- Data_forest_tmp__[EP_option == 1, sum(get(col) != "Yes", na.rm = TRUE)]
              (yes_count < 3 || no_count < 3)
            })
          ]
        } else {
          cols_to_drop = NULL
        }

        # 削除対象の列がある場合、一括削除
        if (length(cols_to_drop) > 0) {
          Data_forest_tmp__[, (cols_to_drop) := NULL]
        }
        if(input$HER2 != "No"){
          if(sum(Data_forest_tmp__$HER2_IHC == "Positive" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-HER2_IHC)
          } else if(sum(Data_forest_tmp__$HER2_IHC != "Positive" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-HER2_IHC)
          }
        }
        if(input$MSI != "No"){
          if(sum(Data_forest_tmp__$MSI_PCR == "Positive" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-MSI_PCR)
          } else if(sum(Data_forest_tmp__$MSI_PCR != "Positive" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-MSI_PCR)
          }
        }
        if(input$MMR != "No"){
          if(sum(Data_forest_tmp__$MMR_IHC == "dMMR" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-MMR_IHC)
          } else if(sum(Data_forest_tmp__$MMR_IHC != "dMMR" & Data_forest_tmp__$EP_option == 1) < 3){
            Data_forest_tmp__ = Data_forest_tmp__ %>%
              dplyr::select(-MMR_IHC)
          }
        }
        Data_forest_tmp__$Histology = factor(Data_forest_tmp__$Histology)
        if(length(unique(Data_forest_tmp__$Histology))<2){
          Data_forest_tmp__ = Data_forest_tmp__ %>%
            dplyr::select(-Histology)
        } else {
          Data_forest_tmp__$Histology = relevel(Data_forest_tmp__$Histology,
                                                ref=names(sort(table(Data_forest_tmp__$Histology),decreasing = T))[[1]])
        }
        Data_forest_tmp__ = Data_forest_tmp__ %>%
          dplyr::select(-Histology_dummy)

        if(length(colnames(Data_forest_tmp__)) > 1){
          Factor_names_tmp__ = colnames(Data_forest_tmp__)
          Factor_names_tmp__ = Factor_names_tmp__[Factor_names_tmp__ != "EP_option"]
          for(i in length(Factor_names_tmp__):1){
            if(all(as.character(Data_forest_tmp__[[Factor_names_tmp__[i]]]) ==
                   as.character(Data_forest_tmp__[[Factor_names_tmp__[i]]][1]))){
              Data_forest_tmp__ = Data_forest_tmp__ %>%
                dplyr::select(-Factor_names_tmp__[i])
            }
          }
        }
        Data_forest_tmp__univariant = Data_forest_tmp__
        if(length(colnames(Data_forest_tmp__)) > 2){
          Factor_names_tmp__ = colnames(Data_forest_tmp__)
          Factor_names_tmp__ = Factor_names_tmp__[Factor_names_tmp__ != "EP_option"]
          for(i in 1:(length(Factor_names_tmp__) - 1)){
            for(j in (i+1):length(Factor_names_tmp__)){
              if(Factor_names_tmp__[i] %in% colnames(Data_forest_tmp__) &
                 Factor_names_tmp__[j] %in% colnames(Data_forest_tmp__)){
                if(abs(cor(as.numeric(as.factor(Data_forest_tmp__[[Factor_names_tmp__[i]]])),
                           as.numeric(as.factor(Data_forest_tmp__[[Factor_names_tmp__[j]]])))) > 0.95){
                  Data_forest_tmp__ = Data_forest_tmp__ %>%
                    dplyr::select(-Factor_names_tmp__[j])
                }
              }
            }
          }
        }
        incProgress(1 / 13)

        Data_forest_tmp_7_GMT = data.frame(Data_forest_tmp__)
        Data_forest_tmp_7__univariant_GMT = data.frame(Data_forest_tmp__univariant)
        Data_forest_tmp_7_GMT = Data_forest_tmp_7_GMT[,colnames(Data_forest_tmp_7_GMT) %in%
                                                        c("Age","Lymph_met","Brain_met","Lung_met","Bone_met","Liver_met","Sex","Histology","PS","Lines","Best_effect","EP_option","Panel",
                                                          "HER2_IHC", "MSI_PCR", "MMR_IHC","Smoking_history","Alcoholic_history","time_diagnosis_enroll"), drop=FALSE]
        Data_forest_tmp_7__univariant_GMT = Data_forest_tmp_7__univariant_GMT[,colnames(Data_forest_tmp_7__univariant_GMT) %in%
                                                                                c("Age","Lymph_met","Brain_met","Lung_met","Bone_met","Liver_met","Sex","Histology","PS","Lines","Best_effect","EP_option","Panel",
                                                                                  "HER2_IHC", "MSI_PCR", "MMR_IHC","Alcoholic_history","time_diagnosis_enroll", "Enroll_date"), drop=FALSE]
        OUTPUT_DATA$table_prediction_Data_forest_tmp_7__univariant_GMT = Data_forest_tmp_7__univariant_GMT
        Data_forest_tmp_ = Data_forest  %>%
          dplyr::filter(EP_option == 1) %>%
          dplyr::select(-time_enroll_final, -censor, -EP_option, -ID)
        Disease_tmp = unique(sort(Data_forest_tmp_$Histology))
        for(i in 1:length(Disease_tmp)){
          Data_forest_tmp_2 = Data_forest_tmp_ %>% dplyr::filter(Histology == Disease_tmp[i])
          if(sum(Data_forest_tmp_2$EP_treat == 1) < 3){
            Data_forest_tmp_ = Data_forest_tmp_ %>%
              dplyr::mutate(Histology = case_when(
                Histology == Disease_tmp[i] ~ Histology_dummy,
                TRUE ~ Histology
              )
              )
          }
        }
        for(i in length(gene_names):1){
          kk = 14+col_added+i
          if(sum(Data_forest_tmp_[[kk]] == "mut(+)" & Data_forest_tmp_$EP_treat == 1) < 3){
            Data_forest_tmp_ = Data_forest_tmp_[,-..kk]
          } else if(sum(Data_forest_tmp_[[kk]] != "mut(+)" & Data_forest_tmp_$EP_treat == 1) < 3){
            Data_forest_tmp_ = Data_forest_tmp_[,-..kk]
          }
        }
        Data_forest_tmp_ = optimize_data_datatable(Data_forest_tmp_, input)
        Data_forest_tmp_$Histology = factor(Data_forest_tmp_$Histology)
        if(length(unique(Data_forest_tmp_$Histology))<2){
          Data_forest_tmp_ = Data_forest_tmp_ %>%
            dplyr::select(-Histology)
        } else {
          Data_forest_tmp_$Histology = relevel(Data_forest_tmp_$Histology,
                                               ref=names(sort(table(Data_forest_tmp_$Histology),decreasing = T))[[1]])
        }

        Data_forest_tmp_ = Data_forest_tmp_ %>%
          dplyr::select(-Histology_dummy)
        if(length(colnames(Data_forest_tmp_)) > 1){
          Factor_names_tmp_ = colnames(Data_forest_tmp_)
          Factor_names_tmp_ = Factor_names_tmp_[Factor_names_tmp_ != "EP_treat"]
          for(i in length(Factor_names_tmp_):1){
            if(all(as.character(Data_forest_tmp_[[Factor_names_tmp_[i]]]) ==
                   as.character(Data_forest_tmp_[[Factor_names_tmp_[i]]][1]))){
              Data_forest_tmp_ = Data_forest_tmp_ %>%
                dplyr::select(-Factor_names_tmp_[i])
            }
          }
        }

        Data_forest_tmp_univariant = Data_forest_tmp_

        if(length(colnames(Data_forest_tmp_)) > 2){
          Factor_names_tmp_ = colnames(Data_forest_tmp_)
          Factor_names_tmp_ = Factor_names_tmp_[Factor_names_tmp_ != "EP_treat"]
          for(i in 1:(length(Factor_names_tmp_) - 1)){
            for(j in (i+1):length(Factor_names_tmp_)){
              if(Factor_names_tmp_[i] %in% colnames(Data_forest_tmp_) &
                 Factor_names_tmp_[j] %in% colnames(Data_forest_tmp_)){
                if(abs(cor(as.numeric(as.factor(Data_forest_tmp_[[Factor_names_tmp_[i]]])),
                           as.numeric(as.factor(Data_forest_tmp_[[Factor_names_tmp_[j]]])))) > 0.95){
                  Data_forest_tmp_ = Data_forest_tmp_ %>%
                    dplyr::select(-Factor_names_tmp_[j])
                }
              }
            }
          }
        }
        incProgress(1 / 13)

        Data_forest_tmp_6 = Data_forest_tmp_
        Data_forest_tmp_6_univariant = Data_forest_tmp_univariant
        OUTPUT_DATA$table_prediction_Data_forest_tmp_6 = Data_forest_tmp_6
        OUTPUT_DATA$table_prediction_Data_forest_tmp_6_univariant = Data_forest_tmp_6_univariant
        Data_forest_tmp_8 = Data_forest_tmp_7
        OUTPUT_DATA$table_prediction_Data_forest_tmp_7 = Data_forest_tmp_7
        if("Lines" %in% colnames(Data_forest_tmp_8)){
          Data_forest_tmp_8 = Data_forest_tmp_8 %>% select(-Lines)
        }

        Data_ML = Data_forest_tmp_8
        if("Histology" %in% colnames(Data_forest_tmp_8)){
          Organ_data = data.frame(Data_ML$Histology, Data_forest_tmp_8$Histology) %>% dplyr::distinct()
        } else {
          Organ_data = data.frame("not significant", "not significant")
        }
        colnames(Organ_data) = c("Organ_type_raw", "Organ_type")
        save(file = file.path(tempdir(), "Organ_data.rda"), Organ_data)
        Data_forest_tmp_8 = data.frame( lapply(Data_forest_tmp_8, as.factor) )
        OUTPUT_DATA$table_prediction_Data_forest_tmp_8 = Data_forest_tmp_8
        if(length(colnames(Data_forest_tmp_8)) > 1){
          if("Histology" %in% colnames(Data_forest_tmp_8)){
            Data_forest_tmp_8$Histology <- relevel(Data_forest_tmp_8$Histology, ref=names(sort(table(Data_forest_tmp_8$Histology),decreasing = T))[[1]])
          }
          final_mv_regxlevels <- (prepare_data(as.numeric(as.character(Data_forest_tmp_8$EP_treat)),
                                               as.matrix(data.frame(lapply(Data_forest_tmp_8[, setdiff(names(Data_forest_tmp_8), "EP_treat")],
                                                                           function(x) as.numeric(as.factor(x))))), type = "logistic") %>% stepwise(aic))$model
          OUTPUT_DATA$table_prediction_final_mv_regxlevels = final_mv_regxlevels
          if(length(final_mv_regxlevels) != 0){
            Data_forest_tmp_treat = Data_forest_tmp_8 %>% dplyr::select(c("EP_treat", final_mv_regxlevels))
            OUTPUT_DATA$table_prediction_Data_forest_tmp_treat = Data_forest_tmp_treat
            if(length(colnames(Data_forest_tmp_treat)) > 1){
              dd <- datadist(Data_forest_tmp_treat)
              options(datadist=dd)
              formula_treat = as.formula(paste0("EP_treat ~ `",paste(colnames(Data_forest_tmp_treat)[colnames(Data_forest_tmp_treat)!="EP_treat"], collapse="` + `"),"`"))
              if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "m2.qs"))){
                m2 = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "m2.qs"))
              } else {
                m2 <- lrm(formula_treat,
                          data = Data_forest_tmp_treat,x=TRUE,y=TRUE,penalty = Penal, tol=Toler)
              }
              BootNo = BootNoSet(Data_forest_tmp_treat)
              OUTPUT_DATA$table_prediction_BootNo <<- BootNo
              if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "val.qs"))){
                val = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "val.qs"))
              } else {
                # error in rms package
                val <- try(rms::validate(m2, B=BootNo), silent = FALSE)
                if (class(val) == "try-error") {
                  val <- try(rms::validate(m2, B=BootNo), silent = FALSE)
                  if (class(val) == "try-error") {
                    return(NULL)
                  }
                }
                # do not delete
                if(input$intermediate_file != "No"){
                  QS_SAVE(nthreads = PARALLEL, val, file = file.path(tempdir(), "val.qs"))
                }
              }
              if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "cal.qs"))){
                cal = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "cal.qs"))
              } else {
                cal <- try(rms::calibrate(m2, B=BootNo), silent = FALSE)
                if (class(cal) == "try-error") {
                  cal = try(rms::calibrate(m2, B=BootNo), silent = FALSE)
                  if (class(cal) == "try-error") {
                    return(NULL)
                  }
                }
                OUTPUT_DATA$table_prediction_cal <<- cal
                if(input$intermediate_file != "No"){
                  QS_SAVE(nthreads = PARALLEL, cal, file = file.path(tempdir(), "cal.qs"))
                }
              }
              options(datadist=NULL)
              log_nomogram <- nomogram(m2, fun = plogis, lp=F, funlabel="Matched therapy")
              OUTPUT_DATA$table_prediction_log_nomogram = log_nomogram
              OUTPUT_DATA$table_prediction_m2_pvalue <<- m2$stats["P"][[1]]
              OUTPUT_DATA$table_prediction_m2_val_1 <<- val[9,5]
              OUTPUT_DATA$table_prediction_m2_val_2 <<- val[2,5]
              OUTPUT_DATA$table_prediction_m2_val_3 <<- val[1,5]
              OUTPUT_DATA$table_prediction_m2_val_4 <<- val[3,5]
              OUTPUT_DATA$table_prediction_m2_val_5 <<- val[4,5]
              m2$x <- NULL
              m2$y <- NULL
              m2$linear.predictors <- NULL
              m2$fitted.values <- NULL
              m2$residuals <- NULL
              m2$weights <- NULL
              m2$na.action <- NULL
              QS_SAVE(nthreads = PARALLEL, m2, file = file.path(tempdir(), "m2.qs"))
              rm(m2)
              rm(val)
            }
          }
        }
        incProgress(1 / 13)

        Data_ML = Data_forest_tmp_7_rec
        Data_forest_tmp_8_rec = Data_forest_tmp_7_rec
        OUTPUT_DATA$table_prediction_Data_forest_tmp_7_rec = Data_forest_tmp_7_rec
        if("Lines" %in% colnames(Data_forest_tmp_8_rec)){
          Data_forest_tmp_8_rec = Data_forest_tmp_8_rec %>% select(-Lines)
        }
        if("Histology" %in% colnames(Data_forest_tmp_8_rec)){
          Organ_data_rec = data.frame(Data_ML$Histology, Data_forest_tmp_8_rec$Histology) %>% dplyr::distinct()
        } else {
          Organ_data_rec = data.frame("not significant", "not significant")
        }
        colnames(Organ_data_rec) = c("Organ_type_raw", "Organ_type")
        save(file = file.path(tempdir(), "Organ_data_rec.rda"), Organ_data_rec)
        Data_forest_tmp_8_rec = data.frame( lapply(Data_forest_tmp_8_rec, as.factor) )
        OUTPUT_DATA$table_prediction_Data_forest_tmp_8_rec = Data_forest_tmp_8_rec
        if(length(colnames(Data_forest_tmp_8_rec)) > 1){
          if("Histology" %in% colnames(Data_forest_tmp_8_rec)){
            Data_forest_tmp_8_rec$Histology <- relevel(Data_forest_tmp_8_rec$Histology, ref=names(sort(table(Data_forest_tmp_8_rec$Histology),decreasing = T))[[1]])
          }
          final_mv_regxlevels_rec <- (prepare_data(as.numeric(as.character(Data_forest_tmp_8_rec$EP_option)),
                                                   as.matrix(data.frame(lapply(Data_forest_tmp_8_rec[, setdiff(names(Data_forest_tmp_8_rec), "EP_option")],
                                                                               function(x) as.numeric(as.factor(x))))), type = "logistic") %>% stepwise(aic))$model
          OUTPUT_DATA$table_prediction_final_mv_regxlevels_rec = final_mv_regxlevels_rec
          if(length(final_mv_regxlevels_rec) != 0){
            Data_forest_tmp_treat_rec = Data_forest_tmp_8_rec %>% dplyr::select(c("EP_option", final_mv_regxlevels_rec))
            OUTPUT_DATA$table_prediction_Data_forest_tmp_treat_rec = Data_forest_tmp_treat_rec
            if(length(colnames(Data_forest_tmp_treat_rec)) > 1){
              dd <- datadist(Data_forest_tmp_treat_rec)
              options(datadist=dd)
              formula_treat_rec = as.formula(paste0("EP_option ~ `",paste(colnames(Data_forest_tmp_treat_rec)[colnames(Data_forest_tmp_treat_rec)!="EP_option"], collapse="` + `"),"`"))
              if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "m2_rec.qs"))){
                m2_rec = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "m2_rec.qs"))
              } else {
                m2_rec <- lrm(formula_treat_rec,
                              data = Data_forest_tmp_treat_rec,x=TRUE,y=TRUE,penalty = Penal, tol=Toler)
              }
              BootNo = BootNoSet(Data_forest_tmp_treat_rec)
              if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "val_rec.qs"))){
                val_rec = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "val_rec.qs"))
              } else {
                # error in rms package
                val_rec <- try(rms::validate(m2_rec, B=BootNo), silent = FALSE)
                if (class(val_rec) == "try-error") {
                  val_rec = try(rms::validate(m2_rec, B=BootNo), silent = FALSE)
                  if (class(val_rec) == "try-error") {
                    return(NULL)
                  }
                }
                # do not delete
                if(input$intermediate_file != "No"){
                  QS_SAVE(nthreads = PARALLEL, val_rec, file = file.path(tempdir(), "val_rec.qs"))
                }
              }
              if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "cal_rec.qs"))){
                cal_rec = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "cal_rec.qs"))
              } else {
                cal_rec <- try(rms::calibrate(m2_rec, B=BootNo), silent = FALSE)
                if (class(cal_rec) == "try-error") {
                  cal_rec = try(rms::calibrate(m2_rec, B=BootNo), silent = FALSE)
                  if (class(cal_rec) == "try-error") {
                    return(NULL)
                  }
                }
                OUTPUT_DATA$table_prediction_cal_rec <<- cal_rec
                if(input$intermediate_file != "No"){
                  QS_SAVE(nthreads = PARALLEL, cal_rec, file = file.path(tempdir(), "cal_rec.qs"))
                }
              }
              options(datadist=NULL)
              log_nomogram_rec <- nomogram(m2_rec, fun = plogis, lp=F, funlabel="Treatment recommendation")
              OUTPUT_DATA$table_prediction_log_nomogram_rec = log_nomogram_rec
              OUTPUT_DATA$table_prediction_m2_rec_pvalue <<- m2_rec$stats["P"][[1]]
              OUTPUT_DATA$table_prediction_m2_rec_val_1 <<- val_rec[9,5]
              OUTPUT_DATA$table_prediction_m2_rec_val_2 <<- val_rec[2,5]
              OUTPUT_DATA$table_prediction_m2_rec_val_3 <<- val_rec[1,5]
              OUTPUT_DATA$table_prediction_m2_rec_val_4 <<- val_rec[3,5]
              OUTPUT_DATA$table_prediction_m2_rec_val_5 <<- val_rec[4,5]
              m2_rec$x <- NULL
              m2_rec$y <- NULL
              m2_rec$linear.predictors <- NULL
              m2_rec$fitted.values <- NULL
              m2_rec$residuals <- NULL
              m2_rec$weights <- NULL
              m2_rec$na.action <- NULL
              QS_SAVE(nthreads = PARALLEL, m2_rec, file = file.path(tempdir(), "m2_rec.qs"))
              rm(m2_rec)
              rm(val_rec)
            }
          }
        }
        incProgress(1 / 13)

        Data_ML = Data_forest_tmp_7_GMT
        Data_forest_tmp_8_GMT = Data_forest_tmp_7_GMT
        OUTPUT_DATA$table_prediction_Data_forest_tmp_7_GMT = Data_forest_tmp_7_GMT
        if("Lines" %in% colnames(Data_forest_tmp_8_GMT)){
          Data_forest_tmp_8_GMT = Data_forest_tmp_8_GMT %>% select(-Lines)
        }
        if("Histology" %in% colnames(Data_forest_tmp_8_GMT)){
          Organ_data_GMT = data.frame(Data_ML$Histology, Data_forest_tmp_8_GMT$Histology) %>% dplyr::distinct()
        } else {
          Organ_data_GMT = data.frame("not significant", "not significant")
        }
        colnames(Organ_data_GMT) = c("Organ_type_raw", "Organ_type")
        save(file = file.path(tempdir(), "Organ_data_GMT.rda"), Organ_data_GMT)
        Data_forest_tmp_8_GMT = data.frame( lapply(Data_forest_tmp_8_GMT, as.factor) )
        OUTPUT_DATA$table_prediction_Data_forest_tmp_8_GMT = Data_forest_tmp_8_GMT
        if(length(colnames(Data_forest_tmp_8_GMT)) > 1){
          if("Histology" %in% colnames(Data_forest_tmp_8_GMT)){
            Data_forest_tmp_8_GMT$Histology <- relevel(Data_forest_tmp_8_GMT$Histology, ref=names(sort(table(Data_forest_tmp_8_GMT$Histology),decreasing = T))[[1]])
          }
          final_mv_regxlevels_GMT <- (prepare_data(as.numeric(as.character(Data_forest_tmp_8_GMT$EP_option)),
                                                   as.matrix(data.frame(lapply(Data_forest_tmp_8_GMT[, setdiff(names(Data_forest_tmp_8_GMT), "EP_option")],
                                                                               function(x) as.numeric(as.factor(x))))), type = "logistic") %>% stepwise(aic))$model
          OUTPUT_DATA$table_prediction_final_mv_regxlevels_GMT = final_mv_regxlevels_GMT
          if(length(final_mv_regxlevels_GMT) != 0){
            Data_forest_tmp_treat_GMT = Data_forest_tmp_8_GMT %>% dplyr::select(c("EP_option", final_mv_regxlevels_GMT))
            OUTPUT_DATA$table_prediction_Data_forest_tmp_treat_GMT = Data_forest_tmp_treat_GMT
            if(length(colnames(Data_forest_tmp_treat_GMT)) > 1){
              dd <- datadist(Data_forest_tmp_treat_GMT)
              options(datadist=dd)
              formula_treat_GMT = as.formula(paste0("EP_option ~ `",paste(colnames(Data_forest_tmp_treat_GMT)[colnames(Data_forest_tmp_treat_GMT)!="EP_option"], collapse="` + `"),"`"))
              if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "m2_GMT.qs"))){
                m2_GMT = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "m2_GMT.qs"))
              } else {
                m2_GMT <- lrm(formula_treat_GMT,
                              data = Data_forest_tmp_treat_GMT,x=TRUE,y=TRUE,penalty = Penal, tol=Toler)
              }
              BootNo = BootNoSet(Data_forest_tmp_treat_GMT)
              if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "val_GMT.qs"))){
                val_GMT = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "val_GMT.qs"))
              } else {
                # error in rms package
                val_GMT <- try(rms::validate(m2_GMT, B=BootNo), silent = FALSE)
                if (class(val_GMT) == "try-error") {
                  val_GMT = try(rms::validate(m2_GMT, B=BootNo), silent = FALSE)
                  if (class(val_GMT) == "try-error") {
                    return(NULL)
                  }
                }
                # do not delete
                if(input$intermediate_file != "No"){
                  QS_SAVE(nthreads = PARALLEL, val_GMT, file = file.path(tempdir(), "val_GMT.qs"))
                }
              }
              if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "cal_GMT.qs"))){
                cal_GMT = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "cal_GMT.qs"))
              } else {
                cal_GMT <- try(rms::calibrate(m2_GMT, B=BootNo), silent = FALSE)
                if (class(cal_GMT) == "try-error") {
                  cal_GMT = try(rms::calibrate(m2_GMT, B=BootNo), silent = FALSE)
                  if (class(cal_GMT) == "try-error") {
                    return(NULL)
                  }
                }
                OUTPUT_DATA$table_prediction_cal_GMT <<- cal_GMT
                if(input$intermediate_file != "No"){
                  QS_SAVE(nthreads = PARALLEL, cal_GMT, file = file.path(tempdir(), "cal_GMT.qs"))
                }
              }
              options(datadist=NULL)
              log_nomogram_GMT <- nomogram(m2_GMT, fun = plogis, lp=F, funlabel=paste("Evidence level", paste(input$evidence_level, collapse = "/")))
              OUTPUT_DATA$table_prediction_log_nomogram_GMT = log_nomogram_GMT
              OUTPUT_DATA$table_prediction_m2_GMT_val_1 <<- val_GMT[9,5]
              OUTPUT_DATA$table_prediction_m2_GMT_val_2 <<- val_GMT[2,5]
              OUTPUT_DATA$table_prediction_m2_GMT_val_3 <<- val_GMT[1,5]
              OUTPUT_DATA$table_prediction_m2_GMT_val_4 <<- val_GMT[3,5]
              OUTPUT_DATA$table_prediction_m2_GMT_val_5 <<- val_GMT[4,5]
              OUTPUT_DATA$table_prediction_m2_GMT_pvalue <<- m2_GMT$stats["P"][[1]]
              m2_GMT$x <- NULL
              m2_GMT$y <- NULL
              m2_GMT$linear.predictors <- NULL
              m2_GMT$fitted.values <- NULL
              m2_GMT$residuals <- NULL
              m2_GMT$weights <- NULL
              m2_GMT$na.action <- NULL
              QS_SAVE(nthreads = PARALLEL, m2_GMT, file = file.path(tempdir(), "m2_GMT.qs"))
              rm(m2_GMT)
              rm(val_GMT)
            }
          }
        }
        incProgress(1 / 13)
        if(length(colnames(Data_forest_tmp_8)) > 1){
          Data_forest_tmp_8$patientid = 1:length(Data_forest$EP_treat)
          dca_thresholds = seq(0, 0.25, 0.01)
          set.seed(1212)
          FLAG = TRUE
          # create a 5-fold cross validation set, 1 repeat which is the base case, change to suit your use case
          if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "glm_param.qs"))){
            df_prediction = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "glm_param.qs"))
          } else {
            cross_validation_samples <- rsample::vfold_cv(Data_forest_tmp_8, strata = "EP_treat", v = 5, repeats = 1)
            formula_treat = as.formula(paste0("EP_treat ~ `",paste(colnames(Data_forest_tmp_8)[!colnames(Data_forest_tmp_8) %in% c("EP_treat", "patientid")], collapse="` + `"),"`"))
            df_crossval_predictions <- run_crossval(cross_validation_samples, formula_treat, Penal, Toler)
            if (all(class(df_crossval_predictions) == "try-error")) {
              set.seed(12122)
              cross_validation_samples <- rsample::vfold_cv(Data_forest_tmp_8, strata = "EP_treat", v = 5, repeats = 1)
              df_crossval_predictions <- run_crossval(cross_validation_samples, formula_treat, Penal, Toler)
              if (all(class(df_crossval_predictions) == "try-error")) {
                set.seed(12222)
                cross_validation_samples <- rsample::vfold_cv(Data_forest_tmp_8, strata = "EP_treat", v = 5, repeats = 1)
                df_crossval_predictions <- run_crossval(cross_validation_samples, formula_treat, Penal, Toler)
                if (all(class(df_crossval_predictions) == "try-error")) {
                  FLAG = FALSE
                }
              }
            }
            incProgress(1 / 13)
            if(FLAG){
              df_prediction_id = c(rsample::assessment(df_crossval_predictions$splits[[1]])$patientid,
                                   rsample::assessment(df_crossval_predictions$splits[[2]])$patientid,
                                   rsample::assessment(df_crossval_predictions$splits[[3]])$patientid,
                                   rsample::assessment(df_crossval_predictions$splits[[4]])$patientid,
                                   rsample::assessment(df_crossval_predictions$splits[[5]])$patientid#,
                                   # rsample::assessment(df_crossval_predictions$splits[[6]])$patientid,
                                   # rsample::assessment(df_crossval_predictions$splits[[7]])$patientid,
                                   # rsample::assessment(df_crossval_predictions$splits[[8]])$patientid,
                                   # rsample::assessment(df_crossval_predictions$splits[[9]])$patientid,
                                   # rsample::assessment(df_crossval_predictions$splits[[10]])$patientid
              )
              df_prediction_score = c(predict(df_crossval_predictions$glm_analysis[[1]], rsample::assessment(df_crossval_predictions$splits[[1]]),type = "fitted"),
                                      predict(df_crossval_predictions$glm_analysis[[2]], rsample::assessment(df_crossval_predictions$splits[[2]]),type = "fitted"),
                                      predict(df_crossval_predictions$glm_analysis[[3]], rsample::assessment(df_crossval_predictions$splits[[3]]),type = "fitted"),
                                      predict(df_crossval_predictions$glm_analysis[[4]], rsample::assessment(df_crossval_predictions$splits[[4]]),type = "fitted"),
                                      predict(df_crossval_predictions$glm_analysis[[5]], rsample::assessment(df_crossval_predictions$splits[[5]]),type = "fitted")#,
                                      # predict(df_crossval_predictions$glm_analysis[[6]], rsample::assessment(df_crossval_predictions$splits[[6]]),type = "fitted"),
                                      # predict(df_crossval_predictions$glm_analysis[[7]], rsample::assessment(df_crossval_predictions$splits[[7]]),type = "fitted"),
                                      # predict(df_crossval_predictions$glm_analysis[[8]], rsample::assessment(df_crossval_predictions$splits[[8]]),type = "fitted"),
                                      # predict(df_crossval_predictions$glm_analysis[[9]], rsample::assessment(df_crossval_predictions$splits[[9]]),type = "fitted"),
                                      # predict(df_crossval_predictions$glm_analysis[[10]], rsample::assessment(df_crossval_predictions$splits[[10]]),type = "fitted")
              )
              rm(df_crossval_predictions)

              df_prediction = data.frame(df_prediction_id, df_prediction_score)
              colnames(df_prediction) = c("patientid", ".fitted")
              if(input$intermediate_file != "No"){
                QS_SAVE(nthreads = PARALLEL, df_prediction, file=file.path(tempdir(), "glm_param.qs"))
              }

              df_cv_pred <-
                Data_forest_tmp_8 %>%
                dplyr::left_join(
                  df_prediction,
                  by = 'patientid'
                )
              if("PS" %in% colnames(Data_forest_tmp_8)){
                PS_data = data.frame(sort(unique(Data_forest_tmp_8$PS)))
                colnames(PS_data) = c("PS_type")
                save(file = file.path(tempdir(), "PS_data.rda"), PS_data)
              }
              if("Lines" %in% colnames(Data_forest_tmp_8)){
                Lines_data = data.frame(sort(unique(Data_forest_tmp_8$Lines)))
                colnames(Lines_data) = c("Lines_type")
                save(file = file.path(tempdir(), "Lines_data.rda"), Lines_data)
              }
              if(input$machine_learning == "Yes"){
                set.seed(1212)
                Data_ML = data.table(Data_forest_tmp_8 %>%
                                       dplyr::select(-patientid))
                Data_ML$EP_treat = factor(Data_ML$EP_treat)

                Data_ML[, (names(Data_ML)) := lapply(.SD, function(x) if (is.character(x)) as.factor(x) else x)]
                factor_cols <- names(Data_ML)[sapply(Data_ML, is.factor)]
                factor_cols = factor_cols[factor_cols != "EP_treat"]
                # if (length(factor_cols) > 0) {
                #   Data_ML <- one_hot(Data_ML, cols = factor_cols, sparsifyNAs = FALSE, dropCols = TRUE)
                # }
                cls_met <- metric_set(roc_auc)
                Data_cv <- vfold_cv(v=5, Data_ML, strata = EP_treat)
                Data_train = vfold_cv(v=5,
                                      rsample::analysis(Data_cv$splits[[1]]) %>%
                                        dplyr::slice_sample(n = min(nrow(rsample::analysis(Data_cv$splits[[1]])), 20000)),
                                      strata = EP_treat)
                Data_parameter_train = rsample::analysis(Data_train$splits[[1]])
                Data_parameter_test = rsample::assessment(Data_train$splits[[1]])
                Data_parameter_cv = Data_parameter_train |>
                  rsample::vfold_cv(v = 5, strata = EP_treat)
                Data_recipe_train <- Data_parameter_train |>
                  recipe(EP_treat ~ .) |>
                  step_integer(all_nominal_predictors()) |>
                  step_nzv(all_predictors())# |>
                Data_recipe <- Data_ML |>
                  recipe(EP_treat ~ .) |>
                  step_integer(all_nominal_predictors()) |>
                  step_nzv(all_predictors())
                rf_param_space <- parameters(
                  mtry(range = c(1, 10)),
                  min_n(range = c(2, 50))
                )
                lgb_param_space <- parameters(
                  mtry(range = c(1, 10)),
                  tree_depth(range = c(2, 10)),
                  min_n(range = c(2, 50)),
                  num_leaves(range = c(5, 50))
                )
                cv_fit_pred <- function(recipe, spec, df_train, df_test, df_cv = NULL, iter = 500, init_grid_n = 8, param_space = NULL) {
                  if (is.null(df_cv)) {
                    wf <- workflow() |>
                      add_recipe(recipe) |>
                      add_model(spec)
                    params_grid <- NULL
                  } else {
                    cv_wf <- workflow() |>
                      add_recipe(recipe) |>
                      add_model(spec)
                    random_grid <- grid_random(param_space, size = init_grid_n)
                    # 初期グリッド（ランダム or グリッド）
                    initial_grid <- tune::tune_grid(
                      cv_wf,
                      resamples = df_cv,
                      grid = random_grid,
                      metrics = metric_set(roc_auc),
                      control = control_grid(allow_par = DOCKER, parallel_over = "everything",verbose = TRUE,save_pred = TRUE)
                    )

                    # ベイズ最適化
                    params_grid <- tune::tune_bayes(
                      cv_wf,
                      resamples = df_cv,
                      param_info = param_space,
                      initial = initial_grid,
                      iter = iter,
                      metrics = metric_set(roc_auc),
                      control = tune::control_bayes(
                        no_improve = NO_IMPROVE,          # 改善がないと停止
                        parallel_over = "everything",
                        allow_par = DOCKER,
                        verbose = TRUE,
                        verbose_iter = TRUE,
                        save_pred = TRUE
                      )
                    )

                    best_params <- params_grid |> tune::select_best(metric = "roc_auc")

                    wf <- cv_wf |> tune::finalize_workflow(best_params)
                  }

                  wf_fit <- wf |> fit(data = df_train)
                  pred <- wf_fit |> augment(new_data = df_test)

                  return(list(
                    params_grid = params_grid,
                    wf_fit = wf_fit,
                    pred = pred
                  ))
                }
                if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "lgb_param.qs"))){
                  lgb_parameter = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "lgb_param.qs"))
                } else {
                  lgb_spec <-
                    parsnip::boost_tree(mode = "classification") %>%
                    parsnip::set_args(
                      tree_depth = tune(), min_n = tune(), mtry = tune(), trees = 2000, learn_rate = 0.05, lambda_l1 = 0.9) |>
                    set_engine("lightgbm", num_leaves = tune(),
                               nthread = PARALLEL)
                  lgb_result <-
                    Data_recipe_train |>
                    cv_fit_pred(lgb_spec, Data_parameter_train, Data_parameter_test, Data_parameter_cv, param_space = lgb_param_space)
                  lgb_parameter = (lgb_result$params_grid %>% show_best(metric = "roc_auc"))[1,]
                  if(input$intermediate_file != "No"){
                    QS_SAVE(nthreads = PARALLEL, lgb_parameter, file=file.path(tempdir(), "lgb_param.qs"))
                  }
                }
                if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "rf_param.qs"))){
                  rf_parameter = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "rf_param.qs"))
                } else {
                  rf_spec <-
                    parsnip::rand_forest() |>
                    parsnip::set_args(mtry = tune(), min_n = tune(), trees = 1000) |>
                    parsnip::set_engine(
                      'ranger',
                      num.threads = PARALLEL
                    ) |>
                    parsnip::set_mode('classification')
                  rf_result <-
                    Data_recipe_train |>
                    cv_fit_pred(rf_spec, Data_parameter_train, Data_parameter_test, Data_parameter_cv, param_space = rf_param_space)
                  rf_parameter = (rf_result$params_grid %>% show_best(metric = "roc_auc"))[1,]
                  if(input$intermediate_file != "No"){
                    QS_SAVE(nthreads = PARALLEL, rf_parameter, file=file.path(tempdir(), "rf_param.qs"))
                  }
                }
                set.seed(1212)
                lgb_model <-
                  parsnip::boost_tree(mode = "classification") %>%
                  set_engine("lightgbm", num_leaves = lgb_parameter$num_leaves,
                             importance = TRUE,  # 変数重要度を有効化
                             lambda_l1 = .9,
                             min_n = lgb_parameter$min_n,
                             tree_depth = lgb_parameter$tree_depth,
                             learn_rate = 0.05,
                             trees = 2000,
                             mtry = lgb_parameter$mtry,
                             nthread = PARALLEL)
                lgb_wflow <-
                  workflow() %>%
                  add_model(lgb_model) %>%
                  add_recipe(Data_recipe)
                if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "lgb_m2.qs"))){
                  lgb_m2 = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "lgb_m2.qs"))
                } else {
                  lgb_m2 = lgb_wflow %>% fit(Data_ML)
                  lgb_m2 <- butcher:: butcher(lgb_m2)
                  QS_SAVE(nthreads = PARALLEL, lgb_m2, file = file.path(tempdir(), "lgb_m2.qs"))
                }
                rf_model <-
                  parsnip::rand_forest() |>
                  parsnip::set_args(trees = 2000, min_n = rf_parameter$min_n, mtry = rf_parameter$mtry) |>
                  parsnip::set_engine(
                    'ranger', keep.inbag = TRUE, importance = "impurity",
                    num.threads = PARALLEL
                  ) |>
                  parsnip::set_mode('classification')
                rf_wflow <-
                  workflow() %>%
                  add_model(rf_model) %>%
                  add_recipe(Data_recipe)
                if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "rf_m2.qs"))){
                  rf_m2 = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "rf_m2.qs"))
                } else {
                  rf_m2 = rf_wflow %>% fit(Data_ML)
                  rf_m2 <- butcher:: butcher(rf_m2)
                  QS_SAVE(nthreads = PARALLEL, rf_m2, file = file.path(tempdir(), "rf_m2.qs"))
                }
                X <- Data_ML %>% select(-EP_treat)
                X <- if (nrow(X) > 10000) {
                  X[sample(nrow(X), 10000), , drop = FALSE]
                } else {
                  X
                }
                pred_wrapper <- function(object, newdata) {
                  predict(object, new_data = newdata, type = "prob") %>% dplyr::pull(2)
                }
                set.seed(123)
                if(input$importance == "SHAP value (heavy analysis)"){
                  if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "shap_values_lgb.qs"))){
                    shap_values = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "shap_values_lgb.qs"))
                  } else {
                    shap_values <- fastshap::explain(parallel = ifelse(nrow(Data_ML) < 10000, TRUE, FALSE),
                                                     # ncores = PARALLEL,
                                                     object = lgb_m2,
                                                     X = X[seq_len(min(nrow(X), 5000)),],
                                                     pred_wrapper = pred_wrapper,
                                                     nsim = 3  # モンテカルロシミュレーション回数（計算精度と時間のバランスで調整）
                    )
                    if(input$intermediate_file != "No"){
                      QS_SAVE(nthreads = PARALLEL, shap_values, file = file.path(tempdir(), "shap_values_lgb.qs"))
                    }
                  }
                  rm(lgb_m2)
                  # 各特徴量ごとの平均絶対値を計算
                  mean_abs_shap <- colMeans(abs(shap_values))
                  # データフレームに変換
                  importance_df <- data.frame(
                    feature = names(mean_abs_shap),
                    mean_abs_shap = mean_abs_shap
                  )
                  importance_df = importance_df %>%
                    dplyr::arrange(mean_abs_shap)
                  shap_long <- as.data.frame(shap_values) %>%
                    mutate(id = row_number()) %>%   # サンプルIDを追加
                    pivot_longer(
                      cols = -id,
                      names_to = "feature",
                      values_to = "shap_value"
                    )
                  # ② Xの元データもlong形式に変換（行番号を付与）
                  X_long <- X %>%
                    mutate(id = row_number()) %>%
                    mutate(across(where(is.factor),
                                  ~ case_when(
                                    . %in% c("Yes", "Male") ~ 1,
                                    . %in% c("No", "Female") ~ 0,
                                    TRUE ~ as.numeric(as.character(.))
                                  ))) %>%
                    pivot_longer(
                      cols = -id,
                      names_to = "feature",
                      values_to = "orig_value"
                    ) %>%
                    group_by(feature) %>%
                    group_by(feature) %>%
                    mutate(norm_value = case_when(
                      max(orig_value) == min(orig_value) ~ orig_value,  # すべて同じならそのまま
                      TRUE ~ (orig_value - min(orig_value)) / (max(orig_value) - min(orig_value))
                    )) %>%
                    ungroup()
                  # ③ shap_longとX_longをidとfeatureで結合
                  shap_long <- shap_long %>%
                    left_join(X_long, by = c("id", "feature"))
                  shap_long$feature = factor(shap_long$feature, levels = importance_df$feature)
                  importance_df = importance_df[max(1, nrow(importance_df)-29):nrow(importance_df),]
                  shap_long = shap_long %>%
                    filter(feature %in% importance_df$feature)
                  # 棒グラフでプロット（横向き）
                  gSHAP1_lgb <- ggplot(importance_df, aes(x = reorder(feature, mean_abs_shap), y = mean_abs_shap)) +
                    geom_bar(stat = "identity") +
                    coord_flip() +
                    labs(title = "LightGBM, Mean |SHAP value| of Features", x = "Features", y = "Mean |SHAP value|") +
                    scale_fill_manual(values = c("Positive" = "steelblue", "Negative" = "tomato")) +  # 色の指定
                    theme_minimal() +
                    theme(legend.title = element_blank(),  # 凡例タイトルを削除
                          legend.position = "bottom")  # 凡例を下に配置
                  gSHAP2_lgb = ggplot(shap_long, aes(x = shap_value, y = feature, color = norm_value)) +
                    geom_quasirandom(alpha = 0.2, width = 0.2) +
                    scale_color_gradient(low = "blue", high = "red",
                                         limits = c(0, 1),
                                         breaks = c(0, 1),
                                         labels = c("Low/No/Female", "High/Yes/Male")) +
                    theme_minimal() +
                    labs(title = "SHAP Value Distribution", color = "Feature Value")
                  if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "shap_values_rf.qs"))){
                    shap_values = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "shap_values_rf.qs"))
                  } else {
                    shap_values <- fastshap::explain(parallel = ifelse(nrow(Data_ML) < 10000, TRUE, FALSE),
                                                     # ncores = PARALLEL,
                                                     object = rf_m2,
                                                     X = X[seq_len(min(nrow(X), 5000)),],
                                                     pred_wrapper = pred_wrapper,
                                                     nsim = 3  # モンテカルロシミュレーション回数（計算精度と時間のバランスで調整）
                    )
                    if(input$intermediate_file != "No"){
                      QS_SAVE(nthreads = PARALLEL, shap_values, file = file.path(tempdir(), "shap_values_rf.qs"))
                    }
                  }
                  rm(rf_m2)
                  # 各特徴量のSHAP値の符号（正/負）を判別し、色を付ける
                  shap_values_with_sign <- shap_values
                  shap_values_with_sign[] <- ifelse(shap_values_with_sign >= 0, "Positive", "Negative")
                  # 各特徴量ごとの平均絶対値を計算
                  mean_abs_shap <- colMeans(abs(shap_values))
                  # データフレームに変換
                  importance_df <- data.frame(
                    feature = names(mean_abs_shap),
                    mean_abs_shap = mean_abs_shap,
                    sign = shap_values_with_sign[1,]  # ここでSHAP値の符号を代表として使う
                  )
                  importance_df = importance_df %>%
                    dplyr::arrange(mean_abs_shap)
                  shap_long <- as.data.frame(shap_values) %>%
                    mutate(id = row_number()) %>%   # サンプルIDを追加
                    pivot_longer(
                      cols = -id,
                      names_to = "feature",
                      values_to = "shap_value"
                    )
                  # ② Xの元データもlong形式に変換（行番号を付与）
                  X_long <- X %>%
                    mutate(id = row_number()) %>%
                    mutate(across(where(is.factor),
                                  ~ case_when(
                                    . %in% c("Yes", "Male") ~ 1,
                                    . %in% c("No", "Female") ~ 0,
                                    TRUE ~ as.numeric(as.character(.))
                                  ))) %>%
                    pivot_longer(
                      cols = -id,
                      names_to = "feature",
                      values_to = "orig_value"
                    ) %>%
                    group_by(feature) %>%
                    group_by(feature) %>%
                    mutate(norm_value = case_when(
                      max(orig_value) == min(orig_value) ~ orig_value,  # すべて同じならそのまま
                      TRUE ~ (orig_value - min(orig_value)) / (max(orig_value) - min(orig_value))
                    )) %>%
                    ungroup()
                  # ③ shap_longとX_longをidとfeatureで結合
                  shap_long <- shap_long %>%
                    left_join(X_long, by = c("id", "feature"))
                  shap_long$feature = factor(shap_long$feature, levels = importance_df$feature)
                  importance_df = importance_df[max(1, nrow(importance_df)-29):nrow(importance_df),]
                  shap_long = shap_long %>%
                    filter(feature %in% importance_df$feature)
                  # 棒グラフでプロット（横向き）
                  gSHAP1_rf <- ggplot(importance_df, aes(x = reorder(feature, mean_abs_shap), y = mean_abs_shap)) +
                    geom_bar(stat = "identity") +
                    coord_flip() +
                    labs(title = "RandomForest, Mean |SHAP value| of Features", x = "Features", y = "Mean |SHAP value|") +
                    scale_fill_manual(values = c("Positive" = "steelblue", "Negative" = "tomato")) +  # 色の指定
                    theme_minimal() +
                    theme(legend.title = element_blank(),  # 凡例タイトルを削除
                          legend.position = "bottom")  # 凡例を下に配置
                  gSHAP2_rf = ggplot(shap_long, aes(x = shap_value, y = feature, color = norm_value)) +
                    geom_quasirandom(alpha = 0.2, width = 0.2) +
                    scale_color_gradient(low = "blue", high = "red",
                                         limits = c(0, 1),
                                         breaks = c(0, 1),
                                         labels = c("Low/No/Female", "High/Yes/Male")) +
                    theme_minimal() +
                    labs(title = "SHAP Value Distribution", color = "Feature Value")
                } else {
                  importances <- map(Data_cv$splits, function(split) {
                    lgb_fit <- fit(lgb_wflow, data = analysis(split))
                    lgb_booster <- extract_fit_engine(lgb_fit)
                    imp <- lgb.importance(lgb_booster)
                    imp %>% select(Feature, Gain)  # 必要な列だけ
                  })
                  # 2. importance を平均化（split ごとの dataframe を結合 → group_by → summarise）
                  lgb_vi <- bind_rows(importances) %>%
                    group_by(Feature) %>%
                    summarise(importance = mean(Gain, na.rm = TRUE)) %>%
                    arrange(desc(importance))
                  # 3. 可視化
                  gSHAP1_lgb <- ggplot(lgb_vi[seq_len(min(30,nrow(lgb_vi))),], aes(x = reorder(Feature, importance), y = importance)) +
                    geom_bar(stat = "identity", fill = "steelblue") +
                    coord_flip() +
                    labs(
                      title = "Top 30 Variable Importance from LightGBM (CV Averaged)",
                      x = "Feature",
                      y = "Importance"
                    ) +
                    theme_minimal()
                  gSHAP2_lgb = gg_empty()
                  rf_importances <- map(Data_cv$splits, function(split) {
                    rf_fit <- fit(rf_wflow, data = analysis(split))
                    rf_model_fitted <- extract_fit_engine(rf_fit)
                    # 変数重要度を tibble 形式で取得
                    tibble(
                      Feature = names(rf_model_fitted$variable.importance),
                      Importance = rf_model_fitted$variable.importance
                    )
                  })
                  # 重要度を平均化
                  rf_vi <- bind_rows(rf_importances) %>%
                    group_by(Feature) %>%
                    summarise(importance = mean(Importance, na.rm = TRUE)) %>%
                    arrange(desc(importance))
                  # 3. 可視化
                  gSHAP1_rf <- ggplot(rf_vi[seq_len(min(30,nrow(rf_vi))),], aes(x = reorder(Feature, importance), y = importance)) +
                    geom_bar(stat = "identity", fill = "steelblue") +
                    coord_flip() +
                    labs(
                      title = "Top 30 Variable Importance from Random Forest (CV Averaged)",
                      x = "Feature",
                      y = "Importance"
                    ) +
                    theme_minimal()
                  gSHAP2_rf = gg_empty()
                }
                keep_pred <- control_resamples(save_pred = TRUE, save_workflow = TRUE)

                set.seed(1212)
                rf_res <- rf_wflow %>% fit_resamples(resamples = Data_cv, metrics = cls_met, control = keep_pred)
                rf_res_all = rf_res %>%
                  pull(.predictions) %>%
                  bind_rows() %>%
                  dplyr::arrange(.row)
                # df_cv_pred$rf  = rf_res_all$.pred_1
                ROC_rf <- roc(EP_treat ~ .pred_1, data = rf_res_all, ci = TRUE)
                gROC_rf = ggroc(ROC_rf,
                                size = 1, #サイズ
                                legacy.axes = TRUE) +
                  geom_abline(color = "dark grey", size = 0.5) +
                  theme_classic() +
                  labs(
                    title =
                      paste0("Random forest, AUC: ", format_p(ROC_rf$auc[1], digits = 3), " (95%CI:",format_p(ROC_rf$ci[1], digits = 3), "-", format_p(ROC_rf$ci[3], digits = 3), ")"),
                    subtitle = paste0("mtry/min_n=",rf_parameter$mtry,"/",rf_parameter$min_n)
                  )

                set.seed(1212)
                lgb_res <- lgb_wflow %>% fit_resamples(resamples = Data_cv, metrics = cls_met, control = keep_pred)
                lgb_res_all = lgb_res %>%
                  pull(.predictions) %>%
                  bind_rows() %>%
                  dplyr::arrange(.row)
                # df_cv_pred$lgb  = lgb_res_all$.pred_1
                ROC_lgb <- roc(EP_treat ~ .pred_1, data = lgb_res_all, ci = TRUE)
                gROC_lgb = ggroc(ROC_lgb,
                                 size = 1, #サイズ
                                 legacy.axes = TRUE) +
                  geom_abline(color = "dark grey", size = 0.5) +
                  theme_classic() +
                  labs(
                    title =
                      paste0("LightGBM, AUC: ", format_p(ROC_lgb$auc[1], digits = 3), " (95%CI:",format_p(ROC_lgb$ci[1], digits = 3), "-", format_p(ROC_lgb$ci[3], digits = 3), ")"),
                    subtitle = paste0("mtry/min_n/tree_depth/num_leaves=",lgb_parameter$mtry,"/",lgb_parameter$min_n,"/",lgb_parameter$tree_depth,"/",lgb_parameter$num_leaves)
                  )

                g1 = collect_predictions(lgb_res) %>%
                  ggplot(aes(.pred_1)) +
                  geom_histogram(col = "white", bins = 40) +
                  facet_wrap(~ EP_treat, ncol = 1) +
                  geom_rug(col = "blue", alpha = 1 / 2) +
                  labs(x = "LightGBM: Probability estimate of treatment reach")
                g2 = lgb_res %>% cal_plot_windowed(truth = EP_treat, event_level = 'second', estimate = .pred_1, step_size = 0.025) +
                  ggtitle("LightGBM: Calibration curve")
                set.seed(1212)
                iso_val <- cal_validate_logistic(lgb_res, metrics = cls_met,
                                                 save_pred = TRUE, times = 25)
                # collect_metrics(iso_val)
                g3= collect_predictions(iso_val) %>%
                  filter(.type == "calibrated") %>%
                  cal_plot_windowed(truth = EP_treat, event_level = 'second', estimate = .pred_1, step_size = 0.025) +
                  ggtitle("LightGBM: Logistic calibration via GAM")

                df_cv_pred$lgb  = (iso_val %>%
                                     pull(.predictions_cal) %>%
                                     bind_rows() %>%
                                     dplyr::arrange(.row))$.pred_1
                g4 = collect_predictions(rf_res) %>%
                  ggplot(aes(.pred_1)) +
                  geom_histogram(col = "white", bins = 40) +
                  facet_wrap(~ EP_treat, ncol = 1) +
                  geom_rug(col = "blue", alpha = 1 / 2) +
                  labs(x = "Random forest: Probability estimate of treatment reach")
                g5 = rf_res %>% cal_plot_windowed(truth = EP_treat, event_level = 'second', estimate = .pred_1, step_size = 0.025) +
                  ggtitle("Random forest: Calibration curve")

                iso_val <- cal_validate_logistic(rf_res, metrics = cls_met,
                                                 save_pred = TRUE, times = 25)
                collect_metrics(iso_val)
                g6= collect_predictions(iso_val) %>%
                  filter(.type == "calibrated") %>%
                  cal_plot_windowed(truth = EP_treat, event_level = 'second', estimate = .pred_1, step_size = 0.025) +
                  ggtitle("Random forest: Logistic calibration via GAM")
                df_cv_pred$rf  = (iso_val %>%
                                    pull(.predictions_cal) %>%
                                    bind_rows() %>%
                                    dplyr::arrange(.row))$.pred_1
                suffix <- ""
                plot_names <- c(
                  "g1", "g2", "g3", "gROC_lgb", "gSHAP1_lgb", "gSHAP2_lgb",
                  "g4", "g5", "g6", "gROC_rf", "gSHAP1_rf", "gSHAP2_rf"
                )
                plot_var_names <- paste0(plot_names, suffix)
                plots_list <- mget(plot_var_names)
                # 5. lapply() を使って、OUTPUT_DATA に動的に保存
                lapply(1:length(plot_names), function(i) {
                  output_key <- paste0("figure_DCA_pre_CGP_Machine_learning_", plot_names[i], suffix)
                  OUTPUT_DATA[[output_key]] <- plots_list[[paste0(plot_names[i], suffix)]]
                })
              }
              OUTPUT_DATA$table_prediction_df_cv_pred = df_cv_pred
            }
          }
        }
        incProgress(1 / 13)
        if(length(colnames(Data_forest_tmp_8_rec)) > 1){
          Data_forest_tmp_8_rec$patientid = 1:length(Data_forest_tmp_8_rec$EP_option)
          dca_thresholds = seq(0, 1, 0.01)
          set.seed(1212)
          FLAG = TRUE
          # create a 5-fold cross validation set, 1 repeat which is the base case, change to suit your use case
          if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "glm_param_rec.qs"))){
            df_prediction_rec = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "glm_param_rec.qs"))
          } else {
            cross_validation_samples <- rsample::vfold_cv(Data_forest_tmp_8_rec, strata = "EP_option", v = 5, repeats = 1)
            formula_treat = as.formula(paste0("EP_option ~ `",paste(colnames(Data_forest_tmp_8_rec)[!colnames(Data_forest_tmp_8_rec) %in% c("EP_option", "patientid")], collapse="` + `"),"`"))
            df_crossval_predictions <- run_crossval(cross_validation_samples, formula_treat, Penal, Toler)
            if (all(class(df_crossval_predictions) == "try-error")) {
              set.seed(12122)
              cross_validation_samples <- rsample::vfold_cv(Data_forest_tmp_8_rec, strata = "EP_option", v = 5, repeats = 1)
              df_crossval_predictions <- run_crossval(cross_validation_samples, formula_treat, Penal, Toler)
              if (all(class(df_crossval_predictions) == "try-error")) {
                set.seed(12222)
                cross_validation_samples <- rsample::vfold_cv(Data_forest_tmp_8_rec, strata = "EP_option", v = 5, repeats = 1)
                df_crossval_predictions <- run_crossval(cross_validation_samples, formula_treat, Penal, Toler)
                if (all(class(df_crossval_predictions) == "try-error")) {
                  FLAG = FALSE
                }
              }}
            incProgress(1 / 13)
            if(FLAG){
              df_prediction_id = c(rsample::assessment(df_crossval_predictions$splits[[1]])$patientid,
                                   rsample::assessment(df_crossval_predictions$splits[[2]])$patientid,
                                   rsample::assessment(df_crossval_predictions$splits[[3]])$patientid,
                                   rsample::assessment(df_crossval_predictions$splits[[4]])$patientid,
                                   rsample::assessment(df_crossval_predictions$splits[[5]])$patientid#,
                                   # rsample::assessment(df_crossval_predictions$splits[[6]])$patientid,
                                   # rsample::assessment(df_crossval_predictions$splits[[7]])$patientid,
                                   # rsample::assessment(df_crossval_predictions$splits[[8]])$patientid,
                                   # rsample::assessment(df_crossval_predictions$splits[[9]])$patientid,
                                   # rsample::assessment(df_crossval_predictions$splits[[10]])$patientid
              )
              df_prediction_score = c(predict(df_crossval_predictions$glm_analysis[[1]], rsample::assessment(df_crossval_predictions$splits[[1]]),type = "fitted"),
                                      predict(df_crossval_predictions$glm_analysis[[2]], rsample::assessment(df_crossval_predictions$splits[[2]]),type = "fitted"),
                                      predict(df_crossval_predictions$glm_analysis[[3]], rsample::assessment(df_crossval_predictions$splits[[3]]),type = "fitted"),
                                      predict(df_crossval_predictions$glm_analysis[[4]], rsample::assessment(df_crossval_predictions$splits[[4]]),type = "fitted"),
                                      predict(df_crossval_predictions$glm_analysis[[5]], rsample::assessment(df_crossval_predictions$splits[[5]]),type = "fitted")#,
                                      # predict(df_crossval_predictions$glm_analysis[[6]], rsample::assessment(df_crossval_predictions$splits[[6]]),type = "fitted"),
                                      # predict(df_crossval_predictions$glm_analysis[[7]], rsample::assessment(df_crossval_predictions$splits[[7]]),type = "fitted"),
                                      # predict(df_crossval_predictions$glm_analysis[[8]], rsample::assessment(df_crossval_predictions$splits[[8]]),type = "fitted"),
                                      # predict(df_crossval_predictions$glm_analysis[[9]], rsample::assessment(df_crossval_predictions$splits[[9]]),type = "fitted"),
                                      # predict(df_crossval_predictions$glm_analysis[[10]], rsample::assessment(df_crossval_predictions$splits[[10]]),type = "fitted")
              )
              rm(df_crossval_predictions)

              df_prediction_rec = data.frame(df_prediction_id, df_prediction_score)
              colnames(df_prediction_rec) = c("patientid", ".fitted")
              if(input$intermediate_file != "No"){
                QS_SAVE(nthreads = PARALLEL, df_prediction_rec, file=file.path(tempdir(), "glm_param_rec.qs"))
              }

              df_cv_pred_rec <-
                Data_forest_tmp_8_rec %>%
                dplyr::left_join(
                  df_prediction_rec,
                  by = 'patientid'
                )
              if("PS" %in% colnames(Data_forest_tmp_8_rec)){
                PS_data_rec = data.frame(sort(unique(Data_forest_tmp_8_rec$PS)))
                colnames(PS_data_rec) = c("PS_type")
                save(file = file.path(tempdir(), "PS_data_rec.rda"), PS_data_rec)
              }
              if("Lines" %in% colnames(Data_forest_tmp_8_rec)){
                Lines_data_rec = data.frame(sort(unique(Data_forest_tmp_8_rec$Lines)))
                colnames(Lines_data_rec) = c("Lines_type")
                save(file = file.path(tempdir(), "Lines_data_rec.rda"), Lines_data_rec)
              }
              calculation_env <- new.env()
              with(calculation_env, {
                if(input$machine_learning == "Yes"){
                  set.seed(1212)
                  Data_ML = data.table(Data_forest_tmp_8_rec %>%
                                         dplyr::select(-patientid))
                  Data_ML$EP_option = factor(Data_ML$EP_option)

                  Data_ML[, (names(Data_ML)) := lapply(.SD, function(x) if (is.character(x)) as.factor(x) else x)]
                  factor_cols <- names(Data_ML)[sapply(Data_ML, is.factor)]
                  factor_cols = factor_cols[factor_cols != "EP_option"]
                  # if (length(factor_cols) > 0) {
                  #   Data_ML <- one_hot(Data_ML, cols = factor_cols, sparsifyNAs = FALSE, dropCols = TRUE)
                  # }
                  cls_met <- metric_set(roc_auc)
                  Data_cv <- vfold_cv(v=5, Data_ML, strata = EP_option)
                  Data_train = vfold_cv(v=5,
                                        rsample::analysis(Data_cv$splits[[1]]) %>%
                                          dplyr::slice_sample(n = min(nrow(rsample::analysis(Data_cv$splits[[1]])), 20000)),
                                        strata = EP_option)
                  Data_parameter_train = rsample::analysis(Data_train$splits[[1]])
                  Data_parameter_test = rsample::assessment(Data_train$splits[[1]])
                  Data_parameter_cv = Data_parameter_train |>
                    rsample::vfold_cv(v = 5, strata = EP_option)
                  Data_recipe_train <- Data_parameter_train |>
                    recipe(EP_option ~ .) |>
                    step_nzv(all_predictors()) |>
                    step_integer(all_nominal_predictors())
                  Data_recipe <- Data_ML |>
                    recipe(EP_option ~ .) |>
                    step_nzv(all_predictors()) |>
                    step_integer(all_nominal_predictors())
                  rf_param_space <- parameters(
                    mtry(range = c(1, 10)),
                    min_n(range = c(2, 50))
                  )
                  lgb_param_space <- parameters(
                    mtry(range = c(1, 10)),
                    tree_depth(range = c(2, 10)),
                    min_n(range = c(2, 50)),
                    num_leaves(range = c(5, 50))
                  )
                  cv_fit_pred <- function(recipe, spec, df_train, df_test, df_cv = NULL, iter = 500, init_grid_n = 8, param_space = NULL) {
                    if (is.null(df_cv)) {
                      wf <- workflow() |>
                        add_recipe(recipe) |>
                        add_model(spec)
                      params_grid <- NULL
                    } else {
                      cv_wf <- workflow() |>
                        add_recipe(recipe) |>
                        add_model(spec)
                      random_grid <- grid_random(param_space, size = init_grid_n)
                      # 初期グリッド（ランダム or グリッド）
                      initial_grid <- tune::tune_grid(
                        cv_wf,
                        resamples = df_cv,
                        grid = random_grid,
                        metrics = metric_set(roc_auc),
                        control = control_grid(allow_par = DOCKER,parallel_over = "everything",verbose = TRUE,save_pred = TRUE)
                      )

                      # ベイズ最適化
                      params_grid <- tune::tune_bayes(
                        cv_wf,
                        resamples = df_cv,
                        param_info = param_space,
                        initial = initial_grid,
                        iter = iter,
                        metrics = metric_set(roc_auc),
                        control = tune::control_bayes(
                          no_improve = NO_IMPROVE,          # 改善がないと停止
                          parallel_over = "everything",
                          allow_par = DOCKER,
                          verbose = TRUE,
                          verbose_iter = TRUE,
                          save_pred = TRUE
                        )
                      )

                      best_params <- params_grid |> tune::select_best(metric = "roc_auc")

                      wf <- cv_wf |> tune::finalize_workflow(best_params)
                    }

                    wf_fit <- wf |> fit(data = df_train)
                    pred <- wf_fit |> augment(new_data = df_test)

                    return(list(
                      params_grid = params_grid,
                      wf_fit = wf_fit,
                      pred = pred
                    ))
                  }
                  if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "lgb_param_rec.qs"))){
                    lgb_parameter_rec = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "lgb_param_rec.qs"))
                  } else {
                    lgb_spec <-
                      parsnip::boost_tree(mode = "classification") %>%
                      parsnip::set_args(
                        tree_depth = tune(), min_n = tune(), mtry = tune(), trees = 2000, learn_rate = 0.05, lambda_l1 = 0.9) |>
                      set_engine("lightgbm", num_leaves = tune(),
                                 nthread = PARALLEL)
                    lgb_result <-
                      Data_recipe_train |>
                      cv_fit_pred(lgb_spec, Data_parameter_train, Data_parameter_test, Data_parameter_cv, param_space = lgb_param_space)
                    lgb_parameter_rec = (lgb_result$params_grid %>% show_best(metric = "roc_auc"))[1,]
                    if(input$intermediate_file != "No"){
                      QS_SAVE(nthreads = PARALLEL, lgb_parameter_rec, file=file.path(tempdir(), "lgb_param_rec.qs"))
                    }
                  }
                  if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "rf_param_rec.qs"))){
                    rf_parameter_rec = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "rf_param_rec.qs"))
                  } else {
                    rf_spec <-
                      parsnip::rand_forest() |>
                      parsnip::set_args(mtry = tune(), min_n = tune(), trees = 1000) |>
                      parsnip::set_engine(
                        'ranger',
                        num.threads = PARALLEL
                      ) |>
                      parsnip::set_mode('classification')
                    rf_result <-
                      Data_recipe_train |>
                      cv_fit_pred(rf_spec, Data_parameter_train, Data_parameter_test, Data_parameter_cv, param_space = rf_param_space)
                    rf_parameter_rec = (rf_result$params_grid %>% show_best(metric = "roc_auc"))[1,]
                    if(input$intermediate_file != "No"){
                      QS_SAVE(nthreads = PARALLEL, rf_parameter_rec, file=file.path(tempdir(), "rf_param_rec.qs"))
                    }
                  }
                  set.seed(1212)
                  lgb_model <-
                    parsnip::boost_tree(mode = "classification") %>%
                    set_engine("lightgbm", num_leaves = lgb_parameter_rec$num_leaves,
                               importance = TRUE,  # 変数重要度を有効化
                               lambda_l1 = .9,
                               min_n = lgb_parameter_rec$min_n,
                               tree_depth = lgb_parameter_rec$tree_depth,
                               learn_rate = 0.05,
                               trees = 2000,
                               mtry = lgb_parameter_rec$mtry,
                               nthread = PARALLEL)
                  lgb_wflow <-
                    workflow() %>%
                    add_model(lgb_model) %>%
                    add_recipe(Data_recipe)
                  if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "lgb_m2_rec.qs"))){
                    lgb_m2_rec = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "lgb_m2_rec.qs"))
                  } else {
                    lgb_m2_rec = lgb_wflow %>% fit(Data_ML)
                    lgb_m2_rec <- butcher:: butcher(lgb_m2_rec)
                    QS_SAVE(nthreads = PARALLEL, lgb_m2_rec, file = file.path(tempdir(), "lgb_m2_rec.qs"))
                  }
                  rf_model <-
                    parsnip::rand_forest() |>
                    parsnip::set_args(trees = 2000, min_n = rf_parameter_rec$min_n, mtry = rf_parameter_rec$mtry) |>
                    parsnip::set_engine(
                      'ranger', keep.inbag = TRUE, importance = "impurity",
                      num.threads = PARALLEL
                    ) |>
                    parsnip::set_mode('classification')
                  rf_wflow <-
                    workflow() %>%
                    add_model(rf_model) %>%
                    add_recipe(Data_recipe)
                  if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "rf_m2_rec.qs"))){
                    rf_m2_rec = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "rf_m2_rec.qs"))
                  } else {
                    rf_m2_rec = rf_wflow %>% fit(Data_ML)
                    rf_m2_rec <- butcher:: butcher(rf_m2_rec)
                    QS_SAVE(nthreads = PARALLEL, rf_m2_rec, file = file.path(tempdir(), "rf_m2_rec.qs"))
                  }
                  X <- Data_ML %>% select(-EP_option)
                  X <- if (nrow(X) > 10000) {
                    X[sample(nrow(X), 10000), , drop = FALSE]
                  } else {
                    X
                  }
                  pred_wrapper <- function(object, newdata) {
                    predict(object, new_data = newdata, type = "prob") %>% dplyr::pull(2)
                  }
                  set.seed(123)
                  if(input$importance == "SHAP value (heavy analysis)"){
                    if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "shap_values_lgb_rec.qs"))){
                      shap_values = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "shap_values_lgb_rec.qs"))
                    } else {
                      shap_values <- fastshap::explain(parallel = ifelse(nrow(Data_ML) < 10000, TRUE, FALSE),
                                                       # ncores = PARALLEL,
                                                       object = lgb_m2_rec,
                                                       X = X[seq_len(min(nrow(X), 5000)),],
                                                       pred_wrapper = pred_wrapper,
                                                       nsim = 3  # モンテカルロシミュレーション回数（計算精度と時間のバランスで調整）
                      )
                      if(input$intermediate_file != "No"){
                        QS_SAVE(nthreads = PARALLEL, shap_values, file = file.path(tempdir(), "shap_values_lgb_rec.qs"))
                      }
                    }
                    rm(lgb_m2_rec)
                    # 各特徴量のSHAP値の符号（正/負）を判別し、色を付ける
                    shap_values_with_sign <- shap_values
                    shap_values_with_sign[] <- ifelse(shap_values_with_sign >= 0, "Positive", "Negative")
                    # 各特徴量ごとの平均絶対値を計算
                    mean_abs_shap <- colMeans(abs(shap_values))
                    # データフレームに変換
                    importance_df <- data.frame(
                      feature = names(mean_abs_shap),
                      mean_abs_shap = mean_abs_shap,
                      sign = shap_values_with_sign[1,]  # ここでSHAP値の符号を代表として使う
                    )
                    importance_df = importance_df %>%
                      dplyr::arrange(mean_abs_shap)
                    shap_long <- as.data.frame(shap_values) %>%
                      mutate(id = row_number()) %>%   # サンプルIDを追加
                      pivot_longer(
                        cols = -id,
                        names_to = "feature",
                        values_to = "shap_value"
                      )
                    # ② Xの元データもlong形式に変換（行番号を付与）
                    X_long <- X %>%
                      mutate(id = row_number()) %>%
                      mutate(across(where(is.factor),
                                    ~ case_when(
                                      . %in% c("Yes", "Male") ~ 1,
                                      . %in% c("No", "Female") ~ 0,
                                      TRUE ~ as.numeric(as.character(.))
                                    ))) %>%
                      pivot_longer(
                        cols = -id,
                        names_to = "feature",
                        values_to = "orig_value"
                      ) %>%
                      group_by(feature) %>%
                      group_by(feature) %>%
                      mutate(norm_value = case_when(
                        max(orig_value) == min(orig_value) ~ orig_value,  # すべて同じならそのまま
                        TRUE ~ (orig_value - min(orig_value)) / (max(orig_value) - min(orig_value))
                      )) %>%
                      ungroup()
                    # ③ shap_longとX_longをidとfeatureで結合
                    shap_long <- shap_long %>%
                      left_join(X_long, by = c("id", "feature"))
                    shap_long$feature = factor(shap_long$feature, levels = importance_df$feature)
                    importance_df = importance_df[max(1, nrow(importance_df)-29):nrow(importance_df),]
                    shap_long = shap_long %>%
                      filter(feature %in% importance_df$feature)
                    # 棒グラフでプロット（横向き）
                    gSHAP1_lgb_rec <- ggplot(importance_df, aes(x = reorder(feature, mean_abs_shap), y = mean_abs_shap)) +
                      geom_bar(stat = "identity") +
                      coord_flip() +
                      labs(title = "LightGBM, Mean |SHAP value| of Features", x = "Features", y = "Mean |SHAP value|") +
                      scale_fill_manual(values = c("Positive" = "steelblue", "Negative" = "tomato")) +  # 色の指定
                      theme_minimal() +
                      theme(legend.title = element_blank(),  # 凡例タイトルを削除
                            legend.position = "bottom")  # 凡例を下に配置
                    gSHAP2_lgb_rec = ggplot(shap_long, aes(x = shap_value, y = feature, color = norm_value)) +
                      geom_quasirandom(alpha = 0.2, width = 0.2) +
                      scale_color_gradient(low = "blue", high = "red",
                                           limits = c(0, 1),
                                           breaks = c(0, 1),
                                           labels = c("Low/No/Female", "High/Yes/Male")) +
                      theme_minimal() +
                      labs(title = "SHAP Value Distribution", color = "Feature Value")
                    if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "shap_values_rf_rec.qs"))){
                      shap_values = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "shap_values_rf_rec.qs"))
                    } else {
                      shap_values <- fastshap::explain(parallel = ifelse(nrow(Data_ML) < 10000, TRUE, FALSE),
                                                       # ncores = PARALLEL,
                                                       object = rf_m2_rec,
                                                       X = X[seq_len(min(nrow(X), 5000)),],
                                                       pred_wrapper = pred_wrapper,
                                                       nsim = 3  # モンテカルロシミュレーション回数（計算精度と時間のバランスで調整）
                      )
                      if(input$intermediate_file != "No"){
                        QS_SAVE(nthreads = PARALLEL, shap_values, file = file.path(tempdir(), "shap_values_rf_rec.qs"))
                      }
                    }
                    rm(rf_m2_rec)
                    # 各特徴量のSHAP値の符号（正/負）を判別し、色を付ける
                    shap_values_with_sign <- shap_values
                    shap_values_with_sign[] <- ifelse(shap_values_with_sign >= 0, "Positive", "Negative")
                    # 各特徴量ごとの平均絶対値を計算
                    mean_abs_shap <- colMeans(abs(shap_values))
                    # データフレームに変換
                    importance_df <- data.frame(
                      feature = names(mean_abs_shap),
                      mean_abs_shap = mean_abs_shap,
                      sign = shap_values_with_sign[1,]  # ここでSHAP値の符号を代表として使う
                    )
                    importance_df = importance_df %>%
                      dplyr::arrange(mean_abs_shap)
                    shap_long <- as.data.frame(shap_values) %>%
                      mutate(id = row_number()) %>%   # サンプルIDを追加
                      pivot_longer(
                        cols = -id,
                        names_to = "feature",
                        values_to = "shap_value"
                      )
                    # ② Xの元データもlong形式に変換（行番号を付与）
                    X_long <- X %>%
                      mutate(id = row_number()) %>%
                      mutate(across(where(is.factor),
                                    ~ case_when(
                                      . %in% c("Yes", "Male") ~ 1,
                                      . %in% c("No", "Female") ~ 0,
                                      TRUE ~ as.numeric(as.character(.))
                                    ))) %>%
                      pivot_longer(
                        cols = -id,
                        names_to = "feature",
                        values_to = "orig_value"
                      ) %>%
                      group_by(feature) %>%
                      group_by(feature) %>%
                      mutate(norm_value = case_when(
                        max(orig_value) == min(orig_value) ~ orig_value,  # すべて同じならそのまま
                        TRUE ~ (orig_value - min(orig_value)) / (max(orig_value) - min(orig_value))
                      )) %>%
                      ungroup()
                    # ③ shap_longとX_longをidとfeatureで結合
                    shap_long <- shap_long %>%
                      left_join(X_long, by = c("id", "feature"))
                    shap_long$feature = factor(shap_long$feature, levels = importance_df$feature)
                    importance_df = importance_df[max(1, nrow(importance_df)-29):nrow(importance_df),]
                    shap_long = shap_long %>%
                      filter(feature %in% importance_df$feature)
                    # 棒グラフでプロット（横向き）
                    gSHAP1_rf_rec <- ggplot(importance_df, aes(x = reorder(feature, mean_abs_shap), y = mean_abs_shap)) +
                      geom_bar(stat = "identity") +
                      coord_flip() +
                      labs(title = "RandomForest, Mean |SHAP value| of Features", x = "Features", y = "Mean |SHAP value|") +
                      scale_fill_manual(values = c("Positive" = "steelblue", "Negative" = "tomato")) +  # 色の指定
                      theme_minimal() +
                      theme(legend.title = element_blank(),  # 凡例タイトルを削除
                            legend.position = "bottom")  # 凡例を下に配置
                    gSHAP2_rf_rec = ggplot(shap_long, aes(x = shap_value, y = feature, color = norm_value)) +
                      geom_quasirandom(alpha = 0.2, width = 0.2) +
                      scale_color_gradient(low = "blue", high = "red",
                                           limits = c(0, 1),
                                           breaks = c(0, 1),
                                           labels = c("Low/No/Female", "High/Yes/Male")) +
                      theme_minimal() +
                      labs(title = "SHAP Value Distribution", color = "Feature Value")
                  } else {
                    importances <- map(Data_cv$splits, function(split) {
                      lgb_fit <- fit(lgb_wflow, data = analysis(split))
                      lgb_booster <- extract_fit_engine(lgb_fit)
                      imp <- lgb.importance(lgb_booster)
                      imp %>% select(Feature, Gain)  # 必要な列だけ
                    })
                    # 2. importance を平均化（split ごとの dataframe を結合 → group_by → summarise）
                    lgb_vi <- bind_rows(importances) %>%
                      group_by(Feature) %>%
                      summarise(importance = mean(Gain, na.rm = TRUE)) %>%
                      arrange(desc(importance))
                    # 3. 可視化
                    gSHAP1_lgb_rec <- ggplot(lgb_vi[seq_len(min(30,nrow(lgb_vi))),], aes(x = reorder(Feature, importance), y = importance)) +
                      geom_bar(stat = "identity", fill = "steelblue") +
                      coord_flip() +
                      labs(
                        title = "Top 30 Variable Importance from LightGBM (CV Averaged)",
                        x = "Feature",
                        y = "Importance"
                      ) +
                      theme_minimal()
                    gSHAP2_lgb_rec = gg_empty()
                    rf_importances <- map(Data_cv$splits, function(split) {
                      rf_fit <- fit(rf_wflow, data = analysis(split))
                      rf_model_fitted <- extract_fit_engine(rf_fit)
                      # 変数重要度を tibble 形式で取得
                      tibble(
                        Feature = names(rf_model_fitted$variable.importance),
                        Importance = rf_model_fitted$variable.importance
                      )
                    })
                    # 重要度を平均化
                    rf_vi <- bind_rows(rf_importances) %>%
                      group_by(Feature) %>%
                      summarise(importance = mean(Importance, na.rm = TRUE)) %>%
                      arrange(desc(importance))
                    # 3. 可視化
                    gSHAP1_rf_rec <- ggplot(rf_vi[seq_len(min(30,nrow(rf_vi))),], aes(x = reorder(Feature, importance), y = importance)) +
                      geom_bar(stat = "identity", fill = "steelblue") +
                      coord_flip() +
                      labs(
                        title = "Top 30 Variable Importance from Random Forest (CV Averaged)",
                        x = "Feature",
                        y = "Importance"
                      ) +
                      theme_minimal()
                    gSHAP2_rf_rec = gg_empty()
                  }
                  keep_pred <- control_resamples(save_pred = TRUE, save_workflow = TRUE)

                  set.seed(1212)
                  rf_res <- rf_wflow %>% fit_resamples(resamples = Data_cv, metrics = cls_met, control = keep_pred)
                  rf_res_all = rf_res %>%
                    pull(.predictions) %>%
                    bind_rows() %>%
                    dplyr::arrange(.row)
                  ROC_rf_rec <- roc(EP_option ~ .pred_1, data = rf_res_all, ci = TRUE)
                  gROC_rf_rec = ggroc(ROC_rf_rec,
                                      size = 1, #サイズ
                                      legacy.axes = TRUE) +
                    geom_abline(color = "dark grey", size = 0.5) +
                    theme_classic() +
                    labs(
                      title =
                        paste0("Random forest, AUC: ", format_p(ROC_rf_rec$auc[1], digits = 3), " (95%CI:",format_p(ROC_rf_rec$ci[1], digits = 3), "-", format_p(ROC_rf_rec$ci[3], digits = 3), ")"),
                      subtitle = paste0("mtry/min_n=",rf_parameter_rec$mtry,"/",rf_parameter_rec$min_n)
                    )

                  set.seed(1212)
                  lgb_res <- lgb_wflow %>% fit_resamples(resamples = Data_cv, metrics = cls_met, control = keep_pred)
                  lgb_res_all = lgb_res %>%
                    pull(.predictions) %>%
                    bind_rows() %>%
                    dplyr::arrange(.row)
                  ROC_lgb_rec <- roc(EP_option ~ .pred_1, data = lgb_res_all, ci = TRUE)
                  gROC_lgb_rec = ggroc(ROC_lgb_rec,
                                       size = 1, #サイズ
                                       legacy.axes = TRUE) +
                    geom_abline(color = "dark grey", size = 0.5) +
                    theme_classic() +
                    labs(
                      title =
                        paste0("LightGBM, AUC: ", format_p(ROC_lgb_rec$auc[1], digits = 3), " (95%CI:",format_p(ROC_lgb_rec$ci[1], digits = 3), "-", format_p(ROC_lgb_rec$ci[3], digits = 3), ")"),
                      subtitle =   paste0("mtry/min_n/tree_depth/num_leaves=",lgb_parameter_rec$mtry,"/",lgb_parameter_rec$min_n,"/",lgb_parameter_rec$tree_depth,"/",lgb_parameter_rec$num_leaves)
                    )

                  g1_rec = collect_predictions(lgb_res) %>%
                    ggplot(aes(.pred_1)) +
                    geom_histogram(col = "white", bins = 40) +
                    facet_wrap(~ EP_option, ncol = 1) +
                    geom_rug(col = "blue", alpha = 1 / 2) +
                    labs(x = "LightGBM: Probability estimate of treatment recommendation")
                  g2_rec = lgb_res %>% cal_plot_windowed(truth = EP_option, event_level = 'second', estimate = .pred_1, step_size = 0.025) +
                    ggtitle("LightGBM: Calibration curve")
                  set.seed(1212)
                  iso_val <- cal_validate_logistic(lgb_res, metrics = cls_met,
                                                   save_pred = TRUE, times = 25)
                  # collect_metrics(iso_val)
                  g3_rec = collect_predictions(iso_val) %>%
                    filter(.type == "calibrated") %>%
                    cal_plot_windowed(truth = EP_option, event_level = 'second', estimate = .pred_1, step_size = 0.025) +
                    ggtitle("LightGBM: Logistic calibration via GAM")

                  df_cv_pred_rec$lgb  = (iso_val %>%
                                           pull(.predictions_cal) %>%
                                           bind_rows() %>%
                                           dplyr::arrange(.row))$.pred_1
                  g4_rec = collect_predictions(rf_res) %>%
                    ggplot(aes(.pred_1)) +
                    geom_histogram(col = "white", bins = 40) +
                    facet_wrap(~ EP_option, ncol = 1) +
                    geom_rug(col = "blue", alpha = 1 / 2) +
                    labs(x = "Random forest: Probability estimate of treatment recommendation")
                  g5_rec = rf_res %>% cal_plot_windowed(truth = EP_option, event_level = 'second', estimate = .pred_1, step_size = 0.025) +
                    ggtitle("Random forest: Calibration curve")

                  iso_val <- cal_validate_logistic(rf_res, metrics = cls_met,
                                                   save_pred = TRUE, times = 25)
                  collect_metrics(iso_val)
                  g6_rec = collect_predictions(iso_val) %>%
                    filter(.type == "calibrated") %>%
                    cal_plot_windowed(truth = EP_option, event_level = 'second', estimate = .pred_1, step_size = 0.025) +
                    ggtitle("Random forest: Logistic calibration via GAM")
                  df_cv_pred_rec$rf  = (iso_val %>%
                                          pull(.predictions_cal) %>%
                                          bind_rows() %>%
                                          dplyr::arrange(.row))$.pred_1
                  suffix <- "_rec"
                  plot_names <- c(
                    "g1", "g2", "g3", "gROC_lgb", "gSHAP1_lgb", "gSHAP2_lgb",
                    "g4", "g5", "g6", "gROC_rf", "gSHAP1_rf", "gSHAP2_rf"
                  )
                  plot_var_names <- paste0(plot_names, suffix)
                  plots_list <- mget(plot_var_names)
                  # 5. lapply() を使って、OUTPUT_DATA に動的に保存
                  lapply(1:length(plot_names), function(i) {
                    output_key <- paste0("figure_DCA_pre_CGP_Machine_learning_", plot_names[i], suffix)
                    OUTPUT_DATA[[output_key]] <- plots_list[[paste0(plot_names[i], suffix)]]
                  })
                }
                OUTPUT_DATA$table_prediction_df_cv_pred_rec = df_cv_pred_rec
              })
              rm(calculation_env)
              gc()
            }
          }
        }
        incProgress(1 / 13)
        if(length(colnames(Data_forest_tmp_8_GMT)) > 1){
          Data_forest_tmp_8_GMT$patientid = 1:length(Data_forest_tmp_8_GMT$EP_option)
          dca_thresholds = seq(0, 1, 0.01)
          set.seed(1212)
          FLAG = TRUE
          # create a 5-fold cross validation set, 1 repeat which is the base case, change to suit your use case
          if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "glm_param_GMT.qs"))){
            df_prediction_GMT = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "glm_param_GMT.qs"))
          } else {
            cross_validation_samples <- rsample::vfold_cv(Data_forest_tmp_8_GMT, strata = "EP_option", v = 5, repeats = 1)
            df_crossval_predictions <- run_crossval(cross_validation_samples, formula_treat, Penal, Toler)
            if (all(class(df_crossval_predictions) == "try-error")) {
              set.seed(12122)
              cross_validation_samples <- rsample::vfold_cv(Data_forest_tmp_8_GMT, strata = "EP_option", v = 5, repeats = 1)
              df_crossval_predictions <- run_crossval(cross_validation_samples, formula_treat, Penal, Toler)
              if (all(class(df_crossval_predictions) == "try-error")) {
                set.seed(12222)
                cross_validation_samples <- rsample::vfold_cv(Data_forest_tmp_8_GMT, strata = "EP_option", v = 5, repeats = 1)
                df_crossval_predictions <- run_crossval(cross_validation_samples, formula_treat, Penal, Toler)
                if (all(class(df_crossval_predictions) == "try-error")) {
                  FLAG = FALSE
                }
              }
            }
            incProgress(1 / 13)
            if(FLAG){
              df_prediction_id = c(rsample::assessment(df_crossval_predictions$splits[[1]])$patientid,
                                   rsample::assessment(df_crossval_predictions$splits[[2]])$patientid,
                                   rsample::assessment(df_crossval_predictions$splits[[3]])$patientid,
                                   rsample::assessment(df_crossval_predictions$splits[[4]])$patientid,
                                   rsample::assessment(df_crossval_predictions$splits[[5]])$patientid#,
                                   # rsample::assessment(df_crossval_predictions$splits[[6]])$patientid,
                                   # rsample::assessment(df_crossval_predictions$splits[[7]])$patientid,
                                   # rsample::assessment(df_crossval_predictions$splits[[8]])$patientid,
                                   # rsample::assessment(df_crossval_predictions$splits[[9]])$patientid,
                                   # rsample::assessment(df_crossval_predictions$splits[[10]])$patientid
              )
              df_prediction_score = c(predict(df_crossval_predictions$glm_analysis[[1]], rsample::assessment(df_crossval_predictions$splits[[1]]),type = "fitted"),
                                      predict(df_crossval_predictions$glm_analysis[[2]], rsample::assessment(df_crossval_predictions$splits[[2]]),type = "fitted"),
                                      predict(df_crossval_predictions$glm_analysis[[3]], rsample::assessment(df_crossval_predictions$splits[[3]]),type = "fitted"),
                                      predict(df_crossval_predictions$glm_analysis[[4]], rsample::assessment(df_crossval_predictions$splits[[4]]),type = "fitted"),
                                      predict(df_crossval_predictions$glm_analysis[[5]], rsample::assessment(df_crossval_predictions$splits[[5]]),type = "fitted")#,
                                      # predict(df_crossval_predictions$glm_analysis[[6]], rsample::assessment(df_crossval_predictions$splits[[6]]),type = "fitted"),
                                      # predict(df_crossval_predictions$glm_analysis[[7]], rsample::assessment(df_crossval_predictions$splits[[7]]),type = "fitted"),
                                      # predict(df_crossval_predictions$glm_analysis[[8]], rsample::assessment(df_crossval_predictions$splits[[8]]),type = "fitted"),
                                      # predict(df_crossval_predictions$glm_analysis[[9]], rsample::assessment(df_crossval_predictions$splits[[9]]),type = "fitted"),
                                      # predict(df_crossval_predictions$glm_analysis[[10]], rsample::assessment(df_crossval_predictions$splits[[10]]),type = "fitted")
              )
              rm(df_crossval_predictions)

              df_prediction_GMT = data.frame(df_prediction_id, df_prediction_score)
              colnames(df_prediction_GMT) = c("patientid", ".fitted")
              if(input$intermediate_file != "No"){
                QS_SAVE(nthreads = PARALLEL, df_prediction_GMT, file=file.path(tempdir(), "glm_param_GMT.qs"))
              }

              df_cv_pred_GMT <-
                Data_forest_tmp_8_GMT %>%
                dplyr::left_join(
                  df_prediction_GMT,
                  by = 'patientid'
                )
              if("PS" %in% colnames(Data_forest_tmp_8_GMT)){
                PS_data_GMT = data.frame(sort(unique(Data_forest_tmp_8_GMT$PS)))
                colnames(PS_data_GMT) = c("PS_type")
                save(file = file.path(tempdir(), "PS_data_GMT.rda"), PS_data_GMT)
              }
              if("Lines" %in% colnames(Data_forest_tmp_8_GMT)){
                Lines_data_GMT = data.frame(sort(unique(Data_forest_tmp_8_GMT$Lines)))
                colnames(Lines_data_GMT) = c("Lines_type")
                save(file = file.path(tempdir(), "Lines_data_GMT.rda"), Lines_data_GMT)
              }
              calculation_env <- new.env()
              with(calculation_env, {
                if(input$machine_learning == "Yes"){
                  set.seed(1212)
                  Data_ML = data.table(Data_forest_tmp_8_GMT %>%
                                         dplyr::select(-patientid))
                  Data_ML$EP_option = factor(Data_ML$EP_option)

                  Data_ML[, (names(Data_ML)) := lapply(.SD, function(x) if (is.character(x)) as.factor(x) else x)]
                  factor_cols <- names(Data_ML)[sapply(Data_ML, is.factor)]
                  factor_cols = factor_cols[factor_cols != "EP_option"]
                  # if (length(factor_cols) > 0) {
                  #   Data_ML <- one_hot(Data_ML, cols = factor_cols, sparsifyNAs = FALSE, dropCols = TRUE)
                  # }
                  cls_met <- metric_set(roc_auc)
                  Data_cv <- vfold_cv(v=5, Data_ML, strata = EP_option)
                  Data_train = vfold_cv(v=5,
                                        rsample::analysis(Data_cv$splits[[1]]) %>%
                                          dplyr::slice_sample(n = min(nrow(rsample::analysis(Data_cv$splits[[1]])), 20000)),
                                        strata = EP_option)
                  Data_parameter_train = rsample::analysis(Data_train$splits[[1]])
                  Data_parameter_test = rsample::assessment(Data_train$splits[[1]])
                  Data_parameter_cv = Data_parameter_train |>
                    rsample::vfold_cv(v = 5, strata = EP_option)
                  Data_recipe_train <- Data_parameter_train |>
                    recipe(EP_option ~ .) |>
                    step_nzv(all_predictors()) |>
                    step_integer(all_nominal_predictors())
                  Data_recipe <- Data_ML |>
                    recipe(EP_option ~ .) |>
                    step_nzv(all_predictors()) |>
                    step_integer(all_nominal_predictors())
                  rf_param_space <- parameters(
                    mtry(range = c(1, 10)),
                    min_n(range = c(2, 50))
                  )
                  lgb_param_space <- parameters(
                    mtry(range = c(1, 10)),
                    tree_depth(range = c(2, 10)),
                    min_n(range = c(2, 50)),
                    num_leaves(range = c(5, 50))
                  )
                  cv_fit_pred <- function(recipe, spec, df_train, df_test, df_cv = NULL, iter = 500, init_grid_n = 8, param_space = NULL) {
                    if (is.null(df_cv)) {
                      wf <- workflow() |>
                        add_recipe(recipe) |>
                        add_model(spec)
                      params_grid <- NULL
                    } else {
                      cv_wf <- workflow() |>
                        add_recipe(recipe) |>
                        add_model(spec)
                      random_grid <- grid_random(param_space, size = init_grid_n)
                      # 初期グリッド（ランダム or グリッド）
                      initial_grid <- tune::tune_grid(
                        cv_wf,
                        resamples = df_cv,
                        grid = random_grid,
                        metrics = metric_set(roc_auc),
                        control = control_grid(allow_par = DOCKER, parallel_over = "everything", verbose = TRUE, save_pred = TRUE)
                      )

                      # ベイズ最適化
                      params_grid <- tune::tune_bayes(
                        cv_wf,
                        resamples = df_cv,
                        param_info = param_space,
                        initial = initial_grid,
                        iter = iter,
                        metrics = metric_set(roc_auc),
                        control = tune::control_bayes(
                          no_improve = NO_IMPROVE,          # 改善がないと停止
                          parallel_over = "everything",
                          allow_par = DOCKER,
                          verbose = TRUE,
                          verbose_iter = TRUE,
                          save_pred = TRUE
                        )
                      )

                      best_params <- params_grid |> tune::select_best(metric = "roc_auc")

                      wf <- cv_wf |> tune::finalize_workflow(best_params)
                    }

                    wf_fit <- wf |> fit(data = df_train)
                    pred <- wf_fit |> augment(new_data = df_test)

                    return(list(
                      params_grid = params_grid,
                      wf_fit = wf_fit,
                      pred = pred
                    ))
                  }
                  if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "lgb_param_GMT.qs"))){
                    lgb_parameter_GMT = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "lgb_param_GMT.qs"))
                  } else {
                    lgb_spec <-
                      parsnip::boost_tree(mode = "classification") %>%
                      parsnip::set_args(
                        tree_depth = tune(), min_n = tune(), mtry = tune(), trees = 2000, learn_rate = 0.05, lambda_l1 = 0.9) |>
                      set_engine("lightgbm", num_leaves = tune(),
                                 nthread = PARALLEL)
                    lgb_result <-
                      Data_recipe_train |>
                      cv_fit_pred(lgb_spec, Data_parameter_train, Data_parameter_test, Data_parameter_cv, param_space = lgb_param_space)
                    lgb_parameter_GMT = (lgb_result$params_grid %>% show_best(metric = "roc_auc"))[1,]
                    if(input$intermediate_file != "No"){
                      QS_SAVE(nthreads = PARALLEL, lgb_parameter_GMT, file=file.path(tempdir(), "lgb_param_GMT.qs"))
                    }
                  }
                  if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "rf_param_GMT.qs"))){
                    rf_parameter_GMT = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "rf_param_GMT.qs"))
                  } else {
                    rf_spec <-
                      parsnip::rand_forest() |>
                      parsnip::set_args(mtry = tune(), min_n = tune(), trees = 1000) |>
                      parsnip::set_engine(
                        'ranger',
                        num.threads = PARALLEL
                      ) |>
                      parsnip::set_mode('classification')
                    rf_result <-
                      Data_recipe_train |>
                      cv_fit_pred(rf_spec, Data_parameter_train, Data_parameter_test, Data_parameter_cv, param_space = rf_param_space)
                    rf_parameter_GMT = (rf_result$params_grid %>% show_best(metric = "roc_auc"))[1,]
                    if(input$intermediate_file != "No"){
                      QS_SAVE(nthreads = PARALLEL, rf_parameter_GMT, file=file.path(tempdir(), "rf_param_GMT.qs"))
                    }
                  }
                  set.seed(1212)
                  lgb_model <-
                    parsnip::boost_tree(mode = "classification") %>%
                    set_engine("lightgbm", num_leaves = lgb_parameter_GMT$num_leaves,
                               importance = TRUE,  # 変数重要度を有効化
                               lambda_l1 = .9,
                               min_n = lgb_parameter_GMT$min_n,
                               tree_depth = lgb_parameter_GMT$tree_depth,
                               learn_rate = 0.05,
                               trees = 2000,
                               mtry = lgb_parameter_GMT$mtry,
                               nthread = PARALLEL)
                  lgb_wflow <-
                    workflow() %>%
                    add_model(lgb_model) %>%
                    add_recipe(Data_recipe)
                  if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "lgb_m2_GMT.qs"))){
                    lgb_m2_GMT = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "lgb_m2_GMT.qs"))
                  } else {
                    lgb_m2_GMT = lgb_wflow %>% fit(Data_ML)
                    lgb_m2_GMT <- butcher:: butcher(lgb_m2_GMT)
                    QS_SAVE(nthreads = PARALLEL, lgb_m2_GMT, file = file.path(tempdir(), "lgb_m2_GMT.qs"))
                  }
                  rf_model <-
                    parsnip::rand_forest() |>
                    parsnip::set_args(trees = 2000, min_n = rf_parameter_GMT$min_n, mtry = rf_parameter_GMT$mtry) |>
                    parsnip::set_engine(
                      'ranger', keep.inbag = TRUE, importance = "impurity",
                      num.threads = PARALLEL
                    ) |>
                    parsnip::set_mode('classification')
                  rf_wflow <-
                    workflow() %>%
                    add_model(rf_model) %>%
                    add_recipe(Data_recipe)
                  if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "rf_m2_GMT.qs"))){
                    rf_m2_GMT = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "rf_m2_GMT.qs"))
                  } else {
                    rf_m2_GMT = rf_wflow %>% fit(Data_ML)
                    rf_m2_GMT <- butcher:: butcher(rf_m2_GMT)
                    QS_SAVE(nthreads = PARALLEL, rf_m2_GMT, file = file.path(tempdir(), "rf_m2_GMT.qs"))
                  }
                  X <- Data_ML %>% select(-EP_option)
                  X <- if (nrow(X) > 10000) {
                    X[sample(nrow(X), 10000), , drop = FALSE]
                  } else {
                    X
                  }
                  pred_wrapper <- function(object, newdata) {
                    predict(object, new_data = newdata, type = "prob") %>% dplyr::pull(2)
                  }
                  set.seed(123)
                  if(input$importance == "SHAP value (heavy analysis)"){
                    if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "shap_values_lgb_GMT.qs"))){
                      shap_values = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "shap_values_lgb_GMT.qs"))
                    } else {
                      shap_values <- fastshap::explain(parallel = ifelse(nrow(Data_ML) < 10000, TRUE, FALSE),
                                                       # ncores = PARALLEL,
                                                       object = lgb_m2_GMT,
                                                       X = X[seq_len(min(nrow(X), 5000)),],
                                                       pred_wrapper = pred_wrapper,
                                                       nsim = 3  # モンテカルロシミュレーション回数（計算精度と時間のバランスで調整）
                      )
                      if(input$intermediate_file != "No"){
                        QS_SAVE(nthreads = PARALLEL, shap_values, file = file.path(tempdir(), "shap_values_lgb_GMT.qs"))
                      }
                    }
                    rm(lgb_m2_GMT)
                    # 各特徴量のSHAP値の符号（正/負）を判別し、色を付ける
                    shap_values_with_sign <- shap_values
                    shap_values_with_sign[] <- ifelse(shap_values_with_sign >= 0, "Positive", "Negative")
                    # 各特徴量ごとの平均絶対値を計算
                    mean_abs_shap <- colMeans(abs(shap_values))
                    # データフレームに変換
                    importance_df <- data.frame(
                      feature = names(mean_abs_shap),
                      mean_abs_shap = mean_abs_shap,
                      sign = shap_values_with_sign[1,]  # ここでSHAP値の符号を代表として使う
                    )
                    importance_df = importance_df %>%
                      dplyr::arrange(mean_abs_shap)
                    shap_long <- as.data.frame(shap_values) %>%
                      mutate(id = row_number()) %>%   # サンプルIDを追加
                      pivot_longer(
                        cols = -id,
                        names_to = "feature",
                        values_to = "shap_value"
                      )
                    # ② Xの元データもlong形式に変換（行番号を付与）
                    X_long <- X %>%
                      mutate(id = row_number()) %>%
                      mutate(across(where(is.factor),
                                    ~ case_when(
                                      . %in% c("Yes", "Male") ~ 1,
                                      . %in% c("No", "Female") ~ 0,
                                      TRUE ~ as.numeric(as.character(.))
                                    ))) %>%
                      pivot_longer(
                        cols = -id,
                        names_to = "feature",
                        values_to = "orig_value"
                      ) %>%
                      group_by(feature) %>%
                      group_by(feature) %>%
                      mutate(norm_value = case_when(
                        max(orig_value) == min(orig_value) ~ orig_value,  # すべて同じならそのまま
                        TRUE ~ (orig_value - min(orig_value)) / (max(orig_value) - min(orig_value))
                      )) %>%
                      ungroup()
                    # ③ shap_longとX_longをidとfeatureで結合
                    shap_long <- shap_long %>%
                      left_join(X_long, by = c("id", "feature"))
                    shap_long$feature = factor(shap_long$feature, levels = importance_df$feature)
                    importance_df = importance_df[max(1, nrow(importance_df)-29):nrow(importance_df),]
                    shap_long = shap_long %>%
                      filter(feature %in% importance_df$feature)
                    # 棒グラフでプロット（横向き）
                    gSHAP1_lgb_GMT <- ggplot(importance_df, aes(x = reorder(feature, mean_abs_shap), y = mean_abs_shap)) +
                      geom_bar(stat = "identity") +
                      coord_flip() +
                      labs(title = "LightGBM, Mean |SHAP value| of Features", x = "Features", y = "Mean |SHAP value|") +
                      scale_fill_manual(values = c("Positive" = "steelblue", "Negative" = "tomato")) +  # 色の指定
                      theme_minimal() +
                      theme(legend.title = element_blank(),  # 凡例タイトルを削除
                            legend.position = "bottom")  # 凡例を下に配置
                    gSHAP2_lgb_GMT = ggplot(shap_long, aes(x = shap_value, y = feature, color = norm_value)) +
                      geom_quasirandom(alpha = 0.2, width = 0.2) +
                      scale_color_gradient(low = "blue", high = "red",
                                           limits = c(0, 1),
                                           breaks = c(0, 1),
                                           labels = c("Low/No/Female", "High/Yes/Male")) +
                      theme_minimal() +
                      labs(title = "SHAP Value Distribution", color = "Feature Value")
                    if(input$new_analysis =="No, use the previous dataset" & input$intermediate_file != "No" & file.exists(file.path(tempdir(), "shap_values_rf_GMT.qs"))){
                      shap_values = QS_READ(nthreads = PARALLEL, file=file.path(tempdir(), "shap_values_rf_GMT.qs"))
                    } else {
                      shap_values <- fastshap::explain(parallel = ifelse(nrow(Data_ML) < 10000, TRUE, FALSE),
                                                       # ncores = PARALLEL,
                                                       object = rf_m2_GMT,
                                                       X = X[seq_len(min(nrow(X), 5000)),],
                                                       pred_wrapper = pred_wrapper,
                                                       nsim = 3  # モンテカルロシミュレーション回数（計算精度と時間のバランスで調整）
                      )
                      if(input$intermediate_file != "No"){
                        QS_SAVE(nthreads = PARALLEL, shap_values, file = file.path(tempdir(), "shap_values_rf_GMT.qs"))
                      }
                    }
                    rm(rf_m2_GMT)
                    # 各特徴量のSHAP値の符号（正/負）を判別し、色を付ける
                    shap_values_with_sign <- shap_values
                    shap_values_with_sign[] <- ifelse(shap_values_with_sign >= 0, "Positive", "Negative")
                    # 各特徴量ごとの平均絶対値を計算
                    mean_abs_shap <- colMeans(abs(shap_values))
                    # データフレームに変換
                    importance_df <- data.frame(
                      feature = names(mean_abs_shap),
                      mean_abs_shap = mean_abs_shap,
                      sign = shap_values_with_sign[1,]  # ここでSHAP値の符号を代表として使う
                    )
                    importance_df = importance_df %>%
                      dplyr::arrange(mean_abs_shap)
                    shap_long <- as.data.frame(shap_values) %>%
                      mutate(id = row_number()) %>%   # サンプルIDを追加
                      pivot_longer(
                        cols = -id,
                        names_to = "feature",
                        values_to = "shap_value"
                      )
                    # ② Xの元データもlong形式に変換（行番号を付与）
                    X_long <- X %>%
                      mutate(id = row_number()) %>%
                      mutate(across(where(is.factor),
                                    ~ case_when(
                                      . %in% c("Yes", "Male") ~ 1,
                                      . %in% c("No", "Female") ~ 0,
                                      TRUE ~ as.numeric(as.character(.))
                                    ))) %>%
                      pivot_longer(
                        cols = -id,
                        names_to = "feature",
                        values_to = "orig_value"
                      ) %>%
                      group_by(feature) %>%
                      group_by(feature) %>%
                      mutate(norm_value = case_when(
                        max(orig_value) == min(orig_value) ~ orig_value,  # すべて同じならそのまま
                        TRUE ~ (orig_value - min(orig_value)) / (max(orig_value) - min(orig_value))
                      )) %>%
                      ungroup()
                    # ③ shap_longとX_longをidとfeatureで結合
                    shap_long <- shap_long %>%
                      left_join(X_long, by = c("id", "feature"))
                    shap_long$feature = factor(shap_long$feature, levels = importance_df$feature)
                    importance_df = importance_df[max(1, nrow(importance_df)-29):nrow(importance_df),]
                    shap_long = shap_long %>%
                      filter(feature %in% importance_df$feature)
                    # 棒グラフでプロット（横向き）
                    gSHAP1_rf_GMT <- ggplot(importance_df, aes(x = reorder(feature, mean_abs_shap), y = mean_abs_shap)) +
                      geom_bar(stat = "identity") +
                      coord_flip() +
                      labs(title = "RandomForest, Mean |SHAP value| of Features", x = "Features", y = "Mean |SHAP value|") +
                      scale_fill_manual(values = c("Positive" = "steelblue", "Negative" = "tomato")) +  # 色の指定
                      theme_minimal() +
                      theme(legend.title = element_blank(),  # 凡例タイトルを削除
                            legend.position = "bottom")  # 凡例を下に配置
                    gSHAP2_rf_GMT = ggplot(shap_long, aes(x = shap_value, y = feature, color = norm_value)) +
                      geom_quasirandom(alpha = 0.2, width = 0.2) +
                      scale_color_gradient(low = "blue", high = "red",
                                           limits = c(0, 1),
                                           breaks = c(0, 1),
                                           labels = c("Low/No/Female", "High/Yes/Male")) +
                      theme_minimal() +
                      labs(title = "SHAP Value Distribution", color = "Feature Value")
                  } else {
                    importances <- map(Data_cv$splits, function(split) {
                      lgb_fit <- fit(lgb_wflow, data = analysis(split))
                      lgb_booster <- extract_fit_engine(lgb_fit)
                      imp <- lgb.importance(lgb_booster)
                      imp %>% select(Feature, Gain)  # 必要な列だけ
                    })
                    # 2. importance を平均化（split ごとの dataframe を結合 → group_by → summarise）
                    lgb_vi <- bind_rows(importances) %>%
                      group_by(Feature) %>%
                      summarise(importance = mean(Gain, na.rm = TRUE)) %>%
                      arrange(desc(importance))
                    # 3. 可視化
                    gSHAP1_lgb_GMT <- ggplot(lgb_vi[seq_len(min(30,nrow(lgb_vi))),], aes(x = reorder(Feature, importance), y = importance)) +
                      geom_bar(stat = "identity", fill = "steelblue") +
                      coord_flip() +
                      labs(
                        title = "Top 30 Variable Importance from LightGBM (CV Averaged)",
                        x = "Feature",
                        y = "Importance"
                      ) +
                      theme_minimal()
                    gSHAP2_lgb_GMT = gg_empty()
                    rf_importances <- map(Data_cv$splits, function(split) {
                      rf_fit <- fit(rf_wflow, data = analysis(split))
                      rf_model_fitted <- extract_fit_engine(rf_fit)
                      # 変数重要度を tibble 形式で取得
                      tibble(
                        Feature = names(rf_model_fitted$variable.importance),
                        Importance = rf_model_fitted$variable.importance
                      )
                    })
                    # 重要度を平均化
                    rf_vi <- bind_rows(rf_importances) %>%
                      group_by(Feature) %>%
                      summarise(importance = mean(Importance, na.rm = TRUE)) %>%
                      arrange(desc(importance))
                    # 3. 可視化
                    gSHAP1_rf_GMT <- ggplot(rf_vi[seq_len(min(30,nrow(rf_vi))),], aes(x = reorder(Feature, importance), y = importance)) +
                      geom_bar(stat = "identity", fill = "steelblue") +
                      coord_flip() +
                      labs(
                        title = "Top 30 Variable Importance from Random Forest (CV Averaged)",
                        x = "Feature",
                        y = "Importance"
                      ) +
                      theme_minimal()
                    gSHAP2_rf_GMT = gg_empty()
                  }
                  keep_pred <- control_resamples(save_pred = TRUE, save_workflow = TRUE)

                  set.seed(1212)
                  rf_res <- rf_wflow %>% fit_resamples(resamples = Data_cv, metrics = cls_met, control = keep_pred)
                  rf_res_all = rf_res %>%
                    pull(.predictions) %>%
                    bind_rows() %>%
                    dplyr::arrange(.row)
                  # df_cv_pred_GMT$rf  = rf_res_all$.pred_1
                  ROC_rf_GMT <- roc(EP_option ~ .pred_1, data = rf_res_all, ci = TRUE)
                  gROC_rf_GMT = ggroc(ROC_rf_GMT,
                                      size = 1, #サイズ
                                      legacy.axes = TRUE) +
                    geom_abline(color = "dark grey", size = 0.5) +
                    theme_classic() +
                    labs(
                      title =
                        paste0("Random forest, AUC: ", format_p(ROC_rf_GMT$auc[1], digits = 3), " (95%CI:",format_p(ROC_rf_GMT$ci[1], digits = 3), "-", format_p(ROC_rf_GMT$ci[3], digits = 3), ")"),
                      subtitle = paste0("mtry/min_n=",rf_parameter_GMT$mtry,"/",rf_parameter_GMT$min_n)
                    )

                  set.seed(1212)
                  lgb_res <- lgb_wflow %>% fit_resamples(resamples = Data_cv, metrics = cls_met, control = keep_pred)
                  lgb_res_all = lgb_res %>%
                    pull(.predictions) %>%
                    bind_rows() %>%
                    dplyr::arrange(.row)
                  # df_cv_pred_rec$lgb  = lgb_res_all$.pred_1
                  ROC_lgb_GMT <- roc(EP_option ~ .pred_1, data = lgb_res_all, ci = TRUE)
                  gROC_lgb_GMT = ggroc(ROC_lgb_GMT,
                                       size = 1, #サイズ
                                       legacy.axes = TRUE) +
                    geom_abline(color = "dark grey", size = 0.5) +
                    theme_classic() +
                    labs(
                      title =
                        paste0("LightGBM, AUC: ", format_p(ROC_lgb_GMT$auc[1], digits = 3), " (95%CI:",format_p(ROC_lgb_GMT$ci[1], digits = 3), "-", format_p(ROC_lgb_GMT$ci[3], digits = 3), ")"),
                      subtitle = paste0("mtry/min_n/tree_depth/num_leaves=",lgb_parameter_GMT$mtry,"/",lgb_parameter_GMT$min_n,"/",lgb_parameter_GMT$tree_depth,"/",lgb_parameter_GMT$num_leaves)
                    )

                  g1_GMT = collect_predictions(lgb_res) %>%
                    ggplot(aes(.pred_1)) +
                    geom_histogram(col = "white", bins = 40) +
                    facet_wrap(~ EP_option, ncol = 1) +
                    geom_rug(col = "blue", alpha = 1 / 2) +
                    labs(x = paste("LightGBM: Probability estimate of evidence level", paste(input$evidence_level, collapse = "/")))
                  g2_GMT = lgb_res %>% cal_plot_windowed(truth = EP_option, event_level = 'second', estimate = .pred_1, step_size = 0.025) +
                    ggtitle("LightGBM: Calibration curve")
                  set.seed(1212)
                  iso_val <- cal_validate_logistic(lgb_res, metrics = cls_met,
                                                   save_pred = TRUE, times = 25)
                  # collect_metrics(iso_val)
                  g3_GMT = collect_predictions(iso_val) %>%
                    filter(.type == "calibrated") %>%
                    cal_plot_windowed(truth = EP_option, event_level = 'second', estimate = .pred_1, step_size = 0.025) +
                    ggtitle("LightGBM: Logistic calibration via GAM")

                  df_cv_pred_GMT$lgb  = (iso_val %>%
                                           pull(.predictions_cal) %>%
                                           bind_rows() %>%
                                           dplyr::arrange(.row))$.pred_1
                  g4_GMT = collect_predictions(rf_res) %>%
                    ggplot(aes(.pred_1)) +
                    geom_histogram(col = "white", bins = 40) +
                    facet_wrap(~ EP_option, ncol = 1) +
                    geom_rug(col = "blue", alpha = 1 / 2) +
                    labs(x = paste("Random forest: Probability estimate of evidence level", paste(input$evidence_level, collapse = "/")))
                  g5_GMT = rf_res %>% cal_plot_windowed(truth = EP_option, event_level = 'second', estimate = .pred_1, step_size = 0.025) +
                    ggtitle("Random forest: Calibration curve")

                  iso_val <- cal_validate_logistic(rf_res, metrics = cls_met,
                                                   save_pred = TRUE, times = 25)
                  collect_metrics(iso_val)
                  g6_GMT = collect_predictions(iso_val) %>%
                    filter(.type == "calibrated") %>%
                    cal_plot_windowed(truth = EP_option, event_level = 'second', estimate = .pred_1, step_size = 0.025) +
                    ggtitle("Random forest: Logistic calibration via GAM")
                  df_cv_pred_GMT$rf  = (iso_val %>%
                                          pull(.predictions_cal) %>%
                                          bind_rows() %>%
                                          dplyr::arrange(.row))$.pred_1
                  suffix <- "_GMT"
                  plot_names <- c(
                    "g1", "g2", "g3", "gROC_lgb", "gSHAP1_lgb", "gSHAP2_lgb",
                    "g4", "g5", "g6", "gROC_rf", "gSHAP1_rf", "gSHAP2_rf"
                  )
                  plot_var_names <- paste0(plot_names, suffix)
                  plots_list <- mget(plot_var_names)
                  # 5. lapply() を使って、OUTPUT_DATA に動的に保存
                  lapply(1:length(plot_names), function(i) {
                    output_key <- paste0("figure_DCA_pre_CGP_Machine_learning_", plot_names[i], suffix)
                    OUTPUT_DATA[[output_key]] <- plots_list[[paste0(plot_names[i], suffix)]]
                  })
                }
                OUTPUT_DATA$table_prediction_df_cv_pred_GMT = df_cv_pred_GMT
              })
              rm(calculation_env)
              gc()
            }
          }
        }
      }
      incProgress(1 / 13)
    })
  })
  rm(analysis_env)
  gc()
}

# ============================================================
# Fine-Gray nomogram output
# ============================================================

output$figure_CGP_fg_nomogram <- shiny::renderPlot({

  nom <- OUTPUT_DATA$CGP_fg_nomogram

  shiny::req(nom)

  shiny::validate(
    shiny::need(
      !inherits(nom, "error"),
      if (inherits(nom, "error")) {
        conditionMessage(nom)
      } else {
        ""
      }
    )
  )

  plot_fg_nomogram(nom)

}, res = 110)


# ============================================================
# Fine-Gray calibration plot
# ============================================================

output$figure_CGP_fg_calibration <-
  shiny::renderPlot({

    perf <- OUTPUT_DATA$CGP_fg_performance

    shiny::req(perf)

    riskRegression::plotCalibration(

      x = perf$score,

      models = "Fine-Gray",

      times = 365.25,

      method = "nne",

      cens.method = "local",

      xlim = c(0, 0.5),
      ylim = c(0, 0.5),

      xlab = "Predicted 12-month probability",

      ylab = "Observed 12-month CIF",

      legend = FALSE
    )

    graphics::title(
      main = "Fine-Gray: 5-fold cross-validation"
    )

  }, res = 110)


# ============================================================
# Fine-Gray time-dependent ROC
# ============================================================

output$figure_CGP_fg_ROC <-
  shiny::renderPlot({

    perf <- OUTPUT_DATA$CGP_fg_performance

    shiny::req(perf)

    riskRegression::plotROC(

      x = perf$score,

      models = "Fine-Gray",

      times = 365.25
    )

    graphics::title(
      main = "12-month time-dependent ROC"
    )

  }, res = 110)

# Comparison ROC

output$figure_CGP_cr_comparison_ROC <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_comparison

    shiny::req(z)

    shiny::validate(
      shiny::need(
        !inherits(z, "error"),
        "Model comparison unavailable."
      )
    )

    riskRegression::plotROC(
      x = z$score,
      models = c(
        "Fine-Gray",
        "CR-RandomForest"
      ),
      times = 365.25
    )

  }, res = 110)


# Comparison calibration

output$figure_CGP_cr_comparison_calibration <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_comparison

    shiny::req(z)

    shiny::validate(
      shiny::need(
        !inherits(z, "error"),
        "Model comparison unavailable."
      )
    )

    riskRegression::plotCalibration(
      x = z$score,
      models = c(
        "Fine-Gray",
        "CR-RandomForest"
      ),
      times = 365.25,
      method = "nne",
      cens.method = "local",
      xlab = "Predicted probability",
      ylab = "Observed CIF"
    )

  }, res = 110)


# ============================================================
# Competing risks decision curve
# ============================================================

output$figure_CGP_cr_DCA <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_dca

    shiny::req(z)

    z$table %>%

      ggplot2::ggplot(
        ggplot2::aes(
          x = threshold,
          y = net_benefit,
          color = label
        )
      ) +

      ggplot2::geom_line(
        linewidth = 0.8,
        na.rm = TRUE
      ) +

      ggplot2::scale_x_continuous(
        labels = scales::percent_format(
          accuracy = 1
        )
      ) +

      ggplot2::scale_y_continuous(
        labels = scales::percent_format(
          accuracy = 1
        )
      ) +

      ggplot2::coord_cartesian(
        xlim = c(0, 0.40),
        ylim = c(-0.02, NA)
      ) +

      ggplot2::labs(
        x = "Threshold probability",
        y = "Net benefit",
        color = NULL,
        title = "12-month decision curve analysis"
      ) +

      ggplot2::theme_bw() +

      ggplot2::theme(
        legend.position = "bottom"
      )

  }, res = 110)


# ============================================================
# Testing efficiency versus missed treatment opportunities
# ============================================================

output$figure_CGP_cr_tradeoff <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_tradeoff

    shiny::req(z)

    z %>%

      dplyr::select(
        Model,
        Threshold,
        Tests_avoided,
        Missed_rate
      ) %>%

      tidyr::pivot_longer(
        cols = c(
          Tests_avoided,
          Missed_rate
        ),
        names_to = "Metric",
        values_to = "Proportion"
      ) %>%

      dplyr::mutate(
        Metric = dplyr::recode(
          Metric,
          Tests_avoided = "Tests avoided",
          Missed_rate = "Positive cases missed"
        )
      ) %>%

      ggplot2::ggplot(
        ggplot2::aes(
          x = Threshold,
          y = Proportion,
          color = Metric
        )
      ) +

      ggplot2::geom_line(
        linewidth = 0.8,
        na.rm = TRUE
      ) +

      ggplot2::facet_wrap(
        ~ Model
      ) +

      ggplot2::scale_x_continuous(
        labels = scales::percent_format(
          accuracy = 1
        )
      ) +

      ggplot2::scale_y_continuous(
        labels = scales::percent_format(
          accuracy = 1
        )
      ) +

      ggplot2::labs(
        x = "Threshold probability",
        y = "Proportion",
        color = NULL
      ) +

      ggplot2::theme_bw() +

      ggplot2::theme(
        legend.position = "bottom"
      )

  }, res = 110)


# ============================================================
# Tests avoided versus sensitivity
# ============================================================

output$figure_CGP_cr_sensitivity <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_tradeoff

    shiny::req(z)

    ggplot2::ggplot(
      z,
      ggplot2::aes(
        x = Tests_avoided,
        y = Sensitivity,
        color = Model
      )
    ) +

      ggplot2::geom_path(
        linewidth = 0.8,
        na.rm = TRUE
      ) +

      ggplot2::geom_abline(
        intercept = 1,
        slope = -1,
        linetype = 2,
        color = "gray60"
      ) +

      ggplot2::geom_hline(
        yintercept = c(
          0.90, 0.95, 0.99
        ),
        linetype = 3,
        color = "gray60"
      ) +

      ggplot2::scale_x_continuous(
        labels = scales::percent_format(
          accuracy = 1
        )
      ) +

      ggplot2::scale_y_continuous(
        labels = scales::percent_format(
          accuracy = 1
        )
      ) +

      ggplot2::coord_cartesian(
        xlim = c(0, 1),
        ylim = c(0, 1)
      ) +

      ggplot2::labs(
        x = "Proportion of CGP tests avoided",
        y = "Sensitivity",
        color = NULL
      ) +

      ggplot2::theme_bw() +

      ggplot2::theme(
        legend.position = "bottom"
      )

  }, res = 110)


# ============================================================
# Cost savings versus life-years lost
# ============================================================

output$figure_CGP_cr_health_tradeoff <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_health_economics

    shiny::req(z)

    ggplot2::ggplot(
      z,
      ggplot2::aes(
        x = Annual_LY_lost,
        y = Annual_total_cost_saved / 1e6,
        color = Model
      )
    ) +

      ggplot2::geom_path(
        linewidth = 0.8,
        na.rm = TRUE
      ) +

      ggplot2::geom_abline(
        intercept = 0,
        slope = 50000 / 1e6,
        linetype = 2,
        color = "gray50"
      ) +

      ggplot2::labs(
        x = "Annual life-years lost",
        y = "Annual cost savings (million USD)",
        color = NULL,
        title = paste(
          "Economic savings versus",
          "survival benefit lost"
        )
      ) +

      ggplot2::theme_bw() +

      ggplot2::theme(
        legend.position = "bottom"
      )

  }, res = 110)


# ============================================================
# Incremental NMB across WTP thresholds
# ============================================================

output$figure_CGP_cr_health_NMB <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_wtp_analysis

    shiny::req(z)

    z %>%
      dplyr::filter(
        Model == "FineGray"
      ) %>%

      ggplot2::ggplot(
        ggplot2::aes(
          x = WTP,
          y = Annual_health_NMB_vs_all / 1e6,
          color = Scenario
        )
      ) +

      ggplot2::geom_line(
        linewidth = 0.8
      ) +

      ggplot2::geom_hline(
        yintercept = 0,
        linetype = 2
      ) +

      ggplot2::scale_x_continuous(
        labels = scales::label_dollar()
      ) +

      ggplot2::labs(
        x = "Willingness to pay (USD per LY gained)",
        y = "Incremental NMB vs test all (million USD)",
        color = NULL
      ) +

      ggplot2::theme_bw() +

      ggplot2::theme(
        legend.position = "bottom"
      )

  }, res = 110)


# ============================================================
# Net health benefit across WTP thresholds
# ============================================================

output$figure_CGP_cr_health_NHB <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_wtp_analysis

    shiny::req(z)

    z %>%
      dplyr::filter(
        Model == "FineGray"
      ) %>%

      ggplot2::ggplot(
        ggplot2::aes(
          x = WTP,
          y = Annual_NHB_vs_all,
          color = Scenario
        )
      ) +

      ggplot2::geom_line(
        linewidth = 0.8
      ) +

      ggplot2::geom_hline(
        yintercept = 0,
        linetype = 2
      ) +

      ggplot2::scale_x_continuous(
        labels = scales::label_dollar()
      ) +

      ggplot2::labs(
        x = "Willingness to pay (USD per LY gained)",
        y = "Incremental net health benefit (LY)",
        color = NULL
      ) +

      ggplot2::theme_bw() +

      ggplot2::theme(
        legend.position = "bottom"
      )

  }, res = 110)


# ============================================================
# Compare absolute incremental NMB of testing strategies
# ============================================================

output$figure_CGP_cr_strategy_NMB <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_wtp_analysis

    shiny::req(z)

    # Fine-Gray scenarios
    selective <- z %>%
      dplyr::filter(
        Model == "FineGray"
      ) %>%
      dplyr::transmute(
        WTP,
        Strategy = Scenario,
        NMB = Annual_health_NMB_selective
      )

    # Universal testing
    all_testing <- z %>%
      dplyr::distinct(
        WTP,
        Annual_health_NMB_all
      ) %>%
      dplyr::transmute(
        WTP,
        Strategy = "Test all",
        NMB = Annual_health_NMB_all
      )

    # No testing
    no_testing <- z %>%
      dplyr::distinct(WTP) %>%
      dplyr::mutate(
        Strategy = "Test none",
        NMB = 0
      )

    plot_data <- dplyr::bind_rows(
      selective,
      all_testing,
      no_testing
    )

    ggplot2::ggplot(
      plot_data,
      ggplot2::aes(
        x = WTP,
        y = NMB / 1e6,
        color = Strategy
      )
    ) +

      ggplot2::geom_line(
        linewidth = 0.9
      ) +

      ggplot2::scale_x_continuous(
        labels = scales::label_dollar()
      ) +

      ggplot2::labs(
        x = "Willingness to pay (USD per LY)",
        y = "Annual NMB (million USD)",
        color = NULL,
        title = "Comparison of CGP testing strategies"
      ) +

      ggplot2::theme_bw() +

      ggplot2::theme(
        legend.position = "bottom"
      )

  }, res = 110)


# ============================================================
# Cost-effectiveness acceptability curve
# ============================================================

output$figure_CGP_cr_CEAC <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_ceac

    shiny::req(z)

    ggplot2::ggplot(

      z,

      ggplot2::aes(
        x = WTP,
        y = Probability_optimal,
        color = Strategy
      )
    ) +

      ggplot2::geom_line(
        linewidth = 0.8
      ) +

      ggplot2::scale_x_continuous(
        labels = scales::label_dollar()
      ) +

      ggplot2::scale_y_continuous(
        labels = scales::label_percent(),
        limits = c(0, 1)
      ) +

      ggplot2::labs(
        x = "Willingness to pay (USD per LY)",
        y = "Probability of being cost-effective",
        color = NULL,
        title = "Cost-effectiveness acceptability curves"
      ) +

      ggplot2::theme_bw() +

      ggplot2::theme(
        legend.position = "bottom"
      ) +

      ggplot2::guides(
        color = ggplot2::guide_legend(
          ncol = 2
        )
      )

  }, res = 110)


# ============================================================
# Probabilistic cost-effectiveness plane
# ============================================================

output$figure_CGP_cr_CEplane <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_psa

    shiny::req(z)

    # Fine-Gray strategies only
    k <- which(
      grepl(
        "^FineGray:",
        colnames(z$cost_saved)
      )
    )

    # Limit plotted points for readability
    idx <- unique(
      round(
        seq(
          1,
          z$n_sim,
          length.out = min(
            2000,
            z$n_sim
          )
        )
      )
    )

    plot_data <- dplyr::bind_rows(

      lapply(k, function(j) {

        data.frame(

          Strategy = sub(
            "^FineGray: ",
            "",
            colnames(z$cost_saved)[j]
          ),

          LY_lost =
            z$ly_lost[idx, j],

          Cost_saved =
            z$cost_saved[idx, j] / 1e6
        )
      })
    )

    ggplot2::ggplot(

      plot_data,

      ggplot2::aes(
        x = LY_lost,
        y = Cost_saved,
        color = Strategy
      )
    ) +

      ggplot2::geom_point(
        alpha = 0.12,
        size = 0.8
      ) +

      ggplot2::geom_abline(
        intercept = 0,
        slope = z$wtp / 1e6,
        linetype = 2
      ) +

      ggplot2::geom_hline(
        yintercept = 0,
        color = "gray70"
      ) +

      ggplot2::geom_vline(
        xintercept = 0,
        color = "gray70"
      ) +

      ggplot2::facet_wrap(
        ~ Strategy,
        scales = "free",
        ncol = 2
      ) +

      ggplot2::labs(
        x = "Annual life-years lost",
        y = "Annual cost savings (million USD)"
      ) +

      ggplot2::theme_bw() +

      ggplot2::theme(
        legend.position = "none"
      )

  }, res = 110)


# ============================================================
# Incremental NMB with uncertainty intervals
# ============================================================

output$figure_CGP_cr_PSA_NMB <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_psa

    shiny::req(z)

    plot_data <- z$summary %>%

      dplyr::filter(
        Metric == "Incremental NMB vs all"
      )

    ggplot2::ggplot(

      plot_data,

      ggplot2::aes(
        x = reorder(
          Strategy,
          Mean
        ),
        y = Mean / 1e6
      )
    ) +

      ggplot2::geom_hline(
        yintercept = 0,
        linetype = 2
      ) +

      ggplot2::geom_errorbar(
        ggplot2::aes(
          ymin = Lower / 1e6,
          ymax = Upper / 1e6
        ),
        width = 0.2
      ) +

      ggplot2::geom_point(
        size = 2.5
      ) +

      ggplot2::coord_flip() +

      ggplot2::labs(
        x = NULL,

        y = paste0(
          "Incremental NMB (million USD), ",
          "WTP = $",
          format(
            z$wtp,
            big.mark = ","
          ),
          "/LY"
        )
      ) +

      ggplot2::theme_bw()

  }, res = 110)

# データを切り替える reactive
selected_df <- reactive({
  req(input$nomogram_type_4)
  if (input$nomogram_type_4 == "EP_option") {
    req(OUTPUT_DATA$table_prediction_df_cv_pred_rec)
    return(OUTPUT_DATA$table_prediction_df_cv_pred_rec)
  } else if (input$nomogram_type_4 == "_GMT") {
    req(OUTPUT_DATA$table_prediction_df_cv_pred_GMT)
    return(OUTPUT_DATA$table_prediction_df_cv_pred_GMT)
  } else {
    req(OUTPUT_DATA$table_prediction_df_cv_pred)
    return(OUTPUT_DATA$table_prediction_df_cv_pred)
  }
})

output$table_prediction <- DT::renderDataTable(server = FALSE,{
  req(selected_df())
  create_datatable_with_confirm(selected_df())
})

output$figure_DCA_pre_CGP_Machine_learning = renderPlot({
  req(input$nomogram_type_4, input$machine_learning)
  req(input$machine_learning == "Yes")
  suffix <- if (input$nomogram_type_4 == "EP_option") {
    "_rec"
  } else if (input$nomogram_type_4 == "_GMT") {
    "_GMT"
  } else {
    "" # "EP_treat" の場合
  }
  plot_names <- c(
    "g1", "g2", "g3", "gROC_lgb", "gSHAP1_lgb", "gSHAP2_lgb",
    "g4", "g5", "g6", "gROC_rf", "gSHAP1_rf", "gSHAP2_rf"
  )
  full_plot_names <- paste0("figure_DCA_pre_CGP_Machine_learning_", plot_names, suffix)
  plot_list <- lapply(full_plot_names, function(name) {
    OUTPUT_DATA[[name]]
  })
  req(all(!sapply(plot_list, is.null)))
  do.call(grid.arrange, c(plot_list, nrow = 4, ncol = 3))
})

output$figure_DCA_pre_CGP_1 = renderPlot({
  # 必要な入力が揃っているか確認
  req(input$nomogram_type_3, input$machine_learning)
  # 1. nomogram_type_3 に応じて data, formula, xlim を動的に設定
  if (input$nomogram_type_3 == "EP_treat") {
    req(OUTPUT_DATA$table_prediction_df_cv_pred)
    data_to_use <- OUTPUT_DATA$table_prediction_df_cv_pred
    formula_target <- EP_treat ~ .fitted
    xlim_value <- c(0, 0.25)
    dca_thresholds = seq(0, 0.25, 0.01)
  } else if (input$nomogram_type_3 == "EP_option") {
    req(OUTPUT_DATA$table_prediction_df_cv_pred_rec)
    data_to_use <- OUTPUT_DATA$table_prediction_df_cv_pred_rec
    formula_target <- EP_option ~ .fitted
    xlim_value <- c(0, 1)
    dca_thresholds = seq(0, 1, 0.01)
  } else if (input$nomogram_type_3 == "_GMT") {
    req(OUTPUT_DATA$table_prediction_df_cv_pred_GMT)
    data_to_use <- OUTPUT_DATA$table_prediction_df_cv_pred_GMT
    formula_target <- EP_option ~ .fitted
    xlim_value <- c(0, 1)
    dca_thresholds = seq(0, 1, 0.01)
  }
  if (input$machine_learning == "Yes") {
    formula_full <- update(formula_target, . ~ . + rf + lgb)
    labels_list <- list(
      .fitted = "5-fold cross-validated logistic regression model",
      rf = "5-fold cross-validated random forest model",
      lgb = "5-fold cross-validated lightGBM model"
    )
  } else {
    formula_full <- formula_target
    labels_list <- list(
      .fitted = "5-fold cross-validated logistic regression model"
    )
  }
  dcurves::dca(
    data = data_to_use,
    formula = formula_full,
    thresholds = dca_thresholds,
    label = labels_list
  )$dca |>
    ggplot(aes(x = threshold, y = net_benefit, color = label)) +
    stat_smooth(method = "loess", se = FALSE, formula = "y ~ x", span = 0.2, fullrange = TRUE) +
    scale_x_continuous(labels = scales::percent_format(accuracy = 1)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    labs(x = "Threshold probability", y = "Net Benefit", color = "") +
    coord_cartesian(xlim = xlim_value, ylim = c(-0.01, NA)) +
    theme_bw()
})

output$figure_DCA_pre_CGP_ROC = renderPlot({
  # 必要な入力が揃っているか確認
  req(input$nomogram_type_4, input$machine_learning)

  # 1. nomogram_type_4 に応じてデータ、目的変数、タイトルを動的に設定
  if (input$nomogram_type_4 == "EP_treat") {
    req(OUTPUT_DATA$table_prediction_df_cv_pred)
    df_to_use <- OUTPUT_DATA$table_prediction_df_cv_pred
    target_var <- "EP_treat"
    x_label_nomogram <- "Logistic regression: Probability estimate of treatment reach"
    roc_title_base <- "ROC curves for treatment reach"
  } else if (input$nomogram_type_4 == "EP_option") {
    req(OUTPUT_DATA$table_prediction_df_cv_pred_rec)
    df_to_use <- OUTPUT_DATA$table_prediction_df_cv_pred_rec
    target_var <- "EP_option"
    x_label_nomogram <- "Logistic regression: Probability estimate of treatment recommendation"
    roc_title_base <- "ROC curves for treatment recommendation"
  } else if (input$nomogram_type_4 == "_GMT") {
    req(OUTPUT_DATA$table_prediction_df_cv_pred_GMT)
    df_to_use <- OUTPUT_DATA$table_prediction_df_cv_pred_GMT
    target_var <- "EP_option"
    x_label_nomogram <- paste("Logistic regression: Probability estimate of evidence level", paste(input$evidence_level, collapse = "/"))
    roc_title_base <- paste("ROC curves for evidence level", paste(input$evidence_level, collapse = "/"))
  }
  gNomogram <- df_to_use %>%
    ggplot(aes(.fitted)) +
    theme_classic() +
    geom_histogram(col = "white", bins = 40) +
    facet_wrap(as.formula(paste0("~", target_var)), ncol = 1) +
    geom_rug(col = "blue", alpha = 1 / 2) +
    labs(x = x_label_nomogram)
  ROC_base <- roc(as.formula(paste0(target_var, " ~ .fitted")), data = df_to_use, ci = TRUE)
  gROC2 <- ggroc(ROC_base, size = 1, legacy.axes = TRUE) +
    geom_abline(color = "dark grey", size = 0.5) +
    theme_classic() +
    labs(
      title = paste0("Logistic regression, AUC: ", format_p(ROC_base$auc[1], digits = 3),
                     " (95%CI:", format_p(ROC_base$ci[1], digits = 3), "-", format_p(ROC_base$ci[3], digits = 3), ")")
    )
  if (input$machine_learning == "Yes") {
    formula_full <- as.formula(paste0(target_var, " ~ .fitted + lgb + rf"))
    labels_list <- c(.fitted = "Logistic regression", lgb = "Light GBM", rf = "Random forest")
  } else {
    formula_full <- as.formula(paste0(target_var, " ~ .fitted"))
    labels_list <- c(.fitted = "Logistic regression")
  }
  ROC_full <- roc(formula_full, data = df_to_use, ci = TRUE)
  gROC3 <- ggroc(ROC_full, size = 1, legacy.axes = TRUE) +
    geom_abline(color = "dark grey", size = 0.5) +
    theme_classic() +
    scale_color_hue(name = "Prediction methods", labels = labels_list) +
    labs(title = roc_title_base)
  grid.arrange(gNomogram, gROC2, gROC3, nrow = 3)
})

output$table_DCA_pre_CGP_2 = render_gt({
  req(input$nomogram_type_3, input$machine_learning)
  if (input$nomogram_type_3 == "EP_treat") {
    req(OUTPUT_DATA$table_prediction_df_cv_pred)
    data_to_use <- OUTPUT_DATA$table_prediction_df_cv_pred
    formula_target <- EP_treat ~ .fitted
    dca_thresholds = seq(0, 0.25, 0.01)
  } else if (input$nomogram_type_3 == "EP_option") {
    req(OUTPUT_DATA$table_prediction_df_cv_pred_rec)
    data_to_use <- OUTPUT_DATA$table_prediction_df_cv_pred_rec
    formula_target <- EP_option ~ .fitted
    dca_thresholds = seq(0, 1, 0.01)
  } else if (input$nomogram_type_3 == "_GMT") {
    req(OUTPUT_DATA$table_prediction_df_cv_pred_GMT)
    data_to_use <- OUTPUT_DATA$table_prediction_df_cv_pred_GMT
    formula_target <- EP_option ~ .fitted
    dca_thresholds = seq(0, 1, 0.01)
  }
  if (input$machine_learning == "Yes") {
    formula_full <- update(formula_target, . ~ . + rf + lgb)
    labels_list <- list(
      .fitted = "5-fold cross-validated logistic regression model",
      rf = "5-fold cross-validated random forest model",
      lgb = "5-fold cross-validated lightGBM model"
    )
  } else {
    formula_full <- formula_target
    labels_list <- list(
      .fitted = "5-fold cross-validated logistic regression model"
    )
  }
  dcurves::dca(
    data = data_to_use,
    formula = formula_full,
    thresholds = dca_thresholds,
    label = labels_list
  ) %>%
    net_intervention_avoided() %>%
    as_tibble() %>%
    gt::gt() %>%
    gt::fmt_percent(columns = threshold, decimals = 0) %>%
    gt::fmt(columns = net_benefit, fns = function(x) style_sigfig(x, digits = 3)) %>%
    gt::cols_label(
      label = "Strategy",
      threshold = "Decision Threshold",
      net_benefit = "Net Benefit"
    ) %>%
    gt::cols_align("left", columns = label)
})

output$histology_nomogram_pre_CGP = renderText({
  # 必要な入力が揃っているか確認
  req(input$nomogram_type)

  # nomogram_type に応じて動的にノモグラムオブジェクトを選択
  if (input$nomogram_type == "EP_treat") {
    req(length(colnames(OUTPUT_DATA$table_prediction_Data_forest_tmp_8)) > 1)
    req(length(OUTPUT_DATA$table_prediction_final_mv_regxlevels) != 0)
    req(length(colnames(OUTPUT_DATA$table_prediction_Data_forest_tmp_treat)) > 1)
    nomogram_obj <- OUTPUT_DATA$table_prediction_log_nomogram
  } else if (input$nomogram_type == "EP_option") {
    req(length(colnames(OUTPUT_DATA$table_prediction_Data_forest_tmp_8_rec)) > 1)
    req(length(OUTPUT_DATA$table_prediction_final_mv_regxlevels_rec) != 0)
    req(length(colnames(OUTPUT_DATA$table_prediction_Data_forest_tmp_treat_rec)) > 1)
    nomogram_obj <- OUTPUT_DATA$table_prediction_log_nomogram_rec
  } else if (input$nomogram_type == "_GMT") {
    req(length(colnames(OUTPUT_DATA$table_prediction_Data_forest_tmp_8_GMT)) > 1)
    req(length(OUTPUT_DATA$table_prediction_final_mv_regxlevels_GMT) != 0)
    req(length(colnames(OUTPUT_DATA$table_prediction_Data_forest_tmp_treat_GMT)) > 1)
    nomogram_obj <- OUTPUT_DATA$table_prediction_log_nomogram_GMT
  } else if (input$nomogram_type == "post") {
    req(OUTPUT_DATA$table_prediction_tmp_post_log_nomogram)
    nomogram_obj <- OUTPUT_DATA$table_prediction_tmp_post_log_nomogram
  } else {
    # どの条件にも当てはまらない場合は空の文字列を返す
    return("")
  }

  # ノモグラムオブジェクトの Histology 部分が存在するか確認
  shiny::validate(
    shiny::need(!is.null(nomogram_obj$Histology$points), "No Histology point data")
  )

  # 共通のテキスト生成ロジック
  paste0("Histology and points\n",
         paste(paste(nomogram_obj$Histology$Histology,
                     format_p(nomogram_obj$Histology$points, digits = 0),
                     sep = "\t"),
               collapse = "\n"))
})

output$figure_nomogram_treat_pre_CGP <- renderPlot({
  req(input$nomogram_type)
  if (input$nomogram_type == "post") {
    handle_post_analysis()
  } else if (input$nomogram_type %in% c("EP_treat", "EP_option", "_GMT")) {
    config <- get_nomogram_config(input$nomogram_type)

    if (is_data_valid(config$data, config$data_treat, config$xlevels)) {
      par(mfcol = c(2, 1))
      plot_calibration(config)
      plot(config$nomogram)
    } else {
      gg_empty()
    }
  } else {
    gg_empty()
  }
})

# ファイルの読み込みまたは計算のヘルパー関数
load_or_compute <- function(file_path, compute_func) {
  if (input$new_analysis == "No, use the previous dataset" &&
      input$intermediate_file != "No" &&
      file.exists(file_path)) {
    return(QS_READ(nthreads = PARALLEL, file = file_path))
  } else {
    result <- try(compute_func(), silent = FALSE)
    if (class(result) == "try-error") {
      result <- try(compute_func(), silent = FALSE)
      if (class(result) == "try-error") {
        return(NULL)
      }
    }
    if (input$intermediate_file != "No") {
      QS_SAVE(nthreads = PARALLEL, result, file = file_path)
    }
    return(result)
  }
}

# データが有効かチェックする関数
is_data_valid <- function(data, data_treat, xlevels) {
  return(!is.null(data) &&
           !is.null(data_treat) &&
           !is.null(xlevels) &&
           length(colnames(data)) > 1 &&
           length(xlevels) != 0 &&
           length(colnames(data_treat)) > 1)
}

# post解析用の特別な処理
handle_post_analysis <- function() {
  if (is.null(OUTPUT_DATA$table_prediction_Data_forest_tmp_6) ||
      length(colnames(OUTPUT_DATA$table_prediction_Data_forest_tmp_6)) <= 1) {
    return(gg_empty())
  }

  # データ前処理
  Data_forest_tmp_6 <- data.frame(lapply(OUTPUT_DATA$table_prediction_Data_forest_tmp_6, as.factor))
  if ("Histology" %in% colnames(Data_forest_tmp_6)) {
    Data_forest_tmp_6$Histology <- relevel(
      Data_forest_tmp_6$Histology,
      ref = names(sort(table(Data_forest_tmp_6$Histology), decreasing = TRUE))[[1]]
    )
  }
  Data_forest_tmp_6 <- Data_forest_tmp_6[, colnames(Data_forest_tmp_6) != "Lines"]

  # モデル構築
  final_mv_regxlevels <- (prepare_data(
    as.numeric(as.character(Data_forest_tmp_6$EP_treat)),
    as.matrix(data.frame(lapply(Data_forest_tmp_6[, setdiff(names(Data_forest_tmp_6), "EP_treat")],
                                function(x) as.numeric(as.factor(x))))),
    type = "logistic"
  ) %>% stepwise(aic))$model

  if (length(final_mv_regxlevels) == 0) {
    return(gg_empty())
  }

  # モデル学習と検証
  Data_forest_tmp_treat <- Data_forest_tmp_6 %>% dplyr::select(c("EP_treat", final_mv_regxlevels))
  dd <- datadist(Data_forest_tmp_treat)
  options(datadist = dd)

  # モデルの読み込みまたは作成
  model_file <- file.path(tempdir(), "m2_post.qs")
  if (input$new_analysis == "No, use the previous dataset" &&
      input$intermediate_file != "No" &&
      file.exists(model_file)) {
    m2 <- QS_READ(nthreads = PARALLEL, file = model_file)
  } else {
    m2 <- lrm(as.formula(paste0("EP_treat ~ ", paste(colnames(Data_forest_tmp_treat)[colnames(Data_forest_tmp_treat) != "EP_treat"], collapse = "+"))),
              data = Data_forest_tmp_treat, x = TRUE, y = TRUE, penalty = Penal)
    if (input$intermediate_file != "No") {
      QS_SAVE(nthreads = PARALLEL, m2, file = model_file)
    }
  }

  BootNo = BootNoSet(Data_forest_tmp_treat)

  # バリデーションとキャリブレーション
  val <- load_or_compute(file.path(tempdir(), "val_post.qs"), function() rms::validate(m2, B = BootNo))
  cal <- load_or_compute(file.path(tempdir(), "cal_post.qs"), function() rms::calibrate(m2, B = BootNo))

  log_nomogram <- nomogram(m2, fun = plogis, lp = FALSE, funlabel = "Matched therapy")
  options(datadist = NULL)

  # プロット
  par(mfcol = c(2, 1))
  plot(cal, lwd = 2, lty = 1,
       cex.lab = 1.2, cex.axis = 1, cex.main = 1.2, cex.sub = 0.6,
       xlim = c(0, 1), ylim = c(0, 1),
       xlab = "Nomogram-Predicted Probability of recommended treatment receive",
       ylab = "Actual recommended treatment receive (proportion)",
       legend = FALSE)

  stats_text <- paste0(
    "Matched therapy receiving ratio, only patients with CTx recommendation, post CGP information", "\n",
    "Model likelihood ratio test P-value: ", format_p(m2$stats["P"][[1]], digits = 3), '\n',
    BootNo, "-time-bootstrapped-Brier score: ", format_p(val[9, 5], digits = 3), '\n',
    BootNo, "-time-bootstrapped-Nagelkerke R2 = ", format_p(val[2, 5], digits = 3), '\n',
    BootNo, "-time-bootstrapped-concordance index = ", format_p(((val[1, 5] + 1) / 2), digits = 3), "\n",
    "Intercept = ", format_p(val[3, 5], digits = 3), "\n",
    "Slope = ", format_p(val[4, 5], digits = 3)
  )

  text(x = 0.4, y = 0.0, adj = c(0, 0), stats_text)
  abline(0, 1, lty = 3, lwd = 2, col = "#224444")
  legend(x = 0.8, y = 0.2, legend = c("Apparent", "Bias-corrected", "Ideal"),
         lty = c(3, 1, 2), bty = "n")
  plot(log_nomogram)

  # 結果をグローバル変数に保存
  OUTPUT_DATA$table_prediction_tmp_post_log_nomogram = log_nomogram
}

# 標準的なキャリブレーションプロットを描画する関数
plot_calibration <- function(config) {
  plot(config$cal, lwd = 2, lty = 1,
       cex.lab = 1.2, cex.axis = 1, cex.main = 1.2, cex.sub = 0.6,
       xlim = c(0, 1), ylim = c(0, 1),
       xlab = config$xlabel,
       ylab = config$ylabel,
       legend = FALSE)

  abline(0, 1, lty = 3, lwd = 2, col = "#224444")

  # 統計情報テキスト
  stats_text <- paste0(
    config$title, "\n",
    "Model likelihood ratio test P-value: ", format_p(config$pvalue, digits = 3), '\n',
    OUTPUT_DATA$table_prediction_BootNo, "-time-bootstrapped-Brier score: ", format_p(config$val[[1]], digits = 3), '\n',
    OUTPUT_DATA$table_prediction_BootNo, "-time-bootstrapped-Nagelkerke R2 = ", format_p(config$val[[2]], digits = 3), '\n',
    OUTPUT_DATA$table_prediction_BootNo, "-time-bootstrapped-concordance index = ", format_p(((config$val[[3]] + 1) / 2), digits = 3), "\n",
    "Intercept = ", format_p(config$val[[4]], digits = 3), "\n",
    "Slope = ", format_p(config$val[[5]], digits = 3)
  )

  text(x = 0.4, y = 0.0, adj = c(0, 0), stats_text)
  legend(x = 0.8, y = 0.2, legend = c("Apparent", "Bias-corrected", "Ideal"),
         lty = c(3, 1, 2), bty = "n")
}

# 共通パラメータを定義する関数
get_nomogram_config <- function(type) {
  configs <- list(
    EP_treat = list(
      data = OUTPUT_DATA$table_prediction_Data_forest_tmp_8,
      data_treat = OUTPUT_DATA$table_prediction_Data_forest_tmp_treat,
      xlevels = OUTPUT_DATA$table_prediction_final_mv_regxlevels,
      cal = OUTPUT_DATA$table_prediction_cal,
      nomogram = OUTPUT_DATA$table_prediction_log_nomogram,
      pvalue = OUTPUT_DATA$table_prediction_m2_pvalue,
      val = list(OUTPUT_DATA$table_prediction_m2_val_1,
                 OUTPUT_DATA$table_prediction_m2_val_2,
                 OUTPUT_DATA$table_prediction_m2_val_3,
                 OUTPUT_DATA$table_prediction_m2_val_4,
                 OUTPUT_DATA$table_prediction_m2_val_5),
      xlabel = "Nomogram-Predicted Probability of recommended treatment receive",
      ylabel = "Actual recommended treatment receive (proportion)",
      title = "Matched therapy receiving ratio, pre CGP information (other than mutation)"
    ),
    EP_option = list(
      data = OUTPUT_DATA$table_prediction_Data_forest_tmp_8_rec,
      data_treat = OUTPUT_DATA$table_prediction_Data_forest_tmp_treat_rec,
      xlevels = OUTPUT_DATA$table_prediction_final_mv_regxlevels_rec,
      cal = OUTPUT_DATA$table_prediction_cal_rec,
      nomogram = OUTPUT_DATA$table_prediction_log_nomogram_rec,
      pvalue = OUTPUT_DATA$table_prediction_m2_rec_pvalue,
      val = list(OUTPUT_DATA$table_prediction_m2_rec_val_1,
                 OUTPUT_DATA$table_prediction_m2_rec_val_2,
                 OUTPUT_DATA$table_prediction_m2_rec_val_3,
                 OUTPUT_DATA$table_prediction_m2_rec_val_4,
                 OUTPUT_DATA$table_prediction_m2_rec_val_5),
      xlabel = "Nomogram-Predicted Probability of treatment recommendation",
      ylabel = "Actual treatment recommendation (proportion)",
      title = "Matched therapy recommendation ratio, pre CGP information (other than mutation)"
    ),
    `_GMT` = list(
      data = OUTPUT_DATA$table_prediction_Data_forest_tmp_8_GMT,
      data_treat = OUTPUT_DATA$table_prediction_Data_forest_tmp_treat_GMT,
      xlevels = OUTPUT_DATA$table_prediction_final_mv_regxlevels_GMT,
      cal = OUTPUT_DATA$table_prediction_cal_GMT,
      nomogram = OUTPUT_DATA$table_prediction_log_nomogram_GMT,
      pvalue = OUTPUT_DATA$table_prediction_m2_GMT_pvalue,
      val = list(OUTPUT_DATA$table_prediction_m2_GMT_val_1,
                 OUTPUT_DATA$table_prediction_m2_GMT_val_2,
                 OUTPUT_DATA$table_prediction_m2_GMT_val_3,
                 OUTPUT_DATA$table_prediction_m2_GMT_val_4,
                 OUTPUT_DATA$table_prediction_m2_GMT_val_5),
      xlabel = paste("Nomogram-Predicted Probability of Evidence level", paste(input$evidence_level, collapse = "/")),
      ylabel = paste("Actual evidence level", paste(input$evidence_level, collapse = "/"), "(proportion)"),
      title = "Matched therapy recommendation ratio, pre CGP information (other than mutation)"
    )
  )
  return(configs[[type]])
}

output$figure_survival_CGP_7 <- render_gt({
  # nomogram_type_2 に応じて、必要なデータと変数を動的に設定
  req(input$nomogram_type_2)

  params <- switch(input$nomogram_type_2,
                   "EP_treat" = list(
                     data_uni = OUTPUT_DATA$table_prediction_Data_forest_tmp_7__univariant,
                     data_mv = OUTPUT_DATA$table_prediction_Data_forest_tmp_7,
                     outcome_var = "EP_treat",
                     file_uni = file.path(tempdir(), "m2_uni.qs"),
                     file_mv = file.path(tempdir(), "m2.qs"),
                     caption_base = "Factors that led patients to receive the recommended treatment"
                   ),
                   "EP_option" = list(
                     data_uni = OUTPUT_DATA$table_prediction_Data_forest_tmp_7__univariant_rec,
                     data_mv = OUTPUT_DATA$table_prediction_Data_forest_tmp_7_rec,
                     outcome_var = "EP_option",
                     file_uni = file.path(tempdir(), "m2_rec_uni.qs"),
                     file_mv = file.path(tempdir(), "m2_rec.qs"),
                     caption_base = "Factors that recommended treatment"
                   ),
                   "_GMT" = list(
                     data_uni = OUTPUT_DATA$table_prediction_Data_forest_tmp_7__univariant_GMT,
                     data_mv = OUTPUT_DATA$table_prediction_Data_forest_tmp_7_GMT,
                     outcome_var = "EP_option",
                     file_uni = file.path(tempdir(), "m2_GMT_uni.qs"),
                     file_mv = file.path(tempdir(), "m2_GMT.qs"),
                     caption_base = paste0("Factors for genome-matched therapy (Evidence level ",
                                           paste(input$evidence_level, collapse = "/"),
                                           ")")
                   ),
                   "post" = list(
                     data_uni = OUTPUT_DATA$table_prediction_Data_forest_tmp_6_univariant,
                     data_mv = OUTPUT_DATA$table_prediction_Data_forest_tmp_6,
                     outcome_var = "EP_treat",
                     file_uni = file.path(tempdir(), "m2_post_uni.qs"),
                     file_mv = file.path(tempdir(), "m2_post.qs"),
                     caption_base = "Factors that led patients with recommended treatment to receive the recommended treatment"
                   )
  )

  # データフレームの列数が1より大きいことを確認
  req(length(colnames(params$data_uni)) > 1)

  withProgress(message = sample(nietzsche)[1], {

    # 共通のデータ前処理
    # 全ての列を因子型に変換
    params$data_uni <- data.frame(lapply(params$data_uni, as.factor))
    params$data_mv <- data.frame(lapply(params$data_mv, as.factor))

    # Histology列が存在する場合、リファレンスレベルを設定
    if ("Histology" %in% colnames(params$data_mv)) {
      ref_level <- names(sort(table(params$data_mv$Histology), decreasing = TRUE))[[1]]
      params$data_mv$Histology <- relevel(params$data_mv$Histology, ref = ref_level)
    }
    if ("Histology" %in% colnames(params$data_uni)) {
      ref_level_uni <- names(sort(table(params$data_uni$Histology), decreasing = TRUE))[[1]]
      params$data_uni$Histology <- relevel(params$data_uni$Histology, ref = ref_level_uni)
    }

    # 列名のエイリアスを定義
    rename_cols <- function(df, input) {
      colnames_tmp <- colnames(df)
      colnames_tmp[colnames_tmp == "Age"] <- paste0("Age ~", input$mid_age, "/", input$mid_age + 1, "~")
      colnames_tmp[colnames_tmp == "Lymph_met"] <- "Lymphatic metastasis"
      colnames_tmp[colnames_tmp == "Liver_met"] <- "Liver metastasis"
      colnames_tmp[colnames_tmp == "Lung_met"] <- "Lung metastasis"
      colnames_tmp[colnames_tmp == "Bone_met"] <- "Bone metastasis"
      colnames_tmp[colnames_tmp == "Brain_met"] <- "Brain metastasis"
      colnames_tmp[colnames_tmp == "PS"] <- "Performance status"
      colnames_tmp[colnames_tmp == "Lines"] <- "CTx lines before CGP"
      colnames_tmp[colnames_tmp == "Best_effect"] <- "Best CTx effect before CGP"
      colnames(df) <- colnames_tmp
      return(df)
    }

    # 列名を変更
    params$data_uni <- rename_cols(params$data_uni, input)

    incProgress(1 / 3)

    # 単変量解析の実行または読み込み
    if (input$new_analysis == "No, use the previous dataset" && input$intermediate_file != "No" && file.exists(params$file_uni)) {
      univ_tab <- QS_READ(nthreads = PARALLEL, file = params$file_uni)
    } else {
      run_univariate_model <- function(var, data, outcome_var) {
        tryCatch({
          fml <- as.formula(paste(outcome_var, "~", paste("`", var, "`", sep = "")))
          model <- glm(fml, data = data, family = binomial)
          tbl_regression(model, exponentiate = TRUE, conf.int = FALSE) %>%
            add_global_p() %>%
            add_n(location = "level") %>%
            add_nevent(location = "level") %>%
            add_q() %>%
            bold_p() %>%
            apply_custom_format(columns = c("estimate", "p.value", "q.value")) %>%
            bold_labels() %>%
            tbl_butcher()
        }, error = function(e) {
          return(NULL) # エラー時はNULLを返す
        })
      }

      univ_vars <- setdiff(names(params$data_uni), params$outcome_var)
      num_cores <- min(1 + 3*DOCKER, PARALLEL)
      # 結果格納用リスト
      univ_models_list <- list()

      # ---------------------------------------------------------
      # 並列処理の実行トライ
      # ---------------------------------------------------------
      run_serial <- TRUE # デフォルトで直列実行フラグを立てておく

      if(DOCKER && num_cores > 1) {
        # 並列実行
        univ_models_parallel <- tryCatch({
          parallel::mclapply(univ_vars, run_univariate_model,
                             data = params$data_uni,
                             outcome_var = params$outcome_var,
                             mc.cores = num_cores)
        }, warning = function(w) {
          # "core did not deliver a result" 警告が出たらここに来る
          return(NULL)
        }, error = function(e) {
          return(NULL)
        })

        # 結果の検証: NULLが含まれている、またはリストの長さが足りない場合は失敗とみなす
        # parallel::mclapplyは失敗した要素に "try-error" クラスを入れることがある
        is_valid <- !is.null(univ_models_parallel) &&
          length(univ_models_parallel) == length(univ_vars) &&
          !any(sapply(univ_models_parallel, function(x) inherits(x, "try-error")))

        if (is_valid) {
          univ_models_list <- univ_models_parallel
          run_serial <- FALSE # 並列成功したので直列はやらない
        } else {
          # 失敗時のログ（コンソールに出力）
          message("Parallel processing failed (core crash or memory issue). Switching to serial processing.")
        }
      }

      # ---------------------------------------------------------
      # 直列処理 (Parallelがオフ または Parallelが失敗した場合に実行)
      # ---------------------------------------------------------
      if (run_serial) {
        univ_models_list <- lapply(univ_vars, run_univariate_model,
                                   data = params$data_uni,
                                   outcome_var = params$outcome_var)
      }

      names(univ_models_list) <- univ_vars
      univ_models_clean <- Filter(function(x) !is.null(x) && inherits(x, "gtsummary"), univ_models_list)

      if (length(univ_models_clean) == 0) {
        validate(need(FALSE, "No univariate models converged."))
      }

      univ_tab <- tbl_stack(univ_models_clean)

      if (input$intermediate_file != "No") {
        QS_SAVE(nthreads = PARALLEL, univ_tab, file = params$file_uni)
      }
    }

    incProgress(1 / 3)

    # 多変量解析のためのステップワイズ選択とデータ整形
    final_mv_regxlevels <- (prepare_data(as.numeric(as.character(params$data_mv[[params$outcome_var]])),
                                         as.matrix(data.frame(lapply(params$data_mv[, setdiff(names(params$data_mv), params$outcome_var)],
                                                                     function(x) as.numeric(as.factor(x))))), type = "logistic") %>% stepwise(aic))$model

    # 多変量解析に選択された変数でデータフレームをフィルタリング
    params$data_mv <- params$data_mv %>% select(c(final_mv_regxlevels, params$outcome_var))

    # 列名を変更
    params$data_mv <- rename_cols(params$data_mv, input)
    params$data_mv <- params$data_mv[, colnames(params$data_mv) != "CTx lines before CGP"]

    incProgress(1 / 3)

    # 多変量解析の実行または読み込み
    if (length(final_mv_regxlevels) != 0) {
      if (input$new_analysis == "No, use the previous dataset" && input$intermediate_file != "No" && file.exists(params$file_mv)) {
        mv_tab <- QS_READ(nthreads = PARALLEL, file = params$file_mv)
      } else {
        mv_tab <- glm(as.formula(paste(params$outcome_var, "~ .")),
                      data = params$data_mv,
                      family = binomial(link = "logit")) %>%
          tbl_regression(exponentiate = TRUE, conf.int = FALSE) %>%
          add_global_p() %>%
          add_q() %>%
          bold_p() %>%
          apply_custom_format(columns = c("estimate", "p.value", "q.value")) %>%
          bold_labels() %>%
          tbl_butcher()

        if (input$intermediate_file != "No") {
          QS_SAVE(nthreads = PARALLEL, mv_tab, file = params$file_mv)
        }
      }

      # 単変量と多変量のテーブルを結合してキャプションを設定
      tbl_merge(
        tbls = list(univ_tab, mv_tab),
        tab_spanner = c("**Univariate**", "**Multivariable**")
      ) %>%
        modify_caption(paste0(params$caption_base, " (Only factors with >2 events observed)")) %>%
        as_gt()
    } else {
      # 多変量解析で有意な因子がない場合
      univ_tab %>%
        modify_caption(paste0(params$caption_base, ", no significant factor in multivariable analysis (Only factors with >2 events observed)")) %>%
        as_gt()
    }
  })
})


# ============================================================
# Competing risks analysis results UI
# ============================================================

output$CGP_competing_risk_results <-
  shiny::renderUI({

    z <- OUTPUT_DATA$CGP_competing_risk_ui

    if (is.null(z)) {

      return(
        shiny::tags$p(
          paste(
            "No competing risks analysis results.",
            "Please run CGP benefit analysis",
            "from the Nomogram tab."
          )
        )
      )
    }

    shiny::tags$div(
      style = "width: 100%; overflow-x: auto;",
      z
    )
  })


# ============================================================
# Navigate to existing analysis settings
# ============================================================

shiny::observeEvent(
  input$CGP_competing_risk_open_settings,
  {

    shinydashboard::updateTabItems(
      session,
      inputId = "tabs",
      selected =
        "FactorsleadingtoTreatmentpre-CGPNomogram"
    )
  }
)

shiny::observeEvent(
  input$CGP_cr_auc_boot_run,
  {

    shiny::req(
      OUTPUT_DATA$CGP_fg_cv,
      OUTPUT_DATA$CGP_cr_rf_cv
    )

    OUTPUT_DATA$CGP_cr_auc_boot <- NULL

    OUTPUT_DATA$CGP_cr_auc_boot <-
      tryCatch(

        shiny::withProgress(

          message = "Bootstrapping AUC estimates...",

          value = 0,

          {

            bootstrap_cr_auc(

              fg_cv = OUTPUT_DATA$CGP_fg_cv,

              rf_cv = OUTPUT_DATA$CGP_cr_rf_cv,

              n_boot = 1000L,

              progress = function(b, B) {

                shiny::setProgress(
                  value = b / B,
                  detail = paste(b, "/", B)
                )
              }
            )
          }
        ),

        error = function(e) e
      )
  },
  ignoreInit = TRUE
)


output$CGP_cr_auc_boot_table <-
  shiny::renderPrint({

    z <- OUTPUT_DATA$CGP_cr_auc_boot

    shiny::req(z)

    if (inherits(z, "error")) {

      cat(conditionMessage(z))

    } else {

      cat(
        "riskRegression version:",
        z$package_version,
        "\n\n"
      )

      print(

        z$summary %>%
          dplyr::mutate(

            p_Wald = format.pval(
              p_Wald,
              digits = 3,
              eps = 0.001
            )
          ),

        row.names = FALSE,

        digits = 5
      )
    }
  })

output$figure_CGP_cr_tradeoff_publication <-
  shiny::renderPlot({

    z <- OUTPUT_DATA$CGP_cr_tradeoff_summary

    shiny::req(z)

    plot_cr_tradeoff_publication(
      z,
      models = "FineGray"
    )

  }, res = 120)

output$download_CGP_cr_tradeoff_publication <-
  shiny::downloadHandler(

    filename = function() {
      "CGP_tradeoff_FineGray.pdf"
    },

    content = function(file) {

      z <- OUTPUT_DATA$CGP_cr_tradeoff_summary

      shiny::req(z)

      ggplot2::ggsave(

        filename = file,

        plot = plot_cr_tradeoff_publication(
          z,
          models = "FineGray"
        ),

        device = grDevices::cairo_pdf,

        width = 180,
        height = 100,
        units = "mm"
      )
    }
  )

output$figure_CGP_cr_bootstrap_sensitivity <-
  shiny::renderPlot({

    psa <- OUTPUT_DATA$CGP_cr_psa

    shiny::req(psa)

    plot_cr_sensitivity_bootstrap(
      psa
    )

  }, res = 120)


output$download_CGP_cr_bootstrap_sensitivity <-
  shiny::downloadHandler(

    filename = function() {
      "CGP_bootstrap_sensitivity.pdf"
    },

    content = function(file) {

      psa <- OUTPUT_DATA$CGP_cr_psa

      shiny::req(psa)

      ggplot2::ggsave(

        filename = file,

        plot = plot_cr_sensitivity_bootstrap(
          psa
        ),

        device = grDevices::cairo_pdf,

        width = 160,
        height = 100,
        units = "mm"
      )
    }
  )

output$CGP_fg_histology_points <-
  shiny::renderPrint({

    nom <- OUTPUT_DATA$CGP_fg_nomogram

    shiny::req(
      nom,
      !inherits(nom, "error")
    )

    z <- get_fg_histology_points(

      nom,

      histology_events =
        OUTPUT_DATA$CGP_fg_histology_events
    )

    print(

      z %>%

        dplyr::mutate(
          Points = round(Points, 2)
        ),

      row.names = FALSE
    )
  })


output$figure_CGP_fg_histology_points <-
  shiny::renderPlot({

    nom <- OUTPUT_DATA$CGP_fg_nomogram

    shiny::req(
      nom,
      !inherits(nom, "error")
    )

    plot_fg_histology_points(nom)

  }, res = 120)

output$download_CGP_fg_nomogram <-
  shiny::downloadHandler(

    filename = function() {
      "FineGray_nomogram.pdf"
    },

    content = function(file) {

      nom <- OUTPUT_DATA$CGP_fg_nomogram

      shiny::req(
        nom,
        !inherits(nom, "error")
      )

      grDevices::cairo_pdf(

        filename = file,

        width = 8.5,

        height = 9
      )

      on.exit(
        grDevices::dev.off(),
        add = TRUE
      )

      plot_fg_nomogram(

        nom,

        separate_histology = TRUE
      )
    }
  )


output$download_CGP_fg_histology_points <-
  shiny::downloadHandler(

    filename = function() {
      "FineGray_histology_points.pdf"
    },

    content = function(file) {

      nom <- OUTPUT_DATA$CGP_fg_nomogram

      shiny::req(
        nom,
        !inherits(nom, "error")
      )

      ggplot2::ggsave(

        filename = file,

        plot = plot_fg_histology_points(nom),

        device = grDevices::cairo_pdf,

        width = 110,

        height = 210,

        units = "mm"
      )
    }
  )


# ============================================================
# Download aggregated supplementary tables
# ============================================================

output$download_CGP_cr_supplementary_tables <-
  shiny::downloadHandler(

    filename = function() {

      paste0(

        "CGP_supplementary_tables_",

        Sys.Date(),

        ".zip"
      )
    },

    content = function(file) {

      tables <- list(

        Patient_selection =
          OUTPUT_DATA$CGP_fg_flow,

        Missing_predictors =
          OUTPUT_DATA$CGP_missing_predictors,

        Missing_predictors_valid =
          OUTPUT_DATA$CGP_missing_predictors_valid,

        Predictor_exclusions =
          OUTPUT_DATA$CGP_predictor_exclusions,

        Predictor_exclusions_valid =
          OUTPUT_DATA$CGP_predictor_exclusions_valid,

        CR_exclusion_reasons =
          OUTPUT_DATA$CGP_cr_exclusion_reasons,

        CR_exclusion_by_treatment =
          OUTPUT_DATA$CGP_cr_exclusion_by_treatment,

        Histology_mapping =
          OUTPUT_DATA$CGP_histology_mapping,

        Histology_mapping_model =
          OUTPUT_DATA$CGP_histology_mapping_model,

        OncoTree_LEVEL1 =
          OUTPUT_DATA$CGP_oncotree_level1,

        OncoTree_LEVEL1_model =
          OUTPUT_DATA$CGP_oncotree_level1_model,

        Histology_events =
          OUTPUT_DATA$CGP_fg_histology_events,

        ICER_by_horizon =
          OUTPUT_DATA$CGP_cr_icer_horizons
      )

      auc_boot <- OUTPUT_DATA$CGP_cr_auc_boot

      if (
        !is.null(auc_boot) &&
        !inherits(auc_boot, "error")
      ) {

        tables$AUC_bootstrap <-
          auc_boot$summary
      }

      nom <- OUTPUT_DATA$CGP_fg_nomogram

      if (
        !is.null(nom) &&
        !inherits(nom, "error")
      ) {

        tables$Histology_nomogram_points <-
          get_fg_histology_points(

            nom,

            OUTPUT_DATA$CGP_fg_histology_events
          )
      }

      pairwise <- OUTPUT_DATA$CGP_cr_pairwise_ceac

      if (

        !is.null(pairwise) &&

        !inherits(pairwise, "error")

      ) {

        tables$Pairwise_WTP_thresholds <-
          pairwise$thresholds

        tables$Pairwise_CEAC <-
          pairwise$ceac

        tables$Pairwise_CEAC_diagnostics <-
          pairwise$diagnostics
      }

      # Additional analyses for Reviewer 1

      tables <- c(

        tables,

        collect_revision_tables(

          temporal =
            OUTPUT_DATA$CGP_revision_temporal,

          breast =
            OUTPUT_DATA$CGP_revision_breast
        )
      )

      tables <- Filter(

        function(x) {
          is.data.frame(x)
        },

        tables
      )

      shiny::req(
        length(tables) > 0L
      )

      # Create a unique temporary directory

      tmp <- tempfile(
        pattern = "CGP_supplementary_"
      )

      dir.create(tmp)

      on.exit(

        unlink(
          tmp,
          recursive = TRUE
        ),

        add = TRUE
      )

      csv_files <- paste0(
        names(tables),
        ".csv"
      )

      for (i in seq_along(tables)) {

        utils::write.csv(

          as.data.frame(tables[[i]]),

          file = file.path(
            tmp,
            csv_files[i]
          ),

          row.names = FALSE,

          na = ""
        )
      }

      zip::zipr(

        zipfile = file,

        files = file.path(
          tmp,
          csv_files
        ),

        root = tmp
      )
    }
  )


# ============================================================
# WTP thresholds for pairwise cost-effectiveness
# ============================================================

output$CGP_cr_wtp_thresholds <-
  shiny::renderPrint({

    z <- OUTPUT_DATA$CGP_cr_pairwise_ceac

    shiny::req(z)

    if (inherits(z, "error")) {

      cat(conditionMessage(z))

    } else {

      d <- z$thresholds %>%

        dplyr::mutate(

          Target = paste0(

            round(
              100 * Target_probability
            ),

            "%"
          ),

          WTP_USD = round(
            WTP_USD_per_LY
          ),

          WTP_JPY_million = round(

            WTP_JPY_per_LY / 1e6,

            2
          ),

          Achieved_pct = round(

            Achieved_probability * 100,

            2
          )
        ) %>%

        dplyr::select(

          Intervention,

          Comparator,

          Target,

          WTP_USD,

          WTP_JPY_million,

          Achieved_pct,

          Status
        )

      print(

        as.data.frame(d),

        row.names = FALSE
      )
    }
  })


output$CGP_cr_pairwise_diagnostics <-
  shiny::renderPrint({

    z <- OUTPUT_DATA$CGP_cr_pairwise_ceac

    shiny::req(
      z,
      !inherits(z, "error")
    )

    print(

      as.data.frame(z$diagnostics),

      row.names = FALSE,

      digits = 5
    )
  })


output$CGP_cr_pairwise_comparison_select <-
  shiny::renderUI({

    z <- OUTPUT_DATA$CGP_cr_pairwise_ceac

    shiny::req(
      z,
      !inherits(z, "error")
    )

    d <- z$thresholds %>%

      dplyr::distinct(

        Intervention,

        Comparator
      )

    choices <- setNames(

      as.character(seq_len(nrow(d))),

      paste(

        d$Intervention,

        "vs",

        d$Comparator
      )
    )

    selected <- which(

      d$Intervention == "Test all" &

        d$Comparator == "Test none"
    )

    shiny::selectInput(

      "CGP_cr_pairwise_comparison",

      "Comparison",

      choices = choices,

      selected = as.character(
        selected[1]
      )
    )
  })


get_CGP_cr_selected_comparison <-
  shiny::reactive({

    z <- OUTPUT_DATA$CGP_cr_pairwise_ceac

    shiny::req(
      z,
      !inherits(z, "error"),
      input$CGP_cr_pairwise_comparison
    )

    d <- z$thresholds %>%

      dplyr::distinct(

        Intervention,

        Comparator
      )

    i <- as.integer(

      input$CGP_cr_pairwise_comparison
    )

    shiny::req(

      is.finite(i),

      i >= 1L,

      i <= nrow(d)
    )

    list(

      result = z,

      intervention = d$Intervention[i],

      comparator = d$Comparator[i]
    )
  })


output$figure_CGP_cr_pairwise_CEAC <-
  shiny::renderPlot({

    z <- get_CGP_cr_selected_comparison()

    plot_cr_pairwise_ceac(

      result = z$result,

      intervention = z$intervention,

      comparator = z$comparator
    )

  }, res = 120)

output$download_CGP_cr_pairwise_CEAC <-
  shiny::downloadHandler(

    filename = function() {

      "CGP_pairwise_CEAC.pdf"
    },

    content = function(file) {

      z <- get_CGP_cr_selected_comparison()

      ggplot2::ggsave(

        filename = file,

        plot = plot_cr_pairwise_ceac(

          result = z$result,

          intervention = z$intervention,

          comparator = z$comparator
        ),

        device = grDevices::cairo_pdf,

        width = 180,

        height = 115,

        units = "mm"
      )
    }
  )


# ============================================================
# On-demand temporal analysis
# ============================================================

shiny::observeEvent(

  input$CGP_revision_temporal_run,

  {

    z <- OUTPUT_DATA$CGP_revision_input

    shiny::req(z)

    OUTPUT_DATA$CGP_revision_temporal <- NULL

    OUTPUT_DATA$CGP_revision_temporal <-

      tryCatch({

        if (!setequal(

          z$evidence_levels,

          c("A", "B")

        )) {

          stop(

            "Select evidence levels A and B ",

            "for the manuscript revision analysis."
          )
        }

        shiny::withProgress(

          message = "Temporal analysis",

          value = 0,

          {

            run_revision_temporal(

              revision_cohort = z$cohort,

              data_fg = z$data_fg,

              predictors = z$predictors,

              histology_mapping =
                z$histology_mapping,

              histology_minimum_n =
                z$histology_minimum_n,

              progress = function(p, msg) {

                shiny::setProgress(

                  value = p,

                  detail = msg
                )
              }
            )
          }
        )

      }, error = function(e) e)
  },

  ignoreInit = TRUE
)


# ============================================================
# On-demand breast cancer incremental utility analysis
# ============================================================

shiny::observeEvent(

  input$CGP_revision_breast_run,

  {

    z <- OUTPUT_DATA$CGP_revision_input

    shiny::req(z)

    OUTPUT_DATA$CGP_revision_breast <- NULL

    OUTPUT_DATA$CGP_revision_breast <-

      tryCatch({

        if (!setequal(

          z$evidence_levels,

          c("A", "B")

        )) {

          stop(

            "Select evidence levels A and B ",

            "for the manuscript revision analysis."
          )
        }

        shiny::withProgress(

          message = "Breast cancer incremental utility",

          value = 0.5,

          {

            run_revision_breast(

              revision_cohort = z$cohort,

              report_data = z$breast_report
            )
          }
        )

      }, error = function(e) e)
  },

  ignoreInit = TRUE
)


# ============================================================
# UI helpers for revision analyses
# ============================================================

revision_table_ui <- function(
    title,
    x,
    expanded = FALSE
) {

  if (inherits(x, "error")) {

    content <- shiny::tags$pre(

      conditionMessage(x),

      style = "color: red;"
    )

  } else if (is.null(x)) {

    content <- shiny::tags$p(
      "Not available."
    )

  } else {

    content <- shiny::tags$div(

      style = paste(

        "overflow-x: auto;",

        "overflow-y: auto;",

        "max-height: 650px;"
      ),

      shiny::tags$pre(

        paste(

          capture.output(

            print(

              as.data.frame(x),

              row.names = FALSE,

              digits = 5
            )
          ),

          collapse = "\n"
        )
      )
    )
  }

  shiny::tags$details(

    open = if (expanded) "open" else NULL,

    shiny::tags$summary(
      shiny::tags$b(title)
    ),

    content
  )
}


revision_cif_ui <- function(
    title,
    result,
    expanded = FALSE
) {

  if (inherits(result, "error")) {

    return(

      revision_table_ui(

        title,

        result,

        expanded
      )
    )
  }

  if (is.null(result)) {

    return(

      revision_table_ui(
        title,
        NULL
      )
    )
  }

  z <- result$summary %>%

    dplyr::mutate(

      CIF_pct = 100 * CIF,

      Lower_pct = 100 * Lower,

      Upper_pct = 100 * Upper
    ) %>%

    dplyr::select(

      Group,

      N,

      Event,

      Months,

      CIF_pct,

      Lower_pct,

      Upper_pct,

      N_at_risk,

      Supported
    )

  shiny::tagList(

    revision_table_ui(

      paste(title, "- CIF"),

      z,

      expanded
    ),

    revision_table_ui(

      paste(title, "- Gray's test"),

      result$gray_test
    )
  )
}


revision_figure_ui <- function(
    id,
    height = "450px"
) {

  shiny::tagList(

    shiny::plotOutput(

      id,

      height = height
    ),

    shiny::downloadButton(

      paste0("download_", id),

      "Download figure (PDF)"
    )
  )
}


output$CGP_revision_temporal_results <-
  shiny::renderUI({

    z <- OUTPUT_DATA$CGP_revision_temporal

    if (is.null(z)) {

      return(

        shiny::tags$p(

          "Run temporal analysis to display results."
        )
      )
    }

    if (inherits(z, "error")) {

      return(

        shiny::tags$pre(

          conditionMessage(z),

          style = "color: red;"
        )
      )
    }

    adjusted <- z$adjusted

    validation <- z$temporal_validation

    shiny::tagList(

      shiny::tags$h4(
        "15.1. Study population"
      ),

      revision_table_ui(

        "Data cutoff diagnostics",

        z$cutoff_diagnostics,

        expanded = TRUE
      ),

      revision_table_ui(

        "Sample summary",

        z$sample_summary,

        expanded = TRUE
      ),

      shiny::tags$h4(
        "15.2. Outcomes by enrollment period"
      ),

      revision_table_ui(

        "Three enrollment periods",

        z$summary_period,

        expanded = TRUE
      ),

      revision_table_ui(

        "Before 2024 versus 2024 onwards",

        z$summary_binary,

        expanded = TRUE
      ),

      revision_table_ui(

        "Annual outcomes",

        z$summary_year
      ),

      if (!inherits(z$cif, "error")) {

        revision_figure_ui(

          "figure_CGP_revision_period_outcomes"
        )
      },

      shiny::tags$h4(
        "15.3. Competing-risk analysis"
      ),

      shiny::tags$p(
        paste(
          "Death before recommended therapy",
          "is treated as a competing event.",
          "Unsupported estimates are not reported.",
          "Gray's test compares cumulative",
          "incidence functions between groups."
        )
      ),

      revision_cif_ui(

        "All available follow-up",

        z$cif,

        expanded = TRUE
      ),

      revision_cif_ui(

        "Follow-up restricted to 12 months",

        z$cif_12m
      ),

      revision_cif_ui(

        "2019-2023 versus 2024-2025",

        z$cif_binary
      ),

      revision_cif_ui(

        "2019-2021 versus 2022-2023",

        z$cif_early
      ),

      revision_cif_ui(

        "Potentially mature 12-month follow-up",

        z$cif_mature
      ),

      if (!inherits(z$cif, "error")) {

        revision_figure_ui(

          "figure_CGP_revision_period_CIF"
        )
      },

      shiny::tags$h4(
        "15.4. Adjusted Fine-Gray regression"
      ),

      if (inherits(adjusted, "error")) {

        revision_table_ui(

          "Model error",

          adjusted,

          expanded = TRUE
        )

      } else {

        shiny::tagList(

          revision_table_ui(

            "Adjusted subdistribution hazard ratios",

            adjusted$coefficients,

            expanded = TRUE
          ),

          revision_figure_ui(

            "figure_CGP_revision_period_FG",

            height = "600px"
          )
        )
      },

      shiny::tags$h4(
        "15.5. Temporal validation"
      ),

      shiny::tags$p(
        paste(
          "Models are trained on patients enrolled",
          "before 2024, with administrative censoring",
          "at the end of 2023. Patients enrolled",
          "from 2024 onwards are used for validation."
        )
      ),

      if (inherits(validation, "error")) {

        revision_table_ui(

          "Validation error",

          validation,

          expanded = TRUE
        )

      } else {

        shiny::tagList(

          revision_table_ui(

            "Temporal validation population",

            validation$sample_summary,

            expanded = TRUE
          ),

          revision_table_ui(

            "Unseen categorical levels",

            validation$unseen_levels
          ),

          revision_table_ui(

            "Predictive performance",

            validation$performance,

            expanded = TRUE
          ),

          revision_table_ui(

            "Removed predictors",

            validation$removed_predictors
          ),

          shiny::tags$p(

            paste(

              "Training observations administratively",

              "truncated at the end of 2023:",

              validation$N_train_truncated
            )
          )
        )
      }
    )
  })


output$CGP_revision_breast_results <-
  shiny::renderUI({

    z <- OUTPUT_DATA$CGP_revision_breast

    if (is.null(z)) {

      return(

        shiny::tags$p(

          "Run breast cancer analysis to display results."
        )
      )
    }

    if (inherits(z, "error")) {

      return(

        shiny::tags$pre(

          conditionMessage(z),

          style = "color: red;"
        )
      )
    }

    shiny::tagList(

      shiny::tags$h4(
        "16.1. Study population and consistency"
      ),

      revision_table_ui(

        "Source TMB/MSI evidence before FELIS preprocessing",

        OUTPUT_DATA$CGP_breast_source_biomarker_audit,

        expanded = TRUE
      ),

      revision_table_ui(

        "Consistency with Outcome 1",

        z$consistency,

        expanded = TRUE
      ),

      shiny::tags$h4(
        "16.2. Actionable alteration landscape"
      ),

      revision_table_ui(

        "Gene and alteration type",

        z$gene_summary,

        expanded = TRUE
      ),

      revision_table_ui(

        "Individual actionable alterations",

        z$alteration_summary
      ),

      revision_table_ui(

        "Evidence-associated drugs",

        z$drug_summary
      ),

      revision_figure_ui(

        "figure_CGP_revision_breast_genes",

        height = "650px"
      ),

      shiny::tags$h4(
        "16.3. Hypothetical focused panel comparison"
      ),

      shiny::tags$p(

        paste(

          "Focused panel:",

          paste(

            z$focused$panel_genes,

            collapse = ", "
          )
        )
      ),

      revision_table_ui(

        "Incremental actionable alteration yield",

        z$focused$yield,

        expanded = TRUE
      ),

      revision_table_ui(

        "Outcomes by patient category",

        z$focused$outcomes,

        expanded = TRUE
      ),

      revision_table_ui(

        "Alterations beyond the focused panel",

        z$focused$beyond_summary
      ),

      revision_cif_ui(

        "Treatment initiation by patient category",

        z$focused$cif
      ),

      shiny::tags$h4(
        "16.4. Extended biomarker comparison"
      ),

      shiny::tags$p(

        paste(

          "Extended biomarkers:",

          paste(

            z$extended$panel_genes,

            collapse = ", "
          )
        )
      ),

      revision_table_ui(

        "Incremental actionable alteration yield",

        z$extended$yield,

        expanded = TRUE
      ),

      revision_table_ui(

        "Outcomes by patient category",

        z$extended$outcomes
      ),

      revision_table_ui(

        "Alterations beyond extended biomarkers",

        z$extended$beyond_summary
      ),

      revision_cif_ui(

        "Treatment initiation by patient category",

        z$extended$cif
      ),

      revision_figure_ui(

        "figure_CGP_revision_breast_panel"
      ),

      shiny::tags$h4(
        "16.5. Variant-specific assay coverage review"
      ),

      shiny::tags$p(
        paste(
          "This template can be used to curate",
          "variant-specific coverage for a defined",
          "commercial assay. The current comparison",
          "is based on gene scope only."
        )
      ),

      revision_table_ui(

        "Coverage review template",

        z$coverage_template
      )
    )
  })


# ============================================================
# Register publication figures and PDF downloads
# ============================================================

register_revision_plot <- function(
    id,
    get_data,
    plot_function,
    width = 180,
    height = 110
) {

  force(id)

  force(get_data)

  force(plot_function)

  force(width)

  force(height)

  output[[id]] <- shiny::renderPlot({

    z <- get_data()

    shiny::req(z)

    shiny::validate(

      shiny::need(

        !inherits(z, "error"),

        if (inherits(z, "error")) {

          conditionMessage(z)

        } else {
          ""
        }
      )
    )

    plot_function(z)

  }, res = 120)

  output[[paste0("download_", id)]] <-

    shiny::downloadHandler(

      filename = function() {

        paste0(

          sub("^figure_", "", id),

          ".pdf"
        )
      },

      content = function(file) {

        z <- get_data()

        shiny::req(

          z,

          !inherits(z, "error")
        )

        ggplot2::ggsave(

          filename = file,

          plot = plot_function(z),

          device = grDevices::cairo_pdf,

          width = width,

          height = height,

          units = "mm"
        )
      }
    )
}


# Figure 1: Outcomes by enrollment period

register_revision_plot(

  id = "figure_CGP_revision_period_outcomes",

  get_data = function() {

    OUTPUT_DATA$CGP_revision_temporal
  },

  plot_function = function(z) {

    shiny::req(

      !inherits(z$cif, "error")
    )

    plot_revision_period_outcomes(

      z$summary_period,

      z$cif
    )
  },

  width = 180,

  height = 110
)


# Figure 2: Competing-risk cumulative incidence

register_revision_plot(

  id = "figure_CGP_revision_period_CIF",

  get_data = function() {

    OUTPUT_DATA$CGP_revision_temporal
  },

  plot_function = function(z) {

    shiny::req(

      !inherits(z$cif, "error")
    )

    plot_revision_period_cif(
      z$cif
    )
  },

  width = 180,

  height = 100
)


# Figure 3: Adjusted enrollment-period sHR

register_revision_plot(

  id = "figure_CGP_revision_period_FG",

  get_data = function() {

    OUTPUT_DATA$CGP_revision_temporal
  },

  plot_function = function(z) {

    shiny::req(

      !inherits(z$adjusted, "error")
    )

    plot_revision_period_fg(
      z$adjusted
    )
  },

  width = 180,

  height = 160
)


# Figure 4: Breast cancer actionable alterations

register_revision_plot(

  id = "figure_CGP_revision_breast_genes",

  get_data = function() {

    OUTPUT_DATA$CGP_revision_breast
  },

  plot_function = function(z) {

    plot_revision_breast_genes(z)
  },

  width = 150,

  height = 170
)


# Figure 5: Focused panel comparison

register_revision_plot(

  id = "figure_CGP_revision_breast_panel",

  get_data = function() {

    OUTPUT_DATA$CGP_revision_breast
  },

  plot_function = function(z) {

    plot_revision_breast_panel(z)
  },

  width = 180,

  height = 95
)

# ============================================================
# Supplementary data quality and classification tables
# ============================================================

output$CGP_cr_data_quality <- shiny::renderUI({

  print_table <- function(x) {

    if (is.null(x)) {

      return(
        shiny::tags$p(
          "Not available."
        )
      )
    }

    shiny::tags$pre(

      paste(

        capture.output(

          print(

            as.data.frame(x),

            row.names = FALSE,

            digits = 4
          )
        ),

        collapse = "\n"
      )
    )
  }

  make_section <- function(
    title,
    description,
    data
  ) {

    shiny::tags$details(

      shiny::tags$summary(
        shiny::tags$b(title)
      ),

      shiny::tags$p(
        description
      ),

      shiny::tags$div(

        style = paste(
          "overflow-x: auto;",
          "max-height: 600px;",
          "overflow-y: auto;"
        ),

        print_table(data)
      )
    )
  }

  shiny::tagList(

    make_section(

      "Missing predictors: initial cohort",

      paste(
        "Missing values are summarized before",
        "predictor-based exclusions."
      ),

      OUTPUT_DATA$CGP_missing_predictors
    ),

    make_section(

      "Missing predictors: valid CR observations",

      paste(
        "Missing values among patients with",
        "valid competing-risk data."
      ),

      OUTPUT_DATA$CGP_missing_predictors_valid
    ),

    make_section(

      "Predictor exclusions: initial cohort",

      paste(
        "Individual exclusions may overlap.",
        "Sequential exclusions represent the",
        "additional number of patients removed",
        "at each preprocessing step."
      ),

      OUTPUT_DATA$CGP_predictor_exclusions
    ),

    make_section(

      "Predictor exclusions: valid CR observations",

      paste(
        "Sequential exclusion flow among patients",
        "with valid competing-risk outcomes."
      ),

      OUTPUT_DATA$CGP_predictor_exclusions_valid
    ),

    make_section(

      "Competing-risk exclusion reasons",

      paste(
        "Each excluded patient is assigned",
        "the first applicable exclusion reason."
      ),

      OUTPUT_DATA$CGP_cr_exclusion_reasons
    ),

    make_section(

      "Competing-risk exclusions by treatment status",

      paste(
        "Exclusion rates stratified by",
        "recorded treatment recommendation",
        "and treatment uptake."
      ),

      OUTPUT_DATA$CGP_cr_exclusion_by_treatment
    ),

    shiny::tags$h5(

      paste0(

        "Histology aggregation threshold: ",

        OUTPUT_DATA$CGP_histology_minimum_n
      )
    ),

    make_section(

      "OncoTree classification mapping",

      paste(
        "Mapping from original histology to",
        "the first-level OncoTree classification",
        "and the final aggregated category."
      ),

      OUTPUT_DATA$CGP_histology_mapping
    ),

    make_section(

      "OncoTree classification: model population",

      paste(
        "Histology mapping and competing-risk",
        "event counts in the final model cohort."
      ),

      OUTPUT_DATA$CGP_histology_mapping_model
    ),

    make_section(

      "OncoTree LEVEL1 categories",

      "First-level classification before CR exclusions.",

      OUTPUT_DATA$CGP_oncotree_level1
    ),

    make_section(

      "OncoTree LEVEL1: model population",

      "First-level classification in the final cohort.",

      OUTPUT_DATA$CGP_oncotree_level1_model
    )
  )
})

