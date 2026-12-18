observeEvent(input$summary_base_reload, {
  clear_reactive_data(OUTPUT_DATA)
  gc()
  summary_base_logic()
})

observeEvent(input$CGP_benefit_analysis_reload, {
  clear_reactive_data(OUTPUT_DATA)
  gc()
  CGP_benefit_analysis_logic()
})

oncoprint_sampling <- reactiveVal(list(limit = 5000L))
observeEvent(input$oncoprint_reload, {
  limit <- input$oncoprint_max_samples
  req(length(limit) == 1L, is.finite(limit), limit >= 5000, limit <= 200000, limit == floor(limit))
  oncoprint_sampling(list(limit = as.integer(limit), request = input$oncoprint_reload))
})

# 中間に反応制御用の reactive trigger を用意
figure_survival_CGP_5_1_trigger <- reactiveVal(0)
figure_survival_CGP_5_1_trigger_2 <- reactive(req(input$figure_survival_CGP_5_1_max_samples))
observeEvent(input$figure_survival_CGP_5_1_reload, {
  figure_survival_CGP_5_1_trigger(figure_survival_CGP_5_1_trigger() + 1)
})

# 中間に反応制御用の reactive trigger を用意
figure_drug_trigger <- reactiveVal(0)
observeEvent(input$figure_survival_drug_reload, {
  figure_drug_trigger(figure_drug_trigger() + 1)
})

observeEvent(input$color_var_surv_CTx_reload, {
  survival_CTx_analysis2_logic()
})

observeEvent(input$figure_Bayes_reload, {
  survival_CTx_analysis_logic()
})

observeEvent(input$drug_table_reload, {
  drug_table_logic()
})

# figure_drug_load_trigger <- reactiveVal(0)

