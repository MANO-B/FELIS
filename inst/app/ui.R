settings_card <- function(title, description, ...) {
  column(
    width = 12,
    class = "col-lg-6",
    div(
      class = "settings-card",
      h4(title),
      if (!is.null(description)) p(class = "settings-description", lang = "ja", description),
      ...
    )
  )
}

settings_step <- function(id, number, title, description, ...) {
  tags$section(
    id = id,
    class = "settings-step",
    `aria-labelledby` = paste0(id, "-title"),
    div(
      class = "settings-step-heading",
      span(class = "settings-step-number", `aria-hidden` = "true", number),
      div(
        h3(id = paste0(id, "-title"), title),
        p(lang = "ja", description)
      )
    ),
    ...
  )
}

# Define UI for application that draws a histogram
ui <- dashboardPage(
  skin = "black",
  title = paste("FELIS version ", SOFT_VERSION, ", data version ", DATA_VERSION),
  dashboardHeader(
    title = HTML(
      paste0(
        "<div style='display: flex; align-items: center; background-color: #FFFFFF;'>
           <a href='https://github.com/MANO-B/FELIS'>
             <img src='/APP_DIR/www/FELIS.png' height='30px' style='margin-right: 10px;'>
           </a>
           <h6 style='margin: 0;'>Data v", DATA_VERSION, ", ", ENV_, "</h6>
         </div>"
      )
    ),
    tags$li(class = "dropdown",
            style = "height: 30px; padding: 10px;",
            div(id = "memory-widget",
                style = "height: 28px; line-height: 28px; color: black; padding: 0px 10px;
                       padding: 0px 10px;
                       display: flex; align-items: center;",
                span(id = "memory-text", "Loading...")
            )
    ),
    tags$li(class = "dropdown",
            style = "height: 28px; padding: 0px;",
            actionButton(
              inputId = "logout_button",
              label = "Logout",
              icon = icon("sign-out"),
              style = "height: 28px; line-height: 28px; color: white; background-color: #d9534f; border-color: #ac2925;"
            )
    )
  ),
  dashboardSidebar(
    sidebarMenu(id = "tabs",
      h3("Settings"),
      menuItem("Settings", tabName = "Setting", icon = icon("dashboard")),
      hr(),
      h3("Results"),
      menuItem("Case summary", tabName = "Summarizedbymutationpattern", icon = icon("th")),
      menuItem("Oncoprint", icon = icon("th"),
               hr(),
               p("Figures"),
               menuSubItem("Oncoprint", tabName = "Oncoprint", icon = icon("angle-right")),
               menuSubItem("Lollipop plot", tabName = "Lolliplotfortheselectedgene", icon = icon("angle-right")),
               p("Downloadable table"),
               menuSubItem("Table of clinical and mutation information per patient", tabName = "Tableofclinicalandmutationinformationperpatient", icon = icon("angle-right")),
               hr()
      ),
      menuItem("Mutual exclusivity", tabName = "Mutualexclusivity", icon = icon("th")),
      menuItem("Variant rate by histology", tabName = "Variantbyhistology", icon = icon("th")),
      menuItem("Mutation and treatment option", icon = icon("th"),
               hr(),
               p("Mutation-based clustering"),
               menuSubItem("Basic data", tabName = "Basicdata", icon = icon("angle-right")),
               menuSubItem("Frequency of patients with targeted therapy", tabName = "Frequencyofpatientswithtargetedtherapy", icon = icon("angle-right")),
               menuSubItem("UMAP clustering based on mutations", tabName = "Clusterandhistologyrelationship", icon = icon("angle-right")),
               menuSubItem("Heterogeneity within histologic types", tabName = "Heterogeneitywithinhistologictypes", icon = icon("angle-right"))
      ),
      menuItem("Survival after CGP", icon = icon("th"),
               hr(),
               p("Survival analysis"),

               menuSubItem(
                 "Recommended therapy (competing risks)",
                 tabName = "Survival_CGP_summary",
                 icon = icon("angle-right")
               ),

               menuSubItem("Survival and clinical information",
                           tabName = "SurvivalafterCGP",
                           icon = icon("angle-right")),
               menuSubItem("Custom survival analysis", tabName = "SurvivalandtreatmentafterCGP", icon = icon("angle-right")),
               menuSubItem("Survival and mutations, forest plot", tabName = "SurvivalafterCGPandmutationsforestplot", icon = icon("angle-right")),
               menuSubItem("Hazard ratio", tabName = "HazardratioforsurvivalafterCGP_1", icon = icon("angle-right")),
               menuSubItem("Survival period and treatment reach rate", tabName = "Survival_treatment_reach", icon = icon("angle-right")),
               hr()
      ),
      menuItem("CGP benefit prediction", icon = icon("th"),
               hr(),
               p("Factors leading to treatment"),
               menuSubItem("Nomogram", tabName = "FactorsleadingtoTreatmentpre-CGPNomogram", icon = icon("angle-right")),
               menuSubItem("Odds ratio", tabName = "FactorsleadingtoTreatmentpre-CGPOddsratio", icon = icon("angle-right")),
               menuSubItem("Decision curve", tabName = "FactorsleadingtoTreatmentdecisioncurve", icon = icon("angle-right")),
               menuSubItem("ROC curve of nomogram", tabName = "ROCnomogram", icon = icon("angle-right")),
               menuSubItem("Competing risks analysis",
                           tabName = "CGP_competing_risk",
                           icon = icon("angle-right")),
               hr(),
               p("Prediction for your data"),
               menuSubItem("Input data", tabName = "Input_data", icon = icon("th")),
               hr()
      ),
      menuItem("Overall survival with risk-set adjustment", icon = icon("th"),
               hr(),
               p("Settings for following analyses"),
               menuSubItem("Survival and clinical information", tabName = "SurvivalandtreatmentafterCTx", icon = icon("angle-right")),
               hr(),
               p("Survival analysis"),
               menuSubItem("Custom survival analysis", tabName = "SurvivalandtreatmentafterCTx2", icon = icon("angle-right")),
               menuSubItem("Frequent variants and survival", tabName = "Geneticvariantsandsurvivalforestplot2", icon = icon("angle-right")),
               menuSubItem("Diagnosis and survival", tabName = "Diagnosisandsurvivalforestplot2", icon = icon("angle-right")),
               menuSubItem("Mutational cluster and survival", tabName = "DiagnosisandsurvivalKM-curve2", icon = icon("angle-right")),
               menuSubItem("Hazard ratio for survival after CTx", tabName = "HazardratioforsurvivalafterCTx_1", icon = icon("angle-right")),
               hr()
      ),
      menuItem("Survival after CTx with Bayesian inference", icon = icon("th"),
               hr(),
               menuSubItem("Survival corrected for left-truncation bias", tabName = "Survivalcorrectedforleft-truncationbias", icon = icon("angle-right")),
               menuSubItem("Custom survival analysis", tabName = "BayesCustom", icon = icon("angle-right")),
               menuSubItem("Genetic variants and survival", tabName = "GeneticvariantsandsurvivalKM-curve", icon = icon("angle-right")),
               menuSubItem("Diagnosis and survival", tabName = "DiagnosisandsurvivalKM-curve", icon = icon("angle-right")),
               hr()
      ),
      menuItem("Survival after CTx with control cohort data (experimental)", icon = icon("th"),
               hr(),
               menuSubItem("Custom survival analysis", tabName = "ControlCustom", icon = icon("angle-right")),
               menuSubItem("Simulation Study", tabName = "Simulation_Study", icon = icon("angle-right")),
               # menuSubItem("Copula model", tabName = "Copula_Model", icon = icon("angle-right")),
               hr()
      ),
      menuItem("Bias correction simulation", tabName = "SurvivalSimurationKMCurve", icon = icon("th")),
      menuItem("Drug response", icon = icon("th"),
               hr(),
               p("Settings for following analyses"),
               menuSubItem("Settings", tabName = "Drugusebylineoftreatment", icon = icon("angle-right")),
               hr(),
               p("Summary Tables"),
               menuSubItem("Selected drugs", tabName = "UseofdesignatedlinesanddrugswithToTinformationbymutationpattern", icon = icon("angle-right")),
               menuSubItem("Drug usage data", tabName = "Drugperpatient", icon = icon("angle-right")),
               hr(),
               p("Treatment time"),
               menuSubItem("Treatment time and clinical information", tabName = "Timeontreatmentandpre-treatmentforthespecifiedtreatmentscatterplot", icon = icon("angle-right")),
               menuSubItem("Treatment time comparison", tabName = "ToT_interactive", icon = icon("angle-right")),
               menuSubItem("Treatment time by gene mutation cluster", tabName = "TimeontreatmentbygenemutationclusterKM-curve", icon = icon("angle-right")),
               menuSubItem("Treatment time by mutated genes", tabName = "Timeontreatmentbymutatedgenesforestplot", icon = icon("angle-right")),
               menuSubItem("Treatment time on treatment and mutations of interest", tabName = "TimeontreatmentandmutationsofinterestKM-curve", icon = icon("angle-right")),
               menuSubItem("Hazard ratio on time on treatment - genes", tabName = "Hazardratioontimeontreatment_1", icon = icon("angle-right")),
               menuSubItem("Hazard ratio on time on treatment - clusters", tabName = "Hazardratioontimeontreatment_2", icon = icon("angle-right")),
               menuSubItem("Volcano plot for treatment time, hazard ratio", tabName = "VolcanoPlot_ToT_1", icon = icon("angle-right")),
               hr(),
               p("Response rate"),
               menuSubItem("Volcano plot for objective response rate", tabName = "VolcanoPlotORR_1", icon = icon("angle-right")),
               menuSubItem("Odds ratio on objective response rate - genes", tabName = "Oddsratioonobjectiveresponserate_1", icon = icon("angle-right")),
               menuSubItem("Odds ratio on objective response rate - clusters", tabName = "Oddsratioonobjectiveresponserate_2", icon = icon("angle-right")),
               menuSubItem("Odds ratio on disease control rate", tabName = "Oddsratioondiseasecontrolrate", icon = icon("angle-right")),
               menuSubItem("Factors for response rate", tabName = "MutatedgenesandRECIST", icon = icon("angle-right")),
               hr(),
               p("Adverse effect"),
               menuSubItem("Volcano plot for adverse effect", tabName = "VolcanoPlotORR_1_AE", icon = icon("angle-right")),
               menuSubItem("Odds ratio on adverse effect - genes", tabName = "Oddsratioonobjectiveresponserate_1_AE", icon = icon("angle-right")),
               menuSubItem("Odds ratio on adverse effect - clusters", tabName = "Oddsratioonobjectiveresponserate_2_AE", icon = icon("angle-right")),
               menuSubItem("Cumulative incidence of adverse effect", tabName = "Cumulative_incidence_AE", icon = icon("angle-right")),
               hr(),
               p("Survival after drug initiation date"),
               menuSubItem("Survival and drug", tabName = "Survival_drug", icon = icon("angle-right"))
      ),
      hr(),
      h3("Instruction"),
      menuItem("About FELIS (in Japanese)", tabName = "Instruction", icon = icon("th")),
      menuItem("About FELIS (in English)", tabName = "Instruction_Eng", icon = icon("th")),
      menuItem("Tips (in Japanese)", tabName = "Tips", icon = icon("th")),
      menuItem("Tips (in English)", tabName = "Tips_Eng", icon = icon("th")),
      hr()
    )
  ),
  ## Body content
  dashboardBody(
    # hr(),
    useShinyjs(),
    tags$head(
      tags$style(HTML("
        /* 既存のCSS */
        .main-header {
          height: 30px;
          line-height: 30px;
          z-index: 1000;
        }
        .main-header .logo {
          height: 30px;
          line-height: 30px;
        }
        .navbar {
          min-height: 30px;
        }

        #logout_button {
          transition: background-color 0.3s;
          margin: 0;
          padding: 2px 8px;
          height: 20px;
          font-size: 12px;
          margin-bottom: 0 !important;
        }
        #memory-widget {
          margin: 1;
          padding: 2px 8px;
          height: 22px;
          font-size: 12px;
          margin-bottom: 0 !important;
          pointer-events: none !important;
          user-select: none !important;
        }

        /* レスポンシブ対応 */
        @media (max-width: 768px) {
          #memory-widget {
            font-size: 10px !important;
            padding: 6px 8px !important;
          }
        }

        .sidebar-toggle {
          height: 30px;
          padding-top: 1px !important;
          margin-bottom: 0 !important;
          padding-bottom: 0 !important;
          margin-top: 0 !important;
        }
        .sidebar-menu li a {
          white-space: normal;
          word-wrap: break-word;
          overflow-wrap: break-word;
          line-height: 1.5;
        }
        .sidebar-menu {
          word-wrap: break-word;
        }
        .main-sidebar {
          position: fixed;
          margin-top: 0px;
          left: 0;
          height: calc(100vh - 20px);
          width: 230px;
          overflow-y: auto;
          overflow-x: hidden;
          scrollbar-width: none;
          scroll-behavior: smooth;
        }
        .sidebar {
          height: 100%;
          overflow-y: auto;
          overflow-x: hidden;
        }
        .sidebar-menu {
          margin-top: 0px;
        }
        .content-wrapper, .right-side, .content {
          position: fixed;
          top: 0px;
          left: 230px;
          margin-top: 30px;
          padding-top: 0px;
          overflow-y: auto;
          height: calc(100vh - 0px);
          width: calc(100% - 230px);
          background-color: #ebf1fc;
        }
        .sidebar-collapse .content-wrapper,
        .sidebar-collapse .right-side,
        .sidebar-collapse .content {
          left: 0px !important;
          width: calc(100% - 0px) !important;
        }

        .sidebar-collapse .main-sidebar {
          width: 0px !important;
        }

        .content-wrapper:hover::-webkit-scrollbar {
          width: 8px;
        }
        .content-wrapper:hover::-webkit-scrollbar-thumb {
          background-color: #888;
          border-radius: 4px;
          border: 2px solid white;
        }
        .main-header .navbar .nav > li {
          margin: 0 !important;
          padding: 0 !important;
        }
        .main-header .sidebar-toggle:before {
          content: '\\e068';
        }
        .main-header .navbar-nav {
          margin: 0 !important;
        }
        .main-header .navbar-nav > li {
          margin: 0 !important;
          padding: 0 !important;
        }
      "))
    ),
    # JavaScript
    tags$script(src = "felis-src/jszip.min.js"),
    tags$script(HTML("
    Shiny.addCustomMessageHandler('updateMemoryWidget', function(data) {
      $('#memory-text').text(data.text);
    });
    function confirmDownload(elementId, fileLabel) {
      var message = 'Please manage according to the personal information handling rules\\n=================================\\nPlease comply with the contents of the Agreement on Utilization of C-CAT Data and the service specification conformity disclosure of/for C-CAT Research-Use Portal site, and handle it properly.\\n=================================\\nBe careful not to leave the downloaded file on your computer';

      if (confirm(message)) {

        // [追加] 通知を /@@/api/writelog に送る
        fetch(window.location.origin + '/@@/api/writelog', {
          method: 'POST',
          headers: { 'Content-Type': 'application/json' },
          body: JSON.stringify({
            // メッセージ内容が 'csv file' のため 'csv' を指定
            type: 'csv',
            time: new Date().toISOString(),
            message: fileLabel
          })
        }).catch(err => console.error('Download log fetch error:', err));

        // 本来のクリック（ダウンロード）動作
        document.getElementById(elementId).click();
      }
    }
    window.addEventListener('unload', function (e) {
     // リロード中は confirm が表示されるので、キャンセルされた場合は GETしない
     if (confirm('Are you closing the window? Click Cancel if you are reloading.')) {
       Shiny.setInputValue('browser_closed', true, {priority: 'event'});
     }
    });
    ")),
    tabItems(
      tabItem(
        tabName = "Setting",
        div(
          class = "felis-settings",
          tags$style(HTML("
            .felis-settings {
              --settings-accent: #08665f;
              --settings-ink: #183140;
              --settings-muted: #4b616e;
              --settings-line: #d9e4e8;
              max-width: 1160px;
              margin: 0 auto 28px;
              color: var(--settings-ink);
            }
            .felis-settings .settings-intro {
              padding: 25px 28px;
              margin-bottom: 24px;
              border: 1px solid #cfe1e2;
              border-radius: 12px;
              background: linear-gradient(120deg, #eff8f5, #f4f8fa 78%);
            }
            .felis-settings .settings-intro h2 {
              margin: 0 0 9px;
              font-size: 28px;
              font-weight: 650;
              letter-spacing: -.02em;
            }
            .felis-settings .settings-intro p,
            .felis-settings .settings-step-heading p {
              margin: 0;
              color: var(--settings-muted);
              line-height: 1.55;
            }
            .felis-settings .settings-workflow {
              display: grid;
              grid-template-columns: repeat(3, minmax(0, 1fr));
              gap: 8px;
              margin: 20px 0 0;
              padding: 0;
              list-style: none;
            }
            .felis-settings .settings-workflow a {
              display: flex;
              align-items: center;
              gap: 8px;
              height: 100%;
              min-height: 43px;
              padding: 8px 10px;
              color: var(--settings-ink);
              background: #fff;
              border: 1px solid var(--settings-line);
              border-radius: 7px;
              font-weight: 600;
            }
            .felis-settings .settings-workflow a:hover {
              color: var(--settings-accent);
              border-color: var(--settings-accent);
              text-decoration: none;
            }
            .felis-settings .settings-workflow a:focus-visible,
            .felis-settings .settings-advanced summary:focus-visible,
            .felis-settings .settings-results .btn:focus-visible {
              outline: 2px solid var(--settings-accent);
              outline-offset: 3px;
            }
            .felis-settings .settings-workflow span,
            .felis-settings .settings-step-number {
              display: inline-grid;
              place-items: center;
              flex: none;
              width: 25px;
              height: 25px;
              border-radius: 50%;
              background: #e6f3ef;
              color: var(--settings-accent);
              font-weight: 700;
            }
            .felis-settings .settings-step {
              scroll-margin-top: 14px;
              margin-bottom: 20px;
            }
            .felis-settings .settings-step-heading {
              display: flex;
              align-items: flex-start;
              gap: 12px;
              margin: 0 0 15px;
            }
            .felis-settings .settings-step-number {
              width: 33px;
              height: 33px;
            }
            .felis-settings .settings-step-heading h3 {
              margin: 2px 0 4px;
              font-size: 20px;
              font-weight: 650;
            }
            .felis-settings .settings-card {
              padding: 18px 20px;
              margin-bottom: 14px;
              background: #fff;
              border: 1px solid var(--settings-line);
              border-radius: 9px;
              box-shadow: 0 1px 2px rgba(24, 49, 64, .05);
            }
            .felis-settings .settings-card h4 {
              margin: 0 0 7px;
              font-size: 16px;
              font-weight: 650;
            }
            .felis-settings .settings-card .settings-subheading {
              padding-top: 16px;
              margin-top: 18px;
              border-top: 1px solid var(--settings-line);
            }
            .felis-settings .settings-description {
              color: var(--settings-muted);
              margin-bottom: 14px;
              line-height: 1.5;
            }
            .felis-settings .settings-results {
              padding: 16px 18px;
              border: 1px solid #cfe1e2;
              border-radius: 9px;
              background: #f1f8f6;
            }
            .felis-settings .settings-results .btn {
              background: var(--settings-accent);
              border-color: var(--settings-accent);
              font-weight: 600;
            }
            .felis-settings .settings-results .btn:hover { background: #064d49; }
            .felis-settings .settings-advanced {
              border: 1px solid var(--settings-line);
              border-radius: 9px;
              background: #f5f8fa;
            }
            .felis-settings .settings-advanced summary {
              display: flex;
              align-items: center;
              gap: 12px;
              min-height: 54px;
              padding: 12px 16px;
              cursor: pointer;
              list-style: none;
              border-radius: 9px;
            }
            .felis-settings .settings-advanced summary::-webkit-details-marker { display: none; }
            .felis-settings .settings-advanced summary:hover { background: #eaf1f3; }
            .felis-settings .settings-advanced-icon {
              width: 12px;
              text-align: center;
              color: var(--settings-accent);
            }
            .felis-settings .settings-advanced[open] .settings-advanced-icon { transform: rotate(90deg); }
            .felis-settings .settings-advanced-label { display: block; font-size: 15px; font-weight: 650; }
            .felis-settings .settings-advanced-description { color: var(--settings-muted); font-size: 12px; }
            .felis-settings .settings-advanced-body { padding: 2px 14px 0; }
            @media (max-width: 767px) {
              .felis-settings .settings-intro { padding: 17px; }
              .felis-settings .settings-workflow { grid-template-columns: 1fr; }
              .felis-settings .settings-card { padding: 14px; }
            }
          ")),
          div(
            class = "settings-intro",
            h2("Analysis settings"),
            if (CCAT_FLAG) {
              p(lang = "ja", "前処理済みのC-CAT全症例データから、解析する対象を選べます。")
            } else {
              p(lang = "ja", "ローカルでは、最初に既存データを選ぶか、症例・レポートファイルを読み込みます。")
            },
            tags$nav(
              `aria-label` = "Analysis workflow",
              tags$ol(
                class = "settings-workflow",
                tags$li(tags$a(href = "#settings-cohort", span("1"), "Select cases")),
                tags$li(tags$a(href = "#settings-options", span("2"), "Set analysis options")),
                tags$li(tags$a(href = "#settings-results", span("3"), "Review results"))
              )
            )
          ),
          if (!CCAT_FLAG) {
            fluidRow(
              settings_card(
                "Local data",
                NULL,
                conditionalPanel(
                  condition = sprintf(tolower(!CCAT_FLAG)),
                  box(
                    title = "File import",
                    status = "primary",
                    solidHeader = TRUE,
                    collapsible = TRUE,
                    collapsed = TRUE,
                    width = 6,

                    tags$h5("Case and variant data"),
                    tags$ul(lang = "ja",
                      tags$li("Analyze with new dataset をNoにすると全症例、または前回解析症例があれば取り込まれます"),
                      tags$li("Yesにすると、アップロードしたCSVファイルをインポートします")
                    )
                  ),
                  htmlOutputWithPopover(
                    "select_new_analysis",
                    "既存のデータか新規データかを選択して解析",
                    "Yesの場合、ファイルをアップロードして解析します"
                  )
                ),
                conditionalPanel(
                  condition = sprintf("input.new_analysis == 'Yes, input new csv files' && %s", tolower(!CCAT_FLAG)),
                  div(
                    strong("Required: C-CAT data files (zipped files are acceptable)"),
                    actionButton("help_ccat", "",
                                 icon = icon("question-circle"),
                                 class = "help-icon",
                                 style = "border: none; background: transparent;"),
                    bsPopover("help_ccat",
                              title = "C-CAT データファイルについて",
                              content = "C-CAT（がんゲノム情報管理センター）から提供されるデータファイルをアップロードしてください。ZIPファイル形式でも対応しています。",
                              placement = "bottom",
                              trigger = "hover")
                  ),
                  fileInput(
                    inputId = "clinical_files",
                    label = div("Choose case CSV Files",
                                actionButton("help_clinical_files", "",
                                             icon = icon("question-circle"),
                                             class = "help-icon",
                                             style = "border: none; background: transparent;")
                    ),
                    multiple = TRUE
                  ),
                  bsPopover("help_clinical_files",
                            title = "症例CSVファイル",
                            content = "患者の臨床情報が含まれるCSVファイルを選択してください。複数ファイルの選択が可能です。ファイル形式：CSV、文字エンコーディング：UTF-8推奨",
                            placement = "bottom",
                            trigger = "hover"),
                  fileInput(
                    inputId = "report_files",
                    label = div("Choose report CSV Files",
                                actionButton("help_report_files", "",
                                             icon = icon("question-circle"),
                                             class = "help-icon",
                                             style = "border: none; background: transparent;")
                    ),
                    multiple = TRUE
                  ),
                  bsPopover("help_report_files",
                            title = "レポートCSVファイル",
                            content = "解析レポートデータが含まれるCSVファイルを選択してください。症例データと対応するレポートファイルをアップロードしてください。",
                            placement = "top",
                            trigger = "hover"),
                  br(),
                  downloadButton('download_test_clinical_data', 'Download sample clinical data'),
                  br(),
                  br(),
                  downloadButton('download_test_report_data', 'Download sample report data'),
                  br(),
                  hr()
                )
              )
            )
          },
          settings_step(
            "settings-cohort", 1, "Select cases",
            "まず臓器・組織型を選び、必要に応じて臨床条件で絞り込みます。全症例を確認する場合は初期設定のまま進みます。",
            fluidRow(
              settings_card(
                "Cancer type and histology",
                "OncoTreeの臓器グループを選ぶと、対応する詳細組織型が表示されます。臓器・組織型は、選択を空にするとその項目で絞り込みません。",
                htmlOutput("select_organ"),
                htmlOutput("select_histology"),
                htmlOutput("select_histology_detail"),
                htmlOutput("select_minimum_pts"),
                p(
                  class = "settings-description", lang = "ja",
                  "詳細組織型を使う場合、指定した最小症例数に満たない組織型は、対応するOncoTree臓器グループにまとめられます。"
                )
              ),
              settings_card(
                "Clinical filters",
                "性別、年齢、パネル、C-CAT登録年、診断時ステージなどで対象症例を絞り込みます。",
                fluidRow(
                  column(6, htmlOutput("select_sex"), htmlOutput("select_panel")),
                  column(6, htmlOutput("select_year"), htmlOutput("select_stage"))
                ),
                htmlOutput("select_age"),
                fluidRow(
                  column(6, htmlOutput("select_PS")),
                  column(6, htmlOutput("select_smoking"))
                ),
                p(
                  class = "settings-description", lang = "ja",
                  "「Unknown」と登録された症例を含めたい場合は、該当項目の「Unknown」を選択したままにします。"
                )
              )
            )
          ),
          settings_step(
            "settings-options", 2, "Set analysis options",
            "注目遺伝子や結果のまとめ方を変える場合に設定します。初期設定で進む場合は手順3へ進みます。",
            fluidRow(
              settings_card(
                "Genes and case selection",
                "注目遺伝子はOncoprintなどの結果で優先されます。変異の有無で症例を絞るには、遺伝子セットと症例選択の条件を指定します。",
                htmlOutput("select_gene"),
                htmlOutput("select_gene_group_1"),
                htmlOutput("select_gene_group_2"),
                htmlOutput("select_gene_group_analysis"),
                h4(class = "settings-subheading", "Variant groups within one gene"),
                p(
                  class = "settings-description", lang = "ja",
                  "遺伝子を1つ選び、同じホットスポットやドメインなど、まとめて解析する変異を指定します。"
                ),
                htmlOutput("select_special_gene"),
                htmlOutput("select_special_gene_mutation_1"),
                htmlOutput("select_special_gene_mutation_1_name"),
                htmlOutput("select_special_gene_mutation_2"),
                htmlOutput("select_special_gene_mutation_2_name"),
                htmlOutput("select_special_gene_annotation"),
                htmlOutput("select_special_gene_independent")
              ),
              settings_card(
                "Age groups and variant interpretation",
                "結果に表示する年齢群と、解析対象とする変異の種類を設定します。",
                htmlOutput("select_mid_age"),
                p(
                  class = "settings-description", lang = "ja",
                  "ここで指定する年齢は群分けの境界です。対象年齢を絞り込む場合は、Clinical filtersの年齢範囲を変更します。"
                ),
                htmlOutput("select_TMB_threshold"),
                htmlOutput("select_patho"),
                htmlOutput("select_T_N"),
                htmlOutput("select_fusion"),
                htmlOutput("select_amplification")
              )
            )
          ),
          settings_step(
            "settings-results", 3, "Review results",
            "Case summaryで対象症例を確認し、続けてサイドバーのResultsから目的の解析を開きます。",
            div(
              class = "settings-results",
              actionButton(
                "settings_open_case_summary",
                "Open Case summary",
                icon = icon("arrow-right"),
                class = "btn-primary"
              )
            )
          ),
          tags$details(
            id = "settings-advanced",
            class = "settings-advanced",
            tags$summary(
              span(class = "settings-advanced-icon", `aria-hidden` = "true", icon("angle-right")),
              span(
                span(class = "settings-advanced-label", "Advanced settings"),
                span(class = "settings-advanced-description", lang = "ja", "組織型グループ、クラスタリング、生存解析など")
              )
            ),
            div(
              class = "settings-advanced-body",
              fluidRow(
                settings_card(
                  "Custom histology groups",
                  "詳細組織型を使う場合、ひとまとめにする組織型を選び、結果に表示するグループ名を指定します。",
                  htmlOutput("select_histology_group_1"),
                  htmlOutput("select_histology_group_1_name"),
                  htmlOutput("select_histology_group_2"),
                  htmlOutput("select_histology_group_2_name"),
                  htmlOutput("select_histology_group_3"),
                  htmlOutput("select_histology_group_3_name"),
                  htmlOutput("select_histology_group_4"),
                  htmlOutput("select_histology_group_4_name")
                ),
                settings_card(
                  "Automatic analyses",
                  "自動解析する遺伝子数、クラスタリングの対象集団、CGP benefit analysisで使うエビデンスレベルを設定します。",
                  htmlOutput("select_gene_no"),
                  htmlOutput("select_clustering"),
                  htmlOutput("select_eps"),
                  htmlOutput("select_evidence_level"),
                  htmlOutput("select_intermediate_file")
                )
              ),
              fluidRow(
                settings_card(
                  "Survival and biomarkers",
                  "制限平均生存時間（RMST）の評価時点と、追加解析するバイオマーカーを指定します。",
                  htmlOutput("select_RMST_CGP"),
                  htmlOutput("select_RMST_CTx"),
                  htmlOutput("select_RMST_drug"),
                  htmlOutput("select_MSI"),
                  htmlOutput("select_MMR"),
                  htmlOutput("select_HER2"),
                  htmlOutput("select_PD_L1")
                ),
                settings_card(
                  "Treatment and prediction analyses",
                  "追加の治療関連解析や、CGPの治療到達予測に使う機械学習の設定を変更します。",
                  htmlOutput("select_AE_analysis"),
                  htmlOutput("select_machine_learning"),
                  htmlOutput("select_importance"),
                  htmlOutput("select_drug_volcano"),
                  htmlOutput("select_volcano_pathology")
                )
              ),
              if (!CCAT_FLAG) {
                fluidRow(
                  conditionalPanel(
                    condition = sprintf(tolower(!CCAT_FLAG)),
                    column(3,
                         strong("Option files"),
                         hr(),
                         fileInput(inputId = "ID_histology",
                                   label = "Correspondence table between ID and histology (CSV)",
                                   multiple = TRUE,
                                   accept = c(
                                     "text/csv",
                                     "text/comma-separated-values,text/plain",
                                     ".csv")
                         ),
                         "Specify the ID of the patient whose diagnosis you want to correct and the modified histology.",
                         br(),
                         br(),
                         downloadButton('download_ID_histology', 'Download CSV file template'),
                         br(),
                         br(),
                         hr(),
                         fileInput(inputId = "ID_drug",
                                   label = "Correspondence table between ID and drug information (CSV)",
                                   multiple = TRUE,
                                   accept = c(
                                     "text/csv",
                                     "text/comma-separated-values,text/plain",
                                     ".csv")
                         ),
                         "To analyze only the drug after curation",
                         br(),
                         br(),
                         downloadButton('download_ID_drug_pre_CGP', 'Download CSV template (before CGP)'),
                         br(),
                         br(),
                         downloadButton('download_ID_drug_post_CGP', 'Download CSV template (after CGP)'),
                         br(),
                         br(),
                         hr(),
                         fileInput(inputId = "drug_rename",
                                   label = "Correspondence table for drug renaming (CSV)",
                                   multiple = TRUE,
                                   accept = c(
                                     "text/csv",
                                     "text/comma-separated-values,text/plain",
                                     ".csv")
                         ),
                         "To analyze similar drugs together by renaming the drugs",
                         br(),
                         "Reclassified as molecular targeted therapies, immune checkpoint inhibitors, etc.",
                         br(),
                         "Drugs are listed in ABC order, separated by commas",
                         br(),
                         br(),
                         downloadButton('download_drug_rename', 'Download CSV template'),
                         br(),
                         br(),
                         fileInput(inputId = "drug_combination_rename",
                                   label = "Correspondence table for drug combination renaming (CSV)",
                                   multiple = TRUE,
                                   accept = c(
                                     "text/csv",
                                     "text/comma-separated-values,text/plain",
                                     ".csv")
                         ),
                         "To rename drug combinations to groups",
                         br(),
                         "Reclassified as molecular targeted therapies, immune checkpoint inhibitors, etc.",
                         br(),
                         "Drugs are listed in ABC order, separated by commas",
                         br(),
                         br(),
                         downloadButton('download_drug_combination_rename', 'Download CSV template'),
                         br(),
                         br()
                    )
                  ),
                  conditionalPanel(
                    condition = sprintf(tolower(!CCAT_FLAG)),
                    column(3,
                         strong("Option files"),
                         hr(),
                         fileInput(inputId = "mutation_rename",
                                   label = "Correspondence table for mutation renaming (CSV)",
                                   multiple = TRUE,
                                   accept = c(
                                     "text/csv",
                                     "text/comma-separated-values,text/plain",
                                     ".csv")
                         ),
                         "To analyze similar mutations together by renaming mutations",
                         br(),
                         "Reclassified as Exon 19 mutation, Exon 20 mutation, gene amplification, etc.",
                         br(),
                         "'Other' if there is an unspecified mutation in the designated gene",
                         br(),
                         br(),
                         downloadButton('download_mutation_rename', 'Download CSV template'),
                         br(),
                         br(),
                         hr(),
                         fileInput(inputId = "reaanotation",
                                   label = "Correspondence table for mutation reannotation (CSV)",
                                   multiple = TRUE,
                                   accept = c(
                                     "text/csv",
                                     "text/comma-separated-values,text/plain",
                                     ".csv")
                         ),
                         "To reannotate variants",
                         br(),
                         "F: pathogenic variants, G: neutral variants",
                         br(),
                         br(),
                         downloadButton('download_reannotation', 'Download CSV template'),
                         br(),
                         br(),
                         hr(),
                         fileInput(inputId = "histology_rename",
                                   label = "Correspondence table of histological type renaming (CSV)",
                                   multiple = TRUE,
                                   accept = c(
                                     "text/csv",
                                     "text/comma-separated-values,text/plain",
                                     ".csv")
                         ),
                         "To analyze similar tissue types together by renaming them",
                         br(),
                         "Reclassified as differentiated gastric cancer, undifferentiated gastric cancer, etc.",
                         br(),
                         br(),
                         downloadButton('download_histology_rename', 'Download CSV template'),
                         br(),
                         br(),
                         hr(),
                         fileInput(inputId = "regimen_rename",
                                   label = "Correspondence table for drug renaming based on regimen (CSV)",
                                   multiple = TRUE,
                                   accept = c(
                                     "text/csv",
                                     "text/comma-separated-values,text/plain",
                                     ".csv")
                         ),
                         "Provide the drug name if the drug name is unknown and the regimen is known.",
                         br(),
                         "Conversion from MAP therapy to 'Cisplatin,Doxorubicin,Methotrexate'",
                         br(),
                         br(),
                         downloadButton('download_regimen_rename', 'Download CSV template'),
                         br(),
                         br()
                    )
                  )
                )
              }
            )
          )
        )
      ),
      tabItem(
        tabName = "Summarizedbymutationpattern",
        div(
          class = "felis-case-summary",
          tags$style(HTML("
            .felis-case-summary {
              --summary-accent: #08665f;
              --summary-ink: #183140;
              --summary-muted: #4b616e;
              --summary-line: #d9e4e8;
              max-width: 1160px;
              margin: 0 auto 26px;
              color: var(--summary-ink);
            }
            .felis-case-summary .case-summary-heading {
              display: flex;
              align-items: center;
              justify-content: space-between;
              flex-wrap: wrap;
              gap: 10px;
              margin-bottom: 14px;
            }
            .felis-case-summary h2 { margin: 0; font-size: 28px; font-weight: 650; }
            .felis-case-summary h3 { margin: 0 0 10px; font-size: 16px; font-weight: 650; }
            .felis-case-summary .case-summary-overview {
              display: grid;
              grid-template-columns: minmax(140px, 190px) minmax(0, 1fr);
              gap: 20px;
              padding: 19px;
              margin-bottom: 16px;
              border: 1px solid #cfe1e2;
              border-radius: 12px;
              background: #f1f8f6;
            }
            .felis-case-summary .case-summary-count {
              display: grid;
              align-content: start;
              gap: 3px;
              padding: 2px 14px 2px 0;
              border-right: 1px solid #cfe1e2;
            }
            .felis-case-summary .case-summary-count strong {
              font-size: clamp(27px, 4vw, 44px);
              line-height: 1.12;
              font-variant-numeric: tabular-nums;
              color: var(--summary-accent);
            }
            .felis-case-summary .case-summary-count span:last-child,
            .felis-case-summary .case-summary-note { color: var(--summary-muted); font-size: 12px; }
            .felis-case-summary .case-summary-filters { min-width: 0; padding-top: 2px; }
            .felis-case-summary .case-summary-filters dl {
              display: grid;
              grid-template-columns: repeat(auto-fit, minmax(145px, 1fr));
              gap: 8px;
              margin: 0;
            }
            .felis-case-summary .case-summary-filter {
              min-width: 0;
              padding: 8px 10px;
              border: 1px solid var(--summary-line);
              border-radius: 7px;
              background: #fff;
              overflow-wrap: anywhere;
            }
            .felis-case-summary .case-summary-filter dt {
              margin-bottom: 2px;
              color: var(--summary-muted);
              font-size: 12px;
            }
            .felis-case-summary .case-summary-filter summary { cursor: pointer; }
            .felis-case-summary .case-summary-filter-values { margin-top: 5px; }
            .felis-case-summary .case-summary-empty { margin: 10px 0 0; }
            .felis-case-summary .case-summary-pending,
            .felis-case-summary .case-summary-controls {
              padding: 16px 18px;
              margin-bottom: 14px;
              border: 1px solid var(--summary-line);
              border-radius: 9px;
              background: #fff;
            }
            .felis-case-summary .case-summary-table {
              max-width: 100%;
              overflow-x: auto;
            }
            .felis-case-summary .case-summary-note { margin-top: 14px; }
            @media (max-width: 767px) {
              .felis-case-summary .case-summary-overview {
                grid-template-columns: minmax(0, 1fr);
                gap: 12px;
                padding: 14px;
              }
              .felis-case-summary .case-summary-count {
                padding-bottom: 10px;
                border-right: 0;
                border-bottom: 1px solid #cfe1e2;
              }
              .felis-case-summary .case-summary-filters dl {
                grid-template-columns: repeat(auto-fit, minmax(min(100%, 145px), 1fr));
              }
            }
          ")),
          div(
            class = "case-summary-heading",
            h2("Case summary"),
            actionButton("case_summary_edit_settings", "Back to Settings", icon = icon("arrow-left"))
          ),
          uiOutput("case_summary_selection"),
          div(
            class = "case-summary-controls",
            h3("Summary table options"),
            fluidRow(
              column(4,
                     htmlOutput("select_table_summary"),
                     htmlOutput("select_table_summary_1_gene_group_1"),
                     htmlOutput("select_table_summary_1_gene_group_2")),
              column(4,
                     htmlOutput("select_table_summary_no"),
                     htmlOutput("select_table_summary_layout")),
              column(4, actionButton("summary_base_reload", "Refresh summary", icon = icon("rotate-right")))
            )
          ),
          div(class = "case-summary-table", gt_output("table_summary_1")),
          p(class = "case-summary-note",
            paste("Table. Characteristics for selected patients.",
                  "The present, retrospective cohort study was performed with clinicogenomic,",
                  "real-world data on the patients who were registered in the C-CAT database",
                  "from June 1, 2019. The patients were registered by hospitals throughout Japan",
                  "and provided written informed consent to the secondary use of their clinicogenomic",
                  "data for research."))
        )
      ),
      tabItem(
        tabName = "Oncoprint",
        div(
          class = "felis-case-summary felis-oncoprint",
          tags$style(HTML("
            .felis-oncoprint .oncoprint-controls {
              display: grid;
              grid-template-columns: repeat(3, minmax(0, 1fr));
              gap: 20px;
              margin: 16px 0;
            }
            .felis-oncoprint .oncoprint-card {
              background: white;
              border: 1px solid var(--summary-line);
              border-radius: 10px;
              min-width: 0;
              padding: 16px;
            }
            .felis-oncoprint .oncoprint-help {
              color: var(--summary-muted);
              font-size: 13px;
              margin: 6px 0 10px;
            }
            .felis-oncoprint .oncoprint-card .form-group { margin-bottom: 10px; }
            .felis-oncoprint .oncoprint-rows > summary {
              font-weight: 650;
              cursor: pointer;
            }
            .felis-oncoprint .oncoprint-genes { display: flex; flex-wrap: wrap; gap: 6px; }
            .felis-oncoprint .oncoprint-genes button {
              background: #ecf6f4;
              border: 1px solid #c4dfd9;
              border-radius: 6px;
              color: var(--summary-accent);
              cursor: grab;
              padding: 4px 9px;
            }
            .felis-oncoprint .oncoprint-plot { margin-top: 16px; overflow-x: auto; }
            @media (max-width: 900px) {
              .felis-oncoprint .oncoprint-controls { grid-template-columns: 1fr; gap: 10px; }
            }
          ")),
          tags$script(HTML("
            $(document).on('dragstart dragover drop dragend keydown', '.oncoprint-genes button', function(event) {
              const list = this.parentNode;
              const transfer = event.originalEvent.dataTransfer;
              if (event.type === 'dragstart') {
                this.dataset.dragging = 'true';
                transfer.effectAllowed = 'move';
                transfer.setData('text/plain', this.textContent);
              } else if (event.type === 'dragover') {
                if (list.querySelector('[data-dragging]')) event.preventDefault();
              } else if (event.type === 'dragend') {
                delete this.dataset.dragging;
              } else {
                if (event.type === 'drop') {
                  const dragged = list.querySelector('[data-dragging]');
                  if (!dragged || dragged === this) return;
                  event.preventDefault();
                  const follows = dragged.compareDocumentPosition(this) & Node.DOCUMENT_POSITION_FOLLOWING;
                  this[follows ? 'after' : 'before'](dragged);
                } else {
                  const left = event.key === 'ArrowLeft';
                  if (!left && event.key !== 'ArrowRight') return;
                  event.preventDefault();
                  const target = left ? this.previousElementSibling : this.nextElementSibling;
                  if (!target) return;
                  target[left ? 'before' : 'after'](this);
                  this.focus();
                }
                Shiny.setInputValue('gene_order', Array.from(list.children, button => button.textContent));
              }
            });
          ")),
          div(
            class = "case-summary-heading",
            h2("Oncoprint"),
            actionButton("oncoprint_edit_settings", "Back to Settings", icon = icon("arrow-left"))
          ),
          uiOutput("oncoprint_selection"),
          div(
            class = "oncoprint-controls",
            div(
              class = "oncoprint-card",
              h3("Gene selection"),
              uiOutput("select_oncoprint_gene_no"),
              htmlOutputWithPopover(
                "select_oncoprint_gene",
                "表示する遺伝子",
                tags$span(lang = "ja", "指定した遺伝子を優先し、残りの表示枠は変異頻度順で埋めます。"),
                trigger = "click",
                helpLabel = "Help with gene selection"
              )
            ),
            div(
              class = "oncoprint-card",
              h3("Case order (columns)"),
              htmlOutputWithPopover(
                "select_oncoprint_option",
                "症例の並び順",
                tags$span(lang = "ja",
                          "変異パターンでは上の遺伝子から順に、変異がある症例を左へ並べます。年齢区分では若年群、転移の有無では転移ありを先に表示します。"),
                trigger = "click",
                helpLabel = "Help with case order"
              )
            ),
            div(
              class = "oncoprint-card",
              h3("Case sampling"),
              htmlOutputWithPopover(
                "select_oncoprint_max_samples",
                "症例の抽出",
                tags$span(lang = "ja",
                          "対象が上限を超える場合は無作為に抽出します。上限の適用や再抽出には「Update plotted cases」を押してください。"),
                trigger = "click",
                helpLabel = "Help with case sampling"
              ),
              actionButton("oncoprint_reload", "Update plotted cases", icon = icon("refresh"))
            )
          ),
          tags$details(
            class = "oncoprint-card oncoprint-rows",
            tags$summary("Reorder genes (rows)"),
            uiOutput("dynamic_order")
          ),
          div(class = "oncoprint-plot", plotOutput("figure_oncoprint", height = "1000px", width = "1000px"))
        )
      ),
      tabItem(
        tabName = "Lolliplotfortheselectedgene",
        div(
          class = "felis-case-summary felis-lolliplot",
          tags$style(HTML("
            .felis-lolliplot .lolliplot-metrics {
              display: flex;
              flex-wrap: wrap;
              gap: 12px 28px;
              margin: 14px 0;
            }
            .felis-lolliplot .lolliplot-metrics dt { font-size: 13px; }
            .felis-lolliplot .lolliplot-metrics dd { font-size: 22px; font-weight: 650; }
            .felis-lolliplot .lolliplot-plot { padding: 12px; }
          ")),
          div(
            class = "case-summary-heading",
            h2("Lollipop plot"),
            actionButton("lolliplot_edit_settings", "Back to Settings", icon = icon("arrow-left"))
          ),
          uiOutput("lolliplot_selection"),
          div(
            class = "case-summary-controls",
            h3("Plot options"),
            fluidRow(
              column(6, htmlOutputWithPopover(
                "select_lolliplot_gene",
                "遺伝子の選択",
                tags$span(lang = "ja",
                          "現在の絞り込み条件で、アミノ酸位置を表示できる変異を持つ遺伝子が選べます。初期表示はその変異の出現回数が最も多い遺伝子です。"),
                trigger = "click", helpLabel = "Help with gene selection"
              )),
              column(6, htmlOutputWithPopover(
                "select_lolliplot_no",
                "ラベルを表示する基準",
                tags$span(lang = "ja",
                          "この回数以上の変異を強調し、アミノ酸変化のラベルを表示します。基準未満の変異も点で表示されます。"),
                trigger = "click", helpLabel = "Help with variant labels"
              ))
            )
          ),
          uiOutput("lolliplot_gene_counts"),
          div(class = "case-summary-table lolliplot-plot", girafeOutput("figure_lolliplot2", width = "100%")),
          p(class = "case-summary-note",
            "Protein features from UniProt. Plot adapted from",
            tags$a(href = "https://github.com/VivianBailey/Mutplot", "Mutplot"), "(PMID: 31091262).")
        )
      ),
      tabItem(
        tabName = "Tableofclinicalandmutationinformationperpatient",
        div(
          class = "felis-case-summary felis-patient-table",
          tags$style(HTML("
            .felis-patient-table { max-width: 1460px; }
            .felis-patient-table .patient-table-actions,
            .felis-patient-table .patient-table-toolbar,
            .felis-patient-table .patient-table-footer {
              display: flex;
              align-items: center;
              justify-content: space-between;
              flex-wrap: wrap;
              gap: 8px 16px;
            }
            .felis-patient-table .patient-table-actions { margin: 0 0 4px; }
            .felis-patient-table .patient-table-guide summary { cursor: pointer; font-weight: 600; }
            .felis-patient-table .patient-table-guide ul { margin: 8px 0 0; padding-left: 20px; }
            .felis-patient-table .patient-table-grid {
              background: white;
              border: 1px solid var(--summary-line);
              border-radius: 9px;
              padding: 14px;
            }
            .felis-patient-table .patient-table-toolbar label { margin-bottom: 0; }
            .felis-patient-table .patient-table-toolbar input {
              width: min(230px, 100%);
              margin-left: 6px;
            }
            .felis-patient-table .patient-table-toolbar > div,
            .felis-patient-table .patient-table-footer > div { margin: 0; float: none; }
            .felis-patient-table .patient-table-footer { margin-top: 8px; }
            .felis-patient-table .patient-table-grid th { background: #f4f8f8; }
            .felis-patient-table .patient-table-grid td { max-width: 25rem; overflow-wrap: anywhere; }
          ")),
          div(
            class = "case-summary-heading",
            h2("Clinical and mutation data per patient"),
            actionButton("patient_table_edit_settings", "Back to Settings", icon = icon("arrow-left"))
          ),
          uiOutput("patient_table_selection"),
          div(
            class = "case-summary-controls",
            div(
              class = "patient-table-actions",
              h3("Search and download"),
              uiOutput("patient_table_download")
            ),
            tags$details(
              class = "patient-table-guide",
              tags$summary("How to search and export"),
              tags$ul(
                lang = "ja",
                tags$li("「Search all columns」では症例ID、診断名、変異表記など、表に含まれる値を全列から検索できます。列見出し直下の入力欄では列ごとに絞り込めます。"),
                tags$li("「Download cohort CSV」は、Settingsの条件に一致した全症例を出力します。表内の検索や現在のページはCSVの出力範囲に影響しません。"),
                tags$li("「Excel (current page)」と「Copy current page」は、現在のページに表示されている行が対象です。")
              )
            )
          ),
          div(class = "patient-table-grid", DT::dataTableOutput("table_patient")),
          downloadButton("download_mutation_data", "Download cohort CSV", class = "hidden")
        )
      ),
      tabItem(
        tabName = "Mutualexclusivity",
        div(
          class = "felis-case-summary felis-mutual-exclusivity",
          tags$style(HTML("
            .felis-mutual-exclusivity .mutual-exclusivity-coverage {
              color: var(--summary-muted);
              margin: 12px 0;
            }
            .felis-mutual-exclusivity .mutual-exclusivity-results {
              background: white;
              border: 1px solid var(--summary-line);
              border-radius: 9px;
              padding: 16px;
            }
            .felis-mutual-exclusivity .mutual-exclusivity-guide {
              margin: 14px 0;
            }
            .felis-mutual-exclusivity .mutual-exclusivity-guide summary {
              cursor: pointer;
              font-weight: 600;
            }
            .felis-mutual-exclusivity .mutual-exclusivity-guide p { margin: 8px 0 0; }
            .felis-mutual-exclusivity .mutual-exclusivity-plot { overflow-x: auto; }
            .felis-mutual-exclusivity .mutual-exclusivity-plot > div {
              min-width: 540px;
              max-width: 900px;
              margin: auto;
            }
          ")),
          div(
            class = "case-summary-heading",
            h2("Mutual exclusivity"),
            actionButton("mutual_exclusivity_edit_settings", "Back to Settings", icon = icon("arrow-left"))
          ),
          uiOutput("mutual_exclusivity_selection"),
          uiOutput("mutual_exclusivity_status"),
          conditionalPanel(
            condition = "output.mutual_exclusivity_ready === 'yes'",
            div(
              class = "mutual-exclusivity-results",
              tabsetPanel(
                id = "mutual_exclusivity_view",
                tabPanel(
                  "Probability",
                  tags$details(
                    class = "mutual-exclusivity-guide",
                    tags$summary("How to read the probability plot"),
                    p(lang = "ja",
                      "遺伝子ごとの変異頻度と症例ごとの変異数を考慮したRediscoverのモデルで、2遺伝子の変異が同じ症例に現れる回数を評価します。"),
                    p(lang = "ja",
                      "青は期待より少ない方向（相互排他）、赤は多い方向（共起）です。青は下側確率P、赤はその補数1 − Pを使い、対応する値が小さいほど色が濃くなります。＊は排他側、#は共起側で0.001以下の組み合わせです。")
                  ),
                  div(class = "mutual-exclusivity-plot", girafeOutput("figure_mutually_exclusive_1", width = "100%"))
                ),
                tabPanel(
                  "Odds ratio",
                  tags$details(
                    class = "mutual-exclusivity-guide",
                    tags$summary("How to read the odds ratio plot"),
                    p(lang = "ja",
                      "4通りの症例数から推定したオッズ比を対数目盛で表示します。1が基準で、青（1未満）は2つの変異が同時に見つかりにくい方向、赤（1超）は見つかりやすい方向です。"),
                    p(lang = "ja",
                      "図の記号は、オッズ比の方向に対応するモデル側の確率が0.001未満の組み合わせを示します。推定の幅はResults tableの99.9%信頼区間で確認できます。")
                  ),
                  div(class = "mutual-exclusivity-plot", girafeOutput("figure_mutually_exclusive_2", width = "100%"))
                ),
                tabPanel(
                  "Results table",
                  tags$details(
                    class = "mutual-exclusivity-guide",
                    tags$summary("How to read the results table"),
                    p(lang = "ja",
                      "1行が1組の遺伝子です。Both alteredは両方に変異がある症例数、Gene 1 onlyとGene 2 onlyは片方だけに変異がある症例数、Neither alteredはどちらにも変異がない症例数です。"),
                    p(lang = "ja",
                      "P (lower tail)はProbabilityの図で使う下側確率です。0に近いと排他側、1に近いと共起側です。Odds ratioは99.9%信頼区間の下限と上限とあわせて確認できます。Search gene pairsに遺伝子名を入力すると表を絞り込めます。")
                  ),
                  DT::dataTableOutput("table_mutually_exclusive")
                )
              )
            )
          )
        )
      ),
      tabItem(
        tabName = "Variantbyhistology",
        div(
          class = "felis-case-summary felis-variant-histology",
          tags$style(HTML("
            .felis-variant-histology .variant-histology-coverage {
              color: var(--summary-muted);
              margin: 12px 0;
            }
            .felis-variant-histology .variant-histology-guide summary {
              cursor: pointer;
              font-weight: 600;
            }
            .felis-variant-histology .variant-histology-guide p { margin: 8px 0 0; }
            .felis-variant-histology .variant-histology-plot { overflow-x: auto; }
          ")),
          div(
            class = "case-summary-heading",
            h2("Variant rate by histology"),
            actionButton("variant_histology_edit_settings", "Back to Settings", icon = icon("arrow-left"))
          ),
          uiOutput("variant_histology_selection"),
          uiOutput("variant_histology_status"),
          div(
            class = "case-summary-controls",
            h3("Variant rates by gene and histology"),
            tags$details(
              class = "variant-histology-guide",
              tags$summary("How to read the heatmap"),
              p(lang = "ja",
                "横軸は遺伝子・マーカー、縦軸は組織型グループです。組織型の横にある n は、そのグループの対象症例数です。"),
              p(lang = "ja",
                "セルの変異率は、その遺伝子・マーカーに該当する変異がある症例数を、同じ組織型の対象症例数で割った割合です。同じ症例に複数の該当変異があっても1例として数えます。"),
              p(lang = "ja",
                "凡例は全組織型で共通の0〜100%です。白は0%で、青が濃いほど変異率が高いことを示します。セルにカーソルを合わせると、変異ありの症例数、分母、変異率を確認できます。"),
              p(lang = "ja",
                "表示する組織型グループが50を超える場合は、OncoTreeの臓器グループにまとめます。")
            )
          ),
          div(class = "variant-histology-plot", girafeOutput("figure_mut_subtype_plot", width = "100%"))
        )
      ),
      tabItem(
        tabName = "Basicdata",
        div(
          class = "felis-case-summary felis-basic-data",
          tags$style(HTML("
            .felis-basic-data .basic-data-coverage { color: var(--summary-muted); margin: 12px 0; }
            .felis-basic-data .basic-data-results {
              background: white;
              border: 1px solid var(--summary-line);
              border-radius: 9px;
              padding: 16px;
              margin-top: 16px;
            }
            .felis-basic-data .basic-data-guide { margin: 14px 0; }
            .felis-basic-data .basic-data-guide summary { cursor: pointer; font-weight: 600; }
            .felis-basic-data .basic-data-guide p { margin: 8px 0 0; }
            .felis-basic-data .basic-data-chart { overflow-x: auto; }
            .felis-basic-data .basic-data-chart > div { min-width: 760px; }
          ")),
          div(
            class = "case-summary-heading",
            h2("Basic data"),
            actionButton("basic_data_edit_settings", "Back to Settings", icon = icon("arrow-left"))
          ),
          uiOutput("basic_data_selection"),
          uiOutput("basic_data_coverage"),
          div(
            class = "basic-data-results",
            tabsetPanel(
              id = "basic_data_view",
              tabPanel(
                "Cohort profile",
                tags$details(
                  class = "basic-data-guide",
                  tags$summary("How to read the cohort profile"),
                  p(lang = "ja",
                    "各図の行は組織型です。年齢と腫瘍変異量（TMB）の箱ひげ図は、箱の中央線が中央値、箱の両端が第1・第3四分位点です。ひげは四分位範囲の1.5倍以内にある端の値まで伸びます。TMBは30を上限として表示します。"),
                  p(lang = "ja",
                    "性別と発がん性変異の棒は、凡例の区分ごとの割合です。発がん性変異はクラスタリングに使用したデータに基づきます。")
                ),
                div(class = "basic-data-chart", plotOutput("figure_base", height = "auto"))
              ),
              tabPanel(
                "Metastasis",
                tags$details(
                  class = "basic-data-guide",
                  tags$summary("How to read the metastasis charts"),
                  p(lang = "ja",
                    "脳・骨・肺・肝臓を別々に表示します。各組織型で、部位ごとに転移あり（Yes）またはなし（No）が記録された症例を分母とし、青緑が転移あり、灰色が転移なしの割合です。")
                ),
                div(class = "basic-data-chart", plotOutput("figure_base_metastasis", height = "auto"))
              ),
              tabPanel(
                "Treatment and timing",
                tags$details(
                  class = "basic-data-guide",
                  tags$summary("How to read the treatment and timing charts"),
                  p(lang = "ja",
                    "点はエキスパートパネルで治療を推奨された症例と、推奨治療を受けた症例の割合です。分母はSettingsで選択した同じ組織型の全症例です。分子にはクラスタリングデータと照合できた症例を集計します。"),
                  p(lang = "ja",
                    "棒は初回の緩和的薬物療法開始からCGP登録までの日数の中央値と、CGP登録後の生存期間中央値を示します。生存期間はKaplan–Meier法で推定し、死亡未確認の症例は最終観察時点で打ち切りとして扱います。")
                ),
                div(class = "basic-data-chart", plotOutput("figure_base_treatment", height = "auto"))
              ),
              tabPanel(
                "Summary table",
                tags$details(
                  class = "basic-data-guide",
                  tags$summary("How to read the summary table"),
                  p(lang = "ja",
                    "1行が1組織型です。列名の n は症例数、% は割合です。Q1・Q3は第1・第3四分位点で、年齢とTMBの箱ひげ図の箱の端に対応します。検体採取部位や腫瘍細胞含有割合も表で確認できます。"),
                  p(lang = "ja",
                    "Cluster entropyは、同じ組織型の症例が複数の変異クラスターにどの程度分散しているかを表します。Search summaryで組織型や表の値を検索できます。")
                ),
                div(class = "case-summary-table", DT::dataTableOutput("table_basic_data"))
              )
            )
          )
        )
      ),
      tabItem(
        tabName = "Clusterandhistologyrelationship",
        div(
          class = "felis-case-summary felis-umap",
          tags$style(HTML("
            .felis-umap .umap-coverage { color: var(--summary-muted); margin: 12px 0; }
            .felis-umap .umap-results {
              margin-top: 16px;
              padding: 16px;
              background: #fff;
              border: 1px solid var(--summary-line);
              border-radius: 9px;
            }
            .felis-umap .umap-guide { margin: 14px 0; }
            .felis-umap .umap-guide summary { cursor: pointer; font-weight: 600; }
            .felis-umap .umap-guide p { margin: 8px 0 0; }
            .felis-umap .umap-plot { overflow-x: auto; }
            .felis-umap .umap-plot > div { min-width: 560px; }
            .felis-umap .umap-highlight-list { margin: 8px 0; padding-left: 20px; }
          ")),
          div(
            class = "case-summary-heading",
            h2("UMAP clustering based on mutations"),
            actionButton("umap_edit_settings", "Back to Settings", icon = icon("arrow-left"))
          ),
          uiOutput("umap_selection"),
          uiOutput("umap_status"),
          div(
            class = "umap-results",
            tabsetPanel(
              id = "umap_view",
              tabPanel(
                "UMAP map",
                tags$details(
                  class = "umap-guide",
                  tags$summary("How to read the UMAP map"),
                  p(lang = "ja",
                    "1つの点が1症例です。UMAP 1とUMAP 2は変異パターンを二次元に配置するための座標です。近い点は変異パターンが似ている傾向を示します。"),
                  p(lang = "ja",
                    "Color byで点の色を変異クラスター、組織型、年齢群、治療推奨の有無、推奨治療の実施状況に切り替えられます。点の位置は共通で、色の区分は凡例に表示されます。年齢群はSettingsで指定した境界に従います。")
                ),
                radioButtons("color_var_cluster", "Color by",
                             choices = c("Mutation cluster" = "cluster", "Histology" = "Cancers",
                                         "Age group" = "YoungOld", "Treatment recommended" = "EP_option",
                                         "Recommended treatment received" = "EP_treat"),
                             selected = "cluster", inline = TRUE),
                div(class = "umap-plot", girafeOutput("figure_cluster_subtype", width = "100%")),
                tags$details(
                  class = "umap-guide",
                  tags$summary("Cluster highlights"),
                  p(lang = "ja",
                    "各クラスターで他のクラスターより多い傾向を示した組織型と遺伝子を、それぞれ最大3件表示します。全項目は集計表で確認できます。"),
                  uiOutput("umap_cluster_highlights")
                )
              ),
              tabPanel(
                "Variants by cluster",
                tags$details(
                  class = "umap-guide",
                  tags$summary("How to read the variant table"),
                  p(lang = "ja",
                    "1行はクラスターと遺伝子・マーカーの1組です。Cases with featureはその変異を持つ症例数、Cluster denominatorは同じクラスターで集計対象変異が1つ以上ある症例数です。割合はこの2列から計算します。"),
                  p(lang = "ja",
                    "オッズ比は他のクラスターとの比較です。1より大きい値は、その変異を持つオッズがこのクラスターで高いことを示します。Fisher p-valueは各比較の多重比較補正前の値を小数第3位まで表示します。")
                ),
                div(class = "case-summary-table", DT::dataTableOutput("table_mutation"))
              ),
              tabPanel(
                "Histology by cluster",
                tags$details(
                  class = "umap-guide",
                  tags$summary("How to read the histology table"),
                  p(lang = "ja",
                    "1行はクラスターと組織型の1組です。Cases with featureは該当する組織型の症例数で、Cluster denominatorはそのクラスターの全症例数です。"),
                  p(lang = "ja",
                    "オッズ比が1より大きい場合は、他のクラスターよりもこのクラスターで該当する組織型のオッズが高いことを示します。Fisher p-valueは多重比較補正前の値を小数第3位まで表示します。")
                ),
                div(class = "case-summary-table", DT::dataTableOutput("table_disease"))
              ),
              tabPanel(
                "Evidence details",
                tags$details(
                  class = "umap-guide",
                  tags$summary("How to read the evidence details"),
                  p(lang = "ja", "エビデンスレベルA〜Cの記録を、変異・薬剤・組織型の組み合わせごとの症例数で表示します。")
                ),
                div(class = "case-summary-table", DT::dataTableOutput("table_basic_data_raw"))
              )
            )
          ),
          p(class = "case-summary-note",
            tags$a(href = "https://doi.org/10.1111/cas.16050", "Related study by Mochizuki et al."))
        )
      ),
      tabItem(
        tabName = "Heterogeneitywithinhistologictypes",
        div(
          class = "felis-case-summary felis-heterogeneity",
          tags$style(HTML("
            .felis-heterogeneity .heterogeneity-coverage { color: var(--summary-muted); margin: 12px 0; }
            .felis-heterogeneity .heterogeneity-guide summary { cursor: pointer; font-weight: 600; }
            .felis-heterogeneity .heterogeneity-guide p { margin: 8px 0 0; }
            .felis-heterogeneity .heterogeneity-guide + .heterogeneity-guide { margin-top: 12px; }
            .felis-heterogeneity .heterogeneity-plot { overflow-x: auto; }
            .felis-heterogeneity .heterogeneity-plot > div { min-width: 720px; }
          ")),
          div(
            class = "case-summary-heading",
            h2("Heterogeneity within histologic types"),
            actionButton("heterogeneity_edit_settings", "Back to Settings", icon = icon("arrow-left"))
          ),
          uiOutput("heterogeneity_selection"),
          uiOutput("heterogeneity_status"),
          div(
            class = "case-summary-controls",
            tags$details(
              class = "heterogeneity-guide",
              tags$summary("How to read the cluster composition"),
              p(lang = "ja",
                "左の棒は組織型ごとのクラスター構成です。色は凡例にある変異クラスターを示し、各色の長さはそのクラスターに属する症例の割合です。"),
              p(lang = "ja",
                "分母は同じ組織型でクラスターが割り当てられた症例数で、行見出しの n に表示します。棒にカーソルを合わせると、内訳の症例数と割合を確認できます。")
            ),
            tags$details(
              class = "heterogeneity-guide",
              tags$summary("How to read Shannon entropy"),
              p(lang = "ja",
                "右の点は同じ組織型のShannon entropyです。単位はbitsで、全症例が1つのクラスターに集中すると0、2つのクラスターに半数ずつ分かれると1です。"),
              p(lang = "ja",
                "値が大きいほど、症例が複数のクラスターに分かれ、各クラスターの割合が均等に近いことを示します。組織型間で比較するときは、症例数 n もあわせて確認できます。")
            )
          ),
          div(class = "heterogeneity-plot", girafeOutput("figure_entropy", width = "100%"))
        )
      ),
      tabItem(
        tabName = "Frequencyofpatientswithtargetedtherapy",
        div(
          class = "felis-case-summary felis-targeted-therapy",
          tags$style(HTML("
            .felis-targeted-therapy .targeted-therapy-coverage { color: var(--summary-muted); margin: 12px 0; }
            .felis-targeted-therapy .targeted-therapy-guide { margin: 10px 0; }
            .felis-targeted-therapy .targeted-therapy-guide summary { cursor: pointer; font-weight: 600; }
            .felis-targeted-therapy .targeted-therapy-guide p { margin: 8px 0 0; }
            .felis-targeted-therapy .targeted-therapy-levels { padding-left: 20px; margin: 8px 0; }
            .felis-targeted-therapy .targeted-therapy-plot { overflow-x: auto; }
            .felis-targeted-therapy .targeted-therapy-plot > div { min-width: 620px; margin: auto; }
          ")),
          div(
            class = "case-summary-heading",
            h2("Targeted therapy evidence"),
            actionButton("targeted_therapy_edit_settings", "Back to Settings", icon = icon("arrow-left"))
          ),
          uiOutput("targeted_therapy_selection"),
          uiOutput("targeted_therapy_status"),
          div(
            class = "case-summary-controls",
            h3("Evidence by group"),
            radioButtons("figure_drug_evidence_var", "Group by",
                         choices = c("Histology" = "Cancers", "Mutation cluster" = "cluster"),
                         selected = "Cancers", inline = TRUE),
            tags$details(
              class = "targeted-therapy-guide",
              tags$summary("How to read the chart"),
              p(lang = "ja",
                "棒の長さは治療候補のエビデンスがA〜Eに該当する症例の割合です。症例ごとに集計対象となった最上位のレベルを1つ使い、色で区別します。灰色はA〜Eに集計されなかった症例の割合です。"),
              p(lang = "ja",
                "各行の n は分母です。HistologyではSettingsで選択した同じ組織型の全症例、Mutation clusterではそのクラスターに含まれる全症例が分母です。色の区分にカーソルを合わせると、該当症例数・分母・割合を確認できます。"),
              p(lang = "ja",
                "エキスパートパネルで治療を推奨された件数と実際に推奨治療を受けた件数は、Histologyの集計表に別列で表示します。これらは組織型ごとの件数で、レベルごとの行に同じ値が表示されます。")
            ),
            tags$details(
              class = "targeted-therapy-guide",
              tags$summary("What the evidence levels mean"),
              div(
                lang = "ja",
                tags$ul(
                  class = "targeted-therapy-levels",
                  tags$li(strong("A"), " 同じがん種の承認治療や診療ガイドラインに基づく根拠"),
                  tags$li(strong("B"), " 同じがん種での信頼性の高い臨床研究と専門家の合意"),
                  tags$li(strong("C"), " 他のがん種での根拠や小規模な臨床試験など"),
                  tags$li(strong("D"), " 症例報告に基づく根拠"),
                  tags$li(strong("E"), " 前臨床試験に基づく根拠")
                ),
                p("詳しい分類は国立がん研究センターの説明書をご覧ください。",
                  tags$a(href = "https://www.ncc.go.jp/jp/c_cat/jitsumushya/020/C-CAT_20260529.pdf#page=18",
                         "C-CAT調査結果説明書"))
              )
            )
          ),
          div(class = "targeted-therapy-plot", girafeOutput("figure_drug_evidence", width = "100%")),
          div(
            class = "case-summary-controls",
            h3("Summary table"),
            div(class = "case-summary-table", DT::dataTableOutput("table_targeted_therapy"))
          )
        )
      ),
      tabItem(
        tabName = "Survival_CGP_summary",
        div(
          class = "felis-case-summary felis-cgp-summary",
          tags$style(HTML("
            .felis-cgp-summary .cgp-summary-metrics {
              display: grid;
              grid-template-columns: repeat(auto-fit, minmax(160px,1fr));
              gap: 10px;
              margin: 14px 0;
            }
            .felis-cgp-summary .cgp-summary-metrics > div,
            .felis-cgp-summary .cgp-summary-results {
              background: white;
              border: 1px solid var(--summary-line);
              border-radius: 9px;
              padding: 14px;
            }
            .felis-cgp-summary .cgp-summary-metrics dd { font-size: 23px; font-weight: 650; }
            .felis-cgp-summary .cgp-summary-guide { margin: 14px 0; }
            .felis-cgp-summary .cgp-summary-guide summary { cursor: pointer; font-weight: 600; }
            .felis-cgp-summary .cgp-summary-guide p { margin: 8px 0 0; }
            .felis-cgp-summary .cgp-summary-table { overflow-x: auto; }
            .felis-cgp-summary .cgp-summary-table thead th { background: #f3f7f7; white-space: nowrap; }
            .felis-cgp-summary .cgp-summary-table td,
            .felis-cgp-summary .cgp-summary-table thead th:not(:first-child) { text-align: right; }
            .felis-cgp-summary .cgp-summary-plot { overflow-x: auto; }
            .felis-cgp-summary .cgp-summary-plot > div { min-width: 460px; }
          ")),
          div(
            class = "case-summary-heading",
            h2("Survival after CGP · Summary"),
            actionButton("cgp_summary_edit_settings", "Back to Settings", icon = icon("arrow-left"))
          ),
          uiOutput("cgp_summary_selection"),
          uiOutput("cgp_summary_metrics"),
          div(
            class = "cgp-summary-results",
            tabsetPanel(
              id = "cgp_summary_view",
              tabPanel(
                "Overall survival",
                tags$details(
                  class = "cgp-summary-guide",
                  tags$summary("How to read the survival curve"),
                  p(lang = "ja",
                    "横軸はCGP登録からの月数、縦軸はその時点で生存している推定確率です。Kaplan–Meier曲線は死亡が観測された時点で下がり、＋は生存が最後に確認された打ち切り時点を示します。"),
                  p(lang = "ja",
                    "Number at riskは、各月の直前に生存し、まだ追跡対象だった症例数です。追跡対象が少ない時点では、推定値と症例数をあわせて確認してください。")
                ),
                div(class = "cgp-summary-plot", plotOutput("figure_CGP_summary_OS", height = "420px")),
                uiOutput("cgp_summary_OS_risk")
              ),
              tabPanel(
                "Cumulative incidence",
                tags$details(
                  class = "cgp-summary-guide",
                  tags$summary("How to read cumulative incidence and risk counts"),
                  p(lang = "ja",
                    "CGP登録から各時点までに、推奨治療を開始した確率を青、推奨治療の開始前に死亡した確率を赤で示します。治療開始前の死亡を競合イベントとして扱い、打ち切りも考慮して推定します。"),
                  p(lang = "ja",
                    "この図のNumber at riskは、各月の直前に推奨治療の開始・死亡のどちらもなく、まだ追跡対象だった症例数です。治療開始・死亡・打ち切りの行は、その時点までの観測件数の累計です。")
                ),
                div(class = "cgp-summary-plot", plotOutput("figure_CGP_survival_summary_CIF", height = "420px")),
                uiOutput("cgp_summary_CIF_risk"),
                uiOutput("cgp_summary_estimates")
              ),
              tabPanel(
                "Cohort and exclusions",
                tags$details(
                  class = "cgp-summary-guide",
                  tags$summary("How cases enter each analysis"),
                  p(lang = "ja",
                    "全生存曲線には、CGP登録後の追跡期間と死亡フラグが有効な症例を使います。累積発生率では、追跡期間を確認した後、治療状況と治療開始日の整合性も確認します。"),
                  p(lang = "ja",
                    "上部の症例数はSettingsの条件で選ばれた全症例、ここで表示する件数は各解析段階の症例数です。除外理由の表には、競合リスク解析の追加確認で除外された理由を示します。")
                ),
                uiOutput("CGP_survival_summary")
              )
            )
          ),
          p(class = "case-summary-note",
            tags$a(href = "https://pmc.ncbi.nlm.nih.gov/articles/PMC4741409/",
                   "Methods reference: Survival analysis with competing risks"))
        )
      ),
      tabItem(
        tabName = "SurvivalafterCGP",
        div(
          class = "felis-case-summary felis-cgp-summary felis-cgp-curves",
          tags$style(HTML("
            .felis-cgp-curves .cgp-curve-coverage { color: var(--summary-muted); margin: 8px 0; }
            .felis-cgp-curves .cgp-curve-panel { margin-top: 16px; }
            .felis-cgp-curves .cgp-summary-plot + div { margin-top: 12px; }
            .felis-cgp-curves .cgp-summary-table + .cgp-summary-table { margin-top: 12px; }
          ")),
          div(
            class = "case-summary-heading",
            h2("Survival and clinical information"),
            actionButton("cgp_curves_edit_settings", "Back to Settings", icon = icon("arrow-left"))
          ),
          uiOutput("cgp_curves_selection"),
          div(
            class = "case-summary-controls",
            h3("Curve grouping"),
            uiOutput("cgp_curves_grouping"),
            uiOutput("cgp_curves_coverage"),
            tags$details(
              class = "cgp-summary-guide",
              tags$summary("How grouping works"),
              p(lang = "ja",
                "Group curves byで色分けする項目を選びます。設定によっては対象がさらに絞られるため、この図に含まれる実症例数を設定の下に表示します。"),
              p(lang = "ja",
                "診断別では症例数の多い最大7診断に全体の参照曲線を重ねます。全体曲線には個別の診断群も含まれます。治療実施状況別の曲線では、登録後の治療情報を使って群分けしています。")
            )
          ),
          div(
            class = "cgp-summary-results cgp-curve-panel",
            tabsetPanel(
              id = "cgp_curves_view",
              tabPanel(
                "Survival curve",
                tags$details(
                  class = "cgp-summary-guide",
                  tags$summary("How to read the Kaplan–Meier curve and risk set"),
                  p(lang = "ja",
                    "横軸はCGP登録後の月数、縦軸は生存確率の推定値です。線は死亡が観測された時点で下がり、＋は最終観察などによる打ち切りを表します。色と凡例は上で選んだ群に対応します。"),
                  p(lang = "ja",
                    "Number at riskは、各時点の直前に生存し追跡対象だった症例数です。曲線の後半を読むときは、時点ごとの症例数もあわせて確認してください。")
                ),
                div(class = "cgp-summary-plot", plotOutput("figure_surv_CGP", height = "490px")),
                uiOutput("cgp_curves_risk")
              ),
              tabPanel(
                "RMST and comparisons",
                tags$details(
                  class = "cgp-summary-guide",
                  tags$summary("How to read RMST and group comparisons"),
                  p(lang = "ja",
                    "RMSTは、CGP登録から指定時点までの平均生存日数に相当し、Kaplan–Meier曲線の下の面積で求めます。2群が重ならない場合に共通の期間で比較し、実際に使った期間と引き算の順序を表示します。"),
                  p(lang = "ja",
                    "希望する期間はSettingsで指定できます。いずれかの群の追跡が短い場合は比較期間を短縮します。生存期間中央値の欄が「—」の場合、その値は推定できていません。群間差は観察データ上の比較として読みます。")
                ),
                h4("Restricted mean survival time"),
                uiOutput("cgp_curves_rmst"),
                h4("Median survival and group comparisons"),
                uiOutput("cgp_curves_comparisons")
              ),
              tabPanel(
                "Eligible cohort data",
                tags$details(
                  class = "cgp-summary-guide",
                  tags$summary("Which cases appear in this table"),
                  p(lang = "ja", "追跡条件を満たした症例の一覧です。上の群分けで描画対象を絞った場合も、ここには群分け前の対象症例を表示します。")
                ),
                div(class = "cgp-summary-table", DT::dataTableOutput("figure_survival_CGP_3_rawdata"))
              )
            )
          ),
          p(class = "case-summary-note",
            tags$a(href = "https://pmc.ncbi.nlm.nih.gov/articles/PMC9081686/", "Methods reference: Restricted mean survival time"))
        )
      ),
      tabItem("SurvivalandtreatmentafterCGP",
              h6("Figure. Survival analysis after CGP test using the conventional Kaplan–Meier estimator, log–rank test were undertaken with survival package for R. EP: expert panel. RMST, restricted mean survival time."),
              plotOutput(
                'figure_survival_CGP_1',
                height = "800px",
                width = "800px"
              ),
              hr(),
              uiOutput("CGP_OS_cox_results"),
              hr(),
              plotOutput(
                "figure_CGP_OS_cox_PH",
                height = "400px",
                width = "700px"
              ),
              hr(),
              fluidRow(
                column(3,
                       h6("Group 1"),
                       htmlOutput("select_gene_survival_CGP_1_P_1"),
                       htmlOutput("select_gene_survival_CGP_1_P_2"),
                       htmlOutput("select_gene_survival_CGP_1_W"),
                       htmlOutput("select_gene_survival_CGP_1_D"),
                       htmlOutput("select_gene_survival_CGP_1_ND"),
                       htmlOutput("select_gene_survival_CGP_1_L"),
                       htmlOutput("select_gene_survival_CGP_1_R"),
                       htmlOutput("select_gene_survival_CGP_1_EP_option"),
                       htmlOutput("select_gene_survival_CGP_1_EP_treat")
                ),
                column(3,
                       h6("   "),
                       htmlOutput("select_gene_survival_CGP_1_A"),
                       htmlOutput("select_gene_survival_CGP_1_S"),
                       htmlOutput("select_gene_survival_CGP_1_H"),
                       htmlOutput("select_gene_survival_CGP_1_C"),
                       htmlOutput("select_gene_survival_CGP_1_M"),
                       htmlOutput("select_gene_survival_CGP_1_P"),
                       htmlOutput("select_gene_survival_CGP_1_Panel"),
                       htmlOutput("select_gene_survival_CGP_1_Best_Evidence_Level"),
                       htmlOutput("select_gene_survival_CGP_1_Year")
                ),
                column(3,
                       h6("Group 2"),
                       htmlOutput("select_gene_survival_CGP_2_P_1"),
                       htmlOutput("select_gene_survival_CGP_2_P_2"),
                       htmlOutput("select_gene_survival_CGP_2_W"),
                       htmlOutput("select_gene_survival_CGP_2_D"),
                       htmlOutput("select_gene_survival_CGP_2_ND"),
                       htmlOutput("select_gene_survival_CGP_2_L"),
                       htmlOutput("select_gene_survival_CGP_2_R"),
                       htmlOutput("select_gene_survival_CGP_2_EP_option"),
                       htmlOutput("select_gene_survival_CGP_2_EP_treat")
                ),
                column(3,
                       h6("   "),
                       htmlOutput("select_gene_survival_CGP_2_A"),
                       htmlOutput("select_gene_survival_CGP_2_S"),
                       htmlOutput("select_gene_survival_CGP_2_H"),
                       htmlOutput("select_gene_survival_CGP_2_C"),
                       htmlOutput("select_gene_survival_CGP_2_M"),
                       htmlOutput("select_gene_survival_CGP_2_P"),
                       htmlOutput("select_gene_survival_CGP_2_Panel"),
                       htmlOutput("select_gene_survival_CGP_2_Best_Evidence_Level"),
                       htmlOutput("select_gene_survival_CGP_2_Year")
                )
              ),
              br(),
              hr(),
              h5("Propensity score-based adjustment"),
              fluidRow(
                column(3,
                       h6("Propensity score matching"),
                       htmlOutputWithPopover(
                         "select_propensity_survival_CGP",
                         "指定した因子で傾向スコアマッチングを行います。Group2を治療群としたATT解析になります。",
                         "ロジットPSでのマッチ、caliper=0.2 * sd_logit,ペア単位の2000回のブートストラップでRMSTの差の信頼区間を推定"
                       ),
                       htmlOutputWithPopover(
                         "select_propensity_survival_cancer_complete_match_CGP",
                         "マッチングで組織型は完全マッチにします",
                         "CaseとControlで、組織型を1：1の完全マッチにします"
                       )
                ),
                column(3,
                       h6("Inverse probability weighting"),
                       htmlOutputWithPopover(
                         "select_IPW_survival_CGP",
                         "指定した因子でIPW重み付けを行います",
                         "重み付きKMのstep関数を厳密に積分してRMSTを算出。抽出確率をweightsに比例させて再標本化、2000回のブートストラップでRMSTの差の信頼区間を推定"
                       ),
                       htmlOutputWithPopover(
                         "select_IPW_survival_CGP_ATE_ATT",
                         "IPW重み付けを、ATE用に行うか、group2のATTを求めるようにgroup1の分布をgroup2に近づけるかの設定",
                         "重みはATE：p_trt / ps, (1 - p_trt) / (1 - ps)、ATT：1, ps / (1 - ps)、p_trtは全体のうちのgroup1の割合"
                       ),
                       htmlOutputWithPopover(
                         "select_IPCW_survival_CGP",
                         "IPCW重み付けをCox比例ハザードモデルに基づいて行うかの設定(推奨しません)",
                         "IPCW重みはベースラインの因子で決定され、時間依存性はないとして処理します。重み>10は10にします"
                       )
                ),
                column(3,
                       h6("Threshold for IPW"),
                       htmlOutputWithPopover(
                         "select_IPW_threshold",
                         "指定した値より重みが大きい患者を除外します",
                         "傾向スコアの外れ値が過剰な重み付けにならないように除外"
                       ),
                )
              ),
              br(),
              downloadButton("dl_love_plot_PSM", "Download love plot of PS-matching"),
              downloadButton("dl_check_IPCW", "Download love plot of IPCW"),
              downloadButton("dl_weight_IPW", "Download IPW weight distribution"),
              downloadButton("dl_weight_IPCW", "Download IPCW weight distribution"),
              downloadButton("dl_PS_distribution", "Download PS distribution"),
              hr(),
              h6("To reduce confounding between the two groups, we performed propensity score matching. The propensity score was estimated using a logistic regression model including prespecified clinically relevant covariates (CGP platform, sex, age, PS, histology, treatment lines before CGP, and the best treatment effect before CGP). Patients were matched 1:1 using nearest‐neighbor matching without replacement on the logit of the propensity score (MatchIt package, method = “nearest”, distance = “logit”). A caliper width of 0.2 on the logit scale was applied to restrict matches to comparable individuals. Matched sets were identified using the MatchIt subclass variable, and each subclass was treated as a matched pair for following analyses."),
              h6("Covariate balance before and after matching was evaluated using standardized mean differences (SMDs) with the cobalt package. Adequate balance was defined a priori as an absolute SMD < 0.1 for all covariates. Balance diagnostics were visualized using Love plots. The maximum absolute SMD after matching was additionally reported to provide a single summary measure of balance."),
              h6("Because propensity score matching induces dependence within matched pairs, confidence intervals for the RMST difference were obtained using nonparametric bootstrap resampling at the matched‐pair level. Specifically, matched pairs were resampled with 2000-time replacement, RMST differences were recalculated for each bootstrap replicate, and the 2.5th and 97.5th percentiles of the bootstrap distribution were used to derive a two‐sided 95% confidence interval."),
              br(),
              br(),
              h6("To account for baseline imbalances between treatment groups, we applied inverse probability of treatment weighting (IPTW) based on the propensity score (PS). The PS was estimated using a logistic regression model including prespecified baseline covariates. Stabilized weights were constructed to estimate the average treatment effect (ATE)."),
              h6("Weighted Kaplan–Meier (KM) survival curves were estimated using case weights corresponding to the IPTW. This approach yields survival functions representing a pseudo-population in which the distribution of measured baseline covariates is balanced between treatment groups. All survival times were analyzed on the original time scale (days)."),
              h6("Under IPTW, group-specific survival functions were estimated using weighted KM estimators. Because the KM estimator is a right-continuous step function, RMST was computed by exact integration of the step function, without numerical approximation. Specifically, RMST was calculated as the sum over successive time intervals of the interval length multiplied by the survival probability at the beginning of the interval. This yields an exact estimate of the area under the weighted KM curve up to the defined time."),
              h6("Confidence intervals (CIs) for the IPTW-adjusted RMST difference were obtained using a nonparametric bootstrap procedure. When matched pairs were available, resampling was performed at the pair level. Otherwise, bootstrap samples were generated using probability-proportional-to-size resampling, with sampling probabilities proportional to the IPTW weights, reflecting each individual’s contribution to the weighted pseudo-population. Within each bootstrap sample, RMST was recalculated using the same weighting scheme, and the RMST difference was re-estimated."),
              h6("The 95% CI was derived from the empirical 2.5th and 97.5th percentiles of the bootstrap distribution. This approach captures sampling variability of the weighted survival process while preserving the time scale and interpretation of RMST in days."),
              h6("Between-group differences in survival distributions were assessed using weighted log-rank–type tests. Test statistics were constructed as weighted score statistics accumulated over observed event times, with weights derived from the IPTW and, for Wilcoxon-type tests, additional weighting based on the pooled weighted survival function. P-values were obtained from chi-square distributions with one degree of freedom. Additionally, weighted Cox proportional hazards models with robust variance estimation were fitted to estimate hazard ratios, with stratification applied when matched pairs were present."),
              h6("All analyses were conducted using the survival, MatchIt, and cobalt packages."),
              hr(),
              br(),
              br(),
              br(),
              br(),
              br(),
              hr()
      ),
      tabItem("SurvivalafterCGPandmutationsforestplot",
              h5("Survival difference is evaluated with restricted mean survival time in this section. Analysis with hazard ratio will be also provided in 'Overall survival with risk-set adjustment' section (Survival analysis start date = CGP test date)."),
              h6("Figure. Suvival periods after CGP and gene mutations estimated with conventional Kaplan-Meier estimator. Restricted mean survival time in two years (days) were estimated with survRM2 package in R."),
              plotOutput('figure_survival_CGP_3',
                         height = "1000px",
                         width = "1200px"),
              hr(),
              plotOutput('figure_survival_CGP_4',
                         height = "3600px",
                         width = "2000px"),
              hr(),
              DT::dataTableOutput("figure_survival_CGP_3_data")
      ),
      tabItem("HazardratioforsurvivalafterCGP_1",
              fluidRow(
                column(4,
                       htmlOutput("select_figure_survival_CGP_5_1_var")),
                column(4,
                       htmlOutput("select_figure_survival_CGP_5_1_max_samples")
                ),
                column(4,
                       actionButton("figure_survival_CGP_5_1_reload", "Reload")
                )
              ),
              hr(),
              h5(paste0("If there are too many histology subtypes, multivariable analysis may fail.\n",
                        "In Settings, select “OncoTree organ group” under “Histology grouping in results”.")),
              gt_output('figure_survival_CGP_5_1'),
              hr(),
              h6("Table. Univariable and multiple variable regression analysis were performed with gtsummary package for R. Factors in the multivariable analysis were selected by variable decreasing method based on the Akaike information criterion with stat package for R. Variables with variance inflation factor > 10 were excluded to eliminate multicollinearity.")
      ),
      tabItem("Survival_treatment_reach",
              h6(paste0("Figure. Treatment reach rate and survival period after CGP. We estimated the cumulative incidence function (CIF) using Gray’s method for competing risk analysis.",
                        "Treatment initiation was defined as the primary outcome, death was considered a competing event, and censoring was treated as informative.",
                        "The cumulative incidence at each time point t was calculated as the probability of experiencing the specified event by t, reflecting the conditional probability in the presence of competing events.",
                        "If the recommended treatment was confirmed to have been administered but the treatment initiation date was unknown, the treatment was assumed to have started at the median of the entire observation period.",
                        "Statistical analyses were performed using the cmprsk package in R, and CIFs were estimated with 95% confidence intervals.",
                        "We used competing risk analysis instead of the conventional Kaplan–Meier method for the following reasons:",
                        "Presence of competing events: Patients who die permanently lose the opportunity to receive treatment, making death a competing event.",
                        "Bias avoidance: Treating deaths as simple censored observations in Kaplan–Meier analysis could overestimate the treatment initiation rate.",
                        "Clinical interpretability: CIFs provide probabilities that more accurately reflect event occurrence as observed in real-world clinical settings.")),
              fluidRow(
                column(6,
                       girafeOutput('figure_survival_treatment_reach_1',
                                    height = "800px",
                                    width = "800px")
                ),
                column(6,
                       girafeOutput('figure_survival_treatment_reach_2',
                                    height = "800px",
                                    width = "800px")
                )
              ),
              hr(),
              fluidRow(
                column(3,
                       htmlOutput("select_gene_survival_reach_1_P_1"),
                       htmlOutput("select_gene_survival_reach_1_P_2"),
                       htmlOutput("select_gene_survival_reach_1_W"),
                       htmlOutput("select_gene_survival_reach_1_D"),
                       htmlOutput("select_gene_survival_reach_1_ND"),
                       htmlOutput("select_gene_survival_reach_1_L"),
                       htmlOutput("select_gene_survival_reach_1_R"),
                       htmlOutput("select_gene_survival_reach_1_EP_option")
                ),
                column(3,
                       htmlOutput("select_gene_survival_reach_1_A"),
                       htmlOutput("select_gene_survival_reach_1_S"),
                       htmlOutput("select_gene_survival_reach_1_H"),
                       htmlOutput("select_gene_survival_reach_1_C"),
                       htmlOutput("select_gene_survival_reach_1_M"),
                       htmlOutput("select_gene_survival_reach_1_P"),
                       htmlOutput("select_gene_survival_reach_1_Panel"),
                       htmlOutput("select_gene_survival_reach_1_Best_Evidence_Level"),
                       htmlOutput("select_gene_survival_reach_1_Year")
                )
              ),
              br(),
              br(),
              br(),
              br(),
              hr()
      ),

      tabItem(
        tabName = "CGP_competing_risk",

        h3("Competing risks analysis: Outcome 3"),

        h6(
          paste(
            "Fine-Gray regression and competing risks",
            "random forest were used to predict",
            "the cumulative incidence of receiving",
            "CGP-recommended therapy, accounting for",
            "death before treatment as a competing event."
          )
        ),

        hr(),

        fluidRow(

          column(
            6,
            actionButton(
              "CGP_competing_risk_open_settings",
              "Analysis settings / Reload",
              icon = icon("cog")
            )
          )
        ),

        hr(),

        uiOutput(
          "CGP_competing_risk_results"
        ),

        hr()
      ),
      tabItem("FactorsleadingtoTreatmentpre-CGPNomogram",
              h6("Figure. Based on clinical information, a nomogram was developed to predict treatment reach. The nomogram was created with the lrm function of the rms package for R with a setting of penalty=1. Nagelkerke R2 was calculated with blorr package for R. Possible sampling bias was corrected with 500-time bootstrap sampling and then concordance index was estimated. Best_effect: the best treatment effect of CTx before CGP."),
              fluidRow(
                column(4,
                       htmlOutput("select_nomogram_type")),
                column(4,
                       htmlOutput("select_nomogram_max_samples")
                ),
                column(4,
                       actionButton("CGP_benefit_analysis_reload", "Reload"))
              ),
              hr(),
              plotOutput('figure_nomogram_treat_pre_CGP',
                         height = "2000px",
                         width = "1000px"),
              hr(),
              verbatimTextOutput("histology_nomogram_pre_CGP")
      ),
      tabItem("FactorsleadingtoTreatmentpre-CGPOddsratio",
              h6("Table. Univariable and multiple variable regression analysis were performed with gtsummary package for R. Factors selected in the multivariable analysis were selected by variable decreasing method based on the Akaike information criterion with stat package for R. Variables with variance inflation factor > 10 were excluded to eliminate multicollinearity."),
              htmlOutput("select_nomogram_type_2"),
              hr(),
              gt_output('figure_survival_CGP_7'),
              hr(),
      ),
      tabItem("FactorsleadingtoTreatmentdecisioncurve",
              h6("Figure. Decision curve analysis was performed to verify the usefulness of the nomogram with dcurves package for R. Ten-fold cross-validation was performed to prevent overfitting. If the blue line is located above the other lines, then the nomogram-based decision to perform CGP testing may be worthwhile."),
              hr(),
              fluidRow(
                column(4,htmlOutputWithPopover(
                "select_nomogram_type_3",
                "治療到達、推奨治療提案、Evidence level A/B/Cの変異検出についての予測モデルの有用性を評価",
                HTML('Decision curve analysisの詳細な説明は<a href="https://github.com/MANO-B/FELIS/blob/main/decision_curve_analysis.md" target="_blank" rel="noopener noreferrer">https://github.com/MANO-B/FELIS/blob/main/decision_curve_analysis.md</a>をご確認ください。',),
                trigger = "click",
                placement = "bottom"
              ))),
              hr(),
              plotOutput('figure_DCA_pre_CGP_1',
                         height = "1000px",
                         width = "1300px"),
              hr(),
              gt_output('table_DCA_pre_CGP_2')
      ),
      tabItem("ROCnomogram",
              h6("Figure. Predicted treatment reach rate and Receiver Operatorating Characteristic curve of the nomogram using pre-CGP information by pROC package for R. The nomogram was based on logistic regression analysis, random forest model, and LightGBM model, all of which calculated sensitivity and specificity using prediction results from 5-fold cross-validation and plotted ROC curves. The random forest model and LightGBM model used 5-fold cross-validation on a single training set and performed a grid search with n=8 for each parameter to determine the optimal parameters."),
              hr(),
              htmlOutput("select_nomogram_type_4"),
              hr(),
              plotOutput('figure_DCA_pre_CGP_ROC',
                         height = "3000px",
                         width = "1000px"),
              hr(),
              h6("Download raw data"),
              DT::dataTableOutput("table_prediction"),
              hr(),
              p("Not shown when machine learning is not performed"),
              plotOutput('figure_DCA_pre_CGP_Machine_learning',
                         height = "2000px",
                         width = "1500px"),
              hr()
      ),
      tabItem(tabName = "Input_data",
              htmlOutput("select_prediction_var"),
              hr(),
              fluidRow(
                column(4,strong("Clinical information 1"),
                       hr(),
                       htmlOutput("input_age"),
                       htmlOutput("input_sex"),
                       htmlOutput("input_Smoking_history"),
                       htmlOutput("input_Alcoholic_history"),
                       # htmlOutput("input_Enroll_date"),
                       # htmlOutput("input_Enroll_date_raw"),
                       htmlOutput("input_time_diagnosis_enroll"),
                       htmlOutput("input_PS"),
                       #htmlOutput("input_PS_raw"),
                       br(),
                       hr()
                ),
                column(4,strong("Clinical information 2"),
                       hr(),
                       htmlOutput("input_Lines"),
                       #htmlOutput("input_Lines_raw"),
                       htmlOutput("input_Best_effect"),
                       htmlOutput("input_organ"),
                       #htmlOutput("input_organ_raw"),
                       htmlOutput("input_Panel"),
                       #htmlOutput("input_Panel_raw"),
                       br(),
                       hr()
                ),
                column(4,strong("Metastasis information"),
                       hr(),
                       htmlOutput("input_Lymph_met"),
                       htmlOutput("input_Brain_met"),
                       htmlOutput("input_Lung_met"),
                       htmlOutput("input_Bone_met"),
                       htmlOutput("input_Liver_met"),
                       br(),
                       hr()
                )
              ),
              br(),
              hr(),
              br(),
              actionButton("start_prediction", "Start prediction"),
              hr(),
              htmlOutput("prediction_nomogram"),
              br(),
              br(),
              hr()
      ),
      tabItem("SurvivalandtreatmentafterCTx",
              h6("Figure. Overall survival after the first survival-prolonging chemotherapy after adjusting for left-truncation bias. To evaluate the association between prognostic factors and survival, a risk-set (number at risk) adjustment model was applied to adjust for left-truncation bias with survival package. Note that the analysis assumes quasi-independent left-truncation (conditional Kendall tau = 0)."),
              h6("  Take care of left-truncation bias."),
              fluidRow(
                column(4,
                       htmlOutputWithPopover(
                         "select_color_var_surv_CTx_3",
                         "左側切断バイアスの補正の有無：変更後はリロード",
                         "R survival packageによるrisk-set adjustment。Kendall tauが0のindependent truncationの場合に妥当性があります。"
                       ),
                       htmlOutputWithPopover(
                         "select_color_var_surv_CTx_1",
                         "生存期間の測定開始日：変更後はリロード",
                         "CGP test dateにした場合は左側切断のないCGP検査後の生存期間解析です。"
                       ),
                       actionButton("color_var_surv_CTx_reload", "Reload")),
                column(4,
                       htmlOutput("select_color_var_surv_CTx_2")
                ),
                column(4,
                       )
              ),
              hr(),
              plotOutput('figure_survival_CTx_1_2',
                         height = "800px",
                         width = "800px"),
              hr(),
              h6("Raw data"),
              DT::dataTableOutput("figure_survival_CTx_2_data_2_raw")
      ),
      tabItem("SurvivalandtreatmentafterCTx2",
              h6("Figure. Overall survival after the first survival-prolonging chemotherapy after adjusting for left-truncation bias. To evaluate the association between prognostic factors and survival, a risk-set (number at risk) adjustment model was applied to adjust for left-truncation bias with survival package. Note that the analysis assumes quasi-independent left-truncation (conditional Kendall tau = 0)."),
              h6("  Take care of left-truncation bias."),
              plotOutput('figure_survival_CTx_interactive_1',
                         height = "800px",
                         width = "800px"),
              hr(),
              fluidRow(
                column(3,
                       h6("Group 1"),
                       htmlOutput("select_gene_survival_interactive_1_P_1"),
                       htmlOutput("select_gene_survival_interactive_1_P_2"),
                       htmlOutput("select_gene_survival_interactive_1_W"),
                       htmlOutput("select_gene_survival_interactive_1_D"),
                       htmlOutput("select_gene_survival_interactive_1_ND"),
                       htmlOutput("select_gene_survival_interactive_1_L"),
                       htmlOutput("select_gene_survival_interactive_1_R")
                ),
                column(3,
                       h6("   "),
                       htmlOutput("select_gene_survival_interactive_1_A"),
                       htmlOutput("select_gene_survival_interactive_1_S"),
                       htmlOutput("select_gene_survival_interactive_1_H"),
                       htmlOutput("select_gene_survival_interactive_1_C"),
                       htmlOutput("select_gene_survival_interactive_1_M"),
                       htmlOutput("select_gene_survival_interactive_1_P")
                ),
                column(3,
                       h6("Group 2"),
                       htmlOutput("select_gene_survival_interactive_2_P_1"),
                       htmlOutput("select_gene_survival_interactive_2_P_2"),
                       htmlOutput("select_gene_survival_interactive_2_W"),
                       htmlOutput("select_gene_survival_interactive_2_D"),
                       htmlOutput("select_gene_survival_interactive_2_ND"),
                       htmlOutput("select_gene_survival_interactive_2_L"),
                       htmlOutput("select_gene_survival_interactive_2_R")
                ),
                column(3,
                       h6("   "),
                       htmlOutput("select_gene_survival_interactive_2_A"),
                       htmlOutput("select_gene_survival_interactive_2_S"),
                       htmlOutput("select_gene_survival_interactive_2_H"),
                       htmlOutput("select_gene_survival_interactive_2_C"),
                       htmlOutput("select_gene_survival_interactive_2_M"),
                       htmlOutput("select_gene_survival_interactive_2_P")
                )
              ),
              br(),
              br(),
              br(),
              br(),
              hr()
      ),
      tabItem("ControlCustom",
              h6("Figure. Overall survival after the first survival-prolonging chemotherapy after adjusting for left-truncation bias. To evaluate the association between prognostic factors and survival, a risk-set (number at risk) adjustment model was applied to adjust for left-truncation bias with survival package. Note that the analysis assumes quasi-independent left-truncation (conditional Kendall tau = 0)."),
              plotOutput('figure_survival_CTx_interactive_1_control',
                         height = "800px",
                         width = "800px"),
              hr(),
              htmlOutput("select_stage4_survival_rate"),
              htmlOutput("select_gene_survival_interactive_1_P_1_control_forest"),
              hr(),
              # htmlOutput("select_Control_simulation_llogis_weibull"),
              hr(),
              fluidRow(
                column(3,
                       h6("Group 1"),
                       htmlOutput("select_gene_survival_interactive_1_P_1_control"),
                       htmlOutput("select_gene_survival_interactive_1_P_2_control"),
                       htmlOutput("select_gene_survival_interactive_1_W_control"),
                       htmlOutput("select_gene_survival_interactive_1_D_control"),
                       htmlOutput("select_gene_survival_interactive_1_ND_control")
                ),
                column(3,
                       h6("   "),
                       htmlOutput("select_gene_survival_interactive_1_A_control"),
                       htmlOutput("select_gene_survival_interactive_1_S_control"),
                       htmlOutput("select_gene_survival_interactive_1_H_control")
                ),
                column(3,
                       h6("Group 2"),
                       htmlOutput("select_gene_survival_interactive_2_P_1_control"),
                       htmlOutput("select_gene_survival_interactive_2_P_2_control"),
                       htmlOutput("select_gene_survival_interactive_2_W_control"),
                       htmlOutput("select_gene_survival_interactive_2_D_control"),
                       htmlOutput("select_gene_survival_interactive_2_ND_control")
                ),
                column(3,
                       h6("   "),
                       htmlOutput("select_gene_survival_interactive_2_A_control"),
                       htmlOutput("select_gene_survival_interactive_2_S_control"),
                       htmlOutput("select_gene_survival_interactive_2_H_control")
                )
              ),
              # プロット出力の近くに配置するUIコード（改善版：年齢階級別OSキャリブレーション + mixture target 表示に整合）
              tags$details(
                style = "background-color: #f8f9fa; border: 1px solid #dee2e6; border-radius: 5px; padding: 15px; margin-top: 15px; margin-bottom: 20px;",

                tags$summary(
                  style = "font-weight: bold; font-size: 16px; cursor: pointer; color: #2c3e50; outline: none;",
                  icon("circle-info"), " About this analysis"
                ),

                tags$div(
                  style = "margin-top: 15px; font-size: 14px; color: #333333; line-height: 1.6;",

                  tags$p(
                    "本アプリでは、リアルワールドデータ（RWD）であるCGP検査コホートの生存期間を、院内がん登録（マクロデータ）で得られる",
                    tags$strong("年齢階級別（1～5年）OS"),
                    "に整合するように補正し、遺伝子変異や臨床因子の",
                    tags$strong("独立した予後インパクト（Time Ratio; TR）"),
                    "を推定します。"
                  ),

                  tags$p(
                    "ただし、観測できない背景因子（例：PS、臓器機能、治療適格性、医師の選択）に由来する",
                    tags$strong("残余交絡"),
                    "は完全には除去できません。したがって本解析は「因果効果の断定」ではなく、",
                    tags$strong("観測可能な範囲で標準化した上での関連（予後インパクト）"),
                    "として解釈してください。"
                  ),

                  tags$h4(style = "color: #2980b9; font-size: 15px; font-weight: bold; margin-top: 20px;",
                          "補正で扱っている3つの主要な歪み"),
                  tags$ul(
                    tags$li(
                      tags$strong("年齢構成の違い（Case-mixのズレ）: "),
                      "CGPコホートは一般集団（院内がん登録）と年齢分布が異なることが多く、そのまま比較すると生存曲線が歪みます。"
                    ),
                    tags$li(
                      tags$strong("CGP到達の選択（生存者バイアス／左側切断に類似）: "),
                      "CGP検査を受けた患者は「検査に到達できるまで生存した」集団であり、診断直後に死亡した患者は観測されません。"
                    ),
                    tags$li(
                      tags$strong("検査到達時期と予後の相関（Dependent truncation）: "),
                      "診断からCGPまでが短い患者は進行が速いことが多く、検査後の余命も短いという生物学的な相関が生じます。"
                    )
                  ),

                  tags$h4(style = "color: #2980b9; font-size: 15px; font-weight: bold; margin-top: 20px;",
                          "改善した補正アプローチ：年齢階級別OSキャリブレーション + モデル推定"),
                  tags$ol(
                    tags$li(
                      tags$strong("外部情報（院内がん登録）の取り込み: "),
                      "院内がん登録から得られる「年齢階級別の1～5年OS（5点）」を参照情報として使用します。"
                    ),
                    tags$li(
                      tags$strong("年齢階級ごとのキャリブレーション重み（Curve matching）: "),
                      "CGPコホートの観測OS（time_all）に対し、年齢階級ごとに重み（iptw）を最適化し、",
                      "重み付きKM曲線が外部の1～5年OS点（平滑化した曲線）に一致するように調整します。",
                      tags$br(),
                      tags$span(style="font-size: 13px; color: #7f8c8d;",
                                "※ 重みは「年齢階級別の曲線」を合わせるため、単一の全年齢曲線に必ず一致するわけではありません。")
                    ),
                    tags$li(
                      tags$strong("Mixture target（混合ターゲット）での可視化: "),
                      "可視化では、解析対象集団（例：Group 1/2）の年齢構成に合わせて、",
                      "年齢階級別の外部曲線を混合した",
                      tags$strong("mixture target"),
                      "（外部期待曲線）を重ねて表示します。これにより「年齢構成の違い」による見かけのズレを抑えた比較ができます。"
                    ),
                    tags$li(
                      tags$strong("群間比較（HR）と指標表示: "),
                      "群間の差は、重み付きCoxモデル（ロバスト分散）で",
                      tags$strong("ハザード比（HR）"),
                      "を推定し、95%信頼区間とともにタイトルに表示します。",
                      tags$br(),
                      tags$span(style="font-size: 13px; color: #7f8c8d;",
                                "※ どちらかの群でイベントが極端に少ない場合、HRが不安定/推定不能（NA）になることがあります。")
                    ),
                    tags$li(
                      tags$strong("中央値OS（95%CI）の表示: "),
                      "重み付きKMから群ごとの中央値OSと95%CIを算出し、タイトルに表示します。"
                    )
                  ),

                  tags$h4(style = "color: #e67e22; font-size: 15px; font-weight: bold; margin-top: 20px;",
                          "ESS（Effective Sample Size; 有効サンプルサイズ）とは？"),
                  tags$p(
                    "重み付けにより一部の症例が大きな重みを持つと、推定の不確実性が増えます。ESSは",
                    tags$strong("「重み付き解析が、何人分の情報量に相当するか」"),
                    "を表す指標で、概ね",
                    tags$code("ESS=(Σw)^2/Σ(w^2)"),
                    "で計算します。"
                  ),
                  tags$ul(
                    tags$li(tags$strong("ESS ≈ N: "), "重みがほぼ均一で情報損失が小さい（安定）。"),
                    tags$li(tags$strong("ESS が小さい: "), "少数の症例が推定を支配しやすく、結果が不安定になりやすい。"),
                    tags$li(tags$strong("小数でも正常: "), "ESSは「等価サンプルサイズ」であり連続量なので小数になります。")
                  ),

                  tags$h4(style = "color: #e74c3c; font-size: 15px; font-weight: bold; margin-top: 20px;",
                          "フォレストプロットの見方：Time Ratio (TR) とは？"),
                  tags$p(
                    "フォレストプロットでは、CoxモデルのHRではなく、AFTモデルに基づく",
                    tags$strong("Time Ratio（時間比・加速係数; TR）"),
                    "を用います。TRは「生存時間が何倍に伸縮するか」を表す直感的な指標です。"
                  ),
                  tags$ul(
                    tags$li(tags$strong("TR > 1.0 : 予後良好"), "（例：TR=1.5なら、生存期間が1.5倍に延びる）"),
                    tags$li(tags$strong("TR < 1.0 : 予後不良"), "（例：TR=0.5なら、生存期間が半分に縮む）"),
                    tags$li(tags$strong("TR = 1.0 : 影響なし"))
                  ),
                  tags$p(
                    style = "font-size: 13px; color: #7f8c8d; margin-top: 10px;",
                    "※ 点は点推定値、エラーバーは95%信頼区間を示します。TR=1.0を跨がなければ統計的に有意な関連が示唆されます。"
                  ),

                  tags$h4(style = "color: #34495e; font-size: 15px; font-weight: bold; margin-top: 20px;",
                          "重要な注意点（解釈）"),
                  tags$ul(
                    tags$li(
                      tags$strong("曲線が一致しない＝即バイアス除去失敗、とは限りません: "),
                      "年齢階級別に合わせている場合、全年齢の外部曲線と一致しないことがあります。必ずmixture targetとの比較で確認してください。"
                    ),
                    tags$li(
                      tags$strong("残余交絡の可能性: "),
                      "年齢以外（PS、治療適格性、重症度など）の未観測因子が群間で異なる場合、補正後も差が残る可能性があります。"
                    ),
                    tags$li(
                      tags$strong("イベントが少ない群では推定が不安定: "),
                      "HRや中央値CIが広くなる、あるいは推定不能になる場合があります。"
                    )
                  )
                )
              ),
              plotOutput("forest_plot_multivariate"),
              br(),
              br(),
              br(),
              br(),
              br(),
              br(),
              br(),
              br(),
              br(),
              br(),
              hr()
      ),
      tabItem("Simulation_Study",
              fluidPage(
                titlePanel("Simulation Study: External data based calibration"),

                sidebarLayout(
                  sidebarPanel(
                    h4("Population & Target Gene Settings"),
                    numericInput("sim_n", "CGP Sample Size (N):", 1000, min = 500, max = 5000),
                    numericInput("sim_mut_freq", "Target Gene Mutation Frequency (%):", 20, min = 1, max = 100, step = 1),
                    numericInput("sim_true_af", "True Target Gene AF (Time Ratio):", 1.5, min = 0.1, max = 5.0, step = 0.1),

                    numericInput("sim_true_med", "True Baseline Median OS (Years):", 2.0, min = 0.5, max = 10.0, step = 0.5),
                    numericInput("sim_true_shape", "True Baseline Shape (Log-logistic):", 2.0, min = 0.5, max = 5.0, step = 0.1),

                    h4("Left-Truncation (T1) Pattern"),
                    radioButtons("sim_t1_pattern", "Timing of CGP test (T1):",
                                 choices = c("Quasi-independent (Random during survival)" = "indep",
                                             "Early phase (~30% of total survival)of survival" = "early",
                                             "Dependent Truncation (early phase)" = "dep_1yr",
                                             "Dependent Truncation (late phase)" = "dep_2yr")),

                    h4("Censoring Pattern (C2)"),
                    radioButtons("sim_cens_pattern", "Timing of Censoring:",
                                 choices = c("Independent (Constant rate)" = "indep",
                                             "Early dropout (Hazard decreases)" = "early",
                                             "U-shape (Early & Late censoring)" = "ushape",
                                             "Peak at ~1 year (Fixed mode Weibull)" = "peak1y")),
                    numericInput("sim_cens_rate", "Target Censoring Rate (%):", 30, min = 10, max = 80, step = 5),

                    hr(),
                    actionButton("run_sim", "Run Single Simulation", class = "btn-primary", width = "100%"),
                    br(), br(),
                    actionButton("run_sim_multi", "Run 400 Simulations (Takes ~5 mins)", class = "btn-warning", width = "100%")
                  ),

                  mainPanel(
                    h4("Simulation Results"),

                    conditionalPanel(
                      condition = "input.run_sim > 0",
                      h5(tags$b("Single Run Estimates (Point Estimate & 95% CI)")),
                      tableOutput("sim_result_table"),
                      fluidRow(
                        column(12, plotOutput("sim_survival_plot", height = "450px"))
                      )
                    ),
                    conditionalPanel(
                      condition = "input.run_sim_multi > 0",
                      h5(tags$b("400 Iterations Summary (Mean, MSE, and Coverage Rate [CR])")),
                      tableOutput("sim_multi_result_table"),

                      # --- ここから下が重要 (Fig 1 - 3 の表示枠) ---
                      hr(),
                      h4("Visualizations for Manuscript (Fig 1 - 3)"),
                      fluidRow(
                        column(12, plotOutput("sim_multi_fig1", height = "450px"))
                      ),
                      br(),
                      fluidRow(
                        column(6, plotOutput("sim_multi_fig2", height = "450px")),
                        column(6, plotOutput("sim_multi_fig3", height = "450px"))
                      )
                    )
                  )
                )
              )
      ),
      tabItem("Copula_Model",
               fluidPage(
                 titlePanel("Univariate Dependent Truncation: Copula vs Lynden-Bell"),

                 sidebarLayout(
                   sidebarPanel(
                     h4("Simulation Parameters"),
                     numericInput("cop_n", "Initial Cohort Size (Macro N):", 2000, min = 500, max = 5000),
                     sliderInput("cop_tau", "Kendall's Tau (Dependence between T and T1):", min = 0.1, max = 0.8, value = 0.5, step = 0.1),
                     numericInput("cop_cens", "Censoring Rate (%):", 30, min = 0, max = 80, step = 5),

                     hr(),
                     actionButton("run_copula", "Run Copula Simulation", class = "btn-success", width = "100%"),

                     tags$p(style = "margin-top: 20px; font-size: 13px; color: #7f8c8d;",
                            "※ 依存性切断（Dependent Truncation）を解決するコピュラモデル（Frank Copula）の威力を確認するシンプルな単変量シミュレーションです。計算に数秒〜十数秒かかります。")
                   ),

                   mainPanel(
                     h4("Estimated Median Survival Times"),
                     tableOutput("copula_result_table"),

                     h4("Reconstructed Marginal Survival Curves"),
                     plotOutput("copula_survival_plot", height = "500px")
                   )
                 )
               )
      ),
      tabItem("Geneticvariantsandsurvivalforestplot2",
              h6("Figure. Overall survival after the first survival-prolonging chemotherapy after adjusting for left-truncation bias. To evaluate the association between oncogenic mutations and survival, a risk-set adjustment model was performed to adjust for left-truncation bias with survival package."),
              h6("  Take care of left-truncation bias."),
              plotOutput('figure_survival_CTx_2_2',
                         height = "1000px",
                         width = "1250px"),
              hr(),
              plotOutput('figure_survival_CTx_3_2',
                         height = "3600px",
                         width = "2000px"),
              hr(),
              DT::dataTableOutput("figure_survival_CTx_2_data_2")
      ),
      tabItem("Diagnosisandsurvivalforestplot2",
              plotOutput('figure_survival_CTx_4_2',
                         height = "1200px",
                         width = "1000px"),
              hr()
      ),
      tabItem("DiagnosisandsurvivalKM-curve2",
              h6("  Take care of left-truncation bias."),
              plotOutput('figure_survival_CTx_5_2',
                         height = "1200px",
                         width = "1000px"),
              hr(),
              h6("Figure. Overall survival after the first survival-prolonging chemotherapy after adjusting for left-truncation bias. To evaluate the association between oncogenic mutations and survival, a risk-set adjustment model was performed to adjust for left-truncation bias with survival package.")
      ),
      tabItem("HazardratioforsurvivalafterCTx_1",
              h6("  It takes minutes."),
              h6("  Take care of left-truncation bias."),
              plotOutput('figure_survival_CTx_5_1_2',
                         height = "1200px",
                         width = "1000px"),
              hr(),
              h6("Figure. Hazard ratio estimated by cox model with survival package.")
      ),
      tabItem("Survivalcorrectedforleft-truncationbias",
              h6("  It takes minutes."),
              fluidRow(
                column(4,
                       htmlOutput("select_figure_Bayes_max_samples"),
                       h6("This setting also applies to Bayesian estimation in other tabs."),
                       htmlOutput("select_Bayes_basic_var"),
                       actionButton("figure_Bayes_reload", "Reload")
                ),
                column(4,
                       actionButton("start_Bayes_basic_prediction", "Start overall cohort prediction")
                ),
                column(4
                )
              ),
              hr(),
              plotOutput('figure_survival_CTx_1',
                         height = "2500px",
                         width = "1000px"),
              hr(),
      ),
      tabItem("BayesCustom",
              plotOutput('figure_survival_CTx_compare',
                         height = "800px",
                         width = "800px"),
              hr(),
              actionButton("start_Bayes_compare_prediction", "Start 2-group prediction"),
              htmlOutput("select_Bayes_prediction_var"),
              hr(),
              fluidRow(
                column(3,
                       h6("Group 1"),
                       htmlOutput("select_gene_survival_interactive_1_P_1_Bayes"),
                       htmlOutput("select_gene_survival_interactive_1_P_2_Bayes"),
                       htmlOutput("select_gene_survival_interactive_1_W_Bayes"),
                       htmlOutput("select_gene_survival_interactive_1_D_Bayes"),
                       htmlOutput("select_gene_survival_interactive_1_ND_Bayes"),
                       htmlOutput("select_gene_survival_interactive_1_L_Bayes"),
                       htmlOutput("select_gene_survival_interactive_1_R_Bayes")
                ),
                column(3,
                       h6("   "),
                       htmlOutput("select_gene_survival_interactive_1_A_Bayes"),
                       htmlOutput("select_gene_survival_interactive_1_S_Bayes"),
                       htmlOutput("select_gene_survival_interactive_1_H_Bayes"),
                       htmlOutput("select_gene_survival_interactive_1_C_Bayes"),
                       htmlOutput("select_gene_survival_interactive_1_M_Bayes"),
                       htmlOutput("select_gene_survival_interactive_1_P_Bayes")
                ),
                column(3,
                       h6("Group 2"),
                       htmlOutput("select_gene_survival_interactive_2_P_1_Bayes"),
                       htmlOutput("select_gene_survival_interactive_2_P_2_Bayes"),
                       htmlOutput("select_gene_survival_interactive_2_W_Bayes"),
                       htmlOutput("select_gene_survival_interactive_2_D_Bayes"),
                       htmlOutput("select_gene_survival_interactive_2_ND_Bayes"),
                       htmlOutput("select_gene_survival_interactive_2_L_Bayes"),
                       htmlOutput("select_gene_survival_interactive_2_R_Bayes")
                ),
                column(3,
                       h6("   "),
                       htmlOutput("select_gene_survival_interactive_2_A_Bayes"),
                       htmlOutput("select_gene_survival_interactive_2_S_Bayes"),
                       htmlOutput("select_gene_survival_interactive_2_H_Bayes"),
                       htmlOutput("select_gene_survival_interactive_2_C_Bayes"),
                       htmlOutput("select_gene_survival_interactive_2_M_Bayes"),
                       htmlOutput("select_gene_survival_interactive_2_P_Bayes")
                )
              ),
              br(),
              br(),
              br(),
              br(),
              hr()
      ),
      tabItem("GeneticvariantsandsurvivalKM-curve",
              h6("  It takes minutes."),
              fluidRow(
                column(4,
                       htmlOutput("select_Bayes_mutation_var"),
                       htmlOutput("select_Bayes_mutation_no"),
                ),
                column(4,
                       actionButton("start_Bayes_mutation_prediction", "Start prediction"),
                ),
                column(4
                )
              ),
              hr(),
              plotOutput('figure_survival_CTx_3',
                         height = "3600px",
                         width = "1500px"),
              hr(),
              plotOutput('figure_survival_CTx_2',
                         height = "1000px",
                         width = "1250px"),
              hr(),
              DT::dataTableOutput("figure_survival_CTx_2_data"),
              h6(paste0("Figure. Overall survival after the first survival-prolonging chemotherapy after adjusting for left-truncation bias. To evaluate the association between oncogenic mutations and survival, a Bayesian survival simulation based on a semi-independent, two-hit model was performed to adjust for left-truncation bias. ",
                        "Two survival curves from the date of commencement of chemotherapy for prolonging survival to the date of CGP and from the CGP testing date to the date of death were fitted with Weibull distribution and log-logistic distribution, respectively. The overall survival curve from the first chemotherapy induction was approximated by merging these survival curves. ",
                        "Survival curves were obtained from each of the 8000 iterations of inference, and the median survival and 95% equal-tailed CIs were calculated. Bayesian inference was performed with the rstan package for R. P value of conditional Kendall tau statistics was calculated, and the survival curves were adjusted for length bias, using a structural transformation method with tranSurv package for R.")),
              HTML("<p>Tamura T, et al., Selection bias due to delayed comprehensive genomic profiling in Japan. Cancer Science, 2022. <a href='https://doi.org/10.1111/cas.15651'>Link for the paper</a></p>")
      ),
      tabItem("DiagnosisandsurvivalKM-curve",
              h6("  It takes minutes."),
              fluidRow(
                column(4,
                       htmlOutput("select_Bayes_diagnosis_var"),
                       htmlOutput("select_Bayes_diagnosis_no"),
                ),
                column(4,
                       actionButton("start_Bayes_diagnosis_prediction", "Start prediction"),
                ),
                column(4
                )
              ),
              hr(),
              plotOutput('figure_survival_CTx_5',
                         height = "3200px",
                         width = "3000px"),
              hr(),
              plotOutput('figure_survival_CTx_4',
                         height = "600px",
                         width = "1250px"),
              hr(),
              DT::dataTableOutput("figure_survival_CTx_5_table"),
              DT::dataTableOutput("figure_survival_CTx_4_data"),
              h6("Figure. Overall survival after the first survival-prolonging chemotherapy after adjusting for left-truncation bias. To evaluate the association between oncogenic mutations and survival, a Bayesian survival simulation based on a semi-independent, two-hit model was performed to adjust for left-truncation bias. Two survival curves from the date of commencement of chemotherapy for prolonging survival to the date of CGP and from the CGP testing date to the date of death were fitted with Weibull distribution and log-logistic distribution, respectively. The overall survival curve from the first chemotherapy induction was approximated by merging these survival curves. Survival curves were obtained from each of the 8000 iterations of inference, and the median survival and 95% equal-tailed CIs were calculated. Bayesian inference was performed with the rstan package for R."),
              HTML("<p>Tamura T, et al., Selection bias due to delayed comprehensive genomic profiling in Japan. Cancer Science, 2022. <a href='https://doi.org/10.1111/cas.15651'>Link for the paper</a></p>")
      ),
      tabItem("SurvivalSimurationKMCurve",
              fluidRow(
                column(3,strong("Simulation settings"),
                       hr(),
                       htmlOutput("input_shape_llogis"),
                       htmlOutput("input_scale_llogis"),
                       br(),
                       hr()
                ),
                column(3,strong(" "),
                       hr(),
                       htmlOutput("input_shape_CGP"),
                       htmlOutput("input_scale_CGP"),
                       br(),
                       hr()
                ),
                column(3,strong(" "),
                       hr(),
                       htmlOutput("input_shape_weibull"),
                       htmlOutput("input_scale_weibull"),
                       br(),
                       hr()
                ),
                column(3,strong(" "),
                       hr(),
                       htmlOutput("input_censor_rate"),
                       htmlOutput("input_test_patients"),
                       br(),
                       hr()
                )
              ),
              br(),
              hr(),
              actionButton("survival_simuration", "Left-truncation bias adjustment simulation"),
              br(),
              hr(),
              plotOutput('figure_bias_correction_simulation',
                         height = "1000px",
                         width = "1000px"),
              hr(),
              h6("Figure. Overall survival after the first survival-prolonging chemotherapy. "),
              HTML("<p>Tamura T, et al., Selection bias due to delayed comprehensive genomic profiling in Japan. Cancer Science, 2022. <a href='https://doi.org/10.1111/cas.15651'>Link for the paper</a></p>"),
              br(),
              verbatimTextOutput("text_bias_correction_simulation"),
              br(),
              br(),
              hr()
      ),

      tabItem("Drugperpatient",
              DT::dataTableOutput("table_drug_all_summary"),
              hr(),
              actionButton('show_download_confirm_drug', 'Download all drug data',
                           icon = icon("download"),
                           onclick = "confirmDownload('download_drug_data', 'FELIS downloaded raw data in Drug usage data tab')",
                           class = "btn-primary"),

              # 非表示のダウンロードボタン
              div(style = "visibility:hidden; position:absolute;",
                  downloadButton('download_drug_data', 'Hidden Download')
              )
      ),
      tabItem("Drugusebylineoftreatment",
              fluidRow(
                column(3,
                       strong("Drug response analysis"),
                       hr(),
                       htmlOutput("select_target_line"),
                       hr(),
                       htmlOutput("select_ToT_TTF"),
                       br(),
                       htmlOutput("select_multiple_used_drug"),
                       br(),
                       htmlOutput("select_drug_multi_gene"),
                       br(),
                       htmlOutput("select_drug"),
                       br(),
                       htmlOutput("select_drug_group_1"),
                       br(),
                       htmlOutput("select_drug_group_1_name"),
                       br(),
                       htmlOutput("select_drug_group_2"),
                       br(),
                       htmlOutput("select_drug_group_2_name"),
                       br(),
                       htmlOutput("select_drug_group_3"),
                       br(),
                       htmlOutput("select_drug_group_3_name"),
                       br(),
                       htmlOutput("select_drug_group_4"),
                       br(),
                       htmlOutput("select_drug_group_4_name"),
                       br()
                ),
                column(9,
                       h4("Overall drug usage"),
                       fluidRow(
                         column(3,
                                htmlOutput("select_table_var_drug_1")
                         ),
                         column(3,
                                htmlOutput("select_drug_table_layout")
                         ),
                         column(3,
                                htmlOutput("select_minimum_courses"),
                                actionButton("drug_table_reload", "Reload dataset with a new threshold")
                         )
                       ),
                       hr(),
                       gt_output("table_drug_all_1")
                )
              ),
              hr()
      ),
      tabItem("UseofdesignatedlinesanddrugswithToTinformationbymutationpattern",
              fluidRow(
                column(3,
                       htmlOutput("select_table_var_drug_2")
                ),
                column(3,
                       h6("Patients without treatment time excluded in treatment time dataset"),
                       h6("Patients with RECIST-NE excluded in objective response dataset"),
                       h6("Patients without treatment time  or with RECIST-NE excluded in adverse effect dataset"),
                       htmlOutput("select_table_var_drug_dataset")
                )
              ),
              hr(),
              hr(),
              gt_output("table_drug_ToT_1")
      ),
      tabItem("Timeontreatmentandpre-treatmentforthespecifiedtreatmentscatterplot",
              htmlOutput("select_ToT_var_1"),
              hr(),
              plotOutput('figure_drug_1',
                         height = "800px",
                         width = "800px"),
              hr(),
              plotOutput('figure_drug_3_forest',
                         height = "600px",
                         width = "1000px"),
              hr(),
              DT::dataTableOutput("figure_drug_3_forest_table"),
              h6(paste0("Figure. Time on treatment analysis for the survival-prolonging chemotherapy. ",
                        "Time on treatment represents the period from the start date of chemotherapy to the end date; ",
                        "if the patient was on medication at the time of CGP testing, the patient was censored; ",
                        "otherwise, the patient was terminated, and a survival curve was generated using the Kaplan-Meier method.\n"
              ))
      ),
      tabItem("ToT_interactive",
              h6("Figure. Treatment time."),
              hr(),
              plotOutput('figure_survival_drug_interactive_1',
                         height = "800px",
                         width = "800px"
              ),
              hr(),
              fluidRow(
                column(3,
                       h6("Group 1"),
                       htmlOutput("select_gene_survival_drug_interactive_1_P_1"),
                       htmlOutput("select_gene_survival_drug_interactive_1_P_2"),
                       htmlOutput("select_gene_survival_drug_interactive_1_W"),
                       htmlOutput("select_gene_survival_drug_interactive_1_D"),
                       htmlOutput("select_gene_survival_drug_interactive_1_L"),
                       htmlOutput("select_gene_survival_drug_interactive_1_AE"),
                       htmlOutput("select_gene_survival_drug_interactive_1_AED")
                ),
                column(3,
                       h6("   "),
                       htmlOutput("select_gene_survival_drug_interactive_1_A"),
                       htmlOutput("select_gene_survival_drug_interactive_1_S"),
                       htmlOutput("select_gene_survival_drug_interactive_1_H"),
                       htmlOutput("select_gene_survival_drug_interactive_1_C"),
                       htmlOutput("select_gene_survival_drug_interactive_1_M"),
                       htmlOutput("select_gene_survival_drug_interactive_1_R"),
                       htmlOutput("select_gene_survival_drug_interactive_1_AEG"),
                       htmlOutput("select_gene_survival_drug_interactive_1_PD_L1"),
                       htmlOutput("select_gene_survival_drug_interactive_1_EAE")
                ),
                column(3,
                       h6("Group 2"),
                       htmlOutput("select_gene_survival_drug_interactive_2_P_1"),
                       htmlOutput("select_gene_survival_drug_interactive_2_P_2"),
                       htmlOutput("select_gene_survival_drug_interactive_2_W"),
                       htmlOutput("select_gene_survival_drug_interactive_2_D"),
                       htmlOutput("select_gene_survival_drug_interactive_2_L"),
                       htmlOutput("select_gene_survival_drug_interactive_2_AE"),
                       htmlOutput("select_gene_survival_drug_interactive_2_AED")
                ),
                column(3,
                       h6("   "),
                       htmlOutput("select_gene_survival_drug_interactive_2_A"),
                       htmlOutput("select_gene_survival_drug_interactive_2_S"),
                       htmlOutput("select_gene_survival_drug_interactive_2_H"),
                       htmlOutput("select_gene_survival_drug_interactive_2_C"),
                       htmlOutput("select_gene_survival_drug_interactive_2_M"),
                       htmlOutput("select_gene_survival_drug_interactive_2_R"),
                       htmlOutput("select_gene_survival_drug_interactive_2_AEG"),
                       htmlOutput("select_gene_survival_drug_interactive_2_PD_L1"),
                       htmlOutput("select_gene_survival_drug_interactive_2_EAE")
                )
              ),
              br(),
              br(),
              br(),
              br(),
              hr()
      ),
      tabItem("TimeontreatmentbygenemutationclusterKM-curve",
              plotOutput('figure_drug_cluster_2',
                         height = "700px",
                         width = "1100px"),
              hr(),
              plotOutput('figure_drug_cluster',
                         height = "3500px",
                         width = "2000px"),
              DT::dataTableOutput("figure_drug_cluster_table")
      ),
      tabItem("Timeontreatmentbymutatedgenesforestplot",
              plotOutput('figure_drug_4',
                         height = "700px",
                         width = "1100px"),
              hr(),
              plotOutput('figure_drug_5',
                         height = "3500px",
                         width = "2000px"),
              DT::dataTableOutput("figure_drug_4_table")
      ),
      tabItem("TimeontreatmentandmutationsofinterestKM-curve",
              plotOutput('figure_drug_pattern',
                         height = "3500px",
                         width = "2000px")
      ),
      tabItem("Hazardratioontimeontreatment_1",
              gt_output('figure_drug_6_1'),
              hr(),
              h6("Table. Univariable and multiple variable regression analysis were performed with gtsummary package for R. Factors selected in the multivariable analysis were selected by variable decreasing method based on the Akaike information criterion with stat package for R. Variables with variance inflation factor > 10 were excluded to eliminate multicollinearity.")
      ),
      tabItem("Hazardratioontimeontreatment_2",
              gt_output('figure_drug_6_2'),
              hr(),
              h6("Table. Univariable and multiple variable regression analysis were performed with gtsummary package for R. Factors selected in the multivariable analysis were selected by variable decreasing method based on the Akaike information criterion with stat package for R. Variables with variance inflation factor > 10 were excluded to eliminate multicollinearity.")
      ),
      tabItem("VolcanoPlot_ToT_1",
              h6("Volcano plots for frequent regimens"),
              hr(),
              plotOutput('figure_volcano_ToT_1',
                         height = "600px",
                         width = "800px"),
              hr(),
              htmlOutput("select_table_var_volcano_1"),
              hr(),
              h6("Raw data for volcano plots of all regimens"),
              h6("Hazard ratio and p-value were calculated by cox regression model concerning pathology."),
              h6("All regimens, and genes in which more than or equal to 8 of the treated patients had mutations were included in the analysis."),
              hr(),
              DT::dataTableOutput("table_volcano_ToT")
      ),
      tabItem("VolcanoPlotORR_1",
              h6("Volcano plots for frequent regimens"),
              hr(),
              plotOutput('figure_volcano_1',
                         height = "600px",
                         width = "800px"),
              hr(),
              htmlOutput("select_table_var_volcano_2"),
              hr(),
              DT::dataTableOutput("table_volcano"),
              hr(),
              h6("Figure. Patients with objective response data treated with the specified drugs were divided into two groups: those who obtained an Objective response and those who did not, and their odds ratios and p-values were calculated and a volcano plot was plotted."),
              h6("Odds ratio and p-value were calculated by logistic regression model concerning pathology."),
              h6("All regimens, and genes in which more than or equal to 8 of the treated patients had mutations were included in the analysis."),
              h6("Objective response: CR or PR.")
      ),
      tabItem("Oddsratioonobjectiveresponserate_1",
              gt_output('figure_drug_7_1'),
              hr(),
              h6("Table. Univariable and multiple variable regression analysis were performed with gtsummary package for R. Factors selected in the multivariable analysis were selected by variable decreasing method based on the Akaike information criterion with stat package for R. Variables with variance inflation factor > 10 were excluded to eliminate multicollinearity."),
              h6("Candidate genes: arbitrary selected genes, the five most frequently mutated genes, genes with significance in odds ratio of objective response rate or time on treatment."),
              h6("Objective response: CR or PR.")
      ),
      tabItem("Oddsratioonobjectiveresponserate_2",
              gt_output('figure_drug_7_2'),
              hr(),
              h6("Table. Univariable and multiple variable regression analysis were performed with gtsummary package for R. Factors selected in the multivariable analysis were selected by variable decreasing method based on the Akaike information criterion with stat package for R. Variables with variance inflation factor > 10 were excluded to eliminate multicollinearity."),
              h6("Candidate genes: arbitrary selected genes, the five most frequently mutated genes, genes with significance in odds ratio of objective response rate or time on treatment."),
              h6("Objective response: CR or PR.")
      ),
      tabItem("Oddsratioondiseasecontrolrate",
              gt_output('figure_drug_8'),
              hr(),
              h6("Table. Univariable and multiple variable regression analysis were performed with gtsummary package for R. Factors selected in the multivariable analysis were selected by variable decreasing method based on the Akaike information criterion with stat package for R. Variables with variance inflation factor > 10 were excluded to eliminate multicollinearity."),
              h6("Candidate genes: arbitrary selected genes, the five most frequently mutated genes, genes with significance in odds ratio of objective response rate or time on treatment."),
              h6("Disease control: CR, PR, or SD.")
      ),
      tabItem("MutatedgenesandRECIST",
              htmlOutput("select_drug_ORR_table_var"),
              hr(),
              DT::dataTableOutput("table_outcome_3"),
              hr(),
              h6("OR: Objective response (CR or PR), ORR: Objective response rate, DC: Disease control (CR, PR, or SD), DCR: Disease control rate"),
              h6("95% confidence intervals were calculated using the Clopper-Pearson method.")
      ),
      tabItem("VolcanoPlotORR_1_AE",
              h6("Volcano plots for frequent regimens"),
              hr(),
              plotOutput('figure_volcano_1_AE',
                         height = "600px",
                         width = "800px"),
              hr(),
              htmlOutput("select_table_var_volcano_2_AE"),
              hr(),
              DT::dataTableOutput("table_volcano_AE"),
              hr(),
              h6("Figure. Patients with objective response data treated with the specified drugs were divided into two groups: those who obtained an Objective response and those who did not, and their odds ratios and p-values were calculated and a volcano plot was plotted."),
              h6("Odds ratio and p-value were calculated by logistic regression model concerning pathology."),
              h6("All regimens, and genes in which more than or equal to 8 of the treated patients had mutations were included in the analysis.")
      ),
      tabItem("Oddsratioonobjectiveresponserate_1_AE",
              gt_output('figure_drug_9_1'),
              hr(),
              h6("Table. Univariable and multiple variable regression analysis were performed with gtsummary package for R. Factors selected in the multivariable analysis were selected by variable decreasing method based on the Akaike information criterion with stat package for R. Variables with variance inflation factor > 10 were excluded to eliminate multicollinearity."),
              h6("Candidate genes: arbitrary selected genes, the five most frequently mutated genes, genes with significance in odds ratio of objective response rate or time on treatment."),
              h6("Objective response: CR or PR.")
      ),
      tabItem("Oddsratioonobjectiveresponserate_2_AE",
              gt_output('figure_drug_9_2'),
              hr(),
              h6("Table. Univariable and multiple variable regression analysis were performed with gtsummary package for R. Factors selected in the multivariable analysis were selected by variable decreasing method based on the Akaike information criterion with stat package for R. Variables with variance inflation factor > 10 were excluded to eliminate multicollinearity."),
              h6("Candidate genes: arbitrary selected genes, the five most frequently mutated genes, genes with significance in odds ratio of objective response rate or time on treatment."),
              h6("Objective response: CR or PR.")
      ),
      tabItem("Cumulative_incidence_AE",
              h6("Cumulative Incidence of Adverse Events"),
              hr(),
              htmlOutput("select_figure_CI_AE_var"),
              htmlOutput("select_AE_max_samples"),
              hr(),
              plotOutput('figure_CI_AE',
                         height = "800px",
                         width = "800px"),
              hr(),
              h6("Cumulative incidence of adverse events stratified by drug effectiveness, accounting for the competing risk of treatment completion. The observation period was defined as 90 days from treatment completion to capture both acute and delayed adverse events. Blue line: patients with objective response; Red line: patients without response. Shaded areas represent 95% confidence intervals. Statistical comparison was performed using Gray's test. The subdistribution hazard ratio with 95% confidence interval and p-value from the Fine-Gray competing risk regression model adjusted for age, sex, smoking status, diagnosis, and treatment line are displayed."),
              h6("No Response: PD/SD, Response: PR/CR")
      ),
      tabItem("Survival_drug",
              fluidRow(
                column(3,
                       htmlOutput("select_figure_survival_drug_var"),
                       htmlOutput("select_figure_survival_drug_var_2")
                ),
                column(3,
                       htmlOutput("select_drug_survival_gene"),
                       htmlOutput("select_figure_Drug_Bayes_max_samples")
                ),
                column(3,
                       actionButton("figure_survival_drug_reload", "Analyze")
                )
              ),
              plotOutput('figure_survival_drug',
                         height = "800px",
                         width = "800px")
      ),
      tabItem("Instruction",
              includeMarkdown("www/README.md")
      ),
      tabItem("Instruction_Eng",
              includeMarkdown("www/README_ENG.md")
      ),
      tabItem("Tips",
              includeMarkdown("www/Tips.md")
      ),
      tabItem("Tips_Eng",
              includeMarkdown("www/Tips_ENG.md")
      )
    ),
    hr(),
    br()
  )
)
