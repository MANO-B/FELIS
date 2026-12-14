
# ============================================================
# Additional analyses for manuscript revision
# Reviewer 1: comments 3 and 5
# ============================================================

define_enrollment_period <- function(
    date,
    cutoff = as.Date("2025-07-31")
) {

  date <- as.Date(date)

  period <- dplyr::case_when(

    date >= as.Date("2019-06-01") &
      date < as.Date("2022-01-01") ~
      "2019-2021",

    date >= as.Date("2022-01-01") &
      date < as.Date("2024-01-01") ~
      "2022-2023",

    date >= as.Date("2024-01-01") &
      date <= cutoff ~
      "2024-2025",

    TRUE ~ NA_character_
  )

  factor(

    period,

    levels = c(
      "2019-2021",
      "2022-2023",
      "2024-2025"
    )
  )
}


# ============================================================
# Patient-level dataset for additional revision analyses
# ============================================================

prepare_revision_cohort <- function(
    case_data,
    outcome3,
    evidence_ids,
    cutoff = as.Date("2025-07-31")
) {

  d <- case_data %>%

    dplyr::transmute(

      ID =
        C.CAT調査結果.基本項目.ハッシュID,

      Enrollment_date =
        as.Date(症例.管理情報.登録日),

      Enrollment_period =
        define_enrollment_period(
          Enrollment_date,
          cutoff
        ),

      Enrollment_year =
        format(Enrollment_date, "%Y"),

      Histology_original =
        as.character(
          症例.基本情報.がん種.OncoTree.
        ),

      OncoTree_LEVEL1 =
        as.character(
          症例.基本情報.がん種.OncoTree.LEVEL1.
        ),

      Outcome1 = as.integer(
        ID %in% evidence_ids
      ),

      Outcome2 = suppressWarnings(
        as.integer(as.character(EP_option))
      ),

      Outcome3 = suppressWarnings(
        as.integer(as.character(EP_treat))
      ),

      OS_time = time_enroll_final,

      OS_status = censor,

      Potential_followup_days =
        as.numeric(
          cutoff - Enrollment_date
        )
    )

  stopifnot(
    anyDuplicated(d$ID) == 0L,
    anyDuplicated(outcome3$ID) == 0L
  )

  # Preserve unknown outcome status

  d$Outcome2[
    !d$Outcome2 %in% c(0L, 1L)
  ] <- NA_integer_

  d$Outcome3[
    !d$Outcome3 %in% c(0L, 1L)
  ] <- NA_integer_

  d <- d %>%

    dplyr::left_join(
      outcome3,
      by = "ID"
    )

  return(d)
}


# ============================================================
# Follow-up summary using reverse Kaplan-Meier
# ============================================================

revision_followup_summary <- function(
    data
) {

  d <- as.data.frame(data)

  valid <-

    is.finite(d$OS_time) &

    d$OS_time >= 0 &

    d$OS_status %in% c(0L, 1L)

  d <- d[valid, , drop = FALSE]

  if (nrow(d) == 0L) {

    return(
      c(
        N = 0,
        Q1 = NA_real_,
        Median = NA_real_,
        Q3 = NA_real_
      )
    )
  }

  fit <- survival::survfit(

    survival::Surv(

      OS_time,

      OS_status == 0L

    ) ~ 1,

    data = d
  )

  q <- stats::quantile(

    fit,

    probs = c(
      0.25, 0.50, 0.75
    )
  )$quantile

  c(

    N = nrow(d),

    Q1 = unname(q[1]) / 365.25 * 12,

    Median = unname(q[2]) / 365.25 * 12,

    Q3 = unname(q[3]) / 365.25 * 12
  )
}


# ============================================================
# Descriptive analysis by enrollment period
# ============================================================

summarize_revision_outcomes <- function(
    data,
    group_var = "Enrollment_period"
) {

  d <- as.data.frame(data)

  groups <- split(

    d,

    d[[group_var]],

    drop = TRUE
  )

  out <- lapply(

    names(groups),

    function(g) {

      z <- groups[[g]]

      followup <-
        revision_followup_summary(z)

      n1 <- sum(!is.na(z$Outcome1))
      n2 <- sum(!is.na(z$Outcome2))
      n3 <- sum(!is.na(z$Outcome3))

      e1 <- sum(z$Outcome1 == 1L, na.rm = TRUE)
      e2 <- sum(z$Outcome2 == 1L, na.rm = TRUE)
      e3 <- sum(z$Outcome3 == 1L, na.rm = TRUE)

      valid_cr <- z$cr_valid %in% TRUE

      recommended <- z$Outcome2 %in% 1L

      n_recommended_known <-
        sum(
          recommended &
            !is.na(z$Outcome3)
        )

      data.frame(

        Group = g,

        N = nrow(z),

        Outcome1_N = n1,

        Outcome1_positive = e1,

        Outcome1_pct =
          if (n1 > 0) 100 * e1 / n1 else NA_real_,

        Outcome2_N = n2,

        Outcome2_positive = e2,

        Outcome2_pct =
          if (n2 > 0) 100 * e2 / n2 else NA_real_,

        Outcome3_N = n3,

        Outcome3_positive = e3,

        Outcome3_pct =
          if (n3 > 0) 100 * e3 / n3 else NA_real_,

        Treatment_pct_among_recommended =
          if (n_recommended_known > 0) {

            100 * sum(

              recommended &
                z$Outcome3 %in% 1L

            ) / n_recommended_known

          } else {
            NA_real_
          },

        Valid_CR = sum(valid_cr),

        Excluded_CR = sum(!valid_cr),

        Treatment_CR = sum(
          valid_cr &
            z$cr_status %in% 1L
        ),

        Death_CR = sum(
          valid_cr &
            z$cr_status %in% 2L
        ),

        Censored_CR = sum(
          valid_cr &
            z$cr_status %in% 0L
        ),

        Followup_N = followup["N"],

        Followup_Q1_months =
          followup["Q1"],

        Followup_median_months =
          followup["Median"],

        Followup_Q3_months =
          followup["Q3"],

        Potential_followup_12m_N =
          sum(

            z$Potential_followup_days >= 365.25,

            na.rm = TRUE
          ),

        row.names = NULL
      )
    }
  )

  dplyr::bind_rows(out)
}


# ============================================================
# Competing risk analysis by enrollment period
# ============================================================

revision_period_cif <- function(
    data,
    group_var = "Enrollment_period",
    months = c(3, 6, 12, 24),
    min_at_risk = 20L
) {

  d <- data %>%

    dplyr::filter(

      cr_valid %in% TRUE,

      !is.na(.data[[group_var]])
    ) %>%

    as.data.frame()

  d$Analysis_group <- droplevels(
    factor(d[[group_var]])
  )

  if (nrow(d) == 0L) {
    stop("No valid competing-risk observations.")
  }

  groups <- levels(d$Analysis_group)

  times <- months * 365.25 / 12

  # Overall Gray's test

  ci <- cmprsk::cuminc(

    ftime = d$cr_time,

    fstatus = d$cr_status,

    group = d$Analysis_group,

    cencode = 0
  )

  gray_test <- if (is.null(ci$Tests)) {

    NULL

  } else {

    data.frame(

      Event = rownames(ci$Tests),

      ci$Tests,

      row.names = NULL
    )
  }

  # Group-specific CIFs

  cif_table <- dplyr::bind_rows(

    lapply(groups, function(g) {

      z <- d[
        d$Analysis_group == g,
        ,
        drop = FALSE
      ]

      fit <- cmprsk::cuminc(

        ftime = z$cr_time,

        fstatus = z$cr_status,

        cencode = 0
      )

      risk_n <- vapply(

        times,

        function(t) {
          sum(z$cr_time >= t)
        },

        integer(1)
      )

      dplyr::bind_rows(

        lapply(c(1L, 2L), function(event) {

          key <- paste("1", event)

          if (key %in% names(fit)) {

            tp <- cmprsk::timepoints(
              fit,
              times = times
            )

            estimate <- as.numeric(
              tp$est[key, ]
            )

            variance <- as.numeric(
              tp$var[key, ]
            )

          } else {

            estimate <- rep(
              0,
              length(times)
            )

            variance <- rep(
              0,
              length(times)
            )
          }

          supported <-

            times <= max(z$cr_time) &

            risk_n >= min_at_risk

          estimate[!supported] <- NA_real_
          variance[!supported] <- NA_real_

          se <- sqrt(
            pmax(variance, 0)
          )

          data.frame(

            Group = g,

            N = nrow(z),

            Event = ifelse(

              event == 1L,

              "Recommended therapy",

              "Death before therapy"
            ),

            Months = months,

            CIF = estimate,

            SE = se,

            Lower = pmax(
              0,
              estimate - 1.96 * se
            ),

            Upper = pmin(
              1,
              estimate + 1.96 * se
            ),

            N_at_risk = risk_n,

            Supported = supported
          )
        })
      )
    })
  )

  # CIF plotting dataset

  curve_data <- dplyr::bind_rows(

    lapply(groups, function(g) {

      z <- d[
        d$Analysis_group == g,
        ,
        drop = FALSE
      ]

      dplyr::bind_rows(

        lapply(c(1L, 2L), function(event) {

          key <- paste(g, event)

          if (key %in% names(ci)) {

            obj <- ci[[key]]

            data.frame(

              Group = g,

              Event = ifelse(

                event == 1L,

                "Recommended therapy",

                "Death before therapy"
              ),

              Time_days = obj$time,

              Months =
                obj$time / 365.25 * 12,

              CIF = obj$est,

              SE = sqrt(
                pmax(obj$var, 0)
              )
            )

          } else {

            data.frame(

              Group = g,

              Event = ifelse(

                event == 1L,

                "Recommended therapy",

                "Death before therapy"
              ),

              Time_days = c(
                0,
                max(z$cr_time)
              ),

              Months = c(
                0,
                max(z$cr_time) / 365.25 * 12
              ),

              CIF = 0,

              SE = 0
            )
          }
        })
      )
    })
  )

  curve_data <- curve_data %>%

    dplyr::mutate(

      Lower = pmax(
        0,
        CIF - 1.96 * SE
      ),

      Upper = pmin(
        1,
        CIF + 1.96 * SE
      )
    )

  list(

    summary = cif_table,

    curves = curve_data,

    gray_test = gray_test,

    cuminc = ci
  )
}


# ============================================================
# Administratively truncate competing-risk follow-up
# ============================================================

truncate_revision_cr <- function(
    data,
    months = 12
) {

  horizon <- months * 365.25 / 12

  data %>%

    dplyr::mutate(

      cr_status = dplyr::if_else(

        cr_valid %in% TRUE &
          cr_time > horizon,

        0L,

        as.integer(cr_status)
      ),

      cr_time = dplyr::if_else(

        cr_valid %in% TRUE,

        pmin(cr_time, horizon),

        cr_time
      )
    )
}


# ============================================================
# Adjusted association between enrollment period and
# initiation of recommended therapy
# ============================================================

fit_revision_period_fg <- function(
    data_fg,
    revision_cohort,
    predictors,
    months = 12
) {

  d <- data_fg %>%

    dplyr::left_join(

      revision_cohort %>%

        dplyr::select(
          ID,
          Enrollment_period,
          Potential_followup_days
        ),

      by = "ID"
    ) %>%

    dplyr::filter(

      cr_valid %in% TRUE,

      !is.na(Enrollment_period)
    )

  # Use the same clinical predictors as the primary model.
  # Best_effect is excluded because of linear dependency
  # with the number of prior treatment lines.

  predictors <- setdiff(

    predictors,

    c(
      "Best_effect",
      "Enrollment_period"
    )
  )

  # Common complete-case population for both models

  required <- unique(c(

    "Enrollment_period",

    predictors
  ))

  d <- d %>%

    dplyr::filter(

      stats::complete.cases(

        dplyr::select(

          .,

          dplyr::all_of(required)
        )
      )
    )

  model_data <- list(

    "All periods" = d,

    "Potential follow-up >= 12 months" =
      d %>%

      dplyr::filter(

        Potential_followup_days >=
          months * 365.25 / 12
      ),

    "2019-2023 only" =
      d %>%

      dplyr::filter(

        Enrollment_period %in% c(

          "2019-2021",

          "2022-2023"
        )
      )
  )

  model_predictors <- list(

    "Model 1: without panel" = c(

      "Enrollment_period",

      setdiff(
        predictors,
        "Panel"
      )
    ),

    "Model 2: with panel" = c(

      "Enrollment_period",

      predictors
    )
  )

  results <- list()

  for (cohort_name in names(model_data)) {

    z <- truncate_revision_cr(

      model_data[[cohort_name]],

      months = months
    )

    z$Enrollment_period <- droplevels(
      z$Enrollment_period
    )

    if (

      length(unique(z$Enrollment_period)) < 2L ||

      !"2019-2021" %in% z$Enrollment_period

    ) {
      next
    }

    for (model_name in names(model_predictors)) {

      fit <- tryCatch(

        fit_fg_model(

          data = z,

          predictors =
            model_predictors[[model_name]],

          times = months * 365.25 / 12
        ),

        error = function(e) e
      )

      key <- paste(

        cohort_name,

        model_name,

        sep = " / "
      )

      results[[key]] <- list(

        cohort = cohort_name,

        model = model_name,

        fit = fit
      )
    }
  }

  coefficients <- dplyr::bind_rows(

    lapply(results, function(x) {

      if (inherits(x$fit, "error")) {

        return(

          data.frame(

            Cohort = x$cohort,

            Model = x$model,

            Error = conditionMessage(x$fit)
          )
        )
      }

      # Use the fitted coefficients and covariance matrix.

      beta <- x$fit$model$crrFit$coef

      V <- x$fit$model$crrFit$var

      se <- sqrt(diag(V))

      idx <- grep(

        "^Enrollment_period",

        names(beta)
      )

      if (length(idx) == 0L) {

        return(

          data.frame(

            Cohort = x$cohort,

            Model = x$model,

            Error =
              "Enrollment_period was not estimable."
          )
        )
      }

      data.frame(

        Cohort = x$cohort,

        Model = x$model,

        N = nrow(x$fit$data),

        Treatment = sum(
          x$fit$data$cr_status == 1L
        ),

        Variable = names(beta)[idx],

        sHR = exp(beta[idx]),

        Lower = exp(
          beta[idx] - 1.96 * se[idx]
        ),

        Upper = exp(
          beta[idx] + 1.96 * se[idx]
        ),

        p_value = 2 * stats::pnorm(

          abs(beta[idx] / se[idx]),

          lower.tail = FALSE
        ),

        Error = NA_character_,

        row.names = NULL
      )
    })
  )

  list(

    coefficients = coefficients,

    models = results
  )
}


# ============================================================
# Temporal validation of the Fine-Gray model
# ============================================================

validate_revision_temporal <- function(
    data_fg,
    revision_cohort,
    predictors,
    histology_mapping,
    histology_minimum_n = 100L,
    months = c(3, 6, 12),
    min_at_risk = 20L
) {

  predictors <- setdiff(

    predictors,

    c(
      "Best_effect",
      "Enrollment_period"
    )
  )

  d <- data_fg %>%

    dplyr::left_join(

      revision_cohort %>%

        dplyr::select(

          ID,

          Enrollment_period,

          Enrollment_date,

          Potential_followup_days
        ),

      by = "ID"
    ) %>%

    dplyr::left_join(

      histology_mapping %>%

        dplyr::select(

          ID,

          Original_histology,

          OncoTree_LEVEL1
        ),

      by = "ID"
    ) %>%

    dplyr::filter(

      cr_valid %in% TRUE,

      !is.na(Enrollment_period)
    ) %>%

    as.data.frame()

  # Determine histology categories from training data only

  training_idx <-
    d$Enrollment_period %in% c(

      "2019-2021",

      "2022-2023"
    )

  histology_counts <- table(

    d$Original_histology[training_idx]
  )

  frequent_histology <- names(

    histology_counts[

      histology_counts >= histology_minimum_n
    ]
  )

  d$Histology <- ifelse(

    d$Original_histology %in%
      frequent_histology,

    d$Original_histology,

    d$OncoTree_LEVEL1
  )

  train <- d[

    training_idx,

    ,

    drop = FALSE
  ]

  test <- d[

    d$Enrollment_period == "2024-2025",

    ,

    drop = FALSE
  ]

  N_train_initial <- nrow(train)

  N_test_initial <- nrow(test)

  # Administrative censoring at the end of 2023

  training_cutoff <- as.Date("2023-12-31")

  available_followup <- as.numeric(

    training_cutoff -
      train$Enrollment_date
  )

  late_events <- train$cr_time >
    available_followup

  N_train_truncated <- sum(
    late_events,
    na.rm = TRUE
  )

  train$cr_status[late_events] <- 0L

  train$cr_time <- pmin(

    train$cr_time,

    available_followup
  )

  # Remove observations with no available follow-up
  # and no event at time zero.

  train <- train[

    train$cr_time >= 0 &

      !(

        train$cr_time == 0 &

          train$cr_status == 0L
      ),

    ,

    drop = FALSE
  ]

  train <- train[

    complete.cases(

      train[, predictors, drop = FALSE]
    ),

    ,

    drop = FALSE
  ]

  test <- test[

    complete.cases(

      test[, predictors, drop = FALSE]
    ),

    ,

    drop = FALSE
  ]

  N_test_complete <- nrow(test)

  if (nrow(train) == 0L || nrow(test) == 0L) {

    stop("Training or temporal validation cohort is empty.")
  }

  # Fixed prediction horizons

  times <- months * 365.25 / 12

  fit <- fit_fg_model(

    data = train,

    predictors = predictors,

    times = times
  )

  # Match factor levels to the training cohort

  unseen <- rep(
    FALSE,
    nrow(test)
  )

  unseen_details <- list()

  for (v in fit$predictors) {

    if (is.factor(fit$data[[v]])) {

      allowed <- levels(
        fit$data[[v]]
      )

      x <- as.character(
        test[[v]]
      )

      bad <- !x %in% allowed

      if (any(bad)) {

        unseen_details[[v]] <- data.frame(

          Variable = v,

          Level = names(table(x[bad])),

          N = as.integer(table(x[bad])),

          row.names = NULL
        )
      }

      unseen <- unseen | bad

      test[[v]] <- factor(

        x,

        levels = allowed
      )
    }
  }

  test <- test[

    !unseen,

    ,

    drop = FALSE
  ]

  if (nrow(test) == 0L) {

    stop("No temporally evaluable patients.")
  }

  risk <- as.matrix(

    riskRegression::predictRisk(

      fit$model,

      newdata = test,

      times = times
    )
  )

  stopifnot(

    nrow(risk) == nrow(test),

    ncol(risk) == length(months),

    all(is.finite(risk)),

    all(risk >= 0 & risk <= 1)
  )

  colnames(risk) <- paste0(

    "Risk_",

    months,

    "m"
  )

  pred <- cbind(

    test[, c(

      "ID",

      "cr_time",

      "cr_status",

      "Potential_followup_days"

    ), drop = FALSE],

    as.data.frame(risk)
  )

  # Evaluate both the entire recent cohort and the
  # administratively mature cohort for each horizon.

  evaluation <- list()

  for (j in seq_along(months)) {

    m <- months[j]

    t <- times[j]

    populations <- list(

      "All recent patients" = pred,

      "Potentially mature follow-up" = pred[

        pred$Potential_followup_days >= t,

        ,

        drop = FALSE
      ]
    )

    for (pop in names(populations)) {

      z <- populations[[pop]]

      key <- paste(pop, m, sep = " / ")

      if (

        nrow(z) == 0L ||

        sum(z$cr_time >= t) < min_at_risk ||

        !any(
          z$cr_status == 1L &
          z$cr_time <= t
        )

      ) {
        next
      }

      ans <- tryCatch({

        ipcw <- prepare_cr_ipcw(

          list(

            data = z,

            horizon = t
          )
        )

        r <- z[[paste0(
          "Risk_", m, "m"
        )]]

        w1 <- ipcw$data$IPCW_event

        w0 <- ipcw$data$IPCW_nonevent

        # Independent IPCW AUC

        auc <- calculate_weighted_auc(

          risk = r,

          case_weights = w1,

          control_weights = w0
        )

        # IPCW Brier score (normalized weights)

        brier <- sum(

          w1 * (1 - r)^2 +

            w0 * r^2
        )

        observed <- sum(w1)

        null_brier <-

          observed * (1 - observed)^2 +

          (1 - observed) * observed^2

        # IPCW calibration slope and intercept

        lp <- log(

          -log1p(

            -pmin(
              pmax(r, 1e-8),
              1 - 1e-8
            )
          )
        )

        w <- w1 + w0

        known <- w > 0

        dd <- data.frame(

          y = as.integer(w1[known] > 0),

          lp = lp[known],

          w = w[known] / mean(w[known])
        )

        cal_intercept <- stats::glm(

          y ~ 1 + offset(lp),

          family = stats::quasibinomial(
            link = "cloglog"
          ),

          data = dd,

          weights = w
        )

        cal_slope <- stats::glm(

          y ~ lp,

          family = stats::quasibinomial(
            link = "cloglog"
          ),

          data = dd,

          weights = w
        )

        observed_aj <- estimate_cif_at_time(

          z$cr_time,

          z$cr_status,

          t
        )

        data.frame(

          Population = pop,

          Months = m,

          N = nrow(z),

          Treatment = sum(

            z$cr_status == 1L &
              z$cr_time <= t
          ),

          N_at_risk = sum(
            z$cr_time >= t
          ),

          Observed_CIF_AJ = observed_aj,

          Observed_CIF_IPCW = observed,

          Mean_predicted = mean(r),

          OE_ratio =
            observed_aj / mean(r),

          AUC = auc,

          Brier = brier,

          Null_Brier = null_brier,

          IPA = 1 - brier / null_brier,

          Calibration_intercept = unname(
            coef(cal_intercept)[1]
          ),

          Calibration_slope = unname(
            coef(cal_slope)["lp"]
          ),

          Effective_N = ipcw$effective_N
        )

      }, error = function(e) {

        data.frame(

          Population = pop,

          Months = m,

          Error = conditionMessage(e)
        )
      })

      evaluation[[key]] <- ans
    }
  }

  list(

    sample_summary = data.frame(

      Item = c(

        "Initial training population",

        "Complete training population",

        "Initial temporal validation population",

        "Complete temporal validation population",

        "Excluded due to unseen levels",

        "Evaluated temporal validation population"
      ),

      N = c(

        N_train_initial,

        nrow(fit$data),

        N_test_initial,

        N_test_complete,

        sum(unseen),

        nrow(test)
      )
    ),

    performance = dplyr::bind_rows(evaluation),

    unseen_levels = dplyr::bind_rows(
      unseen_details
    ),

    predictors = fit$predictors,

    training_cutoff = training_cutoff,

    N_train_truncated = N_train_truncated,

    removed_predictors =
      fit$removed_details,

    histology_threshold =
      histology_minimum_n
  )
}


# ============================================================
# Breast cancer: actionable alteration landscape
# ============================================================

prepare_breast_actionable_data <- function(
    revision_cohort,
    report_data,
    evidence_levels = c("A", "B")
) {

  breast <- revision_cohort %>%

    dplyr::filter(

      OncoTree_LEVEL1 == "BREAST" |

        Histology_original == "BREAST"
    )

  if (nrow(breast) == 0L) {

    stop("No breast cancer patients.")
  }

  # Do not use Data_MAF_target, because it is
  # collapsed to one record per patient and gene.

  variants <- report_data %>%

    dplyr::filter(

      Tumor_Sample_Barcode %in%
        breast$ID,

      Evidence_level %in%
        evidence_levels
    ) %>%

    dplyr::transmute(

      ID = Tumor_Sample_Barcode,

      Original_marker =
        as.character(Hugo_Symbol),

      # Remove amplification/loss suffixes
      # added by the FELIS preprocessing options.

      Gene = sub(

        "_(amp|loss)$",

        "",

        as.character(Hugo_Symbol)
      ),

      Alteration_type =
        as.character(Variant_Classification),

      Alteration =
        as.character(amino.acid.change),

      Evidence =
        as.character(Evidence_level),

      Drug =
        as.character(Drug),

      Chromosome =
        as.character(Chromosome),

      Position =
        as.character(Start_Position),

      Ref =
        as.character(Reference_Allele),

      Alt =
        as.character(Tumor_Seq_Allele2)

    ) %>%

    dplyr::distinct()

  # Ensure consistency with the definition of Outcome 1.

  outcome1_ids <- breast$ID[
    breast$Outcome1 %in% 1L
  ]

  variant_ids <- unique(
    variants$ID
  )

  consistency <- data.frame(

    N_breast = nrow(breast),

    N_outcome1 = length(outcome1_ids),

    N_actionable_variants_positive =
      length(variant_ids),

    Outcome1_without_variant =
      length(
        setdiff(
          outcome1_ids,
          variant_ids
        )
      ),

    Variant_without_outcome1 =
      length(
        setdiff(
          variant_ids,
          outcome1_ids
        )
      )
  )

  # Gene and alteration type

  gene_summary <- variants %>%

    dplyr::group_by(

      Gene,

      Alteration_type
    ) %>%

    dplyr::summarise(

      N = dplyr::n_distinct(ID),

      Evidence = paste(

        sort(unique(Evidence)),

        collapse = "/"
      ),

      .groups = "drop"
    ) %>%

    dplyr::mutate(

      Pct_all_breast =

        100 * N / nrow(breast),

      Pct_actionable_positive =

        if (length(variant_ids) > 0L) {

          100 * N / length(variant_ids)

        } else {

          NA_real_
        }
    ) %>%

    dplyr::arrange(
      dplyr::desc(N)
    )

  # Individual alteration summary

  alteration_summary <- variants %>%

    dplyr::group_by(

      Gene,

      Alteration_type,

      Alteration
    ) %>%

    dplyr::summarise(

      N = dplyr::n_distinct(ID),

      Evidence = paste(

        sort(unique(Evidence)),

        collapse = "/"
      ),

      .groups = "drop"
    ) %>%

    dplyr::mutate(

      Pct_all_breast =
        100 * N / nrow(breast)
    ) %>%

    dplyr::arrange(
      dplyr::desc(N)
    )

  # Evidence-associated drugs

  drug_summary <- variants %>%

    dplyr::filter(

      !is.na(Drug),

      trimws(Drug) != ""
    ) %>%

    dplyr::group_by(

      Gene,

      Alteration_type,

      Alteration,

      Evidence,

      Drug
    ) %>%

    dplyr::summarise(

      N = dplyr::n_distinct(ID),

      .groups = "drop"
    ) %>%

    dplyr::mutate(

      Pct_all_breast =
        100 * N / nrow(breast)
    ) %>%

    dplyr::arrange(
      dplyr::desc(N)
    )

  list(

    patients = breast,

    variants = variants,

    consistency = consistency,

    gene_summary = gene_summary,

    alteration_summary =
      alteration_summary,

    drug_summary = drug_summary
  )
}


# ============================================================
# Patient-level comparison with a hypothetical focused panel
# ============================================================

compare_breast_focused_panel <- function(
    breast_data,
    panel_genes,
    panel_name,
    variant_mapping = NULL
) {

  patients <- breast_data$patients

  variants <- breast_data$variants

  if (is.null(variant_mapping)) {

    # Gene-scope analysis:
    # Assume complete detection of actionable
    # alterations in the specified genes.

    variants <- variants %>%

      dplyr::mutate(

        Panel_covered =
          Gene %in% panel_genes
      )

    comparison_type <-
      "Gene-scope comparison"

  } else {

    # Variant-specific comparison requires
    # an independently curated assay coverage table.

    required <- c(

      "Gene",

      "Alteration_type",

      "Alteration",

      "Panel_covered"
    )

    stopifnot(

      all(required %in%
            names(variant_mapping))
    )

    keys <- required[1:3]

    stopifnot(

      anyDuplicated(
        variant_mapping[, keys]
      ) == 0L
    )

    variants <- variants %>%

      dplyr::left_join(

        variant_mapping,

        by = keys
      )

    # Do not silently classify unreviewed variants
    # as being outside the focused panel.

    if (anyNA(variants$Panel_covered)) {

      stop(

        "The variant-specific coverage table ",

        "does not cover all actionable alterations."
      )
    }

    comparison_type <-
      "Variant-specific comparison"
  }

  patient_flags <- variants %>%

    dplyr::group_by(ID) %>%

    dplyr::summarise(

      Has_covered =
        any(Panel_covered),

      Has_beyond =
        any(!Panel_covered),

      .groups = "drop"
    )

  d <- patients %>%

    dplyr::left_join(

      patient_flags,

      by = "ID"
    ) %>%

    dplyr::mutate(

      Has_covered =
        Has_covered %in% TRUE,

      Has_beyond =
        Has_beyond %in% TRUE,

      Panel_group = dplyr::case_when(

        Has_covered & !Has_beyond ~
          "A: Covered only",

        Has_covered & Has_beyond ~
          "B: Both",

        !Has_covered & Has_beyond ~
          "C: Beyond only",

        TRUE ~
          "D: No A/B alteration"
      ),

      Panel_group = factor(

        Panel_group,

        levels = c(

          "A: Covered only",

          "B: Both",

          "C: Beyond only",

          "D: No A/B alteration"
        )
      )
    )

  n_all <- nrow(d)

  n_actionable <- sum(

    d$Has_covered | d$Has_beyond
  )

  n_covered <- sum(
    d$Has_covered
  )

  n_beyond <- sum(
    d$Has_beyond
  )

  n_incremental <- sum(

    !d$Has_covered & d$Has_beyond
  )

  stopifnot(

    n_actionable ==
      n_covered + n_incremental
  )

  # Overall yield

  yield <- data.frame(

    Panel = panel_name,

    Comparison_type =
      comparison_type,

    Metric = c(

      "Any A/B alteration detected by CGP",

      "At least one panel-covered alteration",

      "At least one alteration beyond panel",

      "Additional actionable-positive patients"
    ),

    N = c(

      n_actionable,

      n_covered,

      n_beyond,

      n_incremental
    ),

    Denominator = n_all
  ) %>%

    dplyr::mutate(

      Pct = 100 * N / Denominator,

      Pct_among_actionable_positive =

        if (n_actionable > 0L) {

          100 * N / n_actionable

        } else {

          NA_real_
        }
    )

  # Patient-centered clinical outcomes

  outcomes <- summarize_revision_outcomes(

    d,

    group_var = "Panel_group"
  )

  # Competing-risk treatment uptake

  cif <- tryCatch(

    revision_period_cif(

      data = d,

      group_var = "Panel_group",

      months = c(3, 6, 12, 24)
    ),

    error = function(e) e
  )

  # Summarize alterations by panel coverage

  beyond_summary <- variants %>%

    dplyr::filter(
      !Panel_covered
    ) %>%

    dplyr::group_by(

      Gene,

      Alteration_type,

      Alteration
    ) %>%

    dplyr::summarise(

      N = dplyr::n_distinct(ID),

      .groups = "drop"
    ) %>%

    dplyr::mutate(

      Pct_all_breast =
        100 * N / n_all
    ) %>%

    dplyr::arrange(
      dplyr::desc(N)
    )

  list(

    panel_name = panel_name,

    panel_genes = panel_genes,

    comparison_type = comparison_type,

    yield = yield,

    outcomes = outcomes,

    cif = cif,

    beyond_summary = beyond_summary
  )
}

# ============================================================
# Complete breast cancer revision analysis
# ============================================================

run_revision_breast <- function(
    revision_cohort,
    report_data
) {

  breast <- prepare_breast_actionable_data(

    revision_cohort = revision_cohort,

    report_data = report_data,

    evidence_levels = c("A", "B")
  )

  focused <- compare_breast_focused_panel(

    breast_data = breast,

    panel_genes = c(

      "PIK3CA",

      "AKT1",

      "PTEN",

      "ESR1"
    ),

    panel_name =
      "Focused panel"
  )

  extended <- compare_breast_focused_panel(

    breast_data = breast,

    panel_genes = c(

      "PIK3CA",

      "AKT1",

      "PTEN",

      "ESR1",

      "ERBB2",

      "BRCA1",

      "BRCA2"
    ),

    panel_name =
      "Extended conventional biomarkers"
  )

  # Generate an assay-coverage review template.
  # Coverage must be curated before variant-level analysis.

  coverage_template <- breast$variants %>%

    dplyr::distinct(

      Gene,

      Alteration_type,

      Alteration
    ) %>%

    dplyr::mutate(

      Panel_covered = NA,

      Assay = NA_character_,

      Reference = NA_character_
    )

  return(

    list(

      consistency = breast$consistency,

      gene_summary = breast$gene_summary,

      alteration_summary =
        breast$alteration_summary,

      drug_summary = breast$drug_summary,

      focused = focused,

      extended = extended,

      coverage_template = coverage_template
    )
  )
}

# ============================================================
# Publication figure: cumulative incidence by enrollment period
# ============================================================

plot_revision_period_cif <- function(
    result,
    max_months = 24
) {

  d <- result$curves

  d$Group <- factor(

    d$Group,

    levels = c(

      "2019-2021",

      "2022-2023",

      "2024-2025"
    )
  )

  ggplot2::ggplot(

    d,

    ggplot2::aes(

      x = Months,

      y = CIF,

      color = Group
    )

  ) +

    ggplot2::geom_step(
      linewidth = 0.8
    ) +

    ggplot2::geom_vline(

      xintercept = 12,

      linetype = 3,

      color = "grey50"
    ) +

    ggplot2::facet_wrap(

      ~ Event,

      scales = "free_y",

      ncol = 2
    ) +

    ggplot2::scale_x_continuous(

      breaks = seq(
        0,
        max_months,
        by = 3
      )
    ) +

    ggplot2::scale_y_continuous(

      labels = scales::label_percent(
        accuracy = 1
      )
    ) +

    ggplot2::scale_color_manual(

      values = c(

        "2019-2021" = "#666666",

        "2022-2023" = "#3979A8",

        "2024-2025" = "#009E73"
      )
    ) +

    ggplot2::coord_cartesian(

      xlim = c(0, max_months)
    ) +

    ggplot2::labs(

      x = "Months after CGP enrollment",

      y = "Cumulative incidence",

      color = "Enrollment period"
    ) +

    ggplot2::theme_classic(
      base_size = 11
    ) +

    ggplot2::theme(

      legend.position = "bottom",

      strip.background =
        ggplot2::element_blank()
    )
}

# ============================================================
# Publication figure: crude outcomes and 12-month treatment CIF
# ============================================================

plot_revision_period_outcomes <- function(
    outcome_summary,
    cif_result
) {

  crude <- outcome_summary %>%

    dplyr::select(

      Group,

      Outcome1_pct,

      Outcome2_pct,

      Outcome3_pct
    ) %>%

    tidyr::pivot_longer(

      cols = -Group,

      names_to = "Outcome",

      values_to = "Pct"
    )

  cif12 <- cif_result$summary %>%

    dplyr::filter(

      Event == "Recommended therapy",

      Months == 12,

      Supported
    ) %>%

    dplyr::transmute(

      Group,

      Outcome = "CIF12",

      Pct = 100 * CIF
    )

  d <- dplyr::bind_rows(

    crude,

    cif12

  ) %>%

    dplyr::mutate(

      Group = factor(

        Group,

        levels = c(

          "2019-2021",

          "2022-2023",

          "2024-2025"
        )
      ),

      Outcome = factor(

        Outcome,

        levels = c(

          "Outcome1_pct",

          "Outcome2_pct",

          "Outcome3_pct",

          "CIF12"
        ),

        labels = c(

          "Evidence A/B",

          "EP recommendation",

          "Crude treatment uptake",

          "12-month treatment CIF"
        )
      )
    )

  pd <- ggplot2::position_dodge(
    width = 0.8
  )

  ggplot2::ggplot(

    d,

    ggplot2::aes(

      x = Group,

      y = Pct,

      fill = Outcome
    )

  ) +

    ggplot2::geom_col(

      position = pd,

      width = 0.72
    ) +

    ggplot2::geom_text(

      ggplot2::aes(

        label = sprintf("%.1f", Pct)
      ),

      position = pd,

      vjust = -0.4,

      size = 3,

      na.rm = TRUE
    ) +

    ggplot2::scale_fill_manual(

      values = c(

        "#999999",

        "#56B4E9",

        "#E69F00",

        "#009E73"
      )
    ) +

    ggplot2::scale_y_continuous(

      limits = c(0, 110),

      breaks = seq(0, 100, 20)
    ) +

    ggplot2::labs(

      x = "Enrollment period",

      y = "Patients (%)",

      fill = NULL
    ) +

    ggplot2::theme_classic(
      base_size = 11
    ) +

    ggplot2::theme(

      legend.position = "bottom"
    ) +

    ggplot2::guides(

      fill = ggplot2::guide_legend(
        nrow = 2
      )
    )
}

# ============================================================
# Publication figure: adjusted enrollment-period associations
# ============================================================

plot_revision_period_fg <- function(
    result
) {

  d <- result$coefficients %>%

    dplyr::filter(

      is.na(Error),

      is.finite(sHR),

      is.finite(Lower),

      is.finite(Upper),

      Lower > 0
    ) %>%

    dplyr::mutate(

      Comparison = paste0(

        sub(

          "^Enrollment_period",

          "",

          Variable
        ),

        " vs 2019-2021"
      )
    )

  if (nrow(d) == 0L) {

    stop("No estimable enrollment-period coefficients.")
  }

  pd <- ggplot2::position_dodge(
    width = 0.55
  )

  ggplot2::ggplot(

    d,

    ggplot2::aes(

      x = Comparison,

      y = sHR,

      color = Model
    )

  ) +

    ggplot2::geom_hline(

      yintercept = 1,

      color = "grey50",

      linetype = 2
    ) +

    ggplot2::geom_pointrange(

      ggplot2::aes(

        ymin = Lower,

        ymax = Upper
      ),

      position = pd
    ) +

    ggplot2::scale_y_log10() +

    ggplot2::coord_flip() +

    ggplot2::facet_wrap(

      ~ Cohort,

      ncol = 1
    ) +

    ggplot2::labs(

      x = NULL,

      y = "Adjusted subdistribution hazard ratio",

      color = NULL
    ) +

    ggplot2::theme_classic(
      base_size = 11
    ) +

    ggplot2::theme(

      legend.position = "bottom",

      strip.background =
        ggplot2::element_blank()
    )
}

# ============================================================
# Publication figure: actionable biomarkers in breast cancer
# ============================================================

plot_revision_breast_genes <- function(
    result,
    top_n = 20L
) {

  d <- result$gene_summary %>%

    dplyr::slice_max(

      order_by = N,

      n = top_n,

      with_ties = FALSE
    ) %>%

    dplyr::mutate(

      Biomarker = paste(

        Gene,

        Alteration_type,

        sep = ": "
      ),

      Biomarker = stats::reorder(

        Biomarker,

        Pct_all_breast
      ),

      Label = sprintf(

        "%.1f%% (n=%s)",

        Pct_all_breast,

        format(N, big.mark = ",")
      )
    )

  ggplot2::ggplot(

    d,

    ggplot2::aes(

      x = Biomarker,

      y = Pct_all_breast
    )

  ) +

    ggplot2::geom_col(

      width = 0.7,

      fill = "#3979A8"
    ) +

    ggplot2::geom_text(

      ggplot2::aes(
        label = Label
      ),

      hjust = -0.1,

      size = 3
    ) +

    ggplot2::scale_y_continuous(

      expand = ggplot2::expansion(

        mult = c(0, 0.35)
      )
    ) +

    ggplot2::coord_flip() +

    ggplot2::labs(

      x = NULL,

      y = "All breast cancer patients (%)"
    ) +

    ggplot2::theme_classic(
      base_size = 11
    )
}

# ============================================================
# Publication figure: focused-panel scope versus CGP
# ============================================================

plot_revision_breast_panel <- function(
    result
) {

  d <- dplyr::bind_rows(

    result$focused$outcomes %>%

      dplyr::mutate(

        Panel = "Focused panel"
      ),

    result$extended$outcomes %>%

      dplyr::mutate(

        Panel =
          "Extended conventional biomarkers"
      )
  ) %>%

    dplyr::group_by(Panel) %>%

    dplyr::mutate(

      Proportion = N / sum(N)
    ) %>%

    dplyr::ungroup() %>%

    dplyr::mutate(

      Group = factor(

        Group,

        levels = c(

          "A: Covered only",

          "B: Both",

          "C: Beyond only",

          "D: No A/B alteration"
        )
      ),

      Label = ifelse(

        Proportion >= 0.035,

        sprintf(

          "%.1f%%",

          100 * Proportion
        ),

        ""
      )
    )

  ggplot2::ggplot(

    d,

    ggplot2::aes(

      x = Panel,

      y = Proportion,

      fill = Group
    )

  ) +

    ggplot2::geom_col(
      width = 0.65
    ) +

    ggplot2::geom_text(

      ggplot2::aes(

        label = Label
      ),

      position =
        ggplot2::position_stack(vjust = 0.5),

      color = "black",

      size = 3.5
    ) +

    ggplot2::scale_fill_manual(

      values = c(

        "A: Covered only" = "#56B4E9",

        "B: Both" = "#E69F00",

        "C: Beyond only" = "#009E73",

        "D: No A/B alteration" = "#DDDDDD"
      )
    ) +

    ggplot2::scale_y_continuous(

      labels = scales::label_percent()
    ) +

    ggplot2::coord_flip() +

    ggplot2::labs(

      x = NULL,

      y = "Breast cancer patients",

      fill = NULL
    ) +

    ggplot2::theme_classic(
      base_size = 11
    ) +

    ggplot2::theme(

      legend.position = "bottom"
    ) +

    ggplot2::guides(

      fill = ggplot2::guide_legend(
        nrow = 2
      )
    )
}


# ============================================================
# Complete temporal revision analysis
# ============================================================

run_revision_temporal <- function(
    revision_cohort,
    data_fg,
    predictors,
    histology_mapping,
    histology_minimum_n = 100L,
    progress = NULL
) {

  notify <- function(value, message) {

    if (!is.null(progress)) {

      progress(value, message)
    }
  }

  safe <- function(expr) {

    tryCatch(

      expr,

      error = function(e) e
    )
  }

  notify(
    0.05,
    "Summarizing enrollment periods"
  )

  # Exclude unknown or out-of-range enrollment dates

  d <- revision_cohort %>%

    dplyr::filter(

      !is.na(Enrollment_period)
    )

  if (nrow(d) == 0L) {

    stop("No patients with valid enrollment periods.")
  }

  d$Period_binary <- factor(

    ifelse(

      d$Enrollment_period == "2024-2025",

      "2024-2025",

      "2019-2023"
    ),

    levels = c(

      "2019-2023",

      "2024-2025"
    )
  )

  summary_period <-
    summarize_revision_outcomes(d)

  summary_year <-
    summarize_revision_outcomes(

      d,

      group_var = "Enrollment_year"
    )

  summary_binary <-
    summarize_revision_outcomes(

      d,

      group_var = "Period_binary"
    )

  notify(
    0.15,
    "Estimating cumulative incidence"
  )

  # Original observed follow-up

  cif <- safe(

    revision_period_cif(d)
  )

  # Restrict follow-up to 12 months

  d12 <- truncate_revision_cr(

    d,

    months = 12
  )

  cif_12m <- safe(

    revision_period_cif(

      d12,

      months = c(3, 6, 12)
    )
  )

  # Before 2024 versus 2024 onwards

  cif_binary <- safe(

    revision_period_cif(

      d12,

      group_var = "Period_binary",

      months = c(3, 6, 12)
    )
  )

  # Comparison of the two earlier periods

  cif_early <- safe(

    revision_period_cif(

      d12 %>%

        dplyr::filter(

          Enrollment_period %in% c(

            "2019-2021",

            "2022-2023"
          )
        ),

      months = c(3, 6, 12)
    )
  )

  # Restrict by calendar eligibility for 12-month
  # follow-up, not by actual survival duration.

  cif_mature <- safe(

    revision_period_cif(

      d12 %>%

        dplyr::filter(

          Potential_followup_days >= 365.25
        ),

      months = c(3, 6, 12)
    )
  )

  notify(
    0.30,
    "Fitting adjusted enrollment-period models"
  )

  adjusted <- safe(

    fit_revision_period_fg(

      data_fg = data_fg,

      revision_cohort = d,

      predictors = predictors,

      months = 12
    )
  )

  # Keep only aggregate regression results

  if (!inherits(adjusted, "error")) {

    adjusted$models <- NULL
  }

  gc()

  notify(
    0.75,
    "Temporal validation: training before 2024"
  )

  temporal_validation <- safe(

    validate_revision_temporal(

      data_fg = data_fg,

      revision_cohort = d,

      predictors = predictors,

      histology_mapping =
        histology_mapping,

      histology_minimum_n =
        histology_minimum_n,

      months = c(3, 6, 12)
    )
  )

  notify(
    1,
    "Temporal analysis completed"
  )

  return(

    list(

      sample_summary = data.frame(

        Item = c(

          "Initial patients",

          "Valid enrollment period",

          "Missing or out-of-range enrollment date"
        ),

        N = c(

          nrow(revision_cohort),

          nrow(d),

          nrow(revision_cohort) - nrow(d)
        )
      ),

      summary_period = summary_period,

      summary_year = summary_year,

      summary_binary = summary_binary,

      cif = cif,

      cif_12m = cif_12m,

      cif_binary = cif_binary,

      cif_early = cif_early,

      cif_mature = cif_mature,

      adjusted = adjusted,

      cutoff_diagnostics = data.frame(

        Valid_CR = sum(

          d$cr_valid %in% TRUE
        ),

        Followup_beyond_cutoff = sum(

          d$cr_valid %in% TRUE &

            d$cr_time >
            d$Potential_followup_days + 1,

          na.rm = TRUE
        ),

        Max_excess_days = max(

          c(

            0,

            d$cr_time[
              d$cr_valid %in% TRUE
            ] -

              d$Potential_followup_days[
                d$cr_valid %in% TRUE
              ]
          ),

          na.rm = TRUE
        )
      ),

      temporal_validation =
        temporal_validation
    )
  )
}


# ============================================================
# Collect aggregated supplementary tables
# ============================================================

collect_revision_tables <- function(
    temporal = NULL,
    breast = NULL
) {

  tables <- list()

  # ----------------------------------------------------------
  # Temporal analysis
  # ----------------------------------------------------------

  if (

    !is.null(temporal) &&

    !inherits(temporal, "error")

  ) {

    tables$Temporal_population <-
      temporal$sample_summary

    tables$Temporal_outcomes_period <-
      temporal$summary_period

    tables$Temporal_outcomes_year <-
      temporal$summary_year

    tables$Temporal_outcomes_binary <-
      temporal$summary_binary

    cif_names <- c(

      "cif",

      "cif_12m",

      "cif_binary",

      "cif_early",

      "cif_mature"
    )

    for (nm in cif_names) {

      x <- temporal[[nm]]

      if (

        !is.null(x) &&

        !inherits(x, "error")

      ) {

        tables[[paste0(

          "Temporal_", nm, "_summary"

        )]] <- x$summary

        tables[[paste0(

          "Temporal_", nm, "_Gray_test"

        )]] <- x$gray_test
      }
    }

    if (

      !inherits(

        temporal$adjusted,

        "error"
      )

    ) {

      tables$Temporal_adjusted_FG <-
        temporal$adjusted$coefficients
    }

    v <- temporal$temporal_validation

    if (

      !is.null(v) &&

      !inherits(v, "error")

    ) {

      tables$Temporal_validation_population <-
        v$sample_summary

      tables$Temporal_validation_performance <-
        v$performance

      tables$Temporal_validation_unseen_levels <-
        v$unseen_levels

      tables$Temporal_validation_removed_predictors <-
        v$removed_predictors
    }
  }

  # ----------------------------------------------------------
  # Breast cancer incremental utility
  # ----------------------------------------------------------

  if (

    !is.null(breast) &&

    !inherits(breast, "error")

  ) {

    tables$Breast_consistency <-
      breast$consistency

    tables$Breast_actionable_genes <-
      breast$gene_summary

    tables$Breast_actionable_alterations <-
      breast$alteration_summary

    tables$Breast_evidence_associated_drugs <-
      breast$drug_summary

    tables$Breast_assay_coverage_template <-
      breast$coverage_template

    for (nm in c("focused", "extended")) {

      x <- breast[[nm]]

      tables[[paste0(

        "Breast_", nm, "_yield"

      )]] <- x$yield

      tables[[paste0(

        "Breast_", nm, "_outcomes"

      )]] <- x$outcomes

      tables[[paste0(

        "Breast_", nm, "_beyond"

      )]] <- x$beyond_summary

      if (

        !is.null(x$cif) &&

        !inherits(x$cif, "error")

      ) {

        tables[[paste0(

          "Breast_", nm, "_CIF"

        )]] <- x$cif$summary
      }
    }
  }

  Filter(

    is.data.frame,

    tables
  )
}


