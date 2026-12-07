
# ============================================================
# CGP_competing_risk.R
# Competing risk analysis for CGP-recommended therapy
# ============================================================


# ============================================================
# 1. Prepare competing risk data
#
# cr_status:
#   0 = Right censoring
#   1 = Initiation of CGP-recommended therapy
#   2 = Death before initiation of recommended therapy
#
# Time unit: days
# ============================================================

prepare_competing_risk_data <- function(data) {

  required_columns <- c(
    "EP_treat",
    "censor",
    "time_enroll_treat",
    "time_enroll_final"
  )

  missing_columns <- setdiff(
    required_columns,
    colnames(data)
  )

  if (length(missing_columns) > 0) {
    stop(
      "Missing required columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  data <- data %>%
    dplyr::mutate(
      cr_treat = as.integer(
        as.character(EP_treat)
      ),
      cr_death = as.integer(
        as.character(censor)
      ),
      cr_treat_time = as.numeric(
        as.character(time_enroll_treat)
      ),
      cr_final_time = as.numeric(
        as.character(time_enroll_final)
      )
    ) %>%

    # Correct follow-up time using documented treatment dates
    dplyr::mutate(

      cr_followup_extended =
        cr_treat == 1L &
        cr_death == 0L &
        is.finite(cr_treat_time) &
        is.finite(cr_final_time) &
        cr_treat_time >= 0 &
        cr_final_time >= 0 &
        cr_treat_time > cr_final_time,

      cr_final_time = dplyr::if_else(
        cr_followup_extended %in% TRUE,
        cr_treat_time,
        cr_final_time
      )

    ) %>%

    # Check data quality
    dplyr::mutate(
      cr_exclusion_reason = dplyr::case_when(

        is.na(cr_treat) |
          !cr_treat %in% c(0L, 1L) ~
          "Unknown treatment status",

        is.na(cr_death) |
          !cr_death %in% c(0L, 1L) ~
          "Unknown death status",

        !is.finite(cr_final_time) ~
          "Missing follow-up time",

        cr_final_time < 0 ~
          "Negative follow-up time",

        cr_treat == 1L &
          !is.finite(cr_treat_time) ~
          "Missing treatment initiation date",

        cr_treat == 1L &
          cr_treat_time < 0 ~
          "Treatment before enrollment",

        cr_treat == 1L &
          cr_death == 1L &
          cr_treat_time > cr_final_time ~
          "Treatment after death",

        cr_treat == 1L &
          cr_death == 0L &
          cr_treat_time > cr_final_time ~
          "Treatment after last follow-up",

        cr_treat == 0L &
          cr_death == 0L &
          cr_final_time == 0 ~
          "No follow-up",

        TRUE ~ NA_character_
      ),

      cr_valid = is.na(cr_exclusion_reason)
    ) %>%

    # Define competing risk events
    dplyr::mutate(
      cr_status = dplyr::case_when(

        !cr_valid ~ NA_integer_,

        cr_treat == 1L ~ 1L,

        cr_death == 1L ~ 2L,

        TRUE ~ 0L
      ),

      cr_time = dplyr::case_when(

        !cr_valid ~ NA_real_,

        cr_status == 1L ~ cr_treat_time,

        TRUE ~ cr_final_time
      )
    )

  return(data)
}


# ============================================================
# 2. Summarize competing risk data
# ============================================================

summarize_competing_risk_data <- function(data) {

  summary_table <- data %>%
    dplyr::summarise(

      N_total = dplyr::n(),

      N_valid = sum(
        cr_valid,
        na.rm = TRUE
      ),

      N_excluded = sum(
        !cr_valid,
        na.rm = TRUE
      ),

      N_treatment = sum(
        cr_status == 1L,
        na.rm = TRUE
      ),

      N_death = sum(
        cr_status == 2L,
        na.rm = TRUE
      ),

      N_censored = sum(
        cr_status == 0L,
        na.rm = TRUE
      ),

      N_followup_extended = sum(
        cr_followup_extended,
        na.rm = TRUE
      ),

      N_zero_time = sum(
        cr_time == 0,
        na.rm = TRUE
      )
    )

  exclusion_table <- data %>%
    dplyr::filter(!cr_valid) %>%
    dplyr::count(
      cr_exclusion_reason,
      name = "N",
      sort = TRUE
    )

  return(
    list(
      summary = summary_table,
      exclusions = exclusion_table
    )
  )
}


# ============================================================
# 3. Estimate cumulative incidence
# ============================================================

estimate_treatment_cif <- function(
    data,
    times = c(3, 6, 12, 24) * 365.25 / 12
) {

  data_valid <- data %>%
    dplyr::filter(cr_valid)

  if (nrow(data_valid) == 0) {
    stop("No valid competing risk data.")
  }

  if (!any(data_valid$cr_status == 1L)) {
    stop("No recommended therapy events.")
  }

  fit <- cmprsk::cuminc(
    ftime = data_valid$cr_time,
    fstatus = data_valid$cr_status,
    cencode = 0
  )

  cif_timepoints <- cmprsk::timepoints(
    fit,
    times = times
  )

  return(
    list(
      fit = fit,
      timepoints = cif_timepoints,
      times = times,
      N = nrow(data_valid)
    )
  )
}


# ============================================================
# 4. Fine-Gray regression
# ============================================================

fit_fg_model <- function(
    data,
    predictors,
    times = c(3, 6, 12, 24) * 365.25 / 12
) {

  # Check required packages
  for (pkg in c("riskRegression", "prodlim")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package not installed: ", pkg)
    }
  }

  # Check predictor names
  missing_predictors <- setdiff(
    predictors,
    names(data)
  )

  if (length(missing_predictors) > 0) {
    stop(
      "Missing predictors: ",
      paste(missing_predictors, collapse = ", ")
    )
  }

  # Exclude invalid competing risk observations
  d <- data %>%
    dplyr::filter(cr_valid) %>%
    dplyr::select(
      dplyr::all_of(
        c("cr_time", "cr_status", predictors)
      )
    ) %>%
    as.data.frame()

  N_valid <- nrow(d)

  # Complete-case analysis
  d <- d[stats::complete.cases(d), , drop = FALSE]

  N_complete <- nrow(d)

  # Convert categorical predictors to factors
  for (v in predictors) {
    if (is.character(d[[v]]) ||
        is.logical(d[[v]])) {
      d[[v]] <- factor(d[[v]])
    }
  }

  d <- droplevels(d)


  # ============================================================
  # Remove constant and collinear predictors
  # ============================================================

  # Remove predictors without variation
  predictors_used <- predictors[
    vapply(
      predictors,
      function(v) {
        length(unique(d[[v]])) > 1L
      },
      logical(1)
    )
  ]

  predictors_removed <- setdiff(
    predictors,
    predictors_used
  )

  # Record exclusion reasons
  removed_details <- data.frame(
    Variable = predictors_removed,
    Reason = rep(
      "No variation",
      length(predictors_removed)
    ),
    stringsAsFactors = FALSE
  )

  # Detect linear dependencies after dummy encoding
  while (length(predictors_used) > 0L) {

    formula_check <- stats::reformulate(
      predictors_used
    )

    X <- stats::model.matrix(
      formula_check,
      data = d
    )

    qr_X <- qr(
      X,
      tol = 1e-7
    )

    # Full-rank design matrix
    if (qr_X$rank == ncol(X)) {
      break
    }

    # Identify linearly dependent columns
    dependent_idx <- qr_X$pivot[
      seq.int(
        qr_X$rank + 1L,
        ncol(X)
      )
    ]

    dependent_columns <- colnames(X)[
      dependent_idx
    ]

    # Map dummy variables to original predictors
    term_index <- attr(X, "assign")[
      dependent_idx
    ]

    term_labels <- attr(
      stats::terms(formula_check),
      "term.labels"
    )

    dependent_terms <- unique(
      term_labels[term_index[term_index > 0L]]
    )

    if (length(dependent_terms) == 0L) {
      stop(
        "Unable to resolve linear dependency."
      )
    }

    # Remove one predictor and recheck
    variable_to_remove <- tail(
      dependent_terms,
      1L
    )

    removed_details <- rbind(
      removed_details,
      data.frame(
        Variable = variable_to_remove,
        Reason = paste0(
          "Linear dependency: ",
          paste(
            dependent_columns,
            collapse = ", "
          )
        )
      )
    )

    predictors_used <- setdiff(
      predictors_used,
      variable_to_remove
    )
  }

  predictors_removed <- setdiff(
    predictors,
    predictors_used
  )

  if (length(predictors_used) == 0L) {
    stop("No usable predictors.")
  }

  if (!any(d$cr_status == 1L)) {
    stop("No recommended therapy events.")
  }

  if (!any(d$cr_status == 2L)) {
    stop("No competing death events.")
  }

  # Model formula
  formula_fg <- stats::reformulate(
    termlabels = predictors_used,
    response = "prodlim::Hist(cr_time, cr_status)"
  )

  # Fine-Gray regression
  fit <- tryCatch(

    riskRegression::FGR(
      formula = formula_fg,
      data = d,
      cause = 1
    ),

    error = function(e) {

      diagnostic_text <- vapply(
        predictors_used,

        function(v) {

          tab <- table(
            d[[v]],
            factor(
              d$cr_status,
              levels = c(0, 1, 2)
            )
          )

          paste0(
            "\n\nVariable: ", v, "\n",
            paste(
              capture.output(print(tab)),
              collapse = "\n"
            )
          )
        },

        character(1)
      )

      stop(
        conditionMessage(e),

        "\n\nRemoved predictors:\n",

        paste(
          capture.output(
            print(removed_details)
          ),
          collapse = "\n"
        ),

        "\n\nEvent distributions:",
        paste(
          diagnostic_text,
          collapse = "\n"
        ),

        call. = FALSE
      )
    }
  )

  fg <- fit$crrFit

  if (!isTRUE(fg$converged)) {
    stop("Fine-Gray regression did not converge.")
  }

  # Extract coefficients
  beta <- fg$coef

  se <- sqrt(diag(fg$var))

  results <- data.frame(
    Variable = names(beta),
    Coefficient = unname(beta),
    SE = unname(se),
    sHR = unname(exp(beta)),
    CI_lower = unname(exp(beta - 1.96 * se)),
    CI_upper = unname(exp(beta + 1.96 * se)),
    p_value = unname(
      2 * stats::pnorm(
        -abs(beta / se)
      )
    ),
    row.names = NULL
  )

  # FDR correction
  results$q_value <- stats::p.adjust(
    results$p_value,
    method = "BH"
  )

  # Predicted cumulative incidence
  predicted_risk <- riskRegression::predictRisk(
    fit,
    newdata = d,
    times = times
  )

  colnames(predicted_risk) <- paste0(
    "Risk_",
    round(times / 365.25 * 12),
    "m"
  )

  # Observed cumulative incidence
  cif <- cmprsk::cuminc(
    ftime = d$cr_time,
    fstatus = d$cr_status,
    cencode = 0
  )

  cif_at_times <- cmprsk::timepoints(
    cif,
    times = times
  )

  observed <- as.numeric(
    cif_at_times$est["1 1", ]
  )

  # Apparent calibration at population level
  calibration_summary <- data.frame(
    Months = round(times / 365.25 * 12),
    Observed = observed,
    Predicted = colMeans(predicted_risk),
    Difference = colMeans(predicted_risk) - observed,
    row.names = NULL
  )

  # Number of observations and events
  sample_summary <- data.frame(
    Item = c(
      "Valid competing risk observations",
      "Complete cases",
      "Excluded due to missing predictors",
      "Recommended therapy",
      "Death before therapy",
      "Right censoring",
      "Predictors used"
    ),
    N = c(
      N_valid,
      N_complete,
      N_valid - N_complete,
      sum(d$cr_status == 1L),
      sum(d$cr_status == 2L),
      sum(d$cr_status == 0L),
      length(predictors_used)
    )
  )

  return(
    list(
      model = fit,
      formula = formula_fg,
      coefficients = results,
      predicted_risk = predicted_risk,
      calibration = calibration_summary,
      summary = sample_summary,
      predictors = predictors_used,
      removed_predictors = predictors_removed,
      removed_details = removed_details,
      data = d,
      times = times,
      cif = cif
    )
  )
}

