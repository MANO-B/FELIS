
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
  # Use bowel cancer as the histology reference
  # whenever it is available in the analysis cohort.
  if ("Histology" %in% names(d)) {

    d$Histology <- factor(d$Histology)

    if ("BOWEL" %in% levels(d$Histology)) {

      d$Histology <- stats::relevel(
        d$Histology,
        ref = "BOWEL"
      )
    }
  }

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
    response = "Hist(cr_time, cr_status)"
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


# ============================================================
# 5. Create Fine-Gray nomogram data
# ============================================================

create_fg_nomogram <- function(fg_result) {

  fit <- fg_result$model
  d <- fg_result$data
  predictors <- fg_result$predictors
  times <- fg_result$times

  beta <- fit$crrFit$coef

  # Model matrix without response
  rhs <- stats::delete.response(
    stats::terms(fg_result$formula)
  )

  X <- stats::model.matrix(
    rhs,
    data = d
  )

  X <- X[
    ,
    colnames(X) != "(Intercept)",
    drop = FALSE
  ]

  if (!all(names(beta) %in% colnames(X))) {
    stop(
      "Coefficient and model matrix mismatch."
    )
  }

  X <- X[, names(beta), drop = FALSE]

  # Reference patient
  ref <- d[1, , drop = FALSE]

  for (v in predictors) {

    if (is.factor(d[[v]])) {

      ref[[v]] <- factor(
        levels(d[[v]])[1],
        levels = levels(d[[v]])
      )

    } else {

      ref[[v]] <- min(
        d[[v]],
        na.rm = TRUE
      )
    }
  }

  get_lp <- function(newdata) {

    mm <- stats::model.matrix(
      rhs,
      data = newdata
    )

    mm <- mm[
      ,
      names(beta),
      drop = FALSE
    ]

    drop(mm %*% beta)
  }

  reference_lp <- get_lp(ref)

  # Contribution of each predictor
  contribution_list <- lapply(
    predictors,

    function(v) {

      if (is.factor(d[[v]])) {

        values <- levels(d[[v]])

      } else {

        values <- unique(
          seq(
            min(d[[v]]),
            max(d[[v]]),
            length.out = 6
          )
        )
      }

      nd <- ref[
        rep(1, length(values)),
        ,
        drop = FALSE
      ]

      if (is.factor(d[[v]])) {

        nd[[v]] <- factor(
          values,
          levels = levels(d[[v]])
        )

      } else {

        nd[[v]] <- values
      }

      lp <- get_lp(nd) - reference_lp

      data.frame(
        Variable = v,
        Level = as.character(values),
        Contribution = lp,
        stringsAsFactors = FALSE
      )
    }
  )

  # Maximum range among predictors
  ranges <- vapply(
    contribution_list,
    function(x) {
      diff(range(x$Contribution))
    },
    numeric(1)
  )

  max_range <- max(ranges)

  if (!is.finite(max_range) ||
      max_range <= 0) {
    stop("Unable to define nomogram points.")
  }

  point_scale <- 100 / max_range

  min_contribution <- sum(
    vapply(
      contribution_list,
      function(x) {
        min(x$Contribution)
      },
      numeric(1)
    )
  )

  # Assign points
  point_table <- do.call(
    rbind,

    lapply(
      contribution_list,

      function(x) {

        x$Points <- (
          x$Contribution -
            min(x$Contribution)
        ) * point_scale

        x
      }
    )
  )

  rownames(point_table) <- NULL

  max_total_points <- sum(ranges) *
    point_scale

  # Baseline cumulative
  # subdistribution hazard
  fg <- fit$crrFit

  baseline_hazard <- vapply(
    times,

    function(t) {

      sum(
        fg$bfitj[
          fg$uftime <= t
        ]
      )
    },

    numeric(1)
  )

  names(baseline_hazard) <- paste0(
    round(times / 365.25 * 12),
    "m"
  )

  # Convert points to cumulative incidence
  risk_from_points <- function(points, index) {

    lp <- reference_lp +
      min_contribution +
      points / point_scale

    -expm1(
      -baseline_hazard[index] * exp(lp)
    )
  }

  return(
    list(
      point_table = point_table,
      predictors = predictors,
      reference = ref,
      reference_lp = reference_lp,
      min_contribution = min_contribution,
      point_scale = point_scale,
      max_total_points = max_total_points,
      baseline_hazard = baseline_hazard,
      times = times,
      risk_from_points = risk_from_points
    )
  )
}


# ============================================================
# 6. Plot Fine-Gray nomogram
# ============================================================

plot_fg_nomogram <- function(
    nom,
    risk_ticks = c(
      0.01, 0.02, 0.05, 0.10,
      0.15, 0.20, 0.30, 0.40,
      0.50, 0.60, 0.80
    ),
    separate_histology = TRUE
) {

  n_variables <- length(
    nom$predictors
  )

  n_times <- length(
    nom$times
  )

  n_rows <- n_variables +
    n_times + 4

  old_par <- graphics::par(
    no.readonly = TRUE
  )

  on.exit(
    graphics::par(old_par)
  )

  graphics::par(
    mar = c(2, 1, 3, 2),
    xpd = NA
  )

  graphics::plot.new()

  graphics::plot.window(
    xlim = c(-45, 105),
    ylim = c(0, n_rows),
    xaxs = "i",
    yaxs = "i"
  )

  # Draw axis
  draw_axis <- function(
    y,
    label,
    x,
    tick_labels,
    xmax = 100,
    cex = 0.8,
    alternate = FALSE
  ) {

    graphics::text(
      x = -43,
      y = y,
      labels = label,
      adj = 0,
      cex = 0.8
    )

    graphics::segments(
      0, y,
      xmax, y
    )

    graphics::segments(
      x, y,
      x, y + 0.12
    )

    offset <- rep(
      0.27,
      length(x)
    )

    if (alternate &&
        length(x) > 1L) {

      offset <- rep(
        c(0.27, 0.52),
        length.out = length(x)
      )
    }

    graphics::text(
      x,
      y + offset,
      labels = tick_labels,
      cex = cex
    )
  }

  # Points axis
  y <- n_rows - 1

  draw_axis(
    y = y,
    label = "Points",
    x = seq(0, 100, 10),
    tick_labels = seq(0, 100, 10)
  )

  # Individual predictors
  for (v in nom$predictors) {

    y <- y - 1

    # Histology points are displayed separately
    if (
      separate_histology &&
      v == "Histology"
    ) {

      graphics::text(

        x = -43,

        y = y,

        labels = "Histology",

        adj = 0,

        cex = 0.8
      )

      graphics::text(

        x = 0,

        y = y,

        labels =
          "See accompanying histology point table",

        adj = 0,

        cex = 0.8,

        font = 3
      )

      next
    }
    tmp <- nom$point_table[
      nom$point_table$Variable == v,
      ,
      drop = FALSE
    ]

    tmp <- tmp[
      order(tmp$Points),
      ,
      drop = FALSE
    ]

    draw_axis(
      y = y,
      label = v,
      x = tmp$Points,
      tick_labels = tmp$Level,
      xmax = max(tmp$Points),
      alternate = TRUE
    )
  }

  # Total points axis
  y <- y - 1.5

  total_ticks <- pretty(
    c(0, nom$max_total_points),
    n = 8
  )

  total_ticks <- total_ticks[
    total_ticks >= 0 &
      total_ticks <= nom$max_total_points
  ]

  draw_axis(
    y = y,
    label = "Total points",

    x = total_ticks /
      nom$max_total_points * 100,

    tick_labels = total_ticks
  )

  # Time-specific CIF axes
  for (i in seq_along(nom$times)) {

    y <- y - 1

    H0 <- nom$baseline_hazard[i]

    if (!is.finite(H0) ||
        H0 <= 0) {
      next
    }

    points <- nom$point_scale * (
      log(-log1p(-risk_ticks) / H0) -
        nom$reference_lp -
        nom$min_contribution
    )

    keep <- is.finite(points) &
      points >= 0 &
      points <= nom$max_total_points

    months <- round(
      nom$times[i] / 365.25 * 12
    )

    draw_axis(
      y = y,

      label = paste0(
        months,
        "-month CIF"
      ),

      x = points[keep] /
        nom$max_total_points * 100,

      tick_labels = paste0(
        risk_ticks[keep] * 100,
        "%"
      ),

      alternate = TRUE
    )
  }

  graphics::title(
    main = paste(
      "Fine-Gray nomogram for",
      "recommended therapy"
    ),
    cex.main = 1
  )

  invisible(nom)
}


# ============================================================
# 7. Validate Fine-Gray nomogram calculations
# ============================================================

validate_fg_nomogram <- function(
    fg_result,
    nom,
    n = 100
) {

  d <- fg_result$data

  idx <- unique(
    round(
      seq(
        1,
        nrow(d),
        length.out = min(n, nrow(d))
      )
    )
  )

  d <- d[idx, , drop = FALSE]

  beta <- fg_result$model$crrFit$coef

  rhs <- stats::delete.response(
    stats::terms(fg_result$formula)
  )

  X <- stats::model.matrix(
    rhs,
    data = d
  )

  X <- X[
    ,
    names(beta),
    drop = FALSE
  ]

  lp <- drop(X %*% beta)

  total_points <- (
    lp -
      nom$reference_lp -
      nom$min_contribution
  ) * nom$point_scale

  # CIF based on nomogram
  risk_nomogram <- vapply(

    seq_along(nom$times),

    function(i) {
      nom$risk_from_points(
        total_points,
        i
      )
    },

    numeric(nrow(d))
  )

  risk_nomogram <- matrix(
    risk_nomogram,
    nrow = nrow(d),
    ncol = length(nom$times)
  )

  # CIF directly from FGR
  risk_original <- riskRegression::predictRisk(
    fg_result$model,
    newdata = d,
    times = nom$times
  )

  abs_error <- abs(
    risk_nomogram - risk_original
  )

  result <- data.frame(
    Months = round(
      nom$times / 365.25 * 12
    ),

    Mean_absolute_error =
      colMeans(abs_error),

    Max_absolute_error =
      apply(abs_error, 2, max)
  )

  return(result)
}


# ============================================================
# 8. Cross-validation for Fine-Gray regression
# ============================================================

cross_validate_fg <- function(
    data,
    predictors,
    times = c(3, 6, 12, 24) * 365.25 / 12,
    v = 5L,
    seed = 12345L,
    progress = NULL
) {

  # ----------------------------------------------------------
  # Prepare analysis dataset
  # ----------------------------------------------------------

  d <- data %>%
    dplyr::filter(cr_valid %in% TRUE) %>%
    dplyr::select(
      ID,
      cr_time,
      cr_status,
      cr_valid,
      dplyr::all_of(predictors)
    ) %>%
    as.data.frame()

  N_valid <- nrow(d)

  d <- d[
    stats::complete.cases(d),
    ,
    drop = FALSE
  ]

  if (anyDuplicated(d$ID) > 0L) {
    stop("Duplicated patient IDs.")
  }

  N_complete <- nrow(d)

  if (N_complete < v) {
    stop("Insufficient observations.")
  }

  event_counts <- table(
    factor(
      d$cr_status,
      levels = c(0, 1, 2)
    )
  )

  if (any(event_counts < v)) {
    stop(
      "Insufficient events for ",
      v,
      "-fold stratified cross-validation."
    )
  }

  # ----------------------------------------------------------
  # Stratified fold assignment
  # ----------------------------------------------------------

  set.seed(seed)

  fold_id <- integer(N_complete)

  for (status in c(0L, 1L, 2L)) {

    idx <- which(
      d$cr_status == status
    )

    fold_id[idx] <- sample(
      rep(
        seq_len(v),
        length.out = length(idx)
      )
    )
  }

  # ----------------------------------------------------------
  # Prepare output matrices
  # ----------------------------------------------------------

  oof_risk <- matrix(
    NA_real_,
    nrow = N_complete,
    ncol = length(times)
  )

  colnames(oof_risk) <- paste0(
    "Risk_",
    round(times / 365.25 * 12),
    "m"
  )

  fold_summary <- vector("list", v)

  fold_coefficients <- vector("list", v)

  fold_removed <- vector("list", v)

  # ----------------------------------------------------------
  # Cross-validation
  # ----------------------------------------------------------

  for (k in seq_len(v)) {

    if (is.function(progress)) {
      progress(k, v)
    }

    train_idx <- which(fold_id != k)
    test_idx <- which(fold_id == k)

    train <- d[
      train_idx,
      ,
      drop = FALSE
    ]

    test <- d[
      test_idx,
      ,
      drop = FALSE
    ]

    # Fit using training data only
    fit_k <- tryCatch(

      fit_fg_model(
        data = train,
        predictors = predictors,
        times = times
      ),

      error = function(e) {
        stop(
          "Fold ", k,
          ": Model fitting failed.\n",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )

    # --------------------------------------------------------
    # Align validation factor levels with training data
    # --------------------------------------------------------

    test_predict <- test

    for (var in fit_k$predictors) {

      train_var <- fit_k$data[[var]]

      if (is.factor(train_var)) {

        train_levels <- levels(train_var)

        unseen_levels <- setdiff(
          unique(
            as.character(test_predict[[var]])
          ),
          train_levels
        )

        if (length(unseen_levels) > 0L) {

          stop(
            "Fold ", k,
            ": Unseen validation levels in ",
            var,
            ": ",
            paste(
              unseen_levels,
              collapse = ", "
            ),
            call. = FALSE
          )
        }

        test_predict[[var]] <- factor(
          as.character(test_predict[[var]]),
          levels = train_levels
        )
      }
    }

    # --------------------------------------------------------
    # Predict held-out observations
    # --------------------------------------------------------

    pred_k <- tryCatch(

      riskRegression::predictRisk(
        fit_k$model,
        newdata = test_predict,
        times = times
      ),

      error = function(e) {
        stop(
          "Fold ", k,
          ": Prediction failed.\n",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )

    pred_k <- matrix(
      pred_k,
      nrow = nrow(test),
      ncol = length(times)
    )

    if (
      any(!is.finite(pred_k)) ||
      any(pred_k < 0 | pred_k > 1)
    ) {
      stop(
        "Fold ", k,
        ": Invalid predicted probabilities."
      )
    }

    # Save out-of-fold predictions
    oof_risk[test_idx, ] <- pred_k

    # --------------------------------------------------------
    # Fold summary
    # --------------------------------------------------------

    fold_summary[[k]] <- data.frame(
      Fold = k,
      N_train = nrow(train),
      N_test = nrow(test),

      Train_treatment =
        sum(train$cr_status == 1L),

      Test_treatment =
        sum(test$cr_status == 1L),

      Test_death =
        sum(test$cr_status == 2L),

      Test_censored =
        sum(test$cr_status == 0L),

      Predictors =
        length(fit_k$predictors),

      Parameters =
        nrow(fit_k$coefficients)
    )

    # Store coefficients for stability assessment
    fold_coefficients[[k]] <-
      fit_k$coefficients %>%
      dplyr::mutate(Fold = k)

    # Store removed predictors
    fold_removed[[k]] <-
      fit_k$removed_details %>%
      dplyr::mutate(Fold = k)

    # Models are not retained to reduce memory usage
    rm(fit_k, pred_k, train, test, test_predict)
  }

  # ----------------------------------------------------------
  # Check prediction completeness
  # ----------------------------------------------------------

  if (anyNA(oof_risk)) {
    stop("Incomplete out-of-fold predictions.")
  }

  # ----------------------------------------------------------
  # Combine predictions with observed outcomes
  # ----------------------------------------------------------

  prediction_data <- cbind(
    d[, c("ID", "cr_time", "cr_status")],
    Fold = fold_id,
    as.data.frame(oof_risk)
  )

  # ----------------------------------------------------------
  # Observed cumulative incidence
  # ----------------------------------------------------------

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

  # ----------------------------------------------------------
  # Compare observed and cross-validated predictions
  # ----------------------------------------------------------

  calibration_summary <- data.frame(
    Months = round(times / 365.25 * 12),
    Observed = observed,
    Predicted = colMeans(oof_risk),
    Difference = colMeans(oof_risk) - observed
  )

  sample_summary <- data.frame(
    Item = c(
      "Valid observations",
      "Complete cases",
      "Excluded due to missing predictors",
      "Out-of-fold predictions",
      "Treatment events",
      "Competing deaths",
      "Right censoring"
    ),

    N = c(
      N_valid,
      N_complete,
      N_valid - N_complete,
      nrow(prediction_data),
      sum(d$cr_status == 1L),
      sum(d$cr_status == 2L),
      sum(d$cr_status == 0L)
    )
  )

  return(
    list(
      predictions = prediction_data,
      fold_summary = dplyr::bind_rows(fold_summary),
      fold_coefficients = dplyr::bind_rows(
        fold_coefficients
      ),
      fold_removed = dplyr::bind_rows(
        fold_removed
      ),
      calibration = calibration_summary,
      summary = sample_summary,
      times = times,
      v = v,
      seed = seed
    )
  )
}


# ============================================================
# 9. Evaluate cross-validated Fine-Gray predictions
# ============================================================

evaluate_fg_cv <- function(
    cv_result,
    conf.level = 0.95
) {

  d <- as.data.frame(
    cv_result$predictions
  )

  times <- cv_result$times

  risk_columns <- paste0(
    "Risk_",
    round(times / 365.25 * 12),
    "m"
  )

  # ----------------------------------------------------------
  # Check input
  # ----------------------------------------------------------

  required_columns <- c(
    "ID",
    "cr_time",
    "cr_status",
    risk_columns
  )

  missing_columns <- setdiff(
    required_columns,
    names(d)
  )

  if (length(missing_columns) > 0L) {
    stop(
      "Missing columns: ",
      paste(missing_columns, collapse = ", ")
    )
  }

  if (anyDuplicated(d$ID) > 0L) {
    stop("Duplicated patient IDs.")
  }

  # Prediction matrix
  risk_matrix <- as.matrix(
    d[, risk_columns, drop = FALSE]
  )

  storage.mode(risk_matrix) <- "double"

  if (
    any(!is.finite(risk_matrix)) ||
    any(risk_matrix < 0 | risk_matrix > 1)
  ) {
    stop("Invalid predicted probabilities.")
  }

  if (any(times > max(d$cr_time))) {
    stop(
      "Prediction horizon exceeds observed follow-up."
    )
  }

  # ----------------------------------------------------------
  # Time-dependent AUC and Brier score
  # ----------------------------------------------------------

  score <- riskRegression::Score(

    object = list(
      "Fine-Gray" = risk_matrix
    ),

    formula = Hist(
      cr_time,
      cr_status
    ) ~ 1,

    data = d,

    cause = 1,

    times = times,

    metrics = c(
      "AUC",
      "Brier"
    ),

    summary = "ipa",

    plots = c(
      "ROC",
      "Calibration"
    ),

    cens.method = "ipcw",

    cens.model = "km",

    null.model = TRUE,

    conf.int = conf.level,

    contrasts = FALSE,

    split.method = "none",

    progress.bar = 0
  )

  # ----------------------------------------------------------
  # Extract performance tables
  # ----------------------------------------------------------

  auc_table <- as.data.frame(
    score$AUC$score
  )

  brier_table <- as.data.frame(
    score$Brier$score
  )

  auc_table$Months <- round(
    auc_table$times / 365.25 * 12
  )

  brier_table$Months <- round(
    brier_table$times / 365.25 * 12
  )

  # ----------------------------------------------------------
  # Calibration-in-the-large
  # ----------------------------------------------------------

  calibration_table <- cv_result$calibration

  calibration_table$OE_ratio <- with(
    calibration_table,
    ifelse(
      Predicted > 0,
      Observed / Predicted,
      NA_real_
    )
  )

  # ----------------------------------------------------------
  # Follow-up information at each horizon
  # ----------------------------------------------------------

  followup_table <- do.call(

    rbind,

    lapply(times, function(t) {

      data.frame(

        Months = round(
          t / 365.25 * 12
        ),

        Treatment = sum(
          d$cr_status == 1L &
            d$cr_time <= t
        ),

        Death = sum(
          d$cr_status == 2L &
            d$cr_time <= t
        ),

        Censored_before = sum(
          d$cr_status == 0L &
            d$cr_time < t
        ),

        Event_free_observed = sum(
          d$cr_time > t |
            (
              d$cr_status == 0L &
                d$cr_time == t
            )
        )
      )
    })
  )

  return(
    list(
      score = score,
      auc = auc_table,
      brier = brier_table,
      calibration = calibration_table,
      followup = followup_table,
      times = times
    )
  )
}


# ============================================================
# 10. Calibration intercept and slope with IPCW
# ============================================================

calculate_fg_calibration <- function(
    cv_result,
    eps = 1e-8
) {

  d <- as.data.frame(
    cv_result$predictions
  )

  times <- cv_result$times

  # Estimate marginal censoring distribution
  fit_censor <- survival::survfit(
    survival::Surv(
      cr_time,
      cr_status == 0L
    ) ~ 1,
    data = d
  )

  # Evaluate G(t) or G(t-)
  G <- function(t, left_limit = FALSE) {

    idx <- findInterval(
      t,
      fit_censor$time,
      left.open = left_limit
    )

    c(1, fit_censor$surv)[idx + 1L]
  }

  # Evaluate calibration at each time horizon
  results <- lapply(times, function(t) {

    months <- round(t / 365.25 * 12)

    risk_column <- paste0(
      "Risk_", months, "m"
    )

    p <- d[[risk_column]]

    if (is.null(p)) {
      stop("Missing prediction: ", risk_column)
    }

    # Event of interest before horizon
    event1 <- d$cr_status == 1L &
      d$cr_time <= t

    # Competing event before horizon
    event2 <- d$cr_status == 2L &
      d$cr_time <= t

    # Event-free beyond horizon
    event_free <- d$cr_time > t

    # Known binary outcomes
    known <- event1 | event2 | event_free

    y <- as.integer(event1)

    w <- numeric(nrow(d))

    # Events before horizon:
    # inverse probability of being uncensored
    event_idx <- event1 | event2

    w[event_idx] <- 1 / G(
      d$cr_time[event_idx],
      left_limit = TRUE
    )

    # Event-free beyond horizon
    w[event_free] <- 1 / G(t)

    if (any(!is.finite(w[known]))) {
      stop(
        "Invalid IPCW at ",
        months,
        " months."
      )
    }

    # Avoid log(0) and log(-log(0))
    p_safe <- pmin(
      pmax(p, eps),
      1 - eps
    )

    lp <- log(-log1p(-p_safe))

    cal_data <- data.frame(
      y = y[known],
      lp = lp[known],
      weight = w[known]
    )

    # Calibration intercept
    # Slope fixed at 1
    fit_intercept <- stats::glm(
      y ~ offset(lp),
      data = cal_data,
      weights = weight,
      family = stats::quasibinomial(
        link = "cloglog"
      )
    )

    # Calibration slope
    fit_slope <- stats::glm(
      y ~ lp,
      data = cal_data,
      weights = weight,
      family = stats::quasibinomial(
        link = "cloglog"
      )
    )

    if (
      !fit_intercept$converged ||
      !fit_slope$converged
    ) {
      stop(
        "Calibration model did not converge at ",
        months,
        " months."
      )
    }

    data.frame(
      Months = months,

      Intercept = unname(
        coef(fit_intercept)[1]
      ),

      Slope = unname(
        coef(fit_slope)["lp"]
      ),

      N_known = sum(known),

      G_t = G(t),

      Max_IPCW = max(w[known]),

      N_clipped = sum(
        p < eps | p > 1 - eps
      ),

      Effective_N = sum(w)^2 /
        sum(w^2)
    )
  })

  dplyr::bind_rows(results)
}

# ============================================================
# 11. Select prediction horizons
# ============================================================

subset_fg_cv <- function(
    cv_result,
    months = c(3, 6, 12, 24)
) {

  all_months <- round(
    cv_result$times / 365.25 * 12
  )

  idx <- match(months, all_months)

  if (anyNA(idx)) {
    stop("Requested prediction horizon unavailable.")
  }

  out <- cv_result

  out$times <- cv_result$times[idx]

  out$calibration <- cv_result$calibration[
    match(
      months,
      cv_result$calibration$Months
    ),
    ,
    drop = FALSE
  ]

  out$predictions <- cv_result$predictions %>%
    dplyr::select(
      ID,
      cr_time,
      cr_status,
      Fold,
      dplyr::all_of(
        paste0("Risk_", months, "m")
      )
    )

  return(out)
}


# ============================================================
# 12. Integrated Brier score
# ============================================================

calculate_fg_ibs <- function(
    cv_result,
    horizons = c(12, 24)
) {

  d <- as.data.frame(
    cv_result$predictions
  )

  times <- cv_result$times

  months <- round(
    times / 365.25 * 12
  )

  risk_columns <- paste0(
    "Risk_", months, "m"
  )

  risk_matrix <- as.matrix(
    d[, risk_columns, drop = FALSE]
  )

  storage.mode(risk_matrix) <- "double"

  if (any(d$cr_status == 1L &
          d$cr_time == 0)) {
    stop(
      "Treatment events at time zero: ",
      "BS(0) must be evaluated separately."
    )
  }

  # Brier scores at monthly intervals
  score <- riskRegression::Score(
    object = list(
      "Fine-Gray" = risk_matrix
    ),

    formula = Hist(
      cr_time,
      cr_status
    ) ~ 1,

    data = d,
    cause = 1,
    times = times,

    metrics = "Brier",

    cens.method = "ipcw",
    cens.model = "km",

    null.model = TRUE,
    conf.int = FALSE,
    se.fit = FALSE,
    contrasts = FALSE,

    split.method = "none",

    progress.bar = 0
  )

  brier <- as.data.frame(
    score$Brier$score
  )

  brier$Months <- round(
    brier$times / 365.25 * 12
  )

  models <- unique(
    as.character(brier$model)
  )

  # Trapezoidal integration
  integrate_brier <- function(x, y) {

    sum(
      diff(x) *
        (head(y, -1) + tail(y, -1)) / 2
    )
  }

  results <- lapply(
    horizons,

    function(h) {

      do.call(
        rbind,

        lapply(models, function(m) {

          z <- brier[
            as.character(brier$model) == m &
              brier$Months <= h,
            ,
            drop = FALSE
          ]

          z <- z[
            order(z$times),
            ,
            drop = FALSE
          ]

          if (!identical(
            as.integer(z$Months),
            seq_len(h)
          )) {
            stop(
              "Incomplete Brier score grid: ",
              m,
              ", ",
              h,
              " months."
            )
          }

          # BS(0) = 0, provided no
          # treatment events at time zero
          x <- c(0, z$times)
          y <- c(0, z$Brier)

          ibs <- integrate_brier(x, y) /
            max(x)

          data.frame(
            Model = m,
            Months = h,
            IBS = ibs
          )
        })
      )
    }
  )

  ibs_table <- dplyr::bind_rows(results)

  null_ibs <- ibs_table %>%
    dplyr::filter(Model == "Null model") %>%
    dplyr::select(
      Months,
      Null_IBS = IBS
    )

  ibs_table <- ibs_table %>%
    dplyr::left_join(
      null_ibs,
      by = "Months"
    ) %>%
    dplyr::mutate(
      Integrated_IPA = ifelse(
        Null_IBS > 0,
        1 - IBS / Null_IBS,
        NA_real_
      )
    )

  return(
    list(
      ibs = ibs_table,
      brier = brier,
      score = score
    )
  )
}


# ============================================================
# 13. Competing risks random forest
# ============================================================

fit_cr_rf_model <- function(
    data,
    predictors,
    ntree = 500L,
    nodesize = 30L,
    nsplit = 10L,
    seed = 12345L
) {

  if (!requireNamespace(
    "randomForestSRC",
    quietly = TRUE
  )) {
    stop("Package randomForestSRC is not installed.")
  }

  d <- data %>%
    dplyr::select(
      cr_time,
      cr_status,
      dplyr::all_of(predictors)
    ) %>%
    as.data.frame()

  if (anyNA(d)) {
    stop("Missing values in random forest data.")
  }

  # Convert categorical variables
  for (v in predictors) {

    if (is.character(d[[v]]) ||
        is.logical(d[[v]])) {

      d[[v]] <- factor(d[[v]])
    }
  }

  d <- droplevels(d)

  # Remove constant predictors
  predictors_used <- predictors[
    vapply(
      predictors,
      function(v) {
        length(unique(d[[v]])) > 1L
      },
      logical(1)
    )
  ]

  if (length(predictors_used) == 0L) {
    stop("No usable predictors.")
  }

  if (!all(
    c(1L, 2L) %in% d$cr_status
  )) {
    stop("Missing competing event types.")
  }

  # Retain only the required columns
  d <- d[
    ,
    c(
      "cr_time",
      "cr_status",
      predictors_used
    ),
    drop = FALSE
  ]

  formula_rf <- stats::reformulate(
    termlabels = predictors_used,
    response = "Surv(cr_time, cr_status)"
  )

  # Competing risks forest
  fit <- randomForestSRC::rfsrc(

    formula = formula_rf,
    data = d,

    ntree = ntree,

    mtry = max(
      1L,
      floor(sqrt(length(predictors_used)))
    ),

    nodesize = nodesize,

    nsplit = nsplit,

    splitrule = "logrankCR",

    # Target event 1: recommended therapy
    cause = 1,

    importance = FALSE,

    forest = TRUE,

    # Limit the number of output time points
    ntime = 150L,

    na.action = "na.omit",

    seed = -abs(as.integer(seed))
  )

  if (is.null(fit$cif)) {
    stop(
      "Random forest did not produce ",
      "competing risk predictions."
    )
  }

  factor_levels <- lapply(
    d[, predictors_used, drop = FALSE],
    function(x) {
      if (is.factor(x)) {
        levels(x)
      } else {
        NULL
      }
    }
  )

  return(
    list(
      model = fit,
      formula = formula_rf,
      predictors = predictors_used,
      removed_predictors = setdiff(
        predictors,
        predictors_used
      ),
      factor_levels = factor_levels,
      ntree = ntree,
      nodesize = nodesize,
      nsplit = nsplit
    )
  )
}


# ============================================================
# 14. Predict cumulative incidence from random forest
# ============================================================

predict_cr_rf <- function(
    rf_result,
    newdata,
    times,
    batch_size = 2000L
) {

  d <- as.data.frame(
    newdata[
      ,
      rf_result$predictors,
      drop = FALSE
    ]
  )

  # Align factor levels
  for (v in rf_result$predictors) {

    lev <- rf_result$factor_levels[[v]]

    if (!is.null(lev)) {

      unseen <- setdiff(
        unique(as.character(d[[v]])),
        lev
      )

      if (length(unseen) > 0L) {
        stop(
          "Unseen levels in ",
          v,
          ": ",
          paste(unseen, collapse = ", ")
        )
      }

      d[[v]] <- factor(
        as.character(d[[v]]),
        levels = lev
      )
    }
  }

  out <- matrix(
    NA_real_,
    nrow = nrow(d),
    ncol = length(times)
  )

  batches <- split(
    seq_len(nrow(d)),
    ceiling(
      seq_len(nrow(d)) / batch_size
    )
  )

  for (idx in batches) {

    pred <- predict(
      rf_result$model,
      newdata = d[idx, , drop = FALSE]
    )

    cif <- pred$cif

    if (
      is.null(cif) ||
      length(dim(cif)) != 3L ||
      dim(cif)[3] < 2L
    ) {
      stop("Invalid competing risk CIF array.")
    }

    event_times <- pred$time.interest

    # Evaluate CIF as a step function
    time_idx <- findInterval(
      times,
      event_times
    )

    for (j in seq_along(times)) {

      if (time_idx[j] == 0L) {

        out[idx, j] <- 0

      } else {

        # Event 1 = recommended therapy
        out[idx, j] <- cif[
          ,
          time_idx[j],
          1L
        ]
      }
    }

    rm(pred, cif)
  }

  if (
    any(!is.finite(out)) ||
    any(out < -1e-8 | out > 1 + 1e-8)
  ) {
    stop("Invalid random forest CIF predictions.")
  }

  out <- pmin(pmax(out, 0), 1)

  colnames(out) <- paste0(
    "Risk_",
    round(times / 365.25 * 12),
    "m"
  )

  return(out)
}


# ============================================================
# 15. Cross-validation for competing risks random forest
# ============================================================

cross_validate_cr_rf <- function(
    data,
    fg_cv,
    predictors,
    ntree = 500L,
    nodesize = 30L,
    nsplit = 10L,
    seed = 12345L,
    progress = NULL
) {

  # Reuse Fine-Gray validation cohort and folds
  fold_data <- fg_cv$predictions %>%
    dplyr::select(
      ID,
      Fold,
      cr_time,
      cr_status
    )

  predictor_data <- data %>%
    dplyr::select(
      ID,
      dplyr::all_of(predictors)
    )

  if (
    anyDuplicated(fold_data$ID) > 0L ||
    anyDuplicated(predictor_data$ID) > 0L
  ) {
    stop("Duplicated patient IDs.")
  }

  if (!all(
    fold_data$ID %in% predictor_data$ID
  )) {
    stop("Patient IDs do not match.")
  }

  d <- fold_data %>%
    dplyr::left_join(
      predictor_data,
      by = "ID"
    ) %>%
    as.data.frame()

  if (anyNA(d)) {
    stop("Missing values in RF validation cohort.")
  }

  times <- fg_cv$times

  folds <- sort(unique(d$Fold))

  oof_risk <- matrix(
    NA_real_,
    nrow = nrow(d),
    ncol = length(times)
  )

  colnames(oof_risk) <- paste0(
    "Risk_",
    round(times / 365.25 * 12),
    "m"
  )

  fold_summary <- vector(
    "list",
    length(folds)
  )

  fold_removed <- vector(
    "list",
    length(folds)
  )

  # Cross-validation
  for (i in seq_along(folds)) {

    k <- folds[i]

    if (is.function(progress)) {
      progress(i, length(folds))
    }

    train_idx <- which(d$Fold != k)
    test_idx <- which(d$Fold == k)

    train <- d[
      train_idx,
      ,
      drop = FALSE
    ]

    test <- d[
      test_idx,
      ,
      drop = FALSE
    ]

    # Training
    fit_k <- tryCatch(

      fit_cr_rf_model(
        data = train,
        predictors = predictors,
        ntree = ntree,
        nodesize = nodesize,
        nsplit = nsplit,
        seed = seed + k
      ),

      error = function(e) {
        stop(
          "RF fold ", k,
          ": Training failed.\n",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )

    # Validation prediction
    pred_k <- tryCatch(

      predict_cr_rf(
        rf_result = fit_k,
        newdata = test,
        times = times
      ),

      error = function(e) {
        stop(
          "RF fold ", k,
          ": Prediction failed.\n",
          conditionMessage(e),
          call. = FALSE
        )
      }
    )

    oof_risk[test_idx, ] <- pred_k

    fold_summary[[i]] <- data.frame(
      Fold = k,
      N_train = nrow(train),
      N_test = nrow(test),
      Train_treatment =
        sum(train$cr_status == 1L),
      Test_treatment =
        sum(test$cr_status == 1L),
      Predictors =
        length(fit_k$predictors),
      Trees = ntree,
      Node_size = nodesize
    )

    fold_removed[[i]] <- data.frame(
      Fold = rep(
        k,
        length(fit_k$removed_predictors)
      ),
      Variable = fit_k$removed_predictors
    )

    # Reduce memory consumption
    rm(fit_k, pred_k, train, test)

    gc(verbose = FALSE)
  }

  if (anyNA(oof_risk)) {
    stop("Incomplete RF out-of-fold predictions.")
  }

  # Check monotonicity of predicted CIF
  monotonic <- apply(
    oof_risk,
    1,
    function(x) {
      all(diff(x) >= -1e-8)
    }
  )

  if (!all(monotonic)) {
    stop("Non-monotonic predicted CIF detected.")
  }

  prediction_data <- cbind(
    d[, c(
      "ID",
      "cr_time",
      "cr_status",
      "Fold"
    )],
    as.data.frame(oof_risk)
  )

  observed <- fg_cv$calibration$Observed[
    match(
      round(times / 365.25 * 12),
      fg_cv$calibration$Months
    )
  ]

  calibration_summary <- data.frame(
    Months = round(times / 365.25 * 12),
    Observed = observed,
    Predicted = colMeans(oof_risk),
    Difference = colMeans(oof_risk) - observed
  )

  return(
    list(
      predictions = prediction_data,
      calibration = calibration_summary,
      fold_summary = dplyr::bind_rows(
        fold_summary
      ),
      fold_removed = dplyr::bind_rows(
        fold_removed
      ),
      times = times,
      ntree = ntree,
      nodesize = nodesize,
      nsplit = nsplit,
      v = length(folds),
      seed = seed
    )
  )
}


# ============================================================
# 16. Compare Fine-Gray and competing risks random forest
# ============================================================

compare_cr_models <- function(
    fg_cv,
    rf_cv,
    months = c(3, 6, 12, 24)
) {

  fg <- subset_fg_cv(
    fg_cv,
    months = months
  )

  rf <- subset_fg_cv(
    rf_cv,
    months = months
  )

  d <- as.data.frame(fg$predictions)

  idx <- match(
    d$ID,
    rf$predictions$ID
  )

  if (anyNA(idx)) {
    stop("Patient IDs do not match.")
  }

  rf_data <- rf$predictions[
    idx,
    ,
    drop = FALSE
  ]

  if (
    !all(d$Fold == rf_data$Fold) ||
    !all(d$cr_time == rf_data$cr_time) ||
    !all(d$cr_status == rf_data$cr_status)
  ) {
    stop(
      "Fine-Gray and RF validation data differ."
    )
  }

  risk_columns <- paste0(
    "Risk_", months, "m"
  )

  risk_fg <- as.matrix(
    d[, risk_columns, drop = FALSE]
  )

  risk_rf <- as.matrix(
    rf_data[, risk_columns, drop = FALSE]
  )

  score <- riskRegression::Score(

    object = list(
      "Fine-Gray" = risk_fg,
      "CR-RandomForest" = risk_rf
    ),

    formula = Hist(
      cr_time,
      cr_status
    ) ~ 1,

    data = d,

    cause = 1,

    times = fg$times,

    metrics = c(
      "AUC",
      "Brier"
    ),

    summary = "ipa",

    plots = c(
      "ROC",
      "Calibration"
    ),

    cens.method = "ipcw",

    cens.model = "km",

    null.model = TRUE,

    conf.int = 0.95,

    contrasts = TRUE,

    split.method = "none",

    progress.bar = 0
  )

  auc <- as.data.frame(
    score$AUC$score
  )

  brier <- as.data.frame(
    score$Brier$score
  )

  auc$Months <- round(
    auc$times / 365.25 * 12
  )

  brier$Months <- round(
    brier$times / 365.25 * 12
  )

  return(
    list(
      score = score,
      auc = auc,
      brier = brier,
      auc_contrasts = score$AUC$contrasts,
      brier_contrasts = score$Brier$contrasts
    )
  )
}


# ============================================================
# 17. Estimate CIF at a specified horizon
# ============================================================

estimate_cif_at_time <- function(
    time,
    status,
    horizon
) {

  if (length(time) == 0L) {
    return(NA_real_)
  }

  if (
    length(time) != length(status) ||
    anyNA(time) ||
    anyNA(status)
  ) {
    stop("Invalid competing risk data.")
  }

  # All patients censored before the horizon:
  # CIF is not estimable at the requested horizon
  if (
    all(status == 0L) &&
    max(time) < horizon
  ) {
    return(NA_real_)
  }

  # Check follow-up support
  if (
    max(time) < horizon &&
    any(
      status[time == max(time)] == 0L
    )
  ) {
    return(NA_real_)
  }

  # No observed treatment events
  if (!any(
    status == 1L & time <= horizon
  )) {
    return(0)
  }

  fit <- cmprsk::cuminc(
    ftime = time,
    fstatus = status,
    cencode = 0
  )

  est <- cmprsk::timepoints(
    fit,
    times = horizon
  )$est

  if (!"1 1" %in% rownames(est)) {
    return(0)
  }

  return(
    as.numeric(est["1 1", 1])
  )
}


# ============================================================
# 18. Prepare competing risk DCA data
# ============================================================

prepare_cr_dca_data <- function(
    fg_cv,
    rf_cv = NULL,
    months = 12L
) {

  risk_column <- paste0(
    "Risk_", months, "m"
  )

  d <- as.data.frame(
    fg_cv$predictions
  )

  if (!risk_column %in% names(d)) {
    stop("Fine-Gray prediction unavailable.")
  }

  if (anyDuplicated(d$ID) > 0L) {
    stop("Duplicated patient IDs.")
  }

  d$FineGray <- d[[risk_column]]

  model_names <- "FineGray"

  if (!is.null(rf_cv)) {

    rf <- as.data.frame(
      rf_cv$predictions
    )

    if (anyDuplicated(rf$ID) > 0L) {
      stop("Duplicated RF patient IDs.")
    }

    idx <- match(d$ID, rf$ID)

    if (
      anyNA(idx) ||
      nrow(rf) != nrow(d)
    ) {
      stop("Patient IDs do not match.")
    }

    if (
      !all(d$Fold == rf$Fold[idx]) ||
      !all(
        d$cr_time == rf$cr_time[idx]
      ) ||
      !all(
        d$cr_status == rf$cr_status[idx]
      )
    ) {
      stop("Validation cohorts differ.")
    }

    d$CR_RF <- rf[[risk_column]][idx]

    model_names <- c(
      model_names,
      "CR_RF"
    )
  }

  # Required by survival::Surv()
  # for competing risk analysis
  d$event_factor <- factor(
    d$cr_status,

    levels = c(0L, 1L, 2L),

    labels = c(
      "censor",
      "treatment",
      "death"
    )
  )

  d <- d[
    ,
    c(
      "ID",
      "Fold",
      "cr_time",
      "cr_status",
      "event_factor",
      model_names
    ),
    drop = FALSE
  ]

  risk_matrix <- as.matrix(
    d[, model_names, drop = FALSE]
  )

  if (
    any(!is.finite(risk_matrix)) ||
    any(risk_matrix < 0 | risk_matrix > 1)
  ) {
    stop("Invalid predicted probabilities.")
  }

  return(
    list(
      data = d,
      models = model_names,
      months = months,
      horizon = months * 365.25 / 12
    )
  )
}


# ============================================================
# 19. Decision curve analysis
# ============================================================

calculate_cr_dca <- function(
    dca_data,
    thresholds = seq(
      0.001, 0.50, by = 0.001
    )
) {

  d <- dca_data$data

  horizon <- dca_data$horizon

  formula_dca <- stats::reformulate(

    termlabels = dca_data$models,

    response = paste0(
      "survival::Surv(",
      "cr_time, event_factor)"
    )
  )

  labels_list <- list(
    FineGray = "Fine-Gray"
  )

  if ("CR_RF" %in% dca_data$models) {

    labels_list$CR_RF <-
      "CR-Random Forest"
  }

  fit <- dcurves::dca(

    formula = formula_dca,

    data = d,

    time = horizon,

    thresholds = thresholds,

    label = labels_list
  )

  return(
    list(
      fit = fit,
      table = fit$dca,
      data = dca_data,
      thresholds = thresholds
    )
  )
}


# ============================================================
# 20. Clinical and economic trade-off at one threshold
# ============================================================

calculate_cr_tradeoff <- function(
    dca_data,
    model = "FineGray",
    threshold,
    test_cost = 3730,
    annual_tests = 25000
) {

  d <- dca_data$data

  horizon <- dca_data$horizon

  N <- nrow(d)

  if (
    length(threshold) != 1L ||
    !is.finite(threshold) ||
    threshold <= 0 ||
    threshold >= 1
  ) {
    stop("Invalid threshold probability.")
  }

  if (!model %in% dca_data$models) {
    stop("Unknown prediction model.")
  }

  # Classification based on predicted CIF
  selected <- d[[model]] >= threshold

  N_selected <- sum(selected)

  N_not_selected <- N - N_selected

  q <- mean(selected)

  # Overall CIF


  # Fixed overall event probability
  overall_cif <- dca_data$overall_cif_ipcw

  if (is.null(overall_cif)) {
    stop("Common IPCW has not been prepared.")
  }

  # Weighted confusion matrix
  TP <- sum(d$IPCW_event[selected])
  FN <- sum(d$IPCW_event[!selected])

  FP <- sum(d$IPCW_nonevent[selected])
  TN <- sum(d$IPCW_nonevent[!selected])

  # Weighted probability of selection
  q_weighted <- TP + FP

  # Conditional event probabilities
  cif_selected <- if (TP + FP > 0) {
    TP / (TP + FP)
  } else {
    NA_real_
  }

  cif_not_selected <- if (FN + TN > 0) {
    FN / (FN + TN)
  } else {
    NA_real_
  }

  # Classification metrics
  sensitivity <- if (overall_cif > 0) {
    TP / overall_cif
  } else {
    NA_real_
  }

  missed_rate <- if (overall_cif > 0) {
    FN / overall_cif
  } else {
    NA_real_
  }

  specificity <- if (overall_cif < 1) {
    TN / (1 - overall_cif)
  } else {
    NA_real_
  }

  # Final consistency checks
  tol <- 1e-10

  stopifnot(
    abs(TP + FN - overall_cif) < tol,
    abs(FP + TN - (1 - overall_cif)) < tol,
    abs(TP + FP + FN + TN - 1) < tol
  )

  if (overall_cif > 0) {
    stopifnot(
      abs(sensitivity + missed_rate - 1) < tol
    )
  }

  # Decision curve
  harm_ratio <- threshold /
    (1 - threshold)

  NB <- TP - FP * harm_ratio

  NB_all <- overall_cif -
    (1 - overall_cif) * harm_ratio

  NB_none <- 0

  delta_NB_all <- NB - NB_all

  # Monetary equivalent of net benefit
  NMB_none <- NB /
    harm_ratio * test_cost

  NMB_all <- delta_NB_all /
    harm_ratio * test_cost

  # Gross testing expenditure avoided
  gross_savings <- (1 - q) *
    test_cost

  return(
    data.frame(

      Model = model,

      Months = dca_data$months,

      Threshold = threshold,

      N = N,

      N_selected = N_selected,

      N_not_selected = N_not_selected,

      Overall_CIF = overall_cif,

      CIF_selected = cif_selected,

      CIF_not_selected = cif_not_selected,

      Testing_rate = q,

      Tests_avoided = 1 - q,

      Testing_rate_IPCW = q_weighted,

      Overall_CIF_IPCW = overall_cif,

      TP = TP,
      FP = FP,
      FN = FN,
      TN = TN,

      Sensitivity = sensitivity,

      Specificity = specificity,

      Missed_rate = missed_rate,

      NB = NB,

      NB_all = NB_all,

      NB_none = NB_none,

      Delta_NB_all = delta_NB_all,

      NMB_vs_none_per_patient =
        NMB_none,

      NMB_vs_all_per_patient =
        NMB_all,

      Annual_NMB_vs_none =
        NMB_none * annual_tests,

      Annual_NMB_vs_all =
        NMB_all * annual_tests,

      Gross_savings_per_patient =
        gross_savings,

      Annual_gross_savings =
        gross_savings * annual_tests,

      Expected_missed_cases =
        FN * N,

      Annual_missed_cases =
        FN * annual_tests,

      Annual_tests_avoided =
        (1 - q) * annual_tests
    )
  )
}


# ============================================================
# 21. Trade-off curve across thresholds
# ============================================================

calculate_cr_tradeoff_curve <- function(
    dca_data,
    thresholds = seq(
      0.001, 0.50, by = 0.001
    ),
    test_cost = 3730,
    annual_tests = 25000
) {

  results <- lapply(
    dca_data$models,

    function(model) {

      dplyr::bind_rows(
        lapply(
          thresholds,

          function(pt) {

            calculate_cr_tradeoff(
              dca_data = dca_data,
              model = model,
              threshold = pt,
              test_cost = test_cost,
              annual_tests = annual_tests
            )
          }
        )
      )
    }
  )

  dplyr::bind_rows(results)
}


# ============================================================
# 22. Extract clinically relevant trade-off scenarios
# ============================================================

summarize_cr_tradeoff <- function(
    dca_data,
    tradeoff,
    sensitivities = c(
      0.90, 0.95, 0.99
    ),
    test_cost = 3730,
    annual_tests = 25000
) {

  # Recalculate sensitivity using common IPCW

  tradeoff <- tradeoff %>%
    dplyr::mutate(
      Sensitivity = TP / Overall_CIF_IPCW,
      Missed_rate = FN / Overall_CIF_IPCW
    )

  results <- list()

  d <- dca_data$data

  overall_cif <- dca_data$overall_cif_ipcw

  if (
    !is.finite(overall_cif) ||
    overall_cif <= 0 ||
    overall_cif >= 1
  ) {
    stop("Invalid overall CIF.")
  }

  for (model in dca_data$models) {

    # Baseline event probability threshold
    z <- calculate_cr_tradeoff(
      dca_data = dca_data,
      model = model,
      threshold = overall_cif,
      test_cost = test_cost,
      annual_tests = annual_tests
    )

    z$Scenario <- "Baseline CIF threshold"

    results[[length(results) + 1L]] <- z

    # Sensitivity-constrained scenarios
    for (target in sensitivities) {

      tmp <- tradeoff %>%
        dplyr::filter(
          Model == model,
          is.finite(Sensitivity),
          Sensitivity >= target
        ) %>%
        dplyr::arrange(
          dplyr::desc(Tests_avoided),
          dplyr::desc(Sensitivity)
        )

      if (nrow(tmp) > 0L) {

        tmp <- tmp[1, , drop = FALSE]

        tmp$Scenario <- paste0(
          "Sensitivity >= ",
          target * 100,
          "%"
        )

        results[[
          length(results) + 1L
        ]] <- tmp
      }
    }
  }

  dplyr::bind_rows(results) %>%
    dplyr::select(
      Model,
      Scenario,
      dplyr::everything()
    )
}


# ============================================================
# 23. Health economic evaluation based on life-years gained
# ============================================================

calculate_cr_health_economics <- function(
    tradeoff,
    test_cost = 3730,
    treatment_cost = 21300,
    survival_gain_months = 2,
    wtp = 50000,
    annual_tests = 25000
) {

  required <- c(
    "TP", "FP", "FN", "TN"
  )

  if (!all(required %in% names(tradeoff))) {
    stop("Missing confusion matrix components.")
  }

  if (
    !is.finite(wtp) ||
    wtp <= 0
  ) {
    stop("Invalid willingness-to-pay threshold.")
  }

  # Convert survival gain to life-years
  survival_gain <- survival_gain_months / 12

  z <- tradeoff %>%
    dplyr::mutate(

      # ------------------------------------------------------
      # Parameters
      # ------------------------------------------------------

      CGP_cost = test_cost,

      Incremental_drug_cost = treatment_cost,

      Survival_gain_LY = survival_gain,

      WTP = wtp,

      Annual_population = annual_tests,

      # ------------------------------------------------------
      # Universal CGP testing
      # ------------------------------------------------------

      Cost_CGP_all = test_cost,

      Cost_drug_all =
        Overall_CIF_IPCW * treatment_cost,

      LY_all =
        Overall_CIF_IPCW * survival_gain,

      Total_cost_all =
        Cost_CGP_all + Cost_drug_all,

      # ------------------------------------------------------
      # Selective CGP testing
      # ------------------------------------------------------

      Cost_CGP_selective =
        Testing_rate * test_cost,

      Cost_drug_selective =
        TP * treatment_cost,

      Total_cost_selective =
        Cost_CGP_selective +
        Cost_drug_selective,

      LY_selective =
        TP * survival_gain,

      # ------------------------------------------------------
      # Cost savings relative to universal testing
      # ------------------------------------------------------

      CGP_cost_saved =
        Cost_CGP_all -
        Cost_CGP_selective,

      Drug_cost_saved =
        Cost_drug_all -
        Cost_drug_selective,

      Total_cost_saved =
        Total_cost_all -
        Total_cost_selective,

      # ------------------------------------------------------
      # Survival benefit lost
      # ------------------------------------------------------

      LY_lost =
        LY_all - LY_selective,

      Life_months_lost =
        LY_lost * 12,

      # ------------------------------------------------------
      # Net monetary benefit
      # ------------------------------------------------------

      Health_NMB_all =
        wtp * LY_all -
        Total_cost_all,

      Health_NMB_selective =
        wtp * LY_selective -
        Total_cost_selective,

      Health_NMB_none = 0,

      Health_NMB_vs_all =
        Health_NMB_selective -
        Health_NMB_all,

      # ------------------------------------------------------
      # Net health benefit (life-years)
      # ------------------------------------------------------

      NHB_all =
        LY_all -
        Total_cost_all / wtp,

      NHB_selective =
        LY_selective -
        Total_cost_selective / wtp,

      NHB_none = 0,

      NHB_vs_all =
        NHB_selective -
        NHB_all,

      # ------------------------------------------------------
      # Cost-effectiveness ratios
      # ------------------------------------------------------

      ICER_all_vs_none =
        dplyr::if_else(
          LY_all > 0,
          Total_cost_all / LY_all,
          NA_real_
        ),

      ICER_selective_vs_none =
        dplyr::if_else(
          LY_selective > 0,
          Total_cost_selective /
            LY_selective,
          NA_real_
        ),

      ICER_all_vs_selective =
        dplyr::if_else(
          LY_lost > 0,
          Total_cost_saved / LY_lost,
          NA_real_
        ),

      # ------------------------------------------------------
      # Annual national scenario
      # ------------------------------------------------------

      Annual_CGP_cost_saved =
        CGP_cost_saved * annual_tests,

      Annual_drug_cost_saved =
        Drug_cost_saved * annual_tests,

      Annual_total_cost_saved =
        Total_cost_saved * annual_tests,

      Annual_LY_all =
        LY_all * annual_tests,

      Annual_LY_selective =
        LY_selective * annual_tests,

      Annual_LY_lost =
        LY_lost * annual_tests,

      Annual_health_NMB_all =
        Health_NMB_all * annual_tests,

      Annual_health_NMB_selective =
        Health_NMB_selective * annual_tests,

      Annual_health_NMB_vs_all =
        Health_NMB_vs_all * annual_tests,

      Annual_NHB_vs_all =
        NHB_vs_all * annual_tests
    )

  return(z)
}


# ============================================================
# 24. Sensitivity analysis across WTP thresholds
# ============================================================

calculate_cr_wtp_analysis <- function(
    tradeoff,
    test_cost = 3730,
    treatment_cost = 21300,
    survival_gain_months = 2,
    annual_tests = 25000,
    wtp_values = seq(
      25000, 1000000, by = 5000
    )
) {

  results <- lapply(

    wtp_values,

    function(wtp) {

      calculate_cr_health_economics(
        tradeoff = tradeoff,
        test_cost = test_cost,
        treatment_cost = treatment_cost,
        survival_gain_months =
          survival_gain_months,
        wtp = wtp,
        annual_tests = annual_tests
      )
    }
  )

  dplyr::bind_rows(results)
}


# ============================================================
# 25. Common IPCW for competing risk economic evaluation
# ============================================================

prepare_cr_ipcw <- function(
    dca_data
) {

  d <- dca_data$data
  horizon <- dca_data$horizon

  # Marginal Kaplan-Meier censoring distribution
  fit_censor <- survival::survfit(
    survival::Surv(
      cr_time,
      cr_status == 0L
    ) ~ 1,
    data = d
  )

  G <- function(t, left_limit = FALSE) {

    idx <- findInterval(
      t,
      fit_censor$time,
      left.open = left_limit
    )

    c(1, fit_censor$surv)[idx + 1L]
  }

  # Treatment before the prediction horizon
  event1 <- d$cr_status == 1L &
    d$cr_time <= horizon

  # Competing death before the horizon
  event2 <- d$cr_status == 2L &
    d$cr_time <= horizon

  # Event-free beyond the horizon
  event_free <- d$cr_time > horizon

  known <- event1 | event2 | event_free

  w <- numeric(nrow(d))

  event_idx <- event1 | event2

  w[event_idx] <- 1 / G(
    d$cr_time[event_idx],
    left_limit = TRUE
  )

  w[event_free] <- 1 / G(horizon)

  if (any(!is.finite(w[known]))) {
    stop("Invalid IPCW.")
  }

  if (sum(w) <= 0) {
    stop("No evaluable observations.")
  }

  # Normalized IPCW
  w <- w / sum(w)

  # Weighted event and non-event probabilities
  d$IPCW_event <- w * as.integer(event1)

  d$IPCW_nonevent <- w *
    as.integer(!event1)

  # Fixed reference event probability
  overall_cif <- sum(d$IPCW_event)

  dca_data$data <- d

  dca_data$overall_cif_ipcw <-
    overall_cif

  dca_data$G_horizon <- G(horizon)

  dca_data$effective_N <-
    1 / sum(w^2)

  return(dca_data)
}


# ============================================================
# 26. Validate health economic calculations
# ============================================================

validate_cr_health_economics <- function(
    data,
    tol = 1e-8
) {

  z <- data %>%
    dplyr::mutate(

      Sensitivity_from_TP =
        TP / Overall_CIF_IPCW,

      Sensitivity_from_LY =
        LY_selective / LY_all,

      Sensitivity_error = abs(
        Sensitivity -
          Sensitivity_from_LY
      ),

      Target_sensitivity =
        dplyr::case_when(
          Scenario == "Sensitivity >= 90%" ~ 0.90,
          Scenario == "Sensitivity >= 95%" ~ 0.95,
          Scenario == "Sensitivity >= 99%" ~ 0.99,
          TRUE ~ NA_real_
        ),

      Target_met =
        is.na(Target_sensitivity) |
        Sensitivity_from_LY >=
        Target_sensitivity - tol,

      Missed_rate_consistent =
        abs(Sensitivity + Missed_rate - 1) < tol,

      LY_lost_consistent =
        abs(
          LY_lost - FN * Survival_gain_LY
        ) < tol,

      Drug_cost_consistent =
        abs(
          Drug_cost_saved -
            FN * Incremental_drug_cost
        ) < tol,

      Confusion_matrix_consistent =
        abs(TP + FP + FN + TN - 1) < tol,

      Consistent =
        Sensitivity_error < tol,

      Reference_consistent =
        abs(
          TP + FN - Overall_CIF_IPCW
        ) < tol
    )

  result <- z %>%
    dplyr::select(
      Model,
      Scenario,
      Sensitivity,
      Sensitivity_from_TP,
      Sensitivity_from_LY,
      Sensitivity_error,
      Target_met,
      Missed_rate_consistent,
      LY_lost_consistent,
      Drug_cost_consistent,
      Confusion_matrix_consistent,
      Consistent,
      Reference_consistent
    )

  return(result)
}


# ============================================================
# 27. Bootstrap clinical parameters for PSA
# ============================================================

bootstrap_cr_strategies <- function(
    dca_data,
    scenarios,
    n_boot = 1000L,
    seed = 12345L,
    progress = NULL
) {

  d <- as.data.frame(dca_data$data)

  N <- nrow(d)

  K <- nrow(scenarios)

  if (N == 0L || K == 0L) {
    stop("Empty PSA input.")
  }

  # Fixed OOF classification thresholds
  selected <- vapply(
    seq_len(K),

    function(k) {

      as.numeric(
        d[[scenarios$Model[k]]] >=
          scenarios$Threshold[k]
      )
    },

    numeric(N)
  )

  strategy_names <- paste(
    scenarios$Model,
    scenarios$Scenario,
    sep = ": "
  )

  colnames(selected) <- strategy_names

  set.seed(seed)

  boot_prevalence <- numeric(n_boot)

  boot_tp <- matrix(
    NA_real_,
    nrow = n_boot,
    ncol = K
  )

  boot_testing <- matrix(
    NA_real_,
    nrow = n_boot,
    ncol = K
  )

  colnames(boot_tp) <- strategy_names

  colnames(boot_testing) <- strategy_names

  for (b in seq_len(n_boot)) {

    idx <- sample.int(
      N,
      size = N,
      replace = TRUE
    )

    # Patient-level bootstrap
    db <- dca_data

    db$data <- d[
      idx,
      ,
      drop = FALSE
    ]

    # Re-estimate censoring distribution
    db <- prepare_cr_ipcw(db)

    # Shared treatment event probability
    boot_prevalence[b] <-
      db$overall_cif_ipcw

    # Same bootstrap patients for all strategies
    sb <- selected[
      idx,
      ,
      drop = FALSE
    ]

    # Testing rate from observed classification
    boot_testing[b, ] <- colMeans(sb)

    # IPCW-adjusted true-positive proportions
    boot_tp[b, ] <- as.numeric(
      crossprod(
        db$data$IPCW_event,
        sb
      )
    )

    if (
      any(
        boot_tp[b, ] >
        boot_prevalence[b] + 1e-10
      )
    ) {
      stop("Invalid bootstrap TP estimates.")
    }

    if (
      is.function(progress) &&
      (b %% 25L == 0L || b == n_boot)
    ) {
      progress(b, n_boot)
    }
  }

  return(
    list(
      prevalence = boot_prevalence,
      tp = boot_tp,
      testing = boot_testing,
      strategies = strategy_names,
      scenarios = scenarios,
      n_boot = n_boot,
      seed = seed
    )
  )
}


# ============================================================
# 28. Probabilistic health economic analysis
# ============================================================

simulate_cr_psa <- function(
    boot,
    n_sim = 10000L,
    test_cost = 3730,
    treatment_cost_mean = 21300,
    treatment_cost_sd = 7900,
    survival_gain_mean = 2,
    survival_gain_sd = 0.37,
    annual_tests = 25000,
    wtp = 50000,
    seed = 12346L
) {

  set.seed(seed)

  # ----------------------------------------------------------
  # Clinical parameter uncertainty
  # ----------------------------------------------------------

  idx <- sample.int(
    boot$n_boot,
    size = n_sim,
    replace = TRUE
  )

  p <- boot$prevalence[idx]

  tp <- boot$tp[
    idx,
    ,
    drop = FALSE
  ]

  q <- boot$testing[
    idx,
    ,
    drop = FALSE
  ]

  # ----------------------------------------------------------
  # Treatment cost uncertainty: gamma distribution
  # ----------------------------------------------------------

  shape <- (
    treatment_cost_mean /
      treatment_cost_sd
  )^2

  scale <- treatment_cost_sd^2 /
    treatment_cost_mean

  drug_cost <- stats::rgamma(
    n_sim,
    shape = shape,
    scale = scale
  )

  # ----------------------------------------------------------
  # Survival gain uncertainty: normal distribution
  # ----------------------------------------------------------

  gain_months <- stats::rnorm(
    n_sim,
    mean = survival_gain_mean,
    sd = survival_gain_sd
  )

  gain_ly <- gain_months / 12

  # ----------------------------------------------------------
  # Universal testing
  # ----------------------------------------------------------

  cost_all <- (
    test_cost + p * drug_cost
  ) * annual_tests

  ly_all <- p *
    gain_ly *
    annual_tests

  # ----------------------------------------------------------
  # Selective testing
  # ----------------------------------------------------------

  cost_selective <- (
    q * test_cost +
      sweep(tp, 1, drug_cost, "*")
  ) * annual_tests

  ly_selective <- sweep(
    tp,
    1,
    gain_ly,
    "*"
  ) * annual_tests

  # ----------------------------------------------------------
  # Assemble all strategies
  # ----------------------------------------------------------

  costs <- cbind(
    "Test none" = rep(0, n_sim),
    "Test all" = cost_all,
    cost_selective
  )

  effects <- cbind(
    "Test none" = rep(0, n_sim),
    "Test all" = ly_all,
    ly_selective
  )

  nmb <- wtp * effects - costs

  cost_saved <- sweep(
    cost_selective,
    1,
    cost_all,
    function(x, y) y - x
  )

  ly_lost <- sweep(
    ly_selective,
    1,
    ly_all,
    function(x, y) y - x
  )

  delta_nmb <- cost_saved -
    wtp * ly_lost

  delta_nhb <- delta_nmb / wtp

  fn <- sweep(
    tp,
    1,
    p,
    function(x, y) y - x
  )

  sensitivity <- sweep(
    tp,
    1,
    p,
    "/"
  )

  # ----------------------------------------------------------
  # Summarize uncertainty
  # ----------------------------------------------------------

  summarize_matrix <- function(x, metric) {

    data.frame(
      Strategy = colnames(x),

      Metric = metric,

      Mean = colMeans(
        x,
        na.rm = TRUE
      ),

      Median = apply(
        x, 2, stats::median,
        na.rm = TRUE
      ),

      Lower = apply(
        x, 2, stats::quantile,
        probs = 0.025,
        na.rm = TRUE
      ),

      Upper = apply(
        x, 2, stats::quantile,
        probs = 0.975,
        na.rm = TRUE
      ),

      row.names = NULL
    )
  }

  summary <- dplyr::bind_rows(

    summarize_matrix(
      cost_saved,
      "Cost saved"
    ),

    summarize_matrix(
      ly_lost,
      "Life-years lost"
    ),

    summarize_matrix(
      delta_nmb,
      "Incremental NMB vs all"
    ),

    summarize_matrix(
      delta_nhb,
      "Incremental NHB vs all"
    ),

    summarize_matrix(
      fn * annual_tests,
      "Missed treatment opportunities"
    ),

    summarize_matrix(
      (1 - q) * annual_tests,
      "Tests avoided"
    ),

    summarize_matrix(
      sensitivity,
      "Sensitivity"
    ),

    summarize_matrix(
      nmb,
      "NMB vs none"
    )
  )

  # ----------------------------------------------------------
  # Probability of meeting sensitivity targets
  # ----------------------------------------------------------

  target <- dplyr::case_when(

    boot$scenarios$Scenario ==
      "Sensitivity >= 90%" ~ 0.90,

    boot$scenarios$Scenario ==
      "Sensitivity >= 95%" ~ 0.95,

    boot$scenarios$Scenario ==
      "Sensitivity >= 99%" ~ 0.99,

    TRUE ~ NA_real_
  )

  target_summary <- data.frame(

    Strategy = boot$strategies,

    Target = target,

    Probability_target_met = vapply(
      seq_along(target),

      function(k) {

        if (is.na(target[k])) {
          return(NA_real_)
        }

        mean(
          sensitivity[, k] >= target[k],
          na.rm = TRUE
        )
      },

      numeric(1)
    )
  )

  return(
    list(
      costs = costs,
      effects = effects,
      nmb = nmb,
      cost_saved = cost_saved,
      ly_lost = ly_lost,
      delta_nmb = delta_nmb,
      delta_nhb = delta_nhb,
      sensitivity = sensitivity,
      target_summary = target_summary,
      summary = summary,
      drug_cost = drug_cost,
      gain_months = gain_months,
      prevalence = p,
      wtp = wtp,
      n_sim = n_sim,
      annual_tests = annual_tests
    )
  )
}


# ============================================================
# 29. Cost-effectiveness acceptability curves
# ============================================================

calculate_cr_ceac <- function(
    psa,
    wtp_values = seq(
      0,
      1000000,
      by = 5000
    )
) {

  C <- psa$costs

  E <- psa$effects

  strategy_names <- colnames(C)

  K <- ncol(C)

  n_sim <- nrow(C)

  results <- lapply(

    wtp_values,

    function(wtp) {

      nmb <- wtp * E - C

      # Maximum NMB in each simulation
      best <- apply(
        nmb,
        1,
        max
      )

      # Split credit equally in case of ties
      winners <- abs(
        sweep(nmb, 1, best, "-")
      ) < 1e-8

      credit <- winners /
        rowSums(winners)

      prob <- colMeans(credit)

      expected_nmb <- colMeans(nmb)

      data.frame(

        WTP = wtp,

        Strategy = strategy_names,

        Probability_optimal = prob,

        Expected_NMB = expected_nmb,

        MCSE = apply(
          credit,
          2,
          stats::sd
        ) / sqrt(n_sim),

        Max_expected_NMB =
          abs(
            expected_nmb -
              max(expected_nmb)
          ) < 1e-8
      )
    }
  )

  result <- dplyr::bind_rows(results)

  check <- result %>%
    dplyr::group_by(WTP) %>%
    dplyr::summarise(
      Total = sum(Probability_optimal),
      .groups = "drop"
    )

  if (any(abs(check$Total - 1) > 1e-10)) {
    stop("Invalid CEAC probabilities.")
  }

  return(result)
}


# ============================================================
# 30. Create compact Fine-Gray prediction model
# ============================================================

create_fg_prediction_model <- function(
    fg_result
) {

  fit <- fg_result$model$crrFit

  d <- fg_result$data

  predictors <- fg_result$predictors

  formula_x <- stats::reformulate(
    predictors
  )

  mf <- stats::model.frame(
    formula_x,
    data = d,
    na.action = stats::na.fail
  )

  X <- stats::model.matrix(
    formula_x,
    data = mf
  )

  X <- X[
    ,
    colnames(X) != "(Intercept)",
    drop = FALSE
  ]

  beta <- fit$coef

  if (!all(
    names(beta) %in% colnames(X)
  )) {
    stop(
      "Fine-Gray coefficient names ",
      "do not match model matrix."
    )
  }

  xlevels <- lapply(

    mf[
      vapply(
        mf,
        is.factor,
        logical(1)
      )
    ],

    levels
  )

  return(
    list(

      version = 1L,

      model_type = "Fine-Gray",

      predictors = predictors,

      formula_x = formula_x,

      coefficients = beta,

      baseline_time = fit$uftime,

      baseline_cumhaz =
        cumsum(fit$bfitj),

      xlevels = xlevels,

      contrasts = attr(
        X,
        "contrasts"
      ),

      times = fg_result$times
    )
  )
}


# ============================================================
# 31. Predict from compact Fine-Gray model
# ============================================================

predict_fg_compact <- function(
    model,
    newdata,
    times = model$times
) {

  d <- as.data.frame(newdata)

  missing_predictors <- setdiff(
    model$predictors,
    names(d)
  )

  if (length(missing_predictors) > 0L) {
    stop(
      "Missing predictors: ",
      paste(
        missing_predictors,
        collapse = ", "
      )
    )
  }

  d <- d[
    ,
    model$predictors,
    drop = FALSE
  ]

  # Restore factor levels
  for (v in names(model$xlevels)) {

    lev <- model$xlevels[[v]]

    unseen <- setdiff(
      unique(as.character(d[[v]])),
      lev
    )

    if (length(unseen) > 0L) {
      stop(
        "Unseen category in ",
        v,
        ": ",
        paste(
          unseen,
          collapse = ", "
        )
      )
    }

    d[[v]] <- factor(
      as.character(d[[v]]),
      levels = lev
    )
  }

  if (anyNA(d)) {
    stop("Missing predictor values.")
  }

  # Design matrix
  X <- stats::model.matrix(
    model$formula_x,
    data = d,
    contrasts.arg = model$contrasts
  )

  beta <- model$coefficients

  if (!all(
    names(beta) %in% colnames(X)
  )) {
    stop(
      "Prediction model matrix ",
      "does not match coefficients."
    )
  }

  X <- X[
    ,
    names(beta),
    drop = FALSE
  ]

  lp <- as.numeric(
    X %*% beta
  )

  # Baseline cumulative subdistribution hazard
  idx <- findInterval(
    times,
    model$baseline_time
  )

  H0 <- c(
    0,
    model$baseline_cumhaz
  )[idx + 1L]

  # Cumulative incidence
  risk <- -expm1(
    -outer(
      exp(lp),
      H0,
      "*"
    )
  )

  colnames(risk) <- paste0(
    "Risk_",
    round(times / 365.25 * 12),
    "m"
  )

  if (
    any(!is.finite(risk)) ||
    any(risk < 0 | risk > 1)
  ) {
    stop("Invalid predicted risk.")
  }

  return(risk)
}


# ============================================================
# 32. Validate compact Fine-Gray prediction model
# ============================================================

validate_fg_compact <- function(
    fg_result,
    compact_model,
    n = 1000L,
    seed = 12345L
) {

  d <- fg_result$data

  set.seed(seed)

  idx <- sample.int(
    nrow(d),
    size = min(n, nrow(d))
  )

  newdata <- d[
    idx,
    ,
    drop = FALSE
  ]

  times <- fg_result$times

  reference <- riskRegression::predictRisk(
    fg_result$model,
    newdata = newdata,
    times = times,
    cause = 1
  )

  compact <- predict_fg_compact(
    compact_model,
    newdata = newdata,
    times = times
  )

  if (!identical(
    dim(reference),
    dim(compact)
  )) {
    stop("Prediction dimensions differ.")
  }

  error <- abs(
    reference - compact
  )

  data.frame(

    Months = round(
      times / 365.25 * 12
    ),

    N = nrow(newdata),

    Mean_absolute_error =
      colMeans(error),

    Max_absolute_error =
      apply(error, 2, max),

    Passed =
      apply(error, 2, max) < 1e-10
  )
}


# ============================================================
# Independent IPCW AUC calculation
# ============================================================

calculate_weighted_auc <- function(
    risk,
    case_weights,
    control_weights
) {

  stopifnot(
    length(risk) == length(case_weights),
    length(risk) == length(control_weights),
    all(is.finite(risk)),
    all(is.finite(case_weights)),
    all(is.finite(control_weights))
  )

  o <- order(risk)

  r <- risk[o]
  w1 <- case_weights[o]
  w0 <- control_weights[o]

  # Aggregate identical prediction scores
  g <- cumsum(
    c(TRUE, diff(r) != 0)
  )

  z <- rowsum(
    cbind(w1, w0),
    group = g,
    reorder = FALSE
  )

  case_w <- z[, 1]
  control_w <- z[, 2]

  if (
    sum(case_w) <= 0 ||
    sum(control_w) <= 0
  ) {
    return(NA_real_)
  }

  # Controls with strictly lower risk,
  # plus half the weight of tied controls
  lower_controls <-
    cumsum(control_w) -
    0.5 * control_w

  auc <- sum(
    case_w * lower_controls
  ) / (
    sum(case_w) *
      sum(control_w)
  )

  return(auc)
}


# ============================================================
# Paired bootstrap for competing-risk AUC
# Fixed out-of-fold predictions; no model refitting
# ============================================================

bootstrap_cr_auc <- function(
    fg_cv,
    rf_cv,
    months = c(3, 6, 12, 24),
    n_boot = 1000L,
    seed = 12347L,
    progress = NULL
) {

  d <- as.data.frame(
    fg_cv$predictions
  )

  rf <- as.data.frame(
    rf_cv$predictions
  )

  stopifnot(
    anyDuplicated(d$ID) == 0L,
    anyDuplicated(rf$ID) == 0L,
    nrow(d) == nrow(rf)
  )

  idx <- match(d$ID, rf$ID)

  stopifnot(!anyNA(idx))

  rf <- rf[idx, , drop = FALSE]

  stopifnot(
    all(d$ID == rf$ID),
    all(d$cr_time == rf$cr_time),
    all(d$cr_status == rf$cr_status),
    all(d$Fold == rf$Fold)
  )

  for (m in months) {

    risk_col <- paste0(
      "Risk_", m, "m"
    )

    d[[paste0("FG_", m)]] <-
      d[[risk_col]]

    d[[paste0("RF_", m)]] <-
      rf[[risk_col]]
  }

  # Evaluate both models using the same censoring weights
  evaluate_sample <- function(z) {

    out <- matrix(
      NA_real_,
      nrow = length(months),
      ncol = 3L
    )

    colnames(out) <- c(
      "Fine-Gray",
      "CR-RandomForest",
      "Difference"
    )

    for (j in seq_along(months)) {

      m <- months[j]

      ipcw <- prepare_cr_ipcw(
        list(
          data = z,
          horizon = m * 365.25 / 12
        )
      )$data

      auc_fg <- calculate_weighted_auc(

        risk = ipcw[[paste0("FG_", m)]],

        case_weights =
          ipcw$IPCW_event,

        control_weights =
          ipcw$IPCW_nonevent
      )

      auc_rf <- calculate_weighted_auc(

        risk = ipcw[[paste0("RF_", m)]],

        case_weights =
          ipcw$IPCW_event,

        control_weights =
          ipcw$IPCW_nonevent
      )

      out[j, ] <- c(
        auc_fg,
        auc_rf,
        auc_fg - auc_rf
      )
    }

    return(out)
  }

  # Independent point estimates
  point <- evaluate_sample(d)

  # Patient-level paired bootstrap
  set.seed(seed)

  n <- nrow(d)

  boot <- array(
    NA_real_,
    dim = c(
      n_boot,
      length(months),
      3L
    )
  )

  for (b in seq_len(n_boot)) {

    i <- sample.int(
      n,
      n,
      replace = TRUE
    )

    boot[b, , ] <- evaluate_sample(
      d[i, , drop = FALSE]
    )

    if (!is.null(progress)) {
      progress(b, n_boot)
    }
  }

  stopifnot(all(is.finite(boot)))

  # Bootstrap estimates
  result <- dplyr::bind_rows(

    lapply(seq_along(months), function(j) {

      dplyr::bind_rows(

        lapply(seq_len(3L), function(k) {

          x <- boot[, j, k]

          data.frame(

            Months = months[j],

            Model = colnames(point)[k],

            Estimate = point[j, k],

            Bootstrap_mean = mean(x),

            SE = stats::sd(x),

            Lower = unname(
              stats::quantile(x, 0.025)
            ),

            Upper = unname(
              stats::quantile(x, 0.975)
            ),

            p_Wald = if (k == 3L &&
                         stats::sd(x) > 0) {

              2 * stats::pnorm(
                abs(
                  point[j, k] /
                    stats::sd(x)
                ),
                lower.tail = FALSE
              )

            } else {
              NA_real_
            }
          )
        })
      )
    })
  )

  return(
    list(
      summary = result,
      point = point,
      bootstrap = boot,
      n_boot = n_boot,
      seed = seed,
      package_version = as.character(
        utils::packageVersion("riskRegression")
      )
    )
  )
}


# ============================================================
# Publication figure: tests avoided and missed opportunities
# ============================================================

plot_cr_tradeoff_publication <- function(
    tradeoff_summary,
    models = "FineGray"
) {

  scenario_levels <- c(
    "Baseline CIF threshold",
    "Sensitivity >= 90%",
    "Sensitivity >= 95%",
    "Sensitivity >= 99%"
  )

  scenario_labels <- c(
    "Baseline CIF",
    "Sensitivity >= 90%",
    "Sensitivity >= 95%",
    "Sensitivity >= 99%"
  )

  d <- tradeoff_summary %>%
    dplyr::filter(
      Model %in% models
    ) %>%
    dplyr::select(
      Model,
      Scenario,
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

      Scenario = factor(
        Scenario,
        levels = scenario_levels,
        labels = scenario_labels
      ),

      Metric = factor(
        Metric,

        levels = c(
          "Tests_avoided",
          "Missed_rate"
        ),

        labels = c(
          "CGP tests avoided",
          "Missed treatment opportunities"
        )
      ),

      Model = factor(
        Model,

        levels = c(
          "FineGray",
          "CR_RF"
        ),

        labels = c(
          "Fine-Gray",
          "Competing risks random forest"
        )
      ),

      Label = sprintf(
        "%.1f%%",
        100 * Proportion
      )
    )

  pd <- ggplot2::position_dodge(
    width = 0.8
  )

  p <- ggplot2::ggplot(

    d,

    ggplot2::aes(
      x = Scenario,
      y = Proportion,
      fill = Metric
    )

  ) +

    ggplot2::geom_col(
      position = pd,
      width = 0.72
    ) +

    ggplot2::geom_text(

      ggplot2::aes(
        label = Label
      ),

      position = pd,
      hjust = -0.12,
      size = 3.3
    ) +

    ggplot2::scale_x_discrete(
      limits = rev(scenario_labels)
    ) +

    ggplot2::scale_y_continuous(

      labels = scales::percent_format(
        accuracy = 1
      ),

      breaks = seq(0, 1, 0.2),

      limits = c(0, 1.08),

      expand = ggplot2::expansion(
        mult = c(0, 0)
      )
    ) +

    ggplot2::scale_fill_manual(

      values = c(
        "#3979A8",
        "#C37D48"
      )
    ) +

    ggplot2::coord_flip() +

    ggplot2::labs(
      x = NULL,
      y = "Proportion",
      fill = NULL
    ) +

    ggplot2::theme_classic(
      base_size = 11
    ) +

    ggplot2::theme(

      legend.position = "bottom",

      legend.text =
        ggplot2::element_text(size = 9),

      axis.text =
        ggplot2::element_text(
          color = "black"
        ),

      strip.background =
        ggplot2::element_blank(),

      plot.margin =
        ggplot2::margin(8, 18, 8, 8)
    )

  if (length(unique(d$Model)) > 1L) {

    p <- p +

      ggplot2::facet_wrap(
        ~ Model,
        ncol = 1
      )
  }

  return(p)
}

# ============================================================
# Universal testing ICER by time horizon
# ============================================================

calculate_universal_cr_icer <- function(
    data,
    cohort,
    months = c(3, 6, 12, 24),
    test_cost = 3730,
    treatment_cost = 21300,
    survival_gain_months = 2,
    annual_tests = 25000
) {

  d <- data %>%
    dplyr::filter(
      cr_valid %in% TRUE
    )

  cif <- estimate_treatment_cif(

    data = d,

    times = months * 365.25 / 12
  )

  est <- cif$timepoints$est

  treatment_row <- grep(
    " 1$",
    rownames(est)
  )

  if (length(treatment_row) != 1L) {
    stop("Unable to identify treatment CIF.")
  }

  p <- as.numeric(
    est[treatment_row, ]
  )

  ly <- p * survival_gain_months / 12

  cost <- test_cost +
    p * treatment_cost

  data.frame(

    Cohort = cohort,

    N = nrow(d),

    Months = months,

    Treatment_CIF = p,

    Annual_treatment_cases =
      p * annual_tests,

    Annual_LY =
      ly * annual_tests,

    Annual_cost_MUSD =
      cost * annual_tests / 1e6,

    ICER_USD_per_LY =
      ifelse(
        ly > 0,
        cost / ly,
        NA_real_
      )
  )
}


# ============================================================
# Supplementary figure: sensitivity target attainment
# ============================================================

plot_cr_sensitivity_bootstrap <- function(
    psa
) {

  d <- psa$target_summary %>%

    dplyr::filter(
      !is.na(Target)
    ) %>%

    dplyr::mutate(

      Model = ifelse(

        grepl(
          "^FineGray:",
          Strategy
        ),

        "Fine-Gray",
        "CR-Random Forest"
      ),

      Model = factor(

        Model,

        levels = c(
          "Fine-Gray",
          "CR-Random Forest"
        )
      ),

      Target_label = factor(

        round(Target * 100),

        levels = c(
          90, 95, 99
        ),

        labels = c(
          "Sensitivity >= 90%",
          "Sensitivity >= 95%",
          "Sensitivity >= 99%"
        )
      ),

      Label = sprintf(

        "%.1f%%",

        100 * Probability_target_met
      )
    )

  pd <- ggplot2::position_dodge(
    width = 0.8
  )

  ggplot2::ggplot(

    d,

    ggplot2::aes(

      x = Target_label,

      y = Probability_target_met,

      fill = Model
    )

  ) +

    ggplot2::geom_col(

      position = pd,

      width = 0.72
    ) +

    ggplot2::geom_text(

      ggplot2::aes(
        label = Label
      ),

      position = pd,

      vjust = -0.45,

      size = 3.5
    ) +

    ggplot2::scale_y_continuous(

      labels = scales::percent_format(
        accuracy = 1
      ),

      breaks = seq(0, 1, 0.2),

      limits = c(0, 1.08),

      expand = ggplot2::expansion(
        mult = c(0, 0)
      )
    ) +

    ggplot2::scale_fill_manual(

      values = c(

        "Fine-Gray" = "#3979A8",

        "CR-Random Forest" = "#C37D48"
      )
    ) +

    ggplot2::labs(

      x = NULL,

      y = "Probability of meeting sensitivity target",

      fill = NULL
    ) +

    ggplot2::theme_classic(
      base_size = 11
    ) +

    ggplot2::theme(

      legend.position = "bottom",

      axis.text =
        ggplot2::element_text(
          color = "black"
        )
    )
}

# ============================================================
# Histology-specific nomogram points
# ============================================================

get_fg_histology_points <- function(
    nom,
    histology_events = NULL
) {

  d <- nom$point_table %>%

    dplyr::filter(
      Variable == "Histology"
    ) %>%

    dplyr::transmute(

      Histology = as.character(Level),

      Points = Points
    )

  if (!is.null(histology_events)) {

    d <- d %>%

      dplyr::left_join(

        histology_events %>%

          dplyr::select(
            Histology,
            N,
            Treatment
          ),

        by = "Histology"
      )
  }

  d %>%

    dplyr::arrange(
      dplyr::desc(Points)
    )
}

# ============================================================
# Publication figure: histology-specific nomogram points
# ============================================================

plot_fg_histology_points <- function(
    nom
) {

  d <- get_fg_histology_points(
    nom
  )

  if (nrow(d) == 0L) {
    stop("Histology is not included in the model.")
  }

  d <- d %>%

    dplyr::mutate(

      Histology = factor(

        Histology,

        levels = rev(
          Histology
        )
      ),

      Label = sprintf(
        "%.1f",
        Points
      )
    )

  ggplot2::ggplot(

    d,

    ggplot2::aes(

      x = Points,

      y = Histology
    )

  ) +

    ggplot2::geom_segment(

      ggplot2::aes(

        x = 0,

        xend = Points,

        yend = Histology
      ),

      color = "grey75",

      linewidth = 0.5
    ) +

    ggplot2::geom_point(

      size = 2,

      color = "#3979A8"
    ) +

    ggplot2::geom_text(

      ggplot2::aes(
        label = Label
      ),

      hjust = -0.3,

      size = 3
    ) +

    ggplot2::scale_x_continuous(

      limits = c(0, 110),

      breaks = seq(0, 100, 20)
    ) +

    ggplot2::labs(

      x = "Nomogram points",

      y = NULL
    ) +

    ggplot2::theme_classic(
      base_size = 10
    ) +

    ggplot2::theme(

      axis.text =
        ggplot2::element_text(
          color = "black"
        )
    )
}


# ============================================================
# Missing data summary before predictor preprocessing
# ============================================================

summarize_cgp_missing <- function(
    data,
    variables
) {

  d <- as.data.frame(data)

  variables <- intersect(
    variables,
    names(d)
  )

  dplyr::bind_rows(

    lapply(variables, function(v) {

      x <- d[[v]]

      x_chr <- trimws(
        as.character(x)
      )

      missing_na <- is.na(x)

      missing_unknown <-
        !missing_na &
        tolower(x_chr) == "unknown"

      missing_blank <-
        !missing_na &
        x_chr == ""

      missing_nonfinite <-
        if (is.numeric(x)) {

          !missing_na &
            !is.finite(x)

        } else {

          rep(
            FALSE,
            length(x)
          )
        }

      missing_total <-
        missing_na |
        missing_unknown |
        missing_blank |
        missing_nonfinite

      data.frame(

        Variable = v,

        N = length(x),

        NA_count =
          sum(missing_na),

        Unknown_count =
          sum(missing_unknown),

        Blank_count =
          sum(missing_blank),

        Nonfinite_count =
          sum(missing_nonfinite),

        Missing_total =
          sum(missing_total),

        Missing_pct =
          100 * mean(missing_total)
      )
    })
  ) %>%

    dplyr::arrange(
      dplyr::desc(Missing_total)
    )
}

# ============================================================
# Sequential exclusion due to predictor preprocessing
# ============================================================

summarize_cgp_predictor_exclusions <- function(
    data
) {

  d <- as.data.frame(data)

  rules <- list(

    PS =
      !is.na(d$PS) &
      d$PS != "Unknown",

    Sex =
      !is.na(d$Sex) &
      d$Sex != "Unknown",

    Smoking_history =
      !is.na(d$Smoking_history) &
      d$Smoking_history != "Unknown",

    Alcoholic_history =
      !is.na(d$Alcoholic_history) &
      d$Alcoholic_history != "Unknown",

    time_diagnosis_enroll =
      !is.na(d$time_diagnosis_enroll),

    Enroll_date =
      !is.na(d$Enroll_date)
  )

  retained <- rep(
    TRUE,
    nrow(d)
  )

  result <- lapply(

    names(rules),

    function(v) {

      valid <- rules[[v]] %in% TRUE

      excluded_individual <-
        sum(!valid)

      excluded_sequential <-
        sum(retained & !valid)

      retained <<-
        retained & valid

      data.frame(

        Variable = v,

        Initial_N = nrow(d),

        Excluded_individual =
          excluded_individual,

        Excluded_sequential =
          excluded_sequential,

        Remaining_N =
          sum(retained)
      )
    }
  )

  dplyr::bind_rows(result)
}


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


# ============================================================
# Pairwise cost-effectiveness acceptability curves
# ============================================================

calculate_cr_pairwise_ceac <- function(
    psa,
    wtp_values = sort(unique(c(
      seq(0, 2000000, by = 5000),
      5000000 / 150,
      7500000 / 150,
      10000000 / 150
    ))),
    targets = c(0.05, 0.50, 0.95),
    max_wtp = 1e8,
    exchange_rate = 150
) {

  C <- as.matrix(psa$costs)
  E <- as.matrix(psa$effects)

  stopifnot(
    identical(dim(C), dim(E)),
    identical(colnames(C), colnames(E)),
    all(is.finite(C)),
    all(is.finite(E))
  )

  strategies <- colnames(C)

  stopifnot(
    all(c(
      "Test none",
      "Test all"
    ) %in% strategies)
  )

  selective_strategies <- setdiff(
    strategies,
    c("Test none", "Test all")
  )

  # Each strategy versus no testing

  comparisons <- data.frame(

    Intervention = setdiff(
      strategies,
      "Test none"
    ),

    Comparator = "Test none",

    stringsAsFactors = FALSE
  )

  # Universal versus selective testing

  if (length(selective_strategies) > 0L) {

    comparisons <- rbind(

      comparisons,

      data.frame(

        Intervention = "Test all",

        Comparator = selective_strategies,

        stringsAsFactors = FALSE
      )
    )
  }

  calculate_one <- function(
    intervention,
    comparator
  ) {

    delta_cost <-
      C[, intervention] -
      C[, comparator]

    delta_effect <-
      E[, intervention] -
      E[, comparator]

    # Probability of positive incremental NMB

    probability_ce <- function(wtp) {

      mean(

        wtp * delta_effect -
          delta_cost > 0
      )
    }

    # A non-decreasing CEAC is guaranteed
    # when incremental costs are non-negative.
    # Negative effects then never contribute
    # to positive NMB at non-negative WTP.

    monotonic <- all(
      delta_cost >= -1e-8
    ) || all(
      delta_effect >= -1e-12
    )

    # Maximum attainable probability
    # as WTP approaches infinity

    asymptotic_probability <- mean(

      delta_effect > 0 |

        (
          delta_effect == 0 &
            delta_cost < 0
        )
    )

    # Find the minimum WTP attaining the target

    find_wtp <- function(target) {

      if (!monotonic) {

        return(NA_real_)
      }

      if (probability_ce(0) >= target) {

        return(0)
      }

      if (probability_ce(max_wtp) < target) {

        return(NA_real_)
      }

      lower <- 0

      upper <- max_wtp

      # Binary search on the empirical CEAC

      while (upper - lower > 1) {

        middle <- (lower + upper) / 2

        if (
          probability_ce(middle) >= target
        ) {

          upper <- middle

        } else {

          lower <- middle
        }
      }

      ceiling(upper)
    }

    thresholds <- vapply(

      targets,

      find_wtp,

      numeric(1)
    )

    threshold_table <- data.frame(

      Intervention = intervention,

      Comparator = comparator,

      Target_probability = targets,

      WTP_USD_per_LY = thresholds,

      WTP_JPY_per_LY =
        thresholds * exchange_rate,

      Achieved_probability = vapply(

        thresholds,

        function(x) {

          if (is.na(x)) {

            NA_real_

          } else {

            probability_ce(x)
          }
        },

        numeric(1)
      ),

      Asymptotic_probability =
        asymptotic_probability,

      Nondecreasing_CEAC = monotonic,

      Status = ifelse(

        !monotonic,

        "Non-monotonic CEAC",

        ifelse(

          is.na(thresholds),

          "Target not reached",

          "OK"
        )
      )
    )

    # Include estimated thresholds in the curve

    wtp_grid <- sort(unique(c(

      wtp_values,

      thresholds[is.finite(thresholds)]
    )))

    ceac_table <- data.frame(

      Intervention = intervention,

      Comparator = comparator,

      WTP = wtp_grid,

      Probability_CE = vapply(

        wtp_grid,

        probability_ce,

        numeric(1)
      )
    )

    list(

      thresholds = threshold_table,

      ceac = ceac_table,

      diagnostics = data.frame(

        Intervention = intervention,

        Comparator = comparator,

        N_sim = length(delta_cost),

        Mean_incremental_cost =
          mean(delta_cost),

        Mean_incremental_effect =
          mean(delta_effect),

        Probability_negative_effect =
          mean(delta_effect < 0),

        Probability_negative_cost =
          mean(delta_cost < -1e-8),

        Probability_CE_at_50000 =
          probability_ce(50000)
      )
    )
  }

  results <- lapply(

    seq_len(nrow(comparisons)),

    function(i) {

      calculate_one(

        comparisons$Intervention[i],

        comparisons$Comparator[i]
      )
    }
  )

  list(

    thresholds = dplyr::bind_rows(
      lapply(results, `[[`, "thresholds")
    ),

    ceac = dplyr::bind_rows(
      lapply(results, `[[`, "ceac")
    ),

    diagnostics = dplyr::bind_rows(
      lapply(results, `[[`, "diagnostics")
    )
  )
}


# ============================================================
# Publication figure: pairwise CEAC with WTP thresholds
# ============================================================

plot_cr_pairwise_ceac <- function(
    result,
    intervention = "Test all",
    comparator = "Test none",
    show_reference_wtp = TRUE
) {

  d <- result$ceac %>%

    dplyr::filter(

      Intervention == intervention,

      Comparator == comparator
    )

  thresholds <- result$thresholds %>%

    dplyr::filter(

      Intervention == intervention,

      Comparator == comparator,

      is.finite(WTP_USD_per_LY)
    ) %>%

    dplyr::mutate(

      Label = paste0(

        round(Target_probability * 100),

        "%: $",

        formatC(

          WTP_USD_per_LY,

          format = "f",

          digits = 0,

          big.mark = ","
        )
      )
    )

  stopifnot(nrow(d) > 0L)

  xmax <- if (nrow(thresholds) > 0L) {

    max(

      100000,

      1.15 * max(
        thresholds$WTP_USD_per_LY
      )
    )

  } else {

    max(d$WTP)
  }

  p <- ggplot2::ggplot(

    d,

    ggplot2::aes(

      x = WTP,

      y = Probability_CE
    )

  ) +

    ggplot2::geom_step(

      linewidth = 0.9,

      color = "#3979A8"
    ) +

    ggplot2::geom_hline(

      yintercept = c(
        0.05, 0.50, 0.95
      ),

      linetype = 3,

      color = "grey60"
    ) +

    ggplot2::geom_segment(

      data = thresholds,

      ggplot2::aes(

        x = WTP_USD_per_LY,

        xend = WTP_USD_per_LY,

        y = 0,

        yend = Achieved_probability
      ),

      inherit.aes = FALSE,

      linetype = 2,

      linewidth = 0.5,

      color = "#3979A8"
    ) +

    ggplot2::geom_point(

      data = thresholds,

      ggplot2::aes(

        x = WTP_USD_per_LY,

        y = Achieved_probability
      ),

      inherit.aes = FALSE,

      color = "#3979A8",

      size = 2.5
    ) +

    ggplot2::geom_text(

      data = thresholds,

      ggplot2::aes(

        x = WTP_USD_per_LY,

        y = Achieved_probability,

        label = Label
      ),

      inherit.aes = FALSE,

      hjust = 1.1,

      vjust = -0.6,

      size = 3.4
    ) +

    ggplot2::scale_x_continuous(

      labels = scales::label_dollar(),

      breaks = scales::breaks_pretty(6)
    ) +

    ggplot2::scale_y_continuous(

      labels = scales::label_percent(
        accuracy = 1
      ),

      breaks = c(
        0, 0.05, 0.25,
        0.50, 0.75, 0.95, 1
      )
    ) +

    ggplot2::coord_cartesian(

      xlim = c(0, xmax),

      ylim = c(0, 1.06),

      clip = "off"
    ) +

    ggplot2::labs(

      title = paste(

        intervention,

        "vs",

        comparator
      ),

      x = "Willingness to pay (USD per LY)",

      y = "Probability of cost-effectiveness"
    ) +

    ggplot2::theme_classic(
      base_size = 11
    ) +

    ggplot2::theme(

      plot.title =
        ggplot2::element_text(
          size = 11,
          face = "bold"
        ),

      axis.text =
        ggplot2::element_text(
          color = "black"
        ),

      plot.margin =
        ggplot2::margin(
          10, 20, 10, 15
        )
    )

  # Illustrative Japanese reference benchmarks

  if (show_reference_wtp) {

    p <- p +

      ggplot2::geom_vline(

        xintercept = c(
          50000,
          200000,
          400000
        ),

        color = "grey55",

        linetype = 3,

        linewidth = 0.4
      )
  }

  return(p)
}


