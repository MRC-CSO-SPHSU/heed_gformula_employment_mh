## effect_modification(): stratified g-formula for effect modification in one function.
## Stratification is done by splitting mice databases because by introducing an interaction term into
## the lm in the gFormulaMI estimation process breaks congeniality in the model.

effect_modification <- function(step = c("split", "gform", "contrast"),
                                wide_data = NULL, column = NULL, level = NULL,
                                stratum = NULL, mids = NULL, intervention_pattern = NULL,
                                M = 50, nSim = NULL, labels = list(),
                                results = NULL, reference = NULL) {

  step <- rlang::arg_match(step)

  switch(step,

    split = {
      if (!data.table::is.data.table(wide_data)) {
        stop("effect_modification: `wide_data` must be a data.table. Pass build_data()$data, ",
             "e.g. wide_data = wide_data_mcs_four$data", call. = FALSE)
      }
      if (!is.character(column) || length(column) != 1L || !column %in% names(wide_data)) {
        stop("effect_modification: `column` must name one column of `wide_data`. Pass a ",
             "baseline modifier column, e.g. column = \"sex_dv_base\"", call. = FALSE)
      }
      if (length(level) != 1L || !level %in% wide_data[[column]]) {
        stop("effect_modification: `level` must be one value that occurs in ", column,
             " (got: ", toString(level), "). Pass one of: ",
             toString(sort(unique(wide_data[[column]]))), call. = FALSE)
      }

      n_na <- sum(is.na(wide_data[[column]]))
      if (n_na > 0L) {
        message("effect_modification: dropped ", n_na, " row(s) with missing ", column)
      }

      keep <- which(wide_data[[column]] == level)
      if (length(keep) == 0L) {
        stop("effect_modification: no row has ", column, " == ", level,
             ". Pass a non-missing `level` that occurs in ", column, call. = FALSE)
      }
      
      vec_attrs    <- c("baseline_vars", "time_lagged", "time_varying",
                        "outcome_vars", "mediators", "exposure_vars")
      scalar_attrs <- c("outcome_final", "outcome_baseline", "time_points")
      saved <- purrr::map(rlang::set_names(c(vec_attrs, scalar_attrs)),
                          \(a) attr(wide_data, a))

      out   <- wide_data[keep]
      const <- saved$baseline_vars[purrr::map_lgl(saved$baseline_vars,
                                                  \(v) data.table::uniqueN(out[[v]]) <= 1L)]
      if (length(const) > 0L) {
        out <- out[, setdiff(names(out), const), with = FALSE]
        message("effect_modification: dropped constant baseline column(s): ", toString(const))
      }

      for (a in vec_attrs)    attr(out, a) <- setdiff(saved[[a]], const)
      for (a in scalar_attrs) attr(out, a) <- saved[[a]]

      message("effect_modification: ", column, " == ", level, ": ", nrow(out), " of ",
              nrow(wide_data), " rows")
      out
    },

    gform = {
      library(magrittr)

      trt_vars      <- attr(stratum, "exposure_vars")
      outcome_final <- attr(stratum, "outcome_final")

      # fail before the expensive impute, not after
      if (is.null(intervention_pattern)) {
        stop("effect_modification: `intervention_pattern` is NULL. Pass ",
             "build_data()$intervention_pattern, e.g. ",
             "intervention_pattern = wide_data_mcs_four$intervention_pattern", call. = FALSE)
      }
      if (is.null(trt_vars) || is.null(outcome_final)) {
        stop("effect_modification: `stratum` lacks the 'exposure_vars'/'outcome_final' ",
             "attributes. Pass the output of effect_modification(\"split\", ...), not a ",
             "plain subset", call. = FALSE)
      }
      if (length(intervention_pattern[[1]]) != length(trt_vars)) {
        stop("effect_modification: regime length (", length(intervention_pattern[[1]]),
             ") != number of treatment columns (", length(trt_vars), "): ",
             toString(trt_vars), ". Pass the intervention_pattern built for the same ",
             "number of waves as `stratum`", call. = FALSE)
      }

      if (!inherits(mids, "mids")) {
        stop("effect_modification: `mids` must be a mids object. Pass run_mice(stratum) ",
             "for this exact stratum", call. = FALSE)
      }
      if (!identical(names(mids$data), names(stratum)) || nrow(mids$data) != nrow(stratum)) {
        stop("effect_modification: `mids` was not imputed from this `stratum`: ",
             nrow(mids$data), " x ", ncol(mids$data), " vs ", nrow(stratum), " x ",
             ncol(stratum), ". Pass run_mice(stratum) for this exact stratum", call. = FALSE)
      }

      if (!isTRUE(mids$m >= 2L)) {
        stop("effect_modification: `mids` holds m = ", toString(mids$m), " imputation(s), ",
             "but at least 2 are needed to pool them. Pass run_mice(stratum, m = ...) with ",
             "m >= 2", call. = FALSE)
      }
      labels_ok <- is.list(labels) &&
        (length(labels) == 0L ||
           (!is.null(names(labels)) && all(nzchar(names(labels))) &&
              all(purrr::map_lgl(labels, \(x) is.atomic(x) && length(x) == 1L))))
      if (!labels_ok) {
        stop("effect_modification: `labels` must be a named list of length-1 values. ",
             "Pass e.g. labels = list(outcome = \"mcs\", stratum = \"male\")", call. = FALSE)
      }

      predictor_matrix <- make_counterfactual_matrix(stratum)
      method_vector    <- make_counterfactual_method(stratum)

      rightward <- which(predictor_matrix == 1 & upper.tri(predictor_matrix), arr.ind = TRUE)
      if (nrow(rightward) > 0L) {
        stop("effect_modification: predictor matrix is not lower-triangular, so ",
             nrow(rightward), " arrow(s) read hot-deck seeds: ",
             toString(paste0(rownames(predictor_matrix)[rightward[, "row"]], " <- ",
                             colnames(predictor_matrix)[rightward[, "col"]])),
             ". Reorder the columns of `stratum` so every parent precedes its child",
             call. = FALSE)
      }

      # logged events tracer
      log_env <- rlang::env(calls = list())

      collect_logged <- function(res) {
        if (is.null(res$iteration) || res$iteration == 0L) return(invisible(NULL))
        log_env$calls <- c(log_env$calls, list(res$loggedEvents))
        invisible(NULL)
      }

      invisible(suppressMessages(trace(
        "mice",
        exit  = bquote(.(collect_logged)(returnValue())),
        print = FALSE,
        where = asNamespace("mice")
      )))
      on.exit(suppressMessages(untrace("mice", where = asNamespace("mice"))),
              add = TRUE)

      imps <- withCallingHandlers(
        gFormulaMI::gFormulaImpute(
          data            = mids,
          M               = M,
          trtVars         = trt_vars,
          trtRegimes      = intervention_pattern,
          nSim            = nSim,
          method          = method_vector,
          predictorMatrix = predictor_matrix,
          silent          = TRUE
        ),
        warning = \(w) {
          if (grepl("^Number of logged events", conditionMessage(w))) {
            rlang::cnd_muffle(w)
          }
        }
      )

      if (!is.null(mids$m) && mids$m != M) {
        message("effect_modification: gFormulaImpute reset M to ", mids$m, " (requested ",
                M, "): M is bound to the number of imputations in mids. Change m in ",
                "run_mice() to change it.")
      }

      n_mice_calls  <- length(log_env$calls)
      logged_events <- purrr::keep(log_env$calls, \(le) !is.null(le) && nrow(le) > 0)
      tag <- paste(names(labels), purrr::map_chr(labels, as.character),
                   sep = " = ", collapse = ", ")

      if (length(logged_events) == 0) {
        message("effect_modification: no logged events in ", n_mice_calls, " mice() call(s).")
      } else {
        tally <- logged_events |>
          purrr::list_rbind() |>
          dplyr::count(dep, meth, out, sort = TRUE)

        message("effect_modification: ", length(logged_events), " of ", n_mice_calls,
                " mice() call(s) logged events", if (nzchar(tag)) paste0(" for ", tag),
                ". dep | meth | out (n calls):")
        purrr::pwalk(tally, \(dep, meth, out, n)
                     message("  ", dep, " | ", meth, " | ", out, "  (", n, ")"))
      }

      # marginal and difference models across the M synthetic datasets
      fits_marginal <- imps %$% stats::lm(stats::reformulate("0 + factor(regime)", outcome_final))
      fits_diff     <- imps %$% stats::lm(stats::reformulate("factor(regime)",     outcome_final))

      # dropping imps because it's the heaviest object
      rm(imps); gc()

      regime_labels <- purrr::map_chr(intervention_pattern, paste, collapse = "-")

      stratum_rows <- nrow(stratum)

      stratum_tag <- if (length(labels) > 0L) {
        paste0("[", paste(purrr::map_chr(labels, as.character), collapse = "/"), "] ")
      } else {
        ""
      }

      pool_and_label <- function(fits, estimand) {
        pooled <- tryCatch(
          gFormulaMI::syntheticPool(fits),
          error = \(e) {
            M      <- length(fits$analyses)
            ests   <- do.call(rbind, lapply(fits$analyses, stats::coef))
            vars   <- do.call(rbind, lapply(fits$analyses, \(f) diag(stats::vcov(f))))
            est    <- colMeans(ests)
            v      <- colMeans(vars)
            b      <- diag(stats::var(ests))
            total  <- (1 + 1 / M) * b - v
            df     <- (M - 1) * (1 - (M * v) / ((M + 1) * b))^2

            # a failure that is not a bad total is not this rule's to absorb
            bad <- is.na(total) | total <= 0
            if (!any(bad)) stop(e)

            warning("effect_modification: ", stratum_tag, estimand,
                    ": total variance <= 0 for term(s) ", toString(names(est)[bad]),
                    ", so mi_se, mi_df, mi_ll and mi_ul are NA. A larger M and/or nSim ",
                    "usually fixes it (syntheticPool: ", conditionMessage(e), ")",
                    call. = FALSE)
            total[bad] <- NA_real_
            df[bad]    <- NA_real_

            cbind(Estimate   = est,
                  Total      = total,
                  df         = df,
                  `95% CI L` = est - stats::qt(0.975, df) * sqrt(total),
                  `95% CI U` = est + stats::qt(0.975, df) * sqrt(total))
          }
        )

        pooled |>
          tibble::as_tibble(rownames = "term") |>
          dplyr::transmute(
            !!!labels,
            stratum_n    = stratum_rows,
            estimand     = estimand,
            term,
            intervention = regime_labels,
            mi_effect    = Estimate,
            mi_se        = sqrt(Total),
            mi_df        = df,
            mi_ll        = `95% CI L`,
            mi_ul        = `95% CI U`
          )
      }

      dplyr::bind_rows(pool_and_label(fits_marginal, "marginal"),
                       pool_and_label(fits_diff,     "diff"))
    },

    contrast = {
      need <- c("outcome", "window", "modifier", "stratum", "estimand", "term",
                "intervention", "mi_effect", "mi_se", "mi_df")
      if (!is.data.frame(results) || !all(need %in% names(results))) {
        stop("effect_modification: `results` must be a data frame with column(s) ",
             toString(need), if (is.data.frame(results)) {
               paste0(" (missing: ", toString(setdiff(need, names(results))), ")")
             }, ". Pass the row-bound \"gform\" outputs, e.g. results = em_results",
             call. = FALSE)
      }
      results <- tibble::as_tibble(results)

      id_cols <- c("outcome", "window", "modifier", "stratum", "estimand", "term")
      dup     <- duplicated(results[id_cols])
      if (any(dup)) {
        first <- results[which(dup)[1L], id_cols]
        stop("effect_modification: `results` has duplicated rows: ", sum(dup),
             " row(s) repeat an earlier one, the first duplicated key being ",
             toString(paste0(id_cols, " = ", purrr::map_chr(first, as.character))),
             ". Pass each stratum's \"gform\" output once, e.g. ",
             "results = dplyr::distinct(em_results)", call. = FALSE)
      }

      modifiers <- unique(as.character(results$modifier))
      no_entry  <- setdiff(modifiers, names(reference))
      if (length(no_entry) > 0L) {
        stop("effect_modification: `reference` has no entry for modifier(s) ",
             toString(no_entry), ". Pass a named character vector, e.g. ",
             "reference = c(sex = \"male\", race = \"white\", hiqual = \"high\")",
             call. = FALSE)
      }
      absent <- modifiers[!purrr::map_lgl(modifiers, \(m)
        reference[[m]] %in% results$stratum[which(results$modifier == m)])]
      if (length(absent) > 0L) {
        stop("effect_modification: the reference stratum of modifier(s) ", toString(absent),
             " (", toString(paste0(absent, " = ", reference[absent])), ") is not in ",
             "`results`. Pass a `reference` stratum that occurs in results$stratum",
             call. = FALSE)
      }

      key <- c("outcome", "window", "modifier", "intervention")

      # only the contrasts against the reference regime
      d <- results[which(results$estimand == "diff" & results$term != "(Intercept)"), ]
      d$ref_stratum <- unname(reference[as.character(d$modifier)])
      is_ref <- d$stratum == d$ref_stratum

      ref <- d[is_ref, c(key, "mi_effect", "mi_se", "mi_df")]
      names(ref) <- c(key, "ref_effect", "ref_se", "ref_df")

      delta <- d[!is_ref, c(key, "stratum", "ref_stratum", "mi_effect", "mi_se", "mi_df")] |>
        dplyr::left_join(ref, by = key) |>
        dplyr::transmute(
          outcome, window, modifier, intervention, stratum,
          reference = ref_stratum,
          delta     = mi_effect - ref_effect,
          delta_se  = sqrt(mi_se^2 + ref_se^2),
          delta_df  = (mi_se^2 + ref_se^2)^2 / (mi_se^4 / mi_df + ref_se^4 / ref_df),
          delta_ll  = delta - stats::qt(0.975, delta_df) * delta_se,
          delta_ul  = delta + stats::qt(0.975, delta_df) * delta_se,
          delta_p   = 2 * stats::pt(-abs(delta / delta_se), delta_df)
        )

      q <- d |>
        dplyr::summarise(
          k = dplyr::n(),
          q = if (k < 2L) NA_real_ else {
            w <- 1 / mi_se^2
            sum(w * (mi_effect - sum(w * mi_effect) / sum(w))^2)
          },
          q_df      = if (k < 2L) NA_integer_ else k - 1L,
          q_p       = stats::pchisq(q, q_df, lower.tail = FALSE),
          min_mi_df = min(mi_df),
          .by = dplyr::all_of(key)
        )

      list(delta = tibble::as_tibble(delta), q = tibble::as_tibble(q))
    }
  )
}
