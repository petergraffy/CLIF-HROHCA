# Resample patient clusters within each site and refit the competing exit hazards
# together. The same replicate supplies both temperatures for each contrast.
aim2_cif_uncertainty <- function(d, primary, incidence) {
  reps <- suppressWarnings(as.integer(Sys.getenv("CLIF_AIM2_BOOTSTRAP_REPS", "300")))
  if (is.na(reps) || reps < 30L) stop("CLIF_AIM2_BOOTSTRAP_REPS must be at least 30")
  days <- 0:aim2_horizon
  endpoints <- aim2_exit_endpoints
  keys <- c("temperature_c", "endpoint", "day")
  point <- tibble(temperature_c = numeric(), endpoint = character(), day = integer(), probability = numeric())
  if (nrow(incidence)) point <- filter(incidence, endpoint %in% endpoints)
  curve <- select(point, all_of(keys))
  curve$bootstrap_se <- rep(NA_real_, nrow(curve))
  day28 <- filter(point, day == max(days))
  hot <- which(day28$temperature_c != aim2_reference_c)
  reference <- match(day28$endpoint[hot], ifelse(day28$temperature_c == aim2_reference_c, day28$endpoint, NA))
  delta <- transmute(day28[hot, ], endpoint, hot_c = temperature_c,
                     reference_c = rep(aim2_reference_c, length(hot)),
                     difference = probability - day28$probability[reference],
                     bootstrap_se = rep(NA_real_, length(hot)))
  failures <- tibble(reason = character(), n = integer())
  successes <- 0L
  if (nrow(point)) {
    message("Bootstrapping Aim 2 adjusted curves (", reps, " patient-cluster replicates)")
    clusters <- split(seq_len(nrow(d)), d$model_patient)
    n_clusters <- length(clusters)
    draw <- function() {
      selected <- clusters[sample.int(n_clusters, n_clusters, replace = TRUE)]
      sample <- droplevels(d[unlist(selected, use.names = FALSE), , drop = FALSE])
      sample$model_patient <- rep(seq_along(selected), lengths(selected))
      boot <- aim2_exit_models(sample, list(bootstrap = aim2_adjustment(sample)), endpoints,
                              force_ridge = primary$cox$method == "ridge_demographic_nuisance")
      outcomes <- boot$fits$bootstrap
      failed <- vapply(outcomes, inherits, logical(1), "error")
      if (any(failed)) stop(conditionMessage(outcomes[[which(failed)[1]]]))
      fits <- lapply(outcomes, function(x) x$fit)
      values <- aim2_standardized_exits(boot$data, fits, endpoints)$probability
      values[incidence$endpoint %in% endpoints]
    }
    set.seed(24828)
    samples <- replicate(reps, tryCatch(draw(), error = conditionMessage), simplify = FALSE)
    ok <- vapply(samples, function(x) is.numeric(x) && length(x) == nrow(point) && all(is.finite(x)), logical(1))
    successes <- sum(ok)
    if (any(!ok)) {
      reasons <- vapply(samples[!ok], function(x) if (is.character(x)) x else "Invalid predicted probabilities", character(1))
      failures <- count(tibble(reason = reasons), reason, sort = TRUE)
    }
    if (successes >= ceiling(0.8 * reps)) {
      draws <- do.call(cbind, samples[ok])
      curve$bootstrap_se <- apply(draws, 1, sd)
      day28_draws <- draws[point$day == max(days), , drop = FALSE]
      delta$bootstrap_se <- apply(day28_draws[hot, , drop = FALSE] - day28_draws[reference, , drop = FALSE], 1, sd)
    }
  }
  list(cif_bootstrap_se = curve, day28_risk_difference_se = delta,
       cif_bootstrap_status = tibble(requested = reps, successful = successes,
         status = if (!nrow(point)) "primary_CIF_unavailable" else if (successes < ceiling(0.8 * reps))
           "insufficient_successful_refits" else "ok"),
       cif_bootstrap_failures = failures)
}
