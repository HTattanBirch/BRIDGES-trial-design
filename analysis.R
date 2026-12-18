# BRIDGES: sample size and randomisation audit
# Run from the repository root. All inputs are in data/.
# Integer migrant-count simulations and an exact allocation-space audit.
# install.packages(c("tidyverse", "nlme", "sandwich", "MASS", "digest"))

library(tidyverse)
library(nlme)
library(sandwich)

# 1. Settings ----------------------------------------------------------
seed <- 1995
nsim <- 10000L
n_clusters <- 30L             # 15 per arm; complete outcome data assumed
migrant_factors <- c(main = 1, lower_rate = 0.75)
dropout_prob <- 0              # Optional independent cluster outcome loss
RR_grid <- sort(unique(round(c(
  1,
  seq(1.10, 1.25, by = 0.05),
  seq(1.30, 1.40, by = 0.02),
  seq(1.45, 1.60, by = 0.05)
), 2)))
target_power <- 0.90
cc <- 0.5
# Retain the existing +0.5 correction; "if_zero" is an optional SAP setting.
# Historical calibration, weights and the balance score retain +0.5.
correction <- "always"
run_power <- Sys.getenv("BRIDGES_SKIP_POWER") != "1"
run_audit <- Sys.getenv("BRIDGES_SKIP_AUDIT") != "1"
workers <- as.integer(Sys.getenv("BRIDGES_WORKERS", "1"))
n_audit_sets <- 20L
n_candidate_pairs <- 1000L    # Complementary allocation pairs per trial
retain_fraction <- 0.10

out <- "results"
stopifnot(correction %in% c("always", "if_zero"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# 2. Recent historical data --------------------------------------------
# Keep 2024/25 H2 ONLY as the baseline for 2025/26 H1.
# The two calibration transitions both end in 2025/26.
census <- read_csv("data/census.csv",
                   show_col_types = FALSE) %>%
  select(la_code, ethnicity, migrant_proportion)
trial_key <- read_csv("data/services.csv",
                      show_col_types = FALSE)

linked <- read_csv("data/quits.csv",
                   show_col_types = FALSE) %>%
  filter(financial_year == "2025/26" |
           (financial_year == "2024/25" & half_year == "H2")) %>%
  semi_join(trial_key, by = "la_code") %>%
  left_join(census, by = c("la_code", "ethnicity"))

stopifnot(!anyDuplicated(census[c("la_code", "ethnicity")]),
          !anyDuplicated(linked[c("la_code", "financial_year", "half_year", "ethnicity")]),
          setequal(linked$la_code, trial_key$la_code),
          all(is.finite(linked$migrant_proportion[linked$ethnicity != "Not stated"])),
          all(between(census$migrant_proportion, 0, 1)))

# For unknown ethnicity, use the count-weighted migrant share among
# known ethnicities, separately for each outcome. Keep fractional estimates.
allocate_migrants <- function(count, ethnicity, prop) {
  known <- ethnicity != "Not stated"
  if (anyNA(count) || any(count < 0)) return(rep(NA_real_, length(count)))
  p <- prop
  denom <- sum(count[known])
  if (denom > 0) {
    p[!known] <- sum(count[known] * prop[known]) / denom
  } else {
    p[!known] <- if (all(count[!known] == 0)) 0 else NA_real_
  }
  count * p
}

linked <- linked %>%
  group_by(la_code, la_name, financial_year, half_year) %>%
  mutate(
    migrant_quit_dates = allocate_migrants(quit_dates_set, ethnicity,
                                          migrant_proportion),
    migrant_quits = allocate_migrants(successful_quits, ethnicity,
                                     migrant_proportion)
  ) %>%
  ungroup()

# Probabilities are conditional on the observed ethnicity-specific totals.
# The original percentages remain expected values, not observed counts.
linked <- linked %>%
  mutate(quit_migrant_probability = if_else(
    successful_quits > 0, migrant_quits / successful_quits,
    coalesce(migrant_proportion, 0)))

six_month_trial <- linked %>%
  group_by(la_code, la_name, financial_year, half_year) %>%
  summarise(
    invalid_counts = any(quit_dates_set < 0 | successful_quits < 0 |
                           successful_quits > quit_dates_set, na.rm = TRUE),
    migrant_quit_dates = sum(migrant_quit_dates),
    migrant_quits = sum(migrant_quits),
    .groups = "drop"
  ) %>%
  mutate(
    migrant_quit_dates = if_else(invalid_counts, NA_real_, migrant_quit_dates),
    migrant_quits = if_else(invalid_counts, NA_real_, migrant_quits),
    period = 2L * as.integer(substr(financial_year, 1, 4)) +
      if_else(half_year == "H1", 0L, 1L)
  )

write_csv(linked, file.path(out, "ethnicity_estimates.csv"))
write_csv(six_month_trial, file.path(out, "la_counts.csv"))

# 3. Calibrate the recent log-count model -------------------------------
pairs <- six_month_trial %>%
  group_by(la_code) %>%
  arrange(period, .by_group = TRUE) %>%
  mutate(baseline = lag(migrant_quits), followup = migrant_quits,
         consecutive = period - lag(period) == 1L) %>%
  ungroup() %>%
  filter(financial_year == "2025/26", consecutive,
         is.finite(baseline), is.finite(followup)) %>%
  mutate(baseline_adj = baseline + cc,
         log_baseline = log(baseline_adj),
         log_followup = log(followup + cc))

recent_model <- gls(
  log_followup ~ log_baseline + factor(half_year),
  weights = varPower(form = ~ baseline_adj),
  data = pairs, method = "REML"
)

# H2 intercept: assumes future control activity follows the latest
# historical transition. Variance estimated from both recent transitions.
a <- unname(coef(recent_model)["(Intercept)"] +
              coef(recent_model)["factor(half_year)H2"])
b <- unname(coef(recent_model)["log_baseline"])
s <- sigma(recent_model)
delta <- unname(coef(recent_model$modelStruct$varStruct,
                     unconstrained = FALSE))
weight_exp <- -2 * delta       # Fixed before each simulated trial

baseline_pool <- six_month_trial %>%
  filter(financial_year == "2025/26", half_year == "H2",
         is.finite(migrant_quits)) %>%
  arrange(la_code) %>%
  select(la_code, la_name, migrant_quits)

baseline_ethnicity <- linked %>%
  filter(financial_year == "2025/26", half_year == "H2") %>%
  semi_join(baseline_pool, by = "la_code") %>%
  arrange(la_code, ethnicity)
ethnicity_counts <- matrix(baseline_ethnicity$successful_quits,
                          nrow = nrow(baseline_pool), byrow = TRUE)
ethnicity_prob <- matrix(baseline_ethnicity$quit_migrant_probability,
                        nrow = nrow(baseline_pool), byrow = TRUE)
stopifnot(all(ethnicity_counts >= 0),
          all(between(ethnicity_prob, 0, 1)),
          max(abs(rowSums(ethnicity_counts * ethnicity_prob) -
                    baseline_pool$migrant_quits)) < 1e-8)

stopifnot(n_clusters %% 2L == 0L, n_clusters >= 8L,
          n_clusters <= nrow(baseline_pool),
          all(baseline_pool$migrant_quits > 0),
          all(is.finite(c(a, b, s, delta))),
          dropout_prob >= 0, dropout_prob < 1,
          retain_fraction > 0, retain_fraction <= 1)

parameters <- pairs %>%
  group_by(half_year) %>%
  summarise(n_la = n(), mean_baseline = mean(baseline),
            mean_followup = mean(followup),
            cor_log = cor(log_baseline, log_followup),
            residual_sd = sigma(lm(log_followup ~ log_baseline)),
            .groups = "drop")
print(parameters)
print(summary(recent_model))
print(summary(baseline_pool$migrant_quits))

write_csv(pairs, file.path(out, "calibration_pairs.csv"))
write_csv(parameters, file.path(out, "calibration_summary.csv"))
write_csv(baseline_pool, file.path(out, "baseline_pool.csv"))
write_csv(tibble(intercept_H2 = a, baseline_coef = b, sigma = s,
                 delta = delta, weight_exp = weight_exp, cc = cc,
                 mean_baseline = mean(baseline_pool$migrant_quits),
                 median_baseline = median(baseline_pool$migrant_quits),
                 n_clusters = n_clusters, dropout_prob = dropout_prob,
                 lower_rate_factor = migrant_factors[["lower_rate"]],
                 seed = seed, nsim = nsim,
                 candidate_pairs = n_candidate_pairs,
                 retain_fraction = retain_fraction, correction = correction),
          file.path(out, "parameters.csv"))

# 4. Randomisation -----------------------------------------------------
# Approximate the exact best-balanced 10% design using sampled unique
# complementary pairs. Each representative assigns cluster 1 to treatment.
# Select uniformly among retained pairs (including ties), then flip a fair coin.
allocate_constrained <- function(log_B) {
  n <- length(log_B)
  candidates <- replicate(n_candidate_pairs, {
    z <- integer(n)
    z[c(1L, 1L + sample.int(n - 1L, n / 2L - 1L))] <- 1L
    z
  })
  candidates <- t(unique(t(candidates)))
  score <- round(abs(2 * drop(crossprod(log_B, candidates)) -
                       sum(log_B)) / (n / 2), 12)
  threshold <- sort(score)[ceiling(retain_fraction * length(score))]
  eligible <- which(score <= threshold)
  z <- candidates[, eligible[sample.int(length(eligible), 1L)]]
  if (runif(1) < 0.5) z else 1L - z
}

# Generate the same baseline counts, potential control outcomes and
# dropout indicators for both designs and every true RR.
draw_trial <- function(migrant_factor = 1) {
  idx <- sample.int(nrow(baseline_pool), n_clusters, replace = FALSE)
  expected_B <- baseline_pool$migrant_quits[idx]
  counts <- ethnicity_counts[idx, , drop = FALSE]
  prob <- ethnicity_prob[idx, , drop = FALSE] * migrant_factor
  # Independent migrant status draws within each LA/ethnicity/period.
  # Uniform quantiles couple scenarios without changing their distributions.
  B <- rowSums(matrix(qbinom(runif(length(counts)), counts, prob),
                      nrow = n_clusters))
  log_B <- log(B + cc)
  # Retain the historical model on the ORIGINAL expected-count scale.
  # Do not insert a noisy or reduced B into the historical mean equation.
  expected_Y <- pmax(exp(a + b * log(expected_B + cc) +
                   rnorm(n_clusters, 0, s * (expected_B + cc)^delta)) - cc, 0)
  # Project ethnicity-specific all-person totals using the latest LA profile.
  # Random rounding preserves their expectations. Binomial thinning then
  # adds only the subgroup variation missing from fractional estimates.
  projected <- counts * (expected_Y / expected_B)
  future_counts <- floor(projected) +
    (matrix(runif(length(projected)), nrow = n_clusters) < (projected %% 1))
  Y0 <- rowSums(matrix(qbinom(runif(length(counts)), future_counts, prob),
                       nrow = n_clusters))
  list(B = B, log_B = log_B, Y0 = Y0,
       expected_Y = migrant_factor * expected_Y,
       effect_u = runif(n_clusters),
       unrestricted = sample(rep(0:1, each = n_clusters / 2L)),
       constrained = allocate_constrained(log_B),
       keep = runif(n_clusters) >= dropout_prob)
}

# 5. Analyse each simulated trial --------------------------------------
failed <- c(RR = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_)
get_effect <- function(fit) {
  beta <- unname(coef(fit)["T"])
  se <- unname(sqrt(diag(vcovHC(fit, type = "HC3")))["T"])
  df <- df.residual(fit)
  if (!is.finite(beta) || !is.finite(se) || se <= 0 || df <= 0) return(failed)
  crit <- qt(0.975, df)
  c(RR = exp(beta), lower = exp(beta - crit * se),
    upper = exp(beta + crit * se), p = 2 * pt(-abs(beta / se), df))
}

analyse <- function(z, design, RR) {
  T <- z[[design]]
  baseline_log <- if (correction == "always" || any(z$B == 0)) {
    log(z$B + cc)
  } else log(z$B)
  dat <- tibble(B = z$B, log_B = baseline_log, T = T,
                # Added intervention quits are Poisson, with conditional
                # mean (RR - 1) * expected control quits. This gives an
                # arithmetic mean count ratio RR without multiplying and
                # rounding a realised small count.
                Y = z$Y0 + T * qpois(z$effect_u, (RR - 1) * z$expected_Y)) %>%
    filter(z$keep) %>%
    mutate(log_Y = if (correction == "always" || any(Y == 0)) {
      log(Y + cc)
    } else log(Y))
  if (min(sum(dat$T == 0), sum(dat$T == 1)) < 2 || nrow(dat) <= 3)
    return(rbind(unweighted = failed, inverse_variance = failed,
                 negative_binomial = failed))

  fit_lm <- function(w) {
    # Algebraically identical to lm + sandwich::vcovHC(type = "HC3"),
    # avoiding formula/model-frame overhead in repeated tiny regressions.
    tryCatch({
      X <- cbind(1, dat$T, dat$log_B)
      A <- solve(crossprod(X, w * X))
      beta <- drop(A %*% crossprod(X, w * dat$log_Y))
      h <- w * rowSums((X %*% A) * X)
      u <- w * (dat$log_Y - drop(X %*% beta)) / (1 - h)
      V <- A %*% crossprod(X, u^2 * X) %*% A
      se <- sqrt(V[2, 2])
      df <- nrow(X) - ncol(X)
      if (!is.finite(se) || se <= 0) return(failed)
      crit <- qt(.975, df)
      c(RR = exp(beta[2]), lower = exp(beta[2] - crit * se),
        upper = exp(beta[2] + crit * se),
        p = 2 * pt(-abs(beta[2] / se), df))
    }, error = function(e) failed)
  }
  fit_nb <- function() {
    tryCatch({
      fit <- suppressWarnings(MASS::glm.nb(Y ~ T + log_B, data = dat,
                                 control = glm.control(maxit = 100)))
      if (!isTRUE(fit$converged) || !is.null(fit$th.warn)) return(failed)
      ans <- get_effect(fit)
      if (all(is.finite(ans))) ans else failed
    }, error = function(e) failed)
  }

  rbind(unweighted = fit_lm(rep(1, nrow(dat))),
        inverse_variance = fit_lm((dat$B + cc)^weight_exp),
        negative_binomial = fit_nb())
}

simulate_trial <- function(z, RR) {
  rbind(analyse(z, "unrestricted", RR), analyse(z, "constrained", RR))
}

# 6. Generate trials and estimate power --------------------------------
# Power is over ALL trials; coverage and mean estimates are over fitted trials.
get_mde <- function(rr, p, target = target_power) {
  i <- order(rr)
  rr <- rr[i]
  p <- isoreg(rr, p[i])$yf
  j <- which(p >= target)[1]
  if (is.na(j)) return(NA_real_)
  if (j == 1L) return(rr[1])
  rr[j - 1L] + (target - p[j - 1L]) *
    (rr[j] - rr[j - 1L]) / (p[j] - p[j - 1L])
}

if (run_power) {
  trial_cache <- new.env(parent = emptyenv())
  cl <- NULL
  if (workers > 1L) {
    cl <- parallel::makeCluster(workers)
    parallel::clusterEvalQ(cl, suppressPackageStartupMessages({
      library(dplyr); library(tibble); library(sandwich)
    }))
    parallel::clusterExport(cl, c("simulate_trial", "analyse", "get_effect",
                                  "failed", "correction", "cc", "weight_exp"))
  }
  run_scenario <- function(scenario, migrant_factor, rr_grid) {
    set.seed(seed)
    if (exists(scenario, envir = trial_cache, inherits = FALSE)) {
      trials <- get(scenario, envir = trial_cache)
    } else {
      message("Generating ", nsim, " trials: ", scenario)
      trials <- replicate(nsim, draw_trial(migrant_factor), simplify = FALSE)
      assign(scenario, trials, envir = trial_cache)
    }
    if (!is.null(cl)) parallel::clusterExport(cl, "trials", envir = environment())
    balance <- map_dfr(c("unrestricted", "constrained"), function(design) {
      imbalance <- vapply(trials, function(z) {
        abs(mean(z$log_B[z[[design]] == 1]) - mean(z$log_B[z[[design]] == 0]))
      }, numeric(1))
      tibble(scenario = scenario, design = design,
             mean_abs_imbalance = mean(imbalance),
             p95_abs_imbalance = unname(quantile(imbalance, 0.95)))
    })
    count_summary <- tibble(scenario = scenario, migrant_factor = migrant_factor,
      mean_baseline = mean(vapply(trials, function(z) mean(z$B), numeric(1))),
      mean_control_followup = mean(vapply(trials, function(z) mean(z$Y0), numeric(1))),
      zero_baseline_fraction = mean(vapply(trials, function(z) mean(z$B == 0), numeric(1))),
      zero_followup_fraction = mean(vapply(trials, function(z) mean(z$Y0 == 0), numeric(1))))
    power <- map_dfr(rr_grid, function(rr) {
      message(scenario, ": RR = ", sprintf("%.6f", rr))
      if (is.null(cl)) {
        sims <- simplify2array(lapply(trials, simulate_trial, RR = rr))
      } else {
        chunks <- split(seq_len(nsim), rep(seq_len(workers * 2L), length.out = nsim))
        ans <- parallel::parLapply(cl, chunks, function(ii, rr) {
          simplify2array(lapply(trials[ii], simulate_trial, RR = rr))
        }, rr = rr)
        sims <- array(unlist(ans, use.names = FALSE), dim = c(6L, 4L, nsim))
      }
      p <- sims[, 4, ]
      est <- sims[, 1, ]
      lower <- sims[, 2, ]
      upper <- sims[, 3, ]
      power <- rowSums(p < 0.05, na.rm = TRUE) / nsim
      # Report the geometric mean across fitted trial estimates at RR=1.38.
      # Keep mean_RR below as the arithmetic mean for the full power CSV.
      if (scenario == "main" && abs(rr - 1.38) < 1e-10) {
        write_csv(tibble(scenario = scenario, true_RR = rr,
          design = rep(c("unrestricted", "constrained"), each = 3),
          method = rep(c("unweighted", "inverse_variance", "negative_binomial"), 2),
          arithmetic_mean_RR = rowMeans(est, na.rm = TRUE),
          geometric_mean_RR = exp(rowMeans(log(est), na.rm = TRUE))),
          file.path(out, "rr_summary.csv"))
      }
      tibble(scenario = scenario, migrant_factor = migrant_factor, true_RR = rr,
        design = rep(c("unrestricted", "constrained"), each = 3),
        method = rep(c("unweighted", "inverse_variance", "negative_binomial"), 2),
        power = power, mcse = sqrt(power * (1 - power) / nsim),
        mean_RR = rowMeans(est, na.rm = TRUE),
        coverage = rowMeans(lower <= rr & upper >= rr, na.rm = TRUE),
        failure_rate = rowMeans(is.na(p)))
    })
    list(power = power, balance = balance, counts = count_summary)
  }

  # Main-analysis MDE: 30 clusters, original expected migrant representation,
  # now with the additional integer-count variation.
  main <- run_scenario("main", migrant_factors[["main"]], RR_grid)
  power_results <- main$power
  mde <- power_results %>% group_by(scenario, design, method) %>%
    summarise(MDE_RR_90 = get_mde(true_RR, power), .groups = "drop") %>%
    mutate(MDE_increase_pct = 100 * (MDE_RR_90 - 1))
  write_csv(power_results, file.path(out, "power.csv"))
  write_csv(mde, file.path(out, "mde.csv"))
  reference_RR <- mde %>%
    filter(design == "constrained", method == "inverse_variance") %>%
    pull(MDE_RR_90)
  stopifnot(length(reference_RR) == 1L, is.finite(reference_RR))

  # Evaluate BOTH scenarios at this EXACT RR, rather than rounding it or
  # finding a different MDE for the sensitivity scenario.
  reference_main <- run_scenario("main", migrant_factors[["main"]], reference_RR)
  lower <- run_scenario("lower_rate", migrant_factors[["lower_rate"]],
                        c(1, reference_RR))
  if (!is.null(cl)) parallel::stopCluster(cl)
  power_results <- bind_rows(main$power, reference_main$power, lower$power) %>%
    distinct(scenario, true_RR, design, method, .keep_all = TRUE)
  sensitivity <- power_results %>%
    filter(near(true_RR, reference_RR)) %>%
    mutate(reference = "30-cluster main constrained weighted ANCOVA MDE",
           expected_mean_baseline = mean(baseline_pool$migrant_quits) * migrant_factor)
  write_csv(power_results, file.path(out, "power.csv"))
  write_csv(sensitivity, file.path(out, "sensitivity.csv"))
  write_csv(bind_rows(main$balance, lower$balance),
            file.path(out, "randomisation_balance.csv"))
  write_csv(bind_rows(main$counts, lower$counts), file.path(out, "simulated_counts.csv"))
  print(mde, n = Inf)
  print(sensitivity, width = Inf)

  power_plot <- ggplot(main$power, aes(true_RR, power, colour = method)) +
    geom_line() + geom_point() +
    geom_hline(yintercept = target_power, linetype = 2) +
    facet_wrap(~ design) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
    theme_bw() +
    labs(x = "True ratio of quit counts (RR)", y = "Power (30 clusters)",
         colour = "Analysis")
  ggsave(file.path(out, "power_curves.png"), power_plot, width = 9, height = 5, dpi = 300)
}

# 7. Exact audit: 30 clusters, retaining the best-balanced 10% ------------
if (run_audit) {
  # Exact balanced allocation audit, using complementary representatives.
  # Split the bit masks into two halves and use prefix sums for pair counts.
  # This avoids constructing a 7.8-million-by-30 allocation matrix.
  exact_allocation_audit <- function(x, fraction = 0.1, example_path = NULL) {
    n <- length(x)
    stopifnot(n %% 2 == 0, n <= 30, n >= 4)
    h <- n / 2L
    small_masks <- 0:(2^h - 1L)
    bits <- vapply(0:(h - 1L), function(j)
      as.integer(bitwAnd(small_masks, bitwShiftL(1L, j)) != 0L), integer(length(small_masks)))
    ones <- rowSums(bits)
    groups <- lapply(seq_len(h), function(k) {
      li <- which(ones == k & bits[, 1] == 1L)
      ri <- which(ones == h - k)
      if (!length(li) || !length(ri)) return(NULL)
      rs <- drop(bits[ri, , drop = FALSE] %*% x[(h + 1L):n])
      ord <- order(rs, small_masks[ri])
      list(li = li, ri = ri[ord],
           ls = drop(bits[li, , drop = FALSE] %*% x[seq_len(h)]), rs = rs[ord])
    })
    groups <- Filter(Negate(is.null), groups)
    nrep <- as.integer(choose(n - 1, h - 1))
    score <- numeric(nrep)
    total <- sum(x)
    at <- 0L
    for (g in groups) {
      for (start in seq(1L, length(g$ls), by = 256L)) {
        ii <- start:min(start + 255L, length(g$ls))
        v <- round(abs(2 * as.vector(outer(g$ls[ii], g$rs, "+")) - total) / h, 12)
        score[at + seq_along(v)] <- v
        at <- at + length(v)
      }
    }
    stopifnot(at == nrep)
    kth <- ceiling(fraction * nrep)
    threshold <- sort(score, partial = kth)[kth]
    eligible <- score <= threshold
    m <- sum(eligible)
    diagnostics <- c(possible_allocations = 2 * nrep,
      eligible_allocations = 2 * m, retained_fraction = m / nrep,
      threshold = threshold, mean_abs_imbalance_unrestricted = mean(score),
      mean_abs_imbalance_constrained = mean(score[eligible]),
      p95_abs_imbalance_unrestricted = unname(quantile(score, .95)),
      p95_abs_imbalance_constrained = unname(quantile(score[eligible], .95)))
    rm(score, eligible)
    invisible(gc())

    count_one <- numeric(n)
    count_both <- matrix(0, n, n)
    ij_right <- which(upper.tri(matrix(0, h, h)), arr.ind = TRUE)
    m_check <- 0
    if (!is.null(example_path)) {
      con <- gzfile(example_path, "wt")
      on.exit(close(con), add = TRUE)
      writeLines("mask", con)
    }
    for (g in groups) {
      L <- bits[g$li, , drop = FALSE]
      R <- bits[g$ri, , drop = FALSE]
      # R sums are sorted. Eligible R masks form an interval for each L mask.
      # Half a score-rounding unit includes ties; boundary checks below use
      # exactly the same rounded comparison as the exhaustive score vector.
      radius <- h * (threshold + 0.5e-12) / 2
      lo <- findInterval(total / 2 - g$ls - radius, g$rs, left.open = TRUE)
      hi <- findInterval(total / 2 - g$ls + radius, g$rs)
      score_at <- function(i, j) round(abs(2 * (g$ls[i] + g$rs[j]) - total) / h, 12)
      for (i in seq_along(lo)) {
        if (lo[i] > 0 && score_at(i, lo[i]) <= threshold) lo[i] <- lo[i] - 1L
        if (lo[i] < length(g$rs) && score_at(i, lo[i] + 1L) > threshold && hi[i] > lo[i])
          lo[i] <- lo[i] + 1L
        if (hi[i] < length(g$rs) && score_at(i, hi[i] + 1L) <= threshold) hi[i] <- hi[i] + 1L
        if (hi[i] > 0 && score_at(i, hi[i]) > threshold && hi[i] > lo[i]) hi[i] <- hi[i] - 1L
      }
      w <- pmax(hi - lo, 0L)
      m_check <- m_check + sum(w)
      prefix <- rbind(0, apply(R, 2, cumsum))
      right_ones <- prefix[hi + 1L, , drop = FALSE] - prefix[lo + 1L, , drop = FALSE]
      count_one[seq_len(h)] <- count_one[seq_len(h)] + colSums(L * w)
      count_one[(h + 1L):n] <- count_one[(h + 1L):n] + colSums(right_ones)
      count_both[seq_len(h), seq_len(h)] <-
        count_both[seq_len(h), seq_len(h)] + crossprod(L, L * w)
      cross <- crossprod(L, right_ones)
      count_both[seq_len(h), (h + 1L):n] <- count_both[seq_len(h), (h + 1L):n] + cross
      count_both[(h + 1L):n, seq_len(h)] <- count_both[(h + 1L):n, seq_len(h)] + t(cross)
      right_both <- diag(colSums(right_ones), h)
      for (j in seq_len(nrow(ij_right))) {
        ij <- ij_right[j, ]
        cp <- c(0, cumsum(R[, ij[1]] * R[, ij[2]]))
        v <- sum(cp[hi + 1L] - cp[lo + 1L])
        right_both[ij[1], ij[2]] <- right_both[ij[2], ij[1]] <- v
      }
      count_both[(h + 1L):n, (h + 1L):n] <- count_both[(h + 1L):n, (h + 1L):n] + right_both
      if (!is.null(example_path)) {
        masks <- unlist(lapply(which(w > 0), function(i) {
          small_masks[g$li[i]] + 2^h * small_masks[g$ri[seq.int(lo[i] + 1L, hi[i])]]
        }), use.names = FALSE)
        writeLines(as.character(masks), con)
      }
    }
    stopifnot(m_check == m)
    same <- (m - outer(count_one, count_one, "+") + 2 * count_both) / m
    marginal <- rep(0.5, n)  # Exact by complementary symmetry, not an estimate.
    ij <- which(upper.tri(same), arr.ind = TRUE)
    pair_p <- same[ij]
    stopifnot(all(diag(same) == 1), all(pair_p >= 0 & pair_p <= 1))
    diagnostics <- c(diagnostics, min_marginal = .5, max_marginal = .5,
      min_pairwise_same = min(pair_p), max_pairwise_same = max(pair_p),
      deterministic_pairs = sum(pair_p == 0 | pair_p == 1))
    list(diagnostics = as_tibble_row(diagnostics), marginal = marginal,
         pairwise = tibble(i = ij[, 1], j = ij[, 2], p_same_arm = pair_p))
  }

  # Run both count scenarios on the same 20 reproducibly selected LA sets.
  audit_pool <- baseline_pool %>% arrange(la_code)
  audit <- list()
  for (scenario in names(migrant_factors)) {
    for (i in seq_len(n_audit_sets)) {
      message("Exact allocation audit: ", scenario, ", set ", i)
      ranks <- vapply(paste0(i, ":", audit_pool$la_code), function(x)
        digest::digest(x, algo = "sha256", serialize = FALSE), character(1))
      idx <- sort(order(ranks)[seq_len(n_clusters)])
      set.seed(seed + 100000L + i)
      u <- matrix(runif(length(idx) * ncol(ethnicity_counts)), nrow = length(idx))
      B <- rowSums(matrix(qbinom(u, ethnicity_counts[idx, , drop = FALSE],
                     ethnicity_prob[idx, , drop = FALSE] * migrant_factors[[scenario]]),
                     nrow = length(idx)))
      d <- audit_pool[idx, ] %>% mutate(scenario = scenario, set_id = i,
                                       position = row_number(), baseline_quits = B)
      example <- if (scenario == "main" && i == 1L)
        file.path(out, "example_allocations.csv.gz") else NULL
      ans <- exact_allocation_audit(log(B + cc), retain_fraction, example)
      audit[[length(audit) + 1L]] <- list(
        diagnostics = bind_cols(tibble(scenario = scenario, set_id = i), ans$diagnostics),
        sets = select(d, scenario, set_id, position, la_code, la_name, baseline_quits),
        marginal = tibble(scenario = scenario, set_id = i, la_code = d$la_code,
                          p_intervention = ans$marginal),
        pairwise = tibble(scenario = scenario, set_id = i,
          la_1 = d$la_code[ans$pairwise$i], la_2 = d$la_code[ans$pairwise$j],
          p_same_arm = ans$pairwise$p_same_arm))
    }
  }
  write_csv(map_dfr(audit, "diagnostics"), file.path(out, "allocation_audit.csv"))
  write_csv(map_dfr(audit, "sets"), file.path(out, "audit_sets.csv"))
  write_csv(map_dfr(audit, "marginal"), file.path(out, "marginal_probabilities.csv"))
  write_csv(map_dfr(audit, "pairwise"), file.path(out, "pairwise_probabilities.csv"))
}
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
if (run_power && run_audit) source("reports.R")
