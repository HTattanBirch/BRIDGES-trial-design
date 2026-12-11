# BRIDGES: sample size and randomisation audit
# Run from the repository root. All inputs are in data/.
# This script reproduces the supplied power run and audits the allocation space.
# install.packages(c("tidyverse", "nlme", "sandwich", "MASS", "digest"))

library(tidyverse)
library(nlme)
library(sandwich)

# 1. Settings ----------------------------------------------------------
seed <- 1995
nsim <- 10000L
n_clusters <- 26L             # Number randomised (must be even)
dropout_prob <- 0              # Optional independent cluster outcome loss
RR_grid <- sort(unique(round(c(
  1,
  seq(1.10, 1.25, by = 0.05),
  seq(1.30, 1.40, by = 0.02),
  seq(1.45, 1.60, by = 0.05)
), 2)))
target_power <- 0.90
cc <- 0.5
# "always" reproduces the uploaded run; "if_zero" matches the draft SAP.
# The historical generating model, weights and balance score retain +0.5.
correction <- "always"
run_power <- TRUE
run_audit <- TRUE
n_audit_sets <- 20L
n_candidate_pairs <- 1000L    # Complementary allocation pairs per trial
retain_fraction <- 0.10

out <- if (correction == "always" && n_clusters == 26L && dropout_prob == 0) {
  "results"
} else {
  file.path("results", paste0("n", n_clusters, "_drop", dropout_prob, "_", correction))
}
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

stopifnot(n_clusters %% 2L == 0L, n_clusters >= 8L,
          n_clusters <= nrow(baseline_pool),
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
draw_trial <- function() {
  B <- round(sample(baseline_pool$migrant_quits, n_clusters,
                    replace = FALSE))
  log_B <- log(B + cc)
  Y0 <- pmax(exp(a + b * log_B +
                   rnorm(n_clusters, 0, s * (B + cc)^delta)) - cc, 0)
  list(B = B, log_B = log_B, Y0 = Y0,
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
                Y = round(z$Y0 * RR^T)) %>%
    filter(z$keep) %>%
    mutate(log_Y = if (correction == "always" || any(Y == 0)) {
      log(Y + cc)
    } else log(Y))
  if (min(sum(dat$T == 0), sum(dat$T == 1)) < 2 || nrow(dat) <= 3)
    return(rbind(unweighted = failed, inverse_variance = failed,
                 negative_binomial = failed))

  fit_lm <- function(w) {
    tryCatch(get_effect(lm(log_Y ~ T + log_B, data = dat, weights = w)),
             error = function(e) failed)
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
if (run_power) {
  set.seed(seed)
  trials <- replicate(nsim, draw_trial(), simplify = FALSE)

  balance <- map_dfr(c("unrestricted", "constrained"), function(design) {
    imbalance <- vapply(trials, function(z) {
      abs(mean(z$log_B[z[[design]] == 1]) - mean(z$log_B[z[[design]] == 0]))
    }, numeric(1))
    tibble(design = design, mean_abs_imbalance = mean(imbalance),
           p95_abs_imbalance = unname(quantile(imbalance, 0.95)))
  })
  print(balance)
  write_csv(balance, file.path(out, "randomisation_balance.csv"))

  # Primary power denominator = ALL simulated trials, including failed fits.
  # Both designs use identical simulated LAs and potential outcomes.
  power_results <- map_dfr(RR_grid, function(rr) {
    message("Simulating RR = ", sprintf("%.2f", rr))
    sims <- simplify2array(lapply(trials, simulate_trial, RR = rr))
    # 6 methods x 4 statistics x nsim
    p <- sims[, 4, ]
    est <- sims[, 1, ]
    lower <- sims[, 2, ]
    upper <- sims[, 3, ]
    power <- rowSums(p < 0.05, na.rm = TRUE) / nsim
    tibble(true_RR = rr,
           design = rep(c("unrestricted", "constrained"), each = 3),
           method = rep(c("unweighted", "inverse_variance", "negative_binomial"), 2),
           power = power,
           mcse = sqrt(power * (1 - power) / nsim),
           mean_RR = rowMeans(est, na.rm = TRUE),
           coverage = rowMeans(lower <= rr & upper >= rr, na.rm = TRUE),
           failure_rate = rowMeans(is.na(p)))
  })

# 7. Minimum detectable RR at 90% power ---------------------------------
  # Monotone (isotonic) power curve, with linear interpolation at first crossing.
  # Return NA, rather than extrapolating, if the grid does not reach target.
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

  mde <- power_results %>%
    group_by(design, method) %>%
    summarise(MDE_RR_90 = get_mde(true_RR, power), .groups = "drop") %>%
    mutate(MDE_increase_pct = 100 * (MDE_RR_90 - 1))

  print(mde, n = Inf)
  print(filter(power_results, near(true_RR, 1)), width = Inf)
  print(filter(power_results, near(true_RR, 1.36)), width = Inf)
  print(power_results %>% select(true_RR, design, method, power) %>%
          pivot_wider(names_from = c(design, method), values_from = power),
        n = Inf, width = Inf)

  power_plot <- ggplot(power_results, aes(true_RR, power, colour = method)) +
    geom_line() + geom_point() +
    geom_hline(yintercept = target_power, linetype = 2) +
    facet_wrap(~ design) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
    theme_bw() +
    labs(x = "True ratio of quit counts (RR)", y = "Power",
         colour = "Analysis")
  print(power_plot)

  write_csv(power_results, file.path(out, "power.csv"))
  write_csv(mde, file.path(out, "mde.csv"))
  ggsave(file.path(out, "power_curves.png"), power_plot, width = 9, height = 5, dpi = 300)
}

# 8. Exact audit of the covariate-constrained allocation space ----------
# Audit 20 reproducibly selected sets of 26 LAs from the actual historical
# pool. Each set contains 26 distinct LAs. Sets may overlap.
# Complementary allocations have identical balance scores. Enumerate only
# representatives assigning position 1 to intervention, then include their
# complements. An allocation is encoded as a 26-bit integer (mask).
# The split into two 13-bit halves avoids a huge combn matrix.
if (run_audit) {
  audit_n <- 26L
  audit_pool <- baseline_pool %>% arrange(la_code)
  bit <- bitwShiftL(1L, 0:25)
  small_masks <- 0:8191
  bits13 <- sapply(0:12, function(j) {
    as.integer(bitwAnd(small_masks, bitwShiftL(1L, j)) != 0L)
  })
  n_ones <- rowSums(bits13)
  masks <- unlist(lapply(1:13, function(k) {
    left <- small_masks[n_ones == k & bits13[, 1] == 1L]
    right <- small_masks[n_ones == 13L - k]
    as.vector(outer(left, right * 8192L, "+"))
  }), use.names = FALSE)
  masks <- as.integer(masks)
  stopifnot(length(masks) == choose(25, 12))
  lo <- bitwAnd(masks, 8191L) + 1L
  hi <- bitwShiftR(masks, 13L) + 1L

  audit_one <- function(i) {
    # SHA-256 ranks give fixed illustrative samples, independent of RNG
    # changes. This is NOT the live trial allocation seed or mechanism.
    ranks <- vapply(paste0(i, ":", audit_pool$la_code), function(x) {
      digest::digest(x, algo = "sha256", serialize = FALSE)
    }, character(1))
    d <- audit_pool[sort(order(ranks)[seq_len(audit_n)]), ] %>%
      mutate(set_id = i, position = row_number(),
             baseline_quits = round(migrant_quits))
    x <- log(d$baseline_quits + cc)
    half1 <- drop(bits13 %*% x[1:13])
    half2 <- drop(bits13 %*% x[14:26])
    score <- round(abs(2 * (half1[lo] + half2[hi]) - sum(x)) / 13, 12)
    kth <- ceiling(retain_fraction * length(score))
    threshold <- sort(score, partial = kth)[kth]
    eligible <- score <= threshold
    accepted <- masks[eligible]
    m <- length(accepted)

    # Each row is a representative allocation; its complement is implicit.
    Z <- sapply(bit, function(b) as.numeric(bitwAnd(accepted, b) != 0L))
    ones <- colSums(Z)
    marginal <- (ones + (m - ones)) / (2 * m)
    same <- (m - outer(ones, ones, "+") + 2 * crossprod(Z)) / m
    ij <- which(upper.tri(same), arr.ind = TRUE)
    pair_p <- same[ij]
    stopifnot(all(marginal == 0.5), all(diag(same) == 1))

    if (i == 1L) {
      write_csv(tibble(mask = sort(accepted)),
                file.path(out, "example_allocations.csv.gz"))
    }
    list(
      diagnostics = tibble(
        set_id = i, possible_allocations = 2 * length(score),
        eligible_allocations = 2 * m, retained_fraction = mean(eligible),
        threshold = threshold,
        mean_abs_imbalance_unrestricted = mean(score),
        mean_abs_imbalance_constrained = mean(score[eligible]),
        p95_abs_imbalance_unrestricted = unname(quantile(score, .95)),
        p95_abs_imbalance_constrained = unname(quantile(score[eligible], .95)),
        min_marginal = min(marginal), max_marginal = max(marginal),
        min_pairwise_same = min(pair_p), max_pairwise_same = max(pair_p),
        deterministic_pairs = sum(pair_p == 0 | pair_p == 1)),
      sets = select(d, set_id, position, la_code, la_name, baseline_quits),
      marginal = tibble(set_id = i, la_code = d$la_code,
                        p_intervention = marginal),
      pairwise = tibble(set_id = i, la_1 = d$la_code[ij[, 1]],
                        la_2 = d$la_code[ij[, 2]], p_same_arm = pair_p))
  }

  audit <- lapply(seq_len(n_audit_sets), function(i) {
    message("Auditing allocation set ", i)
    audit_one(i)
  })
  diagnostics <- map_dfr(audit, "diagnostics")
  write_csv(diagnostics, file.path(out, "allocation_audit.csv"))
  write_csv(map_dfr(audit, "sets"), file.path(out, "audit_sets.csv"))
  write_csv(map_dfr(audit, "marginal"), file.path(out, "marginal_probabilities.csv"))
  write_csv(map_dfr(audit, "pairwise"), file.path(out, "pairwise_probabilities.csv"))
  print(diagnostics, width = Inf)

  # Decode an example allocation (and its complementary allocation):
  # m <- read_csv(file.path(out, "example_allocations.csv.gz"),
  #               show_col_types = FALSE)$mask[1]
  # z <- as.integer(bitwAnd(as.integer(m), bit) != 0L)
  # rbind(z, 1L - z)
  # Positions correspond to set_id == 1 in audit_sets.csv.
}

writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
