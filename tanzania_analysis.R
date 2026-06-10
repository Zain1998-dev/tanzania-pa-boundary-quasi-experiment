# ============================================================
# Tanzania protected-area drought resilience analysis
# ============================================================
#
# What this script does:
# - Loads RDS bundle.
# - Runs the main matched boundary-event DiD models.
# - Runs bandwidth sensitivity.
# - Runs covariate continuity checks.
# - Runs randomization inference.
# - Runs severe-decline models.
# - Runs QTE/tail-shift tests.
# - Prints all results.
# - Shows plots .
#
# -----------------------------
# 0. Package setup
# -----------------------------

required_packages <- c("data.table", "fixest")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Missing required package(s): ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them first with:\ninstall.packages(c('data.table', 'fixest'))"
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})

setFixest_nthreads(0)
set.seed(20260610)

RI_REPS <- 2000L
QTE_BOOT_REPS <- 500L

# -----------------------------
# 1. Use already-loaded data
# -----------------------------

if (!exists("tanzania")) {
  stop(
    "Object `tanzania` was not found in the R environment. ",
    "Load your RDS first, for example:\n",
    "tanzania <- readRDS('path/to/tanzania_data.rds')"
  )
}

if (!is.list(tanzania)) {
  stop("Object `tanzania` must be the list loaded from the RDS file.")
}


needed_data <- c(
  "pair_event_metric_long",
  "pair_differences",
  "match_pairs",
  "matched_points",
  "match_balance",
  "match_balance_summary",
  "match_summary",
  "event_counts"
)

missing_data <- setdiff(needed_data, names(tanzania$data))
if (length(missing_data) > 0) {
  stop("The RDS bundle is missing required object(s): ", paste(missing_data, collapse = ", "))
}

pair_data <- as.data.table(tanzania$data$pair_event_metric_long)
pair_diff <- as.data.table(tanzania$data$pair_differences)
match_pairs <- as.data.table(tanzania$data$match_pairs)
matched_points <- as.data.table(tanzania$data$matched_points)
balance_full <- as.data.table(tanzania$data$match_balance)
balance_summary <- as.data.table(tanzania$data$match_balance_summary)
match_summary <- as.data.table(tanzania$data$match_summary)
event_counts <- as.data.table(tanzania$data$event_counts)

pair_data[, `:=`(
  pair_id = as.character(pair_id),
  site_pid = as.character(site_pid),
  pid = as.character(pid),
  inside = as.integer(inside),
  site_event = as.character(site_event),
  pair_event = as.character(pair_event),
  outcome = tolower(as.character(outcome)),
  metric = as.character(metric),
  metric_value = as.numeric(metric_value)
)]

pair_diff[, `:=`(
  site_pid = as.character(site_pid),
  pair_id = as.character(pair_id),
  site_event = as.character(site_event),
  outcome = tolower(as.character(outcome)),
  metric = as.character(metric),
  pair_diff = as.numeric(pair_diff)
)]

match_pairs[, `:=`(
  pair_id = as.character(pair_id),
  site_pid = as.character(site_pid),
  inside_pid = as.character(inside_pid),
  outside_pid = as.character(outside_pid),
  dist_bin_500 = as.character(dist_bin_500),
  tree_bin = as.character(tree_bin)
)]

matched_points[, `:=`(
  pid = as.character(pid),
  site_pid = as.character(site_pid),
  inside = as.integer(inside)
)]

# -----------------------------
# 2. Formatting helpers
# -----------------------------

fmt <- function(x, digits = 6) {
  ifelse(is.na(x), NA_character_, sprintf(paste0("%.", digits, "f"), x))
}

fmt_signed <- function(x, digits = 6) {
  ifelse(is.na(x), NA_character_, sprintf(paste0("%+.", digits, "f"), x))
}

fmt_p <- function(p) {
  ifelse(is.na(p), NA_character_, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

stars <- function(p) {
  ifelse(
    is.na(p),
    "",
    ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ifelse(p < 0.1, ".", ""))))
  )
}

weighted_quantile <- function(x, w = NULL, probs) {
  ok <- is.finite(x)
  if (is.null(w)) w <- rep(1, length(x))
  ok <- ok & is.finite(w) & w > 0
  x <- x[ok]
  w <- w[ok]
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  cw <- cumsum(w) / sum(w)
  vapply(probs, function(p) x[which(cw >= p)[1]], numeric(1))
}

coef_inside <- function(model) {
  ct <- as.data.table(coeftable(model), keep.rownames = "term")
  setnames(ct, names(ct)[2:5], c("estimate", "std_error", "statistic", "p_value"))
  ct[term == "inside"]
}

coef_named <- function(model, term_name) {
  ct <- as.data.table(coeftable(model), keep.rownames = "term")
  setnames(ct, names(ct)[2:5], c("estimate", "std_error", "statistic", "p_value"))
  ct[term == term_name]
}

print_section <- function(title) {
  cat("\n============================================================\n")
  cat(title, "\n", sep = "")
  cat("============================================================\n")
  flush.console()
}

as_print_table <- function(dt, numeric_digits = 6) {
  out <- copy(dt)
  for (nm in names(out)) {
    if (is.numeric(out[[nm]])) {
      if (grepl("p.value|p_value|p-value|p_value|p$", nm, ignore.case = TRUE)) {
        out[, (nm) := fmt_p(get(nm))]
      } else {
        out[, (nm) := fmt(get(nm), numeric_digits)]
      }
    }
  }
  out
}

# -----------------------------
# 3. Main DiD model
# -----------------------------

run_main_did <- function(outcome_name, metric_name) {
  d <- pair_data[
    outcome == outcome_name &
      metric == metric_name &
      is.finite(metric_value)
  ]
  
  model <- feols(
    metric_value ~ inside | pair_event,
    data = d,
    cluster = ~site_pid,
    warn = FALSE,
    notes = FALSE
  )
  
  ct <- coef_inside(model)
  data.table(
    Outcome = toupper(outcome_name),
    Test = metric_name,
    Estimate = ct$estimate,
    SE = ct$std_error,
    P_value = ct$p_value,
    Stars = stars(ct$p_value),
    Observations = nobs(model),
    Pair_events = uniqueN(d$pair_event),
    Site_clusters = uniqueN(d$site_pid),
    Inside_mean = mean(d[inside == 1]$metric_value, na.rm = TRUE),
    Outside_mean = mean(d[inside == 0]$metric_value, na.rm = TRUE)
  )
}

main_table <- rbindlist(list(
  run_main_did("ndvi", "pretrend"),
  run_main_did("ndvi", "resistance"),
  run_main_did("evi", "pretrend"),
  run_main_did("evi", "resistance")
))

# -----------------------------
# 4. Bandwidth sensitivity
# -----------------------------

band_lookup <- data.table(
  dist_bin_500 = c("0_500", "500_1000", "1000_1500", "1500_2000"),
  max_dist_m = c(500L, 1000L, 1500L, 2000L)
)

match_pairs_bw <- merge(match_pairs, band_lookup, by = "dist_bin_500", all.x = TRUE)
pair_data_bw <- merge(
  pair_data,
  match_pairs_bw[, .(pair_id, dist_bin_500, max_dist_m, tree_bin, match_distance)],
  by = "pair_id",
  all.x = TRUE
)

run_bandwidth <- function(bw, outcome_name, metric_name) {
  d <- pair_data_bw[
    max_dist_m <= bw &
      outcome == outcome_name &
      metric == metric_name &
      is.finite(metric_value)
  ]
  
  model <- feols(
    metric_value ~ inside | pair_event,
    data = d,
    cluster = ~site_pid,
    warn = FALSE,
    notes = FALSE
  )
  
  ct <- coef_inside(model)
  data.table(
    Bandwidth_m = bw,
    Outcome = toupper(outcome_name),
    Metric = metric_name,
    Estimate = ct$estimate,
    SE = ct$std_error,
    P_value = ct$p_value,
    Stars = stars(ct$p_value),
    Observations = nobs(model),
    Pair_events = uniqueN(d$pair_event),
    Site_clusters = uniqueN(d$site_pid)
  )
}

bandwidth_table <- rbindlist(lapply(c(500L, 1000L, 1500L, 2000L), function(bw) {
  rbindlist(list(
    run_bandwidth(bw, "ndvi", "pretrend"),
    run_bandwidth(bw, "ndvi", "resistance"),
    run_bandwidth(bw, "evi", "pretrend"),
    run_bandwidth(bw, "evi", "resistance")
  ))
}))

# -----------------------------
# 5. Covariate continuity
# -----------------------------

covariates <- c(
  "abs_dist_m",
  "treecover2000",
  "elevation_m",
  "slope_deg",
  "agb",
  "bgb",
  "mean_rainfall_mm",
  "mean_temp_c"
)

point_cov <- matched_points[, c("pid", "site_pid", "inside", covariates), with = FALSE]

inside_cov <- merge(
  match_pairs[, .(pair_id, site_pid, pid = inside_pid)],
  point_cov,
  by = c("pid", "site_pid"),
  all.x = TRUE
)
inside_cov[, inside := 1L]

outside_cov <- merge(
  match_pairs[, .(pair_id, site_pid, pid = outside_pid)],
  point_cov,
  by = c("pid", "site_pid"),
  all.x = TRUE
)
outside_cov[, inside := 0L]

pair_cov <- rbindlist(list(inside_cov, outside_cov), fill = TRUE)

run_covariate_continuity <- function(v) {
  d <- pair_cov[is.finite(get(v))]
  d[, covariate_value := get(v)]
  
  model <- feols(
    covariate_value ~ inside | pair_id,
    data = d,
    cluster = ~site_pid,
    warn = FALSE,
    notes = FALSE
  )
  
  ct <- coef_inside(model)
  inside_mean <- mean(d[inside == 1]$covariate_value, na.rm = TRUE)
  outside_mean <- mean(d[inside == 0]$covariate_value, na.rm = TRUE)
  pooled_sd <- sqrt((var(d[inside == 1]$covariate_value, na.rm = TRUE) + var(d[inside == 0]$covariate_value, na.rm = TRUE)) / 2)
  
  data.table(
    Covariate = v,
    Estimate = ct$estimate,
    SE = ct$std_error,
    P_value = ct$p_value,
    Stars = stars(ct$p_value),
    Inside_mean = inside_mean,
    Outside_mean = outside_mean,
    Raw_difference = inside_mean - outside_mean,
    Standardized_difference = (inside_mean - outside_mean) / pooled_sd,
    Observations = nobs(model),
    Pair_ids = uniqueN(d$pair_id),
    Site_clusters = uniqueN(d$site_pid)
  )
}

covariate_table <- rbindlist(lapply(covariates, run_covariate_continuity))
covariate_table[, Abs_standardized_difference := abs(Standardized_difference)]
setorder(covariate_table, -Abs_standardized_difference)

# -----------------------------
# 6. Severe-decline DiD
# -----------------------------

run_severe_decline <- function(outcome_name, threshold_prob) {
  d <- copy(pair_data[
    outcome == outcome_name &
      metric == "resistance" &
      is.finite(metric_value)
  ])
  
  cutoff <- as.numeric(quantile(d[inside == 0]$metric_value, threshold_prob, na.rm = TRUE, names = FALSE))
  d[, severe_decline := as.integer(metric_value <= cutoff)]
  
  model <- feols(
    severe_decline ~ inside | pair_event,
    data = d,
    cluster = ~site_pid,
    warn = FALSE,
    notes = FALSE
  )
  
  ct <- coef_inside(model)
  data.table(
    Outcome = toupper(outcome_name),
    Threshold = paste0("outside bottom ", as.integer(threshold_prob * 100), "%"),
    Cutoff = cutoff,
    Effect_pp = 100 * ct$estimate,
    SE_pp = 100 * ct$std_error,
    P_value = ct$p_value,
    Stars = stars(ct$p_value),
    Inside_rate_percent = 100 * mean(d[inside == 1]$severe_decline, na.rm = TRUE),
    Outside_rate_percent = 100 * mean(d[inside == 0]$severe_decline, na.rm = TRUE),
    Observations = nobs(model),
    Pair_events = uniqueN(d$pair_event),
    Site_clusters = uniqueN(d$site_pid)
  )
}

severe_table <- rbindlist(list(
  run_severe_decline("ndvi", 0.10),
  run_severe_decline("ndvi", 0.20),
  run_severe_decline("ndvi", 0.25),
  run_severe_decline("evi", 0.10),
  run_severe_decline("evi", 0.20),
  run_severe_decline("evi", 0.25)
))

# -----------------------------
# 7. Randomization inference
# -----------------------------

ri_stat <- function(d, treatment_col = "inside") {
  model <- feols(
    as.formula(paste0("metric_value ~ ", treatment_col, " | pair_event")),
    data = d,
    cluster = ~site_pid,
    warn = FALSE,
    notes = FALSE
  )
  coef(model)[[treatment_col]]
}

run_randomization_inference <- function(outcome_name, metric_name = "resistance", reps = RI_REPS) {
  d <- copy(pair_data[
    outcome == outcome_name &
      metric == metric_name &
      is.finite(metric_value)
  ])
  
  observed <- ri_stat(d, "inside")
  pair_ids <- unique(d$pair_event)
  perm_estimates <- numeric(reps)
  
  for (b in seq_len(reps)) {
    flips <- data.table(
      pair_event = pair_ids,
      flip = sample(c(FALSE, TRUE), length(pair_ids), replace = TRUE)
    )
    d_perm <- merge(d, flips, by = "pair_event", all.x = TRUE, sort = FALSE)
    d_perm[, inside_perm := fifelse(flip, 1L - inside, inside)]
    perm_estimates[b] <- ri_stat(d_perm, "inside_perm")
  }
  
  list(
    table = data.table(
      Outcome = toupper(outcome_name),
      Metric = metric_name,
      Observed_estimate = observed,
      Randomization_p_two_sided = mean(abs(perm_estimates) >= abs(observed), na.rm = TRUE),
      Randomization_p_greater = mean(perm_estimates >= observed, na.rm = TRUE),
      Reps = reps,
      Permutation_mean = mean(perm_estimates, na.rm = TRUE),
      Permutation_sd = sd(perm_estimates, na.rm = TRUE),
      Permutation_ci_low = quantile(perm_estimates, 0.025, na.rm = TRUE),
      Permutation_ci_high = quantile(perm_estimates, 0.975, na.rm = TRUE),
      Observations = nrow(d),
      Pair_events = uniqueN(d$pair_event),
      Site_clusters = uniqueN(d$site_pid)
    ),
    permutation_estimates = data.table(
      Outcome = toupper(outcome_name),
      Metric = metric_name,
      Permutation_estimate = perm_estimates,
      Observed_estimate = observed
    )
  )
}

ri_ndvi <- run_randomization_inference("ndvi")
ri_evi <- run_randomization_inference("evi")
ri_table <- rbindlist(list(ri_ndvi$table, ri_evi$table))
ri_distribution <- rbindlist(list(ri_ndvi$permutation_estimates, ri_evi$permutation_estimates))

# -----------------------------
# 8. QTE tail shift
# -----------------------------

bootstrap_qte_tail_shift <- function(outcome_name, probs = c(0.10, 0.25, 0.50), reps = QTE_BOOT_REPS) {
  resistance <- pair_diff[outcome == outcome_name & metric == "resistance"]
  pretrend <- pair_diff[outcome == outcome_name & metric == "pretrend"]
  
  est_res <- weighted_quantile(resistance$pair_diff, probs = probs)
  est_pre <- weighted_quantile(pretrend$pair_diff, probs = probs)
  shift_est <- est_res - est_pre
  
  sites <- unique(pair_diff[outcome == outcome_name]$site_pid)
  boot_rows <- vector("list", reps)
  
  for (b in seq_len(reps)) {
    sampled <- sample(sites, length(sites), replace = TRUE)
    counts <- data.table(site_pid = sampled)[, .(boot_weight = .N), by = site_pid]
    
    boot_res <- merge(resistance, counts, by = "site_pid", all = FALSE)
    boot_pre <- merge(pretrend, counts, by = "site_pid", all = FALSE)
    
    q_res <- weighted_quantile(boot_res$pair_diff, boot_res$boot_weight, probs = probs)
    q_pre <- weighted_quantile(boot_pre$pair_diff, boot_pre$boot_weight, probs = probs)
    
    boot_rows[[b]] <- data.table(
      Bootstrap = b,
      Quantile = probs,
      Shift_boot = q_res - q_pre
    )
  }
  
  boot <- rbindlist(boot_rows)
  boot_summary <- boot[
    ,
    .(
      CI_low = quantile(Shift_boot, 0.025, na.rm = TRUE),
      CI_high = quantile(Shift_boot, 0.975, na.rm = TRUE),
      P_value = {
        p_low <- mean(Shift_boot <= 0, na.rm = TRUE)
        p_high <- mean(Shift_boot >= 0, na.rm = TRUE)
        min(1, 2 * min(p_low, p_high))
      }
    ),
    by = Quantile
  ]
  
  out <- data.table(
    Outcome = toupper(outcome_name),
    Quantile = probs,
    Tail_shift_effect = shift_est
  )
  
  merge(out, boot_summary, by = "Quantile")
}

qte_table <- rbindlist(list(
  bootstrap_qte_tail_shift("ndvi"),
  bootstrap_qte_tail_shift("evi")
))
qte_table[, Stars := stars(P_value)]

# -----------------------------
# 9. Print console tables
# -----------------------------

print_section("DATA SUMMARY")

cat("data_object = tanzania\n", sep = "")
cat("ri_reps = ", RI_REPS, "\n", sep = "")
cat("qte_boot_reps = ", QTE_BOOT_REPS, "\n", sep = "")

cat("\nmatch_summary\n")
print(match_summary)

cat("\nevent_counts\n")
print(event_counts)

print_section("MAIN DID")
cat("model = metric_value ~ inside | pair_event\n")
cat("cluster = site_pid\n\n")
main_print <- copy(main_table)
main_print[, `:=`(
  Estimate = fmt_signed(Estimate),
  SE = fmt(SE),
  P_value = fmt_p(P_value),
  Inside_mean = fmt_signed(Inside_mean),
  Outside_mean = fmt_signed(Outside_mean)
)]
print(main_print)

print_section("BANDWIDTH SENSITIVITY")
cat("model = metric_value ~ inside | pair_event\n")
cat("cluster = site_pid\n")
cat("bandwidth_m = 500, 1000, 1500, 2000\n\n")
band_print <- copy(bandwidth_table[Metric == "resistance"])
band_print[, `:=`(
  Estimate = fmt_signed(Estimate),
  SE = fmt(SE),
  P_value = fmt_p(P_value)
)]
print(band_print[order(Outcome, Bandwidth_m)])

cat("\npretrend_by_bandwidth\n")
pre_band_print <- copy(bandwidth_table[Metric == "pretrend"])
pre_band_print[, `:=`(
  Estimate = fmt_signed(Estimate),
  SE = fmt(SE),
  P_value = fmt_p(P_value)
)]
print(pre_band_print[order(Outcome, Bandwidth_m)])

print_section("COVARIATE CONTINUITY")
cat("model = covariate ~ inside | pair_id\n")
cat("cluster = site_pid\n\n")
cat("balance_summary\n")
print(balance_summary)
cat("\ncovariate_continuity\n")
cov_print <- copy(covariate_table)
cov_print[, `:=`(
  Estimate = fmt_signed(Estimate),
  SE = fmt(SE),
  P_value = fmt_p(P_value),
  Inside_mean = fmt(Inside_mean, 3),
  Outside_mean = fmt(Outside_mean, 3),
  Raw_difference = fmt_signed(Raw_difference, 3),
  Standardized_difference = fmt_signed(Standardized_difference, 3)
)]
print(cov_print)

print_section("SEVERE-DECLINE TABLE")
cat("model = severe_decline ~ inside | pair_event\n")
cat("cluster = site_pid\n")
cat("threshold_source = matched outside-control resistance distribution\n\n")
severe_print <- copy(severe_table)
severe_print[, `:=`(
  Cutoff = fmt_signed(Cutoff),
  Effect_pp = fmt_signed(Effect_pp, 2),
  SE_pp = fmt(SE_pp, 2),
  P_value = fmt_p(P_value),
  Inside_rate_percent = fmt(Inside_rate_percent, 1),
  Outside_rate_percent = fmt(Outside_rate_percent, 1)
)]
print(severe_print)

print_section("RANDOMIZATION INFERENCE")
cat("assignment = inside labels randomly flipped within pair_event\n")
cat("model = metric_value ~ inside_perm | pair_event\n")
cat("cluster = site_pid\n\n")
ri_print <- copy(ri_table)
ri_print[, `:=`(
  Observed_estimate = fmt_signed(Observed_estimate),
  Randomization_p_two_sided = fmt_p(Randomization_p_two_sided),
  Randomization_p_greater = fmt_p(Randomization_p_greater),
  Permutation_mean = fmt_signed(Permutation_mean),
  Permutation_sd = fmt(Permutation_sd),
  Permutation_ci_low = fmt_signed(Permutation_ci_low),
  Permutation_ci_high = fmt_signed(Permutation_ci_high)
)]
print(ri_print)

print_section("QTE / TAIL-SHIFT TABLE")
cat("tail_shift = resistance quantile - pretrend quantile\n")
cat("bootstrap_cluster = site_pid\n\n")
qte_print <- copy(qte_table)
qte_print[, `:=`(
  Quantile = paste0("Q", as.integer(100 * Quantile)),
  Tail_shift_effect = fmt_signed(Tail_shift_effect),
  CI_low = fmt_signed(CI_low),
  CI_high = fmt_signed(CI_high),
  P_value = fmt_p(P_value)
)]
print(qte_print)

# -----------------------------
# 10. Graphs
# -----------------------------

plot_main_effects <- function() {
  dt <- copy(main_table)
  dt[, Label := paste0(Outcome, " ", Test)]
  dt[, Lo := Estimate - 1.96 * SE]
  dt[, Hi := Estimate + 1.96 * SE]
  dt[, Order := fifelse(Outcome == "NDVI" & Test == "pretrend", 1L,
                        fifelse(Outcome == "NDVI" & Test == "resistance", 2L,
                                fifelse(Outcome == "EVI" & Test == "pretrend", 3L, 4L)))]
  setorder(dt, Order)
  ord <- seq_len(nrow(dt))
  x_raw <- range(c(dt$Lo, dt$Hi, 0), na.rm = TRUE)
  x_pad_left <- 0.45 * diff(x_raw)
  x_pad_right <- 0.10 * diff(x_raw)
  x_lim <- c(x_raw[1] - x_pad_left, x_raw[2] + x_pad_right)
  label_x <- x_lim[1] + 0.03 * diff(x_lim)
  
  par(mar = c(4.5, 4.8, 3, 1.5))
  plot(
    dt$Estimate,
    ord,
    xlim = x_lim,
    yaxt = "n",
    ylab = "",
    xlab = "Inside PA effect",
    pch = 19,
    cex = 1.1,
    main = "Main DiD Effects"
  )
  abline(v = 0, lty = 2, col = "gray40")
  segments(dt$Lo, ord, dt$Hi, ord, lwd = 2)
  points(dt$Estimate, ord, pch = 19, cex = 1.1)
  text(label_x, ord, labels = dt$Label, pos = 4, cex = 0.9)
  text(dt$Estimate, ord + 0.16, labels = dt$Stars, cex = 1.1)
}

plot_bandwidth <- function() {
  dt <- copy(bandwidth_table[Metric == "resistance"])
  cols <- c(NDVI = "steelblue", EVI = "firebrick")
  par(mar = c(4, 4, 3, 2))
  plot(
    NA,
    xlim = range(dt$Bandwidth_m),
    ylim = range(c(dt$Estimate - 1.96 * dt$SE, dt$Estimate + 1.96 * dt$SE, -0.0002), na.rm = TRUE),
    xlab = "Boundary bandwidth (meters)",
    ylab = "Resistance effect",
    main = "Bandwidth Sensitivity"
  )
  abline(h = 0, lty = 2, col = "gray40")
  for (o in unique(dt$Outcome)) {
    dd <- dt[Outcome == o][order(Bandwidth_m)]
    lines(dd$Bandwidth_m, dd$Estimate, type = "b", pch = 19, col = cols[o], lwd = 2)
    arrows(dd$Bandwidth_m, dd$Estimate - 1.96 * dd$SE, dd$Bandwidth_m, dd$Estimate + 1.96 * dd$SE,
           angle = 90, code = 3, length = 0.04, col = cols[o])
  }
  legend("topright", legend = names(cols), col = cols, lwd = 2, pch = 19, bty = "n")
}

plot_covariates <- function() {
  dt <- copy(covariate_table[order(Standardized_difference)])
  plot(
    dt$Standardized_difference,
    seq_len(nrow(dt)),
    yaxt = "n",
    ylab = "",
    xlab = "Standardized inside-outside difference",
    pch = 19,
    main = "Covariate Continuity After Matching",
    xlim = range(c(dt$Standardized_difference, -0.25, 0.25), na.rm = TRUE)
  )
  axis(2, at = seq_len(nrow(dt)), labels = dt$Covariate, las = 1)
  abline(v = 0, lty = 2, col = "gray40")
  abline(v = c(-0.1, 0.1), lty = 3, col = "gray60")
  abline(v = c(-0.25, 0.25), lty = 3, col = "gray80")
}

plot_randomization <- function(combined_page = FALSE) {
  if (!combined_page) {
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par), add = TRUE)
  }
  par(mfrow = c(1, 2), mar = c(4.5, 4, 3.5, 1))
  for (o in c("NDVI", "EVI")) {
    d <- ri_distribution[Outcome == o]
    x_limits <- range(c(d$Permutation_estimate, unique(d$Observed_estimate), 0), na.rm = TRUE)
    pad <- 0.08 * diff(x_limits)
    x_limits <- x_limits + c(-pad, pad)
    hist(
      d$Permutation_estimate,
      breaks = 40,
      main = paste(o, "Randomization Inference"),
      xlab = "Placebo effect",
      col = "gray85",
      border = "white",
      xlim = x_limits
    )
    abline(v = unique(d$Observed_estimate), col = "red", lwd = 3)
    abline(v = 0, col = "gray40", lty = 2)
    legend("topright", legend = "Observed effect", col = "red", lwd = 3, bty = "n", cex = 0.85)
  }
}

plot_qte <- function() {
  dt <- copy(qte_table)
  dt[, Q := as.integer(100 * Quantile)]
  cols <- c(NDVI = "steelblue", EVI = "firebrick")
  plot(
    NA,
    xlim = range(dt$Q),
    ylim = range(c(dt$CI_low, dt$CI_high, 0), na.rm = TRUE),
    xlab = "Quantile",
    ylab = "Tail-shift effect",
    main = "QTE Tail Shift: Resistance minus Pretrend"
  )
  abline(h = 0, lty = 2, col = "gray40")
  for (o in unique(dt$Outcome)) {
    dd <- dt[Outcome == o][order(Q)]
    lines(dd$Q, dd$Tail_shift_effect, type = "b", pch = 19, col = cols[o], lwd = 2)
    arrows(dd$Q, dd$CI_low, dd$Q, dd$CI_high, angle = 90, code = 3, length = 0.04, col = cols[o])
  }
  legend("topright", legend = names(cols), col = cols, lwd = 2, pch = 19, bty = "n")
}

print_section("GRAPHS")
cat("plot_1 = main_did_effects\n")
cat("plot_2 = bandwidth_sensitivity\n")
cat("plot_3 = randomization_inference\n")

old_par <- par(no.readonly = TRUE)
on.exit(par(old_par), add = TRUE)
plot_main_effects()
plot_bandwidth()
plot_randomization()

cat("\nstatus = complete\n")
cat("files_saved = FALSE\n")
flush.console()
