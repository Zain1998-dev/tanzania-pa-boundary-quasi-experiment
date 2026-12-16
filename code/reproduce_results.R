# Reproduce the headline and key robustness results (base R, no packages).
# Paper: Do Protected Areas Buffer Vegetation Against Drought? Evidence From a
# Matched Boundary Design in Tanzania (Muhammad Zain Ul Abidin and Mohsin Raza).
#
# Estimator: pair-difference form of the pair-event fixed-effects model.
# Estimate = mean(pair_diff); SEs clustered by site with the fixest-style
# adjustment G/(G-1) * (N-1)/(N-K); p-values from t(G-1).
#
# Usage (from repository root):  Rscript code/reproduce_results.R

pe <- read.csv("data/pair_event_resistance.csv", stringsAsFactors = FALSE)
pe$clean_primary <- as.logical(pe$clean_primary)
pe$designated_ge2y <- as.logical(pe$designated_ge2y)
pe$pre2001 <- as.logical(pe$pre2001)
clean <- pe[pe$clean_primary, ]

estimate <- function(df) {
  y <- df$pair_diff
  n <- length(y)
  est <- mean(y)
  scores <- tapply(y - est, df$site_pid, sum)
  g <- length(scores)
  var <- sum(scores^2) / n^2
  if (g > 1 && n > 1) var <- var * (g / (g - 1)) * ((n - 1) / (n - 1))
  se <- sqrt(var)
  crit <- qt(0.975, g - 1)
  data.frame(n_pair_events = n, n_sites = length(unique(df$site_pid)),
             estimate = est, se = se,
             p_value = 2 * pt(-abs(est / se), g - 1),
             ci_lo = est - crit * se, ci_hi = est + crit * se,
             outside_mean = mean(df$outside_value),
             inside_mean = mean(df$inside_value))
}

specs <- list(
  "Headline (clean primary, 426 sites)" = clean,
  "Original sample (432 sites, sensitivity)" = pe,
  "Exclude either point cropland/built-up" =
    clean[!(clean$in_wc2021 %in% c(40, 50)) & !(clean$out_wc2021 %in% c(40, 50)), ],
  "Same land-cover class both points" = clean[clean$in_wc2021 == clean$out_wc2021, ],
  "Both points tree/shrub/grassland" =
    clean[clean$in_wc2021 %in% c(10, 20, 30) & clean$out_wc2021 %in% c(10, 20, 30), ],
  "Designated at least 2 years before onset" = clean[clean$designated_ge2y, ],
  "Designated pre-2001 (known year)" = clean[clean$pre2001, ],
  "Donut: both points >=250 m from boundary" =
    clean[clean$inside_abs_dist_m >= 250 & clean$outside_abs_dist_m >= 250, ],
  "Donut: both points >=500 m from boundary" =
    clean[clean$inside_abs_dist_m >= 500 & clean$outside_abs_dist_m >= 500, ]
)

rows <- list()
for (label in names(specs)) {
  for (oc in c("evi", "ndvi")) {
    r <- estimate(specs[[label]][specs[[label]]$outcome == oc, ])
    rows[[length(rows) + 1]] <- cbind(specification = label, index = oc, r)
  }
}

# Alternative drought definitions, reconstructed from the site-year rainfall
# panel and point-year vegetation panel (clean pairs only).
syd <- read.csv("data/site_year_drought.csv", stringsAsFactors = FALSE)
syd <- syd[order(syd$site_pid, syd$year), ]
syd$site_pct <- ave(syd$site_rainfall_mm, syd$site_pid,
                    FUN = function(x) rank(x) / length(x) * 100)
panel <- read.csv("data/point_year_vegetation.csv", stringsAsFactors = FALSE)
panel <- panel[!duplicated(panel[, c("pid", "year")]), ]
pv <- new.env(hash = TRUE)
for (i in seq_len(nrow(panel))) {
  pv[[paste(panel$pid[i], panel$year[i])]] <- c(panel$ndvi[i], panel$evi[i])
}
pairs <- unique(clean[clean$outcome == "evi",
                      c("site_pid", "pair_id", "inside_pid", "outside_pid")])

drought_reconstruction <- function(flag) {
  syd$dr <- as.integer(flag)
  syd$l1 <- ave(syd$dr, syd$site_pid, FUN = function(x) c(NA, head(x, -1)))
  syd$l2 <- ave(syd$dr, syd$site_pid, FUN = function(x) c(NA, NA, head(x, -2)))
  onset <- syd[syd$dr == 1 & !is.na(syd$l1) & syd$l1 == 0 &
               !is.na(syd$l2) & syd$l2 == 0 &
               syd$year >= 2003 & syd$year <= 2022, ]
  keep <- list()
  for (site in unique(onset$site_pid)) {
    last <- -1e9
    for (year in sort(onset$year[onset$site_pid == site])) {
      if (year - last >= 5) {
        keep[[length(keep) + 1]] <- data.frame(site_pid = site, event_year = year)
        last <- year
      }
    }
  }
  events <- do.call(rbind, keep)
  cand <- merge(pairs, events, by = "site_pid")
  out <- list(evi = list(), ndvi = list())
  for (i in seq_len(nrow(cand))) {
    inn <- lapply(-2:0, function(k) pv[[paste(cand$inside_pid[i], cand$event_year[i] + k)]])
    outp <- lapply(-2:0, function(k) pv[[paste(cand$outside_pid[i], cand$event_year[i] + k)]])
    if (any(vapply(c(inn, outp), is.null, logical(1)))) next
    for (j in 1:2) {
      oc <- c("ndvi", "evi")[j]
      ir <- inn[[3]][j] - mean(c(inn[[1]][j], inn[[2]][j]))
      orr <- outp[[3]][j] - mean(c(outp[[1]][j], outp[[2]][j]))
      out[[oc]][[length(out[[oc]]) + 1]] <- data.frame(
        site_pid = cand$site_pid[i], pair_id = cand$pair_id[i],
        inside_value = ir, outside_value = orr, pair_diff = ir - orr)
    }
  }
  lapply(out, function(x) do.call(rbind, x))
}

zthr <- as.numeric(quantile(syd$rain_z_tza, 0.20, type = 7))
# Match the Python/numpy linear-interpolation quantile used for expected results.
alt <- list(
  "Site-percentile drought (p20, reconstructed)" = syd$site_pct <= 20,
  "Standardized-anomaly drought (p20, reconstructed)" = syd$rain_z_tza <= zthr
)
for (label in names(alt)) {
  rebuilt <- drought_reconstruction(alt[[label]])
  for (oc in c("evi", "ndvi")) {
    rows[[length(rows) + 1]] <- cbind(specification = label, index = oc,
                                      estimate(rebuilt[[oc]]))
  }
}

out <- do.call(rbind, rows)
dir.create("results", showWarnings = FALSE)
write.csv(out, "results/reproduced_results_r.csv", row.names = FALSE)

expected <- read.csv("data/expected_results.csv", stringsAsFactors = FALSE)
m <- merge(out, expected, by = c("specification", "index"),
           suffixes = c("", "_expected"))
m$abs_diff_estimate <- abs(m$estimate - m$estimate_expected)
m$abs_diff_se <- abs(m$se - m$se_expected)
print(m[, c("specification", "index", "n_pair_events", "n_sites",
            "estimate", "se", "p_value", "abs_diff_estimate", "abs_diff_se")],
      row.names = FALSE)
stopifnot(all(m$n_pair_events == m$n_pair_events_expected),
          all(m$n_sites == m$n_sites_expected),
          max(m$abs_diff_estimate, m$abs_diff_se) < 1e-9)
cat("All headline and robustness results reproduced exactly.\n")
