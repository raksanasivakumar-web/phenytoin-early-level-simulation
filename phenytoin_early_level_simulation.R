suppressPackageStartupMessages(library(tidyverse))
set.seed(2026)
dir.create("outputs", showWarnings = FALSE)

WT <- 65; VMAX0 <- 6.12 * WT / 24; KM <- 5.33; V <- 0.61 * WT; KA <- 0.5
DT <- 0.05; NSTEP <- round(24 / DT)
LO <- 5; HI <- 10

# daily trough levels for `days` days; vectorised over subjects (vmax, km, v may be vectors)
run <- function(dose, vmax, km, v, days) {
  n <- length(vmax); km <- rep_len(km, n); v <- rep_len(v, n)
  dep <- numeric(n); cen <- numeric(n); out <- matrix(0, days, n)
  for (d in seq_len(days)) {
    dep <- dep + dose
    for (s in seq_len(NSTEP)) {
      cp <- cen / v
      e <- vmax * cp / (km + cp)
      cen <- pmax(cen + (KA * dep - e) * DT, 0)
      dep <- dep - KA * dep * DT
    }
    out[d, ] <- cen / v
  }
  out
}

# typical subject: stop when the daily trough changes by < 0.0001% (steady state; only possible if dose < Vmax per day,
# and up to 5000 days because approach is very slow near Vmax); otherwise run 730 days.
# (An earlier 0.05% rule stopped too early near Vmax, e.g. 125 mg/day at 65% reduction.)
typical <- function(dose, vmax) {
  dep <- 0; cen <- 0; tr <- numeric(0); conv <- FALSE
  maxd <- if (dose < vmax * 24) 5000 else 730
  for (d in 1:maxd) {
    dep <- dep + dose
    for (s in seq_len(NSTEP)) {
      cp <- cen / V; e <- vmax * cp / (KM + cp)
      cen <- max(cen + (KA * dep - e) * DT, 0); dep <- dep - KA * dep * DT
    }
    tr[d] <- cen / V
    if (d >= 3 && abs(tr[d] - tr[d - 1]) / max(tr[d], 1e-9) < 1e-6 && tr[d] < 200) { conv <- TRUE; break }
  }
  list(tr = tr, conv = conv)
}

cat("1. Typical subject: trough levels, steady state and time to 90% of steady state\n")
red <- c(0, 0.30, 0.50, 0.65, 0.75); doses <- c(50, 75, 100, 125, 150, 200, 300)
grid <- map_dfr(red, function(r) map_dfr(doses, function(D) {
  vm <- VMAX0 * (1 - r); o <- typical(D, vm); tr <- o$tr
  at <- function(d) if (length(tr) >= d) tr[d] else tr[length(tr)]   # steady-state value held after convergence
  tibble(reduction = r, dose = D, converged = o$conv, vmax_mg_day = vm * 24,
         c_d3 = at(3), c_d5 = at(5), c_d7 = at(7), c_d10 = at(10), c_d14 = at(14), c_d28 = at(28),
         c_d60 = at(60), c_d180 = at(180), c_d730 = at(730),
         ss_trough = if (o$conv) tr[length(tr)] else NA_real_,
         t90_days = if (o$conv) which(tr >= 0.9 * tr[length(tr)])[1] else NA_integer_,
         ratio_ss_over_d10 = if (o$conv) tr[length(tr)] / at(10) else NA_real_)
}))
write_csv(grid, "outputs/typical_subject_grid.csv"); print(grid %>% mutate(across(where(is.numeric), ~ round(.x, 2))), n = 40)

cat("2. Population (500 virtual patients), Vmax reduced by 65%\n")
N <- 500; SD <- 0.2
eta <- matrix(rnorm(N * 3, 0, SD), N, 3)
vm <- VMAX0 * 0.35 * exp(eta[, 1]); km <- KM * exp(eta[, 2]); v <- V * exp(eta[, 3])
pop <- map_dfr(c(50, 67, 75, 90, 100, 125), function(D) {
  tr <- run(D, vm, km, v, 180); d10 <- tr[10, ]; d180 <- tr[180, ]
  tibble(dose = D, med_d10 = median(d10), med_d28 = median(tr[28, ]), med_d60 = median(tr[60, ]), med_d180 = median(d180),
         in_window_d10 = mean(d10 >= LO & d10 <= HI), in_window_d180 = mean(d180 >= LO & d180 <= HI),
         above_hi_d10 = mean(d10 > HI), above_hi_d180 = mean(d180 > HI), above_20_d180 = mean(d180 > 20),
         false_reassurance = mean(d10 <= HI & d180 > HI),
         not_at_ss_d180 = mean(abs(tr[180, ] - tr[179, ]) / pmax(tr[180, ], 1e-9) > 5e-3))
})
write_csv(pop, "outputs/population_65pct_vmax_reduction.csv"); print(pop %>% mutate(across(where(is.numeric), ~ round(.x, 3))))

cat("3. Figure\n")
doses_a <- c(50, 75, 100, 125)
paths <- map_dfr(doses_a, function(D) tibble(dose = D, day = 1:60, trough = run(D, VMAX0 * 0.35, KM, V, 60)[, 1]))
pa <- ggplot(paths, aes(day, trough, colour = factor(dose))) +
  annotate("rect", xmin = 0, xmax = 60, ymin = LO, ymax = HI, fill = "#f2c57c", alpha = 0.45) +
  geom_line(linewidth = 0.9) + scale_colour_brewer(palette = "Blues", name = "Dose (mg/day)") +
  labs(x = "Day of treatment", y = "Trough total level (mg/L)", title = "Still rising at day 10") + theme_minimal(base_size = 10)
pb <- pop %>% select(dose, `Day 10` = in_window_d10, `Day 180` = in_window_d180) %>% pivot_longer(-dose) %>%
  ggplot(aes(factor(dose), value * 100, shape = name)) + geom_line(aes(group = factor(dose)), colour = "grey70") +
  geom_point(size = 2.2, colour = "#1f5f99") + scale_shape_manual(values = c("Day 10" = 1, "Day 180" = 16), name = NULL) +
  labs(x = "Dose (mg/day)", y = "Patients in window (%)", title = "Range shrinks by day 180") + theme_minimal(base_size = 10)
pc <- ggplot(pop, aes(factor(dose), false_reassurance * 100)) + geom_segment(aes(xend = factor(dose), y = 0, yend = false_reassurance * 100), colour = "#b5532c") +
  geom_point(size = 2.2, colour = "#b5532c") +
  labs(x = "Dose (mg/day)", y = "Early level misleads (%)", title = "In range early, above later") + theme_minimal(base_size = 10)
if (requireNamespace("patchwork", quietly = TRUE)) {
  ggsave("outputs/figure1_phenytoin_early_levels.png", patchwork::wrap_plots(pa, pb, pc, nrow = 1), width = 11, height = 4, dpi = 300)
} else {
  ggsave("outputs/figure_a.png", pa, width = 4, height = 4, dpi = 300); ggsave("outputs/figure_b.png", pb, width = 4, height = 4, dpi = 300)
  ggsave("outputs/figure_c.png", pc, width = 4, height = 4, dpi = 300)
}
writeLines(capture.output(sessionInfo()), "outputs/sessionInfo_phenytoin.txt")
cat("Done. Results are in the outputs folder.\n")
