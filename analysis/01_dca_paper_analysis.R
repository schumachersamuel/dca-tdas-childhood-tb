# Decision curve analysis of childhood TB treatment-decision algorithms: numbers and figures for the paper
# Schumacher SG, "Clinical utility of treatment-decision algorithms for childhood pulmonary tuberculosis:
# a decision curve analysis of published accuracy estimates" (2026).
#
# What it does
#   1. Loads dca_plot() and tests_tb from the ORIGINAL script (../DCA_for_TDAs.R) without changing it
#      and without running its example calls.
#   2. Checks the ten sensitivity/specificity values against the values typed here from
#      Gunasekera et al. 2023 (figure 1 and Findings), with their 95% CIs.
#   3. Recomputes net benefit independently and checks it against the original function's output.
#   4. Writes every number the manuscript quotes to output/*.csv and draws the figures.
#   5. Two exploratory analyses that are not part of the paper (simulation from the published 95% CIs;
#      external estimates for the WHO scores); skipped unless RUN_POSTHOC <- TRUE.
#
# Every check stops the script with "CHECK FAILED" if it does not hold.
# Run from this folder:  Rscript 01_dca_paper_analysis.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

here <- tryCatch(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))),
                 error = function(e) getwd())
setwd(here)
out <- file.path(here, "output")
dir.create(out, showWarnings = FALSE)
fail <- function(...) stop("CHECK FAILED: ", ..., call. = FALSE)
log_lines <- character(0)
say <- function(...) { s <- paste0(...); cat(s, "\n"); log_lines <<- c(log_lines, s) }

# ---- 1. Load the original definitions (assignments only; example calls are not run) ---------------
orig_file <- file.path(here, "..", "DCA_for_TDAs.R")
if (!file.exists(orig_file)) fail("original script not found: ", orig_file)
orig <- parse(orig_file)
env <- new.env()
wanted <- c("dca_plot", "tests_tb", "pt_to_tradeoff")
for (e in orig) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]]) %in% wanted) eval(e, env)
}
if (!all(wanted %in% ls(env))) fail("could not load ", paste(setdiff(wanted, ls(env)), collapse = ", "))
tests_tb <- env$tests_tb
say("Loaded from original script: ", paste(wanted, collapse = ", "),
    " (md5 of original: ", unname(tools::md5sum(orig_file)), ")")

# ---- 2. Inputs typed from Gunasekera et al. 2023, with 95% CIs -------------------------------------
# Lancet Child Adolesc Health 2023, doi:10.1016/S2352-4642(23)00004-4.
# Figure 1 (eight existing algorithms; pooled, composite reference standard) and Findings/Results text
# (the two new scores). "code_name" is the name used in the original script.
gun <- read.csv(text = "
code_name;paper_name;short;se;se_lo;se_hi;sp;sp_lo;sp_hi;source
Marais criteria;Marais and colleagues' criteria;Marais criteria;0.17;0.07;0.38;0.88;0.69;0.96;Figure 1
Stegen-Toledo (cutoff 5);Stegen-Toledo score (cutoff 5);Stegen-Toledo score;0.52;0.26;0.77;0.85;0.59;0.96;Figure 1
Uganda NTLP;Uganda NTLP algorithm;Uganda NTLP algorithm;0.67;0.40;0.86;0.61;0.31;0.84;Figure 1
Desk Guide;Desk Guide;Desk Guide;0.76;0.55;0.90;0.45;0.21;0.71;Figure 1
Brazilian MoH (cutoff 30);Brazilian Ministry of Health score (cutoff 30);Brazilian MoH score;0.89;0.75;0.96;0.34;0.14;0.62;Figure 1
Keith Edward score;Keith Edward score;Keith Edward score;0.91;0.77;0.96;0.23;0.08;0.48;Figure 1
Marcy algorithm;Marcy and colleagues' algorithm;Marcy algorithm;0.83;0.63;0.94;0.34;0.14;0.61;Figure 1
Gunasekera algorithm;Gunasekera and colleagues' algorithm;Gunasekera 2021 algorithm;0.93;0.78;0.98;0.16;0.05;0.43;Figure 1
Algorithm A;Scoring system with chest x-ray (WHO algorithm A);WHO algorithm A score;0.86;0.68;0.94;0.37;0.15;0.66;Findings
Algorithm B;Scoring system without chest x-ray (WHO algorithm B);WHO algorithm B score;0.84;0.66;0.93;0.30;0.13;0.56;Findings
", sep = ";", strip.white = TRUE, stringsAsFactors = FALSE)

if (nrow(gun) != 10) fail("expected 10 algorithms in the typed table, found ", nrow(gun))
if (length(tests_tb) != 10) fail("expected 10 algorithms in the original script, found ", length(tests_tb))
if (!setequal(gun$code_name, names(tests_tb))) fail("algorithm names differ between the paper table and the original script")
for (i in seq_len(nrow(gun))) {
  t0 <- tests_tb[[gun$code_name[i]]]
  if (abs(t0$sensitivity - gun$se[i]) > 1e-12 || abs(t0$specificity - gun$sp[i]) > 1e-12)
    fail("accuracy in original script differs from Gunasekera 2023 for ", gun$code_name[i])
  if (!(gun$se_lo[i] < gun$se[i] && gun$se[i] < gun$se_hi[i] && gun$sp_lo[i] < gun$sp[i] && gun$sp[i] < gun$sp_hi[i]))
    fail("estimate outside its CI for ", gun$code_name[i])
}
say("Check 1 passed: all 10 sensitivity/specificity pairs in the original script equal the values typed from Gunasekera 2023")
write.csv(gun, file.path(out, "inputs_accuracy.csv"), row.names = FALSE)

# ---- 3. Net benefit, independent implementation, checked against the original function ------------
nb      <- function(se, sp, prev, pt) se * prev - (1 - sp) * (1 - prev) * pt / (1 - pt)
nb_all  <- function(prev, pt) prev - (1 - prev) * pt / (1 - pt)

for (prev in c(0.05, 0.10, 0.20)) {
  p <- env$dca_plot(tests_tb, prevalence = prev)            # original function, unchanged
  d_tests <- p$layers[[3]]$data                             # threshold, algorithm, net_benefit
  d_ref   <- p$layers[[1]]$data                             # threshold, treat_all, treat_none
  mine <- mapply(function(a, t) { i <- match(a, gun$code_name); nb(gun$se[i], gun$sp[i], prev, t) },
                 as.character(d_tests$algorithm), d_tests$threshold)
  if (max(abs(mine - d_tests$net_benefit)) > 1e-12) fail("net benefit differs from original dca_plot() at prevalence ", prev)
  if (max(abs(nb_all(prev, d_ref$threshold) - d_ref$treat_all)) > 1e-12) fail("treat-all differs from original at prevalence ", prev)
}
say("Check 2 passed: net benefit recomputed here equals the original dca_plot() output at prevalence 5%, 10% and 20% (max difference < 1e-12)")

# ---- 4. Results tables -----------------------------------------------------------------------------
PREVS <- c(0.01, 0.03, 0.05, 0.10, 0.20, 0.384)   # 0.384 = composite-reference prevalence in the source data (1811/4718);
# 1%, 10% and 20% are the pre-test probabilities in the WHO guideline's GRADE summary-of-findings tables for these algorithms
# (Module 5, 2022, web annex 2, tables 2a-2e).
MAIN  <- c(0.05, 0.10, 0.20)

# 4a. Consequences per 100 children evaluated, and the range of thresholds in which an algorithm has
#     higher net benefit than BOTH defaults: from 1 - NPV (below it, treat everyone is better) to PPV
#     (above it, treat no one is better).
per100 <- do.call(rbind, lapply(PREVS, function(prev) {
  tp <- gun$se * prev; fn <- (1 - gun$se) * prev
  fp <- (1 - gun$sp) * (1 - prev); tn <- gun$sp * (1 - prev)
  data.frame(prevalence = prev, algorithm = gun$short, se = gun$se, sp = gun$sp,
             treated_per100 = 100 * (tp + fp), tp_per100 = 100 * tp, fp_per100 = 100 * fp,
             fn_per100 = 100 * fn, tn_per100 = 100 * tn,
             fp_per_tp = fp / tp,
             range_lower = fn / (fn + tn), range_upper = tp / (tp + fp))
}))
per100$unnecessary_per_case_at_lower <- (1 - per100$range_lower) / per100$range_lower
per100$unnecessary_per_case_at_upper <- (1 - per100$range_upper) / per100$range_upper

# numerical check of the closed form on a fine grid
grid <- seq(0.0001, 0.9, by = 0.0001)
for (r in seq_len(nrow(per100))) {
  ok <- nb(per100$se[r], per100$sp[r], per100$prevalence[r], grid) > pmax(nb_all(per100$prevalence[r], grid), 0)
  if (!any(ok)) fail("no useful range found numerically for ", per100$algorithm[r])
  if (abs(min(grid[ok]) - per100$range_lower[r]) > 2e-4 || abs(max(grid[ok]) - per100$range_upper[r]) > 2e-4)
    fail("useful range (closed form vs grid) differs for ", per100$algorithm[r], " at prevalence ", per100$prevalence[r])
  if (any(diff(which(ok)) != 1)) fail("useful range is not one interval for ", per100$algorithm[r])
}
say("Check 3 passed: range with net benefit above both defaults = (1 - NPV) to PPV for all 10 algorithms at prevalence ",
    paste0(100 * PREVS, "%", collapse = ", "), " (closed form agrees with a 0.01-point grid)")
write.csv(per100, file.path(out, "per100_and_useful_range.csv"), row.names = FALSE)

# 4b. Which strategy has the highest net benefit at each threshold (algorithms, treat everyone, treat no one)
best_at <- function(prev, pts) {
  m <- matrix(sapply(seq_len(nrow(gun)), function(i) nb(gun$se[i], gun$sp[i], prev, pts)), nrow = length(pts))
  m <- cbind(m, nb_all(prev, pts), 0)
  colnames(m) <- c(gun$short, "Treat everyone", "Treat no one")
  list(best = colnames(m)[max.col(m, ties.method = "first")], m = m)
}
fine <- seq(0.001, 0.60, by = 0.0005)
best_bands <- do.call(rbind, lapply(PREVS, function(prev) {
  b <- best_at(prev, fine)$best
  r <- rle(b); ends <- cumsum(r$lengths); starts <- c(1, head(ends, -1) + 1)
  data.frame(prevalence = prev, best_strategy = r$values, from = fine[starts], to = fine[ends])
}))
write.csv(best_bands, file.path(out, "best_strategy_by_threshold.csv"), row.names = FALSE)

# 4c. Net benefit per 100 children at selected thresholds, and the gain over the better default.
#     Below the prevalence the better default is "treat everyone": the gain is also expressed as the net
#     reduction in unnecessary treatments per 100 children, (NB - NB_all) / (pt/(1-pt)) * 100
#     (Vickers and Elkin 2006). Above the prevalence the better default is "treat no one": the gain is
#     the net number of true positives per 100 children.
SEL <- c(0.02, 0.03, 0.05, 0.075, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30)
nb_sel <- do.call(rbind, lapply(PREVS, function(prev) do.call(rbind, lapply(SEL, function(pt) {
  v <- nb(gun$se, gun$sp, prev, pt); a <- nb_all(prev, pt); dflt <- max(a, 0)
  data.frame(prevalence = prev, threshold = pt, unnecessary_per_case = (1 - pt) / pt,
             algorithm = gun$short, nb_per100 = 100 * v, nb_all_per100 = 100 * a,
             better_default = ifelse(a > 0, "Treat everyone", "Treat no one"),
             gain_over_better_default_per100 = 100 * (v - dflt),
             net_reduction_unnecessary_vs_treat_everyone_per100 = 100 * (v - a) / (pt / (1 - pt)),
             rank = rank(-v, ties.method = "min"))
}))))
write.csv(nb_sel, file.path(out, "net_benefit_selected_thresholds.csv"), row.names = FALSE)

# 4d. Counts used in the text
count_txt <- do.call(rbind, lapply(PREVS, function(prev) do.call(rbind, lapply(seq(0.01, 0.40, by = 0.005), function(pt) {
  v <- nb(gun$se, gun$sp, prev, pt); dflt <- max(nb_all(prev, pt), 0)
  data.frame(prevalence = prev, threshold = pt, n_algorithms_above_both_defaults = sum(v > dflt + 1e-12),
             best_overall = best_at(prev, pt)$best,
             best_algorithm = gun$short[which.max(v)], best_gain_per100 = 100 * (max(v) - dflt))
}))))
write.csv(count_txt, file.path(out, "counts_by_threshold.csv"), row.names = FALSE)

# ---- 5. Exploratory analyses, not part of the paper --------------------------------------------------
# Not run by default: set RUN_POSTHOC <- TRUE to run them.
RUN_POSTHOC <- FALSE
if (RUN_POSTHOC) {
# ---- 5a. Uncertainty from the published 95% CIs ------------------------------------------------------
# The original analysis used point estimates only. Here sensitivity and specificity are drawn on the
# logit scale from normal distributions whose mean is the published estimate and whose SD reproduces the
# published 95% CI. The correlation between the two pooled estimates is not published; rho = 0 is the
# main assumption and rho = -0.5 a sensitivity check. Differences BETWEEN algorithms cannot be given
# intervals this way because all were estimated in overlapping children.
set.seed(20261115)
NSIM <- 20000
lg <- qlogis
gun$se_sd <- (lg(gun$se_hi) - lg(gun$se_lo)) / (2 * qnorm(0.975))
gun$sp_sd <- (lg(gun$sp_hi) - lg(gun$sp_lo)) / (2 * qnorm(0.975))
gun$se_mid_gap <- plogis((lg(gun$se_hi) + lg(gun$se_lo)) / 2) - gun$se   # how far the estimate is from the CI midpoint (logit scale)
gun$sp_mid_gap <- plogis((lg(gun$sp_hi) + lg(gun$sp_lo)) / 2) - gun$sp
say("Exploratory uncertainty: largest gap between published estimate and logit-midpoint of its CI: sensitivity ",
    sprintf("%.3f", max(abs(gun$se_mid_gap))), ", specificity ", sprintf("%.3f", max(abs(gun$sp_mid_gap))))
q <- function(x) unname(quantile(x, c(0.025, 0.975)))
unc <- do.call(rbind, lapply(c(0, -0.5, 0.5), function(rho) do.call(rbind, lapply(seq_len(nrow(gun)), function(i) {
  z1 <- rnorm(NSIM); z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(NSIM)
  se <- plogis(lg(gun$se[i]) + gun$se_sd[i] * z1); sp <- plogis(lg(gun$sp[i]) + gun$sp_sd[i] * z2)
  do.call(rbind, lapply(MAIN, function(prev) {
    tp <- se * prev; fn <- (1 - se) * prev; fp <- (1 - sp) * (1 - prev); tn <- sp * (1 - prev)
    lo <- fn / (fn + tn); hi <- tp / (tp + fp)
    row <- data.frame(rho = rho, prevalence = prev, algorithm = gun$short[i],
                      share_no_useful_range = mean(se + sp < 1),   # then 1 - NPV > PPV: never better than both defaults
                      lower_est = per100$range_lower[per100$prevalence == prev & per100$algorithm == gun$short[i]],
                      lower_lo = q(lo)[1], lower_hi = q(lo)[2],
                      upper_est = per100$range_upper[per100$prevalence == prev & per100$algorithm == gun$short[i]],
                      upper_lo = q(hi)[1], upper_hi = q(hi)[2])
    for (pt in c(0.05, 0.10, 0.15, 0.20)) {
      g <- 100 * (nb(se, sp, prev, pt) - max(nb_all(prev, pt), 0))
      row[[sprintf("gain_pt%02d_est", round(100 * pt))]] <- 100 * (nb(gun$se[i], gun$sp[i], prev, pt) - max(nb_all(prev, pt), 0))
      row[[sprintf("gain_pt%02d_lo", round(100 * pt))]] <- q(g)[1]
      row[[sprintf("gain_pt%02d_hi", round(100 * pt))]] <- q(g)[2]
      row[[sprintf("prob_gain_pt%02d", round(100 * pt))]] <- mean(g > 0)
    }
    row
  }))
}))))
write.csv(unc, file.path(out, "EXPLORATORY_uncertainty_from_published_CIs.csv"), row.names = FALSE)

# ---- 5b. External estimates for the two WHO scores ---------------------------------------------------
# Olbrich et al. 2025 (PLoS Med, doi:10.1371/journal.pmed.1004610, abstract): individual participant data
# from four cohorts, 1886 children, same composite reference standard, triage step excluded.
# TDA A: sensitivity 84.3% (74.8-90.6), specificity 50.6% (30.4-70.7); TDA B: 90.6% (83.8-94.7), 30.8% (21.5-42.0).
olb <- data.frame(algorithm = c("WHO algorithm A score", "WHO algorithm B score"),
                  se = c(0.843, 0.906), se_lo = c(0.748, 0.838), se_hi = c(0.906, 0.947),
                  sp = c(0.506, 0.308), sp_lo = c(0.304, 0.215), sp_hi = c(0.707, 0.420))
olb_out <- do.call(rbind, lapply(c(0.05, 0.10, 0.20), function(prev) {
  tp <- olb$se * prev; fn <- (1 - olb$se) * prev; fp <- (1 - olb$sp) * (1 - prev); tn <- olb$sp * (1 - prev)
  g <- gun[match(olb$algorithm, gun$short), ]
  gtp <- g$se * prev; gfn <- (1 - g$se) * prev; gfp <- (1 - g$sp) * (1 - prev); gtn <- g$sp * (1 - prev)
  data.frame(prevalence = prev, algorithm = olb$algorithm, source = "Olbrich 2025", se = olb$se, sp = olb$sp,
             treated_per100 = 100 * (tp + fp), fn_per100 = 100 * fn,
             range_lower = fn / (fn + tn), range_upper = tp / (tp + fp),
             range_lower_gunasekera = gfn / (gfn + gtn), range_upper_gunasekera = gtp / (gtp + gfp))
}))
for (r in seq_len(nrow(olb_out))) {
  ok <- nb(olb_out$se[r], olb_out$sp[r], olb_out$prevalence[r], grid) > pmax(nb_all(olb_out$prevalence[r], grid), 0)
  if (abs(min(grid[ok]) - olb_out$range_lower[r]) > 2e-4 || abs(max(grid[ok]) - olb_out$range_upper[r]) > 2e-4)
    fail("Olbrich sensitivity analysis: closed form and grid differ")
}
write.csv(olb_out, file.path(out, "SENSITIVITY_external_estimates_olbrich2025.csv"), row.names = FALSE)
say("Check 4 passed: sensitivity analysis with Olbrich 2025 estimates written (closed form agrees with grid)")
} else {
  say("Section 5 (exploratory analyses, not part of the paper) skipped")
}

# ---- 6. Figures ------------------------------------------------------------------------------------
ord <- gun$short[order(-gun$se)]
lab <- setNames(sprintf("%s (%.0f%% / %.0f%%)", gun$short, 100 * gun$se, 100 * gun$sp), gun$short)
cols <- setNames(c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7", "#999999", "#7B3294"), ord)
ltys <- setNames(rep(c("solid", "longdash", "dotdash"), length.out = 10), ord)

curve_data <- function(prev, xmax) {
  pt <- seq(0.001, xmax, by = 0.001)
  d <- do.call(rbind, lapply(seq_len(nrow(gun)), function(i)
    data.frame(threshold = pt, algorithm = gun$short[i], nb100 = 100 * nb(gun$se[i], gun$sp[i], prev, pt))))
  d$algorithm <- factor(d$algorithm, levels = ord)
  list(d = d, ref = data.frame(threshold = pt, all = 100 * nb_all(prev, pt)))
}
xlabs <- function(x) ifelse(x == 0, "0%", sprintf("%.0f%%\n(%s)", 100 * x,
                     ifelse((1 - x) / x >= 3, sprintf("%.0f", (1 - x) / x), sprintf("%.1f", (1 - x) / x))))
curve_plot <- function(prev, xmax = 0.35, ylim = NULL, title = NULL, legend = TRUE) {
  cd <- curve_data(prev, xmax)
  if (is.null(ylim)) ylim <- c(-0.6 * 100 * prev, 100 * prev)
  ggplot() +
    geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.5) +
    geom_line(data = cd$ref, aes(threshold, all), colour = "grey30", linewidth = 0.7, linetype = "22") +
    geom_line(data = cd$d, aes(threshold, nb100, colour = algorithm, linetype = algorithm), linewidth = 0.7) +
    annotate("text", x = xmax, y = 0, label = "Treat no one", hjust = 1, vjust = -0.5, size = 3, colour = "grey30") +
    annotate("text", x = { o <- (prev - ylim[1] * 0.85 / 100) / (1 - prev); o / (1 + o) } - 0.006, y = ylim[1] * 0.85,
             label = "Treat everyone", hjust = 1, size = 3, colour = "grey30") +
    scale_colour_manual(values = cols, labels = lab[ord], name = "Algorithm or score\n(sensitivity / specificity)") +
    scale_linetype_manual(values = ltys, labels = lab[ord], name = "Algorithm or score\n(sensitivity / specificity)") +
    scale_x_continuous(breaks = seq(0, xmax, by = 0.05), labels = xlabs, expand = c(0, 0), limits = c(0, xmax)) +
    coord_cartesian(ylim = ylim) +
    labs(x = "Decision threshold: probability of tuberculosis at which treatment is started\n(in brackets: children without tuberculosis treated for each child with tuberculosis treated, at the margin)",
         y = "Net benefit per 100 children evaluated", title = title) +
    theme_classic(base_size = 10) +
    theme(legend.position = if (legend) "right" else "none", legend.key.width = unit(1.1, "cm"),
          plot.title = element_text(size = 10, face = "bold"), axis.title.x = element_text(size = 8.5))
}
ggsave(file.path(out, "figure2_decision_curves_prev10.png"), curve_plot(0.10), width = 9.5, height = 5, dpi = 300)
f2 <- (curve_plot(0.05, title = "A  Prevalence 5%", legend = FALSE) + curve_plot(0.20, title = "B  Prevalence 20%")) +
  plot_layout(guides = "collect", axis_titles = "collect")
ggsave(file.path(out, "figureS1_decision_curves_prev05_prev20.png"), f2, width = 12, height = 5, dpi = 300)

# Figure 3: range of thresholds with net benefit above both defaults, by prevalence
rng <- per100[per100$prevalence %in% MAIN, ]
rng$algorithm <- factor(rng$algorithm, levels = rev(ord))
rng$prev_lab <- factor(sprintf("Prevalence %.0f%%", 100 * rng$prevalence), levels = sprintf("Prevalence %.0f%%", 100 * MAIN))
f3 <- ggplot(rng) +
  geom_vline(aes(xintercept = prevalence), colour = "grey60", linetype = "22") +
  geom_segment(aes(x = range_lower, xend = range_upper, y = algorithm, yend = algorithm), linewidth = 2.2, colour = "#0072B2") +
  geom_text(aes(x = range_upper, y = algorithm, label = sprintf("%.1f to %.1f%%", 100 * range_lower, 100 * range_upper)),
            hjust = -0.1, size = 2.7) +
  facet_wrap(~prev_lab, nrow = 1) +
  scale_x_continuous(labels = function(x) sprintf("%.0f%%", 100 * x), limits = c(0, 0.62), breaks = seq(0, 0.6, 0.1)) +
  labs(x = "Decision threshold", y = NULL) +
  theme_classic(base_size = 10) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(file.path(out, "extra_threshold_ranges_three_prevalences.png"), f3, width = 10.5, height = 3.6, dpi = 300)

# ---- 6b. Figures 1 and 3 of the paper ---------------------------------------------------------------
# Figure "accuracy": published sensitivity and specificity (95% CI), and what each algorithm does with
# 10 children with TB and 90 without (prevalence 10%). Algorithms ordered by sensitivity, as elsewhere.
ylev <- rev(ord)
acc <- rbind(data.frame(algorithm = gun$short, measure = "Sensitivity", est = gun$se, lo = gun$se_lo, hi = gun$se_hi),
             data.frame(algorithm = gun$short, measure = "Specificity", est = gun$sp, lo = gun$sp_lo, hi = gun$sp_hi))
acc$algorithm <- factor(acc$algorithm, levels = ylev)
acc$panel <- factor(ifelse(acc$measure == "Sensitivity", "A  Sensitivity (95% CI)", "B  Specificity (95% CI)"),
                    levels = c("A  Sensitivity (95% CI)", "B  Specificity (95% CI)"))
TREAT <- "#2a78d6"; NOTREAT <- "#d9d8d4"; INK <- "#0b0b0b"; INK2 <- "#52514e"
p10 <- per100[abs(per100$prevalence - 0.10) < 1e-9, ]
if (nrow(p10) != 10) fail("expected 10 rows at prevalence 10% for the accuracy figure")
cons <- rbind(
  data.frame(algorithm = p10$algorithm, panel = "C  Of 10 children with tuberculosis", status = "Started on treatment", n = p10$tp_per100),
  data.frame(algorithm = p10$algorithm, panel = "C  Of 10 children with tuberculosis", status = "Not started on treatment", n = p10$fn_per100),
  data.frame(algorithm = p10$algorithm, panel = "D  Of 90 children without tuberculosis", status = "Started on treatment", n = p10$fp_per100),
  data.frame(algorithm = p10$algorithm, panel = "D  Of 90 children without tuberculosis", status = "Not started on treatment", n = p10$fp_per100 * 0 + (90 - p10$fp_per100)))
if (max(abs(tapply(cons$n, list(cons$algorithm, cons$panel), sum) - rep(c(10, 90), each = 10))) > 1e-9)
  fail("accuracy figure: bars do not add to 10 and 90 children")
cons$algorithm <- factor(cons$algorithm, levels = ylev)
cons$status <- factor(cons$status, levels = c("Not started on treatment", "Started on treatment"))
treated_lab <- cons[cons$status == "Started on treatment", ]
fa <- ggplot(acc, aes(y = algorithm)) +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.6, colour = INK2, orientation = "y") +
  geom_point(aes(x = est), size = 2.4, colour = INK) +
  geom_text(aes(x = 1.02, label = sprintf("%.2f (%.2f to %.2f)", est, lo, hi)), hjust = 0, size = 2.6, colour = INK2) +
  facet_wrap(~panel, nrow = 1) +
  scale_x_continuous(limits = c(0, 1.55), breaks = seq(0, 1, 0.25), labels = function(x) sprintf("%.2f", x)) +
  labs(x = NULL, y = NULL) + theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0),
        panel.grid.major.y = element_line(colour = "#ecebe7", linewidth = 0.3))
fc <- ggplot(cons, aes(y = algorithm, x = n, fill = status)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.4) +
  geom_text(data = treated_lab, mapping = aes(y = algorithm, x = n, label = sprintf("%.1f", n)), hjust = -0.15, size = 2.6,
            colour = INK, inherit.aes = FALSE) +
  facet_wrap(~panel, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = c("Started on treatment" = TREAT, "Not started on treatment" = NOTREAT), breaks = c("Started on treatment", "Not started on treatment"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.04)), breaks = function(l) if (max(l) < 20) c(0, 5, 10) else c(0, 30, 60, 90)) +
  labs(x = "Children per 100 evaluated (prevalence 10%)", y = NULL) + theme_classic(base_size = 10) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", hjust = 0), legend.position = "bottom",
        axis.text.y = element_blank(), axis.ticks.y = element_blank())
fig_acc <- (fa | fc) + plot_layout(widths = c(1.15, 1))
ggsave(file.path(out, "figure1_accuracy_and_consequences.png"), fig_acc, width = 13, height = 4.8, dpi = 300)

# Figure "ranges": range of thresholds in which each algorithm beats both treating every child and treating
# no child, one bar per prevalence, on a log axis (thresholds are odds-like: each step is a fixed ratio of
# unnecessary treatments per child with tuberculosis treated).
RP <- c(0.01, 0.05, 0.10, 0.20, 0.384)
SEQ <- setNames(c("#b7d3f6", "#6da7ec", "#2a78d6", "#184f95", "#0d366b"), c("1%", "5%", "10%", "20%", "38.4% (source data)"))
rg <- per100[round(per100$prevalence, 3) %in% RP, c("prevalence", "algorithm", "range_lower", "range_upper")]
if (nrow(rg) != 50) fail("ranges figure: expected 50 rows (10 algorithms x 5 prevalences)")
rg$prev <- factor(names(SEQ)[match(round(rg$prevalence, 3), RP)], levels = rev(names(SEQ)))
rg$algorithm <- factor(rg$algorithm, levels = ylev)
lx <- function(x) sprintf("%s%%\n(%s)", ifelse(100 * x < 1, sprintf("%.1f", 100 * x), sprintf("%.0f", 100 * x)), sprintf("%.0f", (1 - x) / x))
fr <- ggplot(rg, aes(y = algorithm, colour = prev)) +
  geom_linerange(aes(xmin = range_lower, xmax = range_upper), linewidth = 2.2, position = position_dodge(width = 0.82)) +
  scale_colour_manual(values = SEQ, breaks = names(SEQ), name = "Assumed prevalence of\ntuberculosis among\nchildren scored") +
  scale_x_log10(breaks = c(0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5), labels = lx, limits = c(0.002, 0.75)) +
  labs(x = "Decision threshold, log scale (in brackets: unnecessary treatments accepted for each child with tuberculosis treated)", y = NULL) +
  theme_classic(base_size = 10) +
  theme(panel.grid.major.x = element_line(colour = "#ecebe7", linewidth = 0.3), legend.key.height = unit(0.5, "cm"),
        axis.title.x = element_text(size = 9))
ggsave(file.path(out, "figure3_threshold_ranges_by_prevalence.png"), fr, width = 10, height = 6.2, dpi = 300)
say("Wrote figures 1 and 3 (accuracy and consequences; ranges by prevalence on a log axis)")

# Original function's own figure, for the record (unchanged code)
ggsave(file.path(out, "original_dca_plot_prev10.png"), env$dca_plot(tests_tb, prevalence = 0.10), width = 9, height = 5, dpi = 200)

say("Wrote tables and figures to output/")
writeLines(c(paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M")), R.version.string,
             paste("ggplot2", packageVersion("ggplot2")), log_lines), file.path(out, "run_log.txt"))
