#===============================================================================
# Reading and summarising the simulation results (v3)
# Works with the .csv files written by codigo_simulacion_v3.R
#
# Changes with respect to leyendo_resultados2.R
#  - The block that generated a FAKE "test dataset" when no result files were
#    found has been removed: the script now stops instead of silently plotting
#    synthetic numbers.
#  - Columns are read by name (no hard-coded positions such as 9, 20, 31...).
#  - AIC and BIC are both available; the number of parameters is not hard-coded.
#  - Figures by theta and by cure fraction aggregate over the remaining factors
#    (the previous figures overplotted several scenarios in the same cell).
#  - Monte Carlo standard errors, observed censoring and convergence rates are
#    reported. Labels are in English (journal requirement).
#===============================================================================
library(dplyr); library(tidyr); library(ggplot2); library(scales)

folder_path <- "simulation/results"
files <- list.files(folder_path, pattern = "^case.*\\.csv$", full.names = TRUE)
if (length(files) == 0) stop("No result files found in ", folder_path)
sim <- bind_rows(lapply(files, read.csv))

labs5 <- c("Weibull", "Compound (ZTP)", "Gamma frailty", "PTCR", "Frailty cure")
sim <- sim %>% mutate(
  true  = factor(labs5[case], levels = labs5),
  selA  = factor(labs5[apply(select(., AIC1:AIC5), 1, which.min)], levels = labs5),
  selB  = factor(labs5[apply(select(., BIC1:BIC5), 1, which.min)], levels = labs5),
  cens_lab = paste0("Censoring (susceptibles): ", 100 * cens, "%"),
  n_lab = factor(paste0("n = ", n), levels = paste0("n = ", c(100, 200, 500))))

#------------------------------------------------------------------------------
# 1. Selection matrices (AIC / BIC) with Monte Carlo standard errors
#------------------------------------------------------------------------------
# NOTE: count() creates a column named n; rename the sample-size column first
sim2 <- sim %>% rename(nsize = n)
selA <- sim2 %>% count(nsize, n_lab, cens_lab, true, sel = selA, .drop = FALSE) %>%
  group_by(nsize, n_lab, cens_lab, true) %>%
  mutate(R = sum(n), pct = 100 * n / R, mcse = 100 * sqrt(pct / 100 * (1 - pct / 100) / R)) %>%
  ungroup() %>% filter(R > 0) %>% mutate(correct = as.character(true) == as.character(sel))

heat <- function(d, title) {
  ggplot(d, aes(sel, factor(true, levels = rev(labs5)))) +
    geom_tile(aes(fill = pct, colour = correct), linewidth = 0.6, width = .92, height = .92) +
    geom_text(aes(label = sprintf("%.0f", pct), fontface = ifelse(correct, "bold", "plain")), size = 2.8) +
    scale_fill_gradient(low = "white", high = "grey35", limits = c(0, 100), name = "% selected") +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "transparent"), guide = "none") +
    labs(x = "Selected model", y = "Data-generating model", title = title) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
}
p1 <- heat(selA, NULL) + facet_grid(cens_lab ~ n_lab)
ggsave(file.path(folder_path, "selection_AIC_n_censoring.pdf"), p1, width = 10, height = 6.5)

# BIC version
selB <- sim2 %>% count(nsize, n_lab, cens_lab, true, sel = selB, .drop = FALSE) %>%
  group_by(nsize, n_lab, cens_lab, true) %>% mutate(R = sum(n), pct = 100 * n / R) %>%
  ungroup() %>% filter(R > 0) %>% mutate(correct = as.character(true) == as.character(sel))
ggsave(file.path(folder_path, "selection_BIC_n_censoring.pdf"),
       heat(selB, NULL) + facet_grid(cens_lab ~ n_lab), width = 10, height = 6.5)

# By frailty variance (cases 3 and 5) and by cure fraction (cases 4 and 5),
# aggregating over the remaining factors (no overplotting)
by_factor <- function(cases_used, fac, lab) {
  sim2 %>% filter(case %in% cases_used) %>%
    mutate(f = paste0(lab, " = ", .data[[fac]])) %>%
    count(n_lab, cens_lab, f, true, sel = selA, .drop = FALSE) %>%
    group_by(n_lab, cens_lab, f, true) %>% mutate(R = sum(n), pct = 100 * n / R) %>%
    ungroup() %>% filter(R > 0) %>% mutate(correct = as.character(true) == as.character(sel))
}
ggsave(file.path(folder_path, "selection_by_theta.pdf"),
       heat(by_factor(c(3, 5), "theta", "theta"), NULL) + facet_grid(f ~ n_lab + cens_lab),
       width = 12, height = 6)
ggsave(file.path(folder_path, "selection_by_cure.pdf"),
       heat(by_factor(c(4, 5), "cure", "p0"), NULL) + facet_grid(f ~ n_lab + cens_lab),
       width = 12, height = 6)

# Correct-selection rate as a function of n (diagonal of the AIC matrix)
p_line <- selA %>% filter(correct) %>%
  ggplot(aes(nsize, pct, linetype = true, shape = true, group = true)) +
  geom_line() + geom_point(size = 2) + facet_wrap(~ cens_lab) +
  scale_x_continuous(breaks = c(100, 200, 500)) + ylim(0, 100) +
  labs(x = "Sample size (n)", y = "Correct selection (%)", linetype = "True model", shape = "True model") +
  theme_minimal(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(folder_path, "identification_by_n.pdf"), p_line, width = 9, height = 5)

#------------------------------------------------------------------------------
# 2. Normalised ISE of the survival function (median and IQR, log scale)
#------------------------------------------------------------------------------
ise <- sim2 %>% select(case, true, nsize, cens_lab, starts_with("nISE")) %>%
  pivot_longer(starts_with("nISE"), names_to = "fit", values_to = "nISE") %>%
  mutate(fit = factor(labs5[as.integer(sub("nISE", "", fit))], levels = labs5))
p2 <- ggplot(ise, aes(fit, nISE)) + geom_boxplot(outlier.size = 0.3) +
  scale_y_log10() + facet_grid(cens_lab ~ true) +
  labs(x = "Fitted model", y = "Normalised ISE of S(t | x) (log scale)") +
  theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 90, hjust = 1))
ggsave(file.path(folder_path, "nISE_survival.pdf"), p2, width = 11, height = 6)

#------------------------------------------------------------------------------
# 3. Tables: observed censoring, convergence, bias/RMSE of beta1 and cure
#------------------------------------------------------------------------------
tab_cens <- sim2 %>% group_by(case, nsize, cens, theta, cure, C) %>%
  summarise(R = n(), cens_obs = mean(cens.obs), .groups = "drop")
tab_conv <- sim2 %>% group_by(case, nsize) %>%
  summarise(across(conv1:conv5, ~ mean(.x != 0, na.rm = TRUE)), .groups = "drop")
tab_est <- sim2 %>% mutate(
  b1_hat = case_when(case == 1 ~ b1_1, case == 2 ~ b1_2, case == 3 ~ b1_3, case == 4 ~ b1_4, TRUE ~ b1_5),
  cure_hat = case_when(case == 4 ~ cure_4, case == 5 ~ cure_5, TRUE ~ NA_real_),
  g0_hat = case_when(case == 4 ~ g0_4, case == 5 ~ g0_5, TRUE ~ NA_real_),
  g1_hat = case_when(case == 4 ~ g1_4, case == 5 ~ g1_5, TRUE ~ NA_real_),
  g2_hat = case_when(case == 4 ~ g2_4, case == 5 ~ g2_5, TRUE ~ NA_real_)) %>%
  group_by(case, nsize, cens, theta, cure, C) %>%
  summarise(bias_b1 = mean(b1_hat - 1), rmse_b1 = sqrt(mean((b1_hat - 1)^2)),
            bias_cure = mean(cure_hat - cure.true), rmse_cure = sqrt(mean((cure_hat - cure.true)^2)),
            bias_g0 = mean(g0_hat - g0.true), rmse_g0 = sqrt(mean((g0_hat - g0.true)^2)),
            bias_g1 = mean(g1_hat + 0.5), rmse_g1 = sqrt(mean((g1_hat + 0.5)^2)),
            bias_g2 = mean(g2_hat - 1),   rmse_g2 = sqrt(mean((g2_hat - 1)^2)),
            .groups = "drop")
write.csv(tab_cens, file.path(folder_path, "table_observed_censoring.csv"), row.names = FALSE)
write.csv(tab_conv, file.path(folder_path, "table_convergence.csv"), row.names = FALSE)
write.csv(tab_est,  file.path(folder_path, "table_bias_rmse_true_model.csv"), row.names = FALSE)
write.csv(selA,     file.path(folder_path, "table_selection_AIC.csv"), row.names = FALSE)
