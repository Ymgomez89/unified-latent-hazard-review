#===============================================================================
# Application 2 (Section 6.2): cutaneous melanoma, Hospital Cancer Registry of
# Sao Paulo (RHC/FOSP), invasive cases diagnosed 2000-2010, clinical stage
# II-IV (n = 2615). Event: death from cancer; other deaths and alive = censored.
# The analysis file is built by data-raw/01_extract_cohort_RHC.R.
# Run from the repository root:  Rscript applications/app2_melanoma_RHC.R
#===============================================================================
source("R/unified_models.R")
source("R/sufficient_followup.R")
dir.create("figures", showWarnings = FALSE)
dat <- read.csv("data/melanoma_RHC_SP_2000_2010_stageII_IV.csv")
dat$age10 <- (dat$age - 60) / 10
dat$male  <- as.numeric(dat$sex == "male")
dat$stageIII <- as.numeric(dat$stage == "III"); dat$stageIV <- as.numeric(dat$stage == "IV")
t <- dat$time; d <- dat$event
X <- as.matrix(dat[, c("age10", "male", "stageIII", "stageIV")]); W <- cbind(1, X)

#--- Descriptive follow-up summaries and sufficient follow-up test ------------
km  <- survfit(Surv(t, d) ~ 1); rkm <- survfit(Surv(t, 1 - d) ~ 1)
desc <- c(n = nrow(dat), events = sum(d), censoring = 1 - mean(d),
          other_deaths = mean(dat$status_last == "death_other"),
          lost = mean(dat$lost_followup == 1, na.rm = TRUE),
          median_FU_reverseKM = unname(summary(rkm)$table["median"]),
          KM_at_last_event = min(km$surv[km$time <= max(t[d == 1])]))
print(desc)
print(rbind(overall = mz_test(t, d),
            stage_II  = mz_test(t[dat$stage == "II"],  d[dat$stage == "II"]),
            stage_III = mz_test(t[dat$stage == "III"], d[dat$stage == "III"]),
            stage_IV  = mz_test(t[dat$stage == "IV"],  d[dat$stage == "IV"])), digits = 4)

#--- Unified models (Table 4) and sensitivity analysis (any death) ------------
res <- fit_unified(t, d, X, W)
print(res$tab, digits = 6); print(res$tests)
for (m in names(res$fits)) {
  cat("\n", m, "\n")
  print(round(cbind(estimate = res$fits[[m]]$par, se = res$fits[[m]]$se), 3))
}
res_os <- fit_unified(t, dat$event_any_death, X, W)
print(res_os$tab, digits = 6)

#--- Figure 8: Kaplan-Meier by stage and fitted marginal survival -------------
f <- res$fits; p <- ncol(X); k <- ncol(W); tt <- seq(0, 25, by = 0.1)
Sfit <- function(m, idx) rowMeans(sapply(idx, function(i) {
  s <- f[[m]]$par
  if (m == "gamma") {
    H <- exp(s[p + 1]) * exp(sum(X[i, ] * s[1:p])) * tt^exp(s[p + 2]); th <- exp(s[p + 3])
    return(exp(-log1p(th * H) / th))
  }
  pc <- plogis(sum(W[i, ] * s[1:k]))
  H <- exp(s[k + p + 1]) * exp(sum(X[i, ] * s[k + 1:p])) * tt^exp(s[k + p + 2]); th <- exp(s[k + p + 3])
  pc + (1 - pc) * exp(-log1p(th * H) / th)
}))
kmS <- survfit(Surv(t, d) ~ stage, data = dat)
pdf("figures/KM_RHC_melanoma.pdf", width = 7, height = 5)
plot(kmS, lty = 1, col = c("black", "grey40", "grey65"), conf.int = FALSE, mark.time = FALSE, lwd = 1.5,
     xlab = "Time since diagnosis (years)", ylab = "Melanoma-specific survival", ylim = c(0, 1))
for (st in c("II", "III", "IV")) {
  idx <- which(dat$stage == st)
  lines(tt, Sfit("frailcure", idx), lty = 2, lwd = 1.5); lines(tt, Sfit("gamma", idx), lty = 3, lwd = 1.5)
}
legend("topright", c("KM: stage II", "KM: stage III", "KM: stage IV", "Frailty cure (fitted)",
       "Gamma frailty (fitted)"), col = c("black", "grey40", "grey65", "black", "black"),
       lty = c(1, 1, 1, 2, 3), lwd = 1.5, bty = "n", cex = 0.85)
dev.off()
