#===============================================================================
# Application 1 (Section 6.1): melanoma data of Andersen et al. (1993),
# available as data(melanoma) in package 'boot' (also MASS::Melanoma).
# n = 205, 57 deaths from melanoma (status = 1); other deaths and alive are
# censored (72% censoring). Run from the repository root:
#   Rscript applications/app1_melanoma_Andersen.R
#===============================================================================
source("R/unified_models.R")
source("R/sufficient_followup.R")
library(boot); data(melanoma)
dir.create("figures", showWarnings = FALSE)

t <- melanoma$time / 365.25                     # years
d <- as.numeric(melanoma$status == 1)           # death from melanoma
X <- cbind(thick = melanoma$thickness, ulcer = melanoma$ulcer)   # latency
W <- cbind(1, X)                                                  # cure part

#--- Kaplan-Meier (Figure 2) and sufficient follow-up test ---------------------
km <- survfit(Surv(t, d) ~ 1)
pdf("figures/KMmelanoma.pdf", 5, 4.5); par(mar = c(4.5, 4.5, 1, 1))
plot(km, xlab = "Time (in years)", ylab = "Survival function", las = 1, mark.time = FALSE)
dev.off()
print(mz_test(t, d), digits = 4)

#--- Unified models (Table 3) -------------------------------------------------
res <- fit_unified(t, d, X, W)
print(res$tab, digits = 6)
print(res$tests)
for (m in names(res$fits)) {
  cat("\n", m, "\n")
  print(round(cbind(estimate = res$fits[[m]]$par, se = res$fits[[m]]$se), 3))
}

#--- Empirical Bayes predictions of Z (Figure 6) -------------------------------
pdf("figures/zBern.pdf", 5, 4.5); par(mar = c(4.5, 4.5, 1, 1))
hist(res$Zhat$bernoulli, main = "", las = 1, xlab = expression(hat(Z)), ylab = "frequency",
     breaks = seq(0, 1, 0.1)); dev.off()
pdf("figures/zgamma.pdf", 5, 4.5); par(mar = c(4.5, 4.5, 1, 1))
hist(res$Zhat$gamma, main = "", las = 1, xlab = expression(hat(Z)), ylab = "frequency"); dev.off()

#--- Marginal hazard functions (Figure 7), thickness = 1.94 --------------------
f <- res$fits; tt <- seq(0.001, 20, length = 800)
haz <- function(x) {
  s <- f$weibull$par; l <- exp(s[3]); r <- exp(s[4]); e <- sum(x * s[1:2])
  h1 <- l * r * exp(e) * tt^(r - 1)
  s <- f$gamma$par; l <- exp(s[3]); r <- exp(s[4]); th <- exp(s[5]); e <- sum(x * s[1:2])
  hg <- l * r * exp(e) * tt^(r - 1) / (1 + th * l * exp(e) * tt^r)
  s <- f$mixture$par; pc <- plogis(sum(c(1, x) * s[1:3])); e <- sum(x * s[4:5])
  l <- exp(s[6]); r <- exp(s[7]); H <- l * exp(e) * tt^r
  hb <- (1 - pc) * l * r * exp(e) * tt^(r - 1) * exp(-H) / (pc + (1 - pc) * exp(-H))
  cbind(h1, hg, hb)
}
for (u in 0:1) {
  hh <- haz(c(1.94, u))
  pdf(sprintf("figures/h%d.pdf", u), 5, 4.5); par(mar = c(4.5, 4.5, 1, 1))
  matplot(tt, hh, type = "l", lty = c(1, 2, 4), col = c(1, "red", "blue"), lwd = 2, las = 1,
          xlab = "time (in years)", ylab = "hazard function", ylim = c(0, max(hh) * 1.05))
  legend("topright", c("Z=1", "gamma", "Bernoulli"), lty = c(1, 2, 4), col = c(1, "red", "blue"),
         lwd = 2, bty = "n")
  dev.off()
}
