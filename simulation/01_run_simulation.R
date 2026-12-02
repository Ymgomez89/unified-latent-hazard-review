#===============================================================================
# Simulation study: recovery of the latent mechanism (Section 5 of the paper)
# Run from the repository root:  Rscript simulation/01_run_simulation.R
# "On the unification of frailty, cure rate and compound models"
#
# Main changes with respect to codigo_unificacion_cura_y_fragilidad.R
#  [1] Censoring is now INDEPENDENT of the latent variable Z. In the original
#      code, c_i = (1-cens) quantile of T | Z_i, X_i, so censoring depended on
#      the unobserved Z (informative censoring), which biases the frailty
#      variance and the model-selection results.
#  [2] Mixture-Frailty survival/hazard for MISE: the likelihood uses
#      p = plogis(-W gamma) as the SUSCEPTIBLE probability, but surv/hazard
#      functions take p as the CURE probability. The original code passed the
#      susceptible probability, inflating MISE (e.g. 6.0 instead of 0.07).
#  [3] Numerically stable survival/hazard functions when theta -> 0
#      ((1+theta*H)^(-1/theta) returns 1 when theta ~ 1e-300).
#  [4] Optimisation: nlminb with several starting values (warm starts from the
#      nested models) and a final BFGS polish. In the original code Nelder-Mead
#      with the default maxit = 500 did not converge in 100% of the
#      Mixture-Frailty fits and in 30-70% of the frailty/compound fits.
#  [5] Standard errors are not needed for model selection; they are no longer
#      computed inside the loop, so replicates are not discarded when a Hessian
#      is singular. Failed fits are recorded (NA) instead of being regenerated.
#  [6] v3: covariates in BOTH parts of every model. Latency: X1 ~ N(0,1),
#      X2 ~ N(0,1) (beta = (1, -0.5)). Cure part: logit P(cure | x) =
#      g0 + g1*X1 + g2*X3, with X1 shared with the latency and X3 ~ Bern(0.5)
#      specific to the cure part; (g1, g2) = (-0.5, 1) and g0 calibrated so
#      that the AVERAGE cure fraction equals 0.2 or 0.5. The cure models are
#      fitted with the same cure covariates (X1, X3).
#      Identifiability with a parametric latency holds regardless of the form
#      of p(x) and of covariate sharing (Li, Taylor & Sy 2001, Thms 3 and 5;
#      Hanin & Huang 2014, Prop. 3).
#  [8] v3: common sign convention: the logistic predictor W %*% g gives the
#      CURE probability in both PTCR and Mixture-Frailty models.
#  [7] Seed per scenario (reproducible), results saved with column names,
#      AIC and BIC stored, normalised ISE (divided by the integration length).
#===============================================================================

library(survival)

#------------------------------------------------------------------------------
# 0. Settings
#------------------------------------------------------------------------------
out_dir   <- "simulation/results"      # relative to the repository root
dir.create(out_dir, showWarnings = FALSE)
replicas  <- 1000
lambda    <- 0.5
rho       <- 1.5
betap     <- c(1, -0.5)
gam       <- c(-0.5, 1)                # cure effects of (X1, X3); intercept calibrated

#------------------------------------------------------------------------------
# 1. Negative log-likelihoods (unconstrained parametrisation)
#    psi: beta (2), log(lambda), log(rho), [log(theta)], cure part gamma first
#    for the cure models, as in the original code.
#------------------------------------------------------------------------------
H0f   <- function(t, eta, l, r) l * exp(eta) * t^r
logh0 <- function(t, eta, l, r) eta + log(l) + log(r) + (r - 1) * log(t)

nll.weibull <- function(psi, t, d, X, W) {
  eta <- c(X %*% psi[1:2]); l <- exp(psi[3]); r <- exp(psi[4])
  -sum(-H0f(t, eta, l, r) + d * logh0(t, eta, l, r))
}
nll.compound <- function(psi, t, d, X, W) {           # zero-truncated Poisson
  eta <- c(X %*% psi[1:2]); l <- exp(psi[3]); r <- exp(psi[4]); th <- exp(psi[5])
  H <- H0f(t, eta, l, r); S <- exp(-H)
  logS <- log(expm1(th * S)) - log(expm1(th))
  logf <- logh0(t, eta, l, r) - H + log(th) + th * S - log(expm1(th))
  -sum(d * logf + (1 - d) * logS)
}
nll.frailty <- function(psi, t, d, X, W) {            # gamma, mean 1, var theta
  eta <- c(X %*% psi[1:2]); l <- exp(psi[3]); r <- exp(psi[4]); th <- exp(psi[5])
  H <- H0f(t, eta, l, r)
  logS <- -log1p(th * H) / th
  logf <- logh0(t, eta, l, r) - (1 / th + 1) * log1p(th * H)
  -sum(d * logf + (1 - d) * logS)
}
nll.ptcr <- function(psi, t, d, X, W) {               # plogis(W g) = CURE probability
  k <- ncol(W); g <- psi[1:k]
  eta <- c(X %*% psi[k + 1:2]); l <- exp(psi[k + 3]); r <- exp(psi[k + 4])
  pc <- plogis(c(W %*% g)); th <- -log(pc)
  H <- H0f(t, eta, l, r); F0 <- -expm1(-H)
  logS <- -th * F0
  logf <- log(th) + logh0(t, eta, l, r) - H - th * F0
  -sum(d * logf + (1 - d) * logS)
}
nll.mixfrail <- function(psi, t, d, X, W) {           # plogis(W g) = CURE probability
  k <- ncol(W); g <- psi[1:k]
  eta <- c(X %*% psi[k + 1:2]); l <- exp(psi[k + 3]); r <- exp(psi[k + 4]); th <- exp(psi[k + 5])
  ps <- plogis(-c(W %*% g))                      # susceptible = 1 - cure
  H <- H0f(t, eta, l, r)
  logS <- log(1 - ps + ps * exp(-log1p(th * H) / th))
  logf <- log(ps) + logh0(t, eta, l, r) - (1 / th + 1) * log1p(th * H)
  -sum(d * logf + (1 - d) * logS)
}

#------------------------------------------------------------------------------
# 2. Robust fitting: several starts + nlminb + BFGS polish
#------------------------------------------------------------------------------
fit.one <- function(nll, starts, t, d, X, W) {
  best <- NULL
  for (s in starts) {
    o <- try(nlminb(s, nll, t = t, d = d, X = X, W = W,
                    control = list(eval.max = 5000, iter.max = 3000)), silent = TRUE)
    if (inherits(o, "try-error") || !is.finite(o$objective)) next
    if (is.null(best) || o$objective < best$objective) best <- o
  }
  if (is.null(best)) return(list(par = NA, value = NA, conv = 99))
  o2 <- try(optim(best$par, nll, t = t, d = d, X = X, W = W, method = "BFGS",
                  control = list(maxit = 2000, reltol = 1e-12)), silent = TRUE)
  if (!inherits(o2, "try-error") && is.finite(o2$value) && o2$value <= best$objective)
    return(list(par = o2$par, value = o2$value, conv = o2$convergence))
  list(par = best$par, value = best$objective, conv = best$convergence)
}

fit.all <- function(t, d, X, W) {
  n <- length(t); k <- ncol(W)
  # Weibull start from survreg (AFT -> PH)
  sr <- try(survreg(Surv(t, d) ~ X, dist = "weibull"), silent = TRUE)
  if (inherits(sr, "try-error")) st <- c(0, 0, log(1 / mean(t)), 0) else {
    sc <- sr$scale; cf <- coef(sr)
    st <- c(-cf[-1] / sc, -cf[1] / sc, -log(sc)) }
  st <- unname(st)
  f1 <- fit.one(nll.weibull, list(st, c(0, 0, 0, 0)), t, d, X, W)
  w  <- if (is.na(f1$par[1])) st else f1$par
  f2 <- fit.one(nll.compound, list(c(w, -2), c(w, 0), c(w, 1)), t, d, X, W)
  f3 <- fit.one(nll.frailty,  list(c(w, -2), c(w, -0.5), c(w, 0.5)), t, d, X, W)
  # crude cure guess from the Kaplan-Meier tail
  km <- survfit(Surv(t, d) ~ 1); p0 <- min(max(min(km$surv), 0.05), 0.9)
  g0 <- c(qlogis(p0), rep(0, k - 1))             # cure = plogis(W g)
  f4 <- fit.one(nll.ptcr, list(c(g0, w), c(g0, w[1:2], w[3] + 1, w[4]),
                               c(rep(0, k), w)), t, d, X, W)
  fr <- if (is.na(f3$par[1])) c(w, 0) else f3$par
  g4 <- if (is.na(f4$par[1])) g0 else f4$par[1:k] # warm start from the PTCR fit
  f5 <- fit.one(nll.mixfrail, list(c(-4.6, rep(0, k - 1), fr),
                                   c(g0, w, log(0.3)), c(g0, w, 0),
                                   c(g4, w, log(0.5))), t, d, X, W)
  list(f1, f2, f3, f4, f5)
}

#------------------------------------------------------------------------------
# 3. Stable survival functions (p = CURE probability in all of them)
#------------------------------------------------------------------------------
gamma.LT <- function(H, th) if (th < 1e-8) exp(-H) else exp(-log1p(th * H) / th)
surv.general <- function(x, l, r, eta, th = 0, pc = 0, model = 1) {
  H <- l * x^r * exp(eta)
  switch(model,
         exp(-H),
         expm1(th * exp(-H)) / expm1(th),
         gamma.LT(H, th),
         exp(log(pc) * (-expm1(-H))),            # = exp(-theta (1 - S0)), theta = -log(pc)
         pc + (1 - pc) * gamma.LT(H, th))
}
nISE.surv <- function(par1, par2, X, max.t, m1, m2, ngrid = 500) {
  tt <- seq(0, max.t, length = ngrid)
  eta1 <- c(X %*% par1$beta); eta2 <- c(X %*% par2$beta)
  ise <- sapply(seq_len(nrow(X)), function(i) {
    e <- (surv.general(tt, par1$l, par1$r, eta1[i], par1$th, par1$pc[i], m1) -
          surv.general(tt, par2$l, par2$r, eta2[i], par2$th, par2$pc[i], m2))^2
    sum((e[-1] + e[-ngrid]) / 2) * diff(tt)[1]
  })
  mean(ise) / max.t                               # normalised by integration length
}
extract <- function(f, model, W) {
  ps <- f$par; n <- nrow(W); k <- ncol(W)
  if (model <= 3) return(list(beta = ps[1:2], l = exp(ps[3]), r = exp(ps[4]),
                              th = if (model == 1) 0 else exp(ps[5]), pc = rep(0, n)))
  g <- ps[1:k]; b <- ps[k + 1:2]; l <- exp(ps[k + 3]); r <- exp(ps[k + 4])
  if (model == 4) return(list(beta = b, l = l, r = r, th = 0, g = g, pc = plogis(c(W %*% g))))
  list(beta = b, l = l, r = r, th = exp(ps[k + 5]), g = g,
       pc = plogis(c(W %*% g)))                   # [2],[8] cure probability
}

#------------------------------------------------------------------------------
# 4. Data generation with censoring independent of Z
#------------------------------------------------------------------------------
rztpois <- function(n, lam) qpois(runif(n, exp(-lam), 1), lam)
# covariates: X = latency design (X1, X2), W = cure design (1, X1, X3)
rcov <- function(n) {
  X1 <- rnorm(n); X2 <- rnorm(n); X3 <- rbinom(n, 1, 0.5)
  list(X = cbind(X1, X2), W = cbind(1, X1, X3))
}
pcure <- function(W, g0) plogis(c(W %*% c(g0, gam)))
# intercept g0 such that the average cure fraction equals 'cure'
calibrate.g0 <- function(cure, npilot = 2e5) {
  W <- rcov(npilot)$W
  uniroot(function(g0) mean(pcure(W, g0)) - cure, c(-20, 20))$root
}
# pc: vector of individual cure probabilities (cases 4 and 5)
rZ <- function(n, case, theta, pc) {
  switch(case, rep(1, n), rztpois(n, theta),
         rgamma(n, shape = 1 / theta, rate = 1 / theta),
         rpois(n, -log(pc)),
         rbinom(n, 1, 1 - pc) * rgamma(n, shape = 1 / theta, rate = 1 / theta))
}
rT <- function(X, z) {                            # T | Z, X ; Inf if Z = 0
  mu <- lambda * exp(c(X %*% betap)) * z
  out <- rep(Inf, length(z)); i <- mu > 0
  out[i] <- (-log(runif(sum(i))) / mu[i])^(1 / rho); out
}
# tau_u such that P(T > min(U, C) | Z > 0) = cens, with U ~ Unif(0, tau_u):
# 'cens' is the censoring proportion among SUSCEPTIBLE individuals; overall
# censoring is reported from the data.
calibrate.tau <- function(case, theta, g0, cens, C, npilot = 2e4) {
  cv <- rcov(npilot); X <- cv$X
  pc <- if (case %in% 4:5) pcure(cv$W, g0) else rep(0, npilot)
  z <- rZ(npilot, case, theta, pc)
  y <- rT(X, z)[z > 0]; u01 <- runif(length(y))
  f <- function(tau) mean(y > pmin(u01 * tau, C)) - cens
  if (f(1e6) > 0) { warning("target censoring not attainable; tau_u = Inf"); return(Inf) }
  uniroot(f, c(1e-4, 1e6))$root
}

#------------------------------------------------------------------------------
# 5. Scenarios (same grid as the original code)
#------------------------------------------------------------------------------
n.seq <- c(100, 200, 500); cens.seq <- c(0.10, 0.50)
theta.seq <- c(0.5, 1); cure.seq <- c(0.2, 0.5)
cases <- expand.grid(n = n.seq, case = 1, cens = cens.seq, theta = 0, cure = 0, C = 10)
cases <- rbind(cases, expand.grid(n = n.seq, case = 2:3, cens = cens.seq, theta = theta.seq, cure = 0, C = 10))
cases <- rbind(cases, expand.grid(n = n.seq, case = 4, cens = cens.seq, theta = 0, cure = cure.seq, C = c(10, 50)))
cases <- rbind(cases, expand.grid(n = n.seq, case = 5, cens = cens.seq, theta = theta.seq, cure = cure.seq, C = c(10, 50)))

run.scenario <- function(i, R = replicas) {
  sc <- cases[i, ]; n <- sc$n; case <- sc$case
  set.seed(2100 + i)                               # [7] seed per scenario
  g0  <- if (case %in% 4:5) calibrate.g0(sc$cure) else NA
  tau <- calibrate.tau(case, sc$theta, g0, sc$cens, sc$C)
  cv  <- rcov(n); X <- cv$X; W <- cv$W            # fixed design within a scenario
  pc.true <- if (case %in% 4:5) pcure(W, g0) else rep(0, n)
  truth <- list(beta = betap, l = lambda, r = rho, th = sc$theta, pc = pc.true)
  out <- vector("list", R)
  for (j in 1:R) {
    z <- rZ(n, case, sc$theta, pc.true); y <- rT(X, z)
    cc <- pmin(runif(n, 0, tau), sc$C)
    t <- pmin(y, cc); d <- as.numeric(y <= cc)
    fits <- fit.all(t, d, X, W)
    ll   <- -sapply(fits, `[[`, "value")
    k    <- c(4, 5, 5, ncol(W) + 4, ncol(W) + 5)
    conv <- sapply(fits, `[[`, "conv")
    max.t <- max(t)
    nise <- sapply(1:5, function(m) if (is.na(fits[[m]]$par[1])) NA else
      nISE.surv(extract(fits[[m]], m, W), truth, X, max.t, m, case))
    est <- sapply(1:5, function(m) if (is.na(fits[[m]]$par[1])) rep(NA, 6) else {
      e <- extract(fits[[m]], m, W)
      gg <- if (m >= 4) e$g else rep(NA, 3)
      c(e$beta, mean(e$pc), gg) })
    out[[j]] <- c(cens.obs = 1 - mean(d), tau = tau,
                  setNames(ll, paste0("logLik", 1:5)),
                  setNames(-2 * ll + 2 * k, paste0("AIC", 1:5)),
                  setNames(-2 * ll + log(n) * k, paste0("BIC", 1:5)),
                  setNames(conv, paste0("conv", 1:5)),
                  setNames(nise, paste0("nISE", 1:5)),
                  setNames(c(est), paste0(rep(c("b1_", "b2_", "cure_", "g0_", "g1_", "g2_"), 5),
                                          rep(1:5, each = 6))),
                  g0.true = g0, cure.true = mean(pc.true))
  }
  res <- data.frame(scenario = i, sc, do.call(rbind, out), row.names = NULL)
  fn <- file.path(out_dir, sprintf("case%d_n%d_cens%.2f_theta%.1f_cure%.1f_C%d.csv",
                                   case, n, sc$cens, sc$theta, sc$cure, sc$C))
  write.csv(res, fn, row.names = FALSE)
  invisible(res)
}

#------------------------------------------------------------------------------
# 6. Run all scenarios (about 8 hours on one core; parallel on Linux/macOS)
#------------------------------------------------------------------------------
library(parallel)
n_cores <- max(1, detectCores() - 1)
if (.Platform$OS.type == "unix" && n_cores > 1) {
  invisible(mclapply(seq_len(nrow(cases)), run.scenario, mc.cores = n_cores))
} else {
  for (i in seq_len(nrow(cases))) run.scenario(i)
}
