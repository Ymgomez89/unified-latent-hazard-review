#===============================================================================
# unified_models.R : maximum likelihood fitting of the unified model
#   h(t | Z, x) = Z h0(t; x),  h0 Weibull:  H0(t; x) = lambda exp(x'beta) t^rho
# for seven latent distributions of Z. Covariates: X (latency, no intercept)
# and W (cure part, with intercept; logit P(Z = 0 | w) = w'gamma, i.e. the
# logistic predictor ALWAYS gives the CURE probability).
#===============================================================================
library(survival)
fit_unified <- function(t, d, X, W) {
  p <- ncol(X); k <- ncol(W); n <- length(t)
  H0f <- function(e, l, r) l * exp(e) * t^r
  lh0 <- function(e, l, r) e + log(l) + log(r) + (r - 1) * log(t)
  lat <- function(s, o) list(e = c(X %*% s[o + 1:p]), l = exp(s[o + p + 1]), r = exp(s[o + p + 2]))
  nll <- list(
   weibull = function(s) { a <- lat(s, 0); H <- H0f(a$e, a$l, a$r)
     -sum(-H + d * lh0(a$e, a$l, a$r)) },
   compound = function(s) { a <- lat(s, 0); th <- exp(s[p + 3]); H <- H0f(a$e, a$l, a$r); S <- exp(-H)
     -sum(d * (lh0(a$e, a$l, a$r) - H + log(th) + th * S - log(expm1(th))) +
          (1 - d) * (log(expm1(th * S)) - log(expm1(th)))) },
   gamma = function(s) { a <- lat(s, 0); th <- exp(s[p + 3]); H <- H0f(a$e, a$l, a$r)
     -sum(d * (lh0(a$e, a$l, a$r) - (1 / th + 1) * log1p(th * H)) - (1 - d) * log1p(th * H) / th) },
   mixture = function(s) { pc <- plogis(c(W %*% s[1:k])); a <- lat(s, k); H <- H0f(a$e, a$l, a$r)
     -sum(d * (log1p(-pc) + lh0(a$e, a$l, a$r) - H) + (1 - d) * log(pc + (1 - pc) * exp(-H))) },
   ptcr = function(s) { pc <- plogis(c(W %*% s[1:k])); th <- -log(pc); a <- lat(s, k)
     H <- H0f(a$e, a$l, a$r); F0 <- -expm1(-H)
     -sum(d * (log(th) + lh0(a$e, a$l, a$r) - H - th * F0) - (1 - d) * th * F0) },
   negbin = function(s) { pc <- plogis(c(W %*% s[1:k])); a <- lat(s, k); al <- exp(s[k + p + 3])
     eta <- (pc^(-al) - 1) / al; H <- H0f(a$e, a$l, a$r); F0 <- -expm1(-H)
     lS <- -log1p(al * eta * F0) / al
     -sum(d * (log(eta) + lh0(a$e, a$l, a$r) - H - (1 / al + 1) * log1p(al * eta * F0)) + (1 - d) * lS) },
   frailcure = function(s) { pc <- plogis(c(W %*% s[1:k])); a <- lat(s, k); th <- exp(s[k + p + 3])
     H <- H0f(a$e, a$l, a$r)
     -sum(d * (log1p(-pc) + lh0(a$e, a$l, a$r) - (1 / th + 1) * log1p(th * H)) +
          (1 - d) * log(pc + (1 - pc) * exp(-log1p(th * H) / th))) })
  fit1 <- function(f, starts) {
    best <- NULL
    for (s0 in starts) {
      o <- try(suppressWarnings(nlminb(s0, f, control = list(eval.max = 1e4, iter.max = 5e3))), silent = TRUE)
      if (!inherits(o, "try-error") && is.finite(o$objective) &&
          (is.null(best) || o$objective < best$objective)) best <- o
    }
    o2 <- suppressWarnings(optim(best$par, f, method = "BFGS", hessian = TRUE,
                                 control = list(maxit = 5000, reltol = 1e-12)))
    se <- tryCatch(sqrt(diag(solve(o2$hessian))), error = function(e) rep(NA, length(o2$par)))
    list(par = o2$par, se = se, ll = -o2$value, conv = o2$convergence, npar = length(o2$par))
  }
  sr <- survreg(Surv(t, d) ~ X, dist = "weibull")
  w0 <- unname(c(-coef(sr)[-1] / sr$scale, -coef(sr)[1] / sr$scale, -log(sr$scale)))
  km <- survfit(Surv(t, d) ~ 1); g0 <- c(qlogis(min(max(min(km$surv), .05), .9)), rep(0, k - 1))
  f <- list()
  f$weibull   <- fit1(nll$weibull,  list(w0))
  f$compound  <- fit1(nll$compound, list(c(w0, -2), c(w0, 0), c(w0, 1)))
  f$gamma     <- fit1(nll$gamma,    list(c(w0, -2), c(w0, 0), c(w0, 1)))
  f$mixture   <- fit1(nll$mixture,  list(c(g0, w0), c(rep(0, k), w0)))
  f$ptcr      <- fit1(nll$ptcr,     list(c(g0, w0), c(rep(0, k), w0)))
  f$negbin    <- fit1(nll$negbin,   list(c(f$ptcr$par, -3), c(f$mixture$par, 1), c(g0, w0, 0)))
  f$frailcure <- fit1(nll$frailcure, list(c(f$mixture$par, -2), c(f$mixture$par, 0), c(g0, w0, 0)))
  tab <- data.frame(model = names(f),
    Z = c("Z = 1", "Zero-truncated Poisson", "Gamma", "Bernoulli", "Poisson", "Negative binomial", "Zero-inflated gamma"),
    logLik = sapply(f, `[[`, "ll"), npar = sapply(f, `[[`, "npar"), conv = sapply(f, `[[`, "conv"))
  tab$AIC <- -2 * tab$logLik + 2 * tab$npar; tab$BIC <- -2 * tab$logLik + log(n) * tab$npar
  tab$cure_mean <- NA
  for (m in c("mixture", "ptcr", "negbin", "frailcure")) tab$cure_mean[tab$model == m] <- mean(plogis(c(W %*% f[[m]]$par[1:k])))
  lrt <- function(a, b) { s <- 2 * (f[[a]]$ll - f[[b]]$ll); c(stat = s, p = 0.5 * pchisq(s, 1, lower.tail = FALSE)) }
  tests <- rbind(gamma_vs_weibull = lrt("gamma", "weibull"), frailcure_vs_mixture = lrt("frailcure", "mixture"))
  # empirical Bayes predictions of Z (Equation (23)) for the Bernoulli and gamma models
  s <- f$mixture$par; a <- lat(s, k); pc <- plogis(c(W %*% s[1:k])); S0 <- exp(-H0f(a$e, a$l, a$r))
  Zb <- d + (1 - d) * (1 - pc) * S0 / (pc + (1 - pc) * S0)
  s <- f$gamma$par; a <- lat(s, 0); th <- exp(s[p + 3]); Zg <- (1 + th * d) / (1 + th * H0f(a$e, a$l, a$r))
  list(fits = f, tab = tab, tests = tests, Zhat = data.frame(bernoulli = Zb, gamma = Zg), p = p, k = k)
}
