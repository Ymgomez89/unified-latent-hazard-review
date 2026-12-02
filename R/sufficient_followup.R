#===============================================================================
# sufficient_followup.R
# Maller-Zhou test for sufficient follow-up (Maller and Zhou, 1996), in the
# form implemented in function testmz() of the R package npcure
# (Lopez-Cheda, Jacome and Lopez-de-Ullibarri, 2021).
#
#   H0: follow-up is NOT sufficient   vs   H1: follow-up is sufficient.
#   t_n  = largest observed time, t*_n = largest uncensored time,
#   N_n  = number of observations in the interval [2 t*_n - t_n, t*_n],
#   p-value = (1 - N_n / n)^n.
# A small p-value is evidence of sufficient follow-up.
#===============================================================================
mz_test <- function(time, status) {
  ok <- !is.na(time) & !is.na(status)
  time <- as.numeric(time[ok]); status <- as.integer(status[ok]); n <- length(time)
  t_n      <- max(time)
  t_star   <- max(time[status == 1])
  plateau  <- t_n - t_star
  left     <- max(0, t_star - plateau)
  N_n      <- sum(time >= left & time <= t_star)
  data.frame(n = n, events = sum(status), last_event = t_star, last_time = t_n,
             plateau = plateau, interval_left = left, N_n = N_n,
             p_value = (1 - N_n / n)^n)
}
