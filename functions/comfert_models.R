###############################################################################
# Shared model helpers for the PHDS 2026 fertility simulation labs
# Daniel Ciganda and Facundo Morini
###############################################################################

comfert_natural <- function(ini_c = 30000,
                            beta1 = 0.42,
                            beta2 = -0.06,
                            delta = 8.6,
                            mu_m = 20.3,
                            sigma_m = 1.1) {

  # Fecundability.
  as <- (0:479) / 479
  phi <- c(rep(0, 120), 3 * as * (1 - as) * (beta1 * (1 - as) + beta2 * as))
  phi <- pmax(phi, 0)

  # Age at marriage.
  sdlog <- sqrt(log1p((sigma_m / mu_m)^2))
  meanlog <- log(mu_m) - 0.5 * sdlog^2
  wt_m <- round(rlnorm(ini_c, meanlog, sdlog) * 12L)
  wt_m <- pmin(length(phi), pmax(1L, wt_m))

  # Individual exposure schedules.
  phi_i <- lapply(wt_m, function(x) phi[x:length(phi)])

  maxt <- max(lengths(phi_i))
  wt_c <- integer(0L)

  for (t in 1:maxt) {

    ids <- which(runif(ini_c) < vapply(phi_i, `[`, t, FUN.VALUE = numeric(1)))

    if (length(ids) != 0) {

      wts <- (wt_m[ids] - 1L) + t
      wt_c <- c(wt_c, wts)

      blk <- as.integer(round(9 + delta)) - 1L
      phi_i[ids] <- lapply(phi_i[ids], function(x) {
        x[t:min(length(x), t + blk)] <- NA
        x
      })
    }
  }

  if (length(wt_c) == 0L) {
    return(data.frame(age = 10:49, fx = 0))
  }

  age_birth <- (wt_c + 9L) / 12
  births <- tabulate(floor(age_birth) + 1L, nbins = 50L)
  fx_vec <- births / ini_c

  data.frame(age = 10:49, fx = fx_vec[11:50], row.names = NULL)
}

distance_asfr <- function(simulated, observed) {
  sqrt(mean((simulated$fx - observed$fx)^2))
}

run_comfert_design <- function(design, observed_asfr, ini_c = 2500) {
  distance <- vector("numeric", nrow(design))
  tfr <- vector("numeric", nrow(design))
  peak_age <- vector("numeric", nrow(design))

  for (i in seq_len(nrow(design))) {
    sim <- comfert_natural(ini_c = ini_c,
                           beta1 = design$beta1[i],
                           beta2 = design$beta2[i],
                           delta = design$delta[i],
                           mu_m = design$mu_m[i],
                           sigma_m = design$sigma_m[i])

    distance[i] <- distance_asfr(sim, observed_asfr)
    tfr[i] <- sum(sim$fx)
    peak_age[i] <- sim$age[which.max(sim$fx)]
  }

  cbind(design, distance = distance, tfr = tfr, peak_age = peak_age)
}

abc_filter <- function(simulation_table, acceptance_prop = 0.05) {
  n_accept <- max(1, as.integer(nrow(simulation_table) * acceptance_prop))
  head(simulation_table[order(simulation_table$distance), ], n = n_accept)
}
