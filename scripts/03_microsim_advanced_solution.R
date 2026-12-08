###############################################################################
# Microsimulation for Epidemiologistis: Advanced Microsimulation              #
# R labs                                                                      #
###############################################################################

#########
# Lab 3 Advanced microsimulation #
#########

source(file.path("functions", "plot_fun.R")) # plotting functions

# Hutterite data
asfrs_ht <- read.csv(file.path("data", "asfrs_ht.csv"),
                     header = TRUE)

#########################################################
# Discrete-event simulation of the reproductive process #
#########################################################

# The goal of this lab is to implement a model of the reproductive process for
# a cohort of women in a natural-fertility regime.

# Number of women in the simulated cohort.
n <- 8

###############################################################
# Fecundability: age pattern
###############################################################

# The probability of conceiving has a strong age pattern. It is zero before
# puberty, rises rapidly to a high level in the early twenties, and
# declines toward zero by around age 50.
#
# We model this age pattern with a simple Bernstein-polynomial expression. The
# aim is to generate a flexible family of curves with very few parameters.

# Reproductive ages from 10 to 50, in months.
a_min <- 10 * 12
a_max <- 50 * 12

# Scale age to the [0, 1] interval.
a_s <- 0:(a_max - a_min - 1) / (a_max - a_min - 1)

# Define the two polynomial bases.
b1 <- 3 * a_s * (1 - a_s)^2
b2 <- 3 * a_s^2 * (1 - a_s)

# Initial values for the coefficients.
beta1 <- 0.42
beta2 <- -0.06


# Exercise :
# Create phi, a vector with the monthly probability of conception from ages 10:50
phi <- b1 * beta1 + b2 * beta2

plot((0:(a_max - 1)) / 12, c(rep(0, a_min),phi), ylim = c(0, 0.25),
     xlab = "Age", ylab = "Monthly conception probability")

# We explore how the age pattern of conception probability changes when you modify
# the coefficient values.

beta1_1 <- 0.322
beta2_1 <- -0.008
lines((a_min:(a_max - 1)) / 12, b1 * beta1_1 + b2 * beta2_1, col = "red")

beta1_2 <- 0.52
beta2_2 <- -0.12
lines((a_min:(a_max - 1)) / 12, b1 * beta1_2 + b2 * beta2_2, col = "blue")

# We will treat all negative values as zero

# Exercise:
# Which part of the age pattern of phi is most affected by each coefficient?


###############################################################
# Age at marriage and individual exposure
###############################################################

# As in the previous lab, marriage marks the start of exposure in the 
# natural-fertility setting.

mu_m <- 20.3
sigma_m <- 1.18

sdlog <- sqrt(log1p((sigma_m / mu_m)^2))
meanlog <- log(mu_m) - 0.5 * sdlog^2

# Exercise:
# Simulate ages at marriage for 8 women, expressed in months. Use Integers.

wt_m <- round(rlnorm(n, meanlog, sdlog) * 12L)

wt_m / 12

# Exercise:
# For the first woman, create the vector of monthly conception probabilities
# that starts at marriage.

i <- 1
phi_one <- phi[wt_m[i]:length(phi)]

plot((wt_m[i]):(length(phi)) / 12, phi_one, type = "l", lwd = 3,
     xlab = "Age", ylab = "Monthly conception probability", bty = "n",
     main = "Exposure schedule for one woman")

abline(v = wt_m[i] / 12, lty = 3, lwd =2, col = "red")

text(x = wt_m[i] / 12,
     y = max(phi_one, na.rm = TRUE) * 0.7,
     labels = "Marriage",
     pos = 4,
     col = "red")

###############################################################
# Simulating a single trajectory
###############################################################

# Now we simulate one reproductive history. 
# Each month has one Bernoulli trial:
#
# runif(1) < monthly probability of conception
#
# After conception, we block the months of pregnancy plus post-partum
# non-susceptibility by setting those probabilities to NA.

# We again define a fixed post-partum non-susceptible period, in months.
delta <- 6 
block_length <- as.integer(round(9 + delta)) - 1L

# Exercise:
# Use a for loop to identify conceptions for the first woman. Store conceptions
# as months since birth.

wt_c_one <- integer(0L)

for (t in seq_along(phi_one)) {
  
  # If this month is blocked, skip it.
  if (is.na(phi_one[t])) {
    next
  }
  
  # Bernoulli conception draw for this month.
  if (runif(1) < phi_one[t]) {
    
    # Convert exposure-month t to absolute month since birth.
    wtc <- wt_m[i] - 1L + t
    wt_c_one <- c(wt_c_one, wtc)
    
    # Remove the woman from risk during pregnancy + post-partum
    # non-susceptibility.
    block_end <- min(length(phi_one), t + block_length)
    phi_one[t:block_end] <- NA
  }
}

# Age at conception and age at birth.
wt_b_one <- wt_c_one + 9L
wt_b_one / 12

hst_one <- data.frame(id = 1,
                      edad = wt_b_one / 12,
                      paridad = seq_along(wt_b_one))

plot_hst(hst_one, c(0.5, 1.5), 1)


###############################################################
# From one woman to a cohort
###############################################################

# The full model uses exactly the same logic, but each woman has her own
# exposure schedule. We store these schedules in a list.

phi_i <- lapply(wt_m, function(x) phi[x:length(phi)])

# Exercise:
# Inspect phi_i. What does each element contain? Why do the elements have
# different lengths?
#
length(phi_i)
lengths(phi_i)
head(phi_i[[1]])


# Now we loop over exposure time. At each time step, we draw conceptions for all
# women who are still in their exposure windows and not blocked.

# identify the woman with the longest exposure
maxt <- max(lengths(phi_i))

id <- integer(0L)   # id of women who conceive
wt_c <- integer(0L) # absolute conception month since birth


for (t in 1:maxt) {
  
  # Current probability for each woman. 
  # Values beyond each woman's exposure window are NA and ignored by which().
  phi_t <- vapply(phi_i, `[`, t, FUN.VALUE = numeric(1))
  
  # Women who conceive this month.
  ids <- which(runif(n) < phi_t)
  
  if (length(ids) != 0) {
    
    # Absolute month of conception = marriage month - 1 + exposure-month offset.
    wts <- wt_m[ids] - 1L + t
    id <- c(id, ids)
    wt_c <- c(wt_c, wts)
    
    # After conception, block gestation plus post-partum non-susceptibility.
    blk <- as.integer(round(9 + delta)) - 1L
    phi_i[ids] <- lapply(phi_i[ids], function(x) {
      x[t:min(length(x), t + blk)] <- NA
      x
    })
  }
}


# Convert conceptions to births.
wt_b <- wt_c + 9L

hst <- data.frame(id = id,
                  edad = wt_b / 12,
                  paridad = ave(id, id, FUN = seq_along))

plot_hst(hst, c(0.5, n + 0.5), n)



###############################################################
# Aggregating births into ASFRs
###############################################################

# The last step is to turn individual birth histories into an aggregate
# age-specific fertility schedule.

# Exercise:
# Aggregate births into single-year ASFRs from age 10 to 49.


births <- tabulate(floor(hst$edad) + 1L, nbins = 50L)
cbind(births, 0:49)
fx_vec <- births / n

out <- data.frame(age = 10:49,
                  fx = fx_vec[11:50],
                  row.names = NULL)

plot(out$age, out$fx, type = "b", pch = 16,
     xlab = "Age", ylab = "ASFR", bty = "n",
     main = "ASFR from the small simulated cohort")


###############################################################
# Put the pieces into a function
###############################################################

# Create a function called comfert_natural() that receives the required
# inputs and returns a series of age-specific fertility rates.

comfert_natural <- function(ini_c = 10000, # cohort size
                            beta1 = 0.56, # fecundability coefficient
                            beta2 = -0.053, # fecundability coefficient
                            delta = 10.33, # post-partum amenorrhea duration
                            mu_m = 20.74, # mean age at marriage
                            sigma_m = 2.36) { # sd of age at marriage

  # Fecundability.
  a_s <- (0:479) / 479
  phi <- c(rep(0, 120), 3 * a_s * (1 - a_s) * (beta1 * (1 - a_s) + beta2 * a_s))
  phi <- pmax(phi, 0)

  # age at marriage.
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

  out <- data.frame(age = 10:49, fx = fx_vec[11:50], row.names = NULL)
  return(out)
}

# Call comfert natural with default param values and plot the results

out <- comfert_natural()

plot(out$age, out$fx, type = "p", lwd = 1, col = "black",
     xlab = "Age", ylab = "ASFR", bty = "n")

# Compare to Hutterites
points(asfrs_ht$age[asfrs_ht$age %in% 10:49],
       asfrs_ht$fx[asfrs_ht$age %in% 10:49],
       pch = 19,
       col = alpha("purple", 0.65))

legend("topleft",
       legend = c("Simple discrete-time model", "Hutterites"),
       pch = c(1, 19),
       col = c("black", alpha("purple", 0.65)),
       bty = "n")

# Our schedule of ASFR has improved with respect to our previous model, but 
# still does not look anything like the Hutterite schedule. Can you find a 
# combination of parameter values that "fits" the observed data?
# before start calibrating that parameters, think about how modifying each
# parameter should affect the ASFR curve.


##############################################################################
# Sensitivity Analysis
##############################################################################
# The objective now is to understand the input-output mapping of the model.
# We vary one parameter at a time keeping the others fixed
# We focus on:
# mu_m: mean age at marriage
# delta: post-partum non-susceptible months
###############################################################

# Color palettes in base R.
pal_mu <- function(n) hcl.colors(n, palette = "Zissou1")
pal_dl <- function(n) hcl.colors(n, palette = "TealGrn")

# Baseline scenario.
asfr_base <- comfert_natural()

################################################################
# Sensitivity to mu_m: mean age at marriage
################################################################

mu_m <- 20.3
mu_grid <- seq(mu_m - 3, mu_m + 3, by = 1)

asfr_mu_list <- lapply(mu_grid, function(m) comfert_natural(mu_m = m))

fx_mu_mat <- do.call(cbind, lapply(asfr_mu_list, `[[`, "fx"))
col_mu <- pal_mu(length(mu_grid))
lbl_mu <- paste0("mu[m] = ", format(mu_grid, nsmall = 1))

# ASFR overlays.
plot(asfr_base$age, asfr_base$fx, type = "l", lwd = 3, col = "black",
     xlab = "Age", ylab = "ASFR", bty = "n",
     main = "ASFR when varying mean age at marriage")
matlines(asfr_base$age, fx_mu_mat, lty = 1, lwd = 2, col = col_mu)
legend("topright", bty = "n",
       legend = c(paste0("base: mu[m] = ", format(mu_m, nsmall = 1)), lbl_mu),
       lwd = c(3, rep(2, length(mu_grid))),
       col = c("black", col_mu),
       title = "mu_m")


# Exercise: 
# Describe what you observe in the plot




# Peak age vs. mean age at marriage.
peak_mu <- sapply(asfr_mu_list, function(df) df$age[which.max(df$fx)])
par(mar = c(4, 4, 2.5, 1))
plot(mu_grid, peak_mu, type = "b", pch = 16, lwd = 2, bty = "n",
     xlab = "Mean age at marriage", ylab = "Peak age",
     main = "Peak age vs. mean age at marriage",
     col = col_mu)
abline(h = asfr_base$age[which.max(asfr_base$fx)], lty = 3, col = "grey60")

# Exercise: 
# Describe what you observe in the plot




################################################################
# Sensitivity to delta: post-partum non-susceptibility
################################################################

delta <- 8.6
delta_grid <- seq(4, 14, by = 2)

asfr_dl_list <- lapply(delta_grid, function(d) comfert_natural(delta = d))

fx_dl_mat <- do.call(cbind, lapply(asfr_dl_list, `[[`, "fx"))
col_dl <- pal_dl(length(delta_grid))
lbl_dl <- paste0("delta = ", delta_grid, " m")

# ASFR overlays.
plot(asfr_base$age, asfr_base$fx, type = "l", lwd = 3, col = "black",
     xlab = "Age", ylab = "ASFR", bty = "n", ylim = c(0, 0.7),
     main = "ASFR when varying post-partum non-susceptibility")
matlines(asfr_base$age, fx_dl_mat, lty = 1, lwd = 2, col = col_dl)
legend("topright", bty = "n",
       legend = c(paste0("base: delta = ", format(delta, nsmall = 1), " m"), lbl_dl),
       lwd = c(3, rep(2, length(delta_grid))),
       col = c("black", col_dl),
       title = "delta")

# Exercise: 
# Describe what you observe in the plot




# Peak age vs. post-partum non-susceptibility.
peak_dl <- sapply(asfr_dl_list, function(df) df$age[which.max(df$fx)])
par(mar = c(4, 4, 2.5, 1))
plot(delta_grid, peak_dl, type = "b", pch = 16, lwd = 2, bty = "n",
     xlab = "delta (months)", ylab = "Peak age", ylim = c(10,40),
     main = "Peak age vs. post-partum non-susceptibility",
     col = col_dl)
abline(h = asfr_base$age[which.max(asfr_base$fx)], lty = 3, col = "grey60")


# Exercise: 
# Describe what you observe in the plot



### END ########################################################################