###############################################################################
# Microsimulation for Epidemiologists               #
# R labs                                                                      #
###############################################################################

#########
# Lab 2: Microsimulation #
#########

#########################################################
# Discrete-event simulation of the reproductive process #
#########################################################

# Introduction

# In this first lab we build reproductive histories in a natural fertility 
# setting. The model is intentionally simple. For now, we assume one constant
# monthly probability of conception and a fixed non-susceptible interval after
# each birth. These strong assumptions make the mechanics transparent before we
# introduce age-specific fecundability and behavioural regulation in later labs.
#
# We use the Hutterite fertility schedule as a visual benchmark. The Hutterites
# are a classic reference population for natural fertility.

source(file.path("functions", "plot_fun.R")) # plotting functions

# Hutterite data
asfrs_ht <- read.csv(file.path("data", "asfrs_ht.csv"), header = TRUE)
plot_asfr(dat = asfrs_ht)

# The next step is a first approximation to a model of the complete
# reproductive process.

# Natural fertility and the beginning of exposure

# In a natural-fertility regime we are not modelling deliberate decisions to
# stop or space births through contraception. The main engine of the model is
# therefore the timing of exposure to the risk of conception and the periods in
# which a woman is temporarily not exposed because of pregnancy and post-partum
# amenorrhea.
#
# We use age at marriage as the beginning of the reproductive process
# because, in most natural fertility settings, it defines the start of regular
# exposure to conception risk. 

# To model age at marriage in our simulated cohort we use a log-normal 
# distribution, which provides a good fit to the empirical distribution
# of ages at first marriage in natural fertility populations.

# We start with a cohort of 8 women/couples
n <- 8

# a mean age at marriage of 20 years
mu_m <- 20 

# and a std deviation of 1.1 years 
sd_m <- 1.1 

# We simulate the waiting time to first marriage in MONTHS.
# Since time starts at birth, this is also age at marriage.
#
# R parameterizes rlnorm() with the mean and standard deviation of log(X):
# meanlog and sdlog. For demographic interpretation, it is easier to define
# the mean and standard deviation of X, the age at marriage in years.

# When we simulate in R, we need to convert these values to meanlog and sdlog:

# If X ~ LogNormal(meanlog, sdlog), then log(X) ~ Normal(meanlog, sdlog).
# The desired mean mu_m and sd_m are on the original scale, not the log scale.
# Convert the desired original-scale mean mu_m and standard deviation sd_m into
# the corresponding meanlog and sdlog:
#   sdlog   = sqrt(log(1 + sd_m^2 / mu_m^2))
#   meanlog = log(mu_m) - sdlog^2 / 2


# We multiply by 12 to express age at marriage in months.
# We use wt = waiting time.
# wt_m = waiting time to marriage.

wt_m <- rlnorm(n, meanlog = log(mu_m^2 / sqrt(mu_m^2 + sd_m^2)),
               sdlog = sqrt(log(1 + sd_m^2 / mu_m^2))) * 12

# Exercise: Briefly describe the contents of wt_m



# Now we define the rest of the parameters of this first, simple model

# delta: duration of the post-partum non-susceptible period (fixed), measured in
#     months. In this first model, gestation is added separately, so delta refers
#     to the additional post-partum interval after pregnancy. We use 6 months as
#     a starting point.
#
# fi: monthly fecundability, the probability of conceiving in a month in which
#     the woman is exposed and not using any form of birth control. For now we
#     define fi as constant and equal for all women/couples in our cohort. The 
#     0.2 value is an estimate repeatedly found in the literature.

delta <- 6 
fi <- 0.2 

# We simulate months until first conception using a geometric waiting-time
# distribution. In R, rnbinom() gives the geometric 
# distribution, which is a special case of the negative binomial, for 1 success.

wt_1c <- rnbinom(n, 1, fi)


# Exercise: Briefly describe the contents of wt_1c


# Age at first birth: marriage + wt to conception + 9 months of gestation.
wt_1b <- wt_m + wt_1c + 9

# We put the first-birth histories in a data frame and plot them.
hst <- as.data.frame(cbind(id = 1:n,
                           edad = wt_1b / 12,
                           paridad = 1))

plot_hst(hst, c(0.5, n), n)

# Exercise: briefly describe what you see in the graph.



# Exercise:
# Simulate age at second birth for this cohort of women, and plot the result.

wt_2c <- rnbinom(n, 1, fi)
wt_2b <- wt_1b + delta + wt_2c + 9

hst <- as.data.frame(cbind(id = rep(1:n, 2),
                           edad = c(wt_1b, wt_2b) / 12,
                           paridad = rep(1:2, each = n)))

plot_hst(hst, c(0.5, n), n)

###################################################
# Function to generate reproductive histories
###################################################

# We now put the blocks above into a function that generates complete
# reproductive trajectories for a cohort of n women, from marriage formation until
# the end of reproductive age.

n <- 8
fi <- 0.2
delta <- 6
mu_m <- 20
sd_m <- 1.1

# this is not a parameter, but an auxiliary argument to our function
max_c <- 50

gen_hst <- function(n, fi, delta, mu_m, sd_m, max_conceptions = max_c) {

  # Waiting time to marriage
  wt_m <- rlnorm(n, log(mu_m^2 / sqrt(mu_m^2 + sd_m^2)),
                 sqrt(log(1 + sd_m^2 / mu_m^2))) * 12

  # We prealllocate the waiting times to a given max number of conceptions  
  wt_c <- lapply(1:max_conceptions, function(x) rnbinom(n, 1, fi))

  # We store the waiting times to each birth on a list
  wt_b <- list()
  
  # Waiting time to first birth
  wt_b[[1]] <- wt_m + wt_c[[1]] + 9

  # We save ages at each parity on elements of a list. This is to make plotting 
  # easier -not relevant to the model. 
  hst <- list()
  hst[[1]] <- as.data.frame(cbind(id = 1:n,
                                  edad = wt_b[[1]] / 12,
                                  paridad = 1))

  for (i in 2:max_conceptions) {

    wt_b[[i]] <- wt_b[[i - 1]] + delta + wt_c[[i]] + 9

    # We identify if there are births after age 50
    nid <- which(wt_b[[i]] > 50 * 12)
    wt_b[[i]][nid] <- NA

    if (sum(is.na(wt_b[[i]])) == n) {
      break
    }

    hst[[i]] <- as.data.frame(cbind(id = rep(1:n, i),
                                    edad = unlist(wt_b) / 12,
                                    paridad = rep(1:i, each = n)))
    hst[[i]] <- hst[[i]][!is.na(hst[[i]]$edad), ]
  }

  return(hst)
}

# Exercise: generate reproductive trajectories for a cohort of 8 women with:
# fi = 0.2
# delta = 11
# mu_m = 20
# sd_m = 1.6

ls_hst <- gen_hst(n = 8, fi = 0.2, delta = 11, mu_m = 20, sd_m = 1.6)

# Plot the trajectories
for (i in 1:length(ls_hst)) {
  plot_hst(ls_hst[[i]], c(0.5, n), n)
  Sys.sleep(0.2)
}

# Now let's generate the trajectories for a cohort of 1000 women
ls_hst_1000 <- gen_hst(n = 1000, fi = 0.2, delta = 11, mu_m = 20, sd_m = 1.6)

# Plot f(x) and compare it with the Hutterite reference.
hst_final <- ls_hst_1000[[length(ls_hst_1000)]]
plot_fx(hst_final)


points(asfrs_ht$age[asfrs_ht$age %in% 10:49],
       asfrs_ht$fx[asfrs_ht$age %in% 10:49],
       pch = 19,
       col = alpha("purple", 0.65))

legend("topleft",
       legend = c("Simple model", "Hutterites"),
       pch = c(1, 19),
       col = c("black", alpha("purple", 0.65)),
       bty = "n")

# What do you observe in the graph? Why does the simple model fail to reproduce
# the full Hutterite age pattern?



# How would you fix this issue? can you implement your model?




### END ########################################################################