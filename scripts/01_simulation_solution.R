## Course: Microsimulation for epidemiologistis
## Lab 1: Simulation in R



# install.packages("tidyverse")
library(tidyverse)

# Set the grahic scheme
set_theme(theme_bw(base_size = 14))
theme_update(
  legend.position = "bottom"
)

options(scipen = 999)


path_figures <- "slides/images"


## Monte-carlo simulation ------------------------------------------------------



# Roll die
roll_die <- function(n_sim, seed = 1789) {
  set.seed(seed)
  sample(1:6, size = n_sim, replace = TRUE)
}




# 1. The Birthday problem 


birthday_problem <- function(people = 24, n_sim=1000, seed = 1789) {
  
  set.seed(seed)
  
  alldays <- seq(1, 365, 1)
  
  # Create a container for collecting the same-day birthdays
  sameday <- 0
  
  for (i in 1:n_sim) {
    room <- sample(alldays, people, replace = TRUE)
    if (length(unique(room)) < people) {
      sameday <- sameday + 1
    }
  }
  
  cat("Probability >= 2:", sameday / n_sim, "\n")
  
}


birthday_problem(800)





## 1. Pascal's problem =================================================


# Roll with different N_s
N <- c(20, 100, 1000, 100000)

# Run repeatedly
res <- lapply(N, roll_die)

# Create prob_table
res <- lapply(res, function(x) prop.table(table(x)))
names(res) <- N

# Bind ros
res <- bind_cols(res)

# Create the dice number
res$number <- 1:6

# Plot the result
pivot_longer(data=res, cols = !number, names_to = "N", values_to = "prop") |> 
  mutate(N = ordered(as.numeric(N))) |> 
  ggplot(aes(x=as.factor(number), y = prop, group = N, fill = N)) +
  geom_hline(yintercept = 1/6) +
  geom_col(position = position_dodge()) +
  scale_y_continuous("Proportion", labels = scales::percent, limits = c(0, 0.25), expand = c(0, 0)) +
  scale_x_discrete("Dice number") +
  theme(legend.position = "bottom")
ggsave(file.path(path_figures, "dice_number.pdf"))



# Check Pascal
check_pascal <- function(n_sim, seed = 1789) {
  
  # Set the seed
  set.seed(seed)
  
  # Create a container for the number of wins
  num_wins <- 0
  
  # Run the trials repeatedly
  for (i in 1:n_sim) {
    d1 <- roll_die(24, seed = i)
    d2 <- roll_die(24, seed = i + 1)
    if (any(d1 + d2 == 12)) {
      num_wins <- num_wins + 1
    }
  }
  
  # Print the result
  cat("Probability of winning = ", num_wins/n_sim)
}


# Run the simulation
check_pascal(10000)

## 2. Monte halls problem ------------------------------------------------------

# A famous statistical problem is the Monte-Hall problem, 
# which is often used to show students that humans struggle 
# with grasping statistical problems intuitively.

# You are participant in a game show and you have only one game to win the jackpot.
# You win if you pick the door among a total of three doors,
# which has a car behind it. In the other two doors,
# there are only goats. You pick a door at random. 
# Than, the showmaster Monte-Hall opens a different door with a goat behind it,
# and asks you, do you stay with your choice or do you swap doors?
# Please provide the probability of winning when you stay with your first choice and when you swap using a simulation study.


sim_monte_hall <- function(n_sim, seed = 1789) {
  
  set.seed(seed)
  
  # Create the basic input
  WinNoSwitch <- 0
  WinSwitch <- 0
  doors <- c(1, 2, 3)
  
  
  for (i in 1:n_sim) {
    
    WinDoor <- sample(doors, 1)
    choice <- sample(doors, 1)
    
    if (WinDoor == choice) { # No switch
      WinNoSwitch <- WinNoSwitch + 1
    }
    
    doorsLeft <- doors[doors != choice] # Switch door
    if (any(doorsLeft == WinDoor)) {
      WinSwitch <- WinSwitch + 1
    }
    
  }
  
  # Print the results
  cat("Prob(Car | no switch)= ", WinNoSwitch/n_trials, "\n")
  cat("Prob(Car | switch)= ", WinSwitch/n_trials, "\n")
  
}


# Run the simulation
sim_monte_hall(1000)



## Simulation of binary events in Monte-Carlo simulation -----------------------


# Define a probability
p <- 0.5


# Define a number of realisations
n <- 100

# Simulate a binary draw
coin_flip <- function(n, p, seed = 1789) {
  
  set.seed(seed)
  
  
  runif(n) <= p 
  
}


# Create a vector of Ns
Ns <- c(1, 5, 10, 2^(1:20))


# Make the draws
res_sim <- lapply(Ns, binary_draw, p = p)

# Estimate the share
res <- data.frame(N = Ns,
                  Share = sapply(res_sim, mean))


# Plot the simulation results
ggplot(res, aes(x=N, y=Share)) +
  geom_hline(yintercept = p) +
  geom_line() +
  geom_point()

ggsave(filename = file.path(path_figures, "binary_result.pdf"), height = 7, width = 10, unit = "cm")



# Simulate the waiting time for conception

#### 1. Uniform distribution: Infertility or Sub-fertility?

# In reproductive epidemiology,
# the peak fecundability is estimated to be around 0.2 in the population. 
# Clinical infertility is defined as having not conceived after a year of trying without contraceptions. 

# What is the probability of being defined as clinical infertility when having a peak fecundability?


# Set fecundability
fecundability <- 0.2


# Function to simulate conception
sim_conception <- function(fecundability = 0.2, N = 1000, seed = 1789) {
  
  set.seed(seed)
  
  # Simulate one-year of trying
  res <- sapply(1:N, function(i) ifelse(any(runif(12) < fecundability), 1, 0))
  
  # Estimate the share infertility
  infertility <- 1-mean(res)
  
  return(infertility)
}



# Simulate the conceptions for different fecundabilities
sim_fecundability <- data.frame(fecundability = seq(0, 0.2, by = 0.01))
sim_fecundability$share_infertile <- sapply(sim_fecundability$fecundability, sim_conception)


# Plot the results
ggplot(data=sim_fecundability, aes(x=fecundability, y=share_infertile)) +
  geom_hline(yintercept = sim_fecundability$share_infertile[sim_fecundability$fecundability==0.2]) +
  geom_line() +
  geom_point() +
  scale_x_continuous("Fecundability") +
  scale_y_continuous("Share infertile (no conceptions after 12 months)", limits = c(0, 1), expand = c(0, 0), n.breaks = 10)

ggsave(filename = file.path(path_figures, "fecundability.pdf"), height= 10, width = 12, unit = "cm")



#### 2. Normal distribution: Taller men or women?


#In Denmark, adult mean height is roughly 181.4–181.9 cm for men and 167.2–169.5 cm for women, 
# while standard deviation for adult human height typically sits around 6.5–7.6 cm 
# (often cited around 6.6–7 cm for men and 6.5–7 cm for women in population studies).

# What is the probability if men and women are matched randomly of having a woman that is taller than a man? Assume
# that height is normally distributed and that the average height among men is 181cm and among women is 168cm both with a standard deviation of 6.5cm.


# Population size
n <- 10000

set.seed(1789)

# Simulate men
men_heights <- rnorm(n=n, mean=181, sd = 6.5)
women_heights <- rnorm(n=n, mean=168, sd = 6.5)

# Estimate the share of pairings with heigher women
mean(women_heights>=men_heights)



# Plot the two distributions
heights <- data.frame(
  men = men_heights,
  women = women_heights,
  taller = men_heights<women_heights
)

# Plot the difference
ggplot(heights) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_histogram(aes(x=men-women, fill = taller), alpha = 0.3) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 1100))

ggsave(filename = file.path(path_figures, "height_distribution.pdf"))






## Simulate the data for causal inference --------------------------------------





# Functions --------------------------------------------------------------------

## Create a simulate function
simulate <- function(N, alpha, beta1, beta2, sigma, seed) {
  X <- rnorm(N, mean = 0, sd = 1)
  A <- rbinom(N, size = 1, prob = plogis(alpha * X))
  
  # Potential outcomes
  Y0 <- rnorm(N, mean = beta1 * X , sd = sigma)
  Y1 <- rnorm(N, mean = beta1 * X + beta2, sd = sigma)
  
  # Observed outcome
  Y <- A * Y1 + (1 - A) * Y0
  
  # Return data frame with covariate, treatment, both potential outcomes,
  # and observed outcome
  tibble(X, A, Y0, Y1, Y)
}


# Estimate the true ATE
true_ate <- function(data) {
  mean(data$Y1 - data$Y0)
}

# Simulate the true ATE
true_ate(
  simulate(N = 1e5, alpha = 1, beta1 = 1, beta2 = 1, sigma = 0.1, seed = 1)
)


# Estimate the naive ATE
ate_naive <- function(data) {
  estimate <- mean(data$Y[data$A == 1]) - mean(data$Y[data$A == 0])
  
  # Return estimate
  tibble(
    estimator = "naive",
    estimate = estimate
  )
}

# Estimate the sohpisticated ATE with g-formula
ate_gcomp <- function(data) {
  # Estimate outcome regression model
  model <- lm(Y ~ A + X, data = data)
  
  # Predict E[Y | A = 0, X]
  mu0 = predict(model, mutate(data, A = 0))
  
  # Predict E[Y | A = 1, X]
  mu1 = predict(model, mutate(data, A = 1))
  
  # Form estimate E[E[Y | A = 1, X] - E[Y | A = 0, X]]
  estimate <- mean(mu1 - mu0)
  
  # Return estimate
  tibble(
    estimator = "g-computation",
    estimate = estimate
  )
}


# Create a meta-function that estimates both ATEs
fit <- function(data) {
  bind_rows(
    ate_naive(data),
    ate_gcomp(data)
  )
}


## Simulate the data ----------------------------------------------------------

# Simulate the data
num_simulations <- 100

# Simulate
simulated_datasets <- expand_grid(
  N     = c(50, 100, 250, 500),
  index = 1:num_simulations,
  alpha = c(0, 1, 2),
  beta1 = 1,
  beta2 = 1,
  sigma = 0.1
) 


# Simulate several replications of the same data
simulated_datasets |> 
  mutate(
    seed = 1:n(),
    true_ate = beta2,
    data = pmap(list(N, alpha, beta1, beta2, sigma, seed), simulate)
  )



# Apply the estimators to every realization of the data
simulation_results <- simulated_datasets %>%
  mutate(fits = map(data, fit)) %>%
  select(-data) %>%
  unnest(fits)

# Average the results across realisations
simulation_summary <- simulation_results %>%
  group_by(N, alpha, beta1, beta2, sigma, estimator) %>%
  summarize(bias = mean(estimate - true_ate))

# Print the results
simulation_summary

# Create a simulation table
simulation_table <- simulation_summary %>%
  ungroup() %>%
  select(alpha, N, estimator, bias) %>%
  pivot_wider(names_from = estimator, values_from = bias) %>%
  arrange(alpha, N)

simulation_table

# Plot the results
simulation_table |> 
  pivot_longer(cols = c(`g-computation`, naive)) |> 
  ggplot(aes(x=factor(N), y=value, fill = name, group=name)) +
  geom_hline(yintercept = 0) +
  geom_col(position =position_dodge(width = 0.2)) +
  facet_wrap(~alpha) +
  theme(legend.position = "bottom")

### END ########################################################################