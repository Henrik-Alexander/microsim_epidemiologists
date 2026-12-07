## Course: Microsimulation for epidemiologistis
## Lab 1: Simulation in R



# install.packages("tidyverse")
library(tidyverse)

# Set the grahic scheme
set_theme(theme_bw(base_size = 14))


path_figures <- "slides/images"


## Monte-carlo simulation ------------------------------------------------------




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





## 1. Pascal's problem

# Roll die
roll_die <- function(n_sim) {
  sample(1:6, size = n_sim, replace = TRUE)
}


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
  scale_x_discrete("Dice number")
ggsave(file.path(path_figures, "dice_number.pdf"))



# Check Pascal
check_pascal <- function(n_sim, seed = 1789) {
  
  # Set the seed
  set.seed(seed)

  # Create a container for the number of wins
  num_wins <- 0
  
  # Run the trials repeatedly
  for (i in 1:n_sim) {
    for (j in 1:24) {
      d1 <- roll_die(1)
      d2 <- roll_die(1)
      if (d1 == 6 & d2 == 6) {
        num_wins <- num_wins + 1
        break
      }
    }
  }
  
  # Print the result
  cat("Probability of winning = ", num_wins/n_trials)
}


# Run the simulation
check_pascal(10000)

## 2. Monte halls problem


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

simulated_datasets <- expand_grid(
  N     = c(50, 100, 250, 500),
  index = 1:num_simulations,
  alpha = c(0, 1, 2),
  beta1 = 1,
  beta2 = 1,
  sigma = 0.1
) %>%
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