# Deterministic compartmental Ebola model based off of ECDC analysis
# Fit to weekly death data using adaptive MH MCMC using odin2
# Estimate epidemic start week

library(odin2)
library(dust2)
library(monty)
library(dplyr)
library(ggplot2)
library(patchwork)
library(bayesplot)

set.seed(101010)

source("helper.R") # helper functions for gamma distributions
source("model_weekly_est_t0.R")

# Run model in days but accumulate data weekly to avoid days with 0 deaths
data <- readRDS("weekly_death_data12Aug.RDS")
data$deaths[9] <- NA # data reconciliation exercise. Outlier

# Weekly data
data$time <- 1:10

# Demographics
population <- 10071898 # affected health zones of Ituri, North Kivu, and Haut Uele

prior <- monty_dsl({
  t0 ~ Uniform(min = -20, max = 1)
  R0 ~ Uniform(min = 1, max = 2)
})

sir_packer <- monty_packer(scalar = c("t0",
                                      "R0"), 
                           fixed = list(N = population,
                                        "latent_period" = 10, 
                                        "infectious_period" = 10,
                                        "symptom_to_death_period" = 10,
                                        "p_death" = 0.43))

#dt <- 0.05 # causes problems for the projections
dt <- 1/16
epidemic_start <- 20 # Start in early Jan 

# Create the filter
unfilter <- dust_unfilter_create(seiird(), dt = dt, time_start = -epidemic_start, data)

##Combine the filter and packer to create a monty model
likelihood_det <- dust_likelihood_monty(unfilter, sir_packer, save_trajectories = T, save_state = T) 

## Combine likelihood and prior to get the posterior
posterior_det <- prior + likelihood_det

## Need a proposal matrix for the MCMC sampler
vcv <- diag(2) 
vcv <- vcv*c(100, 1.2)
vcv <- vcv*0.01

sampler <- monty_sampler_adaptive(initial_vcv = vcv) 

n_chains <- 4

## Run MCMC
samples <- monty_sample(model = posterior_det, sampler = sampler, n_steps = 20000, 
                        n_chains = n_chains)
beepr::beep()

trajectories <- dust_unpack_state(unfilter, samples$observations$trajectories)

# Plot the likelihood
plot(samples$density, type = "l")

# Plot the MCMC traces
n_steps <- nrow(samples$density)
burnin <- n_steps/2

# Convert samples to familiar format 
samples_df <- posterior::as_draws_df(samples, nchains = n_chains)
samples_no_burn <- filter(samples_df, .iteration > burnin)

posterior::summarise_draws(samples_no_burn)

just_params <- samples_no_burn |>
  select(-.chain, -.iteration, -.draw)

# Plot the MCMC traces after burn in
mcmc_trace(samples_df,  pars = c(
  "t0",
  "R0"),
  facet_args = list(nrow = 3, labeller = label_parsed), n_warmup = burnin) +
  theme(legend.position = "none")

mcmc_trace(samples_no_burn,  pars = c(
  "t0",
  "R0"),
  facet_args = list(nrow = 3, labeller = label_parsed), n_warmup = 0) +
  theme(legend.position = "none")

# R0 and t0 are highly correlated
samples_no_burn |>
  mcmc_pairs(pars = c("t0",
                      "R0"))

# Plot the epidemic trajectory
deaths <- trajectories$new_deaths
# Remove burn in and only look at first chain
deaths <- deaths[,-(1:burnin),1] 

data <- data |>
  mutate(weeks = 1:10)

matplot(1:10, deaths, type = "l", lty = 1, col = "#00000022", ylim = c(0,450), xlab = "Weeks", ylab = "Number of deaths")
points(deaths ~ weeks, data, pch = 19, col = "red")

