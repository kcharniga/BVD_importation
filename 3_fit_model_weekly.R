# Deterministic compartmental Ebola model based off of ECDC analysis
# Fit to weekly death data using adaptive MH MCMC using odin2

library(odin2)
library(dust2)
library(monty)
library(dplyr)
library(ggplot2)
library(patchwork)
library(bayesplot)

set.seed(101010)

source("helper.R") # helper functions for gamma distributions
source("model_weekly.R")

# Run model in days but accumulate data weekly to avoid days with 0 deaths
data <- readRDS("weekly_death_data12Aug.RDS")
data$deaths[9] <- NA # data reconciliation exercise. Outlier

# Weekly data
data$time <- 1:10

# Demographics
population <- 10071898 # affected health zones of Ituri, North Kivu, and Haut Uele

# Epidemiological parameters
# These come from the ECDC report
## R0 - basic reproduction number 
# R0_mean <- (1.37 + 1.11)/2 #grEPI: (1.37, 0.86, 1.11) all from DRC 2012. take mean of highest values
# R0_sd <- 0.1
# 
# ## Probability of dying given you are a case: uniform distribution
# p_death_min = 0.32
# p_death_max = 0.54  #CFR from grEPI: 0.54
# 
# ## latent period (this corresponds to the incubation period in the ECDC report)
# latent_mean = 10 
# latent_lower = 2
# latent_upper = 21
# 
# ## infectious period when recovery
# infectious_mean = 10
# infectious_lower = 2
# infectious_upper = 26
# 
# ## infectious period when dying 
# death_mean = 10
# death_lower = 3
# death_upper= 21
# 
# # Get use the lower and upper level-CI to estimate a gamma distribution
# n_samples <- 1000
# latent_vals      <- get_shape_scale(Nsim = n_samples, mean = latent_mean, lower = latent_lower, upper = latent_upper, level=0.99) # latent period
# infectious_vals  <- get_shape_scale(Nsim = n_samples, mean = infectious_mean, lower = infectious_lower, upper = infectious_upper, level=0.99) # time being symptomatic if not dying
# death_delay_vals <- get_shape_scale(Nsim = n_samples, mean = death_mean, lower = death_lower, upper = death_upper, level=0.99) # time from symptoms to death given dying
# R0_vals <- get_shape_scale(Nsim = n_samples, mean = 1.24, lower = 1, upper = 1.5, level=0.99) # time from symptoms to death given dying

# p_death
#mean_wanted <- 0.43
#alpha <- 30
#beta <- (alpha - alpha*mean_wanted)/mean_wanted
#hist(rbeta(n = n_samples, shape1 = alpha, shape2 = beta), xlim = c(0,1), main = "Prior for p_death")

# Check that the range is roughly lower-upper
#hist(rgamma(n = n_samples, shape = latent_vals$shape, scale = latent_vals$scale))
#hist(rgamma(n = n_samples, shape = infectious_vals$shape, scale = infectious_vals$scale))
#hist(rgamma(n = n_samples, shape = death_delay_vals$shape, scale = death_delay_vals$scale))
#hist(rnorm(n = n_samples, mean = R0_mean, sd = R0_sd))
#hist(rgamma(n = n_samples, shape = 162, scale = 0.00765))

prior <- monty_dsl({
  latent_period ~ Gamma(shape = 5.24, scale = 1.74)
  infectious_period ~ Gamma(shape = 4.64, scale = 2.16)
  symptom_to_death_period ~ Gamma(shape = 7.57, scale = 1.29)
  p_death ~ Beta(a = 30, b = 39.8) # mean of 0.43
  R0 ~ Gamma(shape = 162, scale = 0.00765)                     #R0 ~ TruncatedNormal(mean = 1.24, sd = 0.1, min = 1, max = Inf) # TruncatedNormal not differentiable
  # latent_period           ~ Uniform(min = 2, max = 21)
  # infectious_period       ~ Uniform(min = 2, max = 26)
  # symptom_to_death_period ~ Uniform(min = 3, max = 21)
  # p_death                 ~ Uniform(min = 0.32, max = 0.54)
  # R0                      ~ Uniform(min = 1, max = 2)    
})

sir_packer <- monty_packer(scalar = c("latent_period", 
                                      "infectious_period",
                                      "symptom_to_death_period",
                                      "p_death",
                                      "R0"), 
                           fixed = list(N = population))

#dt <- 0.05 # causes problems for the projections
dt <- 1/16
# Sensitivity analysis on start time
epidemic_start <- 15 # Epidemic may have started in February

# Create the filter
unfilter <- dust_unfilter_create(seiird(), dt = dt, time_start = -epidemic_start, data)

##Combine the filter and packer to create a monty model
likelihood_det <- dust_likelihood_monty(unfilter, sir_packer, save_trajectories = T, save_state = T) 

## Combine likelihood and prior to get the posterior
posterior_det <- prior + likelihood_det

## Need a proposal matrix for the MCMC sampler
vcv <- diag(5) 
vcv <- vcv*c(10,10,10,0.4,1.2)
vcv <- vcv*0.01

#sampler <- monty_sampler_random_walk(vcv) 
sampler <- monty_sampler_adaptive(initial_vcv = vcv) 

n_chains <- 4

## Run an MCMC for 100 samples
samples <- monty_sample(model = posterior_det, sampler = sampler, n_steps = 20000, 
                        #initial = c(0.03,0.09,0.09,0.9,15), 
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

# covariance of model output to use in stochastic model
#vcv2 <- cov(as.matrix(just_params))

#saveRDS(vcv2, "var_cov_matrix_from_deterministic.RDS")

# Plot the MCMC traces after burn in
mcmc_trace(samples_df,  pars = c(
  "latent_period", 
  "infectious_period",
  "symptom_to_death_period",
  "p_death",
  "R0"),
  facet_args = list(nrow = 3, labeller = label_parsed), n_warmup = burnin) +
  theme(legend.position = "none")

data <- data |>
  mutate(weeks = 1:10)

# Projections
# Thin the results
samples_thin <- monty_samples_thin(samples, burnin = burnin, thinning_factor = 20) # leaves 2000 samples
traj_fit <- dust_unpack_state(unfilter, samples_thin$observations$trajectories)

# flatten out the chains and the fitted parameters
# unpack each vector of fitted parameters to produce a list 
#(of length equal to the sample size) of list of parameters required by our odin model
n_obs <- nrow(samples_thin$density)*n_chains
n_pars <- nrow(vcv)
n_states <- nrow(samples_thin$observations$state) 

state <- array(samples_thin$observations$state, c(n_states, n_obs))
pars <- array(samples_thin$pars, c(n_pars, n_obs))
pars <- lapply(seq_len(n_obs), function(i) sir_packer$unpack(pars[, i]))

# We create a dust system using our compiled odin model and these parameters, 
# to start at time = 70 (the final timepoint in the data time series). We set n_particles = 1 to run once per parameter set.
sys <- dust_system_create(seiird(), pars, time = 10, n_particles = 1,
                          n_groups = length(pars), dt = dt, deterministic = T) # Needs to be deterministic like the model

# set the state of the system with the end state from fitting and simulate
dust_system_set_state(sys, state)

t <- seq(10,14) # 4 week forecast
res <- dust_system_simulate(sys, t)
traj_projection <- dust_unpack_state(sys, res)

# Plot the projections 
# combine all 4 chains from model fits. 
deaths_fit <- array(traj_fit$new_deaths, c(nrow(data), n_obs))

proj_deaths <- traj_projection$new_deaths

matplot(deaths_fit, type = "l", lty = 1, col = "#00000022", ylim = c(0,700), xlab = "Weeks", ylab = "Number of deaths", xlim = c(0,15))
matlines(t, t(proj_deaths), col = "blue")
points(deaths ~ weeks, data, pch = 19, col = "red")

# Conversion from base R to ggplot

# Fitted trajectories
deaths_fit <- as.matrix(deaths_fit)

fit_df <- data.frame(
  week   = rep(seq_len(nrow(deaths_fit)), times = ncol(deaths_fit)),
  sample = rep(seq_len(ncol(deaths_fit)), each  = nrow(deaths_fit)),
  deaths = as.vector(deaths_fit)
)

# Projections
proj_mat <- t(as.matrix(proj_deaths))
proj_df <- data.frame(
  week   = rep(t, times = ncol(proj_mat)),
  traj   = rep(seq_len(ncol(proj_mat)), each = nrow(proj_mat)),
  deaths = as.vector(proj_mat)
)

p1 <- ggplot() +
  # Fitted trajectories: thin, mostly transparent black lines
  geom_line(data = fit_df,
            aes(x = week, y = deaths, group = sample),
            colour = "#00000022") +
  # Projections: blue lines
  geom_line(data = proj_df,
            aes(x = week, y = deaths, group = traj),
            colour = "blue", alpha = 0.8) +
  # Observed deaths: solid red points (pch = 19)
  geom_point(data = data,
             aes(x = weeks, y = deaths),
             colour = "red", size = 0.8) +
  theme_bw() +
  #ggtitle("Model fits and projections") +
  # coord_cartesian() zooms like base R's xlim/ylim; scale limits would
  # instead drop lines that cross the boundary
  coord_cartesian(xlim = c(0, 15), ylim = c(0, 700)) +
  labs(x = "Weeks", y = "Number of weekly deaths") +
  theme(axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 8),
        axis.title = element_text(size = 8)) +
  theme(plot.title = element_text(size = 10)) 
  

print(p1)

#############################################################

# Compare prior distributions and posterior distributions
# Posterior (thinned and burnin removed)
post <- array(samples_thin$pars, c(n_pars, n_obs))
post <- data.frame(post)
post <- post |>
  mutate(param_name = c("latent_period",
                        "infectious_period",
                        "symptom_to_death_period",
                        "p_death",
                        "R0"))

library(tidyr)
posterior_long <- post |>
  pivot_longer(cols = X1:X2000, values_to = "param_value") |>
  mutate(type = "posterior") |>
  select(-name)

latent_period     <- rgamma(n = n_obs, shape = 5.24, scale = 1.74)
infectious_period <- rgamma(n = n_obs, shape = 4.64, scale = 2.16)
symptom_to_death_period <- rgamma(n = n_obs, shape = 7.57, scale = 1.29)
p_death <- rbeta(n = n_obs, shape1 = 30, shape2 = 39.8)
R0 <- rgamma(n = n_obs, shape = 162, scale = 0.00765)

# latent_period           <- runif(n = n_obs, min = 2, max = 21)
# infectious_period       <- runif(n = n_obs, min = 2, max = 26)
# symptom_to_death_period <- runif(n = n_obs, min = 3, max = 21)
# p_death                 <- runif(n = n_obs, min = 0.32, max = 0.54)
# R0                      <- runif(n = n_obs, min = 1, max = 2)

prior <- data.frame(latent_period = latent_period,
                    infectious_period = infectious_period,
                    symptom_to_death_period=symptom_to_death_period,
                    p_death=p_death,
                    R0=R0)

prior_long <- prior |>
  pivot_longer(cols = 1:n_pars, names_to = "param_name", values_to = "param_value") |>
  mutate(type = "prior")

all <- rbind(posterior_long, prior_long)

all |>
  ggplot(aes(x = param_value, fill = type)) +
  geom_density(alpha = 0.5) +
  facet_wrap(~param_name, scales = "free") +
  theme_classic() +
  theme(legend.position = "top", legend.title = element_blank()) +
  xlab("parameter values")

#############################################################################

# Estimating importation risk

# Exposed and Infectious people (most recent two week period) from the projections
E_mean  <- c(mean(traj_projection$E[,4]), mean(traj_projection$E[,5]))
E_lower <- c(quantile(traj_projection$E[,4], probs = 0.025), quantile(traj_projection$E[,5], probs = 0.025))
E_upper <- c(quantile(traj_projection$E[,4], probs = 0.975), quantile(traj_projection$E[,5], probs = 0.975))

I_mean  <- c(mean(traj_projection$Ir[,4] + traj_projection$Id[,4]), mean(traj_projection$Ir[,5] + traj_projection$Id[,5]))
I_lower <- c(quantile(traj_projection$Ir[,4] + traj_projection$Id[,4], probs = 0.025), quantile(traj_projection$Ir[,5] + traj_projection$Id[,5], probs = 0.025))
I_upper <- c(quantile(traj_projection$Ir[,4] + traj_projection$Id[,4], probs = 0.975), quantile(traj_projection$Ir[,5] + traj_projection$Id[,5], probs = 0.975))

# Travel params
ratio_p_I_given_travel_vs_p_travel = 1 # ratio of the probability of an infectious individual among travellers vs. the probability of infectious individual among whole population
prob_detection_E = 0.1 # probability of detecting an exposed, symptomatic individual 'dry symptoms' (e.g. through screening). Quite low as a fever is easy to hide
prob_detection_I = 0.9 # probability of detecting an infectious individual 'wet symptoms' (e.g. through screening)
# First parentheses is number of travelers in 2 weeks
travelers_per_year = c(2,6,10)*52/2 # number of travelers from affected region into SG during two week period
# can use below for sensitivity and to compare with ECDC report
#travelers_per_year = c(25,75,100)*365/14 # number of travelers from affected region into SG during two week period

# Setting up the parameters for the risk calculation
duration_presymptomatic = 6.22/7 # days velasquez et al.
n_weeks <- 2
n_scenarios = 3  
# Number of outbound travelers per week, for each scenario
N_out <- c(travelers_per_year[1]/52, travelers_per_year[2]/52, travelers_per_year[3]/52)
N <- population

# adjust for the fact that exposed individuals are only less likely to travel when they have symptoms
# which is only for a fraction of the latent period
pars <- array(samples_thin$pars, c(n_pars, n_obs))
latent_mean_est <- mean(pars[1,])/7 # divide by 7 for weekly
prob_detection_E <- c(prob_detection_E * ((latent_mean_est-duration_presymptomatic)/latent_mean_est)) 

# calculate the daily importation risk for each travel scenario
E_and_I_to_risk <- function(E_vector,I_vector,N,N_out) {
  prob_E_given_passenger <- E_vector / N * (1 - prob_detection_E)
  prob_I_given_passenger <- I_vector / N * ratio_p_I_given_travel_vs_p_travel * (1 - prob_detection_I)
  
  # the probability that at least one of the N_out passengers is infected (either E or I) at time t
  prob_importation <- 1 - (1 - prob_E_given_passenger - prob_I_given_passenger)^N_out
  
  return(prob_importation)
}

mat <- matrix(NA, nrow = 3, ncol = n_weeks)
colnames(mat) <- paste("week",1:2,sep = "_")
rownames(mat) <- c("lower","mean","upper") # uncertainty in Ebola simulations

my_array <- replicate(3, mat) # third dimension is travel scenario

# Loop through the three travel scenarios
for (i in 1:length(N_out)) {
  # Loop through weeks
  for (j in 1:n_weeks) {
    my_array[1,j,i] <- E_and_I_to_risk(E_vector = E_lower[j], I_vector = I_lower[j], N = N, N_out = N_out[i])
    my_array[2,j,i] <- E_and_I_to_risk(E_vector =  E_mean[j],  I_vector = I_mean[j], N = N, N_out = N_out[i])
    my_array[3,j,i] <- E_and_I_to_risk(E_vector = E_upper[j], I_vector = I_upper[j], N = N, N_out = N_out[i])
  }
}

### Cumulative probability
# The probability of at least one importation in the next 2 weeks, per case:
flat_array <- data.frame(do.call(rbind, lapply(seq_len(dim(my_array)[3]), function(i) my_array[,,i])))

# Formatting the array 
flat_array$travelers <- sort(rep(N_out*2,3)) # travelers in two week period
flat_array$scenario <- rep(c("lower","mean","upper"),3)
rownames(flat_array) <- 1:nrow(flat_array)

library(tidyr)
library(dplyr)
flat_long <- flat_array |>
  pivot_longer(cols = 1:2, names_to = "week", values_to = "p_imp_t")

# Plot Figure 4 from the ECDC report
flat_long2 <- flat_long |>
  group_by(travelers, scenario) |>
  summarise(cum_prob = 1 - prod(1 - p_imp_t)) |>
  mutate(cum_prob = cum_prob*100) |>
  pivot_wider(id_cols = "travelers", names_from = "scenario",values_from = "cum_prob") 

p2 <- flat_long2 |>
  ggplot() +
  geom_point(aes(x = travelers, y = mean), size = 0.8) +
  geom_errorbar(aes(x = travelers, ymin = lower, ymax = upper), width = 0.5) +
  theme_bw() +
  scale_x_continuous(breaks = c(0,2,4,6,8,10)) +
  #scale_x_continuous(breaks = c(0,25,50,75,100)) +
  theme(axis.text = element_text(size = 8),
        axis.title = element_text(size = 8)) +
  theme(plot.title = element_text(size = 10)) +
  ylim(0,1) +
  ylab("Prob. of ≥1 importation (%)") +
  xlab("Number of travelers in 2 weeks") #+
  #ggtitle("Prob. of ≥1 BVD importation\n for different travel volumes")

# Mean probability of importation for 10 travelers
flat_long2 |>
  filter(travelers == 10)

# lower: 0.05, mean: 0.14, upper: 0.30

tiff(
  filename = "Figure_1.tiff",
  width = 5,          # Width of the image
  height = 3,         # Height of the image
  units = "in",       # Units for width/height ("in", "cm", "mm", "px")
  res = 600,          # Resolution in Dots Per Inch (DPI)
)
p1 + p2 + plot_annotation(tag_levels = 'a')
dev.off()

