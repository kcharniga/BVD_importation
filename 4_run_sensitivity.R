# Stochastic Ebola model based off of ECDC analysis
# In this script, output the daily sims and then aggregate to weekly for comparison with data
# 12 August 2026
# updated to run a 4 week forecast

library(odin2)
library(dust2)
library(monty)
library(dplyr)
library(ggplot2)
library(patchwork)

set.seed(101010)

source("helper.R") # helper functions for gamma distributions
source("model_rho.R")

# Run model in days but accumulate data weekly to avoid days with 0 deaths
data <- readRDS("weekly_death_data12Aug.RDS")

# Demographics
population <- 10071898 # affected health zones of Ituri, North Kivu, and Haut Uele

# Epidemiological parameters
# These come from the ECDC report
## R0 - basic reproduction number 
R0_mean <- (1.37 + 1.11)/2 #grEPI: (1.37, 0.86, 1.11) all from DRC 2012. take mean of highest values
R0_sd <- 0.1

## Probability of dying given you are a case: uniform distribution
p_death_min = 0.32
p_death_max = 0.54  #CFR from grEPI: 0.54

## latent period (this corresponds to the incubation period in the ECDC report)
latent_mean = 10 
latent_lower = 2
latent_upper = 21

## infectious period when recovery
infectious_mean = 10
infectious_lower = 2
infectious_upper = 26

## infectious period when dying 
death_mean = 10
death_lower = 3
death_upper= 21

## reporting rate (uniform distribution)
rho_lower <- 0.70
rho_upper <- 0.90

# Sample from parameters
n_samples <- 1000
R0_vals          <- rnorm(n_samples, mean = R0_mean, sd = R0_sd) 
p_death_vals     <- runif(n_samples, min = p_death_min, max = p_death_max )
latent_vals  <- gamma_distribution(Nsim = n_samples, mean = latent_mean, lower = latent_lower, upper = latent_upper, level=0.99) # latent period
infectious_vals  <- gamma_distribution(Nsim = n_samples, mean = infectious_mean, lower = infectious_lower, upper = infectious_upper, level=0.99) # time being symptomatic if not dying
death_delay_vals <- gamma_distribution(Nsim = n_samples, mean = death_mean, lower = death_lower, upper = death_upper, level=0.99) # time from symptoms to death given dying
reporting_vals <- runif(n_samples, min = rho_lower, max = rho_upper)

# Draw parameters from assigned distribution
# Sample from the prior distributions and run the model
res_list <- list()
tictoc::tic() # takes 2.5 min
for (i in 1:n_samples) {
  
  latent_period <- max(1, latent_vals[i])
  infectious_period <- max(1, infectious_vals[i])
  symptom_to_death_period <- max(1, death_delay_vals[i])
  
  p_death  <- p_death_vals[i]
  R0_value <- max(R0_vals[i],1)
  rho <- reporting_vals[i]
  
  # List the parameters that will be fixed and estimated
  pars <- list(
    latent_period = latent_period,
    infectious_period = infectious_period,
    symptom_to_death_period = symptom_to_death_period,
    p_death = p_death,
    rho = rho,
    N = population, # population size
    R0 = R0_value) 
  
  dt <- 1 
  epidemic_start <- 7*22 # epidemic may have started in jan or even earlier https://www.science.org/content/article/exclusive-congo-s-ebola-epidemic-started-least-4-months-it-was-detected
  epidemic_end <- max(data$time)+28
  # Start off before first confirmed death
  sys <- dust_system_create(seiird(), pars, n_particles = 2000, dt = dt, time = -epidemic_start, n_threads = 10)
  dust_system_set_state_initial(sys)
  time <- -epidemic_start:epidemic_end
  y <- dust_system_simulate(sys, time)
  # Extract the results
  reported_deaths <- dust_unpack_state(sys, y)$reported_deaths[,-(1:(epidemic_start+1))]
  deaths <- dust_unpack_state(sys, y)$new_deaths[,-(1:(epidemic_start+1))]
  exposed <- dust_unpack_state(sys, y)$E[,-(1:(epidemic_start+1))]
  Ir <- dust_unpack_state(sys, y)$Ir[,-(1:(epidemic_start+1))]
  Id <- dust_unpack_state(sys, y)$Id[,-(1:(epidemic_start+1))]
  I_total <- Ir + Id
  # Compute mean across all particles
  mean_reported_deaths <- apply(reported_deaths,2,mean)
  mean_deaths     <- apply(deaths,2,mean)
  mean_exposed    <- apply(exposed,2,mean)
  mean_infectious <- apply(I_total,2,mean)
  
  df <- data.frame(R0 = R0_value,
                   p_death = p_death,
                   rho = rho,
                   mean_reported_deaths = mean_reported_deaths,
                   mean_deaths = mean_deaths,
                   mean_exposed = mean_exposed,
                   mean_infectious = mean_infectious,
                   days = 1:epidemic_end,
                   time = sort(rep(seq(from=7,to=epidemic_end,by=7),7)),
                   n_sample = i)
  
  res_list[[i]] <- df
  
}
tictoc::toc() 

# Compare simulated deaths to confirmed deaths
res <- do.call(rbind, res_list)

#saveRDS(res, "sim_results_daily4wkforecast12Aug_AH.RDS")
#res <- readRDS("sim_results_daily4wkforecast12Aug_AH.RDS")

# Now convert daily to weekly data
res_weekly <- res |>
  group_by(n_sample, time) |>
  summarise(mean_reported_deaths = sum(mean_reported_deaths),
            mean_deaths = sum(mean_deaths),
            mean_exposed = sum(mean_exposed),
            mean_infectious = sum(mean_infectious))

# Plot the mean deaths across all the samples
ggplot() +
  geom_line(data = res_weekly, aes(x = time, y = mean_deaths, group = n_sample)) +
  theme_classic() +
  ggtitle("Mean deaths across 2K particles for 1K sampled params") +
  geom_point(data = data, aes(x = time, y = deaths), color = "red")

# Take the mean and get quantiles across the samples
res2 <- res_weekly |>
  group_by(time) |>
  summarise(mean_reported_deaths_sam = mean(mean_reported_deaths),
    mean_deaths_sam = mean(mean_deaths),
            median_deaths_sam = median(mean_deaths),
            ll_deaths_sam = quantile(mean_deaths, probs = 0.05),
            ul_deaths_sam = quantile(mean_deaths, probs = 0.95),
            mean_exposed_sam = mean(mean_exposed),
            ll_exposed_sam = quantile(mean_exposed, probs = 0.05),
            ul_exposed_sam = quantile(mean_exposed, probs = 0.95),
            mean_infectious_sam = mean(mean_infectious),
            ll_infectious_sam = quantile(mean_infectious, probs = 0.05),
            ul_infectious_sam = quantile(mean_infectious, probs = 0.95),) |>
  mutate(date = seq(from = as.Date("2026-05-27"), to = as.Date("2026-08-26"), by = 7))

# Keep daily data, mean across samples
res3 <- res |>
  group_by(days) |>
  summarise(mean_deaths_sam = mean(mean_deaths),
            median_deaths_sam = median(mean_deaths),
            ll_deaths_sam = quantile(mean_deaths, probs = 0.05),
            ul_deaths_sam = quantile(mean_deaths, probs = 0.95),
            mean_exposed_sam = mean(mean_exposed),
            ll_exposed_sam = quantile(mean_exposed, probs = 0.05),
            ul_exposed_sam = quantile(mean_exposed, probs = 0.95),
            mean_infectious_sam = mean(mean_infectious),
            ll_infectious_sam = quantile(mean_infectious, probs = 0.05),
            ul_infectious_sam = quantile(mean_infectious, probs = 0.95),) |>
  mutate(date = seq(from = as.Date("2026-05-21"), to = as.Date("2026-08-26"), by = 1))

data$date <- seq(from = as.Date("2026-05-27"), to = as.Date("2026-07-29"), by = 7)

p1 <- ggplot() +
  geom_ribbon(data = res2,
              aes(x = date, ymin = ll_deaths_sam, ymax = ul_deaths_sam,
                  fill = "Model (90% UI)")) +
  geom_line(data = res2,
            aes(x = date, y = mean_deaths_sam, colour = "Model (mean)")) +
  geom_line(data = res2,
            aes(x = date, y = mean_reported_deaths_sam, colour = "Model (mean reported)")) +
  geom_point(data = data,
             aes(x = date, y = deaths, colour = "Observed data")) +
  scale_fill_manual(name = NULL, values = c("Model (90% UI)" = "gray")) +
  scale_colour_manual(name = NULL,
                      values = c("Model (mean)" = "black",
                                 "Model (mean reported)" = "blue",
                                 "Observed data" = "red")) +
  guides(colour = guide_legend(
    override.aes = list(linetype = c("solid","solid", "blank"),
                        shape    = c(NA, NA, 16)))) +
  theme_classic() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.98),
    legend.justification.inside = c(0, 1),
    legend.box.just = "left",
    legend.background = element_rect(fill = alpha("white", 0.7), colour = NA),
    legend.spacing.y = unit(0, "pt"),
    legend.margin = margin(2, 4, 2, 4)
  ) +
  ylab("Number of weekly deaths") +
  xlab("Date") +
  ggtitle("Model simulations vs observed data") +
  scale_x_date(date_labels = "%b %Y", date_breaks = "1 month")
p1

# Plot exposed and infectious
ggplot(res2) +
  geom_ribbon(aes(x = date, ymin = ll_exposed_sam, ymax = ul_exposed_sam), fill = "blue", alpha = 0.3) +
  geom_line(aes(x = date, y = mean_exposed_sam), color = "blue") +
  geom_ribbon(aes(x = date, ymin = ll_infectious_sam, ymax = ul_infectious_sam), fill = "red", alpha = 0.3) +
  geom_line(aes(x = date, y = mean_infectious_sam), color = "red") +
  theme_bw() +
  ggtitle("Exposed (blue) and Infectious (red)") +
  ylab("Number of individuals by week") +
  xlab("Date")

#############################################
# Estimating importation risk

# Travel params
ratio_p_I_given_travel_vs_p_travel = 1 # ratio of the probability of an infectious individual among travellers vs. the probability of infectious individual among whole population
prob_detection_E = 0.1 # probability of detecting an exposed, symptomatic individual 'dry symptoms' (e.g. through screening). Quite low as a fever is easy to hide
prob_detection_I = 0.9 # probability of detecting an infectious individual 'wet symptoms' (e.g. through screening)
# First parentheses is number of travelers in 2 weeks
travelers_per_year = c(2,6,10)*365/14 # number of travelers from affected region into SG during two week period
# can use below for sensitivity and to compare with ECDC report
#travelers_per_year = c(25,75,100)*365/14 # number of travelers from affected region into SG during two week period

# Setting up the parameters for the risk calculation
duration_presymptomatic = 6.22 # days velasquez et al.
n_days <- 14
n_scenarios = 3  
# Number of outbound travelers per day, for each scenario
N_out <- c(travelers_per_year[1]/365, travelers_per_year[2]/365, travelers_per_year[3]/365)
N <- population

# adjust for the fact that exposed individuals are only less likely to travel when they have symptoms
# which is only for a fraction of the latent period
prob_detection_E <- c(prob_detection_E * ((latent_mean-duration_presymptomatic)/latent_mean)) 

# exposed individuals, from the SEIR model, for each scenario
# Be careful here. This is for most recent two weeks (2 week forecast)
E_lower <- as.vector(res3$ll_exposed_sam[(nrow(res3)-13):nrow(res3)])
E_mean <- as.vector(res3$mean_exposed_sam[(nrow(res3)-13):nrow(res3)])
E_upper <- as.vector(res3$ul_exposed_sam[(nrow(res3)-13):nrow(res3)])

# infectious individuals, from the SEIR model, for each scenario
I_lower <- as.vector(res3$ll_infectious_sam[(nrow(res3)-13):nrow(res3)])
I_mean <- as.vector(res3$mean_infectious_sam[(nrow(res3)-13):nrow(res3)])
I_upper <- as.vector(res3$ul_infectious_sam[(nrow(res3)-13):nrow(res3)])

# calculate the weekly importation risk for each travel scenario
E_and_I_to_risk <- function(E_vector,I_vector,N,N_out) {
  prob_E_given_passenger <- E_vector / N * (1 - prob_detection_E)
  prob_I_given_passenger <- I_vector / N * ratio_p_I_given_travel_vs_p_travel * (1 - prob_detection_I)
  
  # the probability that at least one of the N_out passengers is infected (either E or I) at time t
  prob_importation <- 1 - (1 - prob_E_given_passenger - prob_I_given_passenger)^N_out
  
  return(prob_importation)
}

mat <- matrix(NA, nrow = 3, ncol = n_days)
colnames(mat) <- paste("day",1:14,sep = "_")
rownames(mat) <- c("lower","mean","upper") # uncertainty in Ebola simulations

my_array <- replicate(3, mat) # third dimension is travel scenario

# Loop through the three travel scenarios
for (i in 1:length(N_out)) {
  # Loop through weeks
  for (j in 1:n_days) {
    my_array[1,j,i] <- E_and_I_to_risk(E_vector = E_lower[j], I_vector = I_lower[j], N = N, N_out = N_out[i])
    my_array[2,j,i] <- E_and_I_to_risk(E_vector =  E_mean[j],  I_vector = I_mean[j], N = N, N_out = N_out[i])
    my_array[3,j,i] <- E_and_I_to_risk(E_vector = E_upper[j], I_vector = I_upper[j], N = N, N_out = N_out[i])
  }
}

### Cumulative probability
# The probability of at least one importation in the next 2 weeks, per case:
flat_array <- data.frame(do.call(rbind, lapply(seq_len(dim(my_array)[3]), function(i) my_array[,,i])))

# Formatting the array 
flat_array$travelers <- sort(rep(N_out*14,3)) # travelers in two week period
flat_array$scenario <- rep(c("lower","mean","upper"),3)
rownames(flat_array) <- 1:nrow(flat_array)

library(tidyr)
library(dplyr)
flat_long <- flat_array |>
  pivot_longer(cols = 1:14, names_to = "time", values_to = "deaths")

# Plot Figure 4 from the ECDC report
flat_long2 <- flat_long |>
  group_by(travelers, scenario) |>
  summarise(cum_prob = 1 - prod(1 - deaths)) |>
  mutate(cum_prob = cum_prob*100) |>
  pivot_wider(id_cols = "travelers", names_from = "scenario",values_from = "cum_prob") 

p2 <- flat_long2 |>
  ggplot() +
  geom_point(aes(x = travelers, y = mean)) +
  geom_errorbar(aes(x = travelers, ymin = lower, ymax = upper), width = 0.5) +
  theme_bw() +
  scale_x_continuous(breaks = c(0,2,4,6,8,10)) +
  #scale_x_continuous(breaks = c(0,25,50,75,100)) +
  ylim(0,1) +
  ylab("Probability of at least one importation (%)") +
  xlab("Number of travelers in 14 days") +
  ggtitle("Probability of at least one BVD importation\n for different travel volumes")

# Combine the plots. This is Figure 1 in our paper
p1 + p2 + plot_annotation(tag_levels = 'A')

# Mean probability of importation for 10 travelers
flat_long2 |>
  filter(travelers == 10)

# lower: 0.00159, mean: 0.198, upper: 0.574
