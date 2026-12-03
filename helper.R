
# -------------------------
# Helper functions (from ECDC report)
# -------------------------

# This script contains two helper functions 
#
# Two functions to estimate a gamma distribution for different types of data 
#
# Gamma distribution functions: simulate N_sim number of gamma distributed observations. 
# They use different inputs to estimate the parameters of the gamma distribution
#
# "gamma_distribution" use the lower and upper level-CI to estimate a gamma distribution
# This version can be used with level set to 0.99 to roughly get a gamma distribution with range lower-upper.
#
# "gamma_from_mean_sd" estimates a gamma distribution provided a mean and standard deviation 
#

gamma_distribution <- function(Nsim, mean,lower, upper, level){
  # target values
  target_mean <- mean
  target_qL <- lower
  target_qU <- upper
  
  
  objective_gamma <- function(par) {
    shape <- exp(par[1])
    scale <- exp(par[2])
    
    mean_est <- shape * scale
    qL_est <- qgamma((1-level)/2, shape, scale = scale)
    qU_est <- qgamma(1-(1-level)/2, shape, scale = scale)
    
    err <- (log(mean_est) - log(target_mean))^2 +
      (log(qL_est) - log(target_qL))^2 +
      (log(qU_est) - log(target_qU))^2
    
    return(err)
  }
  
  fit_g <- optim(c(log(2), log(5)), objective_gamma)
  
  shape <- exp(fit_g$par[1])
  scale <- exp(fit_g$par[2])
  
  # simulate
  return(rgamma(Nsim, shape=shape, scale=scale))
}

gamma_from_mean_sd <- function(Nsim, mean, sd) {
  
  # Convert mean and sd to gamma parameters
  shape <- (mean / sd)^2
  scale <- (sd^2) / mean
  
  # Simulate
  return(rgamma(Nsim, shape = shape, scale = scale))
}

get_shape_scale <- function(Nsim, mean,lower, upper, level){
  # target values
  target_mean <- mean
  target_qL <- lower
  target_qU <- upper
  
  
  objective_gamma <- function(par) {
    shape <- exp(par[1])
    scale <- exp(par[2])
    
    mean_est <- shape * scale
    qL_est <- qgamma((1-level)/2, shape, scale = scale)
    qU_est <- qgamma(1-(1-level)/2, shape, scale = scale)
    
    err <- (log(mean_est) - log(target_mean))^2 +
      (log(qL_est) - log(target_qL))^2 +
      (log(qU_est) - log(target_qU))^2
    
    return(err)
  }
  
  fit_g <- optim(c(log(2), log(5)), objective_gamma)
  
  shape <- exp(fit_g$par[1])
  scale <- exp(fit_g$par[2])
  
  # simulate
  return(list(shape=shape, scale=scale))
}




