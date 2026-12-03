seiird <- odin({
  initial(S)  <- N - 10
  initial(E)  <- 0
  initial(Ir) <- 5
  initial(Id) <- 5
  initial(R)  <- 0
  initial(D)  <- 0 
  initial(new_deaths, zero_every = 1) <- 0 
  #initial(new_cases, zero_every = 1) <- 0
  update(S)  <- S - n_SE
  update(E)  <- E + n_SE - n_E_out
  update(Ir) <- Ir + n_EIr - n_IrR
  update(Id) <- Id + n_EId - n_IdD
  update(R)  <- R + n_IrR
  update(D)  <- D + n_IdD
  update(new_deaths) <- new_deaths + n_IdD
  #update(new_cases) <- new_cases + n_E_out
  
  n_SE  <- Binomial(S, p_SE)
  n_E_out <- Binomial(E, p_E_out)
  n_EId <- Binomial(n_E_out, p_death)
  n_EIr <- n_E_out - n_EId
  n_IrR <- Binomial(Ir, p_IrR)
  n_IdD <- Binomial(Id, p_IdD)
  
  # Transition probabilities
  p_SE <- 1 - exp(-beta * (Ir + Id )/ N * dt)
  p_E_out <- 1 - exp(-sigma * dt)
  p_IrR <- 1 - exp(-gamma * dt)
  p_IdD <- 1 - exp(-mu * dt)
  
  N <- parameter()
  R0 <- parameter()
  p_death <- parameter()
  latent_period <- parameter()
  infectious_period <- parameter()
  symptom_to_death_period <- parameter()
  disp <- parameter(5)   # negative binomial dispersion
  rho <- parameter()
  
  sigma <- 1 / (latent_period/7)
  gamma <- 1 / (infectious_period/7)
  mu    <- 1 / (symptom_to_death_period/7)
  beta  <- R0 / ((1-p_death)*(1/gamma) + p_death*(1/mu))
  
  # Comparison to data
  deaths <- data()
  #deaths ~ Poisson(new_deaths)
  deaths ~ NegativeBinomial(size = disp, mu = new_deaths*rho)
  
}, quiet = TRUE)
