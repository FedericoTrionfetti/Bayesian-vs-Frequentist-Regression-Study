# I modelli bayesiani (specialmente quelli con MCMC come in Stan, PyMC, ecc.) funzionano meglio quando le variabili sono centrare attorno a 0 e hanno varianza ≈ 1.
# 
# Questo rende più semplice specificare priori non informativi o debolmente informativi, come 
# 𝑁(0,1)
# N(0,1), che funzionano meglio su variabili standardizzate.
# 
# Favorisce la convergenza e riduce problemi numerici.

library(tidyverse)
library(R2jags)
library(mcmc)
library(coda)
library(ggmcmc)
library(dplyr)
library(rjags)
library(readr)

# Load dataset
stu <- read_csv("student-mat.csv")
str(stu)

# Normalize G3 to (0, 1) — this is now the consistent response variable across models
stu$G3_raw  <- stu$G3  # keep original for reference
stu$G3 <- (stu$G3_raw - min(stu$G3_raw)) / (max(stu$G3_raw) - min(stu$G3_raw))
stu$G3 <- (stu$G3 * 0.998) + 0.001
#summary(stu$G3)

# Standardize numeric predictor variables (mean 0, sd 1)
stu$age         <- scale(stu$age)
stu$Medu        <- scale(stu$Medu)
stu$Fedu        <- scale(stu$Fedu)
stu$traveltime  <- scale(stu$traveltime)
stu$studytime   <- scale(stu$studytime)
stu$failures    <- scale(stu$failures)
stu$famrel      <- scale(stu$famrel)
stu$freetime    <- scale(stu$freetime)
stu$goout       <- scale(stu$goout)
stu$Dalc        <- scale(stu$Dalc)
stu$Walc        <- scale(stu$Walc)
stu$health      <- scale(stu$health)
stu$absences    <- scale(stu$absences)
stu$G1          <- scale(stu$G1)
stu$G2          <- scale(stu$G2)

# Convert categorical variables to factors
stu$school      <- as.factor(stu$school)
stu$sex         <- as.factor(stu$sex)
stu$address     <- as.factor(stu$address)
stu$famsize     <- as.factor(stu$famsize)
stu$Pstatus     <- as.factor(stu$Pstatus)
stu$Mjob        <- as.factor(stu$Mjob)
stu$Fjob        <- as.factor(stu$Fjob)
stu$reason      <- as.factor(stu$reason)
stu$guardian    <- as.factor(stu$guardian)
stu$schoolsup   <- as.factor(stu$schoolsup)
stu$famsup      <- as.factor(stu$famsup)
stu$paid        <- as.factor(stu$paid)
stu$activities  <- as.factor(stu$activities)
stu$nursery     <- as.factor(stu$nursery)
stu$higher      <- as.factor(stu$higher)
stu$internet    <- as.factor(stu$internet)
stu$romantic    <- as.factor(stu$romantic)

# Final check on structure
str(stu)



# Final check on structure
str(stu)



str(stu)




# Normal Full -------------------------------------------------------------

# 1) Write Gaussian model to file
model_full <- "
model {
  for (i in 1:n) {
    G3[i] ~ dnorm(mu[i], tau)
    mu[i] <- b0
      + b1  * school[i]
      + b2  * sex[i]
      + b3  * age[i]
      + b4  * address[i]
      + b5  * famsize[i]
      + b6  * Pstatus[i]
      + b7  * Medu[i]
      + b8  * Fedu[i]
      + b9  * Mjob[i]
      + b10 * Fjob[i]
      + b11 * reason[i]
      + b12 * guardian[i]
      + b13 * traveltime[i]
      + b14 * studytime[i]
      + b15 * failures[i]
      + b16 * schoolsup[i]
      + b17 * famsup[i]
      + b18 * paid[i]
      + b19 * activities[i]
      + b20 * nursery[i]
      + b21 * higher[i]
      + b22 * internet[i]
      + b23 * romantic[i]
      + b24 * famrel[i]
      + b25 * freetime[i]
      + b26 * goout[i]
      + b27 * Dalc[i]
      + b28 * Walc[i]
      + b29 * health[i]
      + b30 * absences[i]
      + b31 * G1[i]
      + b32 * G2[i]
  }

  # Priors
  b0  ~ dnorm(0, 0.001)
  b1  ~ dnorm(0, 0.001)
  b2  ~ dnorm(0, 0.001)
  b3  ~ dnorm(0, 0.001)
  b4  ~ dnorm(0, 0.001)
  b5  ~ dnorm(0, 0.001)
  b6  ~ dnorm(0, 0.001)
  b7  ~ dnorm(0, 0.001)
  b8  ~ dnorm(0, 0.001)
  b9  ~ dnorm(0, 0.001)
  b10 ~ dnorm(0, 0.001)
  b11 ~ dnorm(0, 0.001)
  b12 ~ dnorm(0, 0.001)
  b13 ~ dnorm(0, 0.001)
  b14 ~ dnorm(0, 0.001)
  b15 ~ dnorm(0, 0.001)
  b16 ~ dnorm(0, 0.001)
  b17 ~ dnorm(0, 0.001)
  b18 ~ dnorm(0, 0.001)
  b19 ~ dnorm(0, 0.001)
  b20 ~ dnorm(0, 0.001)
  b21 ~ dnorm(0, 0.001)
  b22 ~ dnorm(0, 0.001)
  b23 ~ dnorm(0, 0.001)
  b24 ~ dnorm(0, 0.001)
  b25 ~ dnorm(0, 0.001)
  b26 ~ dnorm(0, 0.001)
  b27 ~ dnorm(0, 0.001)
  b28 ~ dnorm(0, 0.001)
  b29 ~ dnorm(0, 0.001)
  b30 ~ dnorm(0, 0.001)
  b31 ~ dnorm(0, 0.001)
  b32 ~ dnorm(0, 0.001)

  tau ~ dgamma(0.01, 0.01)

  # Derived
  sigma2 <- 1 / tau
  sigma  <- sqrt(sigma2)
}
"
cat(model_full, file = "model_full.txt")


# 2) Build the data list
dd <- list(
  n          = nrow(stu),
  G3         = as.numeric(stu$G3),
  school     = as.numeric(stu$school) - 1,
  sex        = as.numeric(stu$sex) - 1,
  age        = as.numeric(stu$age),
  address    = as.numeric(stu$address) - 1,
  famsize    = as.numeric(stu$famsize) - 1,
  Pstatus    = as.numeric(stu$Pstatus) - 1,
  Medu       = as.numeric(stu$Medu),
  Fedu       = as.numeric(stu$Fedu),
  Mjob       = as.numeric(stu$Mjob) - 1,
  Fjob       = as.numeric(stu$Fjob) - 1,
  reason     = as.numeric(stu$reason) - 1,
  guardian   = as.numeric(stu$guardian) - 1,
  traveltime = as.numeric(stu$traveltime),
  studytime  = as.numeric(stu$studytime),
  failures   = as.numeric(stu$failures),
  schoolsup  = as.numeric(stu$schoolsup) - 1,
  famsup     = as.numeric(stu$famsup) - 1,
  paid       = as.numeric(stu$paid) - 1,
  activities = as.numeric(stu$activities) - 1,
  nursery    = as.numeric(stu$nursery) - 1,
  higher     = as.numeric(stu$higher) - 1,
  internet   = as.numeric(stu$internet) - 1,
  romantic   = as.numeric(stu$romantic) - 1,
  famrel     = as.numeric(stu$famrel),
  freetime   = as.numeric(stu$freetime),
  goout      = as.numeric(stu$goout),
  Dalc       = as.numeric(stu$Dalc),
  Walc       = as.numeric(stu$Walc),
  health     = as.numeric(stu$health),
  absences   = as.numeric(stu$absences),
  G1         = as.numeric(stu$G1),
  G2         = as.numeric(stu$G2)
)


# 3) Parameters to monitor
params <- c("b0", paste0("b", 1:32), "sigma")

# 4) Initial values (all betas = 0, tau = 1)
inits <- function() {
  c(as.list(setNames(rep(0, 33), c("b0", paste0("b", 1:32)))),
    list(tau = 1))
}

# 5) Run the model
library(rjags)
fit <- jags(
  data               = dd,
  inits              = inits,
  parameters.to.save = params,
  model.file         = "model_full.txt",
  n.chains           = 3,
  n.iter             = 10000,
  n.burnin           = 2000
)

# 6) Summarize & plot
print(fit)

# Extract the posterior samples
samples_fit <- as.mcmc(fit)

# Time-series SE is the Monte Carlo Standard Error
summary(samples_fit)

#Effective Sample Size
effectiveSize(samples_fit)

# All plots
s= ggs(samples_fit)
ggmcmc(s)


# Normal ------------------------------------------------------------------

# 1) Write the reduced model to file
model_normal <- "
model {
  for (i in 1:n) {
    G3[i]      ~ dnorm(mu[i], tau)
    G3_pred[i] ~ dnorm(mu[i], tau)     # <-- posterior‐predictive
    mu[i]       <- b0
                 + b_age*age[i]
                 + b_famrel*famrel[i]
                 + b_absences*absences[i]
                 + b_G1*G1[i]
                 + b_G2*G2[i]
  }

  # Priors
  b0          ~ dnorm(0, 0.001)    # intercept
  b_age       ~ dnorm(0, 0.001)
  b_famrel    ~ dnorm(0, 0.001)
  b_absences  ~ dnorm(0, 0.001)
  b_G1        ~ dnorm(0, 0.001)
  b_G2        ~ dnorm(0, 0.001)

  tau         ~ dgamma(0.01, 0.01)

  # derived
  sigma2 <- 1 / tau
  sigma  <- sqrt(sigma2)
}
"

cat(model_normal, file = "model_normal.txt")


# 2) Prepare the data list
dd_red <- list(
  n         = nrow(stu),
  G3        = as.numeric(stu$G3),
  age       = as.numeric(stu$age),
  famrel    = as.numeric(stu$famrel),
  absences  = as.numeric(stu$absences),
  G1        = as.numeric(stu$G1),
  G2        = as.numeric(stu$G2)
)

# 3) Parameters to monitor
params_red <- c("b0", "b_age", "b_famrel", "b_absences", "b_G1", "b_G2", "sigma")

# 4) Initial values
inits_red <- function() {
  list(
    b0          = 0,
    b_age       = 0,
    b_famrel    = 0,
    b_absences  = 0,
    b_G1        = 0,
    b_G2        = 0,
    tau         = 1
  )
}

# 5) Run the reduced model
library(rjags)
fit_red <- jags(
  data               = dd_red,
  inits              = inits_red,
  parameters.to.save = params_red,
  model.file         = "model_normal.txt",
  n.chains           = 3,
  n.iter             = 10000,
  n.burnin           = 2000
)

# 6) Summarize
print(fit_red)

# Extract the posterior samples
samples_red <- as.mcmc(fit_red)

# Time-series SE is the Monte Carlo Standard Error
summary(samples_red)

#Effective Sample Size
effectiveSize(samples_red)

# All plots
s= ggs(samples_red )
ggmcmc(s)


# Beta --------------------------------------------------------------------


# 1) Write the reduced model
model_beta <- "
model {
  for (i in 1:n) {
    G3[i] ~ dbeta(alpha[i], beta_par[i])
    logit(mu[i]) <- b0
                   + b_age       * age[i]
                   + b_famrel    * famrel[i]
                   + b_absences  * absences[i]
                   + b_G1        * G1[i]
                   + b_G2        * G2[i]
  
    alpha[i]    <- mu[i] * phi
    beta_par[i] <- (1 - mu[i]) * phi
  }

  # Priors on regression coefficients
  b0          ~ dnorm(0, 0.001)    
  b_age       ~ dnorm(0, 0.001)
  b_famrel    ~ dnorm(0, 0.001)
  b_absences  ~ dnorm(0, 0.001)
  b_G1        ~ dnorm(0, 0.001)
  b_G2        ~ dnorm(0, 0.001)

  # Prior on precision φ
  phi         ~ dgamma(0.01, 0.01)

  # Derived dispersion measure
  disp        <- 1 / (1 + phi)
}
"
cat(model_beta, file = "model_beta.txt")


# 2) Prepare the data list
dd_beta <- list(
  n         = nrow(stu),
  G3        = as.numeric(stu$G3),       # now using G3 directly
  age       = as.numeric(stu$age),
  famrel    = as.numeric(stu$famrel),
  absences  = as.numeric(stu$absences),
  G1        = as.numeric(stu$G1),
  G2        = as.numeric(stu$G2)
)

# 3) Parameters to monitor
params_beta <- c("b0", "b_age", "b_famrel", "b_absences", 
                 "b_G1", "b_G2", "phi", "disp")

# 4) Initial values
inits_beta <- function() {
  list(
    b0          = 0,
    b_age       = 0,
    b_famrel    = 0,
    b_absences  = 0,
    b_G1        = 0,
    b_G2        = 0,
    phi         = 1
  )
}

# 5) Run the reduced Beta model
library(rjags)
fit_beta <- jags(
  data               = dd_beta,
  inits              = inits_beta,
  parameters.to.save = params_beta,
  model.file         = "model_beta.txt",
  n.chains           = 3,
  n.iter             = 10000,
  n.burnin           = 2000
)

# 6) Summarize & diagnostics
print(fit_beta)

# Extract the posterior samples
samples_beta <- as.mcmc(fit_beta)

# Summary including Monte Carlo SE
summary(samples_beta)

# Effective Sample Size
effectiveSize(samples_beta)

# All plots
s= ggs(samples_beta )
ggmcmc(s)

# Hierarchical ------------------------------------------------------------

# 1) Write hierarchical model to file
model_hierarchical <- "
model {
  for (i in 1:n) {
    G3[i] ~ dnorm(mu[i], tau)
    mu[i] <- b0[school[i]]
           + b_age       * age[i]
           + b_famrel    * famrel[i]
           + b_absences  * absences[i]
           + b_G1        * G1[i]
           + b_G2        * G2[i]
  }

  # Fixed‐effect priors
  b_age      ~ dnorm(0, 0.001)
  b_famrel   ~ dnorm(0, 0.001)
  b_absences ~ dnorm(0, 0.001)
  b_G1       ~ dnorm(0, 0.001)
  b_G2       ~ dnorm(0, 0.001)
  tau        ~ dgamma(0.01, 0.01)

  # Random intercepts for each school
  for (j in 1:n_schools) {
    b0[j] ~ dnorm(mu_b0, tau_b0)
  }

  # Hyperpriors
  mu_b0   ~ dnorm(0, 0.001)
  tau_b0  ~ dgamma(0.01, 0.01)

  # Derived quantities
  sigma      <- sqrt(1 / tau)
  sigma_b0   <- 1 / sqrt(tau_b0)
}
"
cat(model_hierarchical, file = "model_hierarchical.txt")


# 2) Prepare the data list
stu$school_idx <- as.numeric(stu$school)  # e.g. GP=1, MS=2

dd_hier <- list(
  n          = nrow(stu),
  G3         = as.numeric(stu$G3),
  age        = as.numeric(stu$age),
  famrel     = as.numeric(stu$famrel),
  absences   = as.numeric(stu$absences),
  G1         = as.numeric(stu$G1),
  G2         = as.numeric(stu$G2),
  school     = stu$school_idx,
  n_schools  = length(unique(stu$school_idx))
)

# 3) Parameters to monitor
params_hier <- c(
  "b0",   # random intercepts
  "mu_b0", # grand‐mean intercept
  "sigma_b0", # SD of intercept distribution
  "b_age",
  "b_famrel",
  "b_absences",
  "b_G1",
  "b_G2",
  "sigma" # overall residual SD
)

# 4) Initial values
inits_hier <- function() {
  list(
    b0       = rep(0, dd_hier$n_schools),
    b_age    = 0,
    b_famrel = 0,
    b_absences = 0,
    b_G1     = 0,
    b_G2     = 0,
    tau      = 1,
    mu_b0    = 0,
    tau_b0   = 1
  )
}

# 5) Run the hierarchical model
fit_hier <- jags(
  data               = dd_hier,
  inits              = inits_hier,
  parameters.to.save = params_hier,
  model.file         = "model_hierarchical.txt",
  n.chains           = 3,
  n.iter             = 10000,
  n.burnin           = 2000
)

# 6) Summarize & diagnostic plots
print(fit_hier)

# Extract the posterior samples
samples_hier <- as.mcmc(fit_hier)

# Time-series SE is the Monte Carlo Standard Error
summary(samples_hier)

#Effective Sample Size
effectiveSize(samples_hier)

# All plots
s= ggs(samples_hier )
ggmcmc(s)

# Frequentist -------------------------------------------------------------


# 1) Ensure your variables are numeric (they already are, but this won’t hurt)
stu <- read_csv("student-mat.csv")
stu$age      <- as.numeric(stu$age)
stu$famrel   <- as.numeric(stu$famrel)
stu$absences <- as.numeric(stu$absences)
stu$G1       <- as.numeric(stu$G1)
stu$G2       <- as.numeric(stu$G2)
stu$G3       <- as.numeric(stu$G3)
stu <- stu %>%
  mutate(across(c(age, famrel, absences, G1, G2), ~ scale(.)))

# 2) Fit the linear model WITHOUT standardizing
fit_lm <- lm(G3 ~ age + famrel + absences + G1 + G2, data = stu)

# 3) Examine the results
summary(fit_lm)

# 4) 95% confidence intervals on each coefficient
confint(fit_lm)




# Posterior Predictive  ----------------------------------------------------



# Load libraries
library(rjags)
library(ggplot2)

# 1) Write the model to file (with G3_pred included)
model_normal <- "
model {
  for (i in 1:n) {
    G3[i]      ~ dnorm(mu[i], tau)
    G3_pred[i] ~ dnorm(mu[i], tau)     # <-- posterior-predictive
    mu[i]       <- b0
                 + b_age*age[i]
                 + b_famrel*famrel[i]
                 + b_absences*absences[i]
                 + b_G1*G1[i]
                 + b_G2*G2[i]
  }

  # Priors
  b0          ~ dnorm(0, 0.001)    # intercept
  b_age       ~ dnorm(0, 0.001)
  b_famrel    ~ dnorm(0, 0.001)
  b_absences  ~ dnorm(0, 0.001)
  b_G1        ~ dnorm(0, 0.001)
  b_G2        ~ dnorm(0, 0.001)

  tau         ~ dgamma(0.01, 0.01)

  # derived
  sigma2 <- 1 / tau
  sigma  <- sqrt(sigma2)
}
"

cat(model_normal, file = "model_normal.txt")

# 2) Prepare the data list
dd_red <- list(
  n         = nrow(stu),
  G3        = as.numeric(stu$G3),
  age       = as.numeric(stu$age),
  famrel    = as.numeric(stu$famrel),
  absences  = as.numeric(stu$absences),
  G1        = as.numeric(stu$G1),
  G2        = as.numeric(stu$G2)
)

# 3) Parameters to monitor (include G3_pred)
params_red <- c("b0", "b_age", "b_famrel", "b_absences", "b_G1", "b_G2", "sigma", "G3_pred")

# 4) Initial values
inits_red <- function() {
  list(
    b0          = 0,
    b_age       = 0,
    b_famrel    = 0,
    b_absences  = 0,
    b_G1        = 0,
    b_G2        = 0,
    tau         = 1
  )
}

# 5) Run the reduced model
fit_red <- jags(
  data               = dd_red,
  inits              = inits_red,
  parameters.to.save = params_red,
  model.file         = "model_normal.txt",
  n.chains           = 3,
  n.iter             = 10000,
  n.burnin           = 2000
)

# 6) Summarize
print(fit_red)

# 7) Extract posterior predictive samples
g3_pred_samples <- fit_red$BUGSoutput$sims.list$G3_pred
pred_means <- colMeans(g3_pred_samples)
actual <- dd_red$G3

# 8) Plot 1: Actual vs Predicted
plot(actual, pred_means, 
     xlab = "Actual G3", ylab = "Predicted G3", 
     main = "Actual vs Posterior Predictive Mean")
abline(a = 0, b = 1, col = "red", lwd = 2)

# 9) Plot 2: Residuals vs Fitted
residuals <- actual - pred_means
qqnorm(residuals)

# 10) Plot 3: Density Comparison (using ggplot2)
df <- data.frame(
  Value = c(actual, pred_means),
  Type = rep(c("Actual", "Predicted"), each = length(actual))
)

ggplot(df, aes(x = Value, fill = Type)) +
  geom_density(alpha = 0.5) +
  labs(title = "Density of Actual vs Predicted G3", 
       x = "G3 Score", y = "Density") +
  theme_minimal()

