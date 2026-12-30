# SAVS model for breeding survival, accounting for varying time intervals
# Here, only males are included in the model 

# Resources 

# Olivier Gimenez guide: https://oliviergimenez.github.io/bayesian-hmm-cr-workshop-valencia/worksheets/2_demo.html 
# Olivier Giminez guide2: https://oliviergimenez.github.io/banana-book/intronimble.html 
# Introduction to Nimble: https://cran.r-project.org/web/packages/nimbleEcology/vignettes/Introduction_to_nimbleEcology.html 
# Marks manual chapter on multi-state models: http://www.phidot.org/software/mark/docs/book/pdf/chap10.pdf  

# Load libraries 
library(nimbleEcology)
library(nimble)
library(tidyverse)
library(MCMCvis)
library(anytime)

# Set a seed for reproducibility 
mySeed <- 0
set.seed(mySeed)

# Set local repository in which to store data ----
local_data <- "C:/Users/Jelan/OneDrive/Desktop/University/University of Guelph/PhD_Thesis/Data"

# Load processed SAVS resighting data 
detec_hist_full <- read_csv(paste0(local_data,"/breeding_survival/SAVS_resightings_pro.csv"))

# We can break this history down in a full (all days) and survey only dataset (only survey days) 
detec_hist <- detec_hist_full %>% filter(!is.na(period)) %>%
  # We filter by  year because 2025 does not have arrival data 
  filter(year == 2026)

## Complete the data by adding non-detections as NA ----
detec_hist_fill <- detec_hist %>% complete(date, nesting(likely_band), fill = list(period = "Not seen")) %>%
  group_by(date) %>%
  fill(surveyor, start_time, end_time, precip, cloud_cover, wind, fog, Site, .direction = "downup") %>%
  group_by(likely_band) %>%
  fill(sex, .direction = "downup") %>%
  ungroup() %>%
  # add 1s and 2s to indicate whether an individual was resighted 
  mutate(sighted = case_when(is.na(state) ~ 0,
                             state == "prebreeding" ~1,
                             state == "preparation" ~1,
                             state == "nestling care" ~1,
                             state =="fledgling care" ~1,
                             state == "postbreeding" ~1,)) %>%
  # we remove_individuals seen for the first time on the last survey 
  group_by(likely_band) %>%
  arrange(date) %>%
  filter(first(date[sighted == 1]) != max(date))

# We filter to include only males and local birds
detec_hist_fill <- detec_hist_fill %>% filter(sex == "M" & (likely_band %notin% c("Y.YO")))

# We convert our data to a resighting matrix ---- 
y_prep <- detec_hist_fill %>% select(date, sighted, likely_band) %>% group_by(date) %>% 
  distinct(likely_band, .keep_all = T) %>%
  pivot_wider(names_from = date, values_from = sighted, id_cols = c(likely_band)) %>%
  mutate(likely_band = factor(likely_band, levels = unique(detec_hist$likely_band))) %>%
  arrange(likely_band)

y <- y_prep %>% select(-likely_band)%>% as.matrix()

# For modelling, obtain the time between resighting attempts ----
delta.days <- detec_hist %>% ungroup() %>% distinct(date) %>%
  arrange(date) %>% 
  mutate(time.diff = as.numeric(difftime(date, lag(date), units = "days"))) %>%
  filter(!is.na(time.diff )) %>%
  pull(time.diff)

# Pull covariates ---- 

## Define stage for each resighting occasion ---
stages_p <- detec_hist %>% arrange(date) %>%
  group_by(date) %>% distinct(date,period, year) %>%
  # let's make the last interval in a year migration 
  group_by(year) %>%
  #mutate(period = ifelse(date == last(date), "migration", period)) %>%
  #convert to numbers for fitting
  mutate(period = case_when(period == "prebreeding" ~ 1,
                            period == "breeding" ~ 2,
                            period == "postbreeding" ~ 3)) %>% pull(period)

# We won't need the first occasion the survival probability (applies to intervals)
stages_surv <- stages_p [2:length(stages_p )]

# Find the first sighting of each inidviduals including outside of surveys ----
est.arrival.dt <- read.csv(paste0(local_data,"/breeding_survival/SAVS_first_sightings.csv"))

#Check that all individuals seen in surveys have an estimated arrival
miss.ar <- which(!(detec_hist_fill$likely_band %in% est.arrival.dt$band_combination))
unique(detec_hist_fill$likely_band[miss.ar])

# merge with resighting matrix data to get the right order of individuals, then extract
est.arrivals <- merge(est.arrival, y_prep, by.x = "band_combination", by.y = "likely_band") %>%
  mutate(Date = scale(yday(Date))) %>%
  pull(Date) %>% as.vector()

# Find the first sighting occasion for each individual during a survey
first_sighting <- apply(y, 1, function(x) min(which(x > 0))) %>% 
  scale() %>%
  as.vector()

# build the model ----
cjs_code <- nimbleCode({
  
  # -------------------------------------------------------
  # 1. Priors
  # -------------------------------------------------------
  
  # Shared baseline daily survival
  alpha_phi ~ dnorm(qlogis(0.999), sd = 1.5)
  
  # Occasion-specific detection probability
  alpha_p ~ dlogis(0, 1)
  
  # Survival covariates 
  
  # Period effects
  beta_period[1] <- 0
  beta_period[2] ~ dnorm(0, sd = 2)
  beta_period[3] ~ dnorm(0, sd = 2)
  
  # arrival timing 
  beta_arrival ~ dnorm(0, sd = 2)
  
  # Detection probability covariates 
  
  # period 
  beta_period_p[1] <- 0
  beta_period_p[2] ~ dnorm(0, sd = 2)
  beta_period_p[3] ~ dnorm(0, sd = 2)
  
  # -------------------------------------------------------
  # 2. Survival and detection probabilities
  # -------------------------------------------------------
  
  for (i in 1:n_ind) {
    
    # Survival probability
    for (t in f[i]:(n_occasions - 1)) {
      
      logit(phi_unit[i, t]) <- alpha_phi +
        beta_period[period_phi[t]] + # effect of period 
        beta_arrival * arrival[i] # effect of arrival 
      
      # Adjust daily survival for interval length
      phi[i, t] <- pow(phi_unit[i, t], dt[t])
    }
    
    # Detection probability
    for (t in (f[i] + 1):n_occasions) {
      
      logit(p[i, t]) <- alpha_p +
        beta_period_p[period_p[t]] # effect of period 
    }
  }
  
  
  # -------------------------------------------------------
  # 3. State-space likelihood
  # -------------------------------------------------------
  
  for (i in 1:n_ind) {
    
    # All individuals are alive at first capture
    z[i, f[i]] <- 1
    
    for (t in (f[i] + 1):n_occasions) {
      
      # Survival process
      z[i, t] ~ dbern(z[i, t - 1] * phi[i, t - 1])
      
      # Observation process
      y[i, t] ~ dbern(z[i, t] * p[i, t])
    }
  }
})

# Find the first capture occasion for each individual
first <- apply(y, 1, function(x) min(which(x > 0)))

# provide constants 
constants <- list(
  n_ind = nrow(y),
  n_occasions = ncol(y),
  period_phi = stages_surv,
  period_p = stages_p,
  arrival = est.arrivals,
  dt = delta.days,
  f = first)

# initial values 
# Helper function to initialize latent state z
init_z <- function(y, f) {
  z <- matrix(NA, nrow = nrow(y), ncol = ncol(y))
  for (i in 1:nrow(y)) {
    last_obs <- max(which(y[i, ] == 1))
    # Set z = 1 between first capture and last capture
    if (last_obs > f[i]) {
      z[i, (f[i] + 1):last_obs] <- 1
    }
    # Set z = 1 (alive) for unobserved trailing occasions when daily survival is high
    if (last_obs < ncol(y)) {
      z[i, (last_obs + 1):ncol(y)] <- 1
    }
  }
  return(z)
}

# Initial values function tailored for daily base units
inits  <- function() {
  list(
    
    alpha_phi = rnorm(1, qlogis(0.98), 0.2),
    
    alpha_p = rnorm(1, 0, 0.3),
    
    beta_period = c(NA,rnorm(2, 0, 0.1)),
    
    beta_arrival = rnorm(1, 0, 0.1),
    
    beta_period_p = c(NA, rnorm(2, 0, 0.1)),
    
    z = init_z(data$y, constants$f)
  )
}

# define model data 
data <- list(y = y)

# Check model constants
stopifnot(
  ncol(y) == length(stages_surv) + 1,
  ncol(y) - 1 == length(delta.days),
  nrow(y) == length(first),
  nrow(y) == length(est.arrivals),
  nrow(y) == length(first_sighting)
)

stopifnot(
  all(stages_surv %in% 1:3),
  all(stages_p %in% 1:3),
  all(delta.days > 0),
  all(first >= 1 & first < ncol(y))
)

# Check initial log-probability 
model <- nimbleModel(cjs_code, constants = constants, data = data, inits = inits())
model$calculate()

p_monitors <- paste0("alpha_p[2:", constants$n_occasions, "]")

# Build and run MCMC
mcmc_out <- nimbleMCMC(
  code = cjs_code,
  constants = constants,
  data = data,
  inits = inits,
  monitors = c("alpha_phi", p_monitors, "beta_period", "beta_arrival",
               "beta_period_p"),
  niter = 40000,
  nburnin = 2000,
  nchains = 3
)

# Find names of phi and p parameters 
pphi <- colnames(mcmc_out$chain1) 
pphi <- grep(c("alpha_p"), pphi, ignore.case = F, value = TRUE) 
pphi <- pphi[pphi != "alpha_p[1]"]

# Transform only those columns to the probability scale across all chains
mcmc_prob <- lapply(mcmc_out, function(chain) {
  chain[, pphi] <- plogis(chain[, pphi])
  chain
})

# Summarize the output  ----
mcmc.alpha <- MCMCsummary(
  object = mcmc_prob,
  excl = "alpha_p[1]",
  ISB = F,
  exact = T,
  round = 6
)

# traceplots  ----
mcmc.alpha$param <- row.names(mcmc.alpha)
MCMCtrace(mcmc_prob)

# Visualize parameter effects ----

# Convert MCMC samples to a matrix (combines all chains)
samples_mat <-  do.call(rbind, mcmc_out)

# arrival timing plot ---

# Extract posterior draws for intercept and slope (adjust parameter names to match your model)
b0 <- samples_mat[, "alpha_phi"]
b1 <- samples_mat[, "beta_arrival"]

# Prepare arrival timing values on hwich to make predictions 
x_seq <- seq(min(est.arrivals), max(est.arrivals), length.out = 100)

# Also prepare unscale values of arrival timing for plotting 
est.arrival.unscaled <- merge(est.arrival, y_prep, by.x = "band_combination", by.y = "likely_band") %>%
  mutate(Date = yday(Date)) %>%
  pull(Date) %>% as.vector()

x_seq_unscaled <- seq(min(est.arrival.unscaled), max(est.arrival.unscaled), length.out = 100)

# Calculate predicted survival probability for every MCMC iteration
# Outer product computes (b0 + b1 * x) for all iterations x 100 grid points
logit_phi <- outer(b0, rep(1, length(x_seq))) + outer(b1, x_seq)
phi_pred  <- plogis(logit_phi) # Inverse logit

# 4. Summarize posterior mean and 95% Credible Intervals (CrI)
arrival_timing_df <- data.frame(
  x = x_seq,
  mean = apply(phi_pred, 2, mean),
  lower = apply(phi_pred, 2, quantile, probs = 0.025),
  upper = apply(phi_pred, 2, quantile, probs = 0.975)
)

# plot survival probability as a function of arrival timing 
ggplot(data = arrival_timing_df) +
  geom_line(aes(x = x_seq_unscaled, y = mean), linewidth = 1) + 
  geom_ribbon(aes(x = x_seq_unscaled, ymin = lower, ymax = upper), fill = "lightgrey", alpha = 0.5) + 
  labs(y = "Survival probability", x = "Estimated arrival") + 
  theme(plot.background =  element_rect(fill = "white"),
        panel.background =  element_rect(fill = "white", colour = "black"),
        text = element_text(size = 12))

# Period plot ---

# Extract posterior draws for intercept and slope (adjust parameter names to match your model)
# apply inverse logist 
phi_samples<- data.frame(
  prebreeding = plogis(samples_mat[, "alpha_phi"]),
  breeding = plogis( samples_mat[, "alpha_phi"] +
                       samples_mat[, "beta_period[2]"]),
  postbreeding = plogis( samples_mat[, "alpha_phi"] +
                           samples_mat[, "beta_period[3]"])
)


# Summarize posterior mean and credible intervals 
period_df <- data.frame(
  Group = colnames(phi_samples),
  mean  = apply(phi_samples, 2, mean),
  lower = apply(phi_samples, 2, quantile, probs = 0.025),
  upper = apply(phi_samples, 2, quantile, probs = 0.975))

# plot survival probability as a function of arrival timing 
ggplot(data = period_df) +
  geom_errorbar(aes(x = Group, ymin = lower, ymax = upper), position = position_dodge(width = 0.5)) + 
  scale_x_discrete(limits = c("prebreeding", "breeding", "postbreeding"),
                   labels = c("Prebreeding", "Breeding", "Postbreeding"))+
  geom_point(aes(x = Group, y = mean), position = position_dodge(width = 0.5), size = 3) + 
  labs(y = "Survival probability", x = "First sighting") + 
  theme(plot.background =  element_rect(fill = "white"),
        panel.background =  element_rect(fill = "white"),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 12))

ggsave(arrival.interaction.plot, file = "arrival.timing.sex.png", 
       path = "C:/Users/Jelan/OneDrive/Desktop/University/University of Guelph/PhD_Thesis/Chapter_3_breeding_survival/breeding_survival_figures",
       dpi = 200,
       units = "cm", 
       width = 20, height = 10)
