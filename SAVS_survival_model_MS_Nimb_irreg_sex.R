# SAVS multistate model for breeding survival, accounting for varying time intervals
# Sex is included as a shared predictor of survival across stages and periods.
# Male = 0 (reference); female = 1.

# Load libraries ----
library(nimbleEcology)
library(nimble)
library(tidyverse)
library(MCMCvis)
library(anytime)

mySeed <- 0
set.seed(mySeed)

# Set local repository in which to store data ----
local_data <- "C:/Users/Jelan/OneDrive/Desktop/University/University of Guelph/PhD_Thesis/Data"

# Load processed SAVS resighting data ----
detec_hist_full <- read_csv(paste0(local_data, "/breeding_survival/SAVS_resightings_pro.csv"))
detec_hist <- detec_hist_full %>% filter(!is.na(period))

# Complete encounter history with non-detections ----
detec_hist_fill <- detec_hist %>%
  complete(date, nesting(likely_band), fill = list(period = "Not seen")) %>%
  group_by(date) %>%
  fill(surveyor, start_time, end_time, precip, cloud_cover, wind, fog, Site,
       .direction = "down") %>%
  ungroup() %>%
  mutate(sighted = case_when(
    is.na(state) ~ 0,
    state == "prebreeding" ~ 1,
    state == "preparation" ~ 2,
    state == "nestling care" ~ 3,
    state == "fledgling care" ~ 4,
    state == "postbreeding" ~ 5
  ))

# Construct resighting matrix while preserving bird IDs/order ----
y_wide <- detec_hist_fill %>%
  select(date, sighted, likely_band) %>%
  group_by(date) %>%
  distinct(likely_band, .keep_all = TRUE) %>%
  pivot_wider(names_from = date, values_from = sighted, id_cols = likely_band) %>%
  mutate(likely_band = factor(likely_band, levels = unique(detec_hist$likely_band))) %>%
  arrange(likely_band)

bird_ids <- as.character(y_wide$likely_band)
y <- y_wide %>% select(-likely_band) %>% as.matrix()

# Interval lengths between survey occasions ----
delta.days <- detec_hist %>% ungroup() %>% distinct(date) %>%
  arrange(date) %>%
  mutate(time.diff = as.numeric(difftime(date, lag(date), units = "days"))) %>%
  filter(!is.na(time.diff)) %>% pull(time.diff)

# Match sex to encounter-history rows ----
bird_info <- detec_hist %>% distinct(likely_band, sex) %>%
  mutate(sex_code = case_when(
    sex == "M" ~ 0,
    sex == "F" ~ 1,
    TRUE ~ NA_real_
  ))
sex_all <- bird_info$sex_code[match(bird_ids, bird_info$likely_band)]

# Shift observations 0:5 to 1:6 for dDHMM (1 = not seen; 2:6 = states 1:5)
y_dhmm <- y + 1
n.ind.all <- nrow(y_dhmm)
n.occasions <- ncol(y_dhmm)
first_all <- apply(y_dhmm, 1, function(x) min(which(x > 1)))

# Initial state vector for CJS conditioning
init_state_all <- matrix(0, nrow = n.ind.all, ncol = 6)
for (i in 1:n.ind.all) {
  init_state_all[i, y_dhmm[i, first_all[i]] - 1] <- 1
}

# Remove birds first encountered on the final occasion; keep covariates aligned
keep <- which(first_all < n.occasions & !is.na(sex_all))
y_dhmm <- y_dhmm[keep, , drop = FALSE]
first <- first_all[keep]
init_state <- init_state_all[keep, , drop = FALSE]
sex <- sex_all[keep]
bird_ids_model <- bird_ids[keep]
n.ind <- nrow(y_dhmm)

if (n.ind == 0) stop("No individuals remain after filtering first-capture occasion and missing sex.")

# Map interval lengths to matrix indices ----
# 1: 1 d, 2: 2 d, 3: 3 d, 4: 4 d, 5: 5 d, 6: 6 d, 7: 8 d
# 8: 32 d, 9: 37 d, 10: 231 d
unique_dt <- c(1, 2, 3, 4, 5, 6, 8, 32, 37, 231)
int_idx <- match(delta.days, unique_dt)
stopifnot(!any(is.na(int_idx)))
stopifnot(length(int_idx) == n.occasions - 1)

# Transition structure is unchanged from the original model ----
multistate <- nimbleCode({
  # Shared sex effect for survival in each period; stage-specific intercepts.
  # beta.sex is on the logit scale and represents female relative to male.
  for (s in 1:5) {
    beta0_breed[s] ~ dnorm(3.9, sd = 1.5)
    beta0_post[s] ~ dnorm(3.9, sd = 1.5)
    beta0_winter[s] ~ dnorm(0, sd = 1.5)
  }
  
  beta.sex_breed ~ dnorm(0, sd = 1.5)
  beta.sex_post ~ dnorm(0, sd = 1.5)
  beta.sex_winter ~ dnorm(0, sd = 1.5)

  # Detection priors
  for (s in 1:5) {
    beta0_p[s] ~ dnorm(0, sd = 1.5)
  }
  
  beta.sex_p ~ dnorm(0, sd = 1.5)
  
  # Breeding season: individual x state daily survival and transition matrices
  for (i in 1:n.ind) {
    for (s in 1:5) {
      logit(phi_breed[i,s]) <- beta0_breed[s] + beta.sex_breed * sex[i]
    }
  }
  
  # Transition weights for breeding stages (same structure as original)
  g_breed[1,1] ~ dgamma(1,1)
  g_breed[1,2] ~ dgamma(1,1)
  g_breed[1,3] <- 0
  g_breed[1,4] <- 0
  g_breed[1,5] ~ dgamma(1,1)
  
  g_breed[2,1] <- 0
  g_breed[2,2] ~ dgamma(1,1)
  g_breed[2,3] ~ dgamma(1,1)
  g_breed[2,4] <- 0
  g_breed[2,5] ~ dgamma(1,1)
  
  g_breed[3,1] <- 0
  g_breed[3,2] ~ dgamma(1,1)
  g_breed[3,3] ~ dgamma(1,1)
  g_breed[3,4] ~ dgamma(1,1)
  g_breed[3,5] ~ dgamma(1,1)
  
  g_breed[4,1] <- 0
  g_breed[4,2] ~ dgamma(1,1)
  g_breed[4,3] <- 0
  g_breed[4,4] ~ dgamma(1,1)
  g_breed[4,5] ~ dgamma(1,1)
  
  for (s in 1:4) {
    psi_breed[s,1:5] <- g_breed[s,1:5] / sum(g_breed[s,1:5])
  }
  for (j in 1:4) psi_breed[5,j] <- 0
  psi_breed[5,5] <- 1
  
  # Construct daily breeding transition matrix for each bird
  for (i in 1:n.ind) {
    for (s in 1:5) {
      for (j in 1:5) G_breed1[i,s,j] <- phi_breed[i,s] * psi_breed[s,j]
      G_breed1[i,s,6] <- 1 - phi_breed[i,s]
    }
    for (j in 1:5) G_breed1[i,6,j] <- 0
    G_breed1[i,6,6] <- 1
    
    G_breed2[i,1:6,1:6] <- G_breed1[i,1:6,1:6] %*% G_breed1[i,1:6,1:6]
    G_breed3[i,1:6,1:6] <- G_breed2[i,1:6,1:6] %*% G_breed1[i,1:6,1:6]
    G_breed4[i,1:6,1:6] <- G_breed2[i,1:6,1:6] %*% G_breed2[i,1:6,1:6]
    G_breed5[i,1:6,1:6] <- G_breed4[i,1:6,1:6] %*% G_breed1[i,1:6,1:6]
    G_breed6[i,1:6,1:6] <- G_breed4[i,1:6,1:6] %*% G_breed2[i,1:6,1:6]
    G_breed8[i,1:6,1:6] <- G_breed4[i,1:6,1:6] %*% G_breed4[i,1:6,1:6]
    
    Gamma_unique[i,1,1:6,1:6] <- G_breed1[i,1:6,1:6]
    Gamma_unique[i,2,1:6,1:6] <- G_breed2[i,1:6,1:6]
    Gamma_unique[i,3,1:6,1:6] <- G_breed3[i,1:6,1:6]
    Gamma_unique[i,4,1:6,1:6] <- G_breed4[i,1:6,1:6]
    Gamma_unique[i,5,1:6,1:6] <- G_breed5[i,1:6,1:6]
    Gamma_unique[i,6,1:6,1:6] <- G_breed6[i,1:6,1:6]
    Gamma_unique[i,7,1:6,1:6] <- G_breed8[i,1:6,1:6]
  }
  
  # Post-breeding: deterministic movement into post-breeding state
  for (s in 1:4) for (j in 1:5) psi_post[s,j] <- equals(j,5)
  for (j in 1:4) psi_post[5,j] <- 0
  psi_post[5,5] <- 1
  
  for (i in 1:n.ind) {
    for (s in 1:5) {
      logit(phi_post[i,s]) <- beta0_post[s] + beta.sex_post * sex[i]
      for (j in 1:5) G_post1[i,s,j] <- phi_post[i,s] * psi_post[s,j]
      G_post1[i,s,6] <- 1 - phi_post[i,s]
    }
    for (j in 1:5) G_post1[i,6,j] <- 0
    G_post1[i,6,6] <- 1
    
    G_post2[i,1:6,1:6] <- G_post1[i,1:6,1:6] %*% G_post1[i,1:6,1:6]
    G_post4[i,1:6,1:6] <- G_post2[i,1:6,1:6] %*% G_post2[i,1:6,1:6]
    G_post5[i,1:6,1:6] <- G_post4[i,1:6,1:6] %*% G_post1[i,1:6,1:6]
    G_post8[i,1:6,1:6] <- G_post4[i,1:6,1:6] %*% G_post4[i,1:6,1:6]
    G_post16[i,1:6,1:6] <- G_post8[i,1:6,1:6] %*% G_post8[i,1:6,1:6]
    G_post32[i,1:6,1:6] <- G_post16[i,1:6,1:6] %*% G_post16[i,1:6,1:6]
    G_post37[i,1:6,1:6] <- G_post32[i,1:6,1:6] %*% G_post5[i,1:6,1:6]
    
    Gamma_unique[i,8,1:6,1:6] <- G_post32[i,1:6,1:6]
    Gamma_unique[i,9,1:6,1:6] <- G_post37[i,1:6,1:6]
  }
  
  # Overwinter interval: sex-specific survival, surviving birds reset to prebreeding
  for (i in 1:n.ind) {
    for (s in 1:5) {
      logit(phi_winter[i,s]) <- beta0_winter[s] + beta.sex_winter * sex[i]
      Gamma_unique[i,10,s,1] <- phi_winter[i,s]
      for (j in 2:5) Gamma_unique[i,10,s,j] <- 0
      Gamma_unique[i,10,s,6] <- 1 - phi_winter[i,s]
    }
    for (j in 1:5) Gamma_unique[i,10,6,j] <- 0
    Gamma_unique[i,10,6,6] <- 1
  }
  
  # Map interval matrices to observation intervals
  for (i in 1:n.ind) {
    for (t in 1:(n.occasions-1)) {
      gamma_t[i,1:6,1:6,t] <- Gamma_unique[i,int_idx[t],1:6,1:6]
    }
  }
  
  # Observation model
  # Shared sex effect for detection probability in each period; stage-specific intercepts.
  # beta.sex is on the logit scale and represents female relative to male.
  for (i in 1:n.ind) {
    for (s in 1:5) {
      logit(p[i,s]) <- beta0_p[s] + beta.sex_p * sex[i]
      
      omega[i,s,1] <- 1 - p[i,s]
      
      for (o in 2:6) {
        omega[i,s,o] <- equals(s+1,o) * p[i,s]
      }
    }
  }
  
  # Dead individuals cannot be detected
  for (i in 1:n.ind) {
    omega[i,6,1] <- 1
    
    for (o in 2:6) {
      omega[i,6,o] <- 0
    }
  }
  
  # dDHMM likelihood
  for (i in 1:n.ind) {
    y[i,first[i]:n.occasions] ~ dDHMM(
      init = init_state[i,1:6],
      probObs = omega[i,1:6,1:6],
      probTrans = gamma_t[i,1:6,1:6,first[i]:(n.occasions-1)],
      len = n.occasions-first[i]+1,
      checkRowSums = 0
    )
  }
})

# Constants and data ----
my.constants <- list(
  n.ind = n.ind,
  n.occasions = n.occasions,
  first = first,
  init_state = init_state,
  int_idx = int_idx,
  sex = sex
)
my.data <- list(y = y_dhmm)


# Initial values ----
inits <- function() {
  g_breed_init <- matrix(c(
    1, 1, NA, NA, 1,
    NA, 1, 1, NA, 1,
    NA, 1, 1, 1, 1,
    NA, 1, NA, 1, 1
  ), nrow = 4, byrow = TRUE)
  list(
    beta0_breed = rnorm(5, qlogis(0.98), 0.3),
    beta0_post = rnorm(5, qlogis(0.98), 0.3),
    beta0_winter = rnorm(5, qlogis(0.5), 0.3),
    beta.sex_breed = rnorm(1, 0, 0.2),
    beta.sex_post = rnorm(1, 0, 0.2),
    beta.sex_winter = rnorm(1, 0, 0.2),
    beta0_p = rnorm(5, qlogis(0.5), 0.3),
    beta.sex_p = rnorm(1, 0, 0.2),
    g_breed = g_breed_init * runif(20, 0.5, 1.5)
  )
}

# Parameters to monitor ----
parameters.to.save <- c(
  "beta0_breed", "beta.sex_breed",
  "beta0_post", "beta.sex_post",
  "beta0_winter", "beta.sex_winter",
  "psi_breed", "psi_post",
  "p", "beta0_p", "beta.sex_p"
)


# MCMC settings ----
n.iter <- 10000
n.burnin <- 1000
n.chains <- 2


mcmc.multi.state <- nimbleMCMC(
  code = multistate,
  constants = my.constants,
  data = my.data,
  inits = inits,
  monitors = parameters.to.save,
  niter = n.iter,
  nburnin = n.burnin,
  nchains = n.chains
)

# # Save model results ----
# saveRDS(
#   mcmc.multi.state,
#   paste0(local_data, "/breeding_survival/model_outputs/multi_state_daily_matrix_sex.rds")
# )

# load the model ----
#mcmc.multi.state<- readRDS(paste0(local_data, "/breeding_survival/model_outputs/multi_state_daily_matrix_sex.rds"))

# Summarize and visualize output ----
mcmc.ms <- MCMCsummary(object = mcmc.multi.state, round = 4)
mcmc.ms$param <- row.names(mcmc.ms)
MCMCtrace(mcmc.multi.state)

# Plotting model results ----

# Get model summary 
df <- data.frame(activity = c("1", "2", '3', '4', '5', "1", "2", '3', '4', '5'),
                    mean = c(0.9894, 0.9967, 0.9961, 0.9914, 0.9833,
                             0.9954,0.9985, 0.9983, 0.9961, 0.9923),
                    lower = c(0.9842, 0.9915, 0.9891, 0.9782, 0.9599,
                              0.9912, 0.9958, 0.9949, 0.9895, 0.9798),
                   upper = c(0.9936, 0.9995, 0.9996,0.9996, 0.9977,
                             0.9980, 0.9998, 0.9998, 0.9996, 0.9992),
                   sex = c("male", "male", "male","male","male",
                          "female", "female","female","female","female"))

# plot model results
stage_survival <- ggplot(data = df) +
  geom_errorbar(aes(x = activity, ymin = lower, ymax = upper, group = sex), position = position_dodge(width = 0.5), width = 0.3) + 
  scale_x_discrete(limits = c("1", "2", '3', '4', '5'),
                   labels = c("Prebreeding", "Preparation", "Nestling\n care", "Fledgling\n care", "Postbreeding"))+
  geom_point(aes(x = activity, y = mean, colour= sex, group = sex), position = position_dodge(width = 0.5), size = 3) + 
  labs(y = "Survival probability", x = "Breeding cycle stage") + 
  theme(plot.background =  element_rect(fill = "white"),
        panel.background =  element_rect(fill = "white"),
        axis.line = element_line(colour = "black"),
        panel.grid.major = element_line(colour = "lightgray"),
        #panel.grid.minor= element_line(colour = "lightgray"),
        text = element_text(size = 14),
        axis.text= element_text(size = 14))

ggsave(stage_survival, file = "stage_survival.png", 
       path = "C:/Users/Jelan/OneDrive/Desktop/University/University of Guelph/PhD_Thesis/Chapter_3_breeding_survival/breeding_survival_figures",
       dpi = 200,
       units = "cm", 
       width = 20, height = 10)
  