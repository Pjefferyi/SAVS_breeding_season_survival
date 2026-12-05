# SAVS multistate molde for breeding survival, accounting for varying time intervals 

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

# this is a revision of my multistate model, with the goal of accounting for the time interval betweens uccessive resigthing attemps 
# In our study, we cannot assume that the probability of switchign states holds a constant daily value 
# We likely need a separate annual matric for the pre-breeding and active breeding period (surveys every 2 and 5 days)
# We need a separaet matrix for the 30 day gap betwene august and september. should force birds to go into post-breeding state 
# We need a separate matrix for annual returns after migration, and reset individuals to pre-breeding and nestlingn 


# Set local repository in which to store data ----
local_data <- "C:/Users/Jelan/OneDrive/Desktop/University/University of Guelph/PhD_Thesis/Data"

# Load processed SAVS resighting data 
detec_hist_full <- read_csv(paste0(local_data,"/breeding_survival/SAVS_resightings_pro.csv"))

# We can break this history down in a full (all days) and survey only dataset (only survey days) 
detec_hist <- detec_hist_full %>% filter(!is.na(period))

## Complete the data by adding non-detections as NA ----
detec_hist_fill <- detec_hist %>% complete(date, nesting(likely_band), fill = list(period = "Not seen")) %>%
  group_by(date)%>%
  fill(surveyor, start_time, end_time, precip, cloud_cover, wind, fog, Site, .direction = "down") %>%
  ungroup() %>%
  # add 1s and 2s to indicate whether an individual was resighted 
  mutate(sighted = case_when(is.na(state) ~ 0,
                             state == "prebreeding" ~1,
                             state == "preparation" ~2,
                             state == "nestling care" ~3,
                             state =="fledgling care" ~4,
                             state == "postbreeding" ~5,))

# We convert our data to a resighting matrix ---- 
y <- detec_hist_fill %>% select(date, sighted, likely_band) %>% group_by(date) %>% 
  distinct(likely_band, .keep_all = T) %>%
  pivot_wider(names_from = date, values_from = sighted, id_cols = c(likely_band)) %>%
  mutate(likely_band = factor(likely_band, levels = unique(detec_hist$likely_band))) %>%
  arrange(likely_band)

y <- y %>% select(-likely_band)%>% as.matrix()

# For modelling, obtain the time between resighting attempts ----
delta.days <- detec_hist %>% ungroup() %>% distinct(date) %>%
  arrange(date) %>% 
  mutate(time.diff = as.numeric(difftime(date, lag(date), units = "days"))) %>%
  filter(!is.na(time.diff )) %>%
  pull(time.diff)

# For modelling, obtain a list of sexes ----
sex <- detec_hist %>% distinct(likely_band, sex) %>% filter(!is.na(sex)) %>%
  mutate(sex = ifelse(sex == "M", 1, 2)) %>% pull(sex)

# Build the multistate model ----

# 1. Recode y from 0:5 to 1:6 (required by nimbleEcology::dDHMM)
# 1 = Not seen, 2 = prebreeding, 3 = preparation, 4 = nestling care, 5 = fledgling care, 6 = postbreeding
y_dhmm <- y + 1

# 2. Get first capture occasion and initial state vector for each individual (CJS conditioning)
n.ind <- nrow(y_dhmm)
n.occasions <- ncol(y_dhmm)

first <- apply(y_dhmm, 1, function(x) min(which(x > 1)))
init_state <- matrix(0, nrow = n.ind, ncol = 6)
for (i in 1:n.ind) {
  # Subtract 1 from observation code (2:6) to get true state (1:5) at first capture
  init_state[i, y_dhmm[i, first[i]] - 1] <- 1
}

# Remove individuals first seen on the very last occasion (cannot contribute to transitions)
keep <- which(first < n.occasions)
y_dhmm <- y_dhmm[keep, ]
first <- first[keep]
init_state <- init_state[keep, ]
n.ind <- nrow(y_dhmm)

# 3. Map your 10 unique interval lengths to indices 1:10
# 1: 1d, 2: 2d, 3: 3d, 4: 4d, 5: 5d, 6: 6d, 7: 8d (Breeding)
# 8: 32d, 9: 37d (Post-breeding off-season)
# 10: 231d (Over-winter / migration)
unique_dt <- c(1, 2, 3, 4, 5, 6, 8, 32, 37, 231)
int_idx <- match(delta.days, unique_dt)

# Verify no NAs in int_idx
stopifnot(!any(is.na(int_idx)))

# 4. Dirichlet prior concentration matrices (0 = structurally impossible daily transition)
# Rows = state at t, Columns = state at t+1 (1=pre, 2=prep, 3=nest, 4=fledg, 5=post)
alpha_breed <- matrix(c(
  1, 1, 0, 0, 1,  # prebreeding -> stay, prep, or post (skip/fail)
  0, 1, 1, 0, 1,  # preparation -> stay, nestling, or post (nest failure)
  0, 1, 1, 1, 1,  # nestling -> renest (prep), stay, fledgling, or post
  0, 1, 0, 1, 1,  # fledgling -> renest (prep), stay, or post
  0, 0, 0, 0, 1   # postbreeding -> stay in postbreeding during summer
), nrow = 5, byrow = TRUE)

alpha_post <- matrix(c(
  0, 0, 0, 0, 1,  # late prebreeding ->  move to postbreeding
  0, 0, 0, 0, 1,  # late preparation ->  move to postbreeding
  0, 0, 0, 0, 1,  # late nestling ->  move to postbreeding
  0, 0, 0, 0, 1,  # late fledgling -> move to postbreeding
  0, 0, 0, 0, 1   # postbreeding -> remain in postbreeding
), nrow = 5, byrow = TRUE)

multistate <- nimbleCode({
  
  # =========================================================================
  # A. BREEDING SEASON DAILY MATRIX (Intervals 1 to 7: 1, 2, 3, 4, 5, 6, 8 d)
  # =========================================================================
  for (s in 1:5) {
    phi_breed[s] ~ dunif(0, 1)
  }
  
  # Row 1: prebreeding -> stay (1), prep (2), or post (5)
  g_breed[1, 1] ~ dgamma(1, 1)
  g_breed[1, 2] ~ dgamma(1, 1)
  g_breed[1, 3] <- 0
  g_breed[1, 4] <- 0
  g_breed[1, 5] ~ dgamma(1, 1)
  
  # Row 2: preparation -> stay (2), nestling (3), or post (5)
  g_breed[2, 1] <- 0
  g_breed[2, 2] ~ dgamma(1, 1)
  g_breed[2, 3] ~ dgamma(1, 1)
  g_breed[2, 4] <- 0
  g_breed[2, 5] ~ dgamma(1, 1)
  
  # Row 3: nestling -> prep (2), stay (3), fledgling (4), or post (5)
  g_breed[3, 1] <- 0
  g_breed[3, 2] ~ dgamma(1, 1)
  g_breed[3, 3] ~ dgamma(1, 1)
  g_breed[3, 4] ~ dgamma(1, 1)
  g_breed[3, 5] ~ dgamma(1, 1)
  
  # Row 4: fledgling -> prep (2), stay (4), or post (5)
  g_breed[4, 1] <- 0
  g_breed[4, 2] ~ dgamma(1, 1)
  g_breed[4, 3] <- 0
  g_breed[4, 4] ~ dgamma(1, 1)
  g_breed[4, 5] ~ dgamma(1, 1)
  
  for (s in 1:4) {
    psi_breed[s, 1:5] <- g_breed[s, 1:5] / sum(g_breed[s, 1:5])
  }
  for (j in 1:4) {
    psi_breed[5, j] <- 0
  }
  psi_breed[5, 5] <- 1
  
  for (s in 1:5) {
    for (j in 1:5) {
      G_breed1[s, j] <- phi_breed[s] * psi_breed[s, j]
    }
    G_breed1[s, 6] <- 1 - phi_breed[s]
  }
  for (j in 1:5) {
    G_breed1[6, j] <- 0
  }
  G_breed1[6, 6] <- 1
  
  G_breed2[1:6, 1:6] <- G_breed1[1:6, 1:6] %*% G_breed1[1:6, 1:6]
  G_breed3[1:6, 1:6] <- G_breed2[1:6, 1:6] %*% G_breed1[1:6, 1:6]
  G_breed4[1:6, 1:6] <- G_breed2[1:6, 1:6] %*% G_breed2[1:6, 1:6]
  G_breed5[1:6, 1:6] <- G_breed4[1:6, 1:6] %*% G_breed1[1:6, 1:6]
  G_breed6[1:6, 1:6] <- G_breed4[1:6, 1:6] %*% G_breed2[1:6, 1:6]
  G_breed8[1:6, 1:6] <- G_breed4[1:6, 1:6] %*% G_breed4[1:6, 1:6]
  
  Gamma_unique[1, 1:6, 1:6] <- G_breed1[1:6, 1:6]
  Gamma_unique[2, 1:6, 1:6] <- G_breed2[1:6, 1:6]
  Gamma_unique[3, 1:6, 1:6] <- G_breed3[1:6, 1:6]
  Gamma_unique[4, 1:6, 1:6] <- G_breed4[1:6, 1:6]
  Gamma_unique[5, 1:6, 1:6] <- G_breed5[1:6, 1:6]
  Gamma_unique[6, 1:6, 1:6] <- G_breed6[1:6, 1:6]
  Gamma_unique[7, 1:6, 1:6] <- G_breed8[1:6, 1:6]
  
  # =========================================================================
  # B. POST-BREEDING TRANSITION MATRIX (Intervals 8 & 9: 32 and 37 days)
  # All living individuals transition to post-breeding
  # =========================================================================
  
  # Deterministic transition to post-breeding
  for (s in 1:4) {
    for (j in 1:5) {
      psi_post[s, j] <- equals(j, 5)
    }
  }
  
  # Individuals already in post-breeding remain there
  for (j in 1:4) {
    psi_post[5, j] <- 0
  }
  psi_post[5, 5] <- 1
  
  # Survival and mortality
  for (s in 1:5) {
    phi_post[s] ~ dunif(0, 1)
    
    for (j in 1:5) {
      G_post1[s, j] <- phi_post[s] * psi_post[s, j]
    }
    
    G_post1[s, 6] <- 1 - phi_post[s]
  }
  
  # Dead individuals remain dead
  for (j in 1:5) {
    G_post1[6, j] <- 0
  }
  G_post1[6, 6] <- 1
  
  # Construct interval matrices
  G_post2[1:6, 1:6]  <- G_post1[1:6, 1:6] %*% G_post1[1:6, 1:6]
  G_post4[1:6, 1:6]  <- G_post2[1:6, 1:6] %*% G_post2[1:6, 1:6]
  G_post5[1:6, 1:6]  <- G_post4[1:6, 1:6] %*% G_post1[1:6, 1:6]
  G_post8[1:6, 1:6]  <- G_post4[1:6, 1:6] %*% G_post4[1:6, 1:6]
  G_post16[1:6, 1:6] <- G_post8[1:6, 1:6] %*% G_post8[1:6, 1:6]
  G_post32[1:6, 1:6] <- G_post16[1:6, 1:6] %*% G_post16[1:6, 1:6]
  G_post37[1:6, 1:6] <- G_post32[1:6, 1:6] %*% G_post5[1:6, 1:6]
  
  # Assign interval-specific matrices
  Gamma_unique[8, 1:6, 1:6] <- G_post32[1:6, 1:6]
  Gamma_unique[9, 1:6, 1:6] <- G_post37[1:6, 1:6]
  
  # =========================================================================
  # C. OVER-WINTER / MIGRATION MATRIX (Interval 10: 231 days)
  # =========================================================================
  for (s in 1:5) {
    phi_winter[s] ~ dunif(0, 1)
    Gamma_unique[10, s, 1] <- phi_winter[s]
    for (j in 2:5) {
      Gamma_unique[10, s, j] <- 0
    }
    Gamma_unique[10, s, 6] <- 1 - phi_winter[s]
  }
  for (j in 1:5) {
    Gamma_unique[10, 6, j] <- 0
  }
  Gamma_unique[10, 6, 6] <- 1
  
  # =========================================================================
  # D. MAP INTERVALS TO OCCASIONS & DEFINE OBSERVATION MATRIX
  # =========================================================================
  for (t in 1:(n.occasions - 1)) {
    gamma_t[1:6, 1:6, t] <- Gamma_unique[int_idx[t], 1:6, 1:6]
  }
  
  for (s in 1:5) {
    p[s] ~ dunif(0, 1)
    omega[s, 1] <- 1 - p[s]
    for (o in 2:6) {
      omega[s, o] <- equals(s + 1, o) * p[s]
    }
  }
  omega[6, 1] <- 1
  for (o in 2:6) {
    omega[6, o] <- 0
  }
  
  # =========================================================================
  # E. LIKELIHOOD (dDHMM)
  # =========================================================================
  for (i in 1:n.ind) {
    y[i, first[i]:n.occasions] ~ dDHMM(
      init = init_state[i, 1:6],
      probObs = omega[1:6, 1:6],
      probTrans = gamma_t[1:6, 1:6, first[i]:(n.occasions - 1)],
      len = n.occasions - first[i] + 1,
      checkRowSums = 0
    )
  }
})

my.constants <- list(
  n.ind = n.ind,
  n.occasions = n.occasions,
  first = first,
  init_state = init_state,
  int_idx = int_idx,
  alpha_breed = alpha_breed,
  alpha_post = alpha_post
)

my.data <- list(y = y_dhmm)

# Initialize daily survival high (e.g., 0.98) so 32-day survival (~0.52) doesn't start near zero
inits <- function() {
  # Match the 1s and NAs to the stochastic vs. deterministic cells of g_breed
  g_breed_init <- matrix(c(
    1,  1, NA, NA, 1,
    NA, 1,  1, NA, 1,
    NA, 1,  1,  1, 1,
    NA, 1, NA,  1, 1
  ), nrow = 4, byrow = TRUE)
  
  list(
    phi_breed   = runif(5, 0.95, 0.995),
    phi_post    = runif(5, 0.95, 0.995),
    phi_winter  = runif(5, 0.30, 0.70),
    p           = runif(5, 0.30, 0.80),
    g_breed     = g_breed_init * runif(20, 0.5, 1.5),
    g_post_stay = runif(4, 0.8, 1.2),
    g_post_move = runif(4, 0.8, 1.2)
  )
}

# parameters to monitor
parameters.to.save <- c(# Breeding season daily survival & stage transitions (1-8 day intervals)
  "phi_breed",
  "psi_breed",
  
  # Post-breeding off-season daily survival & transitions (32 & 37 day intervals)
  "phi_post",
  "psi_post",
  
  # Over-winter / migration total interval survival (231 day interval)
  "phi_winter",
  
  # State-specific resighting probabilities
  "p")

# MCMC details
n.iter <- 20000
n.burnin <- 1000
n.chains <- 2

mcmc.multi.state = nimbleMCMC(code = multistate, 
                              constants = my.constants,
                              data = my.data,              
                              inits = inits,
                              monitors = parameters.to.save,
                              niter = n.iter,
                              nburnin = n.burnin, 
                              nchains = n.chains)

# summarize and visualize the MCMC output with the package MCMCvis
mcmc.ms <- MCMCsummary(object = mcmc.multi.state, round = 4)
mcmc.ms$param <- row.names(mcmc.ms)

# Inspect traceplots
MCMCtrace(mcmc.multi.state)

# Save model results
saveRDS(mcmc.multi.state, paste0(local_data , "/breeding_survival/model_outputs/multi_state_daily_matrix.rds"))
