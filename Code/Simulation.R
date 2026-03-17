# Simulation study for logistic growth under heteroskedastic observation noise.
# We compare three inference strategies:
# 1) benchmark inference using the true noise standard deviation,
# 2) a homoscedastic Gaussian noise model with unknown constant sigma,
# 3) the proposed approach using sigma(t) estimated by HetGP.

library(mvtnorm)
library(hetGP)
library(ggplot2)
library(dplyr)
library(tidyr)
library(kernlab)
library(parallel)
library(patchwork)

# Analytical closed-form solution of the logistic growth model 
logistic_analytical <- function(t, r, K, C0) {
  K * C0 * exp(r * t) / (K + C0 * (exp(r * t) - 1))
}

# Map unconstrained MCMC parameters to bounded parameters.
# This ensures that r, K, and sigma remain within the pre-specified ranges.
inv_logit <- function(x, lower, upper) {
  lower + (upper - lower) * exp(x) / (1 + exp(x))
}

# Transform bounded parameters to the unconstrained scale.
logit_transform <- function(x, lower, upper) {
  log((x - lower) / (upper - x))
}

# Log-prior
log_prior <- function(theta) {
  sum(theta - 2 * log(exp(theta) + 1))
}
# Gaussian log-likelihood for the logistic growth model.
# The argument sigma_obs can be either:
# - the true heteroskedastic noise standard deviation,
# - an estimated heteroskedastic standard deviation from HetGP, or
# - a constant sigma in the homoscedastic model
log_likelihood <- function(theta_trans, C0, t_obs, C_obs, sigma_obs, lower, upper) {
  theta <- inv_logit(theta_trans, lower, upper)
  r <- theta[1]; K <- theta[2]; 
  C_pred <- logistic_analytical(t_obs, r, K, C0)
  sum(dnorm(C_obs, mean = C_pred, sd = sigma_obs, log = TRUE))
}

# Random-walk Metropolis sampler for the benchmark model in which
# the true heteroskedastic noise standard deviation is assumed known.
# Posterior samples are returned on the natural parameter scale after burn-in removal.
run_mcmc_true <- function(t_obs, C_obs, sigma_obs, iter, init_theta, lower, upper, C0, burnin) {
  theta_init <- logit_transform(init_theta, lower, upper)
  samples <- matrix(0, nrow = iter, ncol = 2)
  samples[1, ] <- theta_init
  
  logpost_curr <- log_likelihood(theta_init, C0, t_obs, C_obs, sigma_obs, lower, upper) + log_prior(theta_init)
  cov_proposal <-  matrix(c(0.001701409, -0.004683451,
                            -0.004683451,  0.039384601), ncol = 2)
  
  for (i in 2:iter) {
    proposal <- rmvnorm(1, samples[i-1, ], cov_proposal)
    logpost_prop <- log_likelihood(proposal, C0, t_obs, C_obs, sigma_obs, lower, upper) + log_prior(proposal)
    acc_ratio <- exp(logpost_prop - logpost_curr)
    
    if (runif(1) < acc_ratio) {
      samples[i, ] <- proposal
      logpost_curr <- logpost_prop
    } else {
      samples[i, ] <- samples[i-1, ]
    }
  }
  
  inv_samples <- t(apply(samples, 1, function(x) inv_logit(x, lower, upper)))
  colnames(inv_samples) <- c("r", "K")
  if (burnin >= nrow(inv_samples)) {
    stop("burn-in must be smaller than the number of MCMC iterations")
  }
  inv_samples <- inv_samples[(burnin + 1):nrow(inv_samples), , drop = FALSE]
  return(inv_samples)
}

# Random-walk Metropolis sampler for the homoscedastic model.
# Here sigma is treated as an unknown constant parameter and estimated jointly
# with the logistic growth parameters r and K.
run_mcmc_homoscedastic <- function(t_obs, C_obs, iter, init_theta, lower, upper, C0, burnin) {
  theta_init <- logit_transform(init_theta, lower, upper)
  samples <- matrix(0, nrow = iter, ncol = length(init_theta))
  samples[1, ] <- theta_init
  
  logpost_curr <- log_likelihood(theta_init, C0, t_obs, C_obs,inv_logit(theta_init[3],lower[3],upper[3])  ,lower, upper) + log_prior(theta_init)
  
  cov_proposal <- matrix(c( 0.0014246302, -0.0031418435, -0.0001075877,
                            -0.0031418435,  0.0210258240,  0.0001173144,
                            -0.0001075877,  0.0001173144,  0.0233155031), ncol = 3)
  cov_proposal <- (cov_proposal + t(cov_proposal)) / 2
  
  for (i in 2:iter) {
    proposal <- rmvnorm(1, samples[i-1, ], cov_proposal)
    logpost_prop <- log_likelihood(proposal, C0, t_obs, C_obs,inv_logit(proposal[3],lower[3],upper[3]) ,lower, upper) + log_prior(proposal)
    acc_ratio <- exp(logpost_prop - logpost_curr)
    
    if (runif(1) < acc_ratio) {
      samples[i, ] <- proposal
      logpost_curr <- logpost_prop
    } else {
      samples[i, ] <- samples[i-1, ]
    }
  }
  
  inv_samples <- t(apply(samples, 1, function(x) inv_logit(x, lower, upper)))
  colnames(inv_samples) <- c("r", "K", "sigma")
  if (burnin >= nrow(inv_samples)) {
    stop("burn-in must be smaller than the number of MCMC iterations")
  }
  inv_samples <- inv_samples[(burnin + 1):nrow(inv_samples), , drop = FALSE]
  return(inv_samples)
}

# Random-walk Metropolis sampler for the proposed approach.
# The observation noise standard deviation is first estimated using HetGP 
# and then treated as fixed at each time point within the likelihood.
run_mcmc_proposed <-  function(t_obs, C_obs, sigma_obs, iter, init_theta, lower, upper, C0 , burnin) {
  theta_init <- logit_transform(init_theta, lower, upper)
  samples <- matrix(0, nrow = iter, ncol = 2)
  samples[1, ] <- theta_init
  
  logpost_curr <- log_likelihood(theta_init, C0, t_obs, C_obs, sigma_obs, lower, upper) + log_prior(theta_init)
  cov_proposal <-  matrix(c(0.001206682, -0.003384063,
                            -0.003384063,  0.030638806), ncol = 2)
  
  for (i in 2:iter) {
    proposal <- rmvnorm(1, samples[i-1, ], cov_proposal)
    logpost_prop <- log_likelihood(proposal, C0, t_obs, C_obs, sigma_obs, lower, upper) + log_prior(proposal)
    acc_ratio <- exp(logpost_prop - logpost_curr)
    
    if (runif(1) < acc_ratio) {
      samples[i, ] <- proposal
      logpost_curr <- logpost_prop
    } else {
      samples[i, ] <- samples[i-1, ]
    }
  }
  
  inv_samples <- t(apply(samples, 1, function(x) inv_logit(x, lower, upper)))
  colnames(inv_samples) <- c("r", "K")
  if (burnin >= nrow(inv_samples)) {
    stop("burn-in must be smaller than the number of MCMC iterations")
  }
  inv_samples <- inv_samples[(burnin + 1):nrow(inv_samples), , drop = FALSE]
  return(inv_samples)
}

# Generate synthetic observations from the logistic growth model with
# heteroskedastic Gaussian noise. The standard deviation increases with time as
# sigma(t) = 2.3 * sqrt(t / 100), matching the simulation design in the paper.
generate_data <- function(t_obs, r, K, C0) {
  C_true <- logistic_analytical(t_obs, r, K, C0)
  sigma_obs_true <- 2.3 * sqrt(t_obs / 100)
  C_obs <- C_true + rnorm(length(t_obs), 0, sigma_obs_true)
  list(C_true=C_true, C_obs = C_obs, sigma_obs_true = sigma_obs_true)
}

# Setup
true_theta <- c(r = 0.0025, K = 80 , sigma = 2.3)
init_theta <- c(r = 0.006, K = 70 , sigma = 1.2)
C0 <- 0.7
lower <- c(0.001, 10,1)
upper <- c(1, 100,50)

t_grid <- seq(0, 4000, length.out = 1000)
t_obs_10  <- seq(400, 4000, by = 400)
t_obs_20  <- seq(200, 4000, by = 200)
t_obs_50  <- seq(80, 4000, by = 80)
t_obs_100  <- seq(40, 4000, by = 40)
t_obs_500 <- seq(8, 4000, by = 8)
t_obs_1000 <- seq(4, 4000, by = 4)

obs_designs <- list(t_obs_10, t_obs_20, t_obs_50, t_obs_100, t_obs_500,t_obs_1000)
n_designs <- c(10, 20, 50, 100, 500, 1000)

set.seed(123)
n_sims_total <- 150
datasets <- vector("list", n_sims_total)

# Create simulated datasets across multiple observation designs.
# Each design corresponds to a different number of observation times n.
# We generate 25 datasets per design, for a total of 150 datasets.
for (i in 1:n_sims_total) {
  design_idx <- ceiling(i / 25)
  t_obs <- obs_designs[[design_idx]]
  data_i <- generate_data(t_obs, true_theta["r"], true_theta["K"], C0)
  
  datasets[[i]] <- list(t_obs = t_obs,
                        C_obs = data_i$C_obs,
                        sigma_obs_true = data_i$sigma_obs_true,
                        group = n_designs[design_idx])
  
  cat("Generated dataset", i, "\n")
}

true_curve <- data.frame(
  Time = t_obs,
  True = logistic_analytical(t_obs, true_theta["r"], true_theta["K"], C0)
)

# For each simulated dataset:
# 1) estimate the heteroskedastic noise using HetGP,
# 2) fit the benchmark, homoscedastic, and proposed models,
# 3) store posterior samples for later comparison.
n_iter <- 10000
burnin <- 2000
all_results <- vector("list", n_sims_total)

for (i in 1:n_sims_total) {
  dat <- datasets[[i]]
  t_obs <- dat$t_obs
  C_obs <- dat$C_obs
  sigma_obs_true <- dat$sigma_obs_true
  
  # We force a heteroskedastic fit for the proposed method (checkHom = FALSE).
  het_model <- mleHetGP(X = matrix(t_obs), Z = matrix(C_obs) , settings = list(checkHom = FALSE))
  pred_gp <- predict(het_model, x = matrix(t_obs),  noise.var = TRUE)
  sigma_obs_gp <- sqrt(pred_gp$nugs)
  
  # Also fit the automatic HetGP version for comparison only.
  het_model_auto <- mleHetGP(X = matrix(t_obs), Z = matrix(C_obs) , settings = list(checkHom = TRUE))
  pred_gp_auto <- predict(het_model_auto, x = matrix(t_obs),  noise.var = TRUE)
  sigma_obs_gp_auto <- sqrt(pred_gp_auto$nugs)

  # Run MCMC chains
  samples_true <- run_mcmc_true(t_obs, C_obs, sigma_obs_true, n_iter, init_theta[1:2], lower[1:2], upper[1:2], C0, burnin)
  samples_homoscedastic <- run_mcmc_homoscedastic(t_obs, C_obs, n_iter, init_theta, lower, upper, C0, burnin)
  samples_proposed   <- run_mcmc_proposed(t_obs, C_obs, sigma_obs_gp, n_iter, init_theta[1:2], lower[1:2], upper[1:2], C0, burnin)

  all_results[[i]] <- list(
    samples_true = samples_true,
    samples_homoscedastic = samples_homoscedastic,
    samples_proposed   = samples_proposed,
    group = dat$group
  )
  
  cat("Finished simulation", i, "\n")
}

##########################MMD########################################
# Compare each fitted posterior to the benchmark posterior using
# maximum mean discrepancy (MMD) based on the posterior samples of (r, K).

# Start cluster
cl <- makeCluster(6)
clusterEvalQ(cl, library(kernlab))

# MMD function
compute_mmd <- function(x, y) {
  x <- as.matrix(x)
  y <- as.matrix(y)
  
  if (ncol(x) < 1 || ncol(y) < 1) stop("Input must have at least one column")
  
  kernel <- rbfdot(sigma = 0.5)
  K_xx <- kernelMatrix(kernel, x)
  K_yy <- kernelMatrix(kernel, y)
  K_xy <- kernelMatrix(kernel, x, y)
  mmd2 <- mean(K_xx) + mean(K_yy) - 2 * mean(K_xy)
  sqrt(mmd2)
}
clusterExport(cl, "compute_mmd")



# Compute MMD in parallel
mmd_results <- parLapply(cl, all_results, function(res) {
  mmd_homoscedastic <- compute_mmd(res$samples_true[,c(1,2)], res$samples_homoscedastic[,c(1,2)])
  mmd_proposed <- compute_mmd(res$samples_true[,c(1,2)], res$samples_proposed)
  
  data.frame(group = res$group,
             mmd_homoscedastic = mmd_homoscedastic,
             mmd_proposed = mmd_proposed)
})

stopCluster(cl)

# Combine results
mmd_df <- do.call(rbind, mmd_results)

# Pivot to long format
mmd_long <- mmd_df %>%
  pivot_longer(cols = c(mmd_proposed, mmd_homoscedastic),
               names_to = "Scenarios",
               values_to = "MMD") %>%
  mutate(Scenarios = recode(Scenarios,
                            mmd_proposed = "Our approach vs True", 
                            mmd_homoscedastic = "Homoskedastic vs True"))

# Boxplot
windows()
ggplot(mmd_long, aes(x = factor(group), y = MMD, fill = Scenarios)) +
  geom_boxplot(
    linewidth = 1.2,    
    outlier.size = 1, 
    outlier.stroke = 1.2 
  ) +
  labs(       x = "Number of Observations (n)",
              y = "MMD") +
  scale_fill_manual(values = c( "#00bc89ff", "#0072b2ff")) +
  guides(
    fill = guide_legend(override.aes = list(linetype = 0))
  ) +
  theme_minimal () +
  theme(
    legend.position = "top",              
    legend.direction = "horizontal",      
    legend.title = element_text(size = 20),   
    legend.text = element_text(size = 20),    
    axis.title.x = element_text(size = 20),   
    axis.title.y = element_text(size = 20),   
    axis.text = element_text(size = 20)       
  )

#################################sigma comparison#################
# Visual comparison of the true noise curve, the HetGP-estimated noise curve,
# the automatic HetGP estimate, and the posterior mean constant sigma from
# the homoscedastic model for a selected dataset.
df_sigma <- data.frame(
  time = datasets[[150]]$t_obs,
  sigma_gp = sigma_obs_gp,
  sigma_gp_auto = sigma_obs_gp_auto,
  sigma_true = 2.3 * sqrt(datasets[[150]]$t_obs / 100),
  sigma_homo = mean(samples_homoscedastic[,3])
)

windows()
ggplot() +
  geom_line(data = df_sigma, aes(x = time, y = sigma_gp, color = "Forced HetGP"), size = 1.2) +
  geom_line(data = df_sigma, aes(x = time, y = sigma_gp_auto, color = "Auto"), size = 1.2, linetype ="dashed") +
  geom_line(data = df_sigma, aes(x = time, y = sigma_true, color = "True Noise"), size = 1.2) +
  geom_line(data = df_sigma, aes(x = time, y = sigma_homo, color = "Homoscedastic"), size = 1.2) +
  scale_color_manual(values = c( "Forced HetGP" = "#0072b2ff","True Noise" = "#bf0000ff", "Homoscedastic"="#00bc89ff","Auto"="darkblue" )) +
  labs(
    title = expression("Comparison of Sigma"),
    x = "Time",
    y = expression(sigma(t)),
    color = NULL,
    fill = NULL
  ) +
  theme_minimal () +
  theme(
    legend.position = "top",              
    legend.direction = "horizontal",      
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 8), 
    axis.title.x = element_text(size = 8),
    axis.title.y = element_text(size = 8),
    axis.text = element_text(size = 7)    
  )
