library(dplyr)
library(ggplot2)
library(tidyr)
library(mvtnorm)
library(hetGP)
library(patchwork)

# ===============================================================
# Coral growth analysis: homoscedastic vs proposed HetGP approach
# ===============================================================


# Data description
# The underlying coral cover time-series data were obtained from
# benthic surveys conducted by the Australian Institute of Marine
# Sciences (AIMS) Long Term Monitoring Program (LTMP) and Marine
# Monitoring Program (MMP) between 1992 and 2020.
#
# In this analysis, synthetic observations are generated at each
# time point using the reported mean coral cover (HC) and standard
# deviation (HC_sd), by drawing multiple observations from a normal
# distribution.
#
# For consistency with the results reported in
# the paper, the exact dataset used in the analysis is provided as
# a saved R object and loaded below.

load(file = "Data/Coral_generated_data.RData")


#data <- read.csv(file_path, stringsAsFactors = FALSE)
## Generate 5 observations
#generated_data <- data %>%
#  rowwise() %>%
#  mutate(
#    synthetic_observations = list(abs(rnorm(5, mean = HC, sd = HC_sd)))  # Ensure positive values
#  ) %>%
#  unnest(cols = synthetic_observations) %>%
#  mutate(
#    observation_id = rep(1:5, length.out = n()),
#    Time = rep(data$T, each = 5)
#  ) %>%
#  dplyr::select(Time, HC, HC_sd, synthetic_observations, observation_id)


# Parameter transforms
logit_transform <- function(x, lower, upper) {
  log((x - lower) / (upper - x))
}

inv_logit_transform <- function(x, lower, upper) {
  lower + (upper - lower) / (1 + exp(-x))
}


# Coral growth model
coral_growth_model <- function(C0, alpha, gamma, K, time_seq) {
  K * (1 + ((K / C0)^gamma - 1) * exp(-alpha * time_seq))^(-1 / gamma)
}


# Gaussian log-likelihood
# sigma may be scalar (homoscedastic) or vector (heteroskedastic)
log_likelihood <- function(y_obs, y_hat, sigma) {
  residual <- y_obs - y_hat
  -0.5 * sum((residual / sigma)^2 + log(2 * pi * sigma^2))
}

# Log-priors
# Homoscedastic model: alpha, gamma, K, sigma
# Proposed model: alpha, gamma, K
log_prior <- function(theta) {
  lp <- theta[1] - 2 * log(exp(theta[1]) + 1) -
    exp(theta[2]) + theta[2] +
    theta[3] - 2 * log(exp(theta[3]) + 1)
  
  if (length(theta) == 4) {
    lp <- lp + theta[4] - 2 * log(exp(theta[4]) + 1)
  }
  
  return(lp)
}


# Shared data objects
time_seq <- unique(generated_data$Time)
C0 <- generated_data$HC[1]
y_obs <- generated_data$synthetic_observations
n_rep <- length(y_obs) / length(time_seq)


# Settings
n_iter <- 10000
burnin <- 2000

bounds <- list(
  alpha = c(0, 1),
  K = c(0, 100),
  sigma = c(0, 20)
)

init <- c(alpha = 0.001, gamma = 0.6, K = 88, sigma = 11.03149)

# Proposal covariance matrices tuned from pilot runs.
proposal_cov <- list(
  homoscedastic = matrix(c(
    0.12631695,  0.153696409, -0.053188620, -0.002263280,
    0.15369641,  0.195447042, -0.063118357, -0.006063989,
    -0.05318862, -0.063118357,  0.055003589,  0.000912757,
    -0.00226328, -0.006063989,  0.000912757,  0.059280705
  ), ncol = 4, byrow = TRUE),
  
  proposed = matrix(c(
    0.11281124,  0.11772395, -0.03156018,
    0.11772395,  0.12397432, -0.03255246,
    -0.03156018, -0.03255246,  0.04124854
  ), ncol = 3, byrow = TRUE)
)

fit_hetgp_noise <- function(time_seq, y_obs) {
  model_forced <- mleHetGP(
    X = matrix(time_seq, ncol = 1),
    Z = matrix(y_obs, ncol = 1),
    settings = list(checkHom = FALSE)
  )
  pred_forced <- predict(model_forced, x = matrix(time_seq, ncol = 1), noise.var = TRUE)
  model_auto <- mleHetGP(
    X = matrix(time_seq, ncol = 1),
    Z = matrix(y_obs, ncol = 1),
    settings = list(checkHom = TRUE)
  )
  pred_auto <- predict(model_auto, x = matrix(time_seq, ncol = 1), noise.var = TRUE)
  list(
    sigma_forced = sqrt(pred_forced$nugs),
    sigma_auto = sqrt(pred_auto$nugs)
  )
}

run_mcmc <- function(n_iter, burnin, init_theta, proposal_cov, bounds,
                     C0, time_seq, y_obs, n_rep, sigma_obs = NULL,
                     include_sigma = FALSE) {
  
  if (include_sigma) {
    samples <- matrix(NA_real_, nrow = n_iter, ncol = 4)
    colnames(samples) <- c("alpha", "gamma", "K", "sigma")
    
    theta_current <- c(
      logit_transform(init_theta["alpha"], bounds$alpha[1], bounds$alpha[2]),
      log(init_theta["gamma"]),
      logit_transform(init_theta["K"], bounds$K[1], bounds$K[2]),
      logit_transform(init_theta["sigma"], bounds$sigma[1], bounds$sigma[2])
    )
  } else {
    samples <- matrix(NA_real_, nrow = n_iter, ncol = 3)
    colnames(samples) <- c("alpha", "gamma", "K")
    
    theta_current <- c(
      logit_transform(init_theta["alpha"], bounds$alpha[1], bounds$alpha[2]),
      log(init_theta["gamma"]),
      logit_transform(init_theta["K"], bounds$K[1], bounds$K[2])
    )
  }
  
  samples[1, ] <- theta_current
  
  make_mean_curve <- function(theta_vec) {
    alpha <- inv_logit_transform(theta_vec[1], bounds$alpha[1], bounds$alpha[2])
    gamma <- exp(theta_vec[2])
    K <- inv_logit_transform(theta_vec[3], bounds$K[1], bounds$K[2])
    rep(coral_growth_model(C0, alpha, gamma, K, time_seq), each = n_rep)
  }
  
  current_sigma <- if (include_sigma) {
    inv_logit_transform(theta_current[4], bounds$sigma[1], bounds$sigma[2])
  } else {
    sigma_obs
  }
  
  y_hat_current <- make_mean_curve(theta_current)
  logpost_current <- log_likelihood(y_obs, y_hat_current, current_sigma) + log_prior(theta_current)
  
  for (i in 2:n_iter) {
    theta_prop <- as.numeric(rmvnorm(1, mean = theta_current, sigma = proposal_cov))
    
    prop_sigma <- if (include_sigma) {
      inv_logit_transform(theta_prop[4], bounds$sigma[1], bounds$sigma[2])
    } else {
      sigma_obs
    }
    
    y_hat_prop <- make_mean_curve(theta_prop)
    logpost_prop <- log_likelihood(y_obs, y_hat_prop, prop_sigma) + log_prior(theta_prop)
    
    if (!is.nan(logpost_prop) && log(runif(1)) < (logpost_prop - logpost_current)) {
      theta_current <- theta_prop
      logpost_current <- logpost_prop
    }
    
    samples[i, ] <- theta_current
  }
  
  samples <- samples[(burnin + 1):n_iter, , drop = FALSE]
  
  if (include_sigma) {
    out <- data.frame(
      alpha = inv_logit_transform(samples[, 1], bounds$alpha[1], bounds$alpha[2]),
      gamma = exp(samples[, 2]),
      K = inv_logit_transform(samples[, 3], bounds$K[1], bounds$K[2]),
      sigma = inv_logit_transform(samples[, 4], bounds$sigma[1], bounds$sigma[2])
    )
  } else {
    out <- data.frame(
      alpha = inv_logit_transform(samples[, 1], bounds$alpha[1], bounds$alpha[2]),
      gamma = exp(samples[, 2]),
      K = inv_logit_transform(samples[, 3], bounds$K[1], bounds$K[2])
    )
  }
  
  list(
    transformed = samples,
    natural = out
  )
}


# Posterior predictive summaries
make_posterior_predictive <- function(samples_df, time_seq, C0, n_rep, sigma_draw) {
  n_post <- nrow(samples_df)
  noisy_samples <- matrix(NA_real_, nrow = length(time_seq) * n_rep, ncol = n_post)
  
  for (i in seq_len(n_post)) {
    mu <- coral_growth_model(C0, samples_df$alpha[i], samples_df$gamma[i], samples_df$K[i], time_seq)
    mu <- rep(mu, each = n_rep)
    noisy_samples[, i] <- mu + rnorm(length(mu), 0, sigma_draw)
  }
  
  data.frame(
    Time = rep(time_seq, each = n_rep),
    Mean = apply(noisy_samples, 1, median),
    Lower = apply(noisy_samples, 1, quantile, 0.025),
    Upper = apply(noisy_samples, 1, quantile, 0.975)
  )
}


# Run models
fit_homo <- run_mcmc(
  n_iter = n_iter,
  burnin = burnin,
  init_theta = init,
  proposal_cov = proposal_cov$homoscedastic,
  bounds = bounds,
  C0 = C0,
  time_seq = time_seq,
  y_obs = y_obs,
  n_rep = n_rep,
  include_sigma = TRUE
)

noise_fit <- fit_hetgp_noise(generated_data$Time, y_obs)

fit_prop <- run_mcmc(
  n_iter = n_iter,
  burnin = burnin,
  init_theta = init[c("alpha", "gamma", "K")],
  proposal_cov = proposal_cov$proposed,
  bounds = bounds,
  C0 = C0,
  time_seq = time_seq,
  y_obs = y_obs,
  n_rep = n_rep,
  sigma_obs = noise_fit$sigma_forced,
  include_sigma = FALSE
)


# Predictive summaries
model_df_homo <- make_posterior_predictive(
  samples_df = fit_homo$natural,
  time_seq = time_seq,
  C0 = C0,
  n_rep = n_rep,
  sigma_draw = mean(fit_homo$natural$sigma)
)

model_df_prop <- make_posterior_predictive(
  samples_df = fit_prop$natural,
  time_seq = time_seq,
  C0 = C0,
  n_rep = n_rep,
  sigma_draw = noise_fit$sigma_forced
)


# Plot 1: predictive intervals
p_homo <- ggplot() +
  geom_ribbon(data = model_df_homo,
              aes(x = Time, ymin = pmax(Lower, 0), ymax = Upper, fill = "Homoscedastic"),
              alpha = 1) +
  geom_point(data = generated_data,
             aes(x = Time, y = synthetic_observations, color = "Observation"),
             size = 1.2) +
  geom_line(data = model_df_homo,
            aes(x = Time, y = Mean, color = "Posterior Mean"),
            linewidth = 1, linetype = "dashed") +
  scale_fill_manual(values = c("Homoscedastic" = "#00bc89ff")) +
  scale_color_manual(values = c("Observation" = "black", "Posterior Mean" = "orange3")) +
  labs(x = "Time (years)", y = "Hard coral cover", color = NULL, fill = NULL) +
  theme_minimal()

p_prop <- ggplot() +
  geom_ribbon(data = model_df_prop,
              aes(x = Time, ymin = pmax(Lower, 0), ymax = Upper, fill = "Our approach"),
              alpha = 1) +
  geom_point(data = generated_data,
             aes(x = Time, y = synthetic_observations, color = "Observation"),
             size = 1.2) +
  geom_line(data = model_df_prop,
            aes(x = Time, y = Mean, color = "Posterior Mean"),
            linewidth = 1, linetype = "dashed") +
  scale_fill_manual(values = c("Our approach" = "#0072b2ff")) +
  scale_color_manual(values = c("Observation" = "black", "Posterior Mean" = "orange3")) +
  labs(x = "Time (years)", y = "Hard coral cover", color = NULL, fill = NULL) +
  theme_minimal()

combined_ribbon <- (p_homo | p_prop) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "top",                 
    legend.direction = "horizontal",         
    legend.title = element_text(size = 12),  
    legend.text = element_text(size = 12),   
    axis.title.x = element_text(size = 12),  
    axis.title.y = element_text(size = 12),  
    axis.text = element_text(size = 12)      
  )

combined_ribbon


# Plot 2: posterior densities
posterior_df <- data.frame(
  alpha_prop = fit_prop$natural$alpha,
  gamma_prop = fit_prop$natural$gamma,
  K_prop = fit_prop$natural$K,
  alpha_homo = fit_homo$natural$alpha,
  gamma_homo = fit_homo$natural$gamma,
  K_homo = fit_homo$natural$K
)

p_alpha <- ggplot() +
  geom_line(data = data.frame(density(fit_prop$natural$alpha)[c("x", "y")]),
            aes(x = x, y = y, color = "Our approach"), linewidth = 1.1) +
  geom_line(data = data.frame(density(fit_homo$natural$alpha)[c("x", "y")]),
            aes(x = x, y = y, color = "Homoscedastic"), linewidth = 1.1) +
  scale_color_manual(values = c("Our approach" = "#0072b2ff", "Homoscedastic" = "#00bc89ff")) +
  labs(x = expression(alpha), y = "Density", color = NULL) +
  theme_minimal()

p_gamma <- ggplot() +
  geom_line(data = data.frame(density(fit_prop$natural$gamma)[c("x", "y")]),
            aes(x = x, y = y, color = "Our approach"), linewidth = 1.1) +
  geom_line(data = data.frame(density(fit_homo$natural$gamma)[c("x", "y")]),
            aes(x = x, y = y, color = "Homoscedastic"), linewidth = 1.1) +
  scale_color_manual(values = c("Our approach" = "#0072b2ff", "Homoscedastic" = "#00bc89ff")) +
  labs(x = expression(gamma), y = "Density", color = NULL) +
  theme_minimal()

p_K <- ggplot() +
  geom_line(data = data.frame(density(fit_prop$natural$K)[c("x", "y")]),
            aes(x = x, y = y, color = "Our approach"), linewidth = 1.1) +
  geom_line(data = data.frame(density(fit_homo$natural$K)[c("x", "y")]),
            aes(x = x, y = y, color = "Homoscedastic"), linewidth = 1.1) +
  scale_color_manual(values = c("Our approach" = "#0072b2ff", "Homoscedastic" = "#00bc89ff")) +
  labs(x = expression(K), y = "Density", color = NULL) +
  theme_minimal()

(p_alpha | p_gamma | p_K) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "top",                
    legend.direction = "horizontal",        
    legend.title = element_text(size = 12), 
    legend.text = element_text(size = 12),  
    axis.title.x = element_text(size = 12), 
    axis.title.y = element_text(size = 12), 
    axis.text = element_text(size = 12)     
  )

# plot 3: bivariate 
alpha_gamma <- ggplot() +
  geom_density_2d(data = posterior_df,
                  aes(x = alpha_prop, y = gamma_prop, color = "Our approach"),
                  linewidth = 1) +
  geom_density_2d(data = posterior_df,
                  aes(x = alpha_homo, y = gamma_homo, color = "Homoscedastic"),
                  linewidth = 1) +
  scale_color_manual(values = c("Our approach" = "#0072b2ff",
                                "Homoscedastic" = "#00bc89ff")) +
  labs(x = expression(alpha), y = expression(gamma), color = NULL) +
  theme_minimal() +
  theme(legend.position = "top")

alpha_K <- ggplot() +
  geom_density_2d(data = posterior_df,
                  aes(x = alpha_prop, y = K_prop, color = "Our approach"),
                  linewidth = 1) +
  geom_density_2d(data = posterior_df,
                  aes(x = alpha_homo, y = K_homo, color = "Homoscedastic"),
                  linewidth = 1) +
  scale_color_manual(values = c("Our approach" = "#0072b2ff",
                                "Homoscedastic" = "#00bc89ff")) +
  labs(x = expression(alpha), y = expression(K), color = NULL) +
  theme_minimal() +
  theme(legend.position = "top")

gamma_K <- ggplot() +
  geom_density_2d(data = posterior_df,
                  aes(x = gamma_prop, y = K_prop, color = "Our approach"),
                  linewidth = 1) +
  geom_density_2d(data = posterior_df,
                  aes(x = gamma_homo, y = K_homo, color = "Homoscedastic"),
                  linewidth = 1) +
  scale_color_manual(values = c("Our approach" = "#0072b2ff",
                                "Homoscedastic" = "#00bc89ff")) +
  labs(x = expression(gamma), y = expression(K), color = NULL) +
  theme_minimal() +
  theme(legend.position = "top")

(alpha_gamma | gamma_K | alpha_K) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12)
  )


# Plot 4: sigma comparison
comparison_df <- data.frame(
  Time = generated_data$Time,
  HetGP = noise_fit$sigma_forced,
  HetGP_auto = noise_fit$sigma_auto,
  True_Noise = generated_data$HC_sd,
  Homoscedastic = mean(fit_homo$natural$sigma)
)

ggplot(comparison_df) +
  geom_line(aes(x = Time, y = HetGP, color = "HetGP"), linewidth = 1.2) +
  geom_line(aes(x = Time, y = HetGP_auto, color = "Automatic selection"), linewidth = 1.2, linetype = "dashed") +
  geom_point(aes(x = Time, y = True_Noise, color = "True Noise"), size = 1.5) +
  geom_line(aes(x = Time, y = Homoscedastic, color = "Homoscedastic"), linewidth = 1.2) +
  scale_color_manual(values = c(
    "HetGP" = "#0072b2ff",
    "Automatic selection" = "darkblue",
    "True Noise" = "#bf0000ff",
    "Homoscedastic" = "#00bc89ff"
  )) +
  labs(x = "Time", y = expression(sigma(t)), color = NULL) +
  theme_minimal() +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12)
  )

