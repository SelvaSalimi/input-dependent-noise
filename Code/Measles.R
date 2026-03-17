library(dplyr)
library(ggplot2)
library(mvtnorm)
library(hetGP)
library(patchwork)
library(tidyr)

# ============================================================
# Measles analysis:
# Homoscedastic model vs proposed HetGP approach
# ============================================================


# Load data
filepath <- "Data/Measles_data.csv" 
measles_data <- read.csv(filepath, stringsAsFactors = FALSE)

times <- seq(0, 52, by = 1)
I_obs <- measles_data$Case[36:88]


# Model functions
ODE_solution <- function(theta, times) {
  beta <- theta[1]
  S0   <- theta[2]
  I0   <- theta[3]
  delta <- 7 / 5
  
  dt <- diff(times)[1]
  
  S_vals <- numeric(length(times))
  I_vals <- numeric(length(times))
  integral_I <- numeric(length(times))
  
  S_vals[1] <- S0
  I_vals[1] <- I0
  
  for (i in 2:length(times)) {
    integral_I[i] <- integral_I[i - 1] + beta * I_vals[i - 1] * dt
    S_vals[i] <- S0 * exp(-integral_I[i])
    I_vals[i] <- I_vals[i - 1] + (beta * S_vals[i] - delta) * I_vals[i - 1] * dt
  }
  
  list(S = S_vals, I = I_vals)
}

log_prior <- function(theta) {
  mu <- rep(0, length(theta))
  sigma <- rep(1, length(theta))
  sum(-0.5 * ((theta - mu)^2) / sigma^2)
}

log_likelihood <- function(theta_log, data, times, sigma_obs, include_sigma = FALSE) {
  if (include_sigma) {
    theta_nat <- exp(theta_log[1:3])
    sigma_val <- exp(theta_log[4])
  } else {
    theta_nat <- exp(theta_log)
    sigma_val <- sigma_obs
  }
  
  model_output <- ODE_solution(theta_nat, times)
  I_pred <- model_output$I
  
  residual <- data - I_pred
  -0.5 * sum((residual / sigma_val)^2 + log(2 * pi * sigma_val^2))
}

run_mcmc <- function(n_iter, burnin, init_theta, proposal_cov, data, times,
                     sigma_obs = NULL, include_sigma = FALSE) {
  
  n_par <- length(init_theta)
  samples <- matrix(NA_real_, nrow = n_iter, ncol = n_par)
  
  if (include_sigma) {
    colnames(samples) <- c("log_beta", "log_S0", "log_I0", "log_sigma")
  } else {
    colnames(samples) <- c("log_beta", "log_S0", "log_I0")
  }
  
  theta_current <- log(init_theta)
  samples[1, ] <- theta_current
  
  logpost_current <- log_likelihood(
    theta_log = theta_current,
    data = data,
    times = times,
    sigma_obs = sigma_obs,
    include_sigma = include_sigma
  ) + log_prior(theta_current)
  
  for (i in 2:n_iter) {
    theta_prop <- as.numeric(rmvnorm(1, mean = theta_current, sigma = proposal_cov))
    
    logpost_prop <- log_likelihood(
      theta_log = theta_prop,
      data = data,
      times = times,
      sigma_obs = sigma_obs,
      include_sigma = include_sigma
    ) + log_prior(theta_prop)
    
    if (!is.nan(logpost_prop) && !is.na(logpost_prop) &&
        log(runif(1)) < (logpost_prop - logpost_current)) {
      theta_current <- theta_prop
      logpost_current <- logpost_prop
    }
    
    samples[i, ] <- theta_current
  }
  
  samples <- samples[(burnin + 1):n_iter, , drop = FALSE]
  
  if (include_sigma) {
    out <- data.frame(
      beta = exp(samples[, 1]),
      S0   = exp(samples[, 2]),
      I0   = exp(samples[, 3]),
      sigma = exp(samples[, 4])
    )
  } else {
    out <- data.frame(
      beta = exp(samples[, 1]),
      S0   = exp(samples[, 2]),
      I0   = exp(samples[, 3])
    )
  }
  
  list(
    transformed = samples,
    natural = out
  )
}

fit_hetgp_noise <- function(times, y_obs) {
  model_forced <- mleHetGP(
    X = matrix(times, ncol = 1),
    Z = matrix(y_obs, ncol = 1),
    settings = list(checkHom = FALSE)
  )
  
  pred_forced <- predict(model_forced, x = matrix(times, ncol = 1), noise.var = TRUE)
  
  model_auto <- mleHetGP(
    X = matrix(times, ncol = 1),
    Z = matrix(y_obs, ncol = 1),
    settings = list(checkHom = TRUE)
  )
  
  pred_auto <- predict(model_auto, x = matrix(times, ncol = 1), noise.var = TRUE)
  
  list(
    sigma_forced = sqrt(pred_forced$nugs),
    sigma_auto = sqrt(pred_auto$nugs)
  )
}

make_posterior_predictive <- function(samples_df, times, sigma_draw) {
  n_post <- nrow(samples_df)
  pred_mat <- matrix(NA_real_, nrow = length(times), ncol = n_post)
  
  for (i in seq_len(n_post)) {
    out <- ODE_solution(c(samples_df$beta[i], samples_df$S0[i], samples_df$I0[i]), times)
    pred_mat[, i] <- out$I + rnorm(length(times), 0, sigma_draw)
  }
  
  data.frame(
    Time = times,
    Mean = apply(pred_mat, 1, median),
    Lower = apply(pred_mat, 1, quantile, 0.025),
    Upper = apply(pred_mat, 1, quantile, 0.975)
  )
}


# Settings
n_iter <- 10000
burnin <- 2000

init_homo <- c(beta = 3.86e-7, S0 = 3.96e6, I0 = 2595, sigma = 10)
init_prop <- c(beta = 3.86e-7, S0 = 3.96e6, I0 = 2595)

proposal_cov_homo <- matrix(c(
  0.004605712, -0.004288640, -0.008114898,  0.003539695,
  -0.004288640,  0.003996001,  0.007516496, -0.003286271,
  -0.008114898,  0.007516496,  0.016608604, -0.006723815,
  0.003539695, -0.003286271, -0.006723815,  0.011893869
), ncol = 4, byrow = TRUE)

proposal_cov_prop <- matrix(c(
  0.0001134555, -0.0001087450, -0.0001488400,
  -0.0001087450,  0.0001051111,  0.0001335108,
  -0.0001488400,  0.0001335108,  0.0004143467
), ncol = 3, byrow = TRUE)



# Fit models
fit_homo <- run_mcmc(
  n_iter = n_iter,
  burnin = burnin,
  init_theta = init_homo,
  proposal_cov = proposal_cov_homo,
  data = I_obs,
  times = times,
  include_sigma = TRUE
)

noise_fit <- fit_hetgp_noise(times, I_obs)

fit_prop <- run_mcmc(
  n_iter = n_iter,
  burnin = burnin,
  init_theta = init_prop,
  proposal_cov = proposal_cov_prop,
  data = I_obs,
  times = times,
  sigma_obs = noise_fit$sigma_forced,
  include_sigma = FALSE
)


# Predictive summaries
model_df_homo <- make_posterior_predictive(
  samples_df = fit_homo$natural,
  times = times,
  sigma_draw = mean(fit_homo$natural$sigma)
)

model_df_prop <- make_posterior_predictive(
  samples_df = fit_prop$natural,
  times = times,
  sigma_draw = noise_fit$sigma_forced
)

obs_df <- data.frame(time = times, I_obs = I_obs)

posterior_mean_homo <- data.frame(
  time = times,
  mean = apply(sapply(seq_len(nrow(fit_homo$natural)), function(i)
    ODE_solution(c(fit_homo$natural$beta[i], fit_homo$natural$S0[i], fit_homo$natural$I0[i]), times)$I), 1, median)
)

posterior_mean_prop <- data.frame(
  time = times,
  mean = apply(sapply(seq_len(nrow(fit_prop$natural)), function(i)
    ODE_solution(c(fit_prop$natural$beta[i], fit_prop$natural$S0[i], fit_prop$natural$I0[i]), times)$I), 1, median)
)


# Plot 1: predictive intervals
homo_ribbon <- ggplot() +
  geom_ribbon(data = model_df_homo,
              aes(x = Time, ymin = Lower, ymax = Upper, fill = "Homoscedastic"),
              alpha = 1) +
  geom_point(data = obs_df, aes(x = time, y = I_obs, color = "Observation"), size = 1.2) +
  geom_line(data = posterior_mean_homo, aes(x = time, y = mean, color = "Posterior mean"),
            linewidth = 1, linetype = "dashed") +
  scale_fill_manual(values = c("Homoscedastic" = "#00bc89ff")) +
  scale_color_manual(values = c("Observation" = "black", "Posterior mean" = "orange3")) +
  labs(x = "Time (week)", y = "Infected cases", color = NULL, fill = NULL) +
  theme_minimal()

prop_ribbon <- ggplot() +
  geom_ribbon(data = model_df_prop,
              aes(x = Time, ymin = Lower, ymax = Upper, fill = "Our approach"),
              alpha = 1) +
  geom_point(data = obs_df, aes(x = time, y = I_obs, color = "Observation"), size = 1.2) +
  geom_line(data = posterior_mean_prop, aes(x = time, y = mean, color = "Posterior mean"),
            linewidth = 1, linetype = "dashed") +
  scale_fill_manual(values = c("Our approach" = "#0072b2ff")) +
  scale_color_manual(values = c("Observation" = "black", "Posterior mean" = "orange3")) +
  labs(x = "Time (week)", y = "Infected cases", color = NULL, fill = NULL) +
  theme_minimal()

(homo_ribbon | prop_ribbon) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7)
  )


# Plot 2: posterior densities
p_beta <- ggplot() +
  geom_line(data = data.frame(density(fit_prop$natural$beta)[c("x", "y")]),
            aes(x = x, y = y, color = "Our approach"), linewidth = 1.1) +
  geom_line(data = data.frame(density(fit_homo$natural$beta)[c("x", "y")]),
            aes(x = x, y = y, color = "Homoscedastic"), linewidth = 1.1) +
  scale_color_manual(values = c("Our approach" = "#0072b2ff", "Homoscedastic" = "#00bc89ff")) +
  labs(x = expression(beta), y = "Density", color = NULL) +
  theme_minimal()

p_S0 <- ggplot() +
  geom_line(data = data.frame(density(fit_prop$natural$S0)[c("x", "y")]),
            aes(x = x, y = y, color = "Our approach"), linewidth = 1.1) +
  geom_line(data = data.frame(density(fit_homo$natural$S0)[c("x", "y")]),
            aes(x = x, y = y, color = "Homoscedastic"), linewidth = 1.1) +
  scale_color_manual(values = c("Our approach" = "#0072b2ff", "Homoscedastic" = "#00bc89ff")) +
  labs(x = expression(S[0]), y = "Density", color = NULL) +
  theme_minimal()

p_I0 <- ggplot() +
  geom_line(data = data.frame(density(fit_prop$natural$I0)[c("x", "y")]),
            aes(x = x, y = y, color = "Our approach"), linewidth = 1.1) +
  geom_line(data = data.frame(density(fit_homo$natural$I0)[c("x", "y")]),
            aes(x = x, y = y, color = "Homoscedastic"), linewidth = 1.1) +
  scale_color_manual(values = c("Our approach" = "#0072b2ff", "Homoscedastic" = "#00bc89ff")) +
  labs(x = expression(I[0]), y = "Density", color = NULL) +
  theme_minimal()

(p_beta | p_S0 | p_I0) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7)
  )


# Plot 3: sigma comparison
comparison_df <- data.frame(
  Time = times,
  HetGP = noise_fit$sigma_forced,
  HetGP_auto = noise_fit$sigma_auto,
  Homoscedastic = mean(fit_homo$natural$sigma)
)

ggplot(comparison_df) +
  geom_line(aes(x = Time, y = HetGP, color = "HetGP"), linewidth = 1.2) +
  geom_line(aes(x = Time, y = HetGP_auto, color = "Automatic selection"),
            linewidth = 1.2, linetype = "dashed") +
  geom_line(aes(x = Time, y = Homoscedastic, color = "Homoscedastic"),
            linewidth = 1.2) +
  scale_color_manual(values = c(
    "HetGP" = "#0072b2ff",
    "Automatic selection" = "darkblue",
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



# R0
delta <- 7 / 5

R0_prop <- (fit_prop$natural$beta * (fit_prop$natural$S0 + fit_prop$natural$I0)) / delta
R0_homo <- (fit_homo$natural$beta * (fit_homo$natural$S0 + fit_homo$natural$I0)) / delta

dfR0 <- rbind(
  data.frame(Value = density(R0_prop)$x, Density = density(R0_prop)$y, Model = "Our approach"),
  data.frame(Value = density(R0_homo)$x, Density = density(R0_homo)$y, Model = "Homoscedastic")
)

ggplot(dfR0, aes(x = Value, y = Density, color = Model)) +
  geom_line(linewidth = 1.5) +
  scale_color_manual(values = c("Our approach" = "#0072b2ff",
                                "Homoscedastic" = "#00bc89ff")) +
  labs(x = expression(R[0]), y = "Density", color = NULL) +
  theme_minimal() +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title = element_text(size = 12),
    legend.text = element_text(size = 12),
    axis.title = element_text(size = 12),
    axis.text = element_text(size = 12)
  )