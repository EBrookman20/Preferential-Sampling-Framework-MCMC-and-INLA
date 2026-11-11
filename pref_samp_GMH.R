##-------------------------------- Info ----------------------------------------
## Emma Glackin
## Preferential Sampling Workflow - Adaptive Element-wise GMH
## 10/27/2026
## R-version: 4.5.3

##-------------------------------- Constants -----------------------------------
cat("Functions run in Julia:\n")

latexname <- c("$\\gamma_0$", "$\\gamma_1$", "$\\gamma_2$", "$\\alpha_{0,0}$",
               "$\\alpha_{0,1}$", "$\\alpha_1$", "$\\alpha_2$", "$\\alpha_{rep}$",
               "$\\alpha_{ret}$", "$p_0$", "$p_1$", "$p_2$", "$p_R$", "$p_a$",
               "$\\sigma_0^2$", "$\\sigma_1^2$", "$\\sigma_2^2$", "$\\sigma_R^2$",
               "$\\sigma_a^2$", "$\\sigma_\\epsilon^2$", "$d$", "$\\beta_0(s)$",
               "$\\beta_1(s)$", "$\\beta_2(s)$", "$\\beta_0^*(s)$", "$\\beta_1^*(s)$")

# spatial grid, roughly 22km x 22km cells
pred_points <- st_make_grid(rect_poly,
                            cellsize = c(0.2, 0.2),
                            what = "centers") %>%
  st_sf()

##-------------------------------- Functions -----------------------------------
neighborhood <- function(column_index, num_sites, dist_mat, I, c, R) {
  # Extract the column being processed
  col_k <- I[, column_index]
  
  for (j in 2:nrow(I)) {  # Start from row 2
    
    # Select indices of the other sites (not the current site)
    idx <- seq_len(num_sites) != column_index
    
    # Calculate number of other sites within radius
    sum_val <- sum(R[j - 1, idx] * (as.numeric(dist_mat[idx, column_index]) < c))
    
    # indicator of site in radius at previous time point
    col_k[j] <- as.integer(sum_val > 0)
  }
  
  # Return the updated column (site)
  return(col_k)
}

Matern_covar <- function(sigma_2, p, D, nu = 1){
  # D must be a square distance matrix
  if (!is.matrix(D) || nrow(D) != ncol(D)) {
    stop("D must be a square distance matrix.")
  }
  if (any(as.numeric(D) < 0)) stop("Distances must be nonnegative.")
  
  # Drop units if present 
  if (inherits(D, "units")) { 
    D <- units::drop_units(D) 
  }
  
  # initialize return matrix
  n <- nrow(D)
  block_list <- vector("list", length(sigma_2))
  
  for (i in seq_along(sigma_2)) {
    
    A <- sqrt(8*nu) * D / p[i] 
    
    # prefactor
    pref <- sigma_2[i] * (2^(1 - nu)) / gamma(nu)
    
    # vectorized Matern
    cov_mat <- pref * (A^nu) * besselK(A, nu)
    
    # handle diagonal (A = 0 → besselK undefined)
    diag(cov_mat) <- sigma_2[i]
    
    cov_mat[is.na(cov_mat)] <- 0
    cov_mat[is.infinite(cov_mat)] <- sigma_2[i]
    
    # symmetric
    cov_mat <- (cov_mat + t(cov_mat)) / 2
    
    # nugget
    diag(cov_mat) <- diag(cov_mat) + 1e-6
    
    block_list[[i]] <- cov_mat
  }
  return(bdiag(block_list))
}

AR1_covar <- function(p_a, n){
  
  matrix <- outer(1:n, 1:n, function(i, j) p_a^abs(i - j))/(1-p_a^2)
  
  return(matrix)
}

logit <- function(x){
  return(log(x/(1-x)))
}

joint_spatial_sample <- function(k, proposal_cov_mat, iteration, current_p, current_sigma_2, 
                                 Beta, accept_joint, eta, num_sites, dist_mat, target = 0.4) {
  
  sigma_0 <- 3
  p_0 <- eta/5
  alpha <- 0.05
  lambda_1 <- -(p_0/sqrt(8))*log(alpha)
  
  cov_mat <- as.matrix(proposal_cov_mat[[k]])
  
  current_kappa <- sqrt(8)/current_p[k]
  current_tau <- sqrt(current_sigma_2[k])*current_kappa*sqrt(gamma(2)*4*pi/gamma(1))
  current_lambda_2 <- -(1/current_kappa)*sqrt(gamma(1)/(gamma(2)*4*pi))*log(alpha)/sigma_0
  current_vals <- c(current_kappa, current_tau)
  
  proposal_vals <- exp(log(current_vals) + mvrnorm(1, mu = c(0, 0), cov_mat))
  
  proposal_kappa <- proposal_vals[1]
  proposal_tau <- proposal_vals[2]
  proposal_lambda_2 <- -(1/proposal_kappa)*sqrt(gamma(1)/(gamma(2)*4*pi))*log(alpha)/sigma_0
  
  proposal_p <- sqrt(8) / proposal_kappa
  proposal_sigma_2 <- (proposal_tau / (proposal_kappa * sqrt(gamma(2) * 4 * pi / gamma(1))))^2
  
  if (proposal_kappa <= 0 || proposal_tau <= 0 || proposal_p > eta*1.5 ||
      is.infinite(proposal_p) || is.infinite(proposal_sigma_2)) {
    acc_ratio <- 0
  } else {
    
    loglik_cur <- tryCatch({
      Sigma_beta_cur <- Matern_covar(current_sigma_2[k], current_p[k], dist_mat)
      
      withCallingHandlers({
        L_cur <- chol(Sigma_beta_cur)
      }, warning = function(w) {
        if (grepl("not positive definite", w$message, ignore.case = TRUE)) {
          stop("Escalating CHOLMOD warning to explicit error.")
        }
      })
      
      log_det_cur <- 2 * sum(log(diag(L_cur)))
      quad_cur <- sum(backsolve(L_cur, Beta, transpose = TRUE)^2)
      -0.5 * (log_det_cur + quad_cur)
    }, error = function(e) -Inf)
    
    loglik_prop <- tryCatch({
      Sigma_beta_prop <- Matern_covar(proposal_sigma_2, proposal_p, dist_mat)
      
      withCallingHandlers({
        L_prop <- chol(Sigma_beta_prop)
      }, warning = function(w) {
        if (grepl("not positive definite", w$message, ignore.case = TRUE)) {
          stop("Escalating CHOLMOD warning to explicit error.")
        }
      })
      
      log_det_prop <- 2 * sum(log(diag(L_prop)))
      quad_prop <- sum(backsolve(L_prop, Beta, transpose = TRUE)^2)
      -0.5 * (log_det_prop + quad_prop)
    }, error = function(e) -Inf)
    
    
    # log-prior
    logprior_cur <- log(lambda_1) + log(current_lambda_2) - lambda_1*current_kappa - current_lambda_2*current_tau
    logprior_prop <- log(lambda_1) + log(proposal_lambda_2) - lambda_1*proposal_kappa - proposal_lambda_2*proposal_tau
    
    # log-posterior
    logpost_cur  <- loglik_cur + logprior_cur
    logpost_prop <- loglik_prop + logprior_prop
    
    # acceptance ratio
    log_jacobian <- (log(proposal_kappa) - log(current_kappa)) + (log(proposal_tau) - log(current_tau))
    acc_ratio <- exp(logpost_prop - logpost_cur + log_jacobian)
  }
  
  # adaptive M-H step
  gamma <- 1.0 / sqrt(iteration) 
  
  if (!is.nan(acc_ratio) && !is.na(acc_ratio) && acc_ratio > 0 && runif(1) < acc_ratio) {
    current_p[k] <- proposal_p
    current_sigma_2[k] <- proposal_sigma_2
    accept_joint[k] <- accept_joint[k] + 1
    proposal_cov_mat[[k]] <- cov_mat * exp(gamma * (1 - target))
  } else {
    proposal_cov_mat[[k]] <- cov_mat * exp(gamma * (0 - target))
  }
  
  return(list(current_p = current_p, 
              current_sigma_2 = current_sigma_2, 
              accept_joint = accept_joint, 
              proposal_cov_mat = proposal_cov_mat))
}

# alpha sample in julia
julia_command("function alpha_sample(current_alpha, proposal_sd, iteration, time_values, beta_1, beta_0, Theta, d, num_sites, I, R, logit_rho, accept_alpha, target = 0.44)
  n_params = length(current_alpha)
  
  spatial_0 = Theta[(4):(3+num_sites)]
  spatial_1 = Theta[(4+num_sites):(3+2*num_sites)]
  spatial_2 = Theta[(4+2*num_sites):(3+3*num_sites)]
  
  local_logit = similar(logit_rho)
  
  function compute_logpost(alpha_vec)

    @views local_logit[1, :] .= alpha_vec[1] .+ alpha_vec[3]*time_values[1] .+ alpha_vec[4]*time_values[1]^2 .+ 
    beta_1[1] .+ alpha_vec[5].*I[1, :] .+ beta_0 .+ 
    d.*(spatial_0 .+ spatial_1.*time_values[1] .+ spatial_2.*time_values[1]^2)
  
    for k in 2:size(local_logit, 1)
      t_prev = time_values[k-1]
      t_curr = time_values[k]
    
      @views local_logit[k, :] .= alpha_vec[2] .+ alpha_vec[3]*t_curr .+ alpha_vec[4]*t_curr^2 .+
      beta_1[k] .+ alpha_vec[5].*I[k, :] .+ alpha_vec[6].*R[k-1, :] .+ beta_0 .+
      d.*(spatial_0 .+ spatial_1.*t_prev .+ spatial_2.*t_prev^2)
    end
    
    logpost = sum(R .* local_logit .- log1p.(exp.(local_logit))) - (1/200) * sum(abs2, alpha_vec)
    return logpost
  end
  
  logpost_cur = compute_logpost(current_alpha)
  gamma = 1.0 / sqrt(iteration)

  for i in 1:n_params
    proposal = copy(current_alpha) 
    proposal[i] = current_alpha[i] + rand(Normal(0, proposal_sd[i]))

    # Compute proposal posterior
    logpost_prop = compute_logpost(proposal)

    acc_ratio = exp(logpost_prop - logpost_cur)

    if !isnan(acc_ratio) && acc_ratio > 0 && rand() < acc_ratio
      current_alpha[i] = proposal[i]
      accept_alpha[i] += 1
      logpost_cur = logpost_prop 
      proposal_sd[i] = exp(log(proposal_sd[i]) + gamma * (1.0 - target)) # increase std dev
    else
      proposal_sd[i] = exp(log(proposal_sd[i]) + gamma * (0.0 - target)) # decrease std dev
    end
  end

  return current_alpha, accept_alpha, proposal_sd
end")

# d sample in julia
julia_command("function d_sample(current_d, proposal_sd, iteration, alpha, time_values, beta_1, beta_0, Theta, num_sites, I, R, logit_rho, accept_d, target = 0.44)
  n_params = length(current_d)
  
  current_d = current_d isa AbstractVector ? Float64.(identity.(current_d)) : Float64[current_d]
  proposal_sd = proposal_sd isa AbstractVector ? Float64.(identity.(proposal_sd)) : Float64[proposal_sd]
  accept_d = accept_d isa AbstractVector ? Float64.(identity.(accept_d)) : Float64[accept_d]
    
  spatial_0 = Theta[(4):(3+num_sites)]
  spatial_1 = Theta[(4+num_sites):(3+2*num_sites)]
  spatial_2 = Theta[(4+2*num_sites):(3+3*num_sites)]
  
  local_logit = similar(logit_rho)
  
  function compute_logpost(d_vec)
  
    @views local_logit[1, :] .= alpha[1] .+ alpha[3]*time_values[1] .+ alpha[4]*time_values[1]^2 .+ 
    beta_1[1] .+ alpha[5].*I[1, :] .+ beta_0 .+ 
    d_vec[1].*(spatial_0 .+ spatial_1.*time_values[1] .+ spatial_2.*time_values[1]^2)
  
    for k in 2:size(local_logit, 1)
      t_prev = time_values[k-1]
      t_curr = time_values[k]
    
      @views local_logit[k, :] .= alpha[2] .+ alpha[3]*t_curr .+ alpha[4]*t_curr^2 .+
      beta_1[k] .+ alpha[5].*I[k, :] .+ alpha[6].*R[k-1, :] .+ beta_0 .+
      d_vec[1].*(spatial_0 .+ spatial_1.*t_prev .+ spatial_2.*t_prev^2)
    end
    
    logpost = sum(R .* local_logit .- log1p.(exp.(local_logit))) - (1/20) * sum(abs2, d_vec)
    return logpost
  end
  
  logpost_cur = compute_logpost(current_d)
  gamma = 1.0 / sqrt(iteration)
  
  for i in 1:n_params

    proposal = copy(current_d) 
    proposal[i] = current_d[i] + rand(Normal(0, proposal_sd[i]))
    
    # Compute proposal posterior
    logpost_prop = compute_logpost(proposal)
    
    acc_ratio = exp(logpost_prop - logpost_cur)
  
    if !isnan(acc_ratio) && acc_ratio > 0 && rand() < acc_ratio
      current_d[i] = proposal[i]
      accept_d[i] += 1
      logpost_cur = logpost_prop # Update current for next iteration
      proposal_sd[i] = exp(log(proposal_sd[i]) + gamma * (1.0 - target)) # increase std dev
    else
      proposal_sd[i] = exp(log(proposal_sd[i]) + gamma * (0.0 - target)) # decrease std dev
    end
  end 

  return current_d, accept_d, proposal_sd
end")

# beta_0_sample
julia_command("function beta_0_sample(current_beta_0, proposal_sd, iteration, d, alpha, time_values, beta_1, Theta, num_sites, I, R, logit_rho, Sigma_beta_0_inv, accept_beta_0, target = 0.44)
  n_params = length(current_beta_0)
  
  spatial_0 = Theta[(4):(3+num_sites)]
  spatial_1 = Theta[(4+num_sites):(3+2*num_sites)]
  spatial_2 = Theta[(4+2*num_sites):(3+3*num_sites)]
  
  local_logit = similar(logit_rho)
  
  function compute_logpost(beta_0_vec)
  
    @views local_logit[1, :] .= alpha[1] .+ alpha[3]*time_values[1] .+ alpha[4]*time_values[1]^2 .+ 
    beta_1[1] .+ alpha[5].*I[1, :] .+ beta_0_vec .+ 
    d.*(spatial_0 .+ spatial_1.*time_values[1] .+ spatial_2.*time_values[1]^2)
  
    for k in 2:size(local_logit, 1)
      t_prev = time_values[k-1]
      t_curr = time_values[k]
    
      @views local_logit[k, :] .= alpha[2] .+ alpha[3]*t_curr .+ alpha[4]*t_curr^2 .+
      beta_1[k] .+ alpha[5].*I[k, :] .+ alpha[6].*R[k-1, :] .+ beta_0_vec .+
      d.*(spatial_0 .+ spatial_1.*t_prev .+ spatial_2.*t_prev^2)
    end
    
    logpost = sum(R .* local_logit .- log1p.(exp.(local_logit))) - 0.5 * dot(beta_0_vec, Sigma_beta_0_inv, beta_0_vec)
    return logpost
  end
  
  logpost_cur = compute_logpost(current_beta_0)
  gamma = 1.0 / sqrt(iteration)

  for i in 1:n_params
    proposal = copy(current_beta_0) 
    proposal[i] = current_beta_0[i] + rand(Normal(0, proposal_sd[i]))

    # Compute proposal posterior
    logpost_prop = compute_logpost(proposal)
    
    acc_ratio = exp(logpost_prop - logpost_cur)

    if !isnan(acc_ratio) && acc_ratio > 0 && rand() < acc_ratio
      current_beta_0[i] = proposal[i]
      accept_beta_0[i] += 1
      logpost_cur = logpost_prop # Update current for next iteration
      proposal_sd[i] = exp(log(proposal_sd[i]) + gamma * (1.0 - target)) # increase std dev
    else
      proposal_sd[i] = exp(log(proposal_sd[i]) + gamma * (0.0 - target)) # decrease std dev
    end
  end

return current_beta_0, accept_beta_0, proposal_sd
end")

# beta_1 sample in julia
julia_command("function beta_1_sample(current_beta_1, proposal_sd, iteration, beta_0, d, alpha, time_values, Theta, num_sites, I, R, logit_rho, Sigma_AR1_inv, accept_beta_1, target = 0.44)
  n_params = length(current_beta_1)
  
  spatial_0 = Theta[(4):(3+num_sites)]
  spatial_1 = Theta[(4+num_sites):(3+2*num_sites)]
  spatial_2 = Theta[(4+2*num_sites):(3+3*num_sites)]
  
  local_logit = similar(logit_rho)
  
  function compute_logpost(beta_1_vec)
  
    @views local_logit[1, :] .= alpha[1] .+ alpha[3]*time_values[1] .+ alpha[4]*time_values[1]^2 .+ 
    beta_1_vec[1] .+ alpha[5].*I[1, :] .+ beta_0 .+ 
    d.*(spatial_0 .+ spatial_1.*time_values[1] .+ spatial_2.*time_values[1]^2)
  
    for k in 2:size(local_logit, 1)
      t_prev = time_values[k-1]
      t_curr = time_values[k]
    
      @views local_logit[k, :] .= alpha[2] .+ alpha[3]*t_curr .+ alpha[4]*t_curr^2 .+
      beta_1_vec[k] .+ alpha[5].*I[k, :] .+ alpha[6].*R[k-1, :] .+ beta_0 .+
      d.*(spatial_0 .+ spatial_1.*t_prev .+ spatial_2.*t_prev^2)
    end
    
    logpost = sum(R .* local_logit .- log1p.(exp.(local_logit))) - 0.5 * dot(beta_1_vec, Sigma_AR1_inv, beta_1_vec)
  
    return logpost
  end
  
  logpost_cur = compute_logpost(current_beta_1)
  gamma = 1.0 / sqrt(iteration) 
  
  for i in 1:n_params
    proposal = copy(current_beta_1) 
    proposal[i] = current_beta_1[i] + rand(Normal(0, proposal_sd[i]))

    # Compute proposal posterior
    logpost_prop = compute_logpost(proposal)

    acc_ratio = exp(logpost_prop - logpost_cur)

    if !isnan(acc_ratio) && acc_ratio > 0 && rand() < acc_ratio
      current_beta_1[i] = proposal[i]
      accept_beta_1[i] += 1
      logpost_cur = logpost_prop # Update current for next iteration
      proposal_sd[i] = exp(log(proposal_sd[i]) + gamma * (1.0 - target)) # increase std dev
    else
      proposal_sd[i] = exp(log(proposal_sd[i]) + gamma * (0.0 - target)) # decrease std dev
    end
  end

  return current_beta_1, accept_beta_1, proposal_sd
end")

p_a_sample <- function(p_a, proposal_sd, iteration, sigma_2_a, num_days, beta_1, Sigma_AR1_inv, accept_p_a, target = 0.44){
  
  # random walk from last accepted
  logit_proposal <- logit(p_a) + rnorm(1, 0, proposal_sd)
  proposal <- as.numeric(exp(logit_proposal)/(1+exp(logit_proposal)))
  
  # calculate Sigma_AR1 det and inv
  Sigma_AR1_det_cur <- exp(2*num_days*log(sqrt(sigma_2_a))-(num_days-1)*log(1-p_a^2))
  if(Sigma_AR1_det_cur <= 0){
    Sigma_AR1_det_cur <- 1e-8
  }
  
  Sigma_AR1_prop <- sigma_2_a*AR1_covar(proposal, num_days)
  
  main <- c(1, rep(1 + proposal^2, num_days - 2), 1) / sigma_2_a
  off  <- rep(-proposal / sigma_2_a, num_days - 1)
  Sigma_AR1_prop_inv <- bandSparse(
    num_days, num_days,
    k = c(-1, 0, 1),
    diagonals = list(off, main, off)
  )
  
  Sigma_AR1_det_prop <- exp(2*num_days*log(sqrt(sigma_2_a))-(num_days-1)*log(1-proposal^2))
  if(Sigma_AR1_det_prop <= 0){
    Sigma_AR1_det_prop <- 1e-8
  }
  
  # log-likelihood
  logpost_cur <- as.numeric(-0.5*log(Sigma_AR1_det_cur) -
                              0.5*(t(beta_1)%*%Sigma_AR1_inv%*%beta_1 + 
                                     logit(p_a)^2/0.15))
  logpost_prop <- as.numeric(-0.5*log(Sigma_AR1_det_prop) -
                               0.5*(t(beta_1)%*%Sigma_AR1_prop_inv%*%beta_1 + 
                                      logit(proposal)^2/0.15))
  
  # acceptance ratio
  acc_ratio <- exp(logpost_prop - logpost_cur)
  
  gamma <- 1.0 / sqrt(iteration) # decay rate for proposal std dev
  
  if (!is.nan(acc_ratio) && acc_ratio > 0 && runif(1) < acc_ratio && abs(proposal) < 1 && proposal != 0) {
    p_a <- proposal
    accept_p_a <- accept_p_a + 1
    proposal_sd <- exp(log(proposal_sd) + gamma * (1 - target)) # increase std dev
  } else {
    proposal_sd <- exp(log(proposal_sd) + gamma * (0 - target)) # decrease std dev
  }
  
  return(c(p_a, accept_p_a, proposal_sd))
}

gibbs_sampler <- function(Iterations, burnin, X, Y, Theta_init, sigma_2_epsilon_init,
                          sigma_2_init, p_init, dist_mat, R, c, 
                          time_values, alpha_init, beta_0_init, sigma_2_R_init, 
                          p_R_init, d_init, sigma_2_a_init, p_a_init, 
                          beta_1_init, implementation = "2", folder_name){
  # known hyperparameters
  a <- 1
  b <- 0.00005
  N <- as.numeric(nrow(X))
  num_sites <- ncol(R)
  num_days <- nrow(R)
  eta <- units::drop_units(median(dist_mat))
  
  # sample objects
  Theta_samples <- matrix(NA, nrow = Iterations, ncol = length(Theta_init))
  sigma_2_epsilon_samples <- matrix(NA, nrow = Iterations, ncol = 1)
  sigma_2_samples <- matrix(NA, nrow = Iterations, ncol = 3)
  p_samples <- matrix(NA, nrow = Iterations, ncol = 3)
  alpha_samples <- matrix(NA, nrow = Iterations, ncol = 6)
  beta_0_samples <- matrix(NA, nrow = Iterations, ncol = length(beta_0_init))
  d_samples <- matrix(NA, nrow = Iterations, ncol = 1)
  sigma_2_R_samples <- matrix(NA, nrow = Iterations, ncol = 1)
  p_R_samples <- matrix(NA, nrow = Iterations, ncol = 1)
  beta_1_samples <- matrix(NA, nrow = Iterations, ncol = length(beta_1_init))
  sigma_2_a_samples <- matrix(NA, nrow = Iterations, ncol = 1)
  p_a_samples <- matrix(NA, nrow = Iterations, ncol = 1)
  
  # acceptance ratio objects
  accept_alpha <- rep(0, length(alpha_init))
  accept_beta_0 <- rep(0, length(beta_0_init))
  accept_d <- 0
  accept_sigma_2_R <- 0
  accept_p_R <- 0
  accept_beta_1 <- rep(0, length(beta_1_init))
  accept_p_a <- 0
  accept_joint <- rep(0, 3)
  accept_joint_R <- 0
  
  # pre-allocate objects
  logit_rho <- matrix(0, nrow = num_days, ncol = num_sites)
  I <- matrix(0, nrow = num_days, ncol = num_sites)
  Sigma_AR1 <- matrix(NA, nrow = num_days, ncol = num_days)
  
  # initial values
  Theta <- Theta_init
  sigma_2_epsilon <- sigma_2_epsilon_init
  sigma_2 <- sigma_2_init
  p <- p_init
  Sigma_beta <- Matern_covar(sigma_2, p, dist_mat)
  Sigma_Theta <- bdiag(10*diag(3), Sigma_beta)
  beta_0 <- beta_0_init
  beta_0_proposal_sd <- rep(0.1, length(beta_0))
  alpha <- alpha_init
  alpha_proposal_sd <- rep(0.1, length(alpha))
  d <- d_init
  d_proposal_sd <- 0.1
  sigma_2_R <- sigma_2_R_init
  p_R <- p_R_init
  Sigma_beta_0 <- Matern_covar(sigma_2_R, p_R, dist_mat)
  beta_1 <- beta_1_init
  beta_1_proposal_sd <- rep(0.1, length(beta_1))
  sigma_2_a <- sigma_2_a_init
  p_a <- p_a_init
  p_a_proposal_sd <- 0.1
  Sigma_AR1 <- sigma_2_a*AR1_covar(p_a, num_days)
  proposal_sd_obs <- list(diag(c(0.15, 0.1)),
                          diag(c(0.15, 0.1)),
                          diag(c(0.15, 0.1)))
  proposal_sd_site <- list(diag(c(0.15, 0.1)))
  
  # indicator of monitors within radius c
  I <- sapply(1:ncol(I), function(column_index) {
    neighborhood(column_index, num_sites, dist_mat, I, c, R)
  })
  cat("Ready to start samples\n")
  
  # respective rows for Theta breakdown
  idx_beta_0 <- (4):(3+num_sites)
  idx_beta_1 <- (4+num_sites):(3+2*num_sites)
  idx_beta_2 <- (4+2*num_sites):(3+3*num_sites)
  
  # pre-compute matrix multiplication
  tXX <- t(X)%*%X
  tXY <- t(X)%*%Y
  
  # general samples
  for(i in 1:Iterations){
    
    ## OBSERVATION PROCESS
    # Theta sample
    beta_1_inv <- tryCatch({
      as.matrix(chol2inv(chol(Sigma_beta[1:num_sites,1:num_sites])))
    }, error = function(e) {
      # add more jitter if Cholesky fails
      as.matrix(chol2inv(chol(Sigma_beta[1:num_sites,1:num_sites] + diag(1e-6, num_sites))))
    })
    
    beta_2_inv <- 
      tryCatch({
        as.matrix(chol2inv(chol(Sigma_beta[(num_sites+1):(2*num_sites),(num_sites+1):(2*num_sites)])))
      }, error = function(e) {
        # add more jitter if Cholesky fails
        as.matrix(chol2inv(chol(Sigma_beta[(num_sites+1):(2*num_sites),(num_sites+1):(2*num_sites)] + diag(1e-6, num_sites))))
      })
    
    beta_3_inv <- tryCatch({
      as.matrix(chol2inv(chol(Sigma_beta[(2*num_sites+1):(3*num_sites),(2*num_sites+1):(3*num_sites)])))
    }, error = function(e) {
      # add more jitter if Cholesky fails
      as.matrix(chol2inv(chol(Sigma_beta[(2*num_sites+1):(3*num_sites),(2*num_sites+1):(3*num_sites)] + diag(1e-6, num_sites))))
    })
    
    inv_Sigma_Theta <- bdiag(
      diag(1/100, 3),
      beta_1_inv,
      beta_2_inv,
      beta_3_inv
    )
    
    precision_post <- (1/sigma_2_epsilon)*tXX + inv_Sigma_Theta
    L_post <- chol(precision_post) # L is upper triangular
    rhs <- (1/sigma_2_epsilon)*tXY
    mean_post <- backsolve(L_post, forwardsolve(t(L_post), rhs))
    Theta <- mean_post + backsolve(L_post, rnorm(nrow(precision_post)))
    
    # apply sum to zero constraint, shift gamma
    m_beta_0 <- mean(Theta[idx_beta_0])
    m_beta_1 <- mean(Theta[idx_beta_1])
    m_beta_2 <- mean(Theta[idx_beta_2])
    
    Theta[idx_beta_0] <- Theta[idx_beta_0] - m_beta_0
    Theta[idx_beta_1] <- Theta[idx_beta_1] - m_beta_1
    Theta[idx_beta_2] <- Theta[idx_beta_2] - m_beta_2
    
    Theta[1] <- Theta[1] + m_beta_0
    Theta[2] <- Theta[2] + m_beta_1
    Theta[3] <- Theta[3] + m_beta_2
    
    # sigma_2_epsilon sample
    b_post <- as.numeric(0.5*(t(Y-X%*%Theta)%*%(Y-X%*%Theta)+b))
    sigma_2_epsilon <- 1/rgamma(1, a+length(Y)/2, b_post)
    
    # joint sample of p and sigma_2
    Beta <- list(Theta[idx_beta_0], Theta[idx_beta_1], Theta[idx_beta_2])
    
    for (j in 1:length(p)) {
      updated_joint <- joint_spatial_sample(
        k = j, proposal_cov_mat = proposal_sd_obs,
        iteration = i, current_p = p, current_sigma_2 = sigma_2, 
        Beta = Beta[[j]], accept_joint = accept_joint, 
        eta = eta, num_sites = num_sites, dist_mat = dist_mat
      )
      p <- updated_joint$current_p
      sigma_2 <- updated_joint$current_sigma_2
      accept_joint <- updated_joint$accept_joint
      
      if(i <= burnin){
        proposal_sd_obs <- updated_joint$proposal_cov_mat
      }
    }
    
    # Sigma_beta sample
    Sigma_beta <- Matern_covar(sigma_2, p, dist_mat)
    
    
    ## SITE SELECTION PROCESS
    # Sigma_beta_0 sample
    Sigma_beta_0 <- Matern_covar(sigma_2_R, p_R, dist_mat)
    Sigma_beta_0_inv <- tryCatch({
      as.matrix(chol2inv(chol(Sigma_beta_0)))
    }, error = function(e) {
      # add more jitter if Cholesky fails
      as.matrix(chol2inv(chol(Sigma_beta_0 + diag(1e-6, nrow(Sigma_beta_0)))))
    })
    
    # alpha sample - element-wise random walk Metropolis Hastings
    updated_alpha <- julia_do.call("alpha_sample", list(as.vector(alpha), as.vector(alpha_proposal_sd),
                                                        as.numeric(i), as.vector(time_values),
                                                        as.vector(beta_1), as.vector(beta_0),
                                                        as.vector(Theta), as.vector(d),
                                                        as.integer(num_sites), I, R, logit_rho,
                                                        as.vector(accept_alpha)))
    
    alpha <- updated_alpha[[1]]
    accept_alpha <- updated_alpha[[2]]
    
    if(i <= burnin){ # update proposal std dev during burnin period, stationary after
      alpha_proposal_sd <- updated_alpha[[3]]
    }
    
    if(implementation != 1){
      # d sample - element-wise random walk Metropolis Hastings
      updated_d <- julia_do.call("d_sample", list(as.vector(d), as.vector(d_proposal_sd),
                                                  as.numeric(i), as.vector(alpha),
                                                  as.vector(time_values), as.vector(beta_1),
                                                  as.vector(beta_0), as.vector(Theta),
                                                  as.integer(num_sites), I, R, logit_rho,
                                                  as.vector(accept_d)))
      
      d <- updated_d[[1]]
      accept_d <- updated_d[[2]]
      
      if(i <= burnin){ # update proposal std dev during burnin period, stationary after
        d_proposal_sd <- updated_d[[3]]
      }
    }
    
    # beta_0 sample - element-wise random walk Metropolis Hastings
    updated_beta_0 <- julia_do.call("beta_0_sample", list(as.vector(beta_0), as.vector(beta_0_proposal_sd),
                                                          as.numeric(i), as.vector(d),
                                                          as.vector(alpha), as.vector(time_values),
                                                          as.vector(beta_1), as.vector(Theta),
                                                          as.integer(num_sites), I, R, logit_rho,
                                                          Sigma_beta_0_inv, as.vector(accept_beta_0)))
    
    beta_0 <- updated_beta_0[[1]]
    accept_beta_0 <- updated_beta_0[[2]]
    
    if(i <= burnin){ # update proposal std dev during burnin period, stationary after
      beta_0_proposal_sd <- updated_beta_0[[3]]
    }
    
    # joint sample of p_R and sigma_2_R
    for (j in 1:length(p_R)) {
      updated_joint_R <- joint_spatial_sample(
        k = j, proposal_cov_mat = proposal_sd_site, iteration = i, 
        current_p = p_R, current_sigma_2 = sigma_2_R, 
        Beta = beta_0, accept_joint = accept_joint_R, 
        eta = eta, num_sites = num_sites, dist_mat = dist_mat
      )
      p_R <- updated_joint_R$current_p
      sigma_2_R <- updated_joint_R$current_sigma_2
      accept_joint_R <- updated_joint_R$accept_joint
      if(i <= burnin){
        proposal_sd_site <- updated_joint_R$proposal_cov_mat
      }
    }
    
    # beta_1 sample - element-wise random walk Metropolis Hastings
    ## inverse of Sigma_AR1 using tridiagonal properties of Toeplitz matrices
    main <- c(1, rep(1 + p_a^2, num_days - 2), 1) / sigma_2_a
    off  <- rep(-p_a / sigma_2_a, num_days - 1)
    Sigma_AR1_inv <- as.matrix(bandSparse(
      num_days, num_days,
      k = c(-1, 0, 1),
      diagonals = list(off, main, off)
    ))
    
    updated_beta_1 <- julia_do.call("beta_1_sample", list(as.vector(beta_1), as.vector(beta_1_proposal_sd),
                                                          as.numeric(i), as.vector(beta_0),
                                                          as.vector(d), as.vector(alpha),
                                                          as.vector(time_values),
                                                          as.vector(Theta), as.integer(num_sites),
                                                          I, R, logit_rho, Sigma_AR1_inv,
                                                          as.vector(accept_beta_1)))
    
    beta_1 <- updated_beta_1[[1]]
    accept_beta_1 <- updated_beta_1[[2]]
    
    if(i <= burnin){ # update proposal std dev during burnin period, stationary after
      beta_1_proposal_sd <- updated_beta_1[[3]]
    }
    
    # p_a sample - element-wise random walk Metropolis Hastings
    updated_p_a <- p_a_sample(p_a, p_a_proposal_sd, i, sigma_2_a, num_days, beta_1, Sigma_AR1_inv, accept_p_a)
    p_a <- updated_p_a[1]
    accept_p_a <- updated_p_a[2]
    
    if(i <= burnin){ # update proposal std dev during burnin period, stationary after
      p_a_proposal_sd <- updated_p_a[3]
    }
    
    # sigma_2_a sample
    b_post <- as.numeric(0.5*t(beta_1)%*%Sigma_AR1_inv%*%beta_1+b)
    sigma_2_a <- 1 / rgamma(1, a + length(beta_1)/2, b_post)
    
    # Sigma_AR1 sample - Toeplitz Matrix
    Sigma_AR1 <- sigma_2_a*AR1_covar(p_a, num_days)
    
    # apply sum to zero constraint, shift alpha
    m_beta_0_star <- mean(beta_0)
    beta_0 <- beta_0 - m_beta_0_star
    
    alpha[1]  <- alpha[1] + m_beta_0_star
    alpha[2]  <- alpha[2] + m_beta_0_star
    
    
    # Record samples
    Theta_samples[i,] <- as.vector(Theta)
    sigma_2_epsilon_samples[i,] <- as.vector(sigma_2_epsilon)
    sigma_2_samples[i,] <- sigma_2
    p_samples[i,] <- p
    alpha_samples[i,] <- alpha
    beta_0_samples[i,] <- beta_0
    d_samples[i,] <- d
    sigma_2_R_samples[i,] <- sigma_2_R
    p_R_samples[i,] <- p_R
    beta_1_samples[i,] <- beta_1
    sigma_2_a_samples[i,] <- sigma_2_a
    p_a_samples[i,] <- p_a
    
    cat("Sample ", i, "\n")
    
    # save progress out to diagnosis failures and warnings
    if(i %% 10 == 0){
      sample_list <- list(
        Theta_samp = Theta_samples[(i-9):i,],
        sigma_2_epsilon_samp = sigma_2_epsilon_samples[(i-9):i,],
        sigma_2_samp = sigma_2_samples[(i-9):i,],
        p_samp = p_samples[(i-9):i,],
        alpha_samp = alpha_samples[(i-9):i,],
        beta_0_samp = beta_0_samples[(i-9):i,],
        d_samp = d_samples[(i-9):i,],
        sigma_2_R_samp = sigma_2_R_samples[(i-9):i,],
        p_R_samp = p_R_samples[(i-9):i,],
        beta_1_samp = beta_1_samples[(i-9):i,],
        sigma_2_a_samp = sigma_2_a_samples[(i-9):i,],
        p_a_samp = p_a_samples[(i-9):i,])
      
      if (!dir.exists(folder_name)) {
        dir.create(folder_name)
        for (param in names(sample_list)) {
          file_path <- paste0(folder_name, "/", param, ".csv")
          write.csv(sample_list[[param]], file_path, row.names = FALSE)
        }
      } else {
        for (param in names(sample_list)) {
          file_path <- paste0(folder_name, "/", param, ".csv")
          write.table(sample_list[[param]],
                      file = file_path,
                      append = TRUE,
                      sep = ",",
                      col.names = FALSE,
                      row.names = FALSE)
        }
      }
      
      cat("Progress saved\n")
    }
  }
  
  acceptance_rate_joint <- accept_joint / Iterations
  acceptance_rate_alpha <- accept_alpha / Iterations
  acceptance_rate_beta_0 <- accept_beta_0 / Iterations
  acceptance_rate_d <- accept_d / Iterations
  acceptance_rate_joint_R <- accept_joint_R / Iterations
  acceptance_rate_beta_1 <- accept_beta_1 / Iterations
  acceptance_rate_p_a <- accept_p_a / Iterations
  
  return(list(Theta_samples = Theta_samples, 
              sigma_2_epsilon_samples = sigma_2_epsilon_samples, 
              sigma_2_samples = sigma_2_samples,
              p_samples = p_samples,
              alpha_samples = alpha_samples,
              beta_0_samples = beta_0_samples,
              d_samples = d_samples,
              sigma_2_R_samples = sigma_2_R_samples,
              p_R_samples = p_R_samples,
              beta_1_samples = beta_1_samples,
              sigma_2_a_samples = sigma_2_a_samples,
              p_a_samples = p_a_samples,
              acceptance_rate_joint = acceptance_rate_joint,
              acceptance_rate_alpha = acceptance_rate_alpha,
              acceptance_rate_beta_0 = acceptance_rate_beta_0,
              acceptance_rate_d = acceptance_rate_d,
              acceptance_rate_joint_R = acceptance_rate_joint_R,
              acceptance_rate_beta_1 = acceptance_rate_beta_1,
              acceptance_rate_p_a = acceptance_rate_p_a))
}

summary_stat <- function(sim_samples, burnin, num_samples, num_sites, 
                         all_time, thin_size = 10) {
  
  # remove burnin period and thin to every 5th sample
  thin_samples_Theta <- as.matrix(sim_samples$Theta_samples[seq(burnin, num_samples, by = thin_size),])
  
  Theta_ci <- apply(thin_samples_Theta, 2, function(x) {
    quantile(x, probs = c(0.025, 0.975))  # 95% credible interval
  })
  
  # mean of thetas from samples without burn in period and after thinning
  Theta_est <- as.matrix(colMeans(thin_samples_Theta))
  Theta_median <- as.matrix(matrixStats::colMedians(thin_samples_Theta))
  Theta_effect <- NULL
  Theta_sd <- NULL
  
  for(i in 1:ncol(thin_samples_Theta)){
    Theta_sd[i] <- sd(thin_samples_Theta[,i])
    Theta_effect[i] <- Theta_est[i]/Theta_sd[i]
  }
  
  Theta_coef <- cbind(Theta_est, Theta_median, t(Theta_ci), as.matrix(Theta_sd, ncol = 1),
                      as.matrix(Theta_effect, ncol = 1))
  colnames(Theta_coef) <- c("Est.", "Median", "2.5%", "97.5%", "stdev", "Effect Size")
  rownames(Theta_coef) <- c(
    "gamma_0", "gamma_1", "gamma_2",
    rep("beta_0", num_sites),
    rep("beta_1", num_sites),
    rep("beta_2", num_sites)
  )
  
  # remove burnin period and thin to every 5th sample
  thin_samples_sigma_2 <- as.matrix(sim_samples$sigma_2_samples[seq(burnin, num_samples, by = thin_size),])
  
  sigma_2_ci <- apply(thin_samples_sigma_2, 2, function(x) {
    quantile(x, probs = c(0.025, 0.975))  # 95% credible interval
  })
  
  # mean of sigma_2s from samples without burn in period and after thinning
  sigma_2_est <- as.matrix(colMeans(thin_samples_sigma_2))
  sigma_2_median <- as.matrix(matrixStats::colMedians(thin_samples_sigma_2))
  sigma_2_effect <- NULL
  sigma_2_sd <- NULL
  
  for(i in 1:ncol(thin_samples_sigma_2)){
    sigma_2_sd[i] <- sd(thin_samples_sigma_2[,i])
    sigma_2_effect[i] <- sigma_2_est[i]/sigma_2_sd[i]
  }
  
  sigma_2_coef <- cbind(sigma_2_est, sigma_2_median, t(sigma_2_ci), as.matrix(sigma_2_sd, ncol = 1),
                        as.matrix(sigma_2_effect, ncol = 1))
  colnames(sigma_2_coef) <- c("Est.", "Median", "2.5%", "97.5%", "stdev", "Effect Size")
  rownames(sigma_2_coef) <- c("sigma_2_0", "sigma_2_1", "sigma_2_2")
  
  # remove burnin period and thin to every 5th sample
  thin_samples_p <- as.matrix(sim_samples$p_samples[seq(burnin, num_samples, by = thin_size),])
  
  p_ci <- apply(thin_samples_p, 2, function(x) {
    quantile(x, probs = c(0.025, 0.975))  # 95% credible interval
  })
  
  # mean of ps from samples without burn in period and after thinning
  p_est <- as.matrix(colMeans(thin_samples_p))
  p_median <- as.matrix(matrixStats::colMedians(thin_samples_p))
  p_effect <- NULL
  p_sd <- NULL
  
  for(i in 1:ncol(thin_samples_p)){
    p_sd[i] <- sd(thin_samples_p[,i])
    p_effect[i] <- p_est[i]/p_sd[i]
  }
  
  p_coef <- cbind(p_est, p_median, t(p_ci), as.matrix(p_sd, ncol = 1),
                  as.matrix(p_effect, ncol = 1))
  colnames(p_coef) <- c("Est.", "Median", "2.5%", "97.5%", "stdev", "Effect Size")
  rownames(p_coef) <- c("p_0", "p_1", "p_2")
  
  # remove burnin period and thin to every 5th sample
  thin_samples_sigma_2_epsilon <- as.matrix(as.matrix(sim_samples$sigma_2_epsilon_samples)[seq(burnin, num_samples, by = thin_size),])
  
  sigma_2_epsilon_ci <- quantile(thin_samples_sigma_2_epsilon, probs = c(0.025, 0.975))  # 95% credible interval
  
  # mean of sigma_2_epsilons from samples without burn in period and after thinning
  sigma_2_epsilon_est <- as.matrix(mean(thin_samples_sigma_2_epsilon))
  sigma_2_epsilon_median <- as.matrix(median(thin_samples_sigma_2_epsilon))
  sigma_2_epsilon_sd <- sd(thin_samples_sigma_2_epsilon)
  sigma_2_epsilon_effect <- sigma_2_epsilon_est/sigma_2_epsilon_sd
  
  sigma_2_epsilon_coef <- cbind(sigma_2_epsilon_est, sigma_2_epsilon_median, t(sigma_2_epsilon_ci), as.matrix(sigma_2_epsilon_sd, ncol = 1),
                                as.matrix(sigma_2_epsilon_effect, ncol = 1))
  colnames(sigma_2_epsilon_coef) <- c("Est.", "Median", "2.5%", "97.5%", "stdev", "Effect Size")
  rownames(sigma_2_epsilon_coef) <- c("sigma_2_epsilon")
  
  # remove burnin period and thin to every 5th sample
  thin_samples_d <- as.matrix(as.matrix(sim_samples$d_samples)[seq(burnin, num_samples, by = thin_size),])
  
  d_ci <- quantile(thin_samples_d, probs = c(0.025, 0.975))  # 95% credible interval
  
  # mean of ds from samples without burn in period and after thinning
  d_est <- as.matrix(mean(thin_samples_d))
  d_median <- as.matrix(median(thin_samples_d))
  d_sd <- sd(thin_samples_d)
  d_effect <- d_est/d_sd
  
  d_coef <- cbind(d_est, d_median, t(d_ci), as.matrix(d_sd, ncol = 1),
                  as.matrix(d_effect, ncol = 1))
  colnames(d_coef) <- c("Est.", "Median", "2.5%", "97.5%", "stdev", "Effect Size")
  rownames(d_coef) <- c("d")
  
  # remove burnin period and thin to every 5th sample
  thin_samples_p_R <- as.matrix(sim_samples$p_R_samples[seq(burnin, num_samples, by = thin_size),])
  
  p_R_ci <- quantile(thin_samples_p_R, probs = c(0.025, 0.975))  # 95% credible interval
  
  # mean of ds from samples without burn in period and after thinning
  p_R_est <- as.matrix(mean(thin_samples_p_R))
  p_R_median <- as.matrix(median(thin_samples_p_R))
  p_R_sd <- sd(thin_samples_p_R)
  p_R_effect <- p_R_est/p_R_sd
  
  p_R_coef <- cbind(p_R_est, p_R_median, t(p_R_ci), as.matrix(p_R_sd, ncol = 1),
                    as.matrix(p_R_effect, ncol = 1))
  colnames(p_R_coef) <- c("Est.", "Median", "2.5%", "97.5%", "stdev", "Effect Size")
  rownames(p_R_coef) <- c("p_R")
  
  # remove burnin period and thin to every 5th sample
  thin_samples_sigma_2_R <- as.matrix(sim_samples$sigma_2_R_samples[seq(burnin, num_samples, by = thin_size),])
  
  sigma_2_R_ci <- quantile(thin_samples_sigma_2_R, probs = c(0.025, 0.975))  # 95% credible interval
  
  # mean of ds from samples without burn in period and after thinning
  sigma_2_R_est <- as.matrix(mean(thin_samples_sigma_2_R))
  sigma_2_R_median <- as.matrix(median(thin_samples_sigma_2_R))
  sigma_2_R_sd <- sd(thin_samples_sigma_2_R)
  sigma_2_R_effect <- sigma_2_R_est/sigma_2_R_sd
  
  sigma_2_R_coef <- cbind(sigma_2_R_est, sigma_2_R_median, t(sigma_2_R_ci), as.matrix(sigma_2_R_sd, ncol = 1),
                          as.matrix(sigma_2_R_effect, ncol = 1))
  colnames(sigma_2_R_coef) <- c("Est.", "Median", "2.5%", "97.5%", "stdev", "Effect Size")
  rownames(sigma_2_R_coef) <- c("sigma_2_R")
  
  # remove burnin period and thin to every 5th sample
  thin_samples_p_a <- as.matrix(as.matrix(sim_samples$p_a_samples)[seq(burnin, num_samples, by = thin_size),])
  
  p_a_ci <- quantile(thin_samples_p_a, probs = c(0.025, 0.975))  # 95% credible interval
  
  # mean of ds from samples without burn in period and after thinning
  p_a_est <- as.matrix(mean(thin_samples_p_a))
  p_a_median <- as.matrix(median(thin_samples_p_a))
  p_a_sd <- sd(thin_samples_p_a)
  p_a_effect <- p_a_est/p_a_sd
  
  p_a_coef <- cbind(p_a_est, p_a_median, t(p_a_ci), as.matrix(p_a_sd, ncol = 1),
                    as.matrix(p_a_effect, ncol = 1))
  colnames(p_a_coef) <- c("Est.", "Median", "2.5%", "97.5%", "stdev", "Effect Size")
  rownames(p_a_coef) <- c("p_a")
  
  # remove burnin period and thin to every 5th sample
  thin_samples_sigma_2_a <- as.matrix(as.matrix(sim_samples$sigma_2_a_samples)[seq(burnin, num_samples, by = thin_size),])
  
  sigma_2_a_ci <- quantile(thin_samples_sigma_2_a, probs = c(0.025, 0.975))  # 95% credible interval
  
  # mean of ds from samples without burn in period and after thinning
  sigma_2_a_est <- as.matrix(mean(thin_samples_sigma_2_a))
  sigma_2_a_median <- as.matrix(median(thin_samples_sigma_2_a))
  sigma_2_a_sd <- sd(thin_samples_sigma_2_a)
  sigma_2_a_effect <- sigma_2_a_est/sigma_2_a_sd
  
  sigma_2_a_coef <- cbind(sigma_2_a_est, sigma_2_a_median, t(sigma_2_a_ci), as.matrix(sigma_2_a_sd, ncol = 1),
                          as.matrix(sigma_2_a_effect, ncol = 1))
  colnames(sigma_2_a_coef) <- c("Est.", "Median", "2.5%", "97.5%", "stdev", "Effect Size")
  rownames(sigma_2_a_coef) <- c("sigma_2_a")
  
  # remove burnin period and thin to every 5th sample
  thin_samples_alpha <- as.matrix(sim_samples$alpha_samples[seq(burnin, num_samples, by = thin_size),])
  
  alpha_ci <- apply(thin_samples_alpha, 2, function(x) {
    quantile(x, probs = c(0.025, 0.975))  # 95% credible interval
  })
  
  # mean of alphas from samples without burn in period and after thinning
  alpha_est <- as.matrix(colMeans(thin_samples_alpha))
  alpha_median <- as.matrix(matrixStats::colMedians(thin_samples_alpha))
  alpha_effect <- NULL
  alpha_sd <- NULL
  
  for(i in 1:ncol(thin_samples_alpha)){
    alpha_sd[i] <- sd(thin_samples_alpha[,i])
    alpha_effect[i] <- alpha_est[i]/alpha_sd[i]
  }
  
  alpha_coef <- cbind(alpha_est, alpha_median, t(alpha_ci), as.matrix(alpha_sd, ncol = 1),
                      as.matrix(alpha_effect, ncol = 1))
  colnames(alpha_coef) <- c("Est.", "Median", "2.5%", "97.5%", "stdev", "Effect Size")
  rownames(alpha_coef) <- c("alpha_00", "alpha_01", "alpha_1", "alpha_2",
                            "alpha_rep", "alpha_ret")
  
  # remove burnin period and thin to every 5th sample
  thin_samples_beta_0_star <- as.matrix(sim_samples$beta_0_samples[seq(burnin, num_samples, by = thin_size),])
  
  beta_0_star_ci <- apply(thin_samples_beta_0_star, 2, function(x) {
    quantile(x, probs = c(0.025, 0.975))  # 95% credible interval
  })
  
  # mean of beta_0_stars from samples without burn in period and after thinning
  beta_0_star_est <- as.matrix(colMeans(thin_samples_beta_0_star))
  beta_0_star_median <- as.matrix(matrixStats::colMedians(thin_samples_beta_0_star))
  beta_0_star_effect <- NULL
  beta_0_star_sd <- NULL
  
  for(i in 1:ncol(thin_samples_beta_0_star)){
    beta_0_star_sd[i] <- sd(thin_samples_beta_0_star[,i])
    beta_0_star_effect[i] <- beta_0_star_est[i]/beta_0_star_sd[i]
  }
  
  beta_0_star_coef <- cbind(beta_0_star_est, beta_0_star_median, t(beta_0_star_ci), as.matrix(beta_0_star_sd, ncol = 1),
                            as.matrix(beta_0_star_effect, ncol = 1))
  colnames(beta_0_star_coef) <- c("Est.", "Median", "2.5%", "97.5%", "stdev", "Effect Size")
  rownames(beta_0_star_coef) <- c(rep("beta_0*", num_sites))
  
  # remove burnin period and thin to every 5th sample
  thin_samples_beta_1_star <- as.matrix(sim_samples$beta_1_samples[seq(burnin, num_samples, by = thin_size),])
  
  beta_1_star_ci <- apply(thin_samples_beta_1_star, 2, function(x) {
    quantile(x, probs = c(0.025, 0.975))  # 95% credible interval
  })
  
  # mean of beta_1_stars from samples without burn in period and after thinning
  beta_1_star_est <- as.matrix(colMeans(thin_samples_beta_1_star))
  beta_1_star_median <- as.matrix(matrixStats::colMedians(thin_samples_beta_1_star))
  beta_1_star_effect <- NULL
  beta_1_star_sd <- NULL
  
  for(i in 1:ncol(thin_samples_beta_1_star)){
    beta_1_star_sd[i] <- sd(thin_samples_beta_1_star[,i])
    beta_1_star_effect[i] <- beta_1_star_est[i]/beta_1_star_sd[i]
  }
  
  beta_1_star_coef <- cbind(beta_1_star_est, beta_1_star_median, t(beta_1_star_ci), as.matrix(beta_1_star_sd, ncol = 1),
                            as.matrix(beta_1_star_effect, ncol = 1))
  colnames(beta_1_star_coef) <- c("Est.", "Median", "2.5%", "97.5%", "stdev", "Effect Size")
  rownames(beta_1_star_coef) <- c(rep("beta_1*", all_time))
  
  return(rbind(p_coef, sigma_2_coef, sigma_2_epsilon_coef, d_coef, 
               sigma_2_R_coef, p_R_coef, sigma_2_a_coef, p_a_coef,
               alpha_coef, Theta_coef, beta_0_star_coef, beta_1_star_coef))
}

format_with_conditional_digits <- function(x) {
  # Start with 2 decimal places
  formatted_2 <- formatC(x, format = "f", digits = 2)
  # Look for "0.00" or "-0.00" and reformat those to 3 decimal places
  ifelse(formatted_2 %in% c("0.00", "-0.00"), 
         formatC(x, format = "f", digits = 3), 
         formatted_2)
}

latex_formating <- function(gibbs_samps, folder_name) {
  keep <- gibbs_samps[1:21,]
  keep <- rbind(keep[19:21,],keep[13:18,],keep[1:3,],keep[10,],keep[12,],keep[4:6,],keep[9,],keep[11,],keep[7,],keep[8,])
  keep <- rbind(keep, colMeans(gibbs_samps[rownames(gibbs_samps)=="beta_0",,drop = FALSE]))
  keep <- rbind(keep, colMeans(gibbs_samps[rownames(gibbs_samps)=="beta_1",,drop = FALSE]))
  keep <- rbind(keep, colMeans(gibbs_samps[rownames(gibbs_samps)=="beta_2",,drop = FALSE]))
  keep <- rbind(keep, colMeans(gibbs_samps[rownames(gibbs_samps)=="beta_0*",,drop = FALSE]))
  keep1 <- rbind(keep, colMeans(gibbs_samps[rownames(gibbs_samps)=="beta_1*",,drop = FALSE]))
  keep_gibbs <- apply(keep1[, 1:6], c(1, 2), format_with_conditional_digits)
  
  formated_table <- cbind(latexname, "&", keep_gibbs[,1], "&", keep_gibbs[,2], "&", 
                          keep_gibbs[,3], "&", keep_gibbs[,4], "&", keep_gibbs[,5], "&",
                          keep_gibbs[,6], "\\\\")
  formated_table <- rbind(c("Param", "&", "Est.", "&", "Median", "&", "2.5%", "&", "97.5%", "&", "stdev", "&", "Effect Size", "\\\\"),
                          formated_table)
  
  write.table(formated_table,
              file = paste0(folder_name, ".txt"),
              sep = " ",
              col.names = FALSE,
              row.names = FALSE,
              quote = FALSE)
  
}

##-------------------------------- Data Gathering ------------------------------
base::load("Output/pref_samp_region.RData")
base::load("Output/pref_samp_GMH_test.RData")

##-------------------------------- GMH Run -------------------------------------
folder_name <- paste0("Output/", state_abbrv, "_", pollutant, "_GMH")
cat(paste0("Starting GMH run. See ", folder_name, " for posterior samples.\n"))

start_time <- Sys.time()
gibbs_samples <- gibbs_sampler(num_samples, burnin, as.matrix(modeling_time[,-(1:2)]),
                               Y, init_Theta,
                               init_sigma_2_epsilon, init_sigma_2, 
                               init_p, dist_matrix, R, km_range, time_values, 
                               init_alpha, init_beta_0, init_sigma_2_R, init_p_R, 
                               init_d, init_sigma_2_a, init_p_a, init_beta_1, 2, 
                               folder_name)
end_time <- Sys.time()
run_time <- end_time - start_time

output <- summary_stat(gibbs_samples, burnin, num_samples, num_sites, all_time)
latex_formating(output, folder_name)

cat(paste0("Done with GMH run. See ", folder_name, ".txt for parameter estimates in LaTeX formatting.\n"))
cat("The auto-regressive and spatial process parameters are averaged.\n")
cat("Load in Output/pref_samp_GMH_results.RData and view output for all parameter estimates.\n")
cat("Run Time:", run_time, units(run_time), "\n\n")

##-------------------------------- GMH Prediction ------------------------------
cat("Starting to construct imputed surfaces.\n")
start_time <- Sys.time()
thin_size = 10
kept_samples <- seq(burnin, 1500, by = thin_size)
num_kept_samples <- length(kept_samples)

t_mat <- cbind(1, time_values, time_values_sq)
n_new <- nrow(pred_points)
n_total <- num_sites + n_new

dist_matrix_new <- st_distance(pred_points)/1000
sites_proj <- st_transform(sites, crs = 3857)/1000 # transform coordinates to km's using conversion to Mercator project (standard crs for web mapping: https://epsg.io/3857)
new_sites_proj <- st_transform(st_as_sfc(pred_points), crs = 3857)/1000 # transform coordinates to km's using conversion to Mercator project (standard crs for web mapping: https://epsg.io/3857)
dist_matrix_cross <- fields::rdist(st_coordinates(sites_proj), st_coordinates(new_sites_proj))
dist_matrix_full <- rbind(cbind(units::drop_units(dist_matrix), dist_matrix_cross),
                          cbind(t(dist_matrix_cross), units::drop_units(dist_matrix_new)))

# do in parallel
num_cores <- min(100, detectCores()-2)
cl <- makeCluster(num_cores)

clusterExport(cl, varlist = c("kept_samples", "num_sites", "n_new", "n_total", "all_time",
                              "dist_matrix_full", "t_mat", "time_values", "time_values_sq",
                              "gibbs_samples", "Matern_covar", "rmvnorm"))

# Run in parallel
pred_list <- parLapply(cl, kept_samples, function(i){
  library(mvtnorm)
  library(Matrix)
  # extract parameters for iteration i
  gamma <- gibbs_samples$Theta_samples[i,1:3]
  sigma_2_epsilon <- gibbs_samples$sigma_2_epsilon_samples[i]
  sigma_2 <- gibbs_samples$sigma_2_samples[i,]
  p <- gibbs_samples$p_samples[i,]

  # calculate covariance matrix with pairwise distances between observed and new sites
  covar_mat <- Matern_covar(sigma_2, p, dist_matrix_full)

  beta_temp <- matrix(NA, ncol = 3, nrow = n_new)

  for(k in 1:3){
    idx_start <- (k - 1) * n_total + 1
    idx_end   <- k * n_total

    beta_k <- gibbs_samples$Theta_samples[i, (4+(k-1)*num_sites):(3+k*num_sites)]
    covar_mat_k <- covar_mat[idx_start:idx_end, idx_start:idx_end]

    # partition covariance matrix
    covar_obs_k <- covar_mat_k[1:num_sites, 1:num_sites]
    covar_cross_k <- covar_mat_k[1:num_sites, (num_sites + 1):n_total]
    covar_new_k  <- covar_mat_k[(num_sites + 1):n_total, (num_sites + 1):n_total]

    # spatial weights
    w <- t(solve(covar_obs_k, covar_cross_k))

    # conditional mean and variance
    beta_mean_k <- w%*%beta_k

    temp <- rmvnorm(1, mean = beta_mean_k, sigma = as.matrix(covar_new_k))

    beta_temp[,k] <- temp
  }

  # calculate coefficients for new sites
  fixed_eff_traj <- gamma[1] + time_values*gamma[2] + time_values_sq*gamma[3]
  spatial_eff_traj <- t_mat %*% t(beta_temp)

  mu_matrix <- matrix(fixed_eff_traj, nrow = all_time, ncol = n_new, byrow = FALSE) + spatial_eff_traj

  y_pred_m <- matrix(rnorm(all_time * n_new, mean = mu_matrix, sd = sqrt(sigma_2_epsilon)), nrow = all_time, ncol = n_new)
  return(y_pred_m)
})

# Combine results into a single data frame
pred_matrix <- simplify2array(pred_list)

# Stop cluster
stopCluster(cl)

# close all connections and clear garbage
closeAllConnections()
gc()

# average predictive posterior samples
## row = all time points for one site, site determined by geometry column
mean_pred_matrix <- cbind(pred_points, t(apply(pred_matrix, c(1, 2), mean)))
end_time <- Sys.time()
run_time <- end_time - start_time

county_pred <- county_boundaries %>%
  st_join(mean_pred_matrix) %>%
  group_by(COUNTYFP) %>%
  summarize(across(12:(last_col()-1), ~mean(.x)))
colnames(county_pred) <- c("COUNTYFPS", as.character(as.Date(start_date:end_date)), "geometry")

cat("Done constructing imputed surfaces.\n")
cat("Run Time:", run_time, units(run_time), "\n\n")

##-------------------------------- Output --------------------------------------
save(gibbs_samples, run_time, output, mean_pred_matrix, county_pred,
     file = "Output/pref_samp_GMH_results.RData")
cat("Saved objects in Output/pref_samp_GMH_results.RData\n")

