##-------------------------------- Info ----------------------------------------
## Emma Glackin
## Preferential Sampling Workflow - INLA
## 10/27/2026
## R-version: 4.5.3

##-------------------------------- Constants -----------------------------------
# establish model
joint_model <- y ~ -1 +
  gamma_0 +
  gamma_1 + 
  gamma_2 +
  f(beta_0, model = spde_beta_0) + 
  f(beta_1, model = spde_beta_1) + 
  f(beta_2, model = spde_beta_2) + 
  alpha_00 + 
  alpha_01 + 
  alpha_1 + 
  alpha_2 +
  alpha_rep + 
  alpha_ret + 
  f(d_beta_0, copy = "beta_0", fixed = FALSE, 
    hyper = list(theta = list(prior = "normal", param = c(0, 0.01)))) +  
  # Shared spatial fields 1 & 2: copy the exact same d parameter from d_beta_0
  f(d_beta_1, copy = "beta_1", same.as = "d_beta_0") +
  f(d_beta_2, copy = "beta_2", same.as = "d_beta_0") +
  f(beta_0_star, model = spde_beta_0_star) +
  f(beta_1_star, model = "ar1",
    hyper=list(theta1=list(prior = "loggamma", param = c(1, 1)),
               theta2=list(prior = "normal", param = c(0, 1)))) # using precision 

num_samples <- 5000
burnin <- 0

# spatial grid, roughly 22km x 22km cells
pred_points <- st_make_grid(rect_poly,
                            cellsize = c(0.2, 0.2),
                            what = "centers") %>%
  st_sf()

latexname <- c("$\\gamma_0$", "$\\gamma_1$", "$\\gamma_2$", "$\\alpha_{0,0}$",
               "$\\alpha_{0,1}$", "$\\alpha_1$", "$\\alpha_2$", "$\\alpha_{rep}$",
               "$\\alpha_{ret}$", "$p_0$", "$p_1$", "$p_2$", "$p_R$", "$p_a$",
               "$\\sigma_0^2$", "$\\sigma_1^2$", "$\\sigma_2^2$", "$\\sigma_R^2$",
               "$\\sigma_a^2$", "$\\sigma_\\epsilon^2$", "$d$", "$\\beta_0(s)$",
               "$\\beta_1(s)$", "$\\beta_2(s)$", "$\\beta_0^*(s)$", "$\\beta_1^*(s)$")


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

# build INLA data stack (observation, site-selection, prediction)
INLA_stack <- function(dist_matrix, R, modeling_mat, sites, sigma_0, all_time, 
                       num_sites, km_range, obs_mat, grid_points){
  
  # variable for PC prior to match Gibbs Sampler
  eta <- units::drop_units(median(dist_matrix))
  p_0 <- eta / 5 
  
  # establish spde and mesh for PC prior
  sites_proj <- st_transform(sites, crs = 3857)/1000 # transform coordinates to km's using conversion to Mercator project (standard crs for web mapping: https://epsg.io/3857)
  boundary <- fm_nonconvex_hull(sites_proj)
  mesh <- fm_mesh_2d_inla(boundary = boundary,
                          max.edge = c(p_0/2, p_0*2), 
                          cutoff = p_0/2,                  
                          offset = c(p_0/2, p_0*2))
  
  spde_beta <- inla.spde2.pcmatern(
    mesh = mesh, 
    prior.range = c(p_0, 0.05),     # Prob(range < p_0) = 0.05
    prior.sigma = c(sigma_0, 0.05),  # Prob(sigma > sigma_0) = 0.05
    constr = TRUE # applies integrate to zero constraint
  )
  
  # build data stacks
  Y <- obs_mat[,1] %>%
    st_drop_geometry()
  
  obs_coords <- st_transform(obs_mat$geometry, crs = 3857)/1000
  time_pts <- as.numeric(unlist(modeling_mat[,4]))
  scaled_time_pts <- scale((1:all_time)/all_time, center = TRUE, scale = FALSE)
  
  pred_geom <- st_transform(grid_points$geometry, crs = 3857)/1000
  pred_coords <- pred_geom[rep(1:nrow(grid_points), times = all_time)]
  pred_time_pts <- as.numeric(rep(scaled_time_pts, each = nrow(grid_points)))
  
  Y_sitesel <- as.matrix(as.vector(t(R))) # make matrix into time stacked vector
  colnames(Y_sitesel) <- "indic"
  
  site_idx <- rep(1:num_sites, all_time)
  time_idx <- rep(scaled_time_pts, each = num_sites)
  lag_idx <- c(scaled_time_pts[1], scaled_time_pts[1:(all_time-1)])
  time_lag_idx <- rep(lag_idx, each = num_sites)
  
  Y_sitesel <- cbind(Y_sitesel, site_idx, time_idx, time_lag_idx)
  sitesel_coords <- sites_proj[rep(1:num_sites, all_time),]
  
  retention <- as.matrix(as.vector(t(rbind(rep(0, num_sites), R[-all_time,]))))
  
  repulsion <- matrix(0, nrow = all_time, ncol = num_sites)
  repulsion <- sapply(1:ncol(repulsion), function(column_index) {
    neighborhood(column_index, num_sites, dist_matrix, 
                 repulsion, km_range, R) 
  })
  repulsion[1,] <- 0
  repulsion <- as.matrix(as.vector(t(repulsion)))
  
  A_Theta <- inla.spde.make.A(mesh = mesh, loc = unique(obs_coords))
  A_obs <- inla.spde.make.A(mesh = mesh, loc = obs_coords)
  A_obs_1 <- A_obs*time_pts
  A_obs_2 <- A_obs*(time_pts^2)
  A_selc <- inla.spde.make.A(mesh = mesh, loc = sitesel_coords)
  A_selc_1 <- A_selc*time_lag_idx
  A_selc_2 <- A_selc*(time_lag_idx^2)
  A_pred <- inla.spde.make.A(mesh = mesh, loc = pred_coords)
  A_pred_1 <- A_pred*pred_time_pts
  A_pred_2 <- A_pred*(pred_time_pts^2)
  
  n_obs <- length(Y)
  
  stack_obs <- inla.stack(
    data = list(y = cbind(Y, NA)),
    A = list(A_obs, A_obs_1, A_obs_2, 1),
    # spatial fields
    effects = list(
      list(beta_0 = 1:mesh$n),
      list(beta_1 = 1:mesh$n),
      list(beta_2 = 1:mesh$n),
      list(gamma_0 = rep(1, n_obs), # fixed effects
           gamma_1 = time_pts, # fixed effects
           gamma_2 = time_pts^2) # fixed effects
    ),
    tag = "obs"
  )
  
  stack_siteselc <- inla.stack(
    data = list(y = cbind(NA, Y_sitesel[,1])),
    A = list(A_selc, A_selc, A_selc_1, A_selc_2, 1, 1),
    effects = list(
      list(beta_0_star = 1:mesh$n), 
      list(d_beta_0 = 1:mesh$n),
      list(d_beta_1 = 1:mesh$n),
      list(d_beta_2 = 1:mesh$n),
      list(beta_1_star = rep(1:all_time, each = num_sites)), # AR1 time effect & random effects
      list(alpha_00 = as.numeric(c(rep(1, num_sites), rep(0, num_sites*(all_time-1)))),
           alpha_01 = as.numeric(c(rep(0, num_sites), rep(1, num_sites*(all_time-1)))),
           alpha_1 = Y_sitesel[,3],
           alpha_2 = Y_sitesel[,3]^2,
           alpha_ret = retention,
           alpha_rep = repulsion)
    ),
    tag = "selc"
  )
  
  stack_pred <- inla.stack(
    data = list(y = matrix(NA, nrow = all_time*nrow(grid_points), ncol = 2)),
    A = list(A_pred, A_pred_1, A_pred_2, 1),
    effects = list(
      list(beta_0 = 1:mesh$n),
      list(beta_1 = 1:mesh$n),
      list(beta_2 = 1:mesh$n),
      list(gamma_0 = rep(1, all_time*nrow(grid_points)),
           gamma_1 = pred_time_pts,
           gamma_2 = pred_time_pts^2)
    ),
    tag = "pred"
  )
  
  joint_stack <- inla.stack(stack_obs, stack_siteselc, stack_pred)
  
  return(list(joint_stack, A_Theta, spde_beta))
}

prep_INLA_samples <- function(posterior_samples, A_Theta) {
  # Pre-compute row index lookups once from the first sample 
  # (avoids running expensive grep() operations inside the loop over all samples)
  first_latent_names <- rownames(posterior_samples[[1]]$latent)
  
  get_indices <- function(pattern) {
    grep(paste0("^", pattern), first_latent_names)
  }
  
  # Latent indices
  idx_gamma_0     <- get_indices("gamma_0:")
  idx_gamma_1     <- get_indices("gamma_1:")
  idx_gamma_2     <- get_indices("gamma_2:")
  idx_beta_0      <- get_indices("beta_0:")
  idx_beta_1      <- get_indices("beta_1:")
  idx_beta_2      <- get_indices("beta_2:")
  idx_alpha_00    <- get_indices("alpha_00:")
  idx_alpha_01    <- get_indices("alpha_01:")
  idx_alpha_1     <- get_indices("alpha_1:")
  idx_alpha_2     <- get_indices("alpha_2:")
  idx_alpha_rep   <- get_indices("alpha_rep:")
  idx_alpha_ret   <- get_indices("alpha_ret:")
  idx_beta_0_star <- get_indices("beta_0_star:")
  idx_beta_1_star <- get_indices("beta_1_star:")
  
  extract_latent_by_idx <- function(idx) {
    sapply(posterior_samples, function(x) x$latent[idx, 1])
  }
  
  extract_hyper <- function(key) {
    sapply(posterior_samples, function(x) x$hyperpar[key])
  }
  
  # Latent extractions & transformations
  gamma_0_s <- extract_latent_by_idx(idx_gamma_0)
  gamma_1_s <- extract_latent_by_idx(idx_gamma_1)
  gamma_2_s <- extract_latent_by_idx(idx_gamma_2)
  
  beta_0_s  <- t(A_Theta %*% extract_latent_by_idx(idx_beta_0))
  beta_1_s  <- t(A_Theta %*% extract_latent_by_idx(idx_beta_1))
  beta_2_s  <- t(A_Theta %*% extract_latent_by_idx(idx_beta_2))
  
  Theta_samples_mat <- cbind(gamma_0_s, gamma_1_s, gamma_2_s,
                             beta_0_s, beta_1_s, beta_2_s)
  
  alpha_00_s  <- extract_latent_by_idx(idx_alpha_00)
  alpha_01_s  <- extract_latent_by_idx(idx_alpha_01)
  alpha_1_s   <- extract_latent_by_idx(idx_alpha_1)
  alpha_2_s   <- extract_latent_by_idx(idx_alpha_2)
  alpha_rep_s <- extract_latent_by_idx(idx_alpha_rep)
  alpha_ret_s <- extract_latent_by_idx(idx_alpha_ret)
  
  alpha_samples_mat <- cbind(alpha_00_s, alpha_01_s, alpha_1_s, 
                             alpha_2_s, alpha_rep_s, alpha_ret_s)
  
  beta_0_samples_mat <- t(A_Theta %*% extract_latent_by_idx(idx_beta_0_star))
  beta_1_samples_mat <- t(extract_latent_by_idx(idx_beta_1_star))
  rownames(beta_1_samples_mat) <- NULL
  
  # Hyperparameter extractions & transformations
  d_samples_vec <- extract_hyper("Beta for d_beta_0")
  
  sigma_2_epsilon_vec <- 1 / extract_hyper("Precision for the Gaussian observations")
  
  kappa_a_samples_mat   <- extract_hyper("Precision for beta_1_star")
  p_a_samples_mat       <- extract_hyper("Rho for beta_1_star")
  sigma_2_a_samples_mat <- (1 - p_a_samples_mat^2) / kappa_a_samples_mat
  
  sigma_2_R_samples_mat <- as.matrix(extract_hyper("Stdev for beta_0_star")^2)
  p_R_samples_mat       <- as.matrix(extract_hyper("Range for beta_0_star"))
  
  sigma_2_0_samples_mat <- as.matrix(extract_hyper("Stdev for beta_0")^2)
  sigma_2_1_samples_mat <- as.matrix(extract_hyper("Stdev for beta_1")^2)
  sigma_2_2_samples_mat <- as.matrix(extract_hyper("Stdev for beta_2")^2)
  sigma_2_samples_mat   <- cbind(sigma_2_0_samples_mat, sigma_2_1_samples_mat, sigma_2_2_samples_mat)
  
  p_0_samples_mat <- as.matrix(extract_hyper("Range for beta_0"))
  p_1_samples_mat <- as.matrix(extract_hyper("Range for beta_1"))
  p_2_samples_mat <- as.matrix(extract_hyper("Range for beta_2"))
  p_samples_mat   <- cbind(p_0_samples_mat, p_1_samples_mat, p_2_samples_mat)
  
  INLA_samples <- list(
    Theta_samples           = Theta_samples_mat, 
    sigma_2_epsilon_samples = sigma_2_epsilon_vec, 
    sigma_2_samples         = sigma_2_samples_mat,
    p_samples               = p_samples_mat,
    alpha_samples           = alpha_samples_mat,
    beta_0_samples          = beta_0_samples_mat,
    d_samples               = d_samples_vec,
    sigma_2_R_samples       = sigma_2_R_samples_mat,
    p_R_samples             = p_R_samples_mat,
    beta_1_samples          = beta_1_samples_mat,
    sigma_2_a_samples       = sigma_2_a_samples_mat,
    p_a_samples             = p_a_samples_mat
  )
  
  return(INLA_samples)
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

latex_formating <- function(inla_samps, folder_name) {
  
  keep <- inla_samps[1:21,]
  keep <- rbind(keep[19:21,],keep[13:18,],keep[1:3,],keep[10,],keep[12,],keep[4:6,],keep[9,],keep[11,],keep[7,],keep[8,])
  keep <- rbind(keep, colMeans(inla_samps[rownames(inla_samps)=="beta_0",,drop = FALSE]))
  keep <- rbind(keep, colMeans(inla_samps[rownames(inla_samps)=="beta_1",,drop = FALSE]))
  keep <- rbind(keep, colMeans(inla_samps[rownames(inla_samps)=="beta_2",,drop = FALSE]))
  keep <- rbind(keep, colMeans(inla_samps[rownames(inla_samps)=="beta_0*",,drop = FALSE]))
  keep2 <- rbind(keep, colMeans(inla_samps[rownames(inla_samps)=="beta_1*",,drop = FALSE]))
  keep_inla <- apply(keep2[, 1:6], c(1, 2), format_with_conditional_digits)
  
  formated_table <- cbind(latexname, "&", keep_inla[,1], "&", keep_inla[,2], "&",
                          keep_inla[,3], "&", keep_inla[,4], "&", keep_inla[,5], "&",
                          keep_inla[,6], "\\\\")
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
base::load("Output/pref_samp_data.RData")

##-------------------------------- Data Manipulation ---------------------------
state_abbrv <- state.abb[match(state, state.name)]

start_date <- min(Study_Region_Air_Pollution$Date.Local)
end_date <- max(Study_Region_Air_Pollution$Date.Local)
all_time <- as.numeric(end_date - start_date + 1)

temp <- toupper(pollutant)
if(temp == "OZONE"){
  pollutant <- tolower(pollutant)
}

var_name <- paste0(pollutant, ".Arithmetic.Mean")

# Pre-allocate matrix for speed
modeling_time <- matrix(0, nrow = all_time * num_sites, 5 + 3*num_sites) 
time_values <- scale((1:all_time)/all_time, center = TRUE, scale = FALSE)
time_values_sq <- time_values^2

# Build the matrix directly
for (j in 1:num_sites) {
  temp_block <- matrix(0, nrow = all_time, ncol = 5 + 3 * num_sites)
  
  # Columns for the repeated site-specific values
  temp_block[, (1:2)] <- cbind(j, 1:all_time) # site_num, time
  temp_block[, (3:5)] <- cbind(1, time_values, time_values_sq) # gamma
  temp_block[, 5 + 1 + (j - 1)] <- 1 # beta_0
  temp_block[, 5 + 1 + (j - 1) + num_sites] <- time_values # beta_1
  temp_block[, 5 + 1 + (j - 1) + 2*num_sites ] <- time_values_sq # beta_2
  
  # Copy to final matrix
  start_row <- (j - 1) * all_time + 1
  end_row <- j * all_time
  modeling_time[start_row:end_row, ] <- temp_block
  
}

colnames(modeling_time) <- c("site_num", "time", 1:(ncol(modeling_time)-2))
modeling_time <- time %>%
  left_join(as.data.frame(modeling_time), by = c("site_num", "time"), 
            relationship = "many-to-many")

# measurement indicator per site and time point
R <- matrix(0, nrow = all_time, ncol = num_sites)
coords <- as.matrix(modeling_time[,c("time", "site_num")])
R[coords] <- 1

dist_matrix <- st_distance(sites)/1000 # distance in km

##-------------------------------- INLA Run ------------------------------------
folder_name <- paste0("Output/", state_abbrv, "_", pollutant, "_INLA")

cat("Building INLA data stack.\n\n")
INLA_items <- INLA_stack(dist_matrix, R, modeling_time, sites, 3, all_time,
                         num_sites, km_range, P1, pred_points)
joint_stack <- INLA_items[[1]]
A_Theta <- INLA_items[[2]]
spde_beta_0 <- INLA_items[[3]]
spde_beta_1 <- INLA_items[[3]]
spde_beta_2 <- INLA_items[[3]]
spde_beta_0_star <- INLA_items[[3]]

cat("Starting model fitting.\n")

start_time <- Sys.time()
fitted_model <- inla(joint_model,
                family = c("gaussian", "binomial"), # distribution per process
                data = inla.stack.data(joint_stack),
                Ntrials = 1, # force Bernoulli from binomial class
                control.fixed = list(mean = 0, prec = 0.01),
                control.predictor = list(A = inla.stack.A(joint_stack), 
                                         compute = TRUE,
                                         link = c(rep(1, nrow(P1)),
                                                  rep(2, num_sites*all_time),
                                                  rep(1, nrow(pred_points)*all_time))),
                control.family = list(
                  list(hyper = list(theta = list(prior = "loggamma", param = c(1, 0.00005)))), # For Gaussian obs prec
                  list() # Default for Binomial
                ),
                control.inla = list(
                  strategy = "laplace",
                  int.strategy = "ccd", # central composite design
                  interpolator = "ccd", # numerical integration algorithm
                  fast = FALSE), # ensure use of conditional mode
                control.compute = list(config = TRUE),
                verbose = FALSE)

# generate samples from posterior to calculate joint posterior param estimates
results_samples <- inla.posterior.sample(n = num_samples, fitted_model)
end_time <- Sys.time()

run_time <- end_time - start_time

# sample output
formated_samples <- prep_INLA_samples(results_samples, A_Theta)
output <- summary_stat(formated_samples, burnin, num_samples, num_sites, all_time)
latex_formating(output, folder_name)

cat(paste0("Done with INLA. See ", folder_name, ".txt for parameter estimates in LaTeX formatting.\n"))
cat("The auto-regressive and spatial process parameters are averaged.\n")
cat("Load in Output/pref_samp_INLA_results.RData and view output for all parameter estimates.\n")
cat("Run Time:", run_time, units(run_time), "\n\n")

##-------------------------------- INLA Prediction -----------------------------
cat("Starting to construct imputed surfaces.\n")

pred_indices <- inla.stack.index(joint_stack, "pred")$data
mat <- matrix(fitted_model$summary.fitted.values[pred_indices, ]$mean, nrow = nrow(pred_points))

mean_pred_matrix <- cbind(pred_points, as.data.frame(mat))

county_pred <- county_boundaries %>%
  st_join(mean_pred_matrix) %>%
  group_by(COUNTYFP) %>%
  summarize(across(12:(last_col()-1), ~mean(.x)))
colnames(county_pred) <- c("COUNTYFPS", as.character(as.Date(start_date:end_date)), "geometry")

cat("Done constructing imputed surfaces.\n\n")

##-------------------------------- Output --------------------------------------
save(results_samples, formated_samples, output, run_time, 
     mean_pred_matrix, county_pred, file = "Output/pref_samp_INLA_results.RData")
cat("Saved objects in Output/pref_samp_INLA_results.RData\n")
