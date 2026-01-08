### Input Parameters --------------------------------------------
alpha_add = 0.5
alpha_target = 0.234
theta_prior = 2
sigma_prior = 0.0001
beta_params = estimate_Beta_params(mu=0.8, var=0.01)

eta <- 1e-45
eta <- 0.99
eta <- 0
eta <- 0.1
eta <- 0.5
log(eta)

# expert partition -------------------------------------------
# rho_0 = c(3,2,3,1,1)
# rvec = rho_to_r(rho_0)
# rvec = c(rvec,1) # adding last node which is always cpn
# p = sum(rho_0)

# or
expert_cpn_nodes <- c(4, 6, 9, 13, 18, 22, 28, 33,40)
rho_0 <- c(expert_cpn_nodes[1], diff(expert_cpn_nodes))
rho_0
rvec = c(rho_to_r(rho_0),1)
p = sum(rho_0)
p

adaptation_step = 1/(10*p)

### expert cpns
# Endpoints = cumulative sums of rho_0
endpoints = cumsum(rho_0)
# Internal endpoints (exclude last, always 1)
internal_endpoints = endpoints[-length(endpoints)]

### Initial Values ------------------------------------------------
# G <- matrix(0, p, p)
# G[upper.tri(G)] <- rbinom(p*(p-1)/2, size = 1, prob = 0.5)
# G <- G + t(G)
# G %>% diag()
# G
# load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/initialization_values_h_from_Posterior.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_last_iter.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/graph_experts.RData")

# # the following is commented because it is already saved with good initial quantities (see below the load)
# # Omega and G_experts are from script: "Simulate Betas and Check Graph.R"
# initialization_values_h = set_initialization_h(
#   Beta          = chains_last_iter$Beta[[1]],
#   mu            = chains_last_iter$mu[[1]],
#   tau_eps       = chains_last_iter$tau_eps[[1]],
#   K             = Omega, # matrix(0,p,p),
#   G             = G_experts, # matrix(0,p,p),
#   z             = chains_last_iter$z[[1]], 
#   rho           = chains_last_iter$rho[[1]],#rho0,
#   a_sigma       = 1,
#   b_sigma       = 1,
#   c_sigma       = 1,
#   d_sigma       = 1,
#   c_theta       = 1,#a_theta,
#   d_theta       = 1,#b_theta,
#   sigma         = chains_last_iter$sigma[[1]],
#   theta         = chains_last_iter$theta[[1]],
#   weights_a0    = rep(1,p-1),
#   weights_d0    = rep(1,p-1),
#   total_weights = 1, # 0,
#   total_K       = 1 * Omega, # matrix(0,p,p),
#   total_graphs  = 1 * G_experts, # matrix(0,p,p),
#   graph_start   = G_experts, # NULL,
#   graph_density = 0.8, # 0.8 original, 0.2 and 0.5 tried for sensitivity
#   beta_sig2     = 0.01, # 0.01 original, 0.01 and 0.05 tried for sensitivity
#   d             = 3,
#   gamma         = c(rep(0,p-1),1)
# )

# save(initialization_values_h, file = "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/initialization_values_h.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/initialization_values_h.RData")

last_plinks = initialization_values_h$G
bfdr_select = BFDR_selection(last_plinks, tol = seq(0.1, 1, by = 0.001))
bfdr_select$best_treshold
G_est = bfdr_select$best_truncated_graph
par(mfrow=c(1,1))
ACheatmap(
  G_est,
  use_x11_device = F,
  horizontal = F,
  main = "Initialization Graph",
  center_value = NULL,
  col.upper = "darkred",
  col.center = "grey50",
  col.lower = "white"
)


# gamma and rho iter t-1 ------------------------------------------
# partition 
#rho_updated <- c(5,4,1)
#rho_updated <- c(4,1,1,2,2)
# rho_updated <- p

rho_0                      # expert partition
rho_updated <- c(3,3,29,5) # iter t-1
rho_updated <- c(4,2,3,4,5,4,6,5,7) # iter t-1

rvec_current = rho_to_r(rho_updated)
rvec_current = c(rvec_current,1) # adding last node which is always cpn

# gamma 
gamma = c(rep(0, p-1),1) 
gamma[internal_endpoints] = rbinom(length(internal_endpoints), 1, eta) # iter t-1

# weights 
# Example weight vectors
wa = rep(1, p)
wd = rep(1, p)

rvec          # r from expert
rvec_current  # r iter t-1

# only expert nodes can be one:
gamma
rvec
which(gamma==1)  
expert_cpn_nodes

# gamma update ------------------------------------------------------------
# from # END UPDATE PARTITION go here
rvec_current = rho_to_r(rho_updated)
rvec_current = c(rvec_current,1) # adding last node which is always cpn
gamma_updated_list <- update_gamma_h_optimized(rvec = rvec, 
                                          rvec_current = rvec_current, 
                                          endpoints = internal_endpoints, 
                                          modify_endpoint = F, 
                                          gamma = gamma, 
                                          eta = eta, 
                                          theta = 2, sigma = 0.0001)
gamma_updated_list$diagnostics
gamma_updated = gamma_updated_list$gamma_updated
gamma
gamma_updated
for(node in internal_endpoints){
  node_chr <- as.character(node)
  print(gamma_updated_list$diagnostics[node_chr]) 
  cat("Press enter to continue to the next plot (or type 'quit' to exit): ")
  input <- readline()
  if (tolower(input) == "quit") {
    break
  }
}

#gamma_updated=c(0,0,0,0,1,0,0,1,0,1)
# END UPDATE GAMMA

# partition update --------------------------------------------------------
### Split rho_current, wa, wd by subgroups defined by gamma
#rho_0_list = split_by_gamma(rho_0, gamma)
rho_current_list = split_by_gamma(rho_updated, gamma_updated)
wa_list  = split_weights_by_gamma(wa, gamma_updated)
wd_list  = split_weights_by_gamma(wd, gamma_updated)

H = sum(gamma_updated) # number of subgroups
H == length(rho_current_list)   # number of subgroups

# Drop final position in wa_H, wd_H 
wa_list[[H]] = wa_list[[H]][-length(wa_list[[H]])]
wd_list[[H]] = wd_list[[H]][-length(wd_list[[H]])]

# cat("\nRHO_0 LIST:\n"); print(rho_0_list)
# cat("\nRHO_current LIST:\n"); print(rho_current_list)
# cat("\nWA LIST:\n");  print(wa_list)
# cat("\nWD LIST:\n");  print(wd_list)


# for(iteration in 1:n_iter_){ t_over_p=iteration/p }
rho_list_updated <- vector("list", H)
wa_h_updated <- vector("list", H)
wd_h_updated <- vector("list", H)
# h=1
# h / t_over_p
t_over_p = 1/40
for(h in 1:H){
  rho_h = rho_current_list[[h]]
  wa_h  = wa_list[[h]]
  wd_h  = wd_list[[h]]
  
  uph = update_partition_h(
    rho_h, alpha_add, wa_h, wd_h,
    theta_prior, sigma_prior,
    G, beta_params, h = h, H = H)
  
  if( T && uph$accepted){ # T is for modify weights in initial settings
    if(uph$choose_add){
      wa_h = update_weight(
        weights = wa_h,
        uph$candidate,
        adaptation_step,
        t_over_p,
        alpha_add,
        alpha_target
      )
    } else {
      wd_h = update_weight(
        weights = wa_h,
        uph$candidate,
        adaptation_step,
        t_over_p,
        1-alpha_add,
        alpha_target
      )
      
    }
  } # end weights update
  
  rho_list_updated[[h]] = uph$rho_updated
  wa_h_updated[[h]] = wa_h 
  wd_h_updated[[h]] = wd_h
}

wa <- unlist(wa_h_updated)
wa = c(wa,1)
wd <- unlist(wd_h_updated)
wd = c(wd,1)
rho_updated <- unlist(rho_list_updated)
rho_0
# unlist(rho_current_list) same as next
# r_to_rho(rvec_current) # old
# rho_updated # updated
# wa
# wd
# END UPDATE PARTITION, go to UPDATE GAMMA

cat("\nRHO_0:\n"); print(rho_0)
cat("\nRHO_current LIST:\n"); print(unlist(rho_current_list))
cat("\nRHO_updated LIST:\n"); print(unlist(rho_list_updated))
cat("\nWA LIST:\n");  print(wa)
cat("\nWD LIST:\n");  print(wd)


# mcmc try ----------------------------------------------------------------
run_mcmc_partition_gamma <- function(
    n_iter,                # number of MCMC iterations
    rho_0,                 # initial expert partition
    rho_updated,           # initial current partition
    eta = 0.5,             # prior probability for gamma
    theta_prior = 2,
    sigma_prior = 0.0001,
    alpha_add = 0.5,
    alpha_target = 0.234,
    mu_beta = 0.8,
    var_beta = 0.01,
    G,
    adaptation_step
) {
  # Initialize
  p <- sum(rho_0)
  rvec <- c(rho_to_r(rho_0), 1)  # rvec with last node as changepoint
  internal_endpoints <- cumsum(rho_0)[-length(rho_0)]
  
  # Initial gamma
  gamma <- c(rep(0, p-1), 1)
  gamma[internal_endpoints] <- rbinom(length(internal_endpoints), 1, eta)
  
  # Initial weights
  wa <- rep(1, p)
  wd <- rep(1, p)
  
  # Prepare beta parameters
  beta_params <- estimate_Beta_params(mu = mu_beta, var = var_beta)
  
  # Storage
  gamma_chain <- matrix(0, n_iter, p)
  rho_chain <- vector("list", n_iter)
  wa_chain <- vector("list", n_iter)
  wd_chain <- vector("list", n_iter)
  
  # Store partition update info
  partition_update_info <- vector("list", n_iter)
  
  adaptation_step <- 1/(10*p)
  
  for(iter in 1:n_iter){
    print(paste0('iter number: ', iter))
    t_over_p <- iter / p
    
    # --- 1. Update gamma ---
    rvec_current <- c(rho_to_r(rho_updated), 1)
    gamma_list <- update_gamma_h_optimized(
      rvec = rvec,
      rvec_current = rvec_current,
      endpoints = internal_endpoints,
      modify_endpoint = FALSE,
      gamma = gamma,
      eta = eta,
      theta = theta_prior,
      sigma = sigma_prior
    )
    gamma = gamma_list$gamma_updated
    print(paste0('Update gamma done'))
    print(gamma)
    
    # --- 2. Update partition ---
    # Split rho, wa, wd by current gamma
    rho_current_list <- split_by_gamma(rho_updated, gamma)
    wa_list <- split_weights_by_gamma(wa, gamma)
    wd_list <- split_weights_by_gamma(wd, gamma)
    
    H <- length(rho_current_list)
    if(!sum(gamma)==H){print('SUM(GAMMA) DIFFERENT FROM LENGTH OF RHO CURRENT')}
    # Drop last position from wa_list[[H]] and wd_list[[H]]
    wa_list[[H]] <- wa_list[[H]][-length(wa_list[[H]])]
    wd_list[[H]] <- wd_list[[H]][-length(wd_list[[H]])]
    
    # Storage for this iteration
    rho_list_updated <- vector("list", H)
    wa_h_updated <- vector("list", H)
    wd_h_updated <- vector("list", H)
    iter_partition_info <- vector("list", H)
    
    for(h in 1:H){
      rho_h <- rho_current_list[[h]]
      wa_h <- wa_list[[h]]
      wd_h <- wd_list[[h]]
      
      uph <- update_partition_h(
        rho_h, alpha_add, wa_h, wd_h,
        theta_prior, sigma_prior,
        G, beta_params, h = h, H = H
      )
      print(paste0('add: ', uph$choose_add))
      
      # Update weights if accepted
      if(uph$accepted){
        if(uph$choose_add){
          wa_h <- update_weight(
            weights = wa_h,
            uph$candidate,
            adaptation_step,
            t_over_p,
            alpha_add,
            alpha_target
          )
        } else {
          wd_h <- update_weight(
            weights = wd_h,
            uph$candidate,
            adaptation_step,
            t_over_p,
            1 - alpha_add,
            alpha_target
          )
        }
      }
      
      rho_list_updated[[h]] <- uph$rho_updated
      wa_h_updated[[h]] <- wa_h
      wd_h_updated[[h]] <- wd_h
      
      print(paste0('Update partition done for h = ', h))
      
      
      # Store partition update info per subgroup
      iter_partition_info[[h]] <- list(
        accepted = uph$accepted,
        choose_add = uph$choose_add,
        candidate = uph$candidate
      )
    }
    print(paste0('Update partition for all h done'))
  
    # Combine updated lists
    rho_updated <- unlist(rho_list_updated)
    wa <- c(unlist(wa_h_updated), 1)
    wd <- c(unlist(wd_h_updated), 1)
    
    print('Partition: ');    print(rho_updated)
    print('wa: ');    print(wa)
    print('wd: ');    print(wd)
    # iter_partition_info and patition_info -----------------------------------
    
    # Save iteration
    gamma_chain[iter, ] <- gamma
    rho_chain[[iter]] <- rho_updated
    wa_chain[[iter]] <- wa
    wd_chain[[iter]] <- wd
    partition_update_info[[iter]] <- iter_partition_info
  }
  
  return(list(
    gamma_chain = gamma_chain,
    rho_chain = rho_chain,
    wa_chain = wa_chain,
    wd_chain = wd_chain,
    partition_update_info = partition_update_info
  ))
}

n_iter <- 500
mcmc_result <- run_mcmc_partition_gamma(
  n_iter = n_iter,
  rho_0 = rho_0,
  rho_updated = p,
  eta = 0.1,
  theta_prior = 2,
  sigma_prior = 0.0001,
  alpha_add = 0.5,
  alpha_target = 0.234,
  mu_beta = 0.8,
  var_beta = 0.01,
  G = G,
  adaptation_step = 1/p
)

# Inspect gamma chain
head(mcmc_result$gamma_chain)
tail(mcmc_result$gamma_chain)
# Inspect rho chain
head(mcmc_result$rho_chain)
tail(mcmc_result$rho_chain)
# Inspect weoghts
head(mcmc_result$wa_chain)
head(mcmc_result$wd_chain)


# Inspect partition update info of first iteration
mcmc_result$partition_update_info[[1]]

# Viz
rho_stats <- tibble(
  iter = 1:length(mcmc_result$rho_chain),
  H = sapply(mcmc_result$rho_chain, length)
)
ggplot(rho_stats, aes(x=iter, y=H)) +
  geom_line() +
  theme_minimal() +
  labs(title="Trace Plot: Number of Segments H",
       x="Iteration", y="H")

gamma_df <- as.data.frame(mcmc_result$gamma_chain)
gamma_df$iter <- 1:nrow(gamma_df)
gamma_long <- gamma_df %>%
  pivot_longer(-iter, names_to = "position", values_to = "gamma") %>%
  mutate(position = as.numeric(gsub("V","",position)))
ggplot(gamma_long, aes(x = position, y = iter, fill = factor(gamma))) +
  geom_tile() +
  scale_fill_manual(values = c("0" = "white", "1" = "black")) +
  scale_y_reverse() +
  scale_x_continuous(breaks = seq(1,p,1)) +
  labs(title = "Gamma Chain Heatmap",
       x = "Position j",
       y = "Iteration",
       fill = "γ_j") +
  theme_minimal()





##

# PUREES try ------------------------------------------------------------
# 1) Run initial things on purees_data_Tesi25.R until initialization_values.
# 2) Before running from here on, run the functions in section # FUNCTIONS 
#    of this script
# load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_last_iter.RData")
# load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/graph_experts.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/initialization_values_h.RData")

expert_cpn_nodes <- c(4, 6, 9, 13, 18, 22, 28, 33,40)
rho_0 <- c(expert_cpn_nodes[1], diff(expert_cpn_nodes))
rho_0
sum(rho_0)

# this:
initialization_values_h

# or this if want to run long:
# initialization_values_h = set_initialization_h(
#   Beta          = matrix(rnorm(n=p*n), nrow = p, ncol = n),
#   mu            = rnorm(n=p),
#   tau_eps       = 100,
#   K             = matrix(0,p,p),
#   G             = matrix(0,p,p),
#   z             = rep(1,p),
#   rho           = p,
#   # rho           = rho_0, #rho0
#   a_sigma       = 1,
#   b_sigma       = 1,
#   c_sigma       = 1,
#   d_sigma       = 1,
#   c_theta       = 1,#a_theta,
#   d_theta       = 1,#b_theta,
#   sigma         = 0.0001,
#   theta         = 2,
#   weights_a     = rep(1,p-1),
#   weights_d     = rep(1,p-1),
#   total_weights = 0,
#   total_K       = matrix(0,p,p),
#   total_graphs  = matrix(0,p,p),
#   graph_start   = NULL,
#   graph_density = 0.8, # 0.8 original, 0.2 and 0.5 tried for sensitivity
#   beta_sig2     = 0.01, # 0.01 original, 0.01 and 0.05 tried for sensitivity
#   d             = 3,
#   gamma         = c(rep(0,p-1),1)
# )

# Set the number of iterations and burn-in
niter   <- 20000
burn_in <- 5000
eta = 0.9999
tictoc::tic()
chains = Gibbs_sampler_update_h(
  set_UpdateParamsGSL_list,
  niter, 
  initialization_values_h,
  alpha_target           = 0.234,
  alpha_add              = 0.5,
  adaptation_step        = 1/(10*p),
  seed                   = 22111996,
  update_sigma_prior     = T, #T or F,
  update_theta_prior     = T, #T or F,
  update_weights         = TRUE,
  update_partition       = TRUE,
  update_graph           = TRUE,
  perform_shuffle        = TRUE,
  update_gamma           = T,
  rho_0                  = rho_0,
  eta                    = eta, # if sample_eta = T then this is initialization
  compute_partition_update_info  = T,
  sample_eta = F
)
tictoc::toc()
beepr::beep()

# # 
# save(chains,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_.RData")

expert_cpn_nodes <- c(4, 6, 9, 13, 18, 22, 28, 33,40)
for(iterations in 1:niter){
  if(sum(chains$gamma[[iterations]][-expert_cpn_nodes]==1)>0){
    print(paste0('Iteration n. ', iterations, ' has gammas that are 1 where not allowed'))
  }
  # if(sum(chains$gamma[[iterations]][expert_cpn_nodes]==1)>8){
  #   print(paste0('Iteration n. ', iterations, ' has lots of gamma=1'))
  # }
}

gamma_df <- as.data.frame(chains$gamma)
gamma_df$iter <- 1:nrow(gamma_df)
n_gamma_cols <- ncol(gamma_df) - 1
n_gamma_cols==niter # must be T
colnames(gamma_df)[1:n_gamma_cols] <- paste0("V", 1:n_gamma_cols)
gamma_long <- gamma_df %>%
  pivot_longer(cols = starts_with("V"),
               names_to = "position",
               values_to = "gamma") %>%
  mutate(position = as.numeric(sub("V","", position)))
ggplot(gamma_long, aes(x = position, y = iter, fill = factor(gamma))) +
  geom_tile() +
  scale_fill_manual(values = c("0" = "white", "1" = "black")) +
  scale_y_reverse() +
  labs(title = paste0("Gamma Chain Heatmap, eta = ", eta),
       x = "iteration",
       y = "Position j",
       fill = "γ_j") +
  theme_minimal()

chains$eta %>% unlist() %>% hist(main = paste0('Histogram of sampled eta'))
sum(chains$eta %>% unlist() >= 0.5 ) / niter
sum(chains$eta %>% unlist() <= 0.5 ) / niter
sum(chains$eta %>% unlist() <= 0.4 ) / niter
sum(chains$eta %>% unlist() <= 0.3 ) / niter
sum(chains$eta %>% unlist() <= 0.2 ) / niter
sum(chains$eta %>% unlist() <= 0.1 ) / niter
sum(chains$eta %>% unlist() <= 0.01 ) / niter
sum(chains$eta %>% unlist() <= 0.001 ) / niter
sum(chains$eta %>% unlist() <= 0.0001 ) / niter
sum(chains$eta %>% unlist() <= 0.00001 ) / niter
sum(chains$eta %>% unlist() <= 0.000001 ) / niter
sum(chains$eta %>% unlist() <= 1e-10 ) / niter
sum(chains$eta %>% unlist() <= 1e-15 ) / niter
sum(chains$eta %>% unlist() <= 1e-20 ) / niter
sum(chains$eta %>% unlist() <= 1e-40 ) / niter
sum(chains$eta %>% unlist() <= 1e-50 ) / niter
sum(chains$eta %>% unlist() <= 1e-100 ) / niter
sum(chains$eta %>% unlist() == 0 ) / niter

# Inspecting some acceptance things
chains$partition_update_info[niter]
partition_updates_all <- do.call(rbind, chains$partition_update_info[-1])
head(partition_updates_all)
tail(partition_updates_all,n=20)
sum(partition_updates_all$accepted)/length(partition_updates_all$accepted)
sum(partition_updates_all$choose_add)/length(partition_updates_all$choose_add)
table(partition_updates_all$candidate)

accepted_vec = chains$how_many_accepted %>% unlist()
H_vec = chains$H %>% unlist()

partition_updates_all$iter %>% unique() %>% length()
length(H_vec[-1])
length(accepted_vec)

accepted.tb = tibble(H = H_vec[-1], accepted = accepted_vec) %>% 
  mutate(accepted_over_subgroups = accepted/H)
accepted.tb$accepted_over_subgroups %>% round(2) %>% table()
accepted.tb$accepted_over_subgroups %>% hist()


## 1. Inspecting weights ----------------------------------------
chains$weights_a[[niter]]
chains$weights_d[[niter]]
## 2. Plot of the final Beta matrix ----------------------------------------
par(mfrow=c(1,1))
ACheatmap(
  chains$Beta[[niter]],  
  use_x11_device = F,
  horizontal = F,
  main = "Estimated Beta matrix",
  center_value = NULL,
  col.upper = "darkred",
  col.center = "orange",
  col.lower = "lightyellow"
)

## 3. Traceplots (tau_eps, mu, beta) ---------------------------------------
# tau_eps
tau_plot <- as.vector(chains$tau_eps)
tau_plot <- tau_plot[(burn_in+1):niter]
plot(ts(mcmc(tau_plot)))

# mu
mu_plot <- matrix(0, niter, p)
for(i in 1:niter){
  mu_plot[i, ] <- chains$mu[[i]]
}
par(mfrow=c(1,3))
idx = c(2,10,20)
for (i in idx) {
  plot(ts(mcmc(mu_plot[, i])), ylim=c(0.275,1.05))
}

# first element of first beta # chains$Beta[[i]] = p x n
beta1_plot <- rep(0, niter)
for(i in 1:niter){
  beta1_plot[i] <- chains$Beta[[i]][1,1]
}
# and 10th element of first beta
beta10_plot <- rep(0, niter)
for(i in 1:niter){
  beta10_plot[i] <- chains$Beta[[i]][10,1]
}

par(mfrow=c(1,2))
plot(ts(mcmc(beta1_plot)))
plot(ts(mcmc(beta10_plot)))

## 4. PYP parameters (sigma/theta) -----------------------------------------
par(mfrow=c(1,2))
plot(chains$sigma, type = "l", main = 'Sigma')
abline(h = max(chains$sigma), lty = 2, col = "red")
abline(h = min(chains$sigma), lty = 2, col = "red")

plot(chains$theta, type = "l", main = 'Theta')
abline(h = min(chains$theta), lty = 2, col = "red")
abline(h = max(chains$theta), lty = 2, col = "red")

dtheta = density(chains$theta)
plot(dtheta$x, dtheta$y, type = "l", main = 'Kernel density of theta')
dsigma = density(chains$sigma)
plot(dsigma$x, dsigma$y, type = "l", main = 'Kernel density of sigma')

# plot with prior if sigma fix
# par(mfrow=c(1,1))
# dtheta <- density(chains$theta)
# plot(dtheta$x, dtheta$y, type = "l", main = "Kernel density of theta",
#      xlab = "theta", ylab = "density"#,
#      #ylim = c(0, 2.5)
# )


# plot with prior if sigma free 
par(mfrow=c(1,2))
# theta+sigma = x ~ exp(theta+sigma)
dtheta <- density(chains$theta)
plot(dtheta$x, dtheta$y, type="l",
     main="Kernel density of theta",
     xlab="theta", ylab="density")
theta_grid <- dtheta$x
prior_vals <- numeric(length(theta_grid))
# Region A: theta < -1, then density = 0
prior_vals[theta_grid < -1] <- 0
# Region B: -1 ≤ theta ≤ 0
idx <- theta_grid >= -1 & theta_grid <= 0
th <- theta_grid[idx]
prior_vals[idx] <- exp(-th) * (exp(th) - exp(-1))
# Region C: theta > 0
idx <- theta_grid > 0
th <- theta_grid[idx]
prior_vals[idx] <- exp(-th) * (1 - exp(-1))
lines(theta_grid, prior_vals, col="red", lwd=2, lty=2)
# sigma
dsigma <- density(chains$sigma)
plot(dsigma$x, dsigma$y, type="l", 
     main="Kernel density of sigma",
     xlab="sigma", ylab="density")
# Prior for sigma: Beta(1,1) = Uniform(0,1)
sigma_grid <- c(dsigma$x,1,1.000000000000001)
prior_sigma <- dbeta(sigma_grid, 1, 1)  # equals 1 on [0,1]
lines(sigma_grid, prior_sigma, col="red", lwd=2, lty=2)

# Posterior analysis ------------------------------------------------------
## Recomputing the partition in other forms and the number of groups
rho <- chains$rho
r_cpn = do.call(rbind, lapply(chains$rho, rho_to_r))
r_cpn = cbind(r_cpn, rep(1,nrow(r_cpn)) )
dim(r_cpn) 
tail(r_cpn)
# r is a Niter x p matrix. r[,p] = 1 for each iteration
z = do.call(rbind, lapply(chains$rho, rho_to_z))
head(z)
tail(z)
num_clusters = do.call(rbind, lapply(chains$rho, length))
num_clusters = as.vector(num_clusters)

## Evolution of the number of clusters -------------------------------------
num_clusters = tail(num_clusters, niter-burn_in) # burnin

par(mfrow = c(1,1), mgp=c(1.5,0.5,0), mar = c(2.5,2.5,1,1), bty = "l")
plot(
  x = seq_along(num_clusters),
  y = num_clusters,
  type = "n",
  xlab = "Iterations",
  ylab = "# groups",
  main = " "
)
lines(x = seq_along(num_clusters), y = num_clusters)

maxK = max(num_clusters)
TabK = tabulate(num_clusters, nbins = maxK)/(niter-burn_in)
ylabels = round(seq(0, max(TabK), length.out = 5),digits = 2)

bars_names = 1:maxK
par(mfrow = c(1,1), mgp=c(2.5,0.5,0), mar = c(2,4,1,0))
# barplot( height = TabK, 
#          names.arg = bars_names, las = 2, 
#          col = "grey45", border = NA,
#          cex.names = 0.8,
#          ylim = c(0,max(TabK)*1.05),
#          main = " ", ylab = "P(M|data)", xlab = " ",
#          yaxt = "n", las = 1 )
# axis( side = 2, at = ylabels, las = 1)

par(mfrow = c(1,1), mar = c(2,2,2,1), bty = "l")
barplot(prop.table(table(num_clusters)), main = "Number of groups K")


## Sub-Groups --------------------------------------------------------------
num_subgroups = tail(chains$H, niter-burn_in)
barplot(prop.table(table(unlist(num_subgroups))), main = "Number of sub-groups H")

## Barplot of changepoints -------------------------------------------------
expert_cpn_nodes
par(mfrow = c(1,1), mar = c(2,2,2,1), bty = "l")
r_no_final = r_cpn[,1:(p-1)]
r_no_final
colSums(r_no_final)[expert_cpn_nodes]
bar_heights = colSums(r_no_final)
bar_heights_norm = colSums(r_no_final)/nrow(r_no_final)
bars_names = as.character(1:(p-1))

par(mfrow = c(1,1), mgp=c(2.5,0.5,0), mar = c(4,4,1,0))
#par(mfrow = c(1,2), mgp=c(2.5,0.5,0), mar = c(4,4,1,0))
# Nodes to highlight
expert_cpn_nodes <- c(4, 6, 9, 13, 18, 22, 28, 33)
bar_colors <- rep("grey45", length(bar_heights_norm))
bar_colors[expert_cpn_nodes] <- "red"
barplot(
  height = bar_heights_norm,
  names.arg = bars_names,
  las = 2,
  col = bar_colors,   # Use the new color vector
  border = NA,
  cex.names = 0.8,
  ylim = c(0, max(bar_heights_norm) + 0.05),
  main = " ", ylab = "Post. prob.", xlab = "Node",
  yaxt = "n", las = 1
)
axis(
  side = 2,
  at = round(seq(0, max(bar_heights_norm), length.out = 5), digits = 2),
  las = 1
)

## Best partition ----------------------------------------------------------
sim_matrix <- salso::psm(z)
heatmap(sim_matrix)
est_part = minbinder(sim_matrix)$cl #binder
#est_part = minVI(sim_matrix)$cl #VI
est_part
rho_est_part = z_to_rho(est_part)
rho_est_part
prima = (data.fd$basis$rangeval[1]+data.fd$basis$params[1])/2
ultima = (data.fd$basis$rangeval[2]+tail(data.fd$basis$params,1))/2
nodi = c(prima,data.fd$basis$params,ultima)

# Plot smoothed curves
title = paste0("Posterior curves and partition -- ",
               length(rho_est_part) ,
               " groups")
par(mfrow = c(1,1), mar = c(2,2,2,1), bty = "l")
plot.fd(data.fd[1:n,], main=title, ylim=c(-1,3))
# abline(v = nodi, lwd = 2, lty = 2)
abline(v = nodi[cumsum(rho_est_part)], lwd = 2, lty = 2, col = "red")
abline(h=0,col = "white")


# cpn the partition
cp_est <- which(diff(est_part) != 0)
cp_est
bp <- barplot(
  height = bar_heights_norm,
  names.arg = bars_names,
  las = 2,
  col = bar_colors,
  border = NA,
  cex.names = 0.8,
  ylim = c(0, max(bar_heights_norm) + 0.05),
  main = "",
  ylab = "Post. prob.",
  xlab = "Node",
  yaxt = "n"
)
axis(
  side = 2,
  at = round(seq(0, max(bar_heights_norm), length.out = 5), digits = 2),
  las = 1
)
abline(
  v = bp[cp_est] + diff(bp)[1]/2,
  col = "blue",
  lwd = 3,
  lty = 2
)

# Graph analysis ----------------------------------------------------------
# Extract last plinks
last_plinks = tail(chains$G, n=1)[[1]]
# Criterion 1 to select the threshold (should not work very well) and assign final graph
threshold = 0.92
G_est <- matrix(0,p,p)
G_est[which(last_plinks>threshold)] = 1
#Criterion 2 to select the threshold
bfdr_select = BFDR_selection(last_plinks, tol = seq(0.1, 1, by = 0.001))
# Inspect the threshold and assign final graph
bfdr_select$best_treshold
G_est = bfdr_select$best_truncated_graph
threshold = bfdr_select$best_treshold
### Plot estimated matrices
ACheatmap(
  last_plinks+diag(p),
  use_x11_device = F,
  horizontal = F,
  main = "Estimated plinks matrix",
  center_value = 0.84,
  col.upper = "darkred",
  col.center = "white",
  col.lower = "skyblue"
)

ACheatmap(
  G_est+diag(p),
  use_x11_device = F,
  horizontal = F,
  main = paste0("Estimated Graph with thershold ", threshold),
  center_value = NULL,
  col.upper = "darkred",
  col.center = "grey50",
  col.lower = "white"
)

ACheatmap(
  tail(chains$K,n=1)[[1]]-diag(diag(tail(chains$K,n=1)[[1]])),
  use_x11_device = F,
  horizontal = T,
  main = "Estimated Precision matrix",
  center_value = 0,
  col.upper = "darkred",
  col.center = "white",
  col.lower = "skyblue"
)





# check of plogis ----------------------------------------

replicate(1000, {
  lnN_ <- runif(1, -50, 50)
  lnD_ <- runif(1, -50, 50)
  abs(plogis(lnN_ - lnD_) -
        exp(lnN_)/(exp(lnN_)+exp(lnD_)))
}) %>% max() %>% round(7)

n_sim_ = 50
lnN_ = numeric(n_sim_) 
lnD_ = numeric(n_sim_) 
diff_ = numeric(n_sim_) 
plogis_ = numeric(n_sim_) 
exp_probs_ = numeric(n_sim_) 
for(i in 1:50){
  lnN_[i] <- runif(1, -5, 5)
  lnD_[i] <- runif(1, -5, 5)
  plogis_[i] <- round( plogis(lnN_[i] - lnD_[i]), 7)
  exp_probs_[i] <- round( exp(lnN_[i])/(exp(lnN_[i])+exp(lnD_[i])), 7)
  diff_[i] = round( abs(plogis(lnN_[i] - lnD_[i]) -
                          exp(lnN_[i])/(exp(lnN_[i])+exp(lnD_[i]))) , 7)
}
data.frame(plogis_, exp_probs_, diff_)

####


# FUNCTIONS ---------------------------------------------------------------

# GAMMA THINGS ------------------------------------------------------------

log_A_PY <- function(M_h, p_h, rho_h, theta, sigma) {
  
  # First part: log(n!) - log(K!)
  out <- lfactorial(p_h) - lfactorial(M_h)
  
  # Product over i=1 .. K_h-1
  if (M_h > 1) {
    out <- out + sum(log(theta + sigma * (1:(M_h - 1))))
  }
  
  # # Subtract (K_h - 1) * log((theta+1)_(p_h - 1))
  # if (M_h > 1) {
  #   out <- out - (M_h - 1) * lpochhammer(theta + 1, p_h - 1)
  # }
  
  # Subtract log((theta+1)_(p_h - 1))
  if (M_h > 1) {
    out <- out - lpochhammer(theta + 1, p_h - 1)
  }
  
  # Product over clusters
  for (n_h in rho_h) {
    out <- out + lpochhammer(1 - sigma, n_h - 1) - lfactorial(n_h)
  }
  
  return(out)
}


update_gamma_h_optimized <- function(
    rvec, rvec_current, endpoints,
    modify_endpoint = FALSE,
    gamma,
    eta,
    theta = 2,
    sigma = 0.0001
){
  
  p <- length(rvec)
  gamma_updated <- gamma
  
  # --- update endpoints if needed ---
  if (modify_endpoint) {
    rho_tmp <- r_to_rho(rvec)
    endpoints <- cumsum(rho_tmp)[-length(rho_tmp)]
  }
  
  # --- immediately force incompatible endpoints to gamma=0 ---
  incompatible <- endpoints[ rvec_current[endpoints] == 0 ]
  gamma_updated[incompatible] <- 0
  
  # --- precompute prefix sums once ---
  cs_r <- cumsum(rvec_current)
  
  # helper: fast segment sum
  seg_sum <- function(a, b) {
    if (a > b) return(0L)
    if (a == 1L) return(cs_r[b])
    cs_r[b] - cs_r[a - 1L]
  }
  
  # --- helper: fast rho computation from changepoints ---
  fast_rho <- function(a, b) {
    # a..b is a small contiguous region
    cp <- which(rvec_current[a:b] == 1)
    if (length(cp) == 0L) return( integer(0) )
    diff(c(0L, cp))
  }
  
  # diagnostics
  diag <- vector("list", length(endpoints))
  names(diag) <- endpoints
  
  # MAIN LOOP
  for (node in endpoints) {
    
    # skip nodes forced to 0
    if (gamma_updated[node] == 0 && node %in% incompatible)
      next
    
    # Case γ_j = 1  (numerator)
    gamma_mod1 <- gamma
    gamma_mod1[node] <- 1L
    gpos1 <- which(gamma_mod1 == 1L)
    
    # previous/next gamma positions
    g_before <- gpos1[gpos1 < node]
    g_after  <- gpos1[gpos1 > node]
    
    # h_minus range
    if (length(g_before) == 0L) {
      a_minus <- 1L
    } else {
      a_minus <- max(g_before) + 1L
    }
    b_minus <- node
    
    # h_plus range
    if (length(g_after) == 0L) stop("No gamma after node in numerator")
    a_plus <- node + 1L
    b_plus <- g_after[1L]
    
    # statistics
    M_minus <- seg_sum(a_minus, b_minus)
    M_plus  <- seg_sum(a_plus, b_plus)
    
    p_minus <- b_minus - a_minus + 1L
    p_plus  <- b_plus  - a_plus  + 1L
    
    rho_minus <- fast_rho(a_minus, b_minus)
    rho_plus  <- fast_rho(a_plus, b_plus)
    
    # Case γ_j = 0 (denominator)
    gamma_mod0 <- gamma
    gamma_mod0[node] <- 0L
    gpos0 <- which(gamma_mod0 == 1L)
    
    g_before0 <- gpos0[gpos0 < node]
    g_after0  <- gpos0[gpos0 > node]
    
    if (length(g_after0) == 0L) stop("No gamma after node in denominator")
    
    # low part
    if (length(g_before0) == 0L) {
      a_low <- 1L
    } else {
      a_low <- max(g_before0) + 1L
    }
    b_low <- node
    
    # high part
    a_high <- node + 1L
    b_high <- g_after0[1L]
    
    M_u <- seg_sum(a_low, b_high)
    p_u <- b_high - a_low + 1L
    rho_u <- fast_rho(a_low, b_high)
    
    # Compute log terms
    log_A_minus <- log_A_PY(M_minus, p_minus, rho_minus, theta, sigma)
    log_A_plus  <- log_A_PY(M_plus,  p_plus,  rho_plus,  theta, sigma)
    log_B_u     <- log_A_PY(M_u,     p_u,     rho_u,     theta, sigma)
    
    lnN <- log(eta)     + log_A_minus + log_A_plus
    lnD <- log(1 - eta) + log_B_u
    
    P1 <- plogis(lnN - lnD)
    
    # Gibbs update
    gamma_updated[node] <- rbinom(1L, 1L, P1)
    
    diag[[as.character(node)]] <- data.frame(
      node = node,
      lnN = lnN,
      lnD = lnD,
      num = exp(lnN),
      den = exp(lnN) + exp(lnD),
      P1 = P1,
      log_eta = log(eta),
      log_A_minus = log_A_minus,
      log_A_plus  = log_A_plus,
      log_1_min_eta = log(1 - eta),
      log_B_u     = log_B_u,
      stringsAsFactors = FALSE
    )
  }
  
  return(list(
    gamma_updated = gamma_updated,
    diagnostics = diag
  ))
}


# PARTITION THINGS --------------------------------------------------------
# split into subgroups according to gamma

split_by_gamma <- function(rho, gamma) {
  cum_sizes <- cumsum(rho)
  ends_gamma <- which(gamma == 1)
  ends_blocks <- findInterval(ends_gamma, cum_sizes)
  starts_blocks <- c(1, ends_blocks[-length(ends_blocks)] + 1)
  mapply(function(a, b) rho[a:b], starts_blocks, ends_blocks, SIMPLIFY = FALSE)
}


split_weights_by_gamma <- function(w, gamma) {
  if(length(w) != length(gamma)) stop("wa and gamma must have the same length")
  # Find the positions of gamma == 1
  cp <- which(gamma == 1)
  # Start positions: first element and one after each previous changepoint
  starts <- c(1, cp[-length(cp)] + 1)
  ends <- cp
  # Split wa into sublists
  w_list <- mapply(function(a, b) w[a:b], starts, ends, SIMPLIFY = FALSE)
  return(w_list)
}



proposal_ratio_h = function(rho_h,  
                            alpha_add,
                            wa_h,
                            wd_h,
                            choose_add,
                            h, H, p) {
  # number of innergroups in subgroup h and nodes in subgroup h
  M_h = length(rho_h)
  p_h = sum(rho_h)
  
  # indexes of the changepoints in sub-group h
  cp_indexes_h <- get_group_indexes(rho_h)
  
  # if((h==H) & (length(cp_indexes_h) == 1) & (cp_indexes_h[length(cp_indexes_h)]==p_h)){ 
  #   # if we are in the last subgroup, H, and only one node we do not update
  #   # cp_indexes_h <- cp_indexes_h[-length(cp_indexes_h)]
  #   # candidate = rho_h
  #   return(list("ratio" = NULL, "candidate" = 'last_node'))
  #   }
  
  # if(h==H && length(cp_indexes_h) == 0){ # if only one node in last sub-group
  #   # then let it a changepoint
  #   # candidate = rho_h
  #   return(list("ratio" = NULL, "candidate" = 'last_node'))
  # }
  
  # not all points can be selected for add move --> assign probability zero to those who cannot be
  wa_h_available = wa_h
  wa_h_available[cp_indexes_h] = 0
  wa_h_available_sum = sum(wa_h_available)
  
  # not all points can be selected for delete move --> assign probability zero to those who cannot be
  wd_h_available = wd_h
  wd_h_available[-cp_indexes_h] = 0
  wd_h_available_sum = sum(wd_h_available)
  
  if (choose_add) {
    draw_weights = wa_h_available
  } else {
    draw_weights = wd_h_available
  }
  
  if(
     ((cp_indexes_h[length(cp_indexes_h)]==p) & (length(draw_weights) != p)) | #rho=p and draw_weights=39
     ((h==H) & (length(draw_weights) != p_h))  # more sub-groups and at the last we choosen to delete a cpn
     ){
    # draw the candidate among the first 1:(p-1)
    candidate = sample(1:(p_h-1), 1, prob = draw_weights)
  }else{
    candidate = sample(1:p_h, 1, prob = draw_weights) 
  }
    
  
  if (choose_add && M_h == 1) {
    # case in which you choose to propose an add move
    # (with just 1 group) that may or may not be accepted
    ratio = ((1-alpha_add)/alpha_add) * (wa_h_available_sum / wa_h[candidate])
    return(list("ratio" = ratio, "candidate" = candidate#, 
                #"wa_h_available" = wa_h_available,
                #"wd_h_available" = wd_h_available
    ))
  }
  
  if (!choose_add && M_h == p_h) {
    # case in which you choose to propose a delete move
    # (with every point being a group) that may or may not be accepted
    ratio = (alpha_add /(1-alpha_add)) * (wd_h_available_sum / wd_h[candidate])
    return(list("ratio" = ratio, "candidate" = candidate#, 
                #"wa_h_available" = wa_h_available,
                #"wd_h_available" = wd_h_available
    ))
  }
  
  # only the general cases remain
  if (choose_add) {
    ratio = (1 - alpha_add) / alpha_add *
      (wa_h_available_sum / wa_h[candidate]) *
      ( wd_h[candidate] / (wd_h[candidate] + wd_h_available_sum) )
  } else {
    ratio = alpha_add / (1 - alpha_add) *
      (wd_h_available_sum / wd_h[candidate]) *
      ( wa_h[candidate] / (wa_h[candidate] + wa_h_available_sum) )
  }
  
  return(list("ratio" = ratio, "candidate" = candidate#, 
              #"wa_h_available" = wa_h_available,
              #"wd_h_available" = wd_h_available
  ))
}


split_partition_h = function(candidate_index, rho_h) {
  
  # number of groups
  M_h = length(rho_h)
  new_rho_h = rep(NA, M_h + 1)
  
  group_indexes = get_group_indexes(rho_h)
  found = FALSE
  
  for (i in 1:M_h) {
    
    # update the partition in the general case
    # (either I have already split the group or not, just the index changes)
    if (!found) {
      new_rho_h[i] = rho_h[i]
    } else {
      new_rho_h[i + 1] = rho_h[i]
    }
    
    if (!found && group_indexes[i] > candidate_index) {
      # just passed the element index - I am in the group to be split
      
      # index of the element minus the cumulative
      # number of elements in the previous groups only if i!=1
      new_rho_h[i] = candidate_index - (i != 1) * group_indexes[i - 1 * (i != 1)]
      # dimension of the original group minus the elements moved to new_rho[i]
      new_rho_h[i + 1] = rho_h[i] - new_rho_h[i]
      
      # save the index of the group that has changed
      j = i
      
      found = TRUE
    }
  }
  return(list("new_rho_h" = new_rho_h, "changed_group_index" = j))
}

merge_partition_h = function(candidate_index, rho_h) {
  
  # number of groups
  M_h= length(rho_h)
  new_rho_h = rep(NA, M_h - 1)
  
  group_indexes = get_group_indexes(rho_h)
  found = FALSE
  
  # Valid merge points are group_indexes[1:(M_h-1)]
  valid_merge_points <- group_indexes[1:(M_h - 1)]
  if (!(candidate_index %in% valid_merge_points)) {
    return(list("new_rho_h" = rho_h,
                "changed_group_index" = NA,
                invalid_move = TRUE))
  }
  
  for (i in 1:(M_h - 1)) {
    
    # update the partition in the general case
    # either I have already merged the group or not, just the index changes
    if (!found) {
      new_rho_h[i] = rho_h[i]
    } else {
      new_rho_h[i] = rho_h[i + 1]
    }
    
    if (!found && group_indexes[i] == candidate_index) {
      # I am at the changepoint between the two groups to be merged
      
      # index of the element minus the cumulative
      # number of elements in the previous groups
      new_rho_h[i] = rho_h[i] + rho_h[i + 1]
      
      # save the index of the group that has changed
      j = i
      
      found = TRUE
    }
  }
  return(list("new_rho_h" = new_rho_h,
              "changed_group_index" = j,
              invalid_move = FALSE))
}


# rho_h_current = rho_h # needed to see how function works
log_prior_ratio_h = function(theta_prior,
                             sigma_prior,
                             rho_h_current,
                             rho_h_proposed,
                             choose_add,
                             changed_group_index)
{ 
  # differentiate delete/merge case
  if (!choose_add) {
    # swap rhos 'cause we're lazy
    temp = rho_h_current
    rho_h_current = rho_h_proposed
    rho_h_proposed = temp
  }
  
  # number of groups in the current partition
  M_h = length(rho_h_current)
  
  s_h = changed_group_index
  #s = get_index_changed_group(rho_h_current,rho_h_proposed)
  
  # compute the prior ratio
  log_ratio = - log(M_h+1) + log(theta_prior + M_h * sigma_prior)
  + lpochhammer(1 - sigma_prior, rho_h_proposed[s_h] - 1)
  + lpochhammer(1 - sigma_prior, rho_h_proposed[s_h + 1] - 1)
  - lpochhammer(1 - sigma_prior, rho_h_proposed[s_h] + rho_h_proposed[s_h + 1] - 1)
  + lfactorial(rho_h_proposed[s_h] + rho_h_proposed[s_h + 1])
  - lfactorial(rho_h_proposed[s_h])
  - lfactorial(rho_h_proposed[s_h + 1])
  
  
  # in the delete/merge case we have to invert everything
  if (!choose_add) {
    log_ratio = -log_ratio
  }
  
  return(log_ratio)
}



# # log lik ratio
# a1=estimate_Beta_params(mu=0.8,var=0.01)[[1]]
# a2=estimate_Beta_params(mu=0.8,var=0.01)[[2]]
# # G_last = tail(chains$G, n=1)[[1]]
# # G_list = BFDR_selection(G_last, tol = seq(0.1, 1, by = 0.001))
# # G = G_list$best_truncated_graph
# G = G_est
# rho_h_current = rho_h
# rho_current = rho_updated # # this is rho at iter t-1, so it is rho_current at t
# rho_proposed <- rho_current_list
# rho_proposed[[h]] <- rho_h_proposed
# rho_proposed = unlist(rho_proposed)

log_likelihood_ratio_h <- function(alpha_add,
                                   wa_h,
                                   wd_h,
                                   G,
                                   #rho_h_current,## to keep??
                                   rho_current,
                                   rho_current_list,
                                   #rho_h_proposed, ## to keep??
                                   rho_proposed,
                                   choose_add,
                                   a1,
                                   a2,
                                   changed_group_index,
                                   h, H) {
  # differentiate delete/merge case
  if (!choose_add) {
    # swap rhos 'cause we're lazy
    temp = rho_current
    rho_current = rho_proposed
    rho_proposed = temp
  }
  
  # number of groups
  M = length(rho_current)
  
  # wrap the general fB into this version so prior beta params are specified once 
  fB = function(group1, group2, S, S_star) {
    return(fB_general(
      group1,
      group2,
      S,
      S_star,
      alpha = a1,
      beta = a2,
      log = TRUE
    ))
  }
  
  S_current = get_S_from_G_rho(G, rho_current)
  S_star_current = get_S_star_from_S_and_rho(S_current, rho_current)
  
  S_proposed = get_S_from_G_rho(G, rho_proposed)
  S_star_proposed = get_S_star_from_S_and_rho(S_proposed, rho_proposed)
  
  # index of group that changed in current rho within sub-group h
  s_h = changed_group_index 
  # index of group that changed in whole current partition 
  s_overall <- sum(lengths(rho_current_list)[seq_len(h - 1)]) + s_h
  
  #log of ( 1/B(a1,a2) )^(K+1) in the paper
  log_ratio = -(M + 1) * fB_zero(alpha = a1, beta = a2)
  
  # for rows < s_overall, col = s_overall and s_overall + 1 
  for (l in 1:(s_overall - 1)) {
    if (l > (s_overall - 1)) break; # avoiding strange things when s_overall and M_h are too small
    # numerator term
    log_ratio = log_ratio + fB(l, s_overall, S_proposed, S_star_proposed)
    log_ratio = log_ratio + fB(l, s_overall + 1, S_proposed, S_star_proposed)
    # denominator term
    log_ratio = log_ratio - fB(l, s_overall, S_current, S_star_current)
  }
  
  # numerator, for rows = s_overall and s_overall + 1, col >= s_overall + 2 
  for (m in (s_overall + 2):(M + 1)) {
    if (m > (M + 1)) break; # avoiding strange things when s_overall and M are too small
    log_ratio = log_ratio + fB(s_overall, m, S_proposed, S_star_proposed) +
      fB(s_overall + 1, m, S_proposed, S_star_proposed)
  }
  
  # denominator, for rows = s_overall, col >= s_overall + 1 (or col - 1 >= s_overall + 2) 
  for (m in (s_overall + 1):M) {
    if (m > M) break; # avoiding strange things when s_overall and M_h are too small
    log_ratio = log_ratio - fB(s_overall, m, S_current, S_star_current)
  }
  
  # numerator, for rows = s_overall and s_overall + 1, col = s_overall and s_overall + 1
  log_ratio = log_ratio + fB(s_overall, s_overall + 1, S_proposed, S_star_proposed) +
    fB(s_overall, s_overall, S_proposed, S_star_proposed) +
    fB(s_overall + 1, s_overall + 1, S_proposed, S_star_proposed)
  
  # denominator, for rows = s_overall, col = s_overall 
  log_ratio = log_ratio - fB(s_overall, s_overall, S_current, S_star_current)
  
  # in the delete/merge case we have to invert everything
  if (!choose_add) {
    log_ratio = -log_ratio
  }
  
  return(log_ratio)
  
}


# (I THINK I SHOULD INSERT update_partition_h inside Gibbs_sampler under 
#   if(options$update_partition) )
# NB: parameter for the graph here is G
#rho_h_current = rho_h # this is to check if function works

# G = chains$G[[niter]]
# graph = chains$G[[niter]]
# chains$H[[niter]]
# weights_a = chains$weights_a[[niter]]
# weights_d = chains$weights_d[[niter]]
# weights_a = c(weights_a,1) 
# weights_d = c(weights_d,1) 
# rho_current_list = split_by_gamma(chains$rho[[niter]], chains$gamma[[niter]])
# wa_list  = split_weights_by_gamma(weights_a, chains$gamma[[niter]])
# wd_list  = split_weights_by_gamma(weights_d, chains$gamma[[niter]])
# 
# H = sum(chains$gamma[[niter]]) # number of subgroups
# if(!H == length(rho_current_list)){
#   stop('H is not of the same length of the current rho list')
# }
# # Drop final position in wa_H, wd_H 
# wa_list[[H]] = wa_list[[H]][-length(wa_list[[H]])]
# wd_list[[H]] = wd_list[[H]][-length(wd_list[[H]])]
# # Iteration over sub-groups h=1,..,H given by gamma
# rho_list_updated <- vector("list", H)
# wa_h_updated <- vector("list", H)
# wd_h_updated <- vector("list", H)
# iter_partition_info <- vector("list", H)
# for(h in 1:H){
#   rho_h = rho_current_list[[h]]
#   wa_h  = wa_list[[h]]
#   wd_h  = wd_list[[h]]
#   
#   uph = update_partition_h(
#     rho_h, alpha_add, wa_h, wd_h,
#     theta_prior, sigma_prior,
#     graph, # it must be graph, not G, G is only for try 
#     beta_params, h = h, H = H, p=p)
#   
#   #print('Choose add??: ');print(uph$choose_add)
#   # update of weights
#   #if(options$update_weights){
#   #if(options$update_weights){
#   if(T){
#     
#     if(uph$accepted){ 
#       if(uph$choose_add){
#         wa_h = update_weight(
#           weights = wa_h,
#           uph$candidate,
#           adaptation_step,
#           t_over_p,
#           alpha_add,
#           alpha_target
#         )
#       } else {
#         wd_h = update_weight(
#           weights = wa_h,
#           uph$candidate,
#           adaptation_step,
#           t_over_p,
#           1-alpha_add,
#           alpha_target
#         )
#       }
#     }  
#   }# end weights update
#   
#   rho_list_updated[[h]] = uph$rho_updated
#   wa_h_updated[[h]] = wa_h 
#   wd_h_updated[[h]] = wd_h
#   
#   iter_partition_info[[h]] <- list(
#     accepted = uph$accepted,
#     choose_add = uph$choose_add,
#     candidate = uph$candidate
#   )
#   
# } # end iteration over sub-groups h=1...H
# 
# weights_a <- unlist(wa_h_updated)
# weights_d <- unlist(wd_h_updated)
# # weights_a = c(weights_a,1) # don't do this
# # weights_d = c(weights_d,1) # don't do this
# # it is here because of the way I coded the update partition, separately 
# # from this Gibbs, but here not necessary to add the last 1, just add it 
# # at the start of the update partition
# rho <- unlist(rho_list_updated)

# G = G_est
# rho_h_current = rho_h
# rho_current = rho_updated # # this is rho at iter t-1, so it is rho_current at t
# # here we modify only the subgroup to get rho proposed
# rho_proposed <- rho_current_list
# rho_proposed[[h]] <- rho_h_proposed
# rho_proposed = unlist(rho_proposed)

update_partition_h = function(rho_current_list, # defined outside for loop on h=1...H in Gibbs_sampler_h 
                              rho_h_current,
                              alpha_add,
                              wa_h,
                              wd_h,
                              theta_prior,
                              sigma_prior,
                              G,
                              beta_params, 
                              h, H, p){
  
  rho_current = unlist(rho_current_list) # this remains as it is in the for loop h=1...H
  
  unifsample = runif(n = 1)
  choose_add = unifsample < alpha_add
  M_h = length(rho_h_current)  # number of groups, in paper K_h
  p_h = sum(rho_h_current)     # number of nodes into subgroup, in paper tilde_n_h
  # stop and return current if only one node
  if((M_h==p_h)&(p_h==1)){
    return(list(
      "rho_updated" = rho_h_current,
      "accepted" = as.numeric(FALSE),
      "choose_add" = choose_add,
      "candidate" = M_h
    )) 
  }
  # change if not feasibility of choose_add
  if ((!choose_add && M_h == 1) || (choose_add && M_h == p_h)) { 
    choose_add = !choose_add
  }
  choose_add
  proposal_list_h = proposal_ratio_h(rho_h = rho_h_current, 
                                     alpha_add = alpha_add, 
                                     wa_h = wa_h, wd_h = wd_h, 
                                     choose_add = choose_add,
                                     h = h, H = H, p=p)
  proposal_list_h
  
  # if it is the last node than we do not modify anything 
  if(proposal_list_h$candidate == "last_node"){
    return(list(
      "rho_updated" = rho_h_current,
      "accepted" = as.numeric(FALSE),
      "choose_add" = choose_add,
      "candidate" = rho_h_current
    ))
  }
  log_proposal_ratio_h = log(proposal_list_h$ratio)
  candidate_h = proposal_list_h$candidate # this is the node
  #### STILL TO VERIFY: MODIFY SPLIT IF NECESSARY -------------------- 
  # wa_h_available = proposal_list_h$wa_h_available
  # wd_h_available = proposal_list_h$wd_h_available
  if (choose_add) {
    list_output_modify_partition_h = split_partition_h(candidate_index = candidate_h, 
                                                       rho_h = rho_h_current#,
                                                       #wa_h_available = wa_h_available
    )
  } else {
    list_output_modify_partition_h = merge_partition_h(candidate_index = candidate_h,
                                                       rho_h = rho_h_current#,
                                                       #wd_h_available = wd_h_available
    )
  }
  # if we have an invalid proposal wrt the subgroup h (i.e. if propose for 
  # merging the last node in h) then we reject and keep old partition
  if (!is.null(list_output_modify_partition_h$invalid_move) &&
      list_output_modify_partition_h$invalid_move) {
    # Immediately reject the proposal
    accepted = FALSE
    return(list(
      "rho_updated" = rho_h_current,
      "accepted" = as.numeric(accepted),
      "choose_add" = choose_add,
      "candidate" = candidate_h
    ))
  }
  
  # Otherwise we keep to see the proposal
  rho_h_proposed  = list_output_modify_partition_h$new_rho_h
  
  # changing the sub-group h from the current partition to the proposed partition
  rho_proposed <- rho_current_list
  rho_proposed[[h]] <- rho_h_proposed
  rho_proposed = unlist(rho_proposed)
  
  changed_group_index = list_output_modify_partition_h$changed_group_index # this is s_h in following functions
  
  l_prior_ratio_h = log_prior_ratio_h(
    theta_prior,
    sigma_prior,
    rho_h_current = rho_h_current,
    rho_h_proposed = rho_h_proposed,
    choose_add,
    changed_group_index
  )
  
  l_likelihood_ratio_h = log_likelihood_ratio_h(
    alpha_add,
    wa_h = wa_h,
    wd_h = wd_h,
    G = G, # this is the graph in the update_partition_h parameter
    #rho_h_current = rho_h_current,
    rho_current,
    rho_current_list,
    #rho_h_proposed = rho_h_proposed,
    rho_proposed,
    choose_add,
    a1 = beta_params$alpha,
    a2 = beta_params$beta,
    changed_group_index,
    h = h, H = H
  )
  
  alpha_accept <- min(1, exp(l_likelihood_ratio_h +
                               l_prior_ratio_h +
                               log_proposal_ratio_h))
  if (runif(n = 1) < alpha_accept) {
    accepted = TRUE
    rho_h_updated = rho_h_proposed
  } else {
    accepted = FALSE
    rho_h_updated = rho_h_current
  }
  # accepted
  # rho_h_updated
  return(
    list(
      "rho_updated" = rho_h_updated,
      "accepted" = as.numeric(accepted),
      "choose_add" = choose_add,
      "candidate" = candidate_h
    )
  )
}



set_initialization_h <- function(
    Beta,
    mu,
    tau_eps,
    K,
    G,
    z,
    rho,
    a_sigma,
    b_sigma,
    c_sigma,
    d_sigma,
    c_theta,
    d_theta,
    sigma,
    theta,
    weights_a0,
    weights_d0,
    total_weights,
    total_K,
    total_graphs,
    graph_start,
    graph_density,
    beta_sig2,
    d,
    gamma
){
  
  initialization_values = list(
    'Beta'            = Beta,
    'mu'              = mu,
    'tau_eps'         = tau_eps,
    'K'               = K,
    'G'               = G,
    'z'               = z,
    'rho'             = rho,
    'a_sigma'         = a_sigma,
    'b_sigma'         = b_sigma,
    'c_sigma'         = c_sigma,
    'd_sigma'         = d_sigma,
    'c_theta'         = c_theta,
    'd_theta'         = d_theta,
    'sigma'           = sigma,
    'theta'           = theta,
    'weights_a'       = weights_a0,
    'weights_d'       = weights_d0,
    'total_weights'   = total_weights,
    'total_K'         = total_K,
    'total_graphs'    = total_graphs,
    'graph_start'     = graph_start,
    'graph_density'   = graph_density,
    'beta_sig2'       = beta_sig2,
    'd'               = d,
    'gamma'           = gamma
  )
  
  return(initialization_values)
}



set_options_h <- function(sigma_prior_0,
                          sigma_prior_parameters,
                          theta_prior_0,
                          theta_prior_parameters,
                          rho,
                          weights_a0,
                          weights_d0,
                          total_weights0, 
                          total_K0, 
                          total_graphs0, 
                          graph,   
                          alpha_target,
                          beta_mu,
                          beta_sig2,
                          d=3,
                          alpha_add=0.5,
                          adaptation_step,
                          update_sigma_prior=TRUE,
                          update_theta_prior=TRUE,
                          update_weights=TRUE,
                          update_partition=TRUE,
                          update_graph=TRUE,
                          perform_shuffle=TRUE,
                          # informed partition
                          gamma,
                          update_gamma = T,
                          compute_partition_update_info = FALSE,
                          eta,
                          sample_eta) {
  
  options = list(
    "sigma_prior_0"          = sigma_prior_0,
    "sigma_prior_parameters" = sigma_prior_parameters,
    "theta_prior_0"          = theta_prior_0,
    "theta_prior_parameters" = theta_prior_parameters,
    "rho"                    = rho,
    "weights_a0"             = weights_a0,
    "weights_d0"             = weights_d0,
    "total_weights0"         = total_weights0,
    "total_K0"               = total_K0,
    "total_graphs0"          = total_graphs0,
    "graph"                  = graph,
    "alpha_target"           = alpha_target,
    "beta_mu"                = beta_mu,
    "beta_sig2"              = beta_sig2,
    "d"                      = d,
    "alpha_add"              = alpha_add,
    "adaptation_step"        = adaptation_step,
    "update_sigma_prior"     = update_sigma_prior,
    "update_theta_prior"     = update_theta_prior,
    "update_weights"         = update_weights,
    "update_partition"       = update_partition,
    "update_graph"           = update_graph,
    "perform_shuffle"        = perform_shuffle,
    
    'gamma'                  = gamma,
    'update_gamma'           = update_gamma,
    'compute_partition_update_info'  = compute_partition_update_info,
    'eta'                    = eta,
    'sample_eta'             = sample_eta
  )
  return(options)
}

# NEW GIBBS INNER ---------------------------------------------------------

Gibbs_sampler_h = function(data,
                           niter,
                           nburn,
                           thin,
                           options,
                           seed=1234,
                           print=TRUE,
                           s,
                           rho_0)
{
  n = nrow(data) # number of observations
  p = ncol(data) # number of nodes
  n_total_iter = nburn + niter * thin # total iterations to be made
  
  # dynamic parameters
  sigma_prior            = options$sigma_prior_0
  theta_prior            = options$theta_prior_0
  rho                    = options$rho
  weights_a              = options$weights_a0
  weights_d              = options$weights_d0
  total_weights          = options$total_weights0     # added
  total_K                = options$total_K0           # added
  total_graphs           = options$total_graphs0      # added
  graph                  = options$graph              # added
  last_S                 = NULL
  adaptation_step        = options$adaptation_step
  sigma_prior_parameters = options$sigma_prior_parameters
  theta_prior_parameters = options$theta_prior_parameters
  
  # informed partition parameters
  gamma = options$gamma
  rvec = c(rho_to_r(rho_0),1) # initial expert partition in cpn format
  internal_endpoints <- cumsum(rho_0)[-length(rho_0)] # expert cpns
  compute_partition_update_info <- options$compute_partition_update_info # for debug df 
  eta = options$eta
  # constant parameters
  alpha_add    = options$alpha_add
  alpha_target = options$alpha_target
  
  # parameter for the Wishart
  d = options$d
  
  # parameters for the Beta
  beta_mu   = options$beta_mu
  beta_sig2 = options$beta_sig2
  
  
  # checks
  if(sum(rho) != p)
    stop("The partition rho must sum to the number of variables p")
  if(d < 3)
    stop("The Wishart's d parameter must be greater or equal than 3")
  if(!(beta_mu > 0 && beta_mu < 1))
    stop("The mean of the Beta must be between 0 and 1")
  if(!(beta_sig2 > 0 && beta_sig2 < beta_mu*(1-beta_mu)))
    stop("The variance of the Beta must be between 0 and beta_mu*(1-beta_mu)")
  if(length(weights_a) != (p-1) || length(weights_d) != (p-1))
    stop("The number of elements in the weights vectors must be equal to p-1")
  if(!(adaptation_step > 0))
    stop("The adapation step h must be positive")
  if(!(alpha_add > 0 && alpha_add < 1))
    stop("The probability of choosing an add move alpha_add must be between 0 and 1")
  if(!(alpha_target > 0 && alpha_target < 1))
    stop("The target acceptance rate of the Metropolis-Hastings alpha_target must be between 0 and 1")
  
  # t_over_p = n_total_iter / p
  t_over_p = s / p # changed t_over_p from upper line to this line for adaptivity
  
  beta_params = estimate_Beta_params(beta_mu, beta_sig2)
  
  # define structure to save sampled values
  save_res = list(
    G = vector("list", length = niter),
    K = vector("list", length = niter),
    rho = vector("list", length = niter),
    accepted = vector("numeric", length = niter),
    S = vector("list", length = niter),
    sigma = vector("numeric", length = niter),
    theta = vector("numeric", length = niter),
    weights_a = vector("list", length = niter),
    weights_d = vector("list", length = niter),
    bdgraph_start = NULL,
    total_graphs = vector("list", length = niter),
    total_K = vector("list", length = niter),
    total_weights = 0,
  
    gamma = vector("list", length = niter),
    partition_update_info = vector("list", niter),
    eta = vector("numeric", length = niter)
  )
  
  # initialize iteration counter
  it_saved = 0
  
  # initialize progress bar
  if(print){
    pb = txtProgressBar(min=1, max=n_total_iter, initial=1, style=3)
  }
  
  # save start time for measuring execution time
  start_time = Sys.time()
  
  partition_update_info_df <- NULL
  if (compute_partition_update_info) {
    partition_update_info_df <- data.frame(
      iter = integer(0),
      h = integer(0),
      accepted = numeric(0),
      choose_add = logical(0),
      candidate = integer(0)
    )
  }
  
  # start the simulation
  for(iter in 1:n_total_iter){
    
    if(is.null(graph)){ 
      # we run a single iteration of BDgraph with iter = 1 and burnin = 0
      # and g.start = "empty"
      output = bdgraph(
        data,
        rho,
        n,
        method = "ggm",
        algorithm = "bdmcmc",
        iter = 1,
        burnin = 0,
        not.cont = NULL,
        g.prior = 0.5,
        df.prior = d,
        CCG_D = NULL,
        g.start = "empty",
        jump = NULL,
        save = TRUE,
        print = 1000,
        cores = NULL,
        threshold = 1e-8
      )
    }
    
    else {
      # we run a single iteration of BDgraph with iter = 1 and burnin = 0
      # and g.start = graph
      output = bdgraph(
        data,
        rho,
        n,
        method = "ggm",
        algorithm = "bdmcmc",
        iter = 1,
        burnin = 0,
        not.cont = NULL,
        g.prior = 0.5,
        df.prior = d,
        CCG_D = NULL,
        g.start = graph,
        jump = NULL,
        save = TRUE,
        print = 1000,
        cores = NULL,
        threshold = 1e-8
      )
    }
    
    # update graph
    if (options$update_graph){
      
      # extract precision matrix K
      last_K = output$last_K
      
      if(niter > nburn){ # only if niter > nburn right? TODO what about burnin? Siamo 'sgor?
        # update total_weights
        total_weights = total_weights + output$all_weights
        # update total_graphs taking into consideration the weights
        total_graphs = total_graphs + output$last_graph * output$all_weights
        total_K = total_K + output$last_K * output$all_weights
      }
      
    }
    
    
    # extract adjacency matrix G and update for the next iteration
    graph = output$last_graph
    
    # NEW options$update_gamma ----------------------------------
    if (!options$update_gamma) {
      gamma_updated <- gamma
    }
    
    if(options$update_gamma){
      if(options$sample_eta){
        eta_sampled = runif(1,min = 0, max = 0.99)
        #eta_sampled = rbeta(1,0.01,1)
        #eta_sampled = rbeta(1,0.1,1)
      } else{
        eta_sampled = eta
      }
      rvec_current = c(rho_to_r(rho),1)
      gamma_updated_list <- update_gamma_h_optimized(rvec = rvec, 
                                                rvec_current = rvec_current, 
                                                endpoints = internal_endpoints, 
                                                modify_endpoint = F, 
                                                gamma = gamma, 
                                                eta = eta_sampled, 
                                                theta = theta_prior, 
                                                sigma = sigma_prior)
      gamma_updated = gamma_updated_list$gamma_updated
    }

    # PRINT TO CANCEL ---------------------------------------------------------
    #print('-----------------------------------------------------')
    #print('Gamma updated: ');print(gamma_updated)
    #print('Inside res')
    #print('Gamma updated: ');print(gamma_updated)
    
    # NEW options$update_partition -------------------------------
    if(options$update_partition){
      # adding 1 because I coded everything of partition update with last node included
      weights_a = c(weights_a,1) 
      weights_d = c(weights_d,1) 
      
      rho_current_list = split_by_gamma(rho, gamma_updated)
      #print(paste0('rho current list: ', rho_current_list))
      wa_list  = split_weights_by_gamma(weights_a, gamma_updated)
      wd_list  = split_weights_by_gamma(weights_d, gamma_updated)
      
      H = sum(gamma_updated) # number of subgroups
      if(!H == length(rho_current_list)){
        stop('H is not of the same length of the current rho list')
      }
      
      # Drop final position in wa_H, wd_H 
      wa_list[[H]] = wa_list[[H]][-length(wa_list[[H]])]
      wd_list[[H]] = wd_list[[H]][-length(wd_list[[H]])]
      
      # Iteration over sub-groups h=1,..,H given by gamma
      rho_list_updated <- vector("list", H)
      wa_h_updated <- vector("list", H)
      wd_h_updated <- vector("list", H)
      
      iter_partition_info <- vector("list", H)
      
      for(h in 1:H){
        
        rho_h = rho_current_list[[h]]
        wa_h  = wa_list[[h]]
        wd_h  = wd_list[[h]]
        
        uph = update_partition_h(
          rho_current_list = rho_current_list,
          rho_h, alpha_add, wa_h, wd_h,
          theta_prior, sigma_prior,
          graph, # it must be graph from BD 
          beta_params, h = h, H = H, p=p)
      
        #print('Choose add??: ');print(uph$choose_add)
        # update of weights
        
        if(options$update_weights){
        #if(T){
          
          if(uph$accepted){ 
            if(uph$choose_add){
              wa_h = update_weight(
                weights = wa_h,
                uph$candidate,
                adaptation_step,
                t_over_p,
                alpha_add,
                alpha_target
              )
            } else {
              wd_h = update_weight(
                weights = wd_h,
                uph$candidate,
                adaptation_step,
                t_over_p,
                1-alpha_add,
                alpha_target
              )
            }
          }  
        }# end weights update
        
        rho_list_updated[[h]] = uph$rho_updated
        wa_h_updated[[h]] = wa_h 
        wd_h_updated[[h]] = wd_h
        
        iter_partition_info[[h]] <- list(
          accepted = uph$accepted,
          choose_add = uph$choose_add,
          candidate = uph$candidate
        )
        
      } # end iteration over sub-groups h=1...H
      
      weights_a <- unlist(wa_h_updated)
      weights_d <- unlist(wd_h_updated)
      # weights_a = c(weights_a,1) # don't do this
      # weights_d = c(weights_d,1) # don't do this
      # it is here because of the way I coded the update partition, separately 
      # from this Gibbs, but here not necessary to add the last 1, just add it 
      # at the start of the update partition
      rho <- unlist(rho_list_updated)
    } # end update partition

    # PRINT TO CANCEL ----------------------------------------------------
    #print('Partition updated')
    
    # CHANGE ACCORDING TO H OR KEEP IT AS IT IS??  ------------------------
    if(options$perform_shuffle){
      rho = shuffle_partition(rho, graph, sigma_prior, beta_params$alpha, beta_params$beta)
    }
    # PRINT TO CANCEL ----------------------------------------------------    
    #print('Partition shuffled')
    
    if(options$update_sigma_prior){
      candidate <- runif(1,max(0,-theta_prior),1)
      alpha_MH <- full_conditional_sigma(candidate,
                                         theta_prior,
                                         rho,
                                         sigma_prior_parameters$a,
                                         sigma_prior_parameters$b,
                                         sigma_prior_parameters$c,
                                         sigma_prior_parameters$d) -
        full_conditional_sigma(sigma_prior,
                               theta_prior,
                               rho,
                               sigma_prior_parameters$a,
                               sigma_prior_parameters$b,
                               sigma_prior_parameters$c,
                               sigma_prior_parameters$d)
      
      if(log(runif(1)) <= min(alpha_MH,log(1))){
        sigma_prior = candidate
      }else{
        sigma_prior = sigma_prior
      }
    }
    
    if(options$update_theta_prior) {
      theta_prior = full_conditional_theta(
        theta_prior_parameters$c,
        theta_prior_parameters$d,
        theta_prior,
        length(rho),
        p,
        sigma_prior
      )
    }
    
    if(options$update_graph){
      last_S = get_S_from_G_rho(graph,rho)
    }
    
    # save results only on thin iterations
    # (i.e. only save multiples of thin)
    if(iter > nburn && (iter - nburn) %% thin == 0) {
      it_saved = it_saved + 1
      if(options$update_graph){
        # cumulative precision matrix K and probability of inclusion links
        save_res$K[[it_saved]] = total_K / total_weights
        save_res$G[[it_saved]] = total_graphs / total_weights
      }
      else{
        save_res$K[[it_saved]] = total_K
        save_res$G[[it_saved]] = total_graphs
      }
      
      save_res$total_weights <- total_weights
      save_res$total_K[[it_saved]] <- total_K
      save_res$total_graphs[[it_saved]] <- total_graphs
      
      # save bdgraph object
      save_res$bdgraph_start = output$last_graph
      
      save_res$rho[[it_saved]] = rho
      save_res$weights_d[[it_saved]] <- weights_d
      save_res$weights_a[[it_saved]] <- weights_a
      
      save_res$gamma[[it_saved]] <- gamma_updated # informed partition
      
      if(options$sample_eta){
        save_res$eta[[it_saved]] = eta_sampled
      }else{
        save_res$eta[[it_saved]] = eta_sampled
        }
      
      # partition_update_info[[iter]] <- iter_partition_info # informed partition
      # 
      # partition_update_info_df <- do.call(
      #   rbind,
      #   lapply(seq_along(partition_update_info), function(iter) {
      #     iter_info <- partition_update_info[[iter]]
      #     do.call(
      #       rbind,
      #       lapply(seq_along(iter_info), function(h) {
      #         data.frame(
      #           iter = iter,
      #           h = h,
      #           accepted = iter_info[[h]]$accepted,
      #           choose_add = iter_info[[h]]$choose_add,
      #           candidate = iter_info[[h]]$candidate
      #         )
      #       })
      #     )
      #   })
      # )
      
      if (compute_partition_update_info) {
        iter_info_df <- data.frame(
          iter = s,
          h = seq_along(iter_partition_info),
          accepted = vapply(iter_partition_info, `[[`, 0, "accepted"),
          choose_add = vapply(iter_partition_info, `[[`, TRUE, "choose_add"),
          candidate = vapply(iter_partition_info, `[[`, NA_integer_, "candidate")
        )
        partition_update_info_df <- rbind(partition_update_info_df, iter_info_df)
        save_res$partition_update_info <- partition_update_info_df
        save_res$accepted <- sum(partition_update_info_df$accepted)
      } else {
        save_res$partition_update_info <- NULL
        save_res$accepted = sum(vapply(iter_partition_info, `[[`, 0, "accepted"))
      }

      save_res$sigma[[it_saved]] = sigma_prior
      save_res$theta[[it_saved]] = theta_prior
      save_res$S[[it_saved]] = last_S
    }
    
    if(print){
      setTxtProgressBar(pb, iter)
    }
  }
  
  save_res$execution_time = Sys.time() - start_time
  
  #output = list( sample_graphs = sample_graphs, graph_weights = graph_weights, K_hat = "empty",
  #                   all_graphs = niter-nburn, all_weights = all_weights, last_graph = last_G,
  #                   last_K = last_K, last_Theta = last_Theta )
  #
  
  if(print){close(pb)}
  return(save_res)
}

# NEW GIBBS OUTER ---------------------------------------------------------

Gibbs_sampler_update_h = function(
    set_UpdateParamsGSL_list,
    niter, 
    initialization_values_h, 
    alpha_target,
    alpha_add,
    adaptation_step,
    seed,
    update_sigma_prior,
    update_theta_prior, 
    update_weights,
    update_partition,
    update_graph,
    perform_shuffle,
    # new parameters for informed prior
    update_gamma,          # T or F
    rho_0,                 # initial expert partition
    eta,                    # prior probability for gamma
    compute_partition_update_info, # df for each iter for debugging,
    sample_eta            # T or F
){
  set.seed(seed)
  # Create a list for chains to save the values of each iteration
  chains <- list(
    Beta = vector("list", length = niter),
    mu = vector("list", length = niter),
    tau_eps = vector("list", length = niter),
    K = vector("list", length = niter),
    G = vector("list", length = niter),
    z = vector("list", length = niter),
    rho = vector("list", length = niter),
    time = vector("list", length = niter), 
    sigma = vector("list", length = niter),
    theta = vector("list", length = niter),
    weights_a = vector("list", length = niter),
    weights_d = vector("list", length = niter),
    H = vector("list", length = niter),
    gamma = vector("list", length = niter),
    partition_update_info = vector("list", length = niter),
    eta = vector("list", length = niter),
    how_many_accepted = vector("list", length = niter)
  ) 
  
  # Initialization of the chains
  chains$Beta[[1]] <- initialization_values_h$Beta        
  chains$mu[[1]] <- initialization_values_h$mu
  chains$tau_eps[[1]] <- initialization_values_h$tau_eps 
  chains$K[[1]] <- initialization_values_h$K
  chains$G[[1]] <- initialization_values_h$G
  chains$z[[1]] <- initialization_values_h$z 
  chains$rho[[1]] <- initialization_values_h$rho 
  chains$time <- 0
  chains$sigma <- initialization_values_h$sigma 
  chains$theta <- initialization_values_h$theta
  chains$weights_a[[1]] <- initialization_values_h$weights_a
  chains$weights_d[[1]] <- initialization_values_h$weights_d
  
  chains$H[[1]] <- sum(initialization_values_h$gamma)  
  chains$gamma[[1]] <- initialization_values_h$gamma
  
  chains$eta[[1]] <- eta
  
  # initialization of parameters for set_options
  weights_a <- initialization_values_h$weights_a
  weights_d <- initialization_values_h$weights_d
  total_weights <- initialization_values_h$total_weights       
  total_K <- initialization_values_h$total_K
  total_graphs <- initialization_values_h$total_graphs
  graph_start <- initialization_values_h$graph_start
  
  # gamma <- initialization_values_h$gamma not this, but like rho use chain$gamma[s-1]
  
  seeds = sample(1:99999, size = (niter + 10))
  
  pb = txtProgressBar(min = 2, max = niter, initial = 2, style = 3)  #initialize progress bar
  
  # print('Start Iters -----------------------------------------------------')
  for(s in 2:niter) {
    
    fit = UpdateParamsGSL(
      chains$Beta[[s-1]],
      chains$mu[[s-1]],
      chains$tau_eps[[s-1]], 
      chains$K[[s-1]],
      set_UpdateParamsGSL_list$tbase_base,
      set_UpdateParamsGSL_list$tbase_data,
      set_UpdateParamsGSL_list$Sdata,
      set_UpdateParamsGSL_list$a_tau_eps, 
      set_UpdateParamsGSL_list$b_tau_eps, 
      set_UpdateParamsGSL_list$sigma_mu,
      set_UpdateParamsGSL_list$r,
      set_UpdateParamsGSL_list$Update_Beta,
      set_UpdateParamsGSL_list$Update_Mu,
      set_UpdateParamsGSL_list$Update_Tau,
      seeds[s]
    )
    
    # Save Beta
    chains$Beta[[s]] <- fit$Beta
    
    # Save mu
    chains$mu[[s]] <- fit$mu
    
    # Save tau
    chains$tau_eps[[s]] <- fit$tau_eps
    
    # Set options for a single iteration of the Gibbs_sampler
    #print('Defining Options --------------------------------------------')
    options = set_options_h(
      sigma_prior_0 = chains$sigma[[s-1]],
      sigma_prior_parameters = list("a"=initialization_values_h$a_sigma,"b"=initialization_values_h$b_sigma,
                                    "c"=initialization_values_h$c_sigma,"d"=initialization_values_h$d_sigma),
      theta_prior_0 = chains$theta[[s-1]],
      theta_prior_parameters=list("c"=initialization_values_h$c_theta,"d"=initialization_values_h$d_theta),
      rho=chains$rho[[s-1]],    
      weights_a0 = weights_a,
      weights_d0 = weights_d,
      total_weights0 = total_weights,
      total_K0 = total_K,
      total_graphs0 = total_graphs,
      graph = graph_start,
      alpha_target = alpha_target,
      beta_mu = initialization_values_h$graph_density, 
      beta_sig2 = initialization_values_h$beta_sig2, 
      d = initialization_values_h$d, 
      alpha_add = alpha_add, 
      adaptation_step = adaptation_step,
      update_sigma_prior = update_sigma_prior,
      update_theta_prior = update_theta_prior,
      update_weights = update_weights,
      update_partition = update_partition,
      update_graph = update_graph,
      perform_shuffle = perform_shuffle,
      # informed partition
      gamma = chains$gamma[[s-1]],
      update_gamma = update_gamma,
      compute_partition_update_info = compute_partition_update_info,
      eta = chains$eta[[s-1]],
      sample_eta = sample_eta
    )

    # PRINT TO CANCEL ---------------------------------------------------------
    #print('Before options and after res done done')    
    #print('Gamma old in options that must be updated: '); print(chains$gamma[[s-1]])    
    
    # Run an iteration of the Gibbs Sampler
    res <- Gibbs_sampler_h(
      data = t(fit$Beta - fit$mu),
      niter = 1, nburn = 0, thin = 1,
      options = options,
      seed = seed,
      print = FALSE,
      s = s,         # Added this for weight adaptivity
      rho_0 = rho_0 # Added this for initial partition
    )
    #print('Outside res')
    z = do.call(rbind, lapply(res$rho, rho_to_z))
    
    # Save rho
    chains$rho[[s]] <- res$rho[[1]]
    
    # Save gamma and H and partition_update_info: informed partition
    chains$gamma[[s]] <- res$gamma[[1]]
    chains$H[[s]] <- sum(res$gamma[[1]])
    chains$partition_update_info[[s]] <- res$partition_update_info
    chains$how_many_accepted[[s]] <- res$accepted
    chains$eta[[s]] <- res$eta[[1]]
    # Save K
    chains$K[[s]] <- res$K [[1]]
    
    # Save G
    chains$G[[s]] <- res$G [[1]]    
    
    # Save z
    chains$z[[s]] <- z      
    
    # Save times for each K
    chains$time[[s]] <- res$execution_time
    
    # Save sigma and theta
    chains$sigma[[s]] <- res$sigma[[1]]
    chains$theta[[s]] <- res$theta[[1]]
    
    # Save weights
    chains$weights_a[[s]] <- res$weights_a[[1]]
    chains$weights_d[[s]] <- res$weights_d[[1]]
    
    # Update quantities for the next iteration
    weights_a <- res$weights_a[[1]]
    weights_d <- res$weights_d[[1]]
    total_weights <- res$total_weights
    total_K <- res$total_K[[1]]
    total_graphs <- res$total_graphs[[1]]
    graph_start = res$bdgraph_start
    
    setTxtProgressBar(pb, s)
    # PRINT TO CANCEL ---------------------------------------------------------
    # print('Gamma from res: '); print(res$gamma[[1]])
    # print('Gamma from chain: ');print(chains$gamma[[s]])
    # print('Partition from res: ');print(res$rho[[1]])
    # print('Partition from chain: ');print(chains$rho[[s]])
    # # options(max.print = 1600)
    # # if(length(chains$rho[[s]])>1){print(chains$G[[s]])}
    # print(paste0('----------------- Iter n: ', s, ' end --------------------- '))
  }

  close(pb)
  return(chains)
}





#####
