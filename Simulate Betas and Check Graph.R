# understanding the graph in the gibbs
# Set the initialization values of the chains

# load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_fixed_theta_sigma.RData")
# chains_last_iter <- lapply(chains, tail, 1)
# save(chains_last_iter, file = "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_last_iter.RData")

load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_last_iter.RData")

initialization_values = set_initialization(
  Beta          = chains_last_iter$Beta[[1]],
  mu            = chains_last_iter$mu[[1]],
  tau_eps       = chains_last_iter$tau_eps[[1]],
  K             = matrix(0,p,p), # chains_$K[[n_sim_gibbs]], # matrix(0,p,p),
  G             = matrix(0,p,p), # chains_$G[[n_sim_gibbs]], # matrix(0,p,p),
  z             = chains_last_iter$z[[1]], 
  rho           = chains_last_iter$rho[[1]],#rho0,
  a_sigma       = 1,
  b_sigma       = 1,
  c_sigma       = 1,
  d_sigma       = 1,
  c_theta       = 1,#a_theta,
  d_theta       = 1,#b_theta,
  sigma         = chains_last_iter$sigma[[1]],
  theta         = chains_last_iter$theta[[1]],
  weights_a0    = rep(1,p-1),
  weights_d0    = rep(1,p-1),
  total_weights = 0, # chains_$total_weights[[n_sim_gibbs]], # 0,
  total_K       = matrix(0,p,p), # chains_$total_weights[[n_sim_gibbs]] * chains_$K[[n_sim_gibbs]], # matrix(0,p,p),
  total_graphs  = matrix(0,p,p), # chains_$total_weights[[n_sim_gibbs]] * chains_$G[[n_sim_gibbs]], # matrix(0,p,p),
  graph_start   = G_experts, # NULL,
  graph_density = 0.8, # 0.8 original, 0.2 and 0.5 tried for sensitivity
  beta_sig2     = 0.01, # 0.01 original, 0.01 and 0.05 tried for sensitivity
  d             = 3
)

initialization_values = set_initialization(
  Beta          = chains_last_iter$Beta[[1]],
  mu            = chains_last_iter$mu[[1]],
  tau_eps       = chains_last_iter$tau_eps[[1]],
  K             = Omega, # matrix(0,p,p),
  G             = G_experts, # matrix(0,p,p),
  z             = chains_last_iter$z[[1]], 
  rho           = chains_last_iter$rho[[1]],#rho0,
  a_sigma       = 1,
  b_sigma       = 1,
  c_sigma       = 1,
  d_sigma       = 1,
  c_theta       = 1,#a_theta,
  d_theta       = 1,#b_theta,
  sigma         = chains_last_iter$sigma[[1]],
  theta         = chains_last_iter$theta[[1]],
  weights_a0    = rep(1,p-1),
  weights_d0    = rep(1,p-1),
  total_weights = 1, # 0,
  total_K       = 1 * Omega, # matrix(0,p,p),
  total_graphs  = 1 * G_experts, # matrix(0,p,p),
  graph_start   = G_experts, # NULL,
  graph_density = 0.8, # 0.8 original, 0.2 and 0.5 tried for sensitivity
  beta_sig2     = 0.01, # 0.01 original, 0.01 and 0.05 tried for sensitivity
  d             = 3
)

# Run chains_try to inspect bdgraph ---------------------------------------
# Set the number of iterations and burn-in
niter   <- 5000
burn_in <- 1

tictoc::tic()
chains_try = Gibbs_sampler_update(
  set_UpdateParamsGSL_list,
  niter, 
  initialization_values,
  alpha_target           = 0.234,
  alpha_add              = 0.5,
  adaptation_step        = 1/(10*p),
  seed                   = 22111996,
  update_sigma_prior     = T, #T,
  update_theta_prior     = T, #T,
  update_weights         = TRUE,
  update_partition       = TRUE,
  update_graph           = TRUE,
  perform_shuffle        = TRUE
)
tictoc::toc()
beepr::beep()

chains_try$G[[niter]]
chains_try$bd_graph_start[[niter]]
chains_try$total_weights %>% unlist() %>% plot()
chains_try$weights_a %>% tail()
chains_try$weights_d %>% tail()
chains = chains_try
# graph estimation
last_plinks = tail(chains_try$G, n=1)[[1]]
#last_plinks = chains_try$G[[niter-9900]]
# Stupid Threshold criterion
threshold = 0.93
G_est <- matrix(0,p,p)
G_est[which(last_plinks>threshold)] = 1
# BFDR criterion
bfdr_select = BFDR_selection(last_plinks, tol = seq(0.1, 1, by = 0.001))
bfdr_select$best_treshold
G_est = bfdr_select$best_truncated_graph
par(mfrow=c(1,1))
ACheatmap(
  G_est+diag(p),
  use_x11_device = F,
  horizontal = F,
  main = "Estimated Graph",
  center_value = NULL,
  col.upper = "darkred",
  col.center = "grey50",
  col.lower = "white"
)
for (i in seq(2,niter,100)) {
  print(
    ACheatmap(
      chains_$bd_graph_start[[i]],
      use_x11_device = F,
      horizontal = F,
      main = paste0("Estimated BDGraph, iter: ",i),
      center_value = NULL,
      col.upper = "darkred",
      col.center = "grey50",
      col.lower = "white"
    )
  )
  cat("Press enter to continue to the next plot (or type 'quit' to exit): ")
  input <- readline()
  if (tolower(input) == "quit") {
    break
  }
  dev.off()
}


# Simulation --------------------------------------------------------------
# genera dei dati simulati normali con grafo e matrice di precisione noti e fitta 
# bdgraph. Stampa tutte le matrici di adiacienza e si vede se è sempre così piena oppure no

library(mvtnorm)   # rmvnorm
library(Matrix)    # sparse matrices
library(BDgraph)   # G-Wishart utilities

p <- 40
G <- matrix(0, p, p)

# questo per fare G personalizzato solo su diagonale e appena fuori di uno
for (i in 1:(p-1)) {
  G[i, i+1] <- 1
  G[i+1, i] <- 1
}

# Questo per fare G da chains o chains_try, in base a quel che vuoi (vedi poco sopra
# dopo "graph estimation")
G = G_est

# questo per fare G come esperti
expert_cpn_nodes <- c(4, 6, 9, 13, 18, 22, 28, 33,40)
p == max(expert_cpn_nodes)
starts <- c(1, expert_cpn_nodes[-length(expert_cpn_nodes)] + 1)
ends   <- expert_cpn_nodes
# groups <- Map(seq, starts, ends)
# names(groups) <- paste0("g", seq_along(groups))
# groups
# group_connections <- list(
#   g1 = c("g2", "g3", "g9"),
#   g2 = c("g1", "g3", "g4"),
#   g3 = c("g1", "g2", "g4", "g5", "g8", "g9"),
#   g4 = c("g2", "g3"),
#   g5 = c("g3", "g9"),
#   g6 = character(0),
#   g7 = c("g8"),
#   g8 = c("g7", "g9"),
#   g9 = c("g8", "g3", "g5")
# )
# G <- matrix(0, p, p)
# for (g in names(group_connections)) {
#   for (h in group_connections[[g]]) {
#     nodes_g <- groups[[g]]
#     nodes_h <- groups[[h]]
#     
#     G[nodes_g, nodes_h] <- 1
#     G[nodes_h, nodes_g] <- 1
#   }
# }
# diag(G) <- 0
# isSymmetric(G)
# check_connection <- function(g, h) {
#   any(G[groups[[g]], groups[[h]]] == 1)
# }
# check_connection("g1", "g3")  # TRUE
# check_connection("g6", "g3")  # FALSE
# check_connection("g7", "g8")  # TRUE
# G_experts = G # done this to save as G_experts and not G (it may be a problem)
# save(G_experts, file = "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/graph_experts.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/graph_experts.RData")
G = G_experts # do this because here calling it G is not a problem
# Vedi se G simulato va bene
ACheatmap(
  G+diag(p),
  use_x11_device = F,
  horizontal = F,
  main = "True Graph",
  center_value = NULL,
  col.upper = "darkred",
  col.center = "grey50",
  col.lower = "white"
)



# Precisione
d_ <- p + 2
D_ <- diag(p)

Omega <- rgwish(adj = G, b = d_, D = D_)
round(Omega,3)

isSymmetric(Omega)                    # TRUE
all(eigen(Omega)$values > 0)          # TRUE

Sigma <- solve(Omega)
round(Sigma,3)

# Vedi se Precisione e VarCov simulati da G vanno bene
ACheatmap(
  Omega - diag(diag(Omega)),
  use_x11_device = F,
  horizontal = T,
  main = "True Precision matrix",
  center_value = 0,
  col.upper = "darkred",
  col.center = "white",
  col.lower = "skyblue"
)
ACheatmap(
  Sigma - diag(diag(Sigma)),
  use_x11_device = F,
  horizontal = T,
  main = "True VarCov matrix",
  center_value = 0,
  col.upper = "darkred",
  col.center = "white",
  col.lower = "skyblue"
)

# mean of betas
# mu_mat <- do.call(rbind, chains$mu)
# mu_betas <- colMeans(mu_mat)
mu_betas <- chains_last_iter$mu[[1]]
mu_betas = round(mu_betas,3)

n_sim = n
betas <- rmvnorm(n_sim, mu_betas[1:p], Sigma)

betas %>% head()
betas %>% dim()

par(mfrow=c(1,1))
ACheatmap(
  t(betas),   
  use_x11_device = F,
  horizontal = F,
  main = "Estimated Beta matrix",
  center_value = NULL,
  col.upper = "darkred",
  col.center = "orange",
  col.lower = "lightyellow"
)


# Gibbs -------------------------------------------------------------------
if ("package:BDgraph" %in% search()) {
  detach("package:BDgraph", unload = TRUE, character.only = TRUE)
}
find("bdgraph")        # Should show "package:FGM"
args(FGM::bdgraph)     # Check which arguments are allowed

alpha_target           = 0.234
alpha_add              = 0.5
adaptation_step        = 1/(1000*p)
seed                   = 22111996
# run from here, this is the algorithm
n_sim_gibbs = 10000
burn_in_ = 1000
chains_ <- list(
  Beta = vector("list", length = n_sim_gibbs),
  mu = vector("list", length = n_sim_gibbs),
  #tau_eps = vector("list", length = n_sim_gibbs),
  K = vector("list", length = n_sim_gibbs),
  G = vector("list", length = n_sim_gibbs),
  z = vector("list", length = n_sim_gibbs),
  rho = vector("list", length = n_sim_gibbs),
  time = vector("list", length = n_sim_gibbs), 
  sigma = vector("list", length = n_sim_gibbs),
  theta = vector("list", length = n_sim_gibbs),
  weights_a = vector("list", length = n_sim_gibbs),
  weights_d = vector("list", length = n_sim_gibbs),
  bd_graph_start = vector("list", length = n_sim_gibbs), # to check graph G for likelihood of partition
  total_weights = vector("list", length = n_sim_gibbs) # to check graph G for likelihood of partition
) 
# Initialization of the chains
chains_$Beta[[1]] <- t(betas)       
chains_$mu[[1]] <- mu_betas
# chains_$tau_eps[[1]] <- rnorm(1, 1726.493, 9.266465)  # values taken from mean and sd of posterior chain
chains_$K[[1]] <- matrix(0,p,p)
chains_$G[[1]] <- G # matrix(0,p,p) or G if updating or not updating graph
chains_$z[[1]] <- rep(1,p) 
if(expert_cpn_nodes[length(expert_cpn_nodes)] != 40){expert_cpn_nodes = c(expert_cpn_nodes,40)}
chains_$rho[[1]] <- diff(c(0,expert_cpn_nodes))
chains_$time <- 0
chains_$sigma <- 0.0001 
chains_$theta <- 2
chains_$weights_a[[1]] <- rep(1,p-1)
chains_$weights_d[[1]] <- rep(1,p-1)
chains_$bd_graph_start[[1]] <- NULL # to check graph G for likelihood of partition
chains_$total_weights[[1]] <- 0 # to check graph G for likelihood of partition
# initialization of parameters for set_options
weights_a <- rep(1,p-1)
weights_d <- rep(1,p-1)
total_weights <- 0       
total_K <-  matrix(0,p,p)
total_graphs <-  G # matrix(0,p,p) or G if updating or not updating graph
graph_start <- G # NULL or G
s=2
s_greater_5000 = F
s_greater_10000 = F
for(s in 2:n_sim_gibbs){
  if(s%%100==0){print(s)}
  # Save Beta
  chains_$Beta[[s]] <- t(rmvnorm(n_sim, mu_betas[1:p], Sigma))
  # Save mu
  chains_$mu[[s]] <- rnorm(p, mu_betas[1:p], diag(Sigma)/p)
  # Save tau
  # chains_$tau_eps[[s]] <- rnorm(1, 1726.493, 9.266465)
  
  options_ = set_options(
    sigma_prior_0 = 0.0001,
    sigma_prior_parameters = list("a"=initialization_values$a_sigma,"b"=initialization_values$b_sigma,
                                  "c"=initialization_values$c_sigma,"d"=initialization_values$d_sigma),
    theta_prior_0 = 2,
    theta_prior_parameters=list("c"=initialization_values$c_theta,"d"=initialization_values$d_theta),
    rho0=chains_$rho[[s-1]],    
    weights_a0 = weights_a,
    weights_d0 = weights_d,
    total_weights0 = total_weights,
    total_K0 = total_K,
    total_graphs0 = total_graphs,
    graph = graph_start,
    alpha_target = alpha_target,
    beta_mu = initialization_values$graph_density, 
    beta_sig2 = initialization_values$beta_sig2, 
    d = initialization_values$d, 
    alpha_add = alpha_add, 
    adaptation_step = adaptation_step,
    update_sigma_prior = T,
    update_theta_prior = T,
    update_weights = T,
    update_partition = T,
    update_graph = T,
    perform_shuffle = T
  )
  # if(s <= 5000){
  #   # Run an iteration of the Gibbs Sampler
  #   n_iter_res_ = 1
  #   res_ <- Gibbs_sampler(
  #     data = t(chains_$Beta[[s]] - chains_$mu[[s]]),
  #     niter = n_iter_res_, nburn = 0, thin = 1,
  #     options = options_,
  #     seed = seed,
  #     print = FALSE,
  #     s = s # Luciano: Added this for weight adaptivity
  #   )
  # }else if (s > 5000 & s <= 10000){
  #   if(!s_greater_5000)print('iters of main Gibbs > 5000, now doing 10 inner gibbs for each iter of outer Gibbs')
  #   s_greater_5000 = T
  #   n_iter_res_ = 10
  #   res_ <- Gibbs_sampler(
  #     data = t(chains_$Beta[[s]] - chains_$mu[[s]]),
  #     niter = n_iter_res_, nburn = 0, thin = 1,
  #     options = options_,
  #     seed = seed,
  #     print = FALSE,
  #     s = s # Luciano: Added this for weight adaptivity
  #   )
  # }else{
  #   if(!s_greater_10000)print('iters of main Gibbs > 10000, now doing 100 inner gibbs for each iter of outer Gibbs')
  #   s_greater_10000 = T
  #   n_iter_res_ = 100
  #   res_ <- Gibbs_sampler(
  #     data = t(chains_$Beta[[s]] - chains_$mu[[s]]),
  #     niter = n_iter_res_, nburn = 0, thin = 1,
  #     options = options_,
  #     seed = seed,
  #     print = FALSE,
  #     s = s # Luciano: Added this for weight adaptivity
  #   )
  # }
  
  # Run an iteration of the Gibbs Sampler
  n_iter_res_ = 1
  res_ <- Gibbs_sampler(
    data = t(chains_$Beta[[s]] - chains_$mu[[s]]),
    niter = n_iter_res_, nburn = 0, thin = 1,
    options = options_,
    seed = seed,
    print = FALSE,
    s = s # Luciano: Added this for weight adaptivity
  )
  z = do.call(rbind, lapply(res_$rho, rho_to_z))
  #z = do.call(rbind, lapply(res_$rho[[n_iter_res_]], rho_to_z))
  # Save rho
  chains_$rho[[s]] <- res_$rho[[1]]
  chains_$rho[[s]] <- res_$rho[[n_iter_res_]]
  # Save K
  #chains_$K[[s]] <- res_$K [[1]]
  chains_$K[[s]] <- res_$K[[n_iter_res_]]
  # Save G
  #chains_$G[[s]] <- res_$G [[1]]    
  chains_$G[[s]] <- res_$G [[n_iter_res_]]    
  # Save z
  chains_$z[[s]] <- z      
  # Save times for each K
  chains_$time[[s]] <- res_$execution_time
  # Save sigma and theta
  # chains_$sigma[[s]] <- res_$sigma[[1]]
  # chains_$theta[[s]] <- res_$theta[[1]]
  chains_$sigma[[s]] <- res_$sigma[[n_iter_res_]]
  chains_$theta[[s]] <- res_$theta[[n_iter_res_]]
  # Save weights
  # chains_$weights_a[[s]] <- res_$weights_a[[1]]
  # chains_$weights_d[[s]] <- res_$weights_d[[1]]
  chains_$weights_a[[s]] <- res_$weights_a[[n_iter_res_]]
  chains_$weights_d[[s]] <- res_$weights_d[[n_iter_res_]]
  # Update quantities for the next iteration
  # weights_a <- res_$weights_a[[1]]
  # weights_d <- res_$weights_d[[1]]
  # total_weights <- res_$total_weights
  # total_K <- res_$total_K[[1]]
  # total_graphs <- res_$total_graphs[[1]]
  # graph_start = res_$bdgraph_start
  # 
  # chains_$bd_graph_start[[s]] = res_$bdgraph_start # to check graph G for likelihood of partition
  # chains_$total_weights[[s]] = res_$total_weights # to check graph G for likelihood of partition

  weights_a <- res_$weights_a[[n_iter_res_]]
  weights_d <- res_$weights_d[[n_iter_res_]]
  total_weights <- res_$total_weights
  total_K <- res_$total_K[[n_iter_res_]]
  total_graphs <- res_$total_graphs[[n_iter_res_]]
  graph_start = res_$bdgraph_start

  chains_$bd_graph_start[[s]] = res_$bdgraph_start # to check graph G for likelihood of partition
  chains_$total_weights[[s]] = res_$total_weights # to check graph G for likelihood of partition
}

lapply(chains_, tail, 1)

## 1. Plot smoothed curves -------------------------------------------------
# Compute the mean of Beta in order to have data_post
sum_Beta <- matrix(0, p, n)
for(i in (burn_in_+1):n_sim_gibbs){
  sum_Beta <- sum_Beta + chains_$Beta[[i]]
}

mean_Beta <- sum_Beta/(n_sim_gibbs-burn_in_)
data_post <- BaseMat %*% mean_Beta
#data_post <- BaseMat %*% chains$Beta[[niter]]
# dim(mean_Beta)
# dim(BaseMat)
# dim(data_post)
# Compute the x value, create the basis and the functional object
x <- seq(0, 1, length.out=r)
basis <- create.bspline.basis(rangeval=range(x), nbasis=p, norder=3) 
data.fd <- Data2fd(y = data_post, argvals = x, basisobj = basis)
par(mfrow=c(2,3))
idx <- seq(1, n, by = 60)
idx = idx[1:6]
idx
for (i in idx) {
  plot.fd(
    data.fd[i,], 
    main = paste("Smoothed curve", i),
    ylim = c(-1, 3)
  )
  lines(x, data[i,], col = 'red')
}

## 2. Plot of the final Beta matrix ----------------------------------------
par(mfrow=c(1,1))
ACheatmap(
  chains_$Beta[[n_sim_gibbs]],  
  use_x11_device = F,
  horizontal = F,
  main = "Estimated Beta matrix",
  center_value = NULL,
  col.upper = "darkred",
  col.center = "orange",
  col.lower = "lightyellow"
)

#
## 3. Traceplots (tau_eps, mu, beta) ---------------------------------------

# tau_eps
tau_plot <- unlist(chains_$tau_eps)
tau_plot <- tau_plot[(burn_in_+1):n_sim_gibbs]
plot(ts(mcmc(tau_plot)))

# mu
mu_plot <- matrix(0, n_sim_gibbs, p)
for(i in 1:n_sim_gibbs){
  mu_plot[i, ] <- chains_$mu[[i]]
}
par(mfrow=c(1,3))
idx = c(2,10,20)
for (i in idx) {
  plot(ts(mcmc(mu_plot[, i])), ylim=c(0.275,1.05))
}

# first element of first beta # chains_$Beta[[i]] = p x n
beta1_plot <- rep(0, n_sim_gibbs)
for(i in 1:n_sim_gibbs){
  beta1_plot[i] <- chains_$Beta[[i]][1,1]
}
# and 10th element of first beta
beta10_plot <- rep(0, n_sim_gibbs)
for(i in 1:n_sim_gibbs){
  beta10_plot[i] <- chains_$Beta[[i]][10,1]
}

par(mfrow=c(1,2))
plot(ts(mcmc(beta1_plot)))
plot(ts(mcmc(beta10_plot)))

## 4. PYP parameters (sigma/theta) -----------------------------------------
par(mfrow=c(1,2))

plot(chains_$sigma, type = "l", main = 'Sigma')
abline(h = max(chains_$sigma), lty = 2, col = "red")
abline(h = min(chains_$sigma), lty = 2, col = "red")

plot(chains_$theta, type = "l", main = 'Theta')
abline(h = min(chains_$theta), lty = 2, col = "red")
abline(h = max(chains_$theta), lty = 2, col = "red")

dtheta = density(chains_$theta)
plot(dtheta$x, dtheta$y, type = "l", main = 'Kernel density of theta')
dsigma = density(chains_$sigma)
plot(dsigma$x, dsigma$y, type = "l", main = 'Kernel density of sigma')

# plot with prior if sigma fix
par(mfrow=c(1,1))
dtheta <- density(chains_$theta)
plot(dtheta$x, dtheta$y, type = "l", main = "Kernel density of theta",
     xlab = "theta", ylab = "density"#, 
     #ylim = c(0, 2.5)
)
# Prior: theta + sigma ~ Gamma(1,1)
#sigma_plot <- 0.99
x_prior <- dtheta$x
# Avoid negative x for gamma (optional but recommended)
valid <- x_prior + sigma_plot > 0
prior <- dgamma(x_prior[valid] + sigma_plot, shape = 1, rate = 1)
lines(  x_prior[valid], prior,col = "red", lwd = 2, lty = 2)

# plot with prior if sigma free 
par(mfrow=c(1,2))
# theta+sigma = x ~ exp(theta+sigma)
dtheta <- density(chains_$theta)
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
dsigma <- density(chains_$sigma)
plot(dsigma$x, dsigma$y, type="l", 
     main="Kernel density of sigma",
     xlab="sigma", ylab="density")
# Prior for sigma: Beta(1,1) = Uniform(0,1)
sigma_grid <- dsigma$x
prior_sigma <- dbeta(sigma_grid, 1, 1)  # equals 1 on [0,1]
lines(sigma_grid, prior_sigma, col="red", lwd=2, lty=2)

# Posterior analysis ------------------------------------------------------
## Recomputing the partition in other forms and the number of groups
rho <- chains_$rho
# rho_from_res_ <- res_$rho
# rho_from_res_ %>% tail()

r_cpn = do.call(rbind, lapply(chains_$rho, rho_to_r))
r_cpn = cbind(r_cpn, rep(1,nrow(r_cpn)) )

# r_cpn_from_res_ = do.call(rbind, lapply(rho_from_res_, rho_to_r))
# r_cpn_from_res_ = cbind(r_cpn_from_res_, rep(1,nrow(r_cpn_from_res_)) )

dim(r_cpn) 
head(r_cpn)
tail(r_cpn)
# tail(r_cpn_from_res_)
# r_cpn is a Niter x p matrix. r_cpn[,p] = 1 for each iteration

z = do.call(rbind, lapply(chains_$rho, rho_to_z))

# z_from_res_ = do.call(rbind, lapply(rho_from_res_, rho_to_z))

head(z)
tail(z)

# tail(z_from_res_)

num_clusters = do.call(rbind, lapply(chains_$rho, length))
num_clusters = as.vector(num_clusters)

# num_clusters_from_res_ = do.call(rbind, lapply(rho_from_res_, length))
# num_clusters_from_res_ = as.vector(num_clusters_from_res_)

## Evolution of the number of clusters -------------------------------------
num_clusters = tail(num_clusters, n_sim_gibbs-burn_in_) # burnin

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

# plot(
#   x = seq_along(num_clusters_from_res_),
#   y = num_clusters_from_res_,
#   type = "n",
#   xlab = "Iterations",
#   ylab = "# groups",
#   main = " "
# )
# lines(x = seq_along(num_clusters_from_res_), y = num_clusters_from_res_)

maxK = max(num_clusters)
TabK = tabulate(num_clusters, nbins = maxK)/(n_sim_gibbs-burn_in_)
ylabels = round(seq(0, max(TabK), length.out = 5),digits = 2)

# bars_names = 1:maxK
# par(mfrow = c(1,1), mgp=c(2.5,0.5,0), mar = c(2,4,1,0))
# barplot( height = TabK, 
#          names.arg = bars_names, las = 2, 
#          col = "grey45", border = NA,
#          cex.names = 0.8,
#          ylim = c(0,max(TabK)*1.05),
#          main = " ", ylab = "P(M|data)", xlab = " ",
#          yaxt = "n", las = 1 )
# axis( side = 2, at = ylabels, las = 1)

par(mfrow = c(1,1), mar = c(2,2,2,1), bty = "l")
barplot(prop.table(table(num_clusters)), main = "Number of groups")
# barplot(prop.table(table(num_clusters_from_res_)), main = "Number of groups")

## Barplot of changepoints -------------------------------------------------
par(mfrow = c(1,1), mar = c(2,2,2,1), bty = "l")
r_no_final = r_cpn[,1:(p-1)]
r_no_final

# r_no_final_from_res_ = r_cpn_from_res_[,1:(p-1)]
# r_no_final_from_res_

colSums(r_no_final)

bar_heights = colSums(r_no_final)
bar_heights_norm = colSums(r_no_final)/nrow(r_no_final)
bars_names = as.character(1:(p-1))

# bar_heights_from_res_ = colSums(r_no_final_from_res_)
# bar_heights_norm_from_res_ = colSums(r_no_final_from_res_)/nrow(r_no_final_from_res_)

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

# bar_colors_from_res_ <- rep("grey45", length(bar_heights_norm_from_res_))
# bar_colors_from_res_[expert_cpn_nodes] <- "red"
# barplot(
#   height = bar_heights_norm_from_res_,
#   names.arg = bars_names,
#   las = 2,
#   col = bar_colors_from_res_,   # Use the new color vector
#   border = NA,
#   cex.names = 0.8,
#   ylim = c(0, max(bar_heights_norm_from_res_) + 0.05),
#   main = " ", ylab = "Post. prob.", xlab = "Node",
#   yaxt = "n", las = 1
# )
# axis(
#   side = 2,
#   at = round(seq(0, max(bar_heights_norm_from_res_), length.out = 5), digits = 2),
#   las = 1
# )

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

# Graph analysis ----------------------------------------------------------

# Extract last plinks
last_plinks = tail(chains_$G, n=1)[[1]]
# last_plinks_from_res_ = tail(res_$G, n=1)[[1]]
# Criterion 1 to select the threshold (should not work very well) and assign final graph
threshold = 0.75
G_est <- matrix(0,p,p)
G_est[which(last_plinks>threshold)] = 1
#Criterion 2 to select the threshold
bfdr_select = BFDR_selection(last_plinks, tol = seq(0.1, 1, by = 0.001))
#bfdr_select_from_res_ = BFDR_selection(last_plinks_from_res_, tol = seq(0.1, 1, by = 0.001))
# Inspect the threshold and assign final graph
bfdr_select$best_treshold
#bfdr_select_from_res_$best_treshold
G_est = bfdr_select$best_truncated_graph
#G_est_from_res_ = bfdr_select_from_res_$best_truncated_graph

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

# graph from chains_
par(mfrow = c(1,2))
ACheatmap(
  G_est+diag(p),
  use_x11_device = F,
  horizontal = F,
  main = "Estimated Graph",
  center_value = NULL,
  col.upper = "darkred",
  col.center = "grey50",
  col.lower = "white"
)
ACheatmap(
  G+diag(p),
  use_x11_device = F,
  horizontal = F,
  main = "True Graph",
  center_value = NULL,
  col.upper = "darkred",
  col.center = "grey50",
  col.lower = "white"
)


# bdgraph
par(mfrow = c(1,1))
for (i in seq(2,n_sim_gibbs,100)) {
  print(
    ACheatmap(
      chains_$bd_graph_start[[i]],
      use_x11_device = F,
      horizontal = F,
      main = paste0("Estimated BDGraph, iter: ",i),
      center_value = NULL,
      col.upper = "darkred",
      col.center = "grey50",
      col.lower = "white"
    )
  )
  cat("Press enter to continue to the next plot (or type 'quit' to exit): ")
  input <- readline()
  if (tolower(input) == "quit") {
    break
  }
  dev.off()
}
 
# print(
#   ACheatmap(
#     res_$bdgraph_start,
#     use_x11_device = F,
#     horizontal = F,
#     main = paste0("Estimated BDGraph from res"),
#     center_value = NULL,
#     col.upper = "darkred",
#     col.center = "grey50",
#     col.lower = "white"
#   )
# )


# from res_
# par(mfrow = c(1,2))
# ACheatmap(
#   G_est_from_res_+diag(p),
#   use_x11_device = F,
#   horizontal = F,
#   main = "Estimated Graph",
#   center_value = NULL,
#   col.upper = "darkred",
#   col.center = "grey50",
#   col.lower = "white"
# )
# ACheatmap(
#   G+diag(p),
#   use_x11_device = F,
#   horizontal = F,
#   main = "True Graph",
#   center_value = NULL,
#   col.upper = "darkred",
#   col.center = "grey50",
#   col.lower = "white"
# )
par(mfrow = c(1,2))
ACheatmap(
  tail(chains_$K,n=1)[[1]]-diag(diag(tail(chains_$K,n=1)[[1]])),
  use_x11_device = F,
  horizontal = T,
  main = "Estimated Precision matrix",
  center_value = 0,
  col.upper = "darkred",
  col.center = "white",
  col.lower = "skyblue"
)
ACheatmap(
  Omega - diag(diag(Omega)),
  use_x11_device = F,
  horizontal = T,
  main = "True Precision matrix",
  center_value = 0,
  col.upper = "darkred",
  col.center = "white",
  col.lower = "skyblue"
)


# ACheatmap(
#   tail(res_$K,n=1)[[1]]-diag(diag(tail(res_$K,n=1)[[1]])),
#   use_x11_device = F,
#   horizontal = T,
#   main = "Estimated Precision matrix from res_",
#   center_value = 0,
#   col.upper = "darkred",
#   col.center = "white",
#   col.lower = "skyblue"
# )
# ACheatmap(
#   Omega - diag(diag(Omega)),
#   use_x11_device = F,
#   horizontal = T,
#   main = "True Precision matrix",
#   center_value = 0,
#   col.upper = "darkred",
#   col.center = "white",
#   col.lower = "skyblue"
# )
