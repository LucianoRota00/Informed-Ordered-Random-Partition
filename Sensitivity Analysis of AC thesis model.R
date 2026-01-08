# Load data and plot ------------------------------------------------------
load("C:\\Users\\lucia\\Desktop\\PhD\\my collaborations\\Alessandro Colombi work\\data\\purees.Rdat")
curves = purees$data
wavelengths = purees$wavelengths
strawberry <- curves[which(curves$Group == "Strawberry"), ]
data = strawberry[,-1]*100
data = as.matrix(data)    # n x r

range_x = range(wavelengths)

data_W <- t(as.matrix(data))
basis <- create.bspline.basis(rangeval=range(wavelengths), nbasis=p, norder=3) 
data.fd <- Data2fd(y = data_W, argvals = wavelengths, basisobj = basis)

BaseMat <- eval.basis(wavelengths,basis) # matrix r x p 

# # Compute quantities for function UpdateParamGSL
# tbase_base = t(BaseMat)%*%BaseMat  # p x p (phi_t * phi)
# tbase_data = t(BaseMat)%*%t(data)  # p x n (phi_t * Y_t) 
# Sdata = sum(diag(data%*%t(data))) 



# Chains ------------------------------------------------------------------
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_fixed_theta_sigma.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_fixed_theta_sigma_sparse_edge_prior.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_fixed_theta_sigma_lowinfo_edge_prior.RData")

load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma_lowinfo_edge_prior.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma_sparse_edge_prior.RData")

# Di questi non sono salvati i beta e le cose che non interessano, ma solo 
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma0001.RData")
#sigma_plot = 0.0001
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma01.RData")
#sigma_plot = 0.01
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma1.RData")
#sigma_plot = 0.1
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma5.RData")
#sigma_plot = 0.5
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma99.RData")
#sigma_plot = 0.99


load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma0001_extreme_edge_prior.RData")
#sigma_plot = 0.0001
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma_extreme_edge_prior.RData")

# # from here loading the chains with real adaptive weigths
# ###### h=1/(100*p) ###
# niter   <- 50000
# burn_in <- 10000
# 
# tictoc::tic()
# chains_h1000 = Gibbs_sampler_update(
#   set_UpdateParamsGSL_list,
#   niter,
#   initialization_values,
#   alpha_target           = 0.234,
#   alpha_add              = 0.5,
#   adaptation_step        = 1/(1000*p),
#   seed                   = 22111996,
#   update_sigma_prior     = T, #T,
#   update_theta_prior     = T, #T,
#   update_weights         = TRUE,
#   update_partition       = TRUE,
#   update_graph           = TRUE,
#   perform_shuffle        = TRUE
# )
# tictoc::toc()
# beepr::beep()
# 
# ###### h=1/(100*p) ###
# niter   <- 50000
# burn_in <- 10000
# 
# tictoc::tic()
# chains_h100 = Gibbs_sampler_update(
#   set_UpdateParamsGSL_list,
#   niter,
#   initialization_values,
#   alpha_target           = 0.234,
#   alpha_add              = 0.5,
#   adaptation_step        = 1/(100*p),
#   seed                   = 22111996,
#   update_sigma_prior     = T, #T,
#   update_theta_prior     = T, #T,
#   update_weights         = TRUE,
#   update_partition       = TRUE,
#   update_graph           = TRUE,
#   perform_shuffle        = TRUE
# )
# tictoc::toc()
# beepr::beep()
# 
# ###### h=1/(10*p) ###
# niter   <- 50000
# burn_in <- 10000
# 
# tictoc::tic()
# chains_h10 = Gibbs_sampler_update(
#   set_UpdateParamsGSL_list,
#   niter,
#   initialization_values,
#   alpha_target           = 0.234,
#   alpha_add              = 0.5,
#   adaptation_step        = 1/(10*p),
#   seed                   = 22111996,
#   update_sigma_prior     = T, #T,
#   update_theta_prior     = T, #T,
#   update_weights         = TRUE,
#   update_partition       = TRUE,
#   update_graph           = TRUE,
#   perform_shuffle        = TRUE
# )
# tictoc::toc()
# beepr::beep()


# save(chains,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma_h1000.RData")
# save(chains,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_fixed_theta_sigma_h100.RData")
# save(chains,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_fixed_theta_sigma_h10.RData")


# h = 1/(1000*p)  
# h = 1/(100*p)  
# h = 1/(10*p)  
# a_add_minus_a_trgt = (0.5-0.234)
# s=1000
# t_div_p = s/p
# w_a = rep(1,p-1)
# for(s in 1:50000){
#   w_a_updated = exp(log(w_a) + (h/t_div_p) * a_add_minus_a_trgt )
#   w_a = w_a_updated
# }
# w_a_updated

chains = chains_h10
chains = chains_h100
chains = chains_h1000

## 0. Inspecting weights ----------------------------------------
chains_h10$weights_a[[niter]]
chains_h10$weights_d[[niter]]

chains_h100$weights_a[[niter]]
chains_h1000$weights_d[[niter]]


chains$theta
chains$sigma
sigma_plot



chains$Beta[50000]

p =  40
n = dim(data)[1]
r = dim(data)[2]

niter   <- 50000
burn_in <- 10000

# ## ALPHA PARAMS OF THE BETA DISTRIB OF THE EDGES' PROB
# in "option = set_options()" inside "gibbs_sampler_update" there is:
# beta_mu = initialization_values$graph_density
# beta_sig2 = initialization_values$beta_sig2
# they are set in purees_data_Tesi25.R in initialization_values = set_initialization():
graph_density_modify = 0.5 # options: 0.8 or 0.2 or 0.5 OR (EXTREME) 0.5
beta_sig2_modify     = 0.2499 # options: 0.01 or 0.01 or 0.05 (yes first two are equal) OR (EXTREME) 0.245098
graph_density_modify*(1-graph_density_modify)
alpha_beta = estimate_Beta_params(mu = graph_density_modify, var = beta_sig2_modify)
alpha_beta
alpha = alpha_beta$alpha
beta = alpha_beta$beta

df <- data.frame(
  x = seq(0, 1, length.out = 500)
)
df$dens <- dbeta(df$x, alpha, beta)
ggplot(df, aes(x, dens)) +
  geom_line(linewidth = 1.2) +
  labs(
    title = "Beta Distribution Density",
    x = "Q_rs",
    y = "Density"
  ) +
  theme_minimal()


## 1. Plot smoothed curves -------------------------------------------------
# Compute the mean of Beta in order to have data_post
sum_Beta <- matrix(0, p, n)
for(i in (burn_in+1):niter){
  sum_Beta <- sum_Beta + chains$Beta[[i]]
}
mean_Beta <- sum_Beta/(niter-burn_in)
data_post <- BaseMat %*% mean_Beta
dim(mean_Beta)
dim(BaseMat)
dim(data_post)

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
par(mfrow=c(1,1))
dtheta <- density(chains$theta)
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
sigma_grid <- dsigma$x
prior_sigma <- dbeta(sigma_grid, 1, 1)  # equals 1 on [0,1]
lines(sigma_grid, prior_sigma, col="red", lwd=2, lty=2)

# Posterior analysis ------------------------------------------------------
## Recomputing the partition in other forms and the number of groups
rho <- chains$rho

r_cpn = do.call(rbind, lapply(chains$rho, rho_to_r))
r_cpn = cbind(r_cpn, rep(1,nrow(r_cpn)) )
dim(r_cpn) 
tail(r_cpn)
# r_cpn is a Niter x p matrix. r_cpn[,p] = 1 for each iteration

z = do.call(rbind, lapply(chains$rho, rho_to_z))
head(z)
tail(z)
num_clusters = do.call(rbind, lapply(chains$rho, length))
num_clusters = as.vector(num_clusters)

## Evolution of the number of clusters -------------------------------------

num_clusters = tail(num_clusters, 40000) # burnin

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
barplot( height = TabK, 
         names.arg = bars_names, las = 2, 
         col = "grey45", border = NA,
         cex.names = 0.8,
         ylim = c(0,max(TabK)*1.05),
         main = " ", ylab = "P(M|data)", xlab = " ",
         yaxt = "n", las = 1 )
axis( side = 2, at = ylabels, las = 1)

par(mfrow = c(1,1), mar = c(2,2,2,1), bty = "l")
barplot(prop.table(table(num_clusters)), main = "Number of groups")

## Barplot of changepoints -------------------------------------------------
par(mfrow = c(1,1), mar = c(2,2,2,1), bty = "l")
r_no_final = r_cpn[,1:(p-1)]
r_no_final
colSums(r_no_final)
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



# Graph analysis ----------------------------------------------------------
# Extract last plinks
last_plinks = tail(chains$G, n=1)[[1]]

# Criterion 1 to select the threshold (should not work very well) and assign final graph
threshold = 0.5
G_est <- matrix(0,p,p)
G_est[which(last_plinks>threshold)] = 1

#Criterion 2 to select the threshold
bfdr_select = BFDR_selection(last_plinks, tol = seq(0.1, 1, by = 0.001))

# Inspect the threshold and assign final graph
bfdr_select$best_treshold
G_est = bfdr_select$best_truncated_graph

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
  main = "Estimated Graph",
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


# Posterior Quantitative Comparison -----------------------------------------
# theta and sigma or fixed or free and different alphas ---------------------
# Compute posterior summaries after loading a chain
extract_summary <- function(label, graph_density, var_beta, mean_Beta, chains, burn_in, niter) {
  # 0. alpha parameters
  alpha_params = estimate_Beta_params(graph_density,var_beta)
  alpha1 = alpha_params$alpha
  alpha2 = alpha_params$beta
  # 1. Compute mean coefficients across all observations after
  # averaging over iterations
  beta_mean_vec <- as.numeric(rowMeans(mean_Beta))   # length 40
  # NB we will not report mu of beta coefficients, or mean/sd/ci for the 
  # mu and the betas because for all models we have same results more or less
  # and because too much (40 coefficients, it becomes cumbersome)
  
  # 2. tau_eps
  tau_vec <- as.numeric(unlist(chains$tau_eps))
  tau_vec <- tau_vec[(burn_in+1):niter]
  
  tau_mean <- mean(tau_vec)
  tau_sd <- sd(tau_vec)
  tau_ci <- quantile(tau_vec, c(0.025, 0.975))
  
  # 3. theta and sigma (lists → numeric vectors)
  theta_vec <- as.numeric(unlist(chains$theta))
  sigma_vec <- as.numeric(unlist(chains$sigma))
  
  theta_vec <- theta_vec[(burn_in+1):niter]
  sigma_vec <- sigma_vec[(burn_in+1):niter]
  
  theta_mean <- mean(theta_vec)
  theta_sd <- sd(theta_vec)
  theta_ci <- quantile(theta_vec, c(0.025, 0.975))
  
  sigma_mean <- mean(sigma_vec)
  sigma_sd <- sd(sigma_vec)
  sigma_ci <- quantile(sigma_vec, c(0.025, 0.975))
  
  # 4. Number of clusters
  num_clusters = do.call(rbind, lapply(chains$rho, length))
  num_clusters = as.vector(num_clusters)
  num_clusters <- num_clusters[(burn_in+1):niter]
  
  K_mean <- mean(num_clusters)
  K_sd <- sd(num_clusters)
  K_ci <- quantile(num_clusters, c(0.025, 0.975))
  
  # 5. CPN probabilities
  r = do.call(rbind, lapply(chains$rho, rho_to_r))
  r = cbind(r, rep(1,nrow(r)) )
  r_no_final = r[,1:(p-1)]
  bar_heights = colSums(r_no_final)
  bar_heights_norm = colSums(r_no_final)/nrow(r_no_final)
  
  cpn_vec <- as.numeric(bar_heights_norm)
  cpn_mean <- mean(cpn_vec)
  cpn_sd <- sd(cpn_vec)
  cpn_ci <- quantile(cpn_vec, c(0.025, 0.975))
  
  # top 10 largest probabilities
  top10_idx <- order(cpn_vec, decreasing = TRUE)[1:10]
  top10_prob <- cpn_vec[top10_idx]
  
  top10_df <- tibble(
    Nodes = top10_idx,
    Probs = round(top10_prob, 3)
  )

  # Return output
  list(
    Model = label,
    Alpha_parameters = c(alpha1,alpha2),
    Beta_vec = round(beta_mean_vec, 3),
    Tau_mean = round(tau_mean, 3),
    Tau_sd = round(tau_sd, 3),
    Tau_CI = round(tau_ci, 3),
    Theta_mean = round(theta_mean, 3),
    Theta_sd = round(theta_sd, 3),
    Theta_CI = round(theta_ci, 3),
    Sigma_mean = round(sigma_mean, 3),
    Sigma_sd = round(sigma_sd, 3),
    Sigma_CI = round(sigma_ci, 3),
    NumClusters_mean = round(K_mean, 3),
    NumClusters_sd = round(K_sd, 3),
    NumClusters_CI = round(K_ci, 3),
    CPN_mean = round(cpn_mean, 3),
    CPN_sd = round(cpn_sd, 3),
    CPN_CI = round(cpn_ci, 3),
    CPN_top10 = top10_df
  )
}

# The following is to produce the summaries:

# # mod 0: fixed theta sigma, dense graph prior (graph_density = 0.8, beta_sig2 = 0.01)
# load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_fixed_theta_sigma.RData")
# label = "chains_fixed_theta_sigma"
# 
# sum_Beta <- matrix(0, p, n)
# for(i in (burn_in+1):niter){
#   sum_Beta <- sum_Beta + chains$Beta[[i]]
# }
# mean_Beta <- sum_Beta/(niter-burn_in)
# 
# summaries_fixed_theta_sigma =
#   extract_summary(label = label, graph_density = 0.8, var_beta = 0.01,
#                   mean_Beta = mean_Beta, chains = chains,
#                   burn_in = burn_in, niter = niter)
# summaries_fixed_theta_sigma$Theta_mean # fixed to 2 (see initialization_values$theta)
# summaries_fixed_theta_sigma$Theta_sd   # bc const
# summaries_fixed_theta_sigma$Sigma_mean # it is not zero  but it must be set to true, it gives so because we rounded by 3
# summaries_fixed_theta_sigma$Sigma_sd   # bc const
# summaries_fixed_theta_sigma$Sigma_CI   # it is zero but it must be set to true 
# summaries_fixed_theta_sigma$Sigma_mean = 0.0001
# summaries_fixed_theta_sigma$Sigma_CI[1] = 0.0001
# summaries_fixed_theta_sigma$Sigma_CI[2] = 0.0001
# summaries_fixed_theta_sigma
# save(summaries_fixed_theta_sigma,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_fixed_theta_sigma.RData")

# # mod 1: free theta sigma, dense graph prior (graph_density = 0.8, beta_sig2 = 0.01)
# load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma.RData")
# label = "chains_free_theta_sigma"
# 
# sum_Beta <- matrix(0, p, n)
# for(i in (burn_in+1):niter){
#   sum_Beta <- sum_Beta + chains$Beta[[i]]
# }
# mean_Beta <- sum_Beta/(niter-burn_in)
# 
# summaries_free_theta_sigma = 
#   extract_summary(label = label, graph_density = 0.8, var_beta = 0.01, 
#                   mean_Beta = mean_Beta, chains = chains, 
#                   burn_in = burn_in, niter = niter)
# summaries_free_theta_sigma
# save(summaries_free_theta_sigma,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_free_theta_sigma.RData")

# # mod 2: free theta sigma, sparse graph prior (graph_density = 0.2, beta_sig2 = 0.01)
# load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma_sparse_edge_prior.RData")
# label = "chains_free_theta_sigma_sparse_edge_prior"
# 
# sum_Beta <- matrix(0, p, n)
# for(i in (burn_in+1):niter){
#   sum_Beta <- sum_Beta + chains$Beta[[i]]
# }
# mean_Beta <- sum_Beta/(niter-burn_in)
# 
# summaries_free_theta_sigma_sparse_edge_prior = 
#   extract_summary(label = label, graph_density = 0.2, var_beta = 0.01, 
#                   mean_Beta = mean_Beta, chains = chains, 
#                   burn_in = burn_in, niter = niter)
# summaries_free_theta_sigma_sparse_edge_prior
# save(summaries_free_theta_sigma_sparse_edge_prior,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_free_theta_sigma_sparse_edge_prior.RData")

# # mod 3
# load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma_lowinfo_edge_prior.RData")
# label = "chains_free_theta_sigma_lowinfo_edge_prior"
# 
# sum_Beta <- matrix(0, p, n)
# for(i in (burn_in+1):niter){
#   sum_Beta <- sum_Beta + chains$Beta[[i]]
# }
# mean_Beta <- sum_Beta/(niter-burn_in)
# 
# summaries_free_theta_sigma_lowinfo_edge_prior = 
#   extract_summary(label = label, graph_density = 0.5, var_beta = 0.05, 
#                   mean_Beta = mean_Beta, chains = chains, 
#                 burn_in = burn_in, niter = niter)
# summaries_free_theta_sigma_lowinfo_edge_prior
# save(summaries_free_theta_sigma_lowinfo_edge_prior,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_free_theta_sigma_lowinfo_edge_prior.RData")

# table which summarize some quantities ---------------------------
# summaries_fixed_theta_sigma
# summaries_free_theta_sigma
# summaries_free_theta_sigma_sparse_edge_prior
# summaries_free_theta_sigma_lowinfo_edge_prior
# 
# summary_tbl <- tibble(
#   model = c(
#     summaries_fixed_theta_sigma$Model,
#     summaries_free_theta_sigma$Model,
#     summaries_free_theta_sigma_sparse_edge_prior$Model,
#     summaries_free_theta_sigma_lowinfo_edge_prior$Model
#   ),
#   
#   # Theta
#   theta_mean = c(
#     summaries_fixed_theta_sigma$Theta_mean,
#     summaries_free_theta_sigma$Theta_mean,
#     summaries_free_theta_sigma_sparse_edge_prior$Theta_mean,
#     summaries_free_theta_sigma_lowinfo_edge_prior$Theta_mean
#   ),
#   theta_sd = c(
#     summaries_fixed_theta_sigma$Theta_sd,
#     summaries_free_theta_sigma$Theta_sd,
#     summaries_free_theta_sigma_sparse_edge_prior$Theta_sd,
#     summaries_free_theta_sigma_lowinfo_edge_prior$Theta_sd
#   ),
#   theta_cr_low = c(
#     summaries_fixed_theta_sigma$Theta_CI[1],
#     summaries_free_theta_sigma$Theta_CI[1],
#     summaries_free_theta_sigma_sparse_edge_prior$Theta_CI[1],
#     summaries_free_theta_sigma_lowinfo_edge_prior$Theta_CI[1]
#   ),
#   theta_cr_high = c(
#     summaries_fixed_theta_sigma$Theta_CI[2],
#     summaries_free_theta_sigma$Theta_CI[2],
#     summaries_free_theta_sigma_sparse_edge_prior$Theta_CI[2],
#     summaries_free_theta_sigma_lowinfo_edge_prior$Theta_CI[2]
#   ),
#   
#   # Sigma
#   sigma_mean = c(
#     summaries_fixed_theta_sigma$Sigma_mean,
#     summaries_free_theta_sigma$Sigma_mean,
#     summaries_free_theta_sigma_sparse_edge_prior$Sigma_mean,
#     summaries_free_theta_sigma_lowinfo_edge_prior$Sigma_mean
#   ),
#   sigma_sd = c(
#     summaries_fixed_theta_sigma$Sigma_sd,
#     summaries_free_theta_sigma$Sigma_sd,
#     summaries_free_theta_sigma_sparse_edge_prior$Sigma_sd,
#     summaries_free_theta_sigma_lowinfo_edge_prior$Sigma_sd
#   ),
#   sigma_cr_low = c(
#     summaries_fixed_theta_sigma$Sigma_CI[1],
#     summaries_free_theta_sigma$Sigma_CI[1],
#     summaries_free_theta_sigma_sparse_edge_prior$Sigma_CI[1],
#     summaries_free_theta_sigma_lowinfo_edge_prior$Sigma_CI[1]
#   ),
#   sigma_cr_high = c(
#     summaries_fixed_theta_sigma$Sigma_CI[2],
#     summaries_free_theta_sigma$Sigma_CI[2],
#     summaries_free_theta_sigma_sparse_edge_prior$Sigma_CI[2],
#     summaries_free_theta_sigma_lowinfo_edge_prior$Sigma_CI[2]
#   ),
#   
#   # Number of Clusters
#   K_mean = c(
#     summaries_fixed_theta_sigma$NumClusters_mean,
#     summaries_free_theta_sigma$NumClusters_mean,
#     summaries_free_theta_sigma_sparse_edge_prior$NumClusters_mean,
#     summaries_free_theta_sigma_lowinfo_edge_prior$NumClusters_mean
#   ),
#   K_sd = c(
#     summaries_fixed_theta_sigma$NumClusters_sd,
#     summaries_free_theta_sigma$NumClusters_sd,
#     summaries_free_theta_sigma_sparse_edge_prior$NumClusters_sd,
#     summaries_free_theta_sigma_lowinfo_edge_prior$NumClusters_sd
#   ),
#   K_cr_low = c(
#     summaries_fixed_theta_sigma$NumClusters_CI[1],
#     summaries_free_theta_sigma$NumClusters_CI[1],
#     summaries_free_theta_sigma_sparse_edge_prior$NumClusters_CI[1],
#     summaries_free_theta_sigma_lowinfo_edge_prior$NumClusters_CI[1]
#   ),
#   K_cr_high = c(
#     summaries_fixed_theta_sigma$NumClusters_CI[2],
#     summaries_free_theta_sigma$NumClusters_CI[2],
#     summaries_free_theta_sigma_sparse_edge_prior$NumClusters_CI[2],
#     summaries_free_theta_sigma_lowinfo_edge_prior$NumClusters_CI[2]
#   ),
#   
#   # Changepoint probability summary
#   cpn_mean = c(
#     summaries_fixed_theta_sigma$CPN_mean,
#     summaries_free_theta_sigma$CPN_mean,
#     summaries_free_theta_sigma_sparse_edge_prior$CPN_mean,
#     summaries_free_theta_sigma_lowinfo_edge_prior$CPN_mean
#   ),
#   cpn_sd = c(
#     summaries_fixed_theta_sigma$CPN_sd,
#     summaries_free_theta_sigma$CPN_sd,
#     summaries_free_theta_sigma_sparse_edge_prior$CPN_sd,
#     summaries_free_theta_sigma_lowinfo_edge_prior$CPN_sd
#   ),
#   cpn_cr_low = c(
#     summaries_fixed_theta_sigma$CPN_CI[1],
#     summaries_free_theta_sigma$CPN_CI[1],
#     summaries_free_theta_sigma_sparse_edge_prior$CPN_CI[1],
#     summaries_free_theta_sigma_lowinfo_edge_prior$CPN_CI[1]
#   ),
#   cpn_cr_high = c(
#     summaries_fixed_theta_sigma$CPN_CI[2],
#     summaries_free_theta_sigma$CPN_CI[2],
#     summaries_free_theta_sigma_sparse_edge_prior$CPN_CI[2],
#     summaries_free_theta_sigma_lowinfo_edge_prior$CPN_CI[2]
#   )
# )
# 
# summary_tbl_t <- summary_tbl |> 
#   t() |> 
#   as.data.frame() #|> rownames_to_column("parameter")
# 
# summary_tbl_t[1,]
# c(
#   summaries_fixed_theta_sigma$Alpha_parameters,
#   summaries_free_theta_sigma$Alpha_parameters,
#   summaries_free_theta_sigma_sparse_edge_prior$Alpha_parameters,
#   summaries_free_theta_sigma_lowinfo_edge_prior$Alpha_parameters
# )
# 
# colnames(summary_tbl_t) = c("sigma & theta const, alpha1=12,alpha2=3", "alpha1=12,alpha2=3", "alpha1=3,alpha2=12","alpha1=2,alpha2=2")
# summary_tbl_t[1,] = c('yes', 'no', 'no', 'no')
# rownames(summary_tbl_t)[1] = "sigma & theta constant"
# summary_tbl_t
# 
# cpn_top10_df = cbind(
#   summaries_fixed_theta_sigma$CPN_top10,
#   summaries_free_theta_sigma$CPN_top10,
#   summaries_free_theta_sigma_sparse_edge_prior$CPN_top10,
#   summaries_free_theta_sigma_lowinfo_edge_prior$CPN_top10  
# )
# 
# cpn_top10_df

# theta free and sigma fixed to a particular value, dense graph -------------------

extract_summary <- function(label, graph_density, var_beta, 
                            #mean_Beta, 
                            chains, burn_in, niter) {
  # 0. alpha parameters
  alpha_params = estimate_Beta_params(graph_density,var_beta)
  alpha1 = alpha_params$alpha
  alpha2 = alpha_params$beta
  # 1. Compute mean coefficients across all observations after
  # averaging over iterations
  # beta_mean_vec <- as.numeric(rowMeans(mean_Beta))   # length 40
  # NB we will not report mu of beta coefficients, or mean/sd/ci for the 
  # mu and the betas because for all models we have same results more or less
  # and because too much (40 coefficients, it becomes cumbersome)
  # 
  # # 2. tau_eps
  tau_vec <- as.numeric(unlist(chains$tau_eps))
  tau_vec <- tau_vec[(burn_in+1):niter]
  # 
  tau_mean <- mean(tau_vec)
  tau_sd <- sd(tau_vec)
  tau_ci <- quantile(tau_vec, c(0.025, 0.975))
  
  # 3. theta and sigma (lists → numeric vectors)
  theta_vec <- as.numeric(unlist(chains$theta))
  sigma_vec <- as.numeric(unlist(chains$sigma))
  
  theta_vec <- theta_vec[(burn_in+1):niter]
  sigma_vec <- sigma_vec[(burn_in+1):niter]
  
  theta_mean <- mean(theta_vec)
  theta_sd <- sd(theta_vec)
  theta_ci <- quantile(theta_vec, c(0.025, 0.975))
  
  sigma_mean <- mean(sigma_vec)
  sigma_sd <- sd(sigma_vec)
  sigma_ci <- quantile(sigma_vec, c(0.025, 0.975))
  
  # 4. Number of clusters
  num_clusters = do.call(rbind, lapply(chains$rho, length))
  num_clusters = as.vector(num_clusters)
  num_clusters <- num_clusters[(burn_in+1):niter]
  
  K_mean <- mean(num_clusters)
  K_sd <- sd(num_clusters)
  K_ci <- quantile(num_clusters, c(0.025, 0.975))
  
  # 5. CPN probabilities
  r = do.call(rbind, lapply(chains$rho, rho_to_r))
  r = cbind(r, rep(1,nrow(r)) )
  r_no_final = r[,1:(p-1)]
  bar_heights = colSums(r_no_final)
  bar_heights_norm = colSums(r_no_final)/nrow(r_no_final)
  
  cpn_vec <- as.numeric(bar_heights_norm)
  cpn_mean <- mean(cpn_vec)
  cpn_sd <- sd(cpn_vec)
  cpn_ci <- quantile(cpn_vec, c(0.025, 0.975))
  
  # top 10 largest probabilities
  top10_idx <- order(cpn_vec, decreasing = TRUE)[1:10]
  top10_prob <- cpn_vec[top10_idx]
  
  top10_df <- tibble(
    Nodes = top10_idx,
    Probs = round(top10_prob, 3)
  )
  
  # Return output
  list(
    Model = label,
    Alpha_parameters = c(alpha1,alpha2),
    #Beta_vec = round(beta_mean_vec, 3),
    Tau_mean = round(tau_mean, 3),
    Tau_sd = round(tau_sd, 3),
    Tau_CI = round(tau_ci, 3),
    Theta_mean = round(theta_mean, 3),
    Theta_sd = round(theta_sd, 3),
    Theta_CI = round(theta_ci, 3),
    Sigma_mean = round(sigma_mean, 3),
    Sigma_sd = round(sigma_sd, 3),
    Sigma_CI = round(sigma_ci, 3),
    NumClusters_mean = round(K_mean, 3),
    NumClusters_sd = round(K_sd, 3),
    NumClusters_CI = round(K_ci, 3),
    CPN_mean = round(cpn_mean, 3),
    CPN_sd = round(cpn_sd, 3),
    CPN_CI = round(cpn_ci, 3),
    CPN_top10 = top10_df
  )
}

# # mod 1: free theta, sigma = 0.0001, alpha1 = 12, alpha2 = 3
# #load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma0001.RData")
# label = "chains_sigma0.0001"
# 
# summaries_sigma0001 =
#   extract_summary(label = label, graph_density = 0.8, var_beta = 0.01,
#                   chains = chains, burn_in = burn_in, niter = niter)
# summaries_sigma0001$Sigma_mean = 0.0001
# summaries_sigma0001$Sigma_CI[1] = 0.0001
# summaries_sigma0001$Sigma_CI[2] = 0.0001
# summaries_sigma0001
# save(summaries_sigma0001,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_sigma0001.RData")

# # mod 2: free theta, sigma = 0.01, alpha1 = 12, alpha2 = 3
# #load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma0001.RData")
# label = "chains_sigma0.01"
# 
# summaries_sigma01 =
#   extract_summary(label = label, graph_density = 0.8, var_beta = 0.01,
#                   chains = chains, burn_in = burn_in, niter = niter)
# summaries_sigma01
# save(summaries_sigma01,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_sigma01.RData")

# # mod 3: free theta, sigma = 0.1, alpha1 = 12, alpha2 = 3
# #load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma1.RData")
# label = "chains_sigma0.1"
# 
# summaries_sigma1 =
#   extract_summary(label = label, graph_density = 0.8, var_beta = 0.01,
#                   chains = chains, burn_in = burn_in, niter = niter)
# summaries_sigma1
# save(summaries_sigma1,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_sigma1.RData")

# # mod 4: free theta, sigma = 0.5, alpha1 = 12, alpha2 = 3
# #load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma5.RData")
# label = "chains_sigma0.5"
# 
# summaries_sigma5 =
#   extract_summary(label = label, graph_density = 0.8, var_beta = 0.01,
#                   chains = chains, burn_in = burn_in, niter = niter)
# summaries_sigma5
# save(summaries_sigma5,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_sigma5.RData")

# # mod 5: free theta, sigma = 0.99, alpha1 = 12, alpha2 = 3
# #load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_free_theta_sigma99.RData")
# label = "chains_sigma0.99"
# 
# summaries_sigma99 =
#   extract_summary(label = label, graph_density = 0.8, var_beta = 0.01,
#                   chains = chains, burn_in = burn_in, niter = niter)
# summaries_sigma99
# save(summaries_sigma99,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_sigma99.RData")







# # mod 1 EXTREME: free theta, sigma = 0.0001, alpha1 = alpha2 = 0.0002
# label = "chains_sigma0.0001_extremeEdgePrior"
# 
# summaries_sigma0001_extremeEdgePrior =
#   extract_summary(label = label, graph_density = 0.5, var_beta = 0.2499,
#                   chains = chains, burn_in = burn_in, niter = niter)
# summaries_sigma0001_extremeEdgePrior
# summaries_sigma0001_extremeEdgePrior$Sigma_mean = 0.0001
# summaries_sigma0001_extremeEdgePrior$Sigma_CI[1] = 0.0001
# summaries_sigma0001_extremeEdgePrior$Sigma_CI[2] = 0.0001
# save(summaries_sigma0001_extremeEdgePrior,
#      file =
#        "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_sigma0001_extremeEdgePrior.RData")

# mod 2 EXTREME: free theta and sigma, alpha1 = alpha2 = 0.0002
label = "chains_extremeEdgePrior"

summaries_extremeEdgePrior =
  extract_summary(label = label, graph_density = 0.5, var_beta = 0.2499,
                  chains = chains, burn_in = burn_in, niter = niter)
summaries_extremeEdgePrior
save(summaries_extremeEdgePrior,
     file =
       "C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_extremeEdgePrior.RData")


# table which summarize some quantities ---------------------------
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_sigma0001.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_sigma01.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_sigma1.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_sigma5.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_sigma99.RData")

load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/summaries_sigma0001_extremeEdgePrior.RData")

summaries_extremeEdgePrior
summaries_sigma0001_extremeEdgePrior

summaries_sigma0001
summaries_sigma01
summaries_sigma1
summaries_sigma5
summaries_sigma99

summary_tbl <- tibble(
  model = c(
    summaries_sigma0001$Model,
    summaries_sigma01$Model,
    summaries_sigma1$Model,
    summaries_sigma5$Model,
    summaries_sigma99$Model
  ),
  
  # Theta
  theta_mean = c(
    summaries_sigma0001$Theta_mean,
    summaries_sigma01$Theta_mean,
    summaries_sigma1$Theta_mean,
    summaries_sigma5$Theta_mean,
    summaries_sigma99$Theta_mean
  ),
  theta_sd = c(
    summaries_sigma0001$Theta_sd,
    summaries_sigma01$Theta_sd,
    summaries_sigma1$Theta_sd,
    summaries_sigma5$Theta_sd,
    summaries_sigma99$Theta_sd
  ),
  theta_cr_low = c(
    summaries_sigma0001$Theta_CI[1],
    summaries_sigma01$Theta_CI[1],
    summaries_sigma1$Theta_CI[1],
    summaries_sigma5$Theta_CI[1],
    summaries_sigma99$Theta_CI[1]
  ),
  theta_cr_high = c(
    summaries_sigma0001$Theta_CI[2],
    summaries_sigma01$Theta_CI[2],
    summaries_sigma1$Theta_CI[2],
    summaries_sigma5$Theta_CI[2],
    summaries_sigma99$Theta_CI[2]
  ),
  
  # Sigma
  sigma_mean = c(
    summaries_sigma0001$Sigma_mean,
    summaries_sigma01$Sigma_mean,
    summaries_sigma1$Sigma_mean,
    summaries_sigma5$Sigma_mean,
    summaries_sigma99$Sigma_mean
  ),
  sigma_sd = c(
    summaries_sigma0001$Sigma_sd,
    summaries_sigma01$Sigma_sd,
    summaries_sigma1$Sigma_sd,
    summaries_sigma5$Sigma_sd,
    summaries_sigma99$Sigma_sd
  ),
  sigma_cr_low = c(
    summaries_sigma0001$Sigma_CI[1],
    summaries_sigma01$Sigma_CI[1],
    summaries_sigma1$Sigma_CI[1],
    summaries_sigma5$Sigma_CI[1],
    summaries_sigma99$Sigma_CI[1]
  ),
  sigma_cr_high = c(
    summaries_sigma0001$Sigma_CI[2],
    summaries_sigma01$Sigma_CI[2],
    summaries_sigma1$Sigma_CI[2],
    summaries_sigma5$Sigma_CI[2],
    summaries_sigma99$Sigma_CI[2]
  ),
  
  # Number of Clusters
  K_mean = c(
    summaries_sigma0001$NumClusters_mean,
    summaries_sigma01$NumClusters_mean,
    summaries_sigma1$NumClusters_mean,
    summaries_sigma5$NumClusters_mean,
    summaries_sigma99$NumClusters_mean
  ),
  K_sd = c(
    summaries_sigma0001$NumClusters_sd,
    summaries_sigma01$NumClusters_sd,
    summaries_sigma1$NumClusters_sd,
    summaries_sigma5$NumClusters_sd,
    summaries_sigma99$NumClusters_sd
  ),
  K_cr_low = c(
    summaries_sigma0001$NumClusters_CI[1],
    summaries_sigma01$NumClusters_CI[1],
    summaries_sigma1$NumClusters_CI[1],
    summaries_sigma5$NumClusters_CI[1],
    summaries_sigma99$NumClusters_CI[1]
  ),
  K_cr_high = c(
    summaries_sigma0001$NumClusters_CI[2],
    summaries_sigma01$NumClusters_CI[2],
    summaries_sigma1$NumClusters_CI[2],
    summaries_sigma5$NumClusters_CI[2],
    summaries_sigma99$NumClusters_CI[2]
  ),
  
  # Changepoint probability summary
  cpn_mean = c(
    summaries_sigma0001$CPN_mean,
    summaries_sigma01$CPN_mean,
    summaries_sigma1$CPN_mean,
    summaries_sigma5$CPN_mean,
    summaries_sigma99$CPN_mean
  ),
  cpn_sd = c(
    summaries_sigma0001$CPN_sd,
    summaries_sigma01$CPN_sd,
    summaries_sigma1$CPN_sd,
    summaries_sigma5$CPN_sd,
    summaries_sigma99$CPN_sd
  ),
  cpn_cr_low = c(
    summaries_sigma0001$CPN_CI[1],
    summaries_sigma01$CPN_CI[1],
    summaries_sigma1$CPN_CI[1],
    summaries_sigma5$CPN_CI[1],
    summaries_sigma99$CPN_CI[1]
  ),
  cpn_cr_high = c(
    summaries_sigma0001$CPN_CI[2],
    summaries_sigma01$CPN_CI[2],
    summaries_sigma1$CPN_CI[2],
    summaries_sigma5$CPN_CI[2],
    summaries_sigma99$CPN_CI[2]
  )
)

summary_tbl_t <- summary_tbl |> 
  t() |> 
  as.data.frame() #|> rownames_to_column("parameter")

colnames(summary_tbl_t) 
colnames(summary_tbl_t) = c("sigma = 0.0001", "sigma = 0.01", "sigma = 0.1","sigma = 0.5","sigma = 0.99")
#summary_tbl_t[1,] = c('yes', 'no', 'no', 'no')
#rownames(summary_tbl_t)[1] = "sigma & theta constant"
summary_tbl_t

cpn_top10_df = cbind(
  summaries_sigma0001$CPN_top10,
  summaries_sigma01$CPN_top10,
  summaries_sigma1$CPN_top10,
  summaries_sigma5$CPN_top10,
  summaries_sigma99$CPN_top10
)

cpn_top10_df


