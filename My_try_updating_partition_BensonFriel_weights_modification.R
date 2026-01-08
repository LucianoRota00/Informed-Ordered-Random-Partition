
# Initial stuff -----------------------------------------------------------
# Set wd

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# Load libraries

library("tidyverse")
#library("ACutils") # devtools::install_github("https://github.com/alessandrocolombi/ACutils")
library("mvtnorm")
library("salso")
library("FGM") #  devtools::install_github("alessandrocolombi/FGMpackage")
library("gmp") # che fa?
library("mcclust")
library("mcclust.ext")
library("logr")
library("tidygraph")
library("ggraph")
library("igraph")
library("Rcpp")
library("RcppArmadillo")
library("RcppEigen")
library('RcppGSL')
library("fda")
library("coda")
library("lattice")

# Load custom functions

sourceCpp("../src/wade.cpp")
Rcpp::sourceCpp('../src/UpdateParamsGSL.cpp')
source("../R/utility_functions.R")
source("../R/bulky_functions.R")
source("../R/data_generation.R")

seed = 42
set.seed(seed)

# Load data and plot
load("C:\\Users\\lucia\\Desktop\\PhD\\my collaborations\\Alessandro Colombi work\\data\\purees.Rdat")
curves = purees$data
wavelengths = purees$wavelengths
strawberry <- curves[which(curves$Group == "Strawberry"), ]
data = strawberry[,-1]*100
data = as.matrix(data)    # n x r

#Generate basis
p =  40
n = dim(data)[1]
r = dim(data)[2]
range_x = range(wavelengths)

data_W <- t(as.matrix(data))
basis <- create.bspline.basis(rangeval=range(wavelengths), nbasis=p, norder=3) 
data.fd <- Data2fd(y = data_W, argvals = wavelengths, basisobj = basis)
plot.fd(data.fd, main="B-splines")

BaseMat <- eval.basis(wavelengths,basis) # matrix r x p 



# Initialization with clever values -----------------------------------------
n = dim(data)[1]
r = dim(data)[2]
# Compute quantities for function UpdateParamGSL
tbase_base = t(BaseMat)%*%BaseMat  # p x p (phi_t * phi)
tbase_data = t(BaseMat)%*%t(data)  # p x n (phi_t * Y_t) 
Sdata = sum(diag(data%*%t(data))) 

set_UpdateParamsGSL_list = set_UpdateParamsGSL(
  tbase_base  = tbase_base,
  tbase_data  = tbase_data,
  Sdata       = Sdata,
  a_tau_eps   = 10,
  b_tau_eps   = 0.001,
  sigma_mu    = 100,
  r           = r,
  Update_Beta = TRUE,
  Update_Mu   = TRUE,
  Update_Tau  = TRUE
)



# Load chain and inner_gibbs output ---------------------------------------
s=50000
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/res_prova.RData")
load("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work/data/chains_fixed_theta_sigma.RData")

# running some output graph to get smart graph things for the gibbs
# iters_graph = 125
# output_graph = bdgraph(
#   data = t(chains$Beta[[s]] - chains$mu[[s]]),
#   rho = chains$rho[[s]],
#   n,
#   method = "ggm",
#   algorithm = "bdmcmc",
#   iter = iters_graph,
#   burnin = 0,
#   not.cont = NULL,
#   g.prior = 0.5,
#   df.prior = 3,
#   CCG_D = NULL,
#   g.start = G_est,# "empty", 
#   jump = NULL,
#   save = TRUE,
#   print = 1000,
#   cores = NULL,
#   threshold = 1e-8
# )

last_plinks = tail(chains$G, n=1)[[1]]
bfdr_select = BFDR_selection(last_plinks, tol = seq(0.1, 1, by = 0.001))
# bfdr_select = BFDR_selection(res$total_graphs[[9998]]/res$total_weights,
#                              tol = seq(0.1, 1, by = 0.001))
# Inspect the threshold and assign final graph
bfdr_select$best_treshold
G_est = bfdr_select$best_truncated_graph
# Plot estimated matrices
# ACheatmap(
#   #output_graph$last_graph + diag(p),
#   G_est+diag(p),
#   use_x11_device = F,
#   horizontal = F,
#   main = "Estimated Graph",
#   center_value = NULL,
#   col.upper = "darkred",
#   col.center = "grey50",
#   col.lower = "white"
# )

# specifying the weights for Benson and Friel Algorithm
expert_cpn_nodes <- c(4, 6, 9, 13, 18, 22, 28, 33)
w_a = rep(1,p-1)
w_d = rep(1,p-1)
multiplier = 10
w_a[expert_cpn_nodes] = multiplier
w_d[expert_cpn_nodes] = 1/multiplier
sum(w_a)
sum(w_d)
w_a_norm = w_a/sum(w_a)
w_d_norm = w_d/sum(w_d)
# for the log we put them >= 1
w_a = w_a_norm+1
w_d = w_d_norm+1
w_a
w_d
w_a %>% log()
w_d %>% log()

initialization_values = set_initialization(
  Beta          = chains$Beta[[s]],
  mu            = chains$mu[[s]],
  tau_eps       = chains$tau_eps[[s]],
  K             = chains$K[[s]],
  G             = chains$G[[s]],
  z             = chains$z[[s]], 
  rho           = chains$rho[[s]],
  a_sigma       = 1,
  b_sigma       = 1,
  c_sigma       = 1,
  d_sigma       = 1,
  c_theta       = 1,#a_theta,
  d_theta       = 1,#b_theta,
  sigma         = chains$sigma[[s]],
  theta         = chains$theta[[s]],
  weights_a0    = w_a, #rep(1,p-1),
  weights_d0    = w_d, #rep(1,p-1),
  total_weights = res$total_weights,
  total_K       = res$total_weights * chains$K[[s]],
  total_graphs  = res$total_weights * chains$G[[s]],
  graph_start   = G_est,
  graph_density = 0.8, # 0.8 original, 0.2 and 0.5 tried for sensitivity
  beta_sig2     = 0.01, # 0.01 original, 0.01 and 0.05 tried for sensitivity
  d             = 3
)

niter   <- 2500
burn_in <- 1000

tictoc::tic()
chains_try_h1000 = Gibbs_sampler_update(
  set_UpdateParamsGSL_list,
  niter, 
  initialization_values,
  alpha_target           = 0.234,
  alpha_add              = 0.5,
  adaptation_step        = 1/(1000*p),
  seed                   = 22111996,
  update_sigma_prior     = T, #T or F,
  update_theta_prior     = T, #T or F,
  update_weights         = TRUE,
  update_partition       = TRUE,
  update_graph           = TRUE,
  perform_shuffle        = TRUE
)
tictoc::toc()
beepr::beep()

tictoc::tic()
chains_try_h100 = Gibbs_sampler_update(
  set_UpdateParamsGSL_list,
  niter, 
  initialization_values,
  alpha_target           = 0.234,
  alpha_add              = 0.5,
  adaptation_step        = 1/(100*p),
  seed                   = 22111996,
  update_sigma_prior     = T, #T or F,
  update_theta_prior     = T, #T or F,
  update_weights         = TRUE,
  update_partition       = TRUE,
  update_graph           = TRUE,
  perform_shuffle        = TRUE
)
tictoc::toc()
beepr::beep()

tictoc::tic()
chains_try_h10 = Gibbs_sampler_update(
  set_UpdateParamsGSL_list,
  niter, 
  initialization_values,
  alpha_target           = 0.234,
  alpha_add              = 0.5,
  adaptation_step        = 1/(10*p),
  seed                   = 22111996,
  update_sigma_prior     = T, #T or F,
  update_theta_prior     = T, #T or F,
  update_weights         = TRUE,
  update_partition       = TRUE,
  update_graph           = TRUE,
  perform_shuffle        = TRUE
)
tictoc::toc()
beepr::beep()

## 1. Inspecting weights ----------------------------------------
chains_try$weights_a[[niter]]
w_a
chains_try$weights_d[[niter]]
w_d

## 2. Plot of the final Beta matrix ----------------------------------------
par(mfrow=c(1,1))
ACheatmap(
  chains_try$Beta[[niter]],  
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
tau_plot <- as.vector(chains_try$tau_eps)
tau_plot <- tau_plot[(burn_in+1):niter]
plot(ts(mcmc(tau_plot)))

# # mu
# mu_plot <- matrix(0, niter, p)
# for(i in 1:niter){
#   mu_plot[i, ] <- chains_try$mu[[i]]
# }
# par(mfrow=c(1,3))
# idx = c(2,10,20)
# for (i in idx) {
#   plot(ts(mcmc(mu_plot[, i])), ylim=c(0.275,1.05))
# }
# 
# # first element of first beta # chains$Beta[[i]] = p x n
# beta1_plot <- rep(0, niter)
# for(i in 1:niter){
#   beta1_plot[i] <- chains_try$Beta[[i]][1,1]
# }
# # and 10th element of first beta
# beta10_plot <- rep(0, niter)
# for(i in 1:niter){
#   beta10_plot[i] <- chains_try$Beta[[i]][10,1]
# }
# 
# par(mfrow=c(1,2))
# plot(ts(mcmc(beta1_plot)))
# plot(ts(mcmc(beta10_plot)))

## 4. PYP parameters (sigma/theta) -----------------------------------------
par(mfrow=c(1,2))
plot(chains_try$sigma, type = "l", main = 'Sigma')
abline(h = max(chains_try$sigma), lty = 2, col = "red")
abline(h = min(chains_try$sigma), lty = 2, col = "red")

plot(chains_try$theta, type = "l", main = 'Theta')
abline(h = min(chains_try$theta), lty = 2, col = "red")
abline(h = max(chains_try$theta), lty = 2, col = "red")

dtheta = density(chains_try$theta)
plot(dtheta$x, dtheta$y, type = "l", main = 'Kernel density of theta')
dsigma = density(chains_try$sigma)
plot(dsigma$x, dsigma$y, type = "l", main = 'Kernel density of sigma')

# # plot with prior if sigma fix
# par(mfrow=c(1,1))
# dtheta <- density(chains_try$theta)
# plot(dtheta$x, dtheta$y, type = "l", main = "Kernel density of theta",
#      xlab = "theta", ylab = "density"#, 
#      #ylim = c(0, 2.5)
# )
# 

# plot with prior if sigma free 
par(mfrow=c(1,2))
# theta+sigma = x ~ exp(theta+sigma)
dtheta <- density(chains_try$theta)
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
dsigma <- density(chains_try$sigma)
plot(dsigma$x, dsigma$y, type="l", 
     main="Kernel density of sigma",
     xlab="sigma", ylab="density")
# Prior for sigma: Beta(1,1) = Uniform(0,1)
sigma_grid <- dsigma$x
prior_sigma <- dbeta(sigma_grid, 1, 1)  # equals 1 on [0,1]
lines(sigma_grid, prior_sigma, col="red", lwd=2, lty=2)

# Posterior analysis ------------------------------------------------------
## Recomputing the partition in other forms and the number of groups
rho <- chains_try$rho
r_cpn = do.call(rbind, lapply(chains_try$rho, rho_to_r))
r_cpn = cbind(r_cpn, rep(1,nrow(r_cpn)) )
dim(r_cpn) 
tail(r_cpn)
# r is a Niter x p matrix. r[,p] = 1 for each iteration
z = do.call(rbind, lapply(chains_try$rho, rho_to_z))
head(z)
tail(z)
num_clusters = do.call(rbind, lapply(chains_try$rho, length))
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
