setwd("C:/Users/lucia/Desktop/PhD/my collaborations/Alessandro Colombi work")

library(Rcpp)
Rcpp::sourceCpp("log_Cnumbers.cpp")


p = 40
s = 0.5
compute_logC(2,-s,0)