# CODE0306
#### EM algorithm ##########################
rm(list=ls())
niter <- 9
result <- matrix(data=NA,nrow=niter,ncol=3)
colnames(result) <- c("p_A","p_B","loglik")

# DATA
n_A <- 725
n_AB <- 72
n_B <- 258
n_O <- 1073
N <- n_A + n_AB + n_B + n_O

# STARTING VALUES FOR p_A AND p_B
p_A <- 0.2
p_B <- 0.2

for (i in 1:niter){
  
  # E-step
  p_O <- 1-p_A-p_B
  
  n_AA <- n_A * p_A^2/(p_A^2 + 2*p_A*p_O)
  n_AO <- n_A * (2*p_A*p_O)/(p_A^2 + 2*p_A*p_O)
  n_BB <- n_B * p_B^2/(p_B^2 + 2*p_B*p_O)
  n_BO <- n_B * (2*p_B*p_O)/(p_B^2 + 2*p_B*p_O)
  
  # M-step
  p_A <- (2*n_AA + n_AB + n_AO)/(2*N)
  p_B <- (2*n_BB + n_AB + n_BO)/(2*N)
  
  # OBSERVED DATA LOGLIKELIHOOD
  p_O <- 1-p_A-p_B
  
  loglik <- n_A*log(p_A^2 + 2*p_A*p_O) +
    n_AB*log(2*p_A*p_B) +
    n_B*log(p_B^2 + 2*p_B*p_O) +
    2*n_O*log(p_O)
  
  result[i,] <- c(p_A,p_B,loglik)
}
result
