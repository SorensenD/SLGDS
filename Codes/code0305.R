# CODE0305
# STOCHASTIC GRADIENT DESCENT WITH A LINEAR MODEL

rm(list=ls()) # Clear the workspace
set.seed(195021)
N <- 1000
x <- seq(from=0,to=5,length=N)
signal <- 10 + 0.2*x
error <- rnorm(N)
y <- signal+error
one <- rep(1,N)
X <- cbind(one,x)
LHS <- crossprod(X) # LEFT HAND SIDE
RHS <- crossprod(X,y) # RIGHT HAND SIDE
bh <- solve(LHS,RHS) # LEAST SQUARES SOLUTION

################################
nepoch <- 10
alfa_0 <- 0.0038
costval <- matrix(data=NA,nrow=nepoch+1,ncol=1)
cost <- function(miu,b){mean((y-miu-b*x)^2)}

miu <- 5
b <- 1
costval[1] <- cost(miu,b)

for(j in 1:nepoch){
  alfa <- alfa_0*(1-0.99*j/nepoch)
  
  for(i in sample.int(N,size=N,replace=TRUE)){
    fdmiu <- -2*(y[i] - miu - b*x[i])
    fdbeta <- -2*((y[i] - miu - b*x[i])*x[i])
    fd <- matrix(c(fdmiu,fdbeta),nrow=2,ncol=1)
    sol0 <- matrix(c(miu,b),nrow=2,ncol=1)
    sol1 <- sol0 - alfa*fd
    miu <- sol1[1,1]
    b <- sol1[2,1]
  }
  
  costval[j+1] <- cost(miu,b)
}

## CHECK ######################
beta <- c(miu,b)
beta # STOCHASTIC GRADIENT DESCENT SOLUTION
bh # LEAST SQUARES SOLUTION

cost(miu,b) # STOCHASTIC GRADIENT DESCENT
cost(bh[1],bh[2]) # EXACT LEAST SQUARES
##########################################
### EVALUATE THE GRADIENT AT THE GRADIENT DESCENT SOLUTION
-(2/N)*crossprod(X,y-X%*%beta)
### EVALUATE THE GRADIENT AT THE LS SOLUTION
-(2/N)*crossprod(X,y-X%*%bh)
