# CODE0304
## GRADIENT DESCENT WITH A LINEAR MODEL
rm(list=ls()) # Clear the workspace
set.seed(195021)
N<-100
x<-seq(from=0,to=5,length=N)
signal<-10 + 0.2*x
error<-rnorm(N)
y<-signal+error
one <- rep(1,N)
X <- cbind(one,x)
LHS <- crossprod(X) # LEFT HAND SIDE
RHS <- crossprod(X,y) # RIGHT HAND SIDE
bhat <- solve(LHS,RHS) # SOLUTION TO THE LEAST SQUARES EQUATIONS

################################
nit <- 200
alfa <- 0.002
miu <- matrix(data=NA,nrow=nit+1,ncol=1)
b <- matrix(data=NA,nrow=nit+1,ncol=1)
costval <- matrix(data=NA,nrow=nit+1,ncol=1)
cost <- function(miu,b){0.5*sum((y-miu-b*x)^2)}

miu[1] <- 5
b[1] <- 1
costval[1] <- cost(miu[1],b[1])

for(i in 1:nit) {
  fdmiu <- -sum(y - miu[i] - b[i]*x)
  fdbeta <- -sum((y - miu[i] - b[i]*x)*x)
  fd <- matrix(c(fdmiu,fdbeta),nrow=2,ncol=1)
  sol0 <- matrix(c(miu[i],b[i]),nrow=2,ncol=1)
  sol1 <- sol0 - alfa*fd
  miu[i+1] <- sol1[1,1]
  b[i+1] <- sol1[2,1]
  costval[i+1] <- cost(miu[i+1],b[i+1])
}

## CHECK ######################
beta <- c(miu[nit+1],b[nit+1])
beta # GRADIENT DESCENT SOLUTION
bhat # LEAST SQUARES SOLUTION
costval[nit+1] # COST FUNCTION AFTER nit ITERATIONS
################################
res <- y-X%*%bhat
sum(res)^2
0.5*sum(res^2)
#######################################
options(digits=16)
### COST FUNCTION EVALUATED AT THE LS SOLUTION
cost(bhat[1],bhat[2])
### COST FUNCTION EVALUATED AT GD SOLUTION
cost(miu[i+1],b[i+1])
options(digits=7)
##########################################
### EVALUATE THE GRADIENT AT THE GRADIENT DESCENT SOLUTION
-crossprod(X,y-X%*%beta)
### EVALUATE THE GRADIENT AT THE LS SOLUTION
-crossprod(X,y-X%*%bhat)
