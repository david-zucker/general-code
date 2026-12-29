# MCMC example, based on Carlin and Louis Example 5.6

# parameters
library(mvtnorm)
set.seed(987457)
a0 = 0.25
b0 = 4
c0 = 2
d0 = 10
e0 = 2
f0 = 1000
D = diag(c(0.00012,0.033,0.10))
ncyc = 40000
nburn = 10000

# data
y = c(6,13,18,28,52,53,61,60)
n = c(59,60,62,56,63,59,62,60)
w = c(1.6907,1.7242,1.7552,1.7842,1.8113,1.8369,1.8610,1.8839)

# generalized expit function
genexpit = function(x,rho) {
  expx = exp(x)
  genexpit = (expx/(1+expx))^rho
 }

# log likelihood function
llik = function(theta) {
  th1 = theta[1]
  th2 = theta[2]
  th3 = theta[3]
  mu = th1
  sig = exp(th2)
  rho = exp(th3)
  x = (w - mu)/sig
  gl = genexpit(x,rho)
  trm1 = y * log(gl) + (n-y)*log(1-gl)
  trm1 = sum(trm1)
  trm2 = a0*th3 - 2*e0*th2
  trm3 = -0.5*((th1-c0)/d0)^2
  trm4 = -rho/b0
  trm5 = -1/(f0*(sig^2))
  llik = trm1 + trm2 + trm3 + trm4 + trm5
 }
 
# main program

# initial value of chain
thcur = c(0,0,0)
thout = c(thcur)
accept = 0

# mcmc loop
for (iter in (1:ncyc)) {
  if ((iter %% 500)==0) print(paste('MCMC Iteration', iter))
  thprop = rmvnorm(1, thcur, D)
  alf = exp(llik(thprop)-llik(thcur))
  alf = min(alf,1)
  u = runif(1)
  if (u <= alf) {
    accept = accept + 1 
    thcur=thprop  
   }
  thout = rbind(thout,thcur)
 }  

# monitoring plots
itr = c(0:ncyc)
th1 = thout[,1]
th2 = thout[,2]
th3 = thout[,3]
plot(itr,th1,type="l")
plot(itr,th2,type="l")
plot(itr,th3,type="l")

#function to do density plots
densdz = function(xdat) {
  den = density(xdat,bw="SJ")
  plot(den$x,den$y,type="l")
  return(den)
 } 

# density plots and summary statistics on the chain output
accept = accept/ncyc
print('acceptance rate')
print(accept)
th1 = th1[(nburn+1):ncyc]
th2 = th2[(nburn+1):ncyc]
th3 = th3[(nburn+1):ncyc]
d1 = densdz(th1)
title('Density Plot Theta1')
d2 = densdz(th2)
title('Density Plot Theta2')
d3 = densdz(th3)
title('Density Plot Theta3')
print('summary stats')
print(summary(th1))
print(summary(th2))
print(summary(th3))
print(quantile(th1,probs=c(0.05,0.95)))
print(quantile(th2,probs=c(0.05,0.95)))
print(quantile(th3,probs=c(0.05,0.95)))

# autocorrelations
nfin = ncyc-nburn
maxlag = 20
acorr = matrix(0,3,maxlag)
for (k in 1:maxlag) {
  acorr[1,k] = cor(th1[1:(nfin-k)],th1[(k+1):nfin])
  acorr[2,k] = cor(th2[1:(nfin-k)],th2[(k+1):nfin])
  acorr[3,k] = cor(th3[1:(nfin-k)],th3[(k+1):nfin])
}
acorr = cbind(c(1,1,1),acorr)
plot(0:maxlag,acorr[1,],pch=19,xlab='lag',ylab='corr',ylim=c(0,1))
title('Autocorrelations Theta1')
plot(0:maxlag,acorr[2,],pch=19,xlab='lag',ylab='corr',ylim=c(0,1))
title('Autocorrelations Theta2')
plot(0:maxlag,acorr[3,],pch=19,xlab='lag',ylab='corr',ylim=c(0,1))
title('Autocorrelations Theta3')
