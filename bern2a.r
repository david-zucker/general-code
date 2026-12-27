#MCMC EXAMPLE

#set seed for random numbers
set.seed(1718237)

#prior density parameters
mu = 1
sig = 0.75

#data
n = 10
s = 6
th_mle = s/n
th_mle_sd = sqrt(th_mle*(1-th_mle)/n)


#LOGIT FUNCTION
logit = function(theta) {
  lval = log(theta/(1-theta))
  return(lval)
}

#prior function
priorfn = function(theta) {
  endpt = ((theta <= 0) | (theta >= 1))
  rslt = ifelse(endpt,0,
    dnorm(logit(theta),mu,sig)/(theta*(1-theta)))
  return(rslt)
}
  
#likelihood function
likfn = function(theta) {
  endpt = ((theta <= 0) | (theta >= 1))
  lik = ifelse(endpt,0,
    (theta^s) * ((1-theta)^(n-s)))
  return(lik)
}

#posterior integrand
post_intgrnd = function(theta) {
  ans = priorfn(theta)*likfn(theta)
  return(ans)
}


#posterior density by R's numerical integration function
const_comp = integrate(post_intgrnd,lower=0, upper=1)
const = const_comp$value
th = seq(0.01,0.99,0.01)
posterior = post_intgrnd(th)/const


#computation of the constant by Gauss-Hermite quadrature

#we set up the Gauss-Hermite nodes and weights 
#as we did for logistic regression with random intercept
library(statmod)
k = 30
gh = gauss.quad(k,kind="hermite")
nodes = gh$nodes
weights = gh$weights
nodes = sqrt(2) * nodes
weights = weights/sqrt(pi)

#we now compute the integral
nodes = mu + sig*nodes
thgaus = exp(nodes)/(1+exp(nodes))
likgaus = (thgaus^s) * ((1-thgaus)^(n-s))
const_gaus = sum(weights*likgaus)


#computation of the constant by simulation
w = rnorm(10000,mu,sig)
thsam = exp(w)/(1+exp(w))
liksam = (thsam^s) * ((1-thsam)^(n-s))
const_sim = mean(liksam)


print(cbind(const,const_gaus,const_sim))
cat('\n')


# MCMC

# parameters
ncyc = 40000
nburn = 10000

# initial value of chain
thcur = th_mle
thout = th_mle
accept = 0

# MCMC loop
for (iter in (1:ncyc)) {
  if ((iter %% 2000)==0) {
    print(noquote(paste('MCMC Iteration', iter)))
  }  
  thprop = rnorm(1, thcur, th_mle_sd)
  alf = post_intgrnd(thprop)/post_intgrnd(thcur)
  alf = min(alf,1)
  u = runif(1)
  if (u <= alf) {
    accept = accept + 1 
    thcur=thprop  
  }
  thout = c(thout,thcur)
}
cat('\n')

# monitoring plot
itr = c(0:1000)
plot(itr,thout[1:1001],type='l')
itr = c(0:ncyc)
plot(itr,thout,type='l')

# histogram and summary statistics on the chain output
accept = accept/ncyc
print(noquote('acceptance rate'))
print(accept)
cat('\n')
thmcmc = thout[(nburn+1):ncyc]
hist(thmcmc,breaks='Scott',freq=FALSE)
lines(th,posterior,col='blue',lwd=2)
print(noquote('summary stats'))
print(summary(thmcmc))
cat('\n')
print(quantile(thmcmc,probs=c(0.05,0.95)))
cat('\n')

#posterior density estimate from MCMC sample
lthmcmc = log(thmcmc) - log(1-thmcmc)
lthdens = density(lthmcmc,bw='SJ')
thvals = 1 - 1/(1+exp(lthdens$x))
dens = lthdens$y/(thvals*(1-thvals))

#plots

#empirical and theoretical posterior
#solid black line is empirical based on MCMC sample
#dashed blue line is theoretical based on numerical integration
plot(thvals,dens,type='l')
lines(th,posterior,col='blue',lwd=2,lty=2)

# autocorrelations
nfin = ncyc-nburn
maxlag = 20
acorr = rep(0,maxlag)
for (k in 1:maxlag) {
  acorr[k] = cor(thmcmc[1:(nfin-k)],thmcmc[(k+1):nfin])
}
acorr = c(1,acorr)
plot(0:maxlag,acorr,pch=19,xlab='lag',ylab='corr')


