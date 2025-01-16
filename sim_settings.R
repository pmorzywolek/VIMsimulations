
#############################
### Simulations scenarios from "An Omnibus Non-Parametric Test of Equality in Distribution for Unknown Functions"
### by A. Luedtke et al. 
#############################

g0 = function(w){1/2}

noise.s = function(A,W){
	n = length(A)
	alpha = 3*plogis(A*W$W2)
	beta = 2*plogis((1-A)*W$W1)
	return(5*(rbeta(n,alpha,beta) - alpha/(alpha+beta)))
}

noise.s.lowervar = function(A,W){
	n = length(A)
	alpha = 6*plogis(A*W$W2)
	beta = 4*plogis((1-A)*W$W1)
	return(5*(rbeta(n,alpha,beta) - alpha/(alpha+beta)))
}

sim.data.s = function(n,Qbar,noise){
	W = data.frame(W1=2*runif(n)-1)
	W$W2 = 2*runif(n)-1
	W$W3 = 2*runif(n)-1
	W$W4 = 2*runif(n)-1
	W$W5 = 2*runif(n)-1
	A = rbinom(n,1,g0(W))
	Y = Qbar(A,W) + noise(A,W)
	return(list(W=W,A=A,Y=Y))
}

# sim.data.s = function(n,Qbar,noise){
#   W = data.frame(W5=2*runif(n)-1)
#   W$W2 = 2*runif(n)-1
#   W$W3 = 2*runif(n)-1
#   W$W4 = 2*runif(n)-1
#   W$W1 = (W$W2+W$W3+W$W4)/4 + (2*runif(n)-1)/4
#   A = rbinom(n,1,g0(W))
#   Y = Qbar(A,W) + noise(A,W)
#   return(list(W=W,A=A,Y=Y))
# }

######################################################################
# Our simulations
######################################################################
# Simulation 1 - equal in distribution and probability

Qbar.s1 = function(a,w){(w$W1^2 + w$W2 - 2*w$W3*w$W4)/5}
sim.data.s1 = function(n){sim.data.s(n,Qbar.s1,noise.s)}

######################################################################
# Simulation 2 - equal in distribution (**** confirm) not probability

Qbar.s2 = function(a,w){(w$W1^2 + w$W2 - 2*w$W3*w$W4 + 2*(a*w$W3 + (1-a)*w$W4))/5}
sim.data.s2 = function(n){sim.data.s(n,Qbar.s2,noise.s)}

######################################################################
# Simulation 3 - not equal in distribution (or probability)

Qbar.s3 = function(a,w){(w$W1^2 + w$W2 - 2*w$W3*w$W4 + 4*(a*w$W1))}
#Qbar.s3 = function(a,w){(w$W1^2 + w$W2 - 2*w$W3*w$W4 + 4*(a*w$W3))/5}
sim.data.s3 = function(n){sim.data.s(n,Qbar.s3,noise.s)}

######################################################################
# Simulation 4 - No reliance on W1

Qbar.s4 = function(a,w){(5*w$W2)/5}
#Qbar.s4 = function(a,w){(5*w$W2+a*w$W4)/5}
sim.data.s4 = function(n){sim.data.s(n,Qbar.s4,noise.s)}

######################################################################
# Simulation 5 - Reliance on W1

Qbar.s5 = function(a,w){(2.5*plogis(5*w$W1) - 2.5*w$W1*w$W2 + 5*w$W2)/5}
sim.data.s5 = function(n){sim.data.s(n,Qbar.s5,noise.s)}

######################################################################
# Racine, Hart, Li -- Section 4.1
######################################################################
# Simulation 6

Qbar.s6 = function(a,w,beta1){
	beta = cbind(c(1,beta1,1,1))
	return(c(cbind(1,a*(1+w$W2^2),w$W1,w$W2)%*%beta))}

sim.data.s6 = function(n,beta1){
	W = data.frame(W1=rbinom(n,1,1/2),W2=rnorm(n))
	A = rbinom(n,1,1/2)
	Y = Qbar.s6(A,W,beta1) + rnorm(n)
	return(list(W=W,A=A,Y=Y))
}

######################################################################
# Zambom & Akritas -- Equation 4.1
######################################################################
# Simulation 7

Qbar.s7 = function(w,fj){
	# Note: Compared to the notation of Zambom & Akritas, we use (W[1],W[2]) in place of (X[2],X[1])
	-w$W2 + w$W2^3 + fj(w$W1) 
}

sim.data.s7 = function(n,fj){
	W = data.frame(W1=rnorm(n),W2=rnorm(n))
	Y = Qbar.s7(W,fj) + 2*rnorm(n)
	return(list(W=W,Y=Y))
}

######################################################################
# Higher dimensions for E[Y|A=1,W]-E[Y|A=0,W] = 0 a.s.
######################################################################
# Simulation 8

sim.data.higherdim = function(n,noise,num.signal,num.nosignal){
	Qbar.alt = function(a,w){(w$W1^2 + w$W2 - 2*w$W3*w$W4 + 4*(a*w$W3))/5}
	Qbar.null = function(a,w){(w$W1^2 + w$W2 - 2*w$W3*w$W4)/5}
	W = data.frame(W1=2*runif(n)-1)
	W$W2 = 2*runif(n)-1
	W$W3 = 2*runif(n)-1
	W$W4 = 2*runif(n)-1
	W$W5 = 2*runif(n)-1
	A = rbinom(n,1,g0(W))
	if(num.signal==0){
		Y = sapply(1:num.nosignal,function(i){Qbar.null(A,W) + noise(A,W)})
	} else if(num.nosignal==0) {
		Y = sapply(1:num.signal,function(i){Qbar.alt(A,W) + noise(A,W)})
	} else {
		Y = cbind(sapply(1:num.signal,function(i){Qbar.alt(A,W) + noise(A,W)}),sapply(1:num.nosignal,function(i){Qbar.null(A,W) + noise(A,W)}))
	}
	Y = Y/20
	return(list(W=W,A=A,Y=Y))
}

######################################################################
# Simulation 8 - higher dimensions

Qbar.s8 = NA
sim.data.s8 = function(n,num.sig,num.nosig){sim.data.higherdim(n,noise.s,num.sig,num.nosig)}

######################################################################

sim.funs = list(sim1=list(Qbar.s1,sim.data.s1),
	sim2=list(Qbar.s2,sim.data.s2),
	sim3=list(Qbar.s3,sim.data.s3),
	sim4=list(Qbar.s4,sim.data.s4),
	sim5=list(Qbar.s5,sim.data.s5),
	sim6=list(Qbar.s6,sim.data.s6),
	sim7=list(Qbar.s7,sim.data.s7),
	sim8=list(Qbar.s8,sim.data.s8))

