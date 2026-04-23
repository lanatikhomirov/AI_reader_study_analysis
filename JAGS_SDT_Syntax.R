#JAGS Syntax Input for per reader signal detection models (not intended for R code)
##Hierarchical Two-Choice Signal Detection THeory
data{
  nSignal = hit + miss
  nNoise = fa + cr
  nGroups = max(group)
  nSources = length(hit)
}
model{
  for(i in 1:nSources){
    #observed counts
    hit[i] ~ dbin(thetaHit[i], nSignal[i])
    fa[i] ~ dbin(thetaFA[i], nNoise[i])
    #equal variance gaussian SDT
    thetaHit[i] = 1 - phi(k[i] - d[i])
    thetaFA[i] = 1 - phi(k[i])
    k[i] = c[i] + d[i]/2
    beta[i] = exp(logdensity.norm(k[i], d[i], 1) - logdensity.norm(k[i], 0, 1))
    #individual priors
    d[i] ~ dnorm(muD[group[i]], 1/sigmaD[group[i]]^2)
    c[i] ~ dnorm(muC[group[i]], 1/sigmaC[group[i]]^2)
  }
  #representative
  for (g in 1:nGroups){
    dRep[g] ~ dnorm(muD[g], 1/sigmaD[g]^2)
    cRep[g] ~ dnorm(muC[g], 1/sigmaC[g]^2)
    kRep[g] = cRep[g] + dRep[g]/2
    thetaHitRep[g] = 1 - phi(kRep[g] - dRep[g])
    thetaFARep[g] = 1 - phi(kRep[g])
    hitPrd[g] ~ dbin(thetaHitRep[g], nPrdSig[1])
    faPrd[g] ~ dbin(thetaFARep[g], nPrdNoi[1])
  }
  #group priors
  for (g in 1:nGroups){
    muD[g] ~ dnorm(2.5, 1/1000^2)
    sigmaD[g] ~ dnorm(2.5,1/1000^2)T(0,)
    muC[g] ~ dnorm(2.5, 1/1000^2)
    sigmaC[g] ~ dnorm(2.5, 1/1000^2)T(0,)}
}
#JAGS Syntax Input for per pathology signal detection models (not intended for R code)
##Hierarchical Two-Choice Signal Detection THeory
data{
  nSignal = hit + miss
  nNoise = fa + cr
  nGroups = max(group)
  nSources = length(hit)
}
model{
  for(i in 1:nSources){
    #observed counts
    hit[i] ~ dbin(thetaHit[i], nSignal[i])
    fa[i] ~ dbin(thetaFA[i], nNoise[i])
    #equal variance gaussian SDT
    thetaHit[i] = 1 - phi(k[i] - d[i])
    thetaFA[i] = 1 - phi(k[i])
    k[i] = c[i] + d[i]/2
    beta[i] = exp(logdensity.norm(k[i], d[i], 1) - logdensity.norm(k[i], 0, 1))
    #individual priors
    d[i] ~ dnorm(muD[group[i]], 1/sigmaD[group[i]]^2)
    c[i] ~ dnorm(muC[group[i]], 1/sigmaC[group[i]]^2)
  }
  #representative
  for (g in 1:nGroups){
    dRep[g] ~ dnorm(muD[g], 1/sigmaD[g]^2)
    cRep[g] ~ dnorm(muC[g], 1/sigmaC[g]^2)
    kRep[g] = cRep[g] + dRep[g]/2
    thetaHitRep[g] = 1 - phi(kRep[g] - dRep[g])
    thetaFARep[g] = 1 - phi(kRep[g])
    hitPrd[g] ~ dbin(thetaHitRep[g], nPrdSig[1])
    faPrd[g] ~ dbin(thetaFARep[g], nPrdNoi[1])
  }
  #group priors
  for (g in 1:nGroups){
    muD[g] ~ dnorm(2.5, 1/3^2)
    sigmaD[g] ~ dnorm(2.5, 1/3^2)T(0,)
    muC[g] ~ dnorm(2.5, 1/3^2)
    sigmaC[g] ~ dnorm(2.5, 1/3^2)T(0,)}
}

#JAGS Syntax Input for AI signal detection models (not intended for R code)
#Hierarchical Two-Choice Signal Detection THeory
data{
  nSignal = hit + miss
  nNoise = fa + cr
  nGroups = max(group)
  nSources = length(hit)
}
model{
  for(i in 1:nSources){
    #observed counts
    hit[i] ~ dbin(thetaHit[i], nSignal[i])
    fa[i] ~ dbin(thetaFA[i], nNoise[i])
    #equal variance gaussian SDT
    thetaHit[i] = 1 - phi(k[i] - d[i])
    thetaFA[i] = 1 - phi(k[i])
    k[i] = c[i] + d[i]/2
    beta[i] = exp(logdensity.norm(k[i], d[i], 1) - logdensity.norm(k[i], 0, 1))
    #individual priors
    d[i] ~ dnorm(muD[group[i]], 1/sigmaD[group[i]]^2)
    c[i] ~ dnorm(muC[group[i]], 1/sigmaC[group[i]]^2)
  }
  #representative
  for (g in 1:nGroups){
    dRep[g] ~ dnorm(muD[g], 1/sigmaD[g]^2)
    cRep[g] ~ dnorm(muC[g], 1/sigmaC[g]^2)
    kRep[g] = cRep[g] + dRep[g]/2
    thetaHitRep[g] = 1 - phi(kRep[g] - dRep[g])
    thetaFARep[g] = 1 - phi(kRep[g])
    hitPrd[g] ~ dbin(thetaHitRep[g], nPrdSig[1])
    faPrd[g] ~ dbin(thetaFARep[g], nPrdNoi[1])
  }
  #group priors
  for (g in 1:nGroups){
    muD[g] ~ dnorm(0, 1^3/2)
    sigmaD[g] ~ dnorm(0, 1^3/2)T(0,)
    muC[g] ~ dnorm(0, 1^3/2)
    sigmaC[g] ~ dnorm(0, 1^3/2)T(0,)}
}