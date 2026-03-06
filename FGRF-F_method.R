

library(SKAT)
library(CompQuadForm)
library(kinship2)

#########################
#   Main function
#########################

##  methods include
#   G: global test
#   S: stratified test
#   W: within-family test, PS: please remove the families with only one member before use
#   F: fisher test combining S and W
#   M: minimum P-value test combining S and W
#   Remark: the combined methods follow the orthogonal property of S and W

FGRF<-function(Z,result.null,weight=NULL,method="M",resample=10000)
{
  if (resample!=0){
    if (method=="G"){p.value<-test.FGRF.B(Z,result.null,weight=weight,method="G",resample=resample)}
    if (method=="S"){p.value<-test.FGRF.B(Z,result.null,weight=weight,method="S",resample=resample)}
    if (method=="W"){p.value<-test.FGRF.B(Z,result.null,weight=weight,method="W")}
    if (method=="F")
    {
      p.S<-test.FGRF.B(Z,result.null,weight=weight,method="S",resample=resample)
      p.W<-test.FGRF.B(Z,result.null,weight=weight,method="W")
      p.value.fisher<-pchisq(-2*log(p.S)-2*log(p.W),4,lower.tail=FALSE)
      p.value <- list(between=p.S, within=p.W, fishero=p.value.fisher)
    }
    if (method=="M")
    {
      p.S<-test.FGRF.B(Z,result.null,weight=weight,method="S",resample=resample)
      p.W<-test.FGRF.B(Z,result.null,weight=weight,method="W")
      p.min<-min(p.S,p.W)
      p.value<-1-(1-p.min)^2
    }
  }else{
    if (method=="G"){p.value<-test.FGRF(Z,result.null,weight=weight,method="G")}
    if (method=="S"){p.value<-test.FGRF(Z,result.null,weight=weight,method="S")}
    if (method=="W"){p.value<-test.FGRF(Z,result.null,weight=weight,method="W")}
    if (method=="F")
    {
      p.S<-test.FGRF(Z,result.null,weight=weight,method="S")
      p.W<-test.FGRF(Z,result.null,weight=weight,method="W")
      p.value.fisher<-pchisq(-2*log(p.S)-2*log(p.W),4,lower.tail=FALSE)
      p.value <- list(between=p.S, within=p.W, fishero=p.value.fisher)
    }
    if (method=="M")
    {
      p.S<-test.FGRF(Z,result.null,weight=weight,method="S")
      p.W<-test.FGRF(Z,result.null,weight=weight,method="W")
      p.min<-min(p.S,p.W)
      p.value<-1-(1-p.min)^2
    }
  }
  return(p.value)
}

#########################
#   Null model fitting
#########################

null.FGRF<-function(Y,family,X=NULL,out_type="C") #Y: n*1 matrix, time:n*2 matrix, X:Environment n*p matrix
{
  ##Preliminary
  Y<-as.matrix(Y);n<-nrow(Y);index.cluster<-unique(family[,1])
  X1<-cbind(rep(1,n),X);p<-ncol(X1)-1;V<-diag(1,n);J<-matrix(0,n,n)
  S.kinship<-matrix(0,n,n);S.neighbor<-matrix(0,n,n);S.uniform<-matrix(0,n,n)
  #within-family similarity
  for (i in index.cluster)
  {
    index<-which(family[,1]==i);ni<-length(index)
    if(ni==1){S.kinship[index,index]=S.neighbor[index,index]=S.uniform[index,index]=0}else{
      J[index,index]<-matrix(1/ni,ni,ni)
      S.kinship[index,index]<-as.matrix(makekinship(family[index,1], family[index,2], family[index,3], family[index,4]))
      S.neighbor[index,index]<-Distance.fmatrix(family[index,])
      S.uniform[index,index]<-matrix(1,ni,ni)
      diag(S.kinship[index,index])<-0;diag(S.neighbor[index,index])<-0;diag(S.uniform[index,index])<-0
    }
  }
  #Iteration to get beta and eta
  step.error<-Inf;beta<-rep(0,p+1);eta<-c(0,0,0);iter<-0 #iteration time
  while (step.error>0.00001)
  {
    step.beta<-Inf;mu<-rep(mean(Y),n);Y.res<-Y-mu;#initiate residual
    while (step.beta>0.00001)
    {
      if (out_type=="C")
      {delta<-rep(1,n);A<-t(X1)%*%V%*%X1;B<-t(X1)%*%V%*%Y.res}
      if (out_type=="D")
      {
        delta<-as.vector(mu*(1-mu));
        A<-t(delta^{1/2}*X1)%*%V%*%(delta^{1/2}*X1);
        B<-t(delta^{1/2}*X1)%*%V%*%(delta^{-1/2}*Y.res)
      }
      #calculating residual
      beta.new<-beta+solve(A)%*%B;
      if (out_type=="C"){mu<-X1%*%beta.new;Y.res<-Y-mu}
      if (out_type=="D"){mu<-exp(X1%*%beta.new)/(1+exp(X1%*%beta.new));Y.res<-Y-mu}
      #calculate step beta error
      step.beta<-sum((beta.new-beta)^2);beta<-beta.new
    }
    #Generate RF psuedo variables
    x.field<-cbind(S.kinship%*%Y.res,S.neighbor%*%Y.res,S.uniform%*%Y.res)
    eta.new<-lm(Y.res~0+x.field)$coefficients;eta.new[is.na(eta.new)]<-0#this is the new code to make this robust when # member<3
    #calculate step error
    step.error<-sum(c(beta.new-beta,eta.new-eta)^2);iter<-iter+1
    beta<-beta.new;eta<-eta.new
    V<-diag(1,n)-eta[1]*S.kinship-eta[2]*S.neighbor-eta[3]*S.uniform
  }
  return(list(Y.res=Y.res,family=family,X1=X1,eta=eta,beta=beta,V=V,J=J,S.kinship=S.kinship,S.neighbor=S.neighbor,S.uniform=S.uniform,delta=delta,out_type=out_type))
}

#########################
#   Testing functions 
#########################

test.FGRF.B<-function(Z,result.null,weight=NULL,method="G",MAF=NULL,resample=5000) 
  #Z: n*t matrix; result.null: result of null.longGRF; method: O:overall, A:adjust for PS, H:heterogenous
{
  # recall data
  Y.res<-result.null$Y.res;family<-result.null$family;n<-length(Y.res)
  X1<-result.null$X1;eta<-result.null$eta;beta<-result.null$beta
  V<-result.null$V;S.kinship<-result.null$S.kinship;
  S.neighbor<-result.null$S.neighbor;S.uniform<-result.null$S.uniform
  J<-result.null$J;delta<-result.null$delta
  #calculate allele.freq
  #for now we use all individuals to calculate MAF if MAF is not provided
  #par.geno<-Z[which(family[,3]<=0),];
  Z<-apply(Z,2,Minor.allele)
  MAF<-apply(Z,2,mean)/2 # calculate population based allele.freq
  if(length(weight)==0){weight=rep(1,length(MAF))}#weight<-1/sqrt(2*MAF*(1-MAF))}#or dbeta(MAF,1,25) as in SKAT
  weight<-weight[MAF!=0];Z<-Z[,MAF!=0];MAF<-MAF[MAF!=0] # consider variants with variation
  
  #Get centered and weighted genotype
  G<-Get.newG(Z,weight)
  # preliminary
  index.cluster<-unique(family[,1])
  dimY<-nrow(Y.res);m<-length(index.cluster);dimX<-ncol(X1);dimG<-ncol(G) #number of SNP
  
  # tests
  if (method=="G")
  {
    # generalized score test
    S<-NULL;G.temp<-NULL
    S1<-matrix(0,2*dimG,1);Si.A<-matrix(0,2*dimG,m)
    colnames(Si.A)<-index.cluster;
    for (i in index.cluster)
    {
      index<-which(family[,1]==i);ni<-length(index)
      Vi<-V[index,index]#diag(1,ni)-eta[1]*S.kinship-eta[2]*S.neighbor-eta[3]*S.uniform
      Gi<-G[index,];Xi<-X1[index,];Yi<-as.matrix(Y.res[index,])
      delta_i<-delta[index]
      if (ni==1) {Gi<-t(Gi);Xi<-t(Xi)}
      G.temp<-cbind(Vi%*%Gi,Gi)
      # calculate cluster based statistics
      Si.A[,i]<-t(G.temp)%*%Yi/sqrt(m)
    }
    S1<-as.matrix(apply(Si.A,1,sum))
    # test statistic
    Q<-t(S1[(dimG+1):(2*dimG),])%*%S1[1:dimG,]
    # null distribution
    perturb.coef<-matrix(rbinom(m*resample,1,0.5)*2-1,m,resample)
    perturb.S1<-Si.A%*%perturb.coef
    # calculate bootstrap based mean, variance and kurtosis
    perturb.Q<-NULL
    for (k in 1:resample){perturb.Q<-c(perturb.Q,t(perturb.S1[(dimG+1):(2*dimG),k])%*%perturb.S1[1:dimG,k])}
    #perturb.Q<-diag(t(perturb.S1[(dimG+1):(2*dimG),])%*%perturb.S1[1:dimG,])
    perturb.mean<-mean(perturb.Q)
    perturb.variance<-var(perturb.Q)
    perturb.kurtosis<-mean((perturb.Q-perturb.mean)^4)/perturb.variance^2-3
    # calculate p.value
    if (perturb.kurtosis>0){df<-12/perturb.kurtosis}else{
      df<-100000
    }
    p.value<-1-pchisq((Q-perturb.mean)*sqrt(2*df)/sqrt(perturb.variance)+df,df)
    
    #cperturb.S1<-perturb.S1-apply(perturb.S1,1,mean)
    # calculate bootstrap based covariance matrix
    #M<-cperturb.S1%*%t(cperturb.S1)/resample
    #M.rotate<-cbind(M[,(dimG+1):(2*dimG)],M[,1:dimG])
    #eigen.M<-Re(eigen(M.rotate,symmetric=FALSE,only.value=TRUE)$values)
    # calculate p.value
    #p.value<-davies(2*Q,eigen.M)$Qq
  }
  if (method=="S")
  {
    # generalized score test
    G<-G-J%*%G
    #dS<-matrix(0,2*dimG+dimX,dimX);
    S<-NULL;G.temp<-NULL
    S1<-matrix(0,2*dimG,1);Si.A<-matrix(0,2*dimG,m)
    colnames(Si.A)<-index.cluster;
    for (i in index.cluster)
    {
      index<-which(family[,1]==i);ni<-length(index)
      Vi<-V[index,index]#diag(1,ni)-eta[1]*S.kinship-eta[2]*S.neighbor-eta[3]*S.uniform
      Gi<-G[index,];Xi<-X1[index,];Yi<-as.matrix(Y.res[index,])
      delta_i<-delta[index]
      if (ni==1) {Gi<-t(Gi);Xi<-t(Xi)}
      G.temp<-cbind(Vi%*%Gi,Gi)
      # calculate cluster based statistics
      Si.A[,i]<-t(G.temp)%*%Yi/sqrt(m)
    }
    S1<-as.matrix(apply(Si.A,1,sum))
    # test statistic
    Q<-t(S1[(dimG+1):(2*dimG),])%*%S1[1:dimG,]
    # null distribution
    perturb.coef<-matrix(rbinom(m*resample,1,0.5)*2-1,m,resample)
    perturb.S1<-Si.A%*%perturb.coef
    # calculate bootstrap based mean, variance and kurtosis
    perturb.Q<-NULL
    for (k in 1:resample){perturb.Q<-c(perturb.Q,t(perturb.S1[(dimG+1):(2*dimG),k])%*%perturb.S1[1:dimG,k])}
    #perturb.Q<-diag(t(perturb.S1[(dimG+1):(2*dimG),])%*%perturb.S1[1:dimG,])
    perturb.mean<-mean(perturb.Q)
    perturb.variance<-var(perturb.Q)
    perturb.kurtosis<-mean((perturb.Q-perturb.mean)^4)/perturb.variance^2-3
    # calculate p.value
    if (perturb.kurtosis>0){df<-12/perturb.kurtosis}else{
      df<-100000
    }
    p.value<-1-pchisq((Q-perturb.mean)*sqrt(2*df)/sqrt(perturb.variance)+df,df)
    
    #cperturb.S1<-perturb.S1-apply(perturb.S1,1,mean)
    #M<-cperturb.S1%*%t(cperturb.S1)/resample
    #M.rotate<-cbind(M[,(dimG+1):(2*dimG)],M[,1:dimG])
    #eigen.M<-Re(eigen(M.rotate,symmetric=FALSE,only.value=TRUE)$values)
    # calculate p.value
    #p.value<-davies(2*Q,eigen.M)$Qq
  }
  if (method=="W")
  {
    # generalized score test
    f<-cbind(S.kinship%*%Y.res,S.neighbor%*%Y.res,S.uniform%*%Y.res)
    temp<-lm(Y.res~0+f)$coefficients;na.index<-is.na(temp)#this is the new code to make this robust when # member<3
    f<-as.matrix(f[,na.index==F])
    
    dS<-matrix(0,1+ncol(f),ncol(f));S.w<-matrix(0,n,n)
    S1<-0;S0<-matrix(0,ncol(f),1);D<-matrix(0,1+ncol(f),1+ncol(f))
    #G<-G-J%*%G
    for (i in index.cluster)
    {
      index<-which(family[,1]==i);Gi<-G[index,]
      S.w[index,index]<-Gi%*%t(Gi);diag(S.w[index,index])<-0
    }
    #some algebra
    v1<-V%*%Y.res;w1<-S.w%*%Y.res
    #f1<-S.kinship%*%Y.res;f2<-S.neighbor%*%Y.res;f3<-S.uniform%*%Y.res
    A<-cbind(w1,v1,f);B<-t(A)%*%A/m
    sim.names<-c("w.sim1","w.sim2","w.sim3")
    colnames(B)<-c("g.sim","precision",sim.names[na.index==F])
    rownames(B)<-c("g.sim","precision",sim.names[na.index==F])
    S.mean<-as.matrix(B[-2,2])
    for (i in index.cluster)
    {
      index<-which(family[,1]==i);ni<-length(index)
      #some algebra, calculate within family score statistics
      v1i<-v1[index,];w1i<-w1[index,]
      #f1i<-f1[index,];f2i<-f2[index,];f3i<-f3[index,]
      fi<-f[index,]
      Ai<-cbind(w1i,v1i,fi);Bi<-t(Ai)%*%Ai
      # calculate cluster based statistics
      Si<-as.matrix(Bi[-2,2]);dSi<--Bi[-2,-c(1,2)];Di<-(Si-S.mean)%*%t(Si-S.mean)
      # calculate overall statistics
      S1<-S1+Si[1,];dS<-dS+dSi;D<-D+Di
    }
    D<-D/m
    S1<-S1/sqrt(m);dS<-dS/sqrt(m)
    # variance
    P<-dS[1,]%*%solve(dS[2:(1+ncol(f)),])
    D11<-D[1,1];D10<-D[1,2:(1+ncol(f))];D00<-D[2:(1+ncol(f)),2:(1+ncol(f))]
    M<-D11-P%*%t(t(D10))-D10%*%t(P)+P%*%D00%*%t(P)
    # test statistic
    Q<-S1/sqrt(M)
    # calculate p.value
    p.value<-as.numeric(pnorm(Q,lower.tail=FALSE))
  }
  return(p.value)
}

test.FGRF<-function(Z,result.null,weight=NULL,method="G",MAF=NULL) 
#Z: n*t matrix; result.null: result of null.longGRF; method: O:overall, A:adjust for PS, H:heterogenous
{
  # recall data
  Y.res<-result.null$Y.res;family<-result.null$family;n<-length(Y.res)
  X1<-result.null$X1;eta<-result.null$eta;beta<-result.null$beta
  V<-result.null$V;S.kinship<-result.null$S.kinship;
  S.neighbor<-result.null$S.neighbor;S.uniform<-result.null$S.uniform
  J<-result.null$J;delta<-result.null$delta
  #calculate allele.freq
  #for now we use all individuals to calculate MAF if MAF is not provided
  #par.geno<-Z[which(family[,3]<=0),];
  Z<-apply(Z,2,Minor.allele)
  MAF<-apply(Z,2,mean)/2 # calculate population based allele.freq
  if(length(weight)==0){weight=rep(1,length(MAF))}#weight<-1/sqrt(2*MAF*(1-MAF))}#or dbeta(MAF,1,25) as in SKAT
  weight<-weight[MAF!=0];Z<-Z[,MAF!=0];MAF<-MAF[MAF!=0] # consider variants with variation

  #Get centered and weighted genotype
  G<-Get.newG(Z,weight)
  # preliminary
  index.cluster<-unique(family[,1])
  dimY<-nrow(Y.res);m<-length(index.cluster);dimX<-ncol(X1);dimG<-ncol(G) #number of SNP
  
  # tests
  if (method=="G")
  {
    # generalized score test
    dS<-matrix(0,2*dimG+dimX,dimX);S<-NULL;G.temp<-NULL
    S1<-matrix(0,2*dimG,1);S0<-matrix(0,dimX,1);D<-matrix(0,2*dimG+dimX,2*dimG+dimX)   
    S.mean<-t(cbind(t(Y.res)%*%V%*%G,t(Y.res)%*%G,t(delta^(-1/2)*Y.res)%*%V%*%(delta^{1/2}*X1)))/m
    for (i in index.cluster)
    {
      index<-which(family[,1]==i);ni<-length(index)
      Vi<-V[index,index]#diag(1,ni)-eta[1]*S.kinship-eta[2]*S.neighbor-eta[3]*S.uniform
      Gi<-G[index,];Xi<-X1[index,];Yi<-as.matrix(Y.res[index,])
      delta_i<-delta[index]
      if (ni==1) {Gi<-t(Gi);Xi<-t(Xi)}
      G.temp<-cbind(Vi%*%Gi,Gi,(delta_i^{-1/2}*Vi)%*%(delta_i^{1/2}*Xi))
      # calculate cluster based statistics
      Si<-t(G.temp)%*%Yi;dSi<--t(G.temp)%*%(delta_i*Xi);Di<-(Si-S.mean)%*%t(Si-S.mean)
      # calculate overall statistics
      S1<-S1+Si[1:(2*dimG),];dS<-dS+dSi;D<-D+Di
    }
    D<-D/m
    S1<-S1/sqrt(m);dS<-dS/sqrt(m)
    # test statistic
    Q<-t(S1[(dimG+1):(2*dimG),])%*%S1[1:dimG,]
    # null distribution
    P<-dS[1:(2*dimG),]%*%solve(dS[(2*dimG+1):(2*dimG+dimX),])
    D11<-D[1:(2*dimG),1:(2*dimG)];D10<-D[1:(2*dimG),(2*dimG+1):(2*dimG+dimX)];D00<-D[(2*dimG+1):(2*dimG+dimX),(2*dimG+1):(2*dimG+dimX)]
    M<-D11-P%*%t(D10)-D10%*%t(P)+P%*%D00%*%t(P)
    M.rotate<-cbind(M[,(dimG+1):(2*dimG)],M[,1:dimG])
    eigen.M<-Re(eigen(M.rotate,symmetric=FALSE,only.value=TRUE)$values)
    # calculate p.value
    p.value<-davies(2*Q,eigen.M)$Qq
  }
  if (method=="S")
  {
    # generalized score test
    dS<-matrix(0,2*dimG+dimX,dimX);
    S1<-matrix(0,2*dimG,1);S0<-matrix(0,dimX,1);D<-matrix(0,2*dimG+dimX,2*dimG+dimX)
    G<-G-J%*%G
    S.mean<-t(cbind(t(Y.res)%*%V%*%G,t(Y.res)%*%G,t(delta^(-1/2)*Y.res)%*%V%*%(delta^{1/2}*X1)))/m
    for (i in index.cluster)
    {
      index<-which(family[,1]==i);ni<-length(index)
      Vi<-V[index,index]#diag(1,ni)-eta[1]*S.kinship-eta[2]*S.neighbor-eta[3]*S.uniform
      Gi<-G[index,];Xi<-X1[index,];Yi<-as.matrix(Y.res[index,])
      delta_i<-delta[index]
      if (ni==1) {Gi<-t(Gi);Xi<-t(Xi)}
      G.temp<-cbind(Vi%*%Gi,Gi,(delta_i^{-1/2}*Vi)%*%(delta_i^{1/2}*Xi))
      # calculate cluster based statistics
      Si<-t(G.temp)%*%Yi;dSi<--t(G.temp)%*%(delta_i*Xi);Di<-(Si-S.mean)%*%t(Si-S.mean)
      # calculate overall statistics
      S1<-S1+Si[1:(2*dimG),];dS<-dS+dSi;D<-D+Di
    }
    D<-D/m
    S1<-S1/sqrt(m);dS<-dS/sqrt(m)
    # test statistic
    Q<-t(S1[(dimG+1):(2*dimG),])%*%S1[1:dimG,]
    # null distribution
    P<-dS[1:(2*dimG),]%*%solve(dS[(2*dimG+1):(2*dimG+dimX),])
    D11<-D[1:(2*dimG),1:(2*dimG)];D10<-D[1:(2*dimG),(2*dimG+1):(2*dimG+dimX)];D00<-D[(2*dimG+1):(2*dimG+dimX),(2*dimG+1):(2*dimG+dimX)]
    M<-D11-P%*%t(D10)-D10%*%t(P)+P%*%D00%*%t(P)
    M.rotate<-cbind(M[,(dimG+1):(2*dimG)],M[,1:dimG])
    eigen.M<-Re(eigen(M.rotate,symmetric=FALSE,only.value=TRUE)$values)
    # calculate p.value
    p.value<-davies(2*Q,eigen.M)$Qq
  }
  if (method=="W")
  {
    # generalized score test
    f<-cbind(S.kinship%*%Y.res,S.neighbor%*%Y.res,S.uniform%*%Y.res)
    temp<-lm(Y.res~0+f)$coefficients;na.index<-is.na(temp)#this is the new code to make this robust when # member<3
    f<-as.matrix(f[,na.index==F])
    
    dS<-matrix(0,1+ncol(f),ncol(f));S.w<-matrix(0,n,n)
    S1<-0;S0<-matrix(0,ncol(f),1);D<-matrix(0,1+ncol(f),1+ncol(f))
    #G<-G-J%*%G
    for (i in index.cluster)
    {
      index<-which(family[,1]==i);Gi<-G[index,]
      S.w[index,index]<-Gi%*%t(Gi);diag(S.w[index,index])<-0
    }
    #some algebra
    v1<-V%*%Y.res;w1<-S.w%*%Y.res
    #f1<-S.kinship%*%Y.res;f2<-S.neighbor%*%Y.res;f3<-S.uniform%*%Y.res
    A<-cbind(w1,v1,f);B<-t(A)%*%A/m
    sim.names<-c("w.sim1","w.sim2","w.sim3")
    colnames(B)<-c("g.sim","precision",sim.names[na.index==F])
    rownames(B)<-c("g.sim","precision",sim.names[na.index==F])
    S.mean<-as.matrix(B[-2,2])
    for (i in index.cluster)
    {
      index<-which(family[,1]==i);ni<-length(index)
      #some algebra, calculate within family score statistics
      v1i<-v1[index,];w1i<-w1[index,]
      #f1i<-f1[index,];f2i<-f2[index,];f3i<-f3[index,]
      fi<-f[index,]
      Ai<-cbind(w1i,v1i,fi);Bi<-t(Ai)%*%Ai
      # calculate cluster based statistics
      Si<-as.matrix(Bi[-2,2]);dSi<--Bi[-2,-c(1,2)];Di<-(Si-S.mean)%*%t(Si-S.mean)
      # calculate overall statistics
      S1<-S1+Si[1,];dS<-dS+dSi;D<-D+Di
    }
    D<-D/m
    S1<-S1/sqrt(m);dS<-dS/sqrt(m)
    # variance
    P<-dS[1,]%*%solve(dS[2:(1+ncol(f)),])
    D11<-D[1,1];D10<-D[1,2:(1+ncol(f))];D00<-D[2:(1+ncol(f)),2:(1+ncol(f))]
    M<-D11-P%*%t(t(D10))-D10%*%t(P)+P%*%D00%*%t(P)
    # test statistic
    Q<-S1/sqrt(M)
    # calculate p.value
    p.value<-as.numeric(pnorm(Q,lower.tail=FALSE))
  }
  return(p.value)
}

#Family distance matrix
Check.share<-function(x,y){return(as.numeric(x==y)*(x>0 & y>0))}

Distance.fmatrix<-function(X) #family distance matrix, with diag = 0
{
  #checking parent-kid
  #temp<-outer(X[,2],X[,3],Check.share)+outer(X[,2],X[,4],Check.share)+outer(X[,3],X[,2],Check.share)+outer(X[,4],X[,2],Check.share)
  #checking siblings
  temp<-outer(X[,3],X[,3],Check.share)+outer(X[,3],X[,4],Check.share)+outer(X[,4],X[,3],Check.share)+outer(X[,4],X[,4],Check.share)
  temp<-temp/2
  return(temp)
}

Get.sqrt<-function(A){
  a.eig <- eigen(A,symmetric=TRUE)
  ID1<-which(a.eig$values > 0)
  if(length(ID1)== 0){
    stop("Error to obtain matrix square!")
  }
  a.sqrt <- a.eig$vectors[,ID1] %*% diag(sqrt(a.eig$values[ID1])) %*% t(a.eig$vectors[,ID1])
  return(a.sqrt)
}

Get.newG<-function(Z,weights) #get centered and weighted genotype
{
  Make.center<-function(x){return(x-mean(x))}
  G<-apply(Z,2,Make.center)%*%diag(weights)
  return(G)
}
#Data management
Minor.allele<-function(x){if(mean(x)>1){x<-2-x};return(x)}
Standardize<-function(x){return((x-mean(x))/sd(x))}
Center<-function(x){return(x-mean(x))}
Variation<-function(x){x<-apply(x,2,Minor.allele);x<-x[,which(apply(x,2,sd)>0)];return(x)}
Common<-function(x){x<-apply(x,2,Minor.allele);freq<-apply(x,2,mean)/2;x<-x[,which(freq>0.05)];return(x)}

