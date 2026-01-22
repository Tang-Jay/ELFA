lambdaYu<-function(g){
  M=0
  k=0
  gama=1
  tol=1e-11
  dif=1
  #R<-function(lam){R0=sum(log(1+t(lam)%*%t(u)));return(R0)}
  R1=0
  R2=0
  
  while(dif>tol && k<=15){
    # 计算R1、R2
    for(i in 1:n){
      #for(i in 1:(n+1)){ #调整后的(n+1)样本下的
      aa=as.numeric(1+M*g[i])
      R1=R1+g[i]/aa 
      R2=R2-(g[i]*g[i]/aa^2)
    }
    
    delta=(-1/R2)*R1
    dif=sqrt(t(delta)*delta)
    sigma=gama*delta
    while(min(1+(M+sigma)*g)<=0){
      gama=gama/2
      sigma=gama*delta
    }
    
    M=M+sigma
    gama=1/sqrt(k+1)
    k=k+1
  }
  return(M)
} 