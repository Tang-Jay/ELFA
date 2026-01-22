#==============================================#
#           Homoskedastic Linear Model         #  
#==============================================#
# 函数准备
rm(list = ls()) 
source('GlambdaChen.R')
generate_one_hot_matrix = function(X, m) {
  breaks = seq(0, 1, length.out = m + 1)
  group_indices = findInterval(X, breaks, rightmost.closed = TRUE)
  one_hot_matrix = matrix(0, nrow = length(X), ncol = m)
  # 快速定位需要设为 1 的位置，避免循环
  one_hot_matrix[cbind(1:length(X), group_indices)] = 1
  return(one_hot_matrix)
}
#==============================================#
# 全局参数
set.seed(123)  
nsim = 2000
m = 1
theta_P = 0
beta0 = 2
epsilon0= 0.05
a = 0.05
cut1=qchisq(1-a,1)
cut2=qchisq(1-2*a,1)
#==============================================#
# 微调参数
tau_u =  0.5
tau_l = -tau_u
taus=seq(tau_l,tau_u,0.05)
l=length(taus)
ns = c(1000,2000)
errorType = "error2"  # "error1" 或 "error2"
for(n in ns){
  PowerT04=rep(0,l)
  PowerT14=rep(0,l)
  PowerT24=rep(0,l)
  PowerT34=rep(0,l)
  
  j = 0
  for(tau in taus){
    j = j + 1
    # E(L|G) = E(Y - Y_hat) = (beta0-beta_1)EX = 0.5(beta0-beta_1) = tau
    beta1 = beta0 - 2*tau
    epsilon_star = tau
    
    f1 = 0 
    f04 = 0
    f14 = 0
    f24 = 0
    f34 = 0
    CP = c()
    for(i in 1:nsim){ 
      
      # 计算预测模型下的损失
      Xi = runif(n, min = 0, max = 1)   
      # 根据 errorType 选择误差分布
      if(errorType == "error1"){
        v = rnorm(n, mean = 0, sd = 1) # N(0, 1)
      } else if(errorType == "error2"){
        v = rexp(n, rate = 1) - 1 #  Exp(1) - 1
      } else {
        stop("errorType 必须是 'error1' 或 'error2'")
      }
      
      Yi = beta0 * Xi + v
      X = matrix(Xi, ncol = 1)  # 转换为 n×1 矩阵
      Y = matrix(Yi, ncol = 1)  # 转换为 n×1 矩阵
      Y_h = beta1 * X
      Li = Y - Y_h
      
      # 设置分组
      S = generate_one_hot_matrix(X, m)
      L = matrix(Li, n, m)
      
      # 构造估计函数
      Es =  matrix(epsilon_star, n, m, byrow = TRUE)
      E0 =  matrix(epsilon0, n, m, byrow = TRUE)
      
      # # Null - I error
      # z = (L - Es ) * S
      # lam = lambdaChen(z)
      # el = 2*sum(log(1+t(lam)%*%t(z)))
      # if(el > cut1) f1 = f1 + 1
      # CP = c(CP,el)
      
      # Alter Power：备择参数落入拒绝
      # T04
      z = (L - E0 ) * S
      lam = lambdaChen(z)
      T04=2*sum(log(1+t(lam)%*%t(z)))
      if(T04 > cut1){f04=f04+1}
      
      # T14 
      if(mean(L)<=epsilon0)
      {z = (L - E0 ) * S
      lam = lambdaChen(z)
      T14=2*sum(log(1+t(lam)%*%t(z)))} 
      else
      {T14=0}
      if(T14>cut2){f14=f14+1}
      
      # T24  
      if(mean(L)>=epsilon0)
      {z = (L - E0 ) * S
      lam = lambdaChen(z)
      T24=2*sum(log(1+t(lam)%*%t(z)))} 
      else
      {T24=0}
      if(T24>cut2){f24=f24+1}
      
      # T34  
      if(mean(L) <= - epsilon0) 
      {z = (L + E0 ) * S # L - (- E0 )
      lam = lambdaChen(z)
      T34=2*sum(log(1+t(lam)%*%t(z)))}
      else if(mean(L) >= epsilon0) 
      {z = (L - E0 ) * S
      lam = lambdaChen(z)
      T34=2*sum(log(1+t(lam)%*%t(z)))}
      else
      {T34=0}
      if(T34>=cut2){f34=f34+1}
    }
    
    cat("真值 β_0 =", round(beta0, 4), "\n")
    cat("估计 β_h =", round(beta1, 4), "\n")
    # cat('总样本个数',n,'\n')
    # cat('分组样本个数',colSums(S),'\n')
    # cat('分组样本损失均值',colSums(LS)/colSums(S),'\n')
    cat('整体样本损失均值', mean(L),'\n')
    cat("epsilon_star = ", epsilon_star, "\n")
    cat("epsilon0 =", epsilon0, "\n")
    cat('n  ','tau ',' CP ','PowerT04','PowerT14','PowerT24','PowerT34','\n')
    cat(n, tau, f1/nsim,'  ',f04/nsim,'  ', f14/nsim,'  ', f24/nsim,'  ', f34/nsim,'\n\n')
    
    # 保存内循环结果
    PowerT04[j]=f04/nsim
    PowerT14[j]=f14/nsim
    PowerT24[j]=f24/nsim
    PowerT34[j]=f34/nsim
  }
  

  write.csv(PowerT04, file = paste0("PowerT04-",errorType,'-',n,".csv"))
  write.csv(PowerT14, file = paste0("PowerT14-",errorType,'-',n,".csv"))
  write.csv(PowerT24, file = paste0("PowerT24-",errorType,'-',n,".csv"))
  write.csv(PowerT34, file = paste0("PowerT34-",errorType,'-',n,".csv"))
  
  # 四线合一绘图
  # 保存图片
  # setEPS()
  # postscript(paste0('Model3-Power-EL-',n,'.eps'), width=6, height=5)
  
  par(oma=c(0,0,0,0),mar=c(2,3,1.5,1))
  plot(taus,PowerT04,xaxs ="i", yaxs ="i",type="l",xaxt="n",yaxt="n",
       ylim=c(0,1),xlab="", ylab ="",col='white')  #i显示刻度，n隐藏刻度与数值
  # mgp第2值刻度值与坐标轴的距离
  # tcl取正值表示刻度向内
  # las坐标刻度水平
  # tck
  axis(1,seq(tau_l,tau_u,0.1),mgp=c(4,0,  0),tcl=0.5,font=2,lwd=2,las=1) 
  axis(2,seq(   0,     1,0.1),mgp=c(4,0.2,0),tcl=0.5,font=2,lwd=2,las=1) 
  axis(3,seq(tau_l,tau_u,0.1),tck=0.01,labels=F,tcl=0,lwd=2)
  axis(4,seq(   0,     1,0.1),         labels=F,tcl=0,lwd=2)
  title(main = paste0('Model3','  n = ',n,', m = ',m))
  title(xlab = "true disparity",line=1,col.lab = 1, font.lab =2, cex.lab = 1)
  title(ylab = "power",line=2,col.lab = 1, font.lab =2, cex.lab = 1)
  abline(h=0.05,lwd=1.5,col="gray")
  legend(x = tau_l+0.05, y = 0.3,inset=.02,cex=0.8,c("T04",'T14','T24','T34'),
         lty=c(1,2,1,4), pch=c(NA,NA,1,NA), col=c("black",'green','blue2','red2'))
  ## 描绘线条
  lines(taus,PowerT04,col="black",lty=1,lwd=2) 
  lines(taus,PowerT14,col="green2",lty=2,lwd=2)
  lines(taus,PowerT24,col="blue2", type="b",lwd=2)
  lines(taus,PowerT34,col="red2",  lty=4,lwd=2)
  
  # dev.off()
}



