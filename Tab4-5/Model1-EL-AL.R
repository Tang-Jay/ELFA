# =============================================== #
#                  Model1 AL                      #
# =============================================== #
rm(list = ls())
generate_one_hot_matrix <- function(X, m) {
  breaks <- seq(0, 1, length.out = m + 1)
  group_indices <- findInterval(X, breaks, rightmost.closed = TRUE)
  one_hot_matrix <- matrix(0, nrow = length(X), ncol = m)
  # 快速定位需要设为 1 的位置，避免循环
  one_hot_matrix[cbind(1:length(X), group_indices)] <- 1
  return(one_hot_matrix)
}
source('GlambdaChen.R')
library('sysfonts')
library('showtextdb')
library('showtext')
showtext_auto(enable = TRUE)
font_add('simhei', 'simhei.ttf')
# ---------------------参数赋值------------------- #
set.seed(123)
a  <- 0.95
m <- 1
beta0 <- 2
epsilon0 <- 1
epsilon <- 1
theta_P = 0
# ns = c(50,100,200,400,800,1600,2000,4000)
ns = c(400,800,1600,2000,4000)
# ---------------------开始计算------------------- #
cat('ep0','n','ep_h1',' lb ',' ub ',' ELAL',' alb ',' aub',' AELAL','\n')
for(n in ns){
  # ---------------------固定参数------------------- #
  # 估计参数beta
  Xi <- runif(n, min = 0, max = 1)           
  Yi <- rnorm(n, mean = beta0 * Xi, sd = 1)
  X <- matrix(Xi, ncol = 1)  # 转换为 n×1 矩阵
  Y <- matrix(Yi, ncol = 1)  # 转换为 n×1 矩阵
  XtX <- t(X) %*% X          # X转置X
  XtX_inv <- solve(XtX)      # (X转置X)的逆
  XtY <- t(X) %*% Yi         # X转置Y
  beta_h <- XtX_inv %*% XtY 
  beta_h <- as.numeric(beta_h)  # 将矩阵转换为标量
  
  # 计算Loss
  Y_h <- beta_h * X
  Y_h <- beta_h * X
  Li <- (Y - Y_h)^2
  L <- matrix(Li, ncol = 1)
  
  # 设置分组
  S <- generate_one_hot_matrix(X, m)
  L <- matrix(Li, n, m)

  if(1>log(n)/2) an=1 else an=log(n)/2
  cut = exp(-qchisq(a,1)/2)
  # ---------------------开始模拟------------------- #
  tol = 1e-08
  lb = 0; alb = 0
  ub = 0; aub = 0
  times = 0; atimes = 0
  elrMax_epsilonG = 0; aelrMax_epsilonG = 0
  elRatio=c(0);aelRatio=c(0)
  
  epsilonGs = seq(0.01,2,0.0001)
  for(epsilonG in epsilonGs){
    # 估计方程
    E <-  matrix(epsilonG, n, m, byrow = TRUE)
    g = (L - E ) * S
    
    # 计算EL值
    z = g
    lam = c(lambdaChen(z))
    npi = 1/(1+lam*z)
    elr = prod(npi)
    # el = 2*sum(log(1+t(lam)%*%t(z)))
    # (-2)*log(elr)==el
    if(elr>max(elRatio)){elrMax_epsilonG=epsilonG}
    elRatio = c(elRatio,elr)
    if(elr>=cut && times==0){lb=epsilonG;times=1}
    if(elr>=cut && times==1){ub=epsilonG}
    
    # # 计算AEL值
    # az=rbind(z,-an*colMeans(z))
    # alam=c(lambdaChen(az))
    # anpi = 1/(1+alam*az)
    # aelr = prod(anpi)
    # # ael = 2*sum(log(1+t(alam)%*%t(az)))
    # # (-2)*log(aelr)==ael
    # if(aelr>max(aelRatio)){aelrMax_epsilonG=epsilonG}
    # aelRatio = c(aelRatio,aelr)
    # if(aelr>=cut && atimes==0){alb=epsilonG;atimes=1}
    # if(aelr>=cut && atimes==1){aub=epsilonG}
  }
  
  # setEPS()
  # postscript(paste0('Model1-AL-',n,'.eps'), width=5.5, height=4)
  # 空白画布
  plot(epsilonGs,epsilonGs,
       xlim=c(0,2),ylim=c(0,1),col='white',
       yaxt = 'n', ann = F)
  axis(2, las = 1)
  title( main=paste0('Model1 epsilon0 = ',epsilon0,', n = ',n),
         xlab='epsilonG',ylab='elr')
  legend('topright',legend=c('AELCP','  ELCP'),
         col=c(col='aquamarine3','blue1'),
         lty=c(1,1),bty='n',lwd=1.5)
  # cut图
  abline(h=cut,col='red')
  text(0.05,0.2,label = round(cut,4),col='red')
  
  # elr图
  points(epsilonGs,elRatio[-1],type='o',lty=1,lwd=0.3,cex=1,pch=20,col='blue1')
  abline(v=elrMax_epsilonG,col='blue1')
  abline(v=lb,col='blue1')
  abline(v=ub,col='blue1')
  text(elrMax_epsilonG,0.6,label = elrMax_epsilonG,col='blue1')
  text(ub+0.15,0.2,label = ub,col='blue1')
  text(lb-0.15,0.2,label = lb,col='blue1')
  
  # # aelr图
  # points(epsilonGs,aelRatio[-1],type='o',lty=1,lwd=0.3,cex=0.5,pch=20,col='aquamarine3')
  # abline(v=aelrMax_epsilonG,col='aquamarine3')
  # abline(v=alb,col='aquamarine3')
  # abline(v=aub,col='aquamarine3')
  # text(aelrMax_epsilonG,0.5,label = aelrMax_epsilonG,col='aquamarine3')
  # text(alb-0.15,0.1,label = alb,col='aquamarine3')
  # text(aub+0.15,0.1,label = aub,col='aquamarine3')
  # # dev.off()
  
  # 计算置信区域长度
  ELAL = ub-lb
  # AELAL = aub-alb
  
  cat(epsilon0,n,elrMax_epsilonG,lb,ub,ELAL,'\n')
  # cat(epsilon0,n,elrMax_epsilonG,lb,ub,ELAL,alb,aub,AELAL,'\n')
}

# 展示数据
# cat('数据结构','\n')
# data <- data.frame(X = Xi, Y = Yi, L = Li, S = S)
# print(head(data))
# 
# LS = c(L) * S
# ES = epsilon * S
# 
# cat('样本损失分组','\n')
# print(head(LS))
# 
# cat('样本epsilon分组','\n')
# print(head(ES))
# 
# cat('估计方程','\n')
# print(head(g))
# 
# cat("真值 β_0 =", round(beta0, 4), "\n")
# cat("估计 β_h =", round(beta_h, 4), "\n")
# cat('总样本个数',n,'\n')
# cat('分组样本个数',colSums(S),'\n')
# 
# cat('分组样本损失均值',colSums(LS)/colSums(S),'\n')
# cat('整体样本损失均值', mean(L),'\n')
# cat("epsilon0 =", epsilon0, "\n")
# cat("epsilonG_h =", elrMax_epsilonG, "\n")


