#==============================================#
#           Homoskedastic Linear Model         #  
#==============================================#
# 函数准备
rm(list = ls()) 
source('GlambdaChen.R')
generate_one_hot_matrix <- function(X, m) {
  breaks <- seq(0, 1, length.out = m + 1)
  group_indices <- findInterval(X, breaks, rightmost.closed = TRUE)
  one_hot_matrix <- matrix(0, nrow = length(X), ncol = m)
  # 快速定位需要设为 1 的位置，避免循环
  one_hot_matrix[cbind(1:length(X), group_indices)] <- 1
  return(one_hot_matrix)
}

# 设置参数
set.seed(123)  
a <- 0.95
nsim <- 2000
n <- 4000
m <- 1
beta0 <- 2
epsilon0 <- 1
epsilon <- 1
theta_P = 0
if(1>log(n)/2) an=1 else an=log(n)/2

f1 = 0 
f2 = 0
f3 = 0
T1 = 0 
T2 = 0
T3 = 0
EL = c()
AEL = c()
EEL = c()
for(i in 1:nsim){ 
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
  Li <- (Y - Y_h)^2
  L <- matrix(Li, ncol = 1)
  # print(L)
  
  # 设置分组
  S <- generate_one_hot_matrix(X, m)
  L <- matrix(Li, n, m)
  E <-  matrix(epsilon, n, m, byrow = TRUE)
  
  # 估计方程
  g = (L - E ) * S
  
  # 估计方程赋值
  z = g
  
  # 计算EL值
  t1<-lubridate::now()
  lam = lambdaChen(z)
  el = 2*sum(log(1+t(lam)%*%t(z)))
  if(el < qchisq(a,m)) f1 = f1 + 1
  t2<-lubridate::now()
  T1=T1+t2-t1
  
  # 计算AEL值
  at1<-lubridate::now()
  az=rbind(z,-an*colMeans(z))
  alam=lambdaChen(az)
  ael=2*sum( log(1+t(alam)%*%t(az)) )
  if(ael < qchisq(a,m)) f2 = f2 + 1
  at2<-lubridate::now()
  T2=T2+at2-at1
  
  # 计算EEL值
  et1<-lubridate::now()
  ez = t(z)
  zbar = rowMeans(ez)
  S0 = (ez-zbar)%*%t(ez-zbar)/(n)
  eel = n*t(zbar) %*% solve(S0) %*% zbar
  if(eel < qchisq(a,m)) f3 = f3 + 1
  et2<-lubridate::now()
  T3=T3+et2-et1
  
  EL = c(EL,el)
  AEL = c(AEL,ael)
  EEL = c(EEL,eel)
  
  # 检验lam
  # aa <- 1+t(lam)%*%t(z)
  # glam <- rowSums(t(z)/matrix(aa,m,n,byrow = TRUE))
  # cat(i, max(abs(glam)),'\n')
}

# 展示数据
cat('数据结构','\n')
data <- data.frame(X = Xi, Y = Yi, L = Li, S = S)
print(head(data))

LS = c(L) * S
cat('样本损失分组','\n')
print(head(LS))

ES = epsilon * S
cat('样本epsilon分组','\n')
print(head(ES))

cat('估计方程','\n')
print(head(g))

cat("真值 β_0 =", round(beta0, 4), "\n")
cat("估计 β_h =", round(beta_h, 4), "\n")
cat('总样本个数',n,'\n')
cat('分组样本个数',colSums(S),'\n')
cat('分组样本损失均值',colSums(LS)/colSums(S),'\n')
cat('整体样本损失均值', mean(L),'\n')
cat("epsilon0 = ", epsilon0, "\n")
cat(" epsilon =", epsilon, "\n")
cat('n  ',' m ',' EL ',' AEL',' EEL','\n')
cat(n, m, f1/nsim, f2/nsim, f3/nsim,'\n')
cat(n, m, T1, T2, T3,'\n')


# # ===================绘制QQ图====================
qtime = 100                       # 分位数个数
as = (1:qtime-0.5)/qtime
qas <- qchisq(as,m)               # 卡方分布的分位数点

# # 图一
# par(mfrow = c(1, 1))
x <- seq(0,max(EL),5)
c1 = sort(EL)[ceiling(as*nsim)]   # el的分位数点
c2 = sort(AEL)[ceiling(as*nsim)]
c3 = sort(EEL)[ceiling(as*nsim)]
# plot(x,x,xaxs = 'i', yaxs = 'i',
#      xlim =c(min(c1), max(c2)),
#      ylim =c(min(c1), max(c2)),
#      yaxt = 'n', ann = F, type = 'l')
# axis(2, las = 1)
# title(main = paste0('n = ',n,', m = ',m),
#       xlab = 'Chi-Square quantile', ylab = 'EL quantile')
# points(qchisq(as,m),c1,pch=20,cex=0.5,col='blue1')
# # points(qchisq(as,m),c2,pch=20,cex=0.5,col='aquamarine4')

# 图一:展示EL与理论分位数图形比较
par(mfrow = c(2, 1))
plot(c1)
plot(qchisq(as,m))

# 图二:展示EL/AEL/EEL-QQ图比较
par(mfrow = c(1, 3))
## EL-QQ
plot(qas,qas,xaxs = 'i', yaxs = 'i',
     yaxt = 'n', ann = F, type = 'l')
axis(2, las = 1)
title(main = paste0('n = ',n,', m = ',m),
      xlab= 'Chi-square quantile', ylab = 'EL quantile')
points(qchisq(as,m),c1,pch=20,cex=0.5,col='blue1')
points(qchisq(0.95,m),qchisq(0.95,m),pch=5,col='blue1')
## AEL-QQ
plot(qas,qas,xaxs = 'i', yaxs = 'i',
     yaxt = 'n', ann = F, type = 'l')
axis(2, las = 1)
title(main = paste0('n = ',n,', m = ',m),
      xlab= 'Chi-square quantile', ylab = 'AEL quantile')
points(qchisq(as,m),c2,pch=20,cex=0.5,col='aquamarine4')
points(qchisq(0.95,m),qchisq(0.95,m),pch=5,col='aquamarine4')
## AEL-QQ
plot(qas,qas,xaxs = 'i', yaxs = 'i',
     yaxt = 'n', ann = F, type = 'l')
axis(2, las = 1)
title(main = paste0('n = ',n,', m = ',m),
      xlab= 'Chi-square quantile', ylab = 'EEL quantile')
points(qchisq(as,m),c3,pch=20,cex=0.5,col='orange2')
points(qchisq(0.95,m),qchisq(0.95,m),pch=5,col='orange2')

# 展示数据
# data <- data.frame(X = Xi, Y = Yi, L = Li, S=S)
# print(data)

# cat("真值 β_0 =", round(beta0, 4), "\n")
# cat("估计 β_h =", round(beta_h, 4), "\n")


