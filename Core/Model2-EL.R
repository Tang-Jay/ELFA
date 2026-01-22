#==============================================#
#         Heteroskedastic Linear Model         #  
#==============================================#
# 函数准备
rm(list = ls()) 
source('GlambdaChen.R')
generate_one_hot_matrix <- function(X, m) {
  breaks <- seq(0, 1, length.out = m + 1)
  group_indices <- findInterval(X, breaks, rightmost.closed = TRUE)
  one_hot_matrix <- matrix(0, nrow = length(X), ncol = m)
  # 快速定位矩阵需要设为 1 的位置，避免循环
  one_hot_matrix[cbind(1:length(X), group_indices)] <- 1
  return(one_hot_matrix)
}

# 设置参数
set.seed(123)
a <- 0.95
nsim <- 2000
n <- 1000
m <- 2
beta0 <- 2
theta_P = 0
j <- 1:m
epsilon0 <- (2 * j - 1) / (2 * m)
# epsilon <- 0.50005
epsilon <- epsilon0
if(1>log(n)/2) an=1 else an=log(n)/2

f1 = 0 
f2 = 0
EL = c()
AEL = c()
for(i in 1:nsim){ 
  # 估计参数beta
  Xi <- runif(n, min = 0, max = 1)           
  Yi <- rnorm(n, mean = beta0 * Xi, sd = sqrt(Xi))
  X <- matrix(Xi, ncol = 1)  # 转换为 n×1 矩阵
  Y <- matrix(Yi, ncol = 1)  # 转换为 n×1 矩阵
  # # GLS
  # sum_Y <- sum(Yi)
  # sum_X <- sum(Xi)
  # beta_h <- sum_Y / sum_X
  # OLS
  XtX <- t(X) %*% X          # X转置X
  XtX_inv <- solve(XtX)      # (X转置X)的逆
  XtY <- t(X) %*% Yi         # X转置Y
  beta_h <- XtX_inv %*% XtY
  beta_h <- as.numeric(beta_h)  # 将矩阵转换为标量
  
  # 计算Loss
  Y_h <- beta_h * X
  Y_0 <- beta0 * X
  Li <- (Y - Y_0)^2
  
  # 设置分组
  S <- generate_one_hot_matrix(X, m)
  L <- matrix(Li, n, m)
  E <-  matrix(epsilon, n, m, byrow = TRUE)
  
  # 估计方程
  g = (L - E ) * S
  
  # 估计方程赋值
  z = g
  
  # 计算EL值
  lam = lambdaChen(z)
  el = 2*sum(log(1+t(lam)%*%t(z)))
  if(el < qchisq(a,m)) f1 = f1 + 1

  # 计算AEL值
  az=rbind(z,-an*colMeans(z))
  alam=lambdaChen(az)
  ael=2*sum( log(1+t(alam)%*%t(az)) )
  if(ael < qchisq(a,m)) f2 = f2 + 1
  
   EL = c( EL, el)
  AEL = c(AEL,ael)
  # cat(i,el,ael,'\n')
  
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
cat("epsilon0 =", epsilon0, "\n")
cat(" epsilon =", epsilon, "\n")
cat('n  ',' m ',' EL ',' AEL','\n')
cat(n, m, f1/nsim, f2/nsim,'\n')

# # ===================绘制QQ图====================
qtime = 200                       # 分位数个数
as = (1:qtime-0.5)/qtime
qas <- qchisq(as,m)               # 卡方分布的分位数点
x <- seq(0,max(EL)+10,5)
c1 = sort(EL)[ceiling(as*nsim)]  
c2 = sort(AEL)[ceiling(as*nsim)]
# 图一
par(mfrow = c(2, 1))
plot(c1)
plot(qchisq(as,m))
# 图二
par(mfrow = c(1, 1))
plot(x,x,xaxs = 'i', yaxs = 'i',
     xlim =c(0, max(c1)),
     ylim =c(0, max(c1)),
     yaxt = 'n', ann = F, type = 'l')
axis(2, las = 1)
title(main = paste0('n = ',n,', m = ',m),
      xlab = 'Chi-Square quantile', ylab = 'EL quantile')
points(qchisq(as,m),c1,pch=20,cex=0.5,col='blue1')
# points(qchisq(as,m),c2,pch=20,cex=0.5,col='aquamarine4')

# 图二
# par(mfrow = c(1, 2))
# plot(qas,qas,xaxs = 'i', yaxs = 'i',
#      yaxt = 'n', ann = F, type = 'l')
# axis(2, las = 1)
# title(main = paste0('n = ',n,', m = ',m),
#       xlab= 'Chi-square quantile', ylab = 'EL quantile')
# points(qchisq(as,m),c1,pch=20,cex=0.5,col='blue1')
# points(qchisq(0.95,m),qchisq(0.95,m),pch=5,col='blue1')
# 
# plot(qas,qas,xaxs = 'i', yaxs = 'i',
#      yaxt = 'n', ann = F, type = 'l')
# axis(2, las = 1)
# title(main = paste0('n = ',n,', m = ',m),
#       xlab= 'Chi-square quantile', ylab = 'AEL quantile')
# points(qchisq(as,m),c2,pch=20,cex=0.5,col='aquamarine4')
# points(qchisq(0.95,m),qchisq(0.95,m),pch=5,col='aquamarine4')




