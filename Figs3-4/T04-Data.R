#==============================================#
#                Model3 T04 Data               #  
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
#==============================================#
compute_PowerT04 <- function(n, nsim = 2000, taus = seq(-0.5, 0.5, 0.05)) {
  m <- 1
  epsilon0 <- 0.05
  a <- 0.05
  cut1=qchisq(1-a,1)
  cut2=qchisq(1-2*a,1)
  theta_P = 0
  beta0 <- 2
  
  # 计算临界值
  cut1 <- qchisq(1 - a, 1)
  
  # 初始化结果向量
  l <- length(taus)
  PowerT04 <- rep(0, l)
  
  j <- 0
  for(tau in taus){
    j <- j + 1
    # E(L|G) = E(Y - Y_hat) = (beta0-beta_1)EX = 0.5(beta0-beta_1) = tau
    beta1 <- beta0 - 2*tau
    epsilon_star <- tau
    epsilon04 <- epsilon0 + n^(-1/2)*tau # (not = epsilon0)

    f1 <- 0 
    f04 <- 0
    CP <- c()
    
    for(i in 1:nsim){ 
      # 计算预测模型下的损失
      Xi <- runif(n, min = 0, max = 1)           
      Yi <- rnorm(n, mean = beta0 * Xi, sd = 1)
      X <- matrix(Xi, ncol = 1)  # 转换为 n×1 矩阵
      Y <- matrix(Yi, ncol = 1)  # 转换为 n×1 矩阵
      Y_h <- beta1 * X
      Li <- Y - Y_h 
      L <- matrix(Li, ncol = 1)
      
      # 设置分组
      S <- generate_one_hot_matrix(X, m)
      L <- matrix(Li, n, m)
      Es <-  matrix(epsilon_star, n, m, byrow = TRUE)
      E0 <-  matrix(epsilon0, n, m, byrow = TRUE)
      E04 <-  matrix(epsilon04, n, m, byrow = TRUE)

      # Null - I error
      z <- (L - Es ) * S
      lam <- lambdaChen(z)
      el <- 2*sum(log(1+t(lam)%*%t(z)))
      if(el > cut1) f1 <- f1 + 1
      CP <- c(CP, el)
      
      # Alter - Power值 
      # T04
      z <- (L - E04 ) * S
      lam <- lambdaChen(z)
      T04 <- 2*sum(log(1+t(lam)%*%t(z)))
      if(T04 > cut1){f04 <- f04 + 1}
    }
    
    # 保存内循环结果
    PowerT04[j] <- f04/nsim
  }
  # write.csv(PowerT04, file = paste0("PowerT04-",n,".csv"))
  
  return(PowerT04)
}

#==============================================#
# 微调参数
set.seed(123)  
nsim <- 50
taus <- seq(-0.5, 0.5, 0.05)
ns <- c(500)
for(n in ns){
  PowerT04 <- compute_PowerT04(n = n,nsim,taus)
}

# print(PowerT04)
# plot(taus,PowerT04)

# 三线合一绘图
## 画布设置
par(oma=c(1,1,0.5,0.5),mar=c(2,3,1.5,1))
plot(taus,PowerT04,xaxs ="i", yaxs ="i",type="l",xaxt="n",yaxt="n",
     ylim=c(0,1),xlab="", ylab ="",col='white')  #i代表恰好刻度，n代表隐藏刻度与数值
axis(1,seq(-0.5,0.5,0.1),mgp=c(4,0,0),tcl=0.5,font=2,lwd=2,las=1) #mgp第2值刻度值与坐标轴的距离,las坐标刻度水平
axis(2,seq(0,1,0.1),mgp=c(4,0.2,0),tcl=0.5,font=2,lwd=2,las=1) #tcl取正值表示刻度向内
axis(3,seq(-0.5,0.5,0.1),tck=0.01,labels=F,tcl=0.5,lwd=2)
axis(4,seq(0,1,0.1),labels=F,tcl=0.5,lwd=2)
title(main = paste0('Model3'," T04"))
title(xlab=expression(epsilon),line=1,col.lab = 1, font.lab =2, cex.lab = 1)
title(ylab ="power",line=2,col.lab = 1, font.lab =2, cex.lab = 1)
abline(h=0.05,lwd=1.5,col="blue")
# axis(1,labels="N(0,1)",at=0) # 最下面标注分布
# legend("topright",inset=.02,cex=0.7,c("AT14","T14",'T04'),
#        lty=c(5,1,2), pch=c(1,NA,NA), col=c("red","black",'green'))
legend("topright",inset=.02,cex=0.7,c(paste0("n = ", n)),
       lty=c(1), pch=c(NA), col=c("gray"))
## 描绘线条
lines(taus,PowerT04,col="gray",lty=1,lwd=2.5) 



