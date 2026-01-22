#==============================================#
#           Bootstrap Method CP                #  
#==============================================#
# 函数准备
rm(list = ls())
generate_one_hot_matrix <- function(X, m) {
  breaks <- seq(0, 1, length.out = m + 1)
  group_indices <- findInterval(X, breaks, rightmost.closed = TRUE)
  one_hot_matrix <- matrix(0, nrow = length(X), ncol = m)
  # 快速定位需要设为 1 的位置，避免循环
  one_hot_matrix[cbind(1:length(X), group_indices)] <- 1
  return(one_hot_matrix)
}
#==============================================#
set.seed(123)
modelname <- "Model1" # 可以选择"Model1"或者"Model2"
nsim <- 2000
B <- 500
alpha <- 0.05
a <- alpha
ns <- c(400,800,1600,2000,4000)
ms <- c(1,2,5,10)

cat('Model',' 1-a ','m',' n '," CP",'\n')

for(n in ns){
  for(m in ms){
    counter <- 0
    for(i in 1:nsim){
      X <- runif(n, min = 0, max = 1)
      
      if(modelname == "Model1"){
        Y <- rnorm(n, mean = 2 * X, sd = 1)
        epsilonG <- rep(1,m)
      } else if(modelname == "Model2"){
        Y <- rnorm(n, mean = 2 * X, sd = sqrt(X))
        j <- 1:m
        epsilonG <- (2 * j - 1) / (2 * m)
      }
      
      # 训练OLS模型
      D <- data.frame(X = X, Y = Y)
      model <- lm(Y ~ X - 1, data = D)  
      D$Y_hat <- predict(model)
      D$L <- (D$Y - D$Y_hat)^2 
      D$G <- generate_one_hot_matrix(X, m)
      L <- D$L
      
      # 步骤1：预计算逻辑矩阵
      M <- (D$G == 1)
      
      # 步骤2：计算原始数据集上的统计量
      Pn_G <- colMeans(M)  # 各子总体比例
      epsilon_hat <- colSums(D$L * D$G)/colSums(M) # 各子总体平均损失
      
      # 步骤3：自助抽样过程
      t_b_vec <- numeric(B)  # 存储t(b)结果
      for (b in 1:B) {
        
        # 3a. 有放回抽样
        idx <- sample(1:n, size = n, replace = TRUE)
        D_star <- D[idx, ]
        L_star <- L[idx]
        M_star <- M[idx, ]
        
        # 3b. 计算每个子总体的项
        if( m == 1){
          num_G_star <- sum(M_star)
        } else {
          num_G_star <- colSums(M_star)
        }
        
        P_b_star <- colSums(D_star$G)/n
        epsilon_b_star <- colSums(D_star$L * D_star$G)/num_G_star
        term_vals <- Pn_G * P_b_star * (epsilon_b_star -  epsilon_hat)
        
        # 3c. 取最大值作为t(b)
        t_b_vec[b] <- max(term_vals, na.rm = TRUE)
      }
      
      # 步骤4：计算(1-alpha)分位数
      t_sorted <- sort(t_b_vec)
      k <- ceiling(B * (1 - alpha))
      t_star <- t_sorted[k]
      
      # 步骤5：计算每个子群体的lb(G)
      lb_G <- epsilon_hat - t_star / (Pn_G^2)
      
      # 步骤6：计算每个子群体的ub(G)
      ub_G <- epsilon_hat + t_star / (Pn_G^2)
      
      # 创建结果数据框
      results <- data.frame(
        Group = paste0("G", seq_len(m)),
        Pn_G = Pn_G,
        epsilon_hat = epsilon_hat,
        lb_G = lb_G,
        ub_G = ub_G
      )
      
      # 在results数据框中添加新列，判断epsilonG是否在置信区间内
      contains <- as.integer(all((epsilonG >= lb_G) & (epsilonG <= ub_G)))
      counter <- counter + contains  # 如果contains为1则加1，否则加0
      
      # 打印结果查看
      # cat('模拟第',i,'次',contains)
      
    }
    
    # 输出最终结果
    cat(modelname,1-alpha, m,n, counter/nsim,'\n')
    
    # 内循环一次保存结果
    result_single <- data.frame(alpha = alpha, m = m, n = n, CP = counter/nsim)
    write.csv(result_single, file = paste0(modelname, "-CCP-", 1-a,"-",n,"-",m,".csv"), row.names = FALSE)
  }
}

#==============================================#
# 废弃代码
# # 定义子总体 (示例：两个区间)
# G_list <- list(
#   G1 = function(row) row$X <= 0.5,
#   G2 = function(row) row$X > 0.5
# )
# m <- length(G_list)  # 子总体数量
# M <- matrix(FALSE, nrow = n, ncol = m)
# for (j in 1:m) {
#   M[, j] <- sapply(1:n, function(i) G_list[[j]](D[i, ]))
# }
# lb_G <- numeric(length(G_list))
# for (j in seq_along(G_list)){
#   if (Pn_G[j] > 0){
#     lb_G[j] <- epsilon_hat_G[j] - t_star / (Pn_G[j]^2)
#   } else {
#     lb_G[j] <- -Inf  # 没有样本的子群体下界为负无穷
#   }
# }

