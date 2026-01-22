#===============================================#
#              EL p-value of FDR                #
#===============================================#
rm(list = ls())
library(emplik)
library(ggplot2)
library(dplyr)
# 函数准备
# 经验似然比检验函数
el_test <- function(L, epsilon0) {
  # L: 损失向量
  # epsilon0: 零假设阈值
  
  n <- length(L)
  mu_hat <- mean(L)
  
  if (mu_hat <= epsilon0) {
    # 如果估计值小于等于epsilon0，T24 = 0
    T24 <- 0
  } else {
    # 检验 H0: epsilon = epsilon0
    el_result <- el.test(L, mu = epsilon0)
    T04 <- el_result$`-2LLR`
    T24 <- T04
  }
  
  # 计算p值
  if (T24 == 0) {
    p_value <- 1
  } else {
    p_value <- 0.5 * (1 - pchisq(T24, df = 1))
  }
  
  return(list(p_value = p_value, T24 = T24, mu_hat = mu_hat))
}
# BH程序
bh_procedure <- function(p_values, alpha = 0.05) {
  m <- length(p_values)
  sorted_p <- sort(p_values)
  k <- max(which(sorted_p <= (1:m) * alpha / m), 0)
  
  if (k == 0) {
    return(rep(FALSE, m))
  } else {
    threshold <- sorted_p[k]
    return(p_values <= threshold)
  }
}
# 单次模拟实验
single_experiment <- function(n = 1000, beta0 = 1, tau, epsilon0 = 0.05) {
  # 生成数据
  X <- runif(n)
  Y <- beta0 * X + rnorm(n)
  
  # 模型参数
  beta1 <- beta0 - 2 * tau
  f_X <- beta1 * X
  
  # 计算损失
  L <- Y - f_X
  
  # 分组
  group1 <- which(X < 0.5)
  group2 <- which(X >= 0.5)
  
  # 真实性能差异
  true_epsilon1 <- 2 * tau * mean(X[group1])
  true_epsilon2 <- 2 * tau * mean(X[group2])
  true_epsilons <- c(true_epsilon1, true_epsilon2)
  
  # 零假设：epsilon_G <= epsilon0
  null_true <- c(true_epsilon1 <= epsilon0, true_epsilon2 <= epsilon0)
  
  # 经验似然检验
  p_values <- numeric(2)
  T24_stats <- numeric(2)
  mu_hats <- numeric(2)
  
  # 组1检验
  result1 <- el_test(L[group1], epsilon0)
  p_values[1] <- result1$p_value
  T24_stats[1] <- result1$T24
  mu_hats[1] <- result1$mu_hat
  
  # 组2检验
  result2 <- el_test(L[group2], epsilon0)
  p_values[2] <- result2$p_value
  T24_stats[2] <- result2$T24
  mu_hats[2] <- result2$mu_hat
  
  # BH程序
  rejections <- bh_procedure(p_values, alpha = 0.05)
  
  return(list(
    p_values = p_values,
    rejections = rejections,
    null_true = null_true,
    true_epsilons = true_epsilons,
    mu_hats = mu_hats,
    T24_stats = T24_stats
  ))
}
# 主模拟函数
monte_carlo_simulation <- function(nsim = 1000, taus = seq(0, 0.2, 0.02), 
                                   n = 1000, beta0 = 1, epsilon0 = 0.05) {
  results <- list()
  
  for (tau in taus) {
    cat("Simulating tau =", tau, "\n")
    
    fdr <- numeric(nsim)
    power <- numeric(nsim)
    rejection_rates <- matrix(0, nsim, 2)
    
    for (i in 1:nsim) {
      result <- single_experiment(n = n, beta0 = beta0, tau = tau, epsilon0 = epsilon0)
      
      # 计算FDR
      false_rejections <- sum(result$rejections & result$null_true)
      total_rejections <- sum(result$rejections)
      
      if (total_rejections > 0) {
        fdr[i] <- false_rejections / total_rejections
      } else {
        fdr[i] <- 0
      }
      
      # 计算power (只在备择假设为真时)
      alternative_true <- !result$null_true
      if (any(alternative_true)) {
        correct_rejections <- sum(result$rejections & alternative_true)
        power[i] <- correct_rejections / sum(alternative_true)
      } else {
        power[i] <- 0
      }
      
      rejection_rates[i, ] <- result$rejections
    }
    
    # 真实性能差异
    true_epsilon1 <- 2 * tau * 0.25  # E[X|X<0.5] = 0.25
    true_epsilon2 <- 2 * tau * 0.75  # E[X|X>=0.5] = 0.75
    
    results[[as.character(tau)]] <- list(
      tau = tau,
      true_epsilons = c(true_epsilon1, true_epsilon2),
      fdr = mean(fdr),
      fdr_sd = sd(fdr),
      power = mean(power),
      power_sd = sd(power),
      rejection_rate_group1 = mean(rejection_rates[, 1]),
      rejection_rate_group2 = mean(rejection_rates[, 2])
    )
  }
  
  return(results)
}
# 拒绝率可视化函数
plot_rejection_rates <- function(results_df) {
  # 创建数据框用于绘图
  plot_df <- data.frame(
    tau = rep(results_df$tau, 2),
    group = rep(c("Group 1", "Group 2"), each = nrow(results_df)),
    rejection_rate = c(results_df$rejection_rate_group1, results_df$rejection_rate_group2),
    true_epsilon = c(results_df$true_epsilon1, results_df$true_epsilon2)
  )
  
  # 添加真实状态列（TRUE表示备择假设为真）
  plot_df$truth_status <- plot_df$true_epsilon > 0.05

  # 创建图形
  p <- ggplot(plot_df, aes(x = tau)) +
  # 拒绝率线条
  geom_line(aes(y = rejection_rate, color = group), size = 1) +
  geom_point(aes(y = rejection_rate, color = group), size = 2) +
  
  # 真实状态 - 使用不同的几何对象
  geom_point(aes(y = as.numeric(truth_status), shape = group, 
                 alpha = truth_status), 
             size = 3, color = "black") +
  
  labs(x = "tau", y = "Rejection Rate", 
       title = "Rejection Rates for Two Groups",
       subtitle = "Black points indicate when alternative hypothesis is true (y=1)") +
      scale_color_brewer(palette = "Set1", name = "Group") +
      scale_shape_manual(values = c(1, 2), name = "Truth Status") +
      scale_alpha_manual(values = c(0.3, 0.8), guide = "none") +
      ylim(0, 1) +
      theme_minimal() 
  
  return(p)
}

#===============================================#
# 运行模拟
set.seed(123)
nsim = 2000
taus = seq(-0.2, 0.6, 0.05)
results <- monte_carlo_simulation(nsim, taus)

# 结果整理
results_df <- do.call(rbind, lapply(results, function(x) {
  data.frame(
    tau = x$tau,
    true_epsilon1 = x$true_epsilons[1],
    true_epsilon2 = x$true_epsilons[2],
    fdr = x$fdr,
    power = x$power,
    rejection_rate_group1 = x$rejection_rate_group1,
    rejection_rate_group2 = x$rejection_rate_group2
  )
}))


# 可视化结果
p1 <-ggplot(results_df, aes(x = tau)) +
  geom_line(aes(y = fdr, color = "FDR"), size = 1) +
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "red") +
  geom_line(aes(y = power, color = "Power"), size = 1) +
  labs(x = "tau", y = "Rate", 
       title = "ELBH Procedure: FDR Control and Power") +
  scale_color_manual(values = c("FDR" = "blue", "Power" = "green")) +
  theme_minimal()
print(p1)

p2 <- plot_rejection_rates(results_df)
print(p2)

# 输出关键结果
cat("ELBH Procedure FDR Control Results:\n")
cat("===================================\n")
print(results_df[, c("tau", "true_epsilon1", "true_epsilon2", "fdr", "power")])

# 检查FDR控制
fdr_controlled <- all(results_df$fdr <= 0.05)  # 允许2%的波动则 0.05 + 0.02
cat("\nFDR Control Check:", ifelse(fdr_controlled, "PASS", "FAIL"), "\n")



