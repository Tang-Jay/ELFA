#===============================================#
#              EL p-value of FDR                #
#===============================================#
rm(list = ls())
library(emplik)
library(ggplot2)
library(dplyr)
library(tidyr)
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
# 计算组内X的期望值
compute_group_expectation <- function(j, m) {
  # 对于均匀分布Unif(0,1)，组 [(j-1)/m, j/m) 内X的期望
  lower <- (j-1)/m
  upper <- j/m
  return((lower + upper) / 2)
}
# 单次模拟实验
single_experiment <- function(n = 1000, beta0 = 1, tau, epsilon0 = 0.05, m = 2) {
  # 生成数据
  X <- runif(n)
  Y <- beta0 * X + rnorm(n)
  
  # 模型参数
  beta1 <- beta0 - 2 * tau
  Y_hat <- beta1 * X
  
  # 计算损失
  L <- Y - Y_hat
  
  # 分组
  groups <- cut(X, breaks = seq(0, 1, length.out = m + 1), include.lowest = TRUE, right = FALSE)
  group_indices <- split(1:n, groups)
  
  # 真实性能差异
  true_epsilons <- numeric(m)
  null_true <- logical(m)
  p_values <- numeric(m)
  T24_stats <- numeric(m)
  mu_hats <- numeric(m)
  
  # 对每个组进行检验
  for (j in 1:m) {
    group_data <- L[group_indices[[j]]]
    
    # 真实性能差异
    E_X_group <- compute_group_expectation(j, m)
    true_epsilons[j] <- 2 * tau * E_X_group
    null_true[j] <- true_epsilons[j] <= epsilon0
    
    # 经验似然检验
    result <- el_test(group_data, epsilon0)
    p_values[j] <- result$p_value
    T24_stats[j] <- result$T24
    mu_hats[j] <- result$mu_hat
  }
  
  # BH程序
  rejections <- bh_procedure(p_values, alpha = 0.05)
  
  return(list(
    p_values = p_values,
    rejections = rejections,
    null_true = null_true,
    true_epsilons = true_epsilons,
    mu_hats = mu_hats,
    T24_stats = T24_stats,
    group_sizes = sapply(group_indices, length)
  ))
}
# 主模拟函数
monte_carlo_simulation <- function(nsim = 1000, tau_values = seq(0, 0.2, 0.02), 
                                   n = 1000, beta0 = 2, epsilon0 = 0.05, m = 2) {
  results <- list()
  
  for (tau in tau_values) {
    cat("Simulating tau =", tau, "with m =", m, "groups\n")
    
    fdr <- numeric(nsim)
    power <- numeric(nsim)
    rejection_rates <- matrix(0, nsim, m)
    
    for (i in 1:nsim) {
      result <- single_experiment(n = n, beta0 = beta0, tau = tau, 
                                  epsilon0 = epsilon0, m = m)
      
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
    
    # 计算每个组的真实性能差异
    true_epsilons <- sapply(1:m, function(j) {
      2 * tau * compute_group_expectation(j, m)
    })
    
    results[[as.character(tau)]] <- list(
      tau = tau,
      m = m,
      true_epsilons = true_epsilons,
      fdr = mean(fdr),
      fdr_sd = sd(fdr),
      power = mean(power),
      power_sd = sd(power),
      rejection_rates = colMeans(rejection_rates)
    )
  }
  
  return(results)
}
# 运行不同分组数的模拟
run_multiple_m_simulation <- function(m_values = c(2, 4, 8), nsim = 500, 
                                      tau_values = seq(0, 0.2, 0.02)) {
  all_results <- list()
  
  for (m in m_values) {
    cat("\n=== Running simulation with m =", m, "groups ===\n")
    sim_results <- monte_carlo_simulation(nsim = nsim, 
                                          tau_values = tau_values,
                                          m = m)
    all_results[[as.character(m)]] <- sim_results
  }
  
  return(all_results)
}

#===============================================#
# 开始模拟
set.seed(123)
all_results <- run_multiple_m_simulation(m_values = c(2, 4, 8), 
                                         nsim = 500,
                                         tau_values = seq(0, 0.2, 0.02))
# 输出结果
cat("ELBH Procedure FDR Control Results by Number of Groups:\n")
cat("=====================================================\n")
for (m in names(all_results)) {
  cat("\n--- Results for m =", m, "groups ---\n")
  m_results <- all_results[[m]]
  
  # 创建当前m的结果数据框
  m_df <- do.call(rbind, lapply(m_results, function(x) {
    data.frame(
      tau = x$tau,
      fdr = x$fdr,
      power = x$power
    )
  }))
  
  print(m_df)
  
  # 检查FDR控制
  fdr_controlled <- all(m_df$fdr <= alpha)  # 若允许3%的波则m_df$fdr <= alpha + 0.03
  cat("FDR Control Check for m =", m, ":", ifelse(fdr_controlled, "PASS", "FAIL"), "\n")
}

# 整理绘图
plot_data <- data.frame()
for (m in names(all_results)) {
  m_results <- all_results[[m]]
  
  for (tau_result in m_results) {
    # cat('================================\n')
    # print(tau_result)
    tau_df <- data.frame(
      m = as.numeric(m),
      tau = tau_result$tau,
      fdr = tau_result$fdr,
      power = tau_result$power
    )
    plot_data <- rbind(plot_data, tau_df)
  }
}
# 可视化结果 - FDR控制
p1 <- ggplot(plot_data, aes(x = tau, y = fdr, color = factor(m), group = factor(m))) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  geom_hline(yintercept = 0.05, linetype = "dashed", color = "red") +
  labs(x = "tau", y = "FDR", 
       title = "ELBH Procedure",
       subtitle = "Dashed red line shows target FDR level 0.05",
       color = "m") +
  theme_minimal() +
  scale_color_brewer(palette = "Set1")

# 可视化结果 - 检验功效
p2 <- ggplot(plot_data, aes(x = tau, y = power, color = factor(m), group = factor(m))) +
  geom_line(size = 1) +
  geom_point(size = 2) +
  labs(x = "tau", y = "Power", 
       color = "m") +
  theme_minimal() +
  scale_color_brewer(palette = "Set1")

library(patchwork)
print(p1 / p2)

# 拒绝率可视化函数
plot_rejection_rates <- function(all_results, m_value = 2) {
  # 从所有结果中提取指定m值的结果
  m_results <- all_results[[as.character(m_value)]]
  
  # 创建数据框
  plot_df <- data.frame()
  
  for (tau_result in m_results) {
    # 计算每个组的真实状态（TRUE表示备择假设为真）
    truth_status <- tau_result$true_epsilons > 0.05
    
    # 为每个组创建数据
    for (j in 1:m_value) {
      group_df <- data.frame(
        tau = tau_result$tau,
        group = paste0("Group ", j),
        rejection_rate = tau_result$rejection_rates[j],
        truth_status = truth_status[j],
        true_epsilon = tau_result$true_epsilons[j]
      )
      plot_df <- rbind(plot_df, group_df)
    }
  }
  
  # 创建图形
  p <- ggplot(plot_df, aes(x = tau)) +
    # 拒绝率线条
    geom_line(aes(y = rejection_rate, color = group), size = 1) +
    geom_point(aes(y = rejection_rate, color = group), size = 2) +
    
    # 真实状态 - 使用不同的几何对象和y轴
    geom_point(aes(y = as.numeric(truth_status), shape = group, 
                   alpha = truth_status), 
               size = 3, color = "black") +
    
    labs(x = "tau", y = "Rejection Rate", 
         title = paste("Rejection Rates for m =", m_value, "Groups"),
         subtitle = "Black points indicate when alternative hypothesis is true (y=1)") +
    scale_color_brewer(palette = "Set1", name = "Group") +
    scale_shape_manual(values = 1:m_value, name = "Truth Status") +
    scale_alpha_manual(values = c(0.3, 0.8), guide = "none") +
    ylim(0, 1) +
    theme_minimal()
  
  return(p)
}

# 为不同的m值创建图形
for (m in names(all_results)) {
  p <- plot_rejection_rates(all_results, as.numeric(m))
  print(p)
}



