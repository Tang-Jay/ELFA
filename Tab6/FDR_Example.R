#===============================================#
#              Example of FDR                   #
#===============================================#
rm(list = ls()) 
# 加载必要的包
library(ggplot2)
library(patchwork)
library(cowplot)
library(dplyr)
library(tidyr)
library(sysfonts)
library(showtextdb)
library(showtext)
# 添加中文字体
font_add("Heiti", "STHeiti Light.ttc")  # 黑体
showtext_auto()

# # 设置参数
# set.seed(123)    # 设置随机种子保证结果可重现
# m <- 1000        # 总检验次数
# pi0 <- 0.9       # 真实null假设的比例
# effect_size <- 1 # 非null的效应大小
# alpha <- 0.05    # 显著性水平
# nsim <- 100      # 模拟次数
# 
# # 极简版FDR模拟
# for(i in 1:nsim){
#   # 参数
#   m <- 100
#   pi0 <- 0.8
#   alpha <- 0.05
#   
#   # 生成一次实验数据
#   true_null <- rbinom(m, 1, pi0)
#   p_values <- ifelse(true_null == 1, 
#                      runif(m, 0, 1),    # null: 均匀分布
#                      runif(m, 0, 0.1))  # 非null: 小p值
#   
#   # BH校正
#   sorted_idx <- order(p_values)
#   sorted_p <- p_values[sorted_idx]
#   bh_thresh <- (1:m / m) * alpha
#   
#   # 找出显著结果
#   significant <- sorted_p <= bh_thresh
#   if (any(significant)) {
#     n_reject <- max(which(significant))
#     rejected <- sorted_idx[1:n_reject]
#     
#     # 计算FDR
#     false_discoveries <- sum(true_null[rejected])
#     fdr <- false_discoveries / length(rejected)
#     cat(sprintf("拒绝了 %d 个假设", length(rejected)),sprintf("FDR: %.3f\n", fdr))
#   } else {
#     cat("拒绝了 0 个假设\n")
#   }
# }

# ====================================================
# 
# ====================================================
simulate_one_experiment <- function(m, pi0, effect_size) {
  # 确定哪些是真实的null假设
  true_null <- rbinom(m, 1, pi0)
  
  # 生成检验统计量
  test_stats <- numeric(m)
  for (i in 1:m) {
    if (true_null[i] == 1) {  # 真实null：来自零分布
      test_stats[i] <- rnorm(1, 0, 1)
    } else {  # 真实非null：来自备择分布
      test_stats[i] <- rnorm(1, effect_size, 1)
    }
  }
  
  # 计算p值（双侧检验）
  p_values <- 2 * (1 - pnorm(abs(test_stats)))
  
  return(list(p_values = p_values, true_null = true_null))
}

apply_bh_correction <- function(p_values, alpha = 0.05) {
  m <- length(p_values)
  
  # 排序p值
  sorted_indices <- order(p_values)
  sorted_p <- p_values[sorted_indices]
  
  # 计算BH阈值
  ranks <- 1:m
  bh_threshold <- (ranks / m) * alpha
  
  # 找到拒绝的假设
  discoveries <- sorted_p <= bh_threshold
  if (any(discoveries)) {
    max_significant <- max(which(discoveries))
    rejected <- sorted_indices[1:max_significant]
  } else {
    rejected <- integer(0)
  }
  
  return(rejected)
}

evaluate_performance <- function(rejected, true_null) {
  if (length(rejected) == 0) {
    return(list(fdr = 0, power = 0, true_positives = 0, false_positives = 0))
  }
  
  # 真阳性：被拒绝且真实非null
  true_positives <- sum(true_null[rejected] == 0)
  
  # 假阳性：被拒绝但真实null
  false_positives <- sum(true_null[rejected] == 1)
  
  # 计算指标
  fdr <- ifelse(length(rejected) > 0, false_positives / length(rejected), 0)
  n_non_null <- sum(true_null == 0)
  power <- ifelse(n_non_null > 0, true_positives / n_non_null, 0)
  
  return(list(fdr = fdr, power = power, 
              true_positives = true_positives, 
              false_positives = false_positives))
}

run_fdr_simulation <- function(m = 1000, pi0 = 0.9, effect_size = 1, 
                               alpha = 0.05, n_sim = 2000) {
  fdrs <- numeric(n_sim)
  powers <- numeric(n_sim)
  
  for (sim in 1:n_sim) {
    # 生成数据
    result <- simulate_one_experiment(m, pi0, effect_size)
    
    # 应用FDR校正
    rejected <- apply_bh_correction(result$p_values, alpha)
    
    # 评估性能
    performance <- evaluate_performance(rejected, result$true_null)
    
    fdrs[sim] <- performance$fdr
    powers[sim] <- performance$power
  }
  
  return(list(fdrs = fdrs, powers = powers))
}

analyze_results <- function(fdrs, powers) {
  cat("=== FDR模拟结果 ===\n")
  cat(sprintf("平均FDR: %.4f\n", mean(fdrs)))
  cat(sprintf("FDR标准差: %.4f\n", sd(fdrs)))
  cat(sprintf("FDR ≤ α的比例: %.4f\n", mean(fdrs <= 0.05)))
  cat(sprintf("平均Power: %.4f\n", mean(powers)))
  
  # 创建数据框用于绘图
  results_df <- data.frame(
    FDR = fdrs,
    Power = powers
  )
  
  # FDR分布图
  p1 <- ggplot(results_df, aes(x = FDR)) +
    geom_histogram(aes(y = ..count../sum(..count..)), 
                   bins = 20, alpha = 0.7, fill = "blue", color = "black") +
    geom_vline(xintercept = 0.05, color = "red", linetype = "dashed", size = 1) +
    labs(title = "FDR分布 (假阳=错误拒绝,原假设真实被拒)", x = "FDR", y = "频率") +
    ylim(0, 1) +
    theme_minimal()
  
  # 功效分布图
  p2 <- ggplot(results_df, aes(x = Power)) +
    geom_histogram(aes(y = ..count../sum(..count..)),
                   bins = 20, alpha = 0.7, fill = "green", color = "black") +
    labs(title = "Power分布 (真阳=正确拒绝,备择假设真实被拒)", x = "Power", y = "频率") +
    theme_minimal()
  
  # 显示图形
  # 使用 patchwork 组合图形
  print(p1 / p2 ) 
  # 使用 cowplot 组合图形
  # p = plot_grid(p1, p2, nrow = 2, ncol = 1, align = "v")
  # print(p)
  
  # 返回汇总统计
  return(list(
    mean_fdr = mean(fdrs),
    sd_fdr = sd(fdrs),
    mean_power = mean(powers),
    prop_fdr_controlled = mean(fdrs <= 0.05)
  ))
}


# 运行模拟
m = 1000
pi0 = 0.9
effect_size = 3
alpha = 0.05
n_sim = 2000
sim_results <- run_fdr_simulation(m,pi0,effect_size,alpha,n_sim)
fdrs <- sim_results$fdrs
powers <- sim_results$powers
summary_stats <- analyze_results(fdrs, powers)





