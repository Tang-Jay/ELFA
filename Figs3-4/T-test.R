#==============================================#
#           统一的T检验函数                    #
# TtestType: 't04', 't14', 't24', 't34'       #
#==============================================#
t_test_unified <- function(sample_data, 
                           TtestType, 
                           mu0 = 0,      # 用于 t04, t14, t24
                           mu1 = NULL,   # 用于 t34（区间下界）
                           mu2 = NULL,   # 用于 t34（区间上界）
                           alpha = 0.05){
  
  TtestType <- tolower(TtestType)
  
  # t34: 区间假设检验 H0: μ₁ ≤ μ ≤ μ₂ vs H1: μ > μ₂ 或 μ < μ₁
  if(TtestType == 't34'){
    if(is.null(mu1) || is.null(mu2)) stop("t34 检验需要提供 mu1 和 mu2 参数")
    if(mu1 >= mu2) stop("mu1 必须小于 mu2")
    
    # 使用 Bonferroni 校正（每个检验用 α/2）
    test_upper <- t.test(sample_data, mu = mu2, alternative = "greater", conf.level = 1 - alpha/2)
    test_lower <- t.test(sample_data, mu = mu1, alternative = "less", conf.level = 1 - alpha/2)
    reject_H0 <- (test_upper$p.value < alpha/2) || (test_lower$p.value < alpha/2)
    
    return(list(
      reject = reject_H0,
      p_upper = test_upper$p.value,
      p_lower = test_lower$p.value,
      test_upper = test_upper,
      test_lower = test_lower,
      test_type = paste0("区间检验 H0: μ₁ ≤ μ ≤ μ₂ vs H1: μ < μ₁ 或 μ > μ₂ (μ₁=", mu1, ", μ₂=", mu2, ")")
    ))
  }
  
  # t04, t14, t24: 单点假设检验（使用配置表统一处理）
  test_config <- list(
    't04' = list(alt = "two.sided", desc = "双侧检验 H0: μ = μ₀ vs H1: μ ≠ μ₀"),
    't14' = list(alt = "less", desc = "单侧检验 H0: μ ≥ μ₀ vs H1: μ < μ₀"),
    't24' = list(alt = "greater", desc = "单侧检验 H0: μ ≤ μ₀ vs H1: μ > μ₀")
  )
  
  if(!TtestType %in% names(test_config)) stop("TtestType 必须是 't04', 't14', 't24' 或 't34'")
  
  config <- test_config[[TtestType]]
  t_test_result <- t.test(sample_data, mu = mu0, alternative = config$alt, conf.level = 1 - alpha)
  
  return(list(
    reject = t_test_result$p.value < alpha,
    p_value = t_test_result$p.value,
    test_result = t_test_result,
    test_type = config$desc
  ))
}

#==============================================#
#           Power 计算函数                     #
# 根据给定参数生成样本并计算不同检验的 power  #
#==============================================#
calculate_power <- function(beta0 = 2, 
                           epsilon0 = 0.05, 
                           alpha = 0.05,
                           n = 50,
                           nsim = 1000,
                           errorType = "error1",
                           tau_l = -0.5,
                           tau_u = 0.5,
                           tau_step = 0.05){
  
  # 参数设置
  tau_range <- seq(tau_l, tau_u, by = tau_step)
  l <- length(tau_range)
  
  # 初始化power向量
  Powert04 <- numeric(l)
  Powert14 <- numeric(l)
  Powert24 <- numeric(l)
  Powert34 <- numeric(l)
  
  cat("开始计算 power...\n")
  cat("参数: n =", n, ", nsim =", nsim, ", errorType =", errorType, "\n\n")
  
  # 对每个tau值计算power
  for(j in 1:l){
    tau <- tau_range[j]
    
    # E(L|G) = E(Y - Y_hat) = (beta0-beta1)EX = 0.5(beta0-beta1) = tau
    # 因此: beta1 = beta0 - 2*tau
    beta1 <- beta0 - 2*tau
    epsilon_star <- tau
    
    # 初始化计数器
    t04_count <- 0
    t14_count <- 0
    t24_count <- 0
    t34_count <- 0
    
    # 进行 nsim 次模拟
    for(i in 1:nsim){
      # 生成样本
      Xi <- runif(n, min = 0, max = 1)
      
      # 根据 errorType 选择误差分布
      if(errorType == "error1"){
        v <- rnorm(n, mean = 0, sd = 1)  # N(0, 1)
      } else if(errorType == "error2"){
        v <- rexp(n, rate = 1) - 1  # Exp(1) - 1
      } else {
        v <- runif(n, min = -1, max = 1 + tau)  # U(-1, 1+tau)
      }
      
      # 生成 Y 和预测值 Y_h
      Yi <- beta0 * Xi + v
      Y_h <- beta1 * Xi
      
      # 计算损失 Li = Y - Y_h
      Li <- Yi - Y_h
      
      # T04: 双侧检验 H0: μ = epsilon0
      result_t04 <- t_test_unified(Li, TtestType = 't04', mu0 = epsilon0, alpha = alpha)
      if(result_t04$reject) t04_count <- t04_count + 1
      
      # T14: H0: μ ≥ epsilon0 vs H1: μ < epsilon0
      result_t14 <- t_test_unified(Li, TtestType = 't14', mu0 = epsilon0, alpha = alpha)
      if(result_t14$reject) t14_count <- t14_count + 1
      
      # T24: H0: μ ≤ epsilon0 vs H1: μ > epsilon0
      result_t24 <- t_test_unified(Li, TtestType = 't24', mu0 = epsilon0, alpha = alpha)
      if(result_t24$reject) t24_count <- t24_count + 1
      
      # T34: 区间检验 H0: -epsilon0 ≤ μ ≤ epsilon0
      result_t34 <- t_test_unified(Li, TtestType = 't34', mu1 = -epsilon0, mu2 = epsilon0, alpha = alpha)
      if(result_t34$reject) t34_count <- t34_count + 1
    }
    
    # 计算power（拒绝H0的比例）
    Powert04[j] <- t04_count / nsim
    Powert14[j] <- t14_count / nsim
    Powert24[j] <- t24_count / nsim
    Powert34[j] <- t34_count / nsim
    
    # 显示进度
    if(j %% 5 == 0 || j == l){
      cat(sprintf("tau = %.2f: PowerT04 = %.4f, PowerT14 = %.4f, PowerT24 = %.4f, PowerT34 = %.4f\n",
                  tau, Powert04[j], Powert14[j], Powert24[j], Powert34[j]))
    }
  }
  
  return(list(
    taus = tau_range,
    Powert04 = Powert04,
    Powert14 = Powert14,
    Powert24 = Powert24,
    Powert34 = Powert34
  ))
}

#==============================================#
#           绘制 Power 图函数                  #
#==============================================#
plot_power <- function(power_result, 
                      testTypes = c("t04", "t14", "t24", "t34"),
                      n = 50,
                      errorType = "error1",
                      save_eps = FALSE){
  
  taus <- power_result$taus
  tau_l <- min(taus)
  tau_u <- max(taus)
  
  # 选择要绘制的检验类型
  colors_list <- c("t04" = "green3", "t14" = "blue2", "t24" = "red2", "t34" = "orange2")
  lty_list <- c("t04" = 4, "t14" = 2, "t24" = 1, "t34" = 3)
  
  if(save_eps){
    setEPS()
    postscript(paste0('T-test-Power-', errorType, '-', n, '.eps'), width = 4.5, height = 4)
  }
  
  par(oma = c(0, 0, 0, 0), mar = c(2, 3.2, 2, 1))
  
  # 创建空白图
  plot(taus, taus, 
       type = "l", 
       lwd = 2,
       xaxs = "i", 
       yaxs = "i",
       ylim = c(0, 1),
       xlab = "", 
       ylab = "",
       col = "white",
       xaxt = "n",
       yaxt = "n")
  
  # 设置坐标轴
  axis(1, seq(tau_l, tau_u, 0.1), mgp = c(4, 0, 0), tcl = 0.5, font = 2, lwd = 2, las = 1)
  axis(2, seq(0, 1, 0.1), mgp = c(4, 0.2, 0), tcl = 0.5, font = 2, lwd = 2, las = 1)
  axis(3, seq(tau_l, tau_u, 0.1), tck = 0.01, labels = F, tcl = 0, lwd = 2)
  axis(4, seq(0, 1, 0.1), labels = F, tcl = 0, lwd = 2)
  
  # 添加标题和标签
  title(main = paste0("T-test Power (n = ", n, ")"), cex.main = 1.7)
  title(xlab = "true disparity (tau)", line = 1, col.lab = 1, font.lab = 2, cex.lab = 1)
  title(ylab = "power", line = 2, col.lab = 1, font.lab = 2, cex.lab = 1)
  
  # 添加参考线
  abline(h = 0.05, lwd = 1.5, col = "gray", lty = 2)
  abline(v = 0, lwd = 1.5, col = "gray", lty = 2)
  
  # 绘制power曲线
  power_vars <- c("t04" = "Powert04", "t14" = "Powert14", "t24" = "Powert24", "t34" = "Powert34")
  for(testType in testTypes){
    var_name <- power_vars[testType]
    if(!is.na(var_name) && var_name %in% names(power_result)){
      lines(taus, power_result[[var_name]], 
            col = colors_list[testType], 
            lty = lty_list[testType], 
            lwd = 2)
    }
  }
  
  # 添加图例
  legend_labels <- paste0("T", substr(testTypes, 2, 3))
  legend(x = tau_l + 0.05, y = 0.3, inset = 0.02, cex = 0.8, 
         legend = legend_labels,
         lty = lty_list[testTypes], 
         pch = rep(NA, length(testTypes)), 
         col = colors_list[testTypes])
  
  if(save_eps) dev.off()
}

#==============================================#
#           使用示例                           #
#==============================================#
# 参数设置
beta0 <- 2
epsilon0 <- 0.05
alpha <- 0.05
n <- 100
nsim <- 1000  # 模拟次数（可调整，建议先用较小值测试）
errorType <- "error1"  # "error1": N(0,1), "error2": Exp(1)-1, 其他: U(-1,1+tau)
tau_l <- -0.5
tau_u <- 0.5
tau_step <- 0.05

# 计算power
power_result <- calculate_power(
  beta0 = beta0,
  epsilon0 = epsilon0,
  alpha = alpha,
  n = n,
  nsim = nsim,
  errorType = errorType,
  tau_l = tau_l,
  tau_u = tau_u,
  tau_step = tau_step
)

# 绘制power图
plot_power(power_result,
           testTypes = c("t04", "t14", "t24", "t34"),
           n = n,
           errorType = errorType,
           save_eps = FALSE)

# # 保存power数据到CSV（可选）
# write.csv(power_result$Powert04, file = paste0("PowerT04-", errorType, "-", n, ".csv"), row.names = FALSE)
# write.csv(power_result$Powert14, file = paste0("PowerT14-", errorType, "-", n, ".csv"), row.names = FALSE)
# write.csv(power_result$Powert24, file = paste0("PowerT24-", errorType, "-", n, ".csv"), row.names = FALSE)
# write.csv(power_result$Powert34, file = paste0("PowerT34-", errorType, "-", n, ".csv"), row.names = FALSE)
