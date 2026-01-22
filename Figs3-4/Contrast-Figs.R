#==============================================#
#           Compare EL and T-test Power        #  
#==============================================#

# 读取函数
read_power_from_csv <- function(n = 100,
                                errorType,
                                testTypes = c("T04", "T14", "T24", "T34")){
  
  # 初始化数据结构
  taus <- NULL
  EL_list <- list()
  Ttest_list <- list()
  
  # 循环读取每个检验类型的CSV文件
  for(testType in testTypes){
    filename <- file.path("data", paste0("PowerCompare-", testType, "-", errorType, "-", n, ".csv"))
    # filename <- paste0("PowerCompare-", testType, "-", errorType, "-", n, ".csv")
    
    if(file.exists(filename)){
      # 读取CSV数据（移除row.names参数，read.csv不接受FALSE值）
      power_data <- read.csv(file = filename)
      
      # 提取数据：tau = 第1列, EL = 第2列, Ttest = 第3列
      if(is.null(taus)){
        taus <- power_data[, 1]  # tau列
      }
      
      EL_list[[testType]] <- power_data[, 2]    # EL列
      Ttest_list[[testType]] <- power_data[, 3]  # Ttest列
      
      cat("已读取:", filename, "\n")
    } else {
      warning(paste("文件不存在:", filename))
      EL_list[[testType]] <- NULL
      Ttest_list[[testType]] <- NULL
    }
  }
  
  # 返回与calculate_power_EL_Ttest相同的格式
  return(list(
    taus = taus,
    EL = EL_list,
    Ttest = Ttest_list
  ))
}

# 绘图
plot_compare_EL_Ttest <- function(n = 500,
                                  errorType = "error1",
                                  testTypes = c("T04", "T14", "T24", "T34"),
                                  save_eps = FALSE){
  # 调取函数读取指定n的数据
  power_result <- read_power_from_csv(
    n = n,
    errorType = errorType,
    testTypes = testTypes
  )
  
  taus <- power_result$taus
  tau_l <- min(taus)
  tau_u <- max(taus)
  
  # 对每个检验类型分别绘图
  for(testType in testTypes){
    if(save_eps){
      setEPS()
      postscript(paste0('Compare-Sigle-', testType, '-', errorType, '-n', n, '.eps'), 
                 width = 4.5, height = 4)
    }
    
    par(oma = c(0, 0, 0, 0), mar = c(2, 3.2, 2, 1))
    
    # 创建空白图
    plot(taus, taus,
         type = "l",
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
    
    # 添加标题和标签（根据testType显示对应的假设）
    hypothesis_map <- list(
      "T04" = "H0  VS  H04",
      "T14" = "H1  VS  H14",
      "T24" = "H2  VS  H24",
      "T34" = "H3  VS  H34"
    )
    hypothesis_text <- if(testType %in% names(hypothesis_map)) hypothesis_map[[testType]] else paste0("H? VS H", testType)
    title(main = paste0('Model3 Power ', hypothesis_text, " n =", n), cex.main = 1.7)
    title(xlab = "true disparity", line = 1, col.lab = 1, font.lab = 2, cex.lab = 1)
    title(ylab = "power", line = 2, col.lab = 1, font.lab = 2, cex.lab = 1)
    
    # 添加参考线
    abline(h = 0.05, lwd = 1.5, col = "gray", lty = 2)
    abline(v = 0, lwd = 1.5, col = "gray", lty = 2)
    
    # 绘制power曲线
    if(testType %in% names(power_result$EL) && testType %in% names(power_result$Ttest)){
      # EL方法（实线）
      lines(taus, power_result$EL[[testType]], col = "blue2", lty = 1, lwd = 2)
      # T-test方法（虚线）
      lines(taus, power_result$Ttest[[testType]], col = "red2", lty = 2, lwd = 2)
      
      # 添加图例：显示EL(n=XX)
      legend(x = tau_l + 0.05, y = 0.3, inset = 0.02, cex = 0.8,
             legend = c("EL", "T-test"),
             lty = c(1, 2),
             col = c("blue2", "red2"),
             lwd = 2)
    }
    
    if(save_eps) dev.off()
  }
}

#==============================================#
#           多样本量对比绘图函数               #
#==============================================#
plot_multi_n_compare <- function(ns = c(50, 100),
                                 errorType,
                                 testTypes = c("T04", "T14", "T24", "T34"),
                                 save_eps = FALSE){
  
  # 调取函数读取所有样本量的数据
  power_results <- list()
  for(n in ns){
    power_results[[as.character(n)]] <- read_power_from_csv(
      n = n,
      errorType = errorType,
      testTypes = testTypes
    )
  }
  
  # 对每个检验类型分别绘图
  for(testType in testTypes){
    if(save_eps){
      setEPS()
      postscript(paste0('Compare-Multi-', testType, '-', errorType, '.eps'), 
                 width = 5.5, height = 5)
    }
    
    # 使用第一个样本量的tau作为x轴
    taus <- power_results[[1]]$taus
    tau_l <- min(taus)
    tau_u <- max(taus)
    
    par(oma = c(0, 0, 0, 0), mar = c(2, 3.2, 2, 1))
    
    # 创建空白图
    plot(taus, taus,
         type = "l",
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
    
    # 添加标题和标签（根据testType显示对应的假设）
    hypothesis_map <- list(
      "T04" = "H0  VS  H04",
      "T14" = "H1  VS  H14",
      "T24" = "H2  VS  H24",
      "T34" = "H3  VS  H34"
    )
    hypothesis_text <- if(testType %in% names(hypothesis_map)) hypothesis_map[[testType]] else paste0("H? VS H", testType)
    title(main = hypothesis_text, cex.main = 1.7)
    title(xlab = "true disparity", line = 1, col.lab = 1, font.lab = 2, cex.lab = 1)
    title(ylab = "power", line = 2, col.lab = 1, font.lab = 2, cex.lab = 1)
    
    # 添加参考线
    abline(h = 0.05, lwd = 1.5, col = "gray", lty = 2)
    abline(v = 0, lwd = 1.5, col = "gray", lty = 2)
    
    # 绘制不同样本量的power曲线
    # 颜色配置（根据样本量动态生成）
    color_palette_el <- c("coral","red1", "red3", "red2" )
    color_palette_ttest <- c("dodgerblue", "blue1", "blue3", "blue4")
    
    # 根据样本量数量动态分配颜色
    colors_el <- setNames(color_palette_el[1:length(ns)], as.character(ns))
    colors_ttest <- setNames(color_palette_ttest[1:length(ns)], as.character(ns))
    lty_el <- setNames(rep(1, length(ns)), as.character(ns))      # EL统一实线
    lty_ttest <- setNames(rep(2, length(ns)), as.character(ns))    # T-test统一虚线
    
    # 图例标签
    legend_labels <- c()
    legend_cols <- c()
    legend_lty <- c()
    
    # 绘制EL方法（所有样本量）
    for(n in ns){
      n_str <- as.character(n)
      if(!is.null(power_results[[n_str]]$EL[[testType]])){
        lines(taus, power_results[[n_str]]$EL[[testType]], 
              col = colors_el[n_str], lty = lty_el[n_str], lwd = 2)
        legend_labels <- c(legend_labels, paste0("EL(n=", n, ")"))
        legend_cols <- c(legend_cols, colors_el[n_str])
        legend_lty <- c(legend_lty, lty_el[n_str])
      }
    }
    
    # 绘制T-test方法（所有样本量）
    for(n in ns){
      n_str <- as.character(n)
      if(!is.null(power_results[[n_str]]$Ttest[[testType]])){
        lines(taus, power_results[[n_str]]$Ttest[[testType]], 
              col = colors_ttest[n_str], lty = lty_ttest[n_str], lwd = 2)
        legend_labels <- c(legend_labels, paste0("T-test(n=", n, ")"))
        legend_cols <- c(legend_cols, colors_ttest[n_str])
        legend_lty <- c(legend_lty, lty_ttest[n_str])
      }
    }
    
    # 添加图例
    legend(x = tau_l + 0.03, y = 0.3, inset = 0.02, cex = 0.6,
           legend = legend_labels,
           lty = legend_lty,
           col = legend_cols,
           lwd = 2)
    
    if(save_eps) dev.off()
  }
}

#==============================================#
#           使用示例                           #
#==============================================#
# 全局参数设置
errorType <- "error1"

# # 单样本量对比绘图（在同一图中显示EL和T-test在不同样本量下的表现）
# n <- 50
# plot_compare_EL_Ttest(n = n,
#                      errorType = errorType,
#                      testTypes = c("T04", "T14", "T24", "T34"),
#                      save_eps = FALSE)

# 多样本量对比绘图（在同一图中显示EL和T-test在不同样本量下的表现）
ns <- c(20, 50, 500)
for(errorType in c("error1", "error2")){
  plot_multi_n_compare(ns = ns,
                       errorType = errorType,
                       testTypes = c("T04", "T14", "T24", "T34"),
                       save_eps = T)
}


