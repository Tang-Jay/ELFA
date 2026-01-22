modelname <- "Model2"
alpha <- 0.05
a <- alpha
ms <- c(1)
ns <- c(400,800,1600,2000,4000)

# 初始化结果数据框
results_df <- NULL
cat(modelname,'\n')
for(n in ns){
  for(m in ms){
    # 读取CSV文件
    filename <- file.path("data",paste0(modelname, "-CCP-", 1-a,"-",n,"-",m,".csv"))
    if(file.exists(filename)){
      result_data <- read.csv(file = filename)
      # 按行存储到数据框中
      if(is.null(results_df)){
        results_df <- result_data
      } else {
        results_df <- rbind(results_df, result_data)
      }
    } else {
      warning(paste("文件不存在:", filename))
    }
  }
}

# 循环结束后一次性输出
if(!is.null(results_df)){
  print(results_df)
} else {
  cat("没有读取到任何数据\n")
}