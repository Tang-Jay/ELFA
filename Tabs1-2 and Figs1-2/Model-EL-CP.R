#===============================================#
#             Model Generate CP                 #
#===============================================#
rm(list = ls()) 
generate_CP <- function(modelname=modelname,ns=ns, ms=ms, a=0.95){
  modelname=modelname
  ns = ns
  ms = ms
  # 预存空间
   ELCP = matrix(NA,length(ms),length(ns))
   rownames(ELCP) = ms
   colnames(ELCP) = ns
  EELCP = matrix(NA,length(ms),length(ns))
  rownames(EELCP) = ms
  colnames(EELCP) = ns
  ELEELCP = matrix(NA,length(ms)*length(ns),4)
  rownames(ELEELCP) = rep('',length(ms)*length(ns))
  colnames(ELEELCP) = c('n','m','EL','EEL')
  # 计算覆盖率  
  i = 0
  k = 0
  cat('\n------------------------------------\n\n')
  for(m in ms){
    j = 0
    i = i + 1 # 第i列
    for(n in ns){
      j = j + 1  # 第j行
      k = k + 1
      # 分位数
      q1 = qchisq(a,m)
      # 读取数据
       EL_path <- file.path("data", paste0(modelname, '-', 'EL', '-', n, '-', m,'.csv'))
      EEL_path <- file.path("data", paste0(modelname, '-', 'EEL', '-', n, '-', m,'.csv'))
       EL = read.csv( EL_path)
      EEL = read.csv(EEL_path)
      nsim = dim(EL)[1]
      # 编制分位数矩阵
      Q1 = matrix(q1,nsim,1,byrow=TRUE)
      # 计算覆盖率
       el = colSums( EL < Q1)/nsim
      EEL = colSums(EEL < Q1)/nsim
      # 汇总结果
       ELCP[i,j] = el       # 第j行第i列元素赋值
      EELCP[i,j] = EEL
      ELEELCP[k,] = c(n,m,el,EEL)
    }
  }
  # 输出覆盖率
  cat(modelname,' a =',a,'\n\n')
  # cat('EL','\n')
  # print(ELCP)
  # cat('\n')
  # cat('EEL','\n')
  # print(EELCP)
  cat('EL EEL 对比','\n')
  print(ELEELCP)
  
  # # latex版输出
  # library(xtable)
  # print(xtable(ELCP,auto=TRUE, label=paste0('tab-',a)))
  
  
  # 本地版输出
  # write.csv(  ELCP, file = paste0(modelname,'-ElCP-',a,'.csv'))
  # write.csv( EELCP, file = paste0(modelname,'-EElCP-',a,'.csv'))
  
  # 网页版输出
  # library(kableExtra)
  # kable(CPs, "html", align = 'c') %>% 
  #   kable_styling(full_width = F,
  #     bootstrap_options = c("striped", "hover", "condensed", "responsive")) 
}
#===============================================
#                   赋值运算            
#===============================================   
# ns = c(400, 2000, 4000)
ns = c(8000)
ms = c(1,2,5,10)
modelnames = c('Model2')
for(modelname in modelnames)
  for(a in c(0.95)){
    generate_CP(modelname=modelname,ns=ns, ms=ms, a=a)
}
cat('\n------------------------------------\n\n')
