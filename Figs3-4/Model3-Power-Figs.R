#==============================================#
#                Model3 T04 Figs               #  
#==============================================#
# 封装函数：绘制 Model3 Power 图形
plot_Model3_Power <- function(testType,errorType,ns=c(100,500)){
  
  # 读取所有 ns 的数据
  for(n in ns){
    EL_path <- file.path("data", paste0("Power",testType,"-",errorType,'-',n,".csv"))
    assign(paste0("Power",testType,"_", n), read.csv(EL_path)[,2])
  }
  
  # 绘图
  tau_u =  0.5
  tau_l = -tau_u
  taus <- seq(-0.5, 0.5,  0.05)
  
  # # 保存图片
  setEPS()
  postscript(paste0('Model3-Power-',testType,"-",errorType,'.eps'),
             width=4.5, height=4)
  # width=6, height=5, legend_cex=1

  par(oma=c(0,0,0,0),mar=c(2,3.2,2,1))
  plot(taus,taus,xaxs ="i", yaxs ="i",type="l",xaxt="n",yaxt="n",
       ylim=c(0,1),xlab="", ylab ="",col='white')  #i代表恰好刻度，n代表隐藏刻度与数值
  axis(1,seq(tau_l,tau_u,0.1),mgp=c(4,0,  0),tcl=0.5,font=2,lwd=2,las=1) 
  axis(2,seq(   0,     1,0.1),mgp=c(4,0.2,0),tcl=0.5,font=2,lwd=2,las=1) 
  axis(3,seq(tau_l,tau_u,0.1),tck=0.01,labels=F,tcl=0,lwd=2)
  axis(4,seq(   0,     1,0.1),         labels=F,tcl=0,lwd=2)
  
  # if(errorType == "error1"){
  #   errorTypeName = "N(0,1)"
  # } else {
  #   errorTypeName = "Exp(1)-1"
  # }
  # title(main = paste0('Model3',"   ", testType, "   ", errorTypeName))
  
  title(main = paste0('Model3',"  ", testType), cex.main = 1.7)
  title(xlab = "true disparity",line=1,col.lab = 1, font.lab =2, cex.lab = 1)
  title(ylab ="power",line=2,col.lab = 1, font.lab =2, cex.lab = 1)
  abline(h=0.05,lwd=1.5,col="gray")
  # axis(1,labels="N(0,1)",at=0) # 最下面标注分布
  ## 描绘线条
  # 定义颜色和线型（确保有足够的选项）
  colors <- c("green3","blue2", "red2", "orange2", "purple2")[1:length(ns)]
  lty_vec <- c(4, 2, 1, 3, 5, 6)[1:length(ns)]
  
  # 循环绘制所有线条
  for(i in 1:length(ns)){
    n_val <- ns[i]
    var_name <- paste0("Power",testType,"_", n_val)
    lines(taus, get(var_name), col=colors[i], lty=lty_vec[i], lwd=2)
  }
  
  legend_labels <- paste0("n = ", ns)
  legend(x = tau_l+0.05, y = 0.3, inset=.02, cex=0.8, legend=legend_labels,
           lty=lty_vec, pch=rep(NA, length(ns)), col=colors)
 
  dev.off()
}

#==============================================#
# 调用函数
#==============================================#
ns = c(100,500,1000)
testTypes = c("T04","T14","T24","T34")
legend_pos = c("bottomleft")
for(testType in testTypes){
  for(errorType in c("error1","error2")){
    plot_Model3_Power(testType, errorType,ns)
  }
}


