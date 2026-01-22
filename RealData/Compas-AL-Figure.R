# =============================================== #
#                 Compas AL Figure                #
# =============================================== #
rm(list = ls())
library(ggplot2)
library(dplyr)
library(readr)
library(Cairo)
alpha <- 0.9
dataname <- "Sex-Age"

# 读取本地 audit 数据
# datanames <- c("Sex-Age", "African-American")
audit_data <- read_csv(paste0("data/", dataname,"-Fairness-Audit-",alpha,".csv"))

# 添加颜色和线型控制列 (关键修复)
audit_data <- audit_data %>%
  mutate(
    # 颜色：前4组黑蓝绿红，之后循环
    line_color = c("black", "blue", "green3", "red",
                   rep('black',2),rep('blue',2),rep('green3',2),rep('red',2)),
    # 线型：前4组实线，后续交替点虚线与点线
    line_type = ifelse(row_number() <= 4, "solid",
                       ifelse(row_number() %% 2 == 1, "dotted", "dashed"))
  )

# 确保分组顺序与数据框行序一致（关键步骤）
audit_data$group <- factor(audit_data$group, levels = unique(audit_data$group))

# 画图
PPV_plot <- ggplot(audit_data, aes(y = group)) +
  geom_segment(aes(x = lb, xend = ub, yend = group,
               color = line_color, linetype = line_type),
               lwd = 0.8, alpha = 0.7) +
  # 两个端点+估计值
  geom_point(aes(x = lb, color = line_color), shape = 19, size = 2.5, alpha = 0.9) +
  geom_point(aes(x = ub, color = line_color), shape = 19, size = 2.5, alpha = 0.9) +
  geom_point(aes(x = epsilonG, color = line_color),
             shape = 18, size = 3) +
  # 添加样式映射
  scale_color_identity() +
  scale_linetype_identity() +
  # 参考线
  geom_vline(xintercept = 0, linetype = "solid",
             color = "gray60", lwd = 0.6) +
  # 坐标轴设置
  scale_x_continuous(
    limits = c(-0.35, 0.35),
    breaks = seq(-0.3, 0.3, 0.1),
    labels = scales::number_format(accuracy = 0.01),
    expand = c(0, 0)
  ) + 
  # 标签与标题
  labs(x = "Postive Predictive Value Disparity", y = NULL,
       title = paste0(dataname, " Subgroups with ", alpha*100 ,"% Confidence Intervals")) +
  theme_minimal() +
  theme(
    panel.border = element_rect(color = "black", fill = NA),
    axis.line.x = element_line(color = "black"),
    panel.grid.major.x = element_line(color = "gray90"),
    panel.grid.minor.x = element_blank(),
    axis.text.y = element_text(size = 11, color = "black", margin = margin(r=10)),
    axis.text.x = element_text(size = 10, color = "black"),
    axis.title.x = element_text(size = 12, face = "bold", margin = margin(t=10)),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    plot.margin = unit(c(1,1,1,1), "cm")
  ) +
  # 关键调整：确保纵轴顺序与数据框行序一致
  scale_y_discrete(limits = rev)  # 移除所有排序操作


# 自动展示图形
print(PPV_plot)

# # 保存为EPS矢量图（出版级质量）
# ggsave(
#   filename = paste0("PPV-",dataname,"-Disparity-",alpha,".eps"),
#   plot = PPV_plot,
#   device = cairo_ps,  # 使用Cairo PS设备确保字体嵌入
#   width = 8.5,        # A4纸横向比例 (单位英寸)
#   height = 6,
#   units = "in",
#   dpi = 300,          # 影响点阵元素的精度（不影响矢量部分）
#   bg = "transparent"  # 透明背景
# )


