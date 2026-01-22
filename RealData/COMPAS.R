#===============================================#
#               COMPAS Fairness                 #
#===============================================#
rm(list = ls()) 
# 加载必要的包（如未安装需先安装）
# if (!require("dplyr")) install.packages("dplyr")
# if (!require("readr")) install.packages("readr")
library(dplyr)
library(readr)

#===================== 1 ========================#

# 从 GitHub 读取 COMPAS 数据集
compas_url <- "https://raw.githubusercontent.com/propublica/compas-analysis/master/compas-scores-two-years.csv"
compas_data <- read_csv(compas_url)

# 数据保存本地
write_csv(compas_data, "compas_data.csv")
# 查看前几行数据
head(compas_data)
# 查看变量名和类型
str(compas_data)
# 查看列名
names(compas_data)
# 统计摘要（重点关注风险评分、种族、再犯结果）
summary(compas_data %>% select(age, race, two_year_recid))

#===================== 2 ========================#

# 重命名后使用
compas_data <- compas_data %>%
  rename(decile_score = decile_score...12)

# 数据清洗（创建 clean_data）
clean_data <- compas_data %>%
  filter(!is.na(decile_score), !is.na(two_year_recid)) %>%
  mutate(
    two_year_recid = as.factor(two_year_recid),
    race = as.factor(race)
  )

# 查看列类型
class(clean_data$two_year_recid)

# 查看 clean_data 是否存在
head(clean_data)

# 验证类型
class(clean_data$two_year_recid)  # 应输出 "factor"

#===================== 3 ========================#

# 训练分类模型
model <- glm(
  two_year_recid ~ decile_score + race + age,
  data = clean_data,
  family = binomial()  # 关键：指定为二分类模型
)

library(DALEX)
library(fairmodels)

# 创建解释器对象
explainer <- explain(
  model,
  data = clean_data %>% select(-two_year_recid),  # 移除响应变量
  y = as.numeric(clean_data$two_year_recid) - 1,  # 转为 0/1 数值（DALEX 要求）
  label = "COMPAS Model"
)

# 显式覆盖类属性（关键修复）
class(explainer) <- "explainer"

# 执行公平性检查
fairness_metrics <- fairness_check(
  explainer,
  protected = clean_data$race,  # 保护变量（种族）
  privileged = "Caucasian"       # 特权群体（白人）
)

# 可视化结果
plot(fairness_metrics)
