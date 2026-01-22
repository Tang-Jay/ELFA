#===============================================#
#             COMPAS2 Fairness                 #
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

# 查看所有列名
names(compas_data)

# 查看两个 decile_score 列是否相同
identical(compas_data$decile_score...12, compas_data$decile_score...40)
identical(compas_data$priors_count...15, compas_data$priors_count...49)

# 若不同，需根据业务逻辑选择（假设 decile_score...12 是普通再犯评分）
compas_data <- compas_data %>%
  rename(decile_score = decile_score...12) %>%
  select(-decile_score...40)  # 删除重复列

# 同理处理 priors_count
compas_data <- compas_data %>%
  rename(priors_count = priors_count...15) %>%
  select(-priors_count...49)

# 筛选关键列
clean_data <- compas_data %>%
  select(
    id, age, race, sex, 
    decile_score, v_decile_score, 
    priors_count, juv_fel_count,
    two_year_recid
  ) %>%
  filter(
    !is.na(decile_score), 
    !is.na(two_year_recid)
  )

# 检查风险评分的种族差异
library(ggplot2)

# 按种族分组统计平均评分
clean_data %>%
  group_by(race) %>%
  summarise(avg_score = mean(decile_score)) %>%
  ggplot(aes(x = race, y = avg_score, fill = race)) +
  geom_col() +
  labs(title = "Average COMPAS Score by Race")

# 训练模型并检测公平性
library(fairmodels)

# 逻辑回归模型
model <- glm(
  two_year_recid ~ decile_score + race + priors_count,
  data = clean_data,
  family = binomial()
)

# 创建模型解释器
explainer <- DALEX::explain(
  model,
  data = clean_data %>% select(-two_year_recid),
  y = clean_data$two_year_recid
)

# 公平性检测
fairness_check(
  explainer,
  protected = clean_data$race,
  privileged = "Caucasian"  # 指定特权群体
) %>%
  plot()  # 可视化公平性指标
