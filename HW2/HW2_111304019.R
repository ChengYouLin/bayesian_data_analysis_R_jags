# environment
library(rjags)
library(coda)
library(ggmcmc)
library(ggplot2)
library(tidyr)
library(dplyr)
library(gridExtra)
library(HDInterval)

###################################

# 1.

# Prepare data

# 已知測試者的範圍從1~100
N <-100
# 已知收集的回應數量
K <- c(16, 18, 22, 25, 27)
# 整理成rjags的格式(以list的方式)
datalist <- list(K = K, N = N, m = length(K))

# 任何被估計的參數都要一個prior distribution

# Set up the model
modelString <- "
  model{
    # Likelihood function
    for(i in 1:m){
      # 只有選中和沒選中兩種可能，所以用二項式分布
      K[i] ~ dbin(theta, Nk)
    }
    
    # 訪問的學生將有相對應的回收機率
    Nk ~ dcat(Pi)
    
    # Priors
    
    # estimate 'ratio'
    theta ~ dbeta(1, 1)
    
    # estiimate 'number of surveys'
    # 學生訪問的數量，影響被抽中的機率
    for(i in 1:N){
      Pi[i] <- 1/N
    }
  }"

writeLines(modelString, con = "HW2_model1.txt")


# Compile the model (chain = 2)
model1 <- jags.model(file = "HW2_model1.txt", data = datalist,
                     n.chains = 2, n.adapt = 1000)
# 進行迭代
update(model1, n.iter=1000)
post1 <- coda.samples(model1, variable.names = c("theta", "Nk"), n.iter = 10000)
# 將資料整理成（排序）表格（依序）的格式
sample1 <- ggs(post1)

# 整理並過濾需要的樣本
dd <- sample1 %>%
  filter(Parameter == "theta", Iteration > 200) %>%
  select(value, Iteration, Chain) %>%
  rename(theta = value, iteration = Iteration)

# 畫出interation, theta圖，觀察模型的狀態 (如：後驗分布一致性)
fg1 <- ggplot(dd, aes(iteration, theta, color = as.factor(Chain))) +
  geom_line() +
  labs(color = "Chain")

fg2 <- ggplot(dd, aes(theta, color = as.factor(Chain))) +
  geom_density() +
  labs(x = "Theta", y = "Density", color = "Chain")

grid.arrange(fg1, fg2, ncol = 2)

#####覺得不太好，所以再加一個chain
# Compile the model (chain = 3)
model1 <- jags.model(file = "HW2_model1.txt", data = datalist,
                     n.chains = 3, n.adapt = 1000)
# 進行迭代
update(model1, n.iter=1000)
post1 <- coda.samples(model1, variable.names = c("theta", "Nk"), n.iter = 10000)
# 將資料整理成（排序）表格（依序）的格式
sample1 <- ggs(post1)

# 整理並過濾需要的樣本
dd <- sample1 %>%
  filter(Parameter == "theta", Iteration > 200) %>%
  select(value, Iteration, Chain) %>%
  rename(theta = value, iteration = Iteration)

# 畫出interation, theta圖，觀察模型的狀態 (如：後驗分布一致性)
fg1 <- ggplot(dd, aes(iteration, theta, color = as.factor(Chain))) +
  geom_line() +
  labs(color = "Chain")

fg2 <- ggplot(dd, aes(theta, color = as.factor(Chain))) +
  geom_density() +
  labs(x = "Theta", y = "Density", color = "Chain")

grid.arrange(fg1, fg2, ncol = 2)





# MAP estimate of number of surveys
Nk1 <- filter(sample1, Parameter == "Nk")$value
dNk1 <- density(Nk1)
NkMAP1 <- dNk1$x[which.max(dNk1$y)]

# MAP estimate of theta
theta1 <- filter(sample1, Parameter == "theta")$value
dtheta1 <- density(theta1)
thetaMAP1 <- dtheta1$x[which.max(dtheta1$y)]

c(NkMAP1, thetaMAP1)

# Mean estimate of number of surveys
NkMean1 <- mean(Nk1)
# Mean estimate of theta
thetaMean1 <- mean(theta1)

c(NkMean1, thetaMean1)


# Plot the joint posterior distribution of theta
dta1 <- data.frame(theta = theta1, N = Nk1)
dtaPoster1 <- data.frame(N = c(NkMAP1, NkMean1), theta = c(thetaMAP1, thetaMean1),
                         type = c("MAP", "Mean"))
ggplot(dta1, aes(y = theta, x = N)) +
  geom_point(alpha = 0.1, size=0.8) +
  geom_point(data = dtaPoster1, aes(y = theta, x = N, color = type), size = 3) +
  theme_minimal() +
  labs(title = "Joint posterior distribution of theta and Nk",
       x = "N", y = "theta") +
  theme(legend.position = "top")

# 獲取 \(\theta\) 的高密度區間 (HDI)
theta_hdi <- hdi(theta1, credMass = 0.95)
# 繪製 \(\theta\) 的後驗密度分佈圖（加入 HDI）
fg3 <- ggplot(data.frame(theta = theta1), aes(x = theta)) +
  geom_density(fill = "skyblue", alpha = 0.5) +
  geom_vline(xintercept = theta_hdi, linetype = "dashed", color = "red") +
  labs(title = "Posterior Density of Theta with 95% HDI",
       x = "Theta", y = "Density") +
  theme_minimal()

# N 邊際分佈圖（後驗分佈）
fg4 <- ggplot(data.frame(N = Nk1), aes(x = N)) +
  geom_density(fill = "lightgreen", alpha = 0.5) +
  labs(title = "Marginal Distribution of N (Number of Invited People)",
       x = "Number of Invited People (N)", y = "Density") +
  theme_minimal()

grid.arrange(fg3, fg4, ncol = 2)

# 加入線條更加明顯
theta_lower <- theta_hdi[1]  # HDI 下界
theta_upper <- theta_hdi[2]  # HDI 上界

# 繪製聯合分佈圖並加入 \(\theta\) 的 HDI 區間線
theta_lower <- theta_hdi[1]  # theta HDI 下界
theta_upper <- theta_hdi[2]  # theta HDI 上界
ggplot(dta1, aes(y = theta, x = N)) +
  geom_point(alpha = 0.1, size=0.15) +
  geom_point(data = dtaPoster1, aes(y = theta, x = N, color = type), size = 3) +
  geom_hline(yintercept = theta_lower, linetype = "dashed", color = "red") + # theta HDI 下界
  geom_hline(yintercept = theta_upper, linetype = "dashed", color = "red") + # theta HDI 上界
  theme_minimal() +
  labs(title = "Joint posterior distribution of theta and N with HDI",
       x = "N (Number of Invited People)", 
       y = "Theta (Proportion of Willing Respondents)") +
  theme(legend.position = "top")


##################################################

## 先關閉之前的圖片空間規定
graphics.off()


# 2.

# Prepare data
# 已知這個班級有30個學生
N <- 30
# 已知這個班級每位同需學正確的次數（共20次）
scores <- c(8, 10, 4, 7, 12, 9, 10, 11, 16, 9, 
            7, 10, 10, 13, 5, 9, 8, 17, 10, 8,
            11, 11, 12, 7, 10, 6, 6, 5, 15, 14)
testItems <- 20
# 存成jars 的格式（list）
datalist <- list(scores = scores, N = N, testItems = testItems)


## 目標：估計同學正確通過考試的機率

modelString <- "
  model{
    # Likelihood function
    # 通過和不通過（二項式分布）
    for(i in 1:N){
      scores[i] ~ dbin(theta, testItems)
    }
    
    # Priors
    # 每次試驗（每個問題）的正確回答的概率(0~1)
    theta ~ dbeta(1, 1)
  }"

writeLines(modelString, con = "HW2_model2.txt")

# Compile the model (chain = 2)
model2 <- jags.model(file = "HW2_model2.txt", data = datalist,
                     n.chains = 2, n.adapt = 1000)
# 進行迭代
update(model2, n.iter=1000)
post2 <- coda.samples(model2, variable.names = c("theta"), n.iter = 10000)
# 將資料整理成（排序）表格（依序）的格式
sample2 <- ggs(post2)

# 整理並過濾需要的樣本
dd <- sample2 %>%
  filter(Parameter == "theta", Iteration > 200) %>%
  select(value, Iteration, Chain) %>%
  rename(theta = value, iteration = Iteration)

# 畫出iteration, theta圖，觀察模型的狀態 (如：後驗分布一致性)
fg1 <- ggplot(dd, aes(iteration, theta, color = as.factor(Chain))) +
  geom_line() +
  labs(color = "Chain")

fg2 <- ggplot(dd, aes(theta, color = as.factor(Chain))) +
  geom_density() +
  labs(x = "Theta", y = "Density", color = "Chain")

grid.arrange(fg1, fg2, ncol = 2)


# MAP estimate of theta
theta <- filter(sample2, Parameter == "theta")$value
dtheta <- density(theta)
thetaMAP <- dtheta$x[which.max(dtheta$y)]
(thetaMAP)

# Mean estimate of theta
thetaMean <- mean(theta)
(thetaMean)

# 95% HDI of theta
theta_samples <- as.matrix(post2)[, "theta"]
theta_hdi <- HPDinterval(as.mcmc(theta_samples), prob = 0.95)
theta_lower <- theta_hdi[1, 1]  # HDI 下界
theta_upper <- theta_hdi[1, 2]  # HDI 上界

# Plot the posterior distribution of theta
ggplot(data.frame(theta = theta_samples), aes(x = theta)) +
  geom_density(fill = "skyblue", alpha = 0.5) +
  geom_vline(aes(xintercept = thetaMAP, color = "MAP"), size = 1) +
  geom_vline(aes(xintercept = thetaMean, color = "Mean"), size = 1) +
  geom_vline(xintercept = theta_lower, linetype = "dashed", color = "#808080") +  # HDI 下界
  geom_vline(xintercept = theta_upper, linetype = "dashed", color = "#808080") +  # HDI 上界
  annotate("segment", x = theta_lower, xend = theta_lower, y = 0, yend = 0.02, color = "#808080") +
  annotate("segment", x = theta_upper, xend = theta_upper, y = 0, yend = 0.02, color = "#808080") +
  annotate("segment", x = theta_lower, xend = theta_upper, y = 0.02, yend = 0.02, linetype = "dashed", color = "#808080")+
  theme_minimal() +
  labs(title = "Posterior distribution of theta",
       x = "theta", y = "Density") +
  annotate("text", x = (theta_lower + theta_upper) / 2, y = 0.03, label = "95% HDI", color = "#808080")+
  scale_color_manual(values = c("MAP" = "dodgerblue", "Mean" = "red"), 
                     name = "Estimate", 
                     labels = c("MAP", "Mean")) +  
  theme(legend.position = "top") 

##################################################

## 先關閉之前的圖片空間規定
graphics.off()


# 3.

# Prepare data
N <- 15
scores <- c(16, 14, 17, 20, 9, 10, 16, 15, 11, 7, 
            16, 17, 15, 10, 14)
datalist <- list(scores = scores, N = N, testItems = 20)

# model 與第二題相同，不做儲存，直接取用HW2_model2.txt
modelString <- "
  model{
    # Likelihood function
    # 通過和不通過（二項式分布）
    for(i in 1:N){
      scores[i] ~ dbin(theta, testItems)
    }
    
    # Priors
    # 每次試驗（每個問題）的正確回答的概率(0~1)
    theta ~ dbeta(1, 1)
  }"

# Compile the model (chain = 2)
model3 <- jags.model(file = "HW2_model2.txt", data = datalist,
                     n.chains = 2, n.adapt = 1000)
# 進行迭代
update(model3, n.iter=1000)
post3 <- coda.samples(model3, variable.names = c("theta"), n.iter = 10000)
# 將資料整理成（排序）表格（依序）的格式
sample3 <- ggs(post3)

# 整理並過濾需要的樣本
dd <- sample3 %>%
  filter(Parameter == "theta", Iteration > 200) %>%
  select(value, Iteration, Chain) %>%
  rename(theta = value, iteration = Iteration)

# 畫出iteration, theta圖，觀察模型的狀態 (如：後驗分布一致性)
fg1 <- ggplot(dd, aes(iteration, theta, color = as.factor(Chain))) +
  geom_line() +
  labs(color = "Chain")

fg2 <- ggplot(dd, aes(theta, color = as.factor(Chain))) +
  geom_density() +
  labs(x = "Theta", y = "Density", color = "Chain")

grid.arrange(fg1, fg2, ncol = 2)


# MAP estimate of theta
theta3 <- filter(sample3, Parameter == "theta")$value
dtheta3 <- density(theta3)
thetaMAP3 <- dtheta3$x[which.max(dtheta3$y)]
(thetaMAP3)

# Mean estimate of theta
thetaMean3 <- mean(theta3)
(thetaMean3)

# Plot the posterior distribution of theta
theta_samples <- as.matrix(post3)[, "theta"]
theta_hdi <- HPDinterval(as.mcmc(theta_samples), prob = 0.95)
theta_lower <- theta_hdi[1, 1]  # HDI 下界
theta_upper <- theta_hdi[1, 2]  # HDI 上界

# Plot the posterior distribution of theta
ggplot(data.frame(theta = theta_samples), aes(x = theta)) +
  geom_density(fill = "skyblue", alpha = 0.5) +
  geom_vline(aes(xintercept = thetaMAP3, color = "MAP"), size = 1) +
  geom_vline(aes(xintercept = thetaMean3, color = "Mean"), size = 1) +
  geom_vline(xintercept = theta_lower, linetype = "dashed", color = "#808080") +  # HDI 下界
  geom_vline(xintercept = theta_upper, linetype = "dashed", color = "#808080") +  # HDI 上界
  annotate("segment", x = theta_lower, xend = theta_lower, y = 0, yend = 0.02, color = "#808080") +
  annotate("segment", x = theta_upper, xend = theta_upper, y = 0, yend = 0.02, color = "#808080") +
  annotate("segment", x = theta_lower, xend = theta_upper, y = 0.02, yend = 0.02, linetype = "dashed", color = "#808080")+
  theme_minimal() +
  labs(title = "Posterior distribution of theta",
       x = "theta", y = "Density") +
  annotate("text", x = (theta_lower + theta_upper) / 2, y = 0.03, label = "95% HDI", color = "#808080")+
  scale_color_manual(values = c("MAP" = "dodgerblue", "Mean" = "red"), 
                     name = "Estimate", 
                     labels = c("MAP", "Mean")) +  
  theme(legend.position = "top") 


# 比較兩個模型的結果（MAP 和 Mean）
data.frame(Model = c("Model 2", "Model 3"),
           MAP = c(thetaMAP, thetaMAP3),
           Mean = c(thetaMean, thetaMean3))


##################################################

## 先關閉之前的圖片空間規定
graphics.off()


# 4.

# Prepare data
N1 <- 15
scores1 <- c(16, 14, 17, 20, 9, 10, 16, 15, 11, 7, 
             16, 17, 15, 10, 14)
N2 <- 30
scores2 <- c(8, 10, 4, 7, 12, 9, 10, 11, 16, 9, 
             7, 10, 10, 13, 5, 9, 8, 17, 10, 8,
             11, 11, 12, 7, 10, 6, 6, 5, 15, 14)
datalist <- list(scores1 = scores1, N1 = N1, scores2 = scores2, N2 = N2, testItems = 20)

## 估計兩個班級正確通過考試的機率的差是否為零

# Set up the model
modelString <- "
  model{
    # Likelihood function
    # 通過和不通過（二項式分布）
    for(i in 1:N1){
      scores1[i] ~ dbin(theta1, testItems)
    }
    for(i in 1:N2){
      scores2[i] ~ dbin(theta2, testItems)
    }
    
    # Priors
    theta1 ~ dbeta(1, 1)
    theta2 ~ dbeta(1, 1)
    
    # Difference
    diff <- theta1 - theta2
  }"

writeLines(modelString, con = "HW2_model4.txt")

# Compile the model
model4 <- jags.model(file = "HW2_model4.txt", data = datalist,
                     n.chains = 2, n.adapt = 1000)
# 將資料整理成（排序）表格（依序）的格式
update(model4, n.iter=1000)
post4 <- coda.samples(model4, variable.names = c("theta1", "theta2", "diff"), n.iter = 10000)
sample4 <- ggs(post4)

# 整理並過濾需要的樣本
dd <- sample4 %>%
  filter(Parameter == c("theta1", "theta2", "diff"), Iteration > 200) %>%
  select(value, Iteration, Chain) %>%
  rename(theta = value, iteration = Iteration)

# 畫出iteration, theta圖，觀察模型的狀態 (如：後驗分布一致性)
fg1 <- ggplot(dd, aes(iteration, theta, color = as.factor(Chain))) +
  geom_line() +
  labs(color = "Chain")

fg2 <- ggplot(dd, aes(theta, color = as.factor(Chain))) +
  geom_density() +
  labs(x = "Theta", y = "Density", color = "Chain")

grid.arrange(fg1, fg2, ncol = 2)


# MAP estimate of diff
diff <- filter(sample4, Parameter == "diff")$value
ddiff <- density(diff)
diffMAP <- ddiff$x[which.max(ddiff$y)]
(diffMAP)

# Mean estimate of diff
diffMean <- mean(diff)
(diffMean)

# Plot the posterior distribution of theta
theta1_samples <- as.matrix(post4)[, "theta1"]
theta2_samples <- as.matrix(post4)[, "theta2"]
diff_samples <- theta1_samples - theta2_samples
theta_hdi <- HPDinterval(as.mcmc(diff_samples), prob = 0.95)
theta_lower <- theta_hdi[1, 1]  # HDI 下界
theta_upper <- theta_hdi[1, 2]  # HDI 上界

# Plot the posterior distribution of theta
ggplot(data.frame(theta = diff_samples), aes(x = theta)) +
  geom_density(fill = "skyblue", alpha = 0.5) +
  geom_vline(aes(xintercept = diffMAP, color = "MAP"), size = 1) +
  geom_vline(aes(xintercept = diffMean, color = "Mean"), size = 1) +
  geom_vline(xintercept = theta_lower, linetype = "dashed", color = "#808080") +  # HDI 下界
  geom_vline(xintercept = theta_upper, linetype = "dashed", color = "#808080") +  # HDI 上界
  annotate("segment", x = theta_lower, xend = theta_lower, y = 0, yend = 0.02, color = "#808080") +
  annotate("segment", x = theta_upper, xend = theta_upper, y = 0, yend = 0.02, color = "#808080") +
  annotate("segment", x = theta_lower, xend = theta_upper, y = 0.02, yend = 0.02, linetype = "dashed", color = "#808080")+
  theme_minimal() +
  labs(title = "Posterior distribution of theta",
       x = "theta", y = "Density") +
  annotate("text", x = (theta_lower + theta_upper) / 2, y = 0.03, label = "95% HDI", color = "#808080")+
  scale_color_manual(values = c("MAP" = "dodgerblue", "Mean" = "red"), 
                     name = "Estimate", 
                     labels = c("MAP", "Mean")) + 
  theme(legend.position = "top") 


##################################################

# 額外的嘗試：
scores1 <- c(8, 10, 4, 7, 12, 9, 10, 11, 16, 9, 7, 10, 10, 13, 5, 9, 8, 17, 10, 8, 
                   11, 11, 12, 7, 10, 6, 6, 5, 15, 14)
scores2 <- c(16, 14, 17, 20, 9, 10, 16, 15, 11, 7, 16, 17, 15, 10, 14)

model_string <- "
model {
  # 層次模型設定 - 班級平均值先驗分佈
  mu ~ dnorm(0, 0.001)
  
  # 每位學生的個體方差，通過Gamma分佈的先驗來表達
  for (i in 1:n) {
    lambda[i] ~ dgamma(0.001, 0.001)
    sigma[i] <- pow(lambda[i], -0.5)
    
    # 每位學生的答對題數分佈，反映班級平均數和個體差異
    scores[i] ~ dnorm(mu, pow(sigma[i], -2))
  }
  
  # 計算通過率的估計
  pass_rate <- mean(scores > 10)  # 使用答對題數大於10的比例作為通過率
}
"

# 設定兩個班級的數據
data_class1 <- list(scores = scores1, n = length(scores1))
data_class2 <- list(scores = scores2, n = length(scores2))

# 設置模型
jags_model_class1 <- jags.model(textConnection(model_string), data = data_class1, n.chains = 2)
jags_model_class2 <- jags.model(textConnection(model_string), data = data_class2, n.chains = 2)

# 增加burn-in期並增加抽樣
update(jags_model_class1, 5000)  # 增加burn-in期
update(jags_model_class2, 5000)

# 進行MCMC抽樣，包括通過率的估計
samples_class1 <- coda.samples(jags_model_class1, variable.names = c("mu", "pass_rate"), n.iter = 20000)
samples_class2 <- coda.samples(jags_model_class2, variable.names = c("mu", "pass_rate"), n.iter = 20000)

# 轉換後驗樣本為數據框
pass_rate_class1 <- as.matrix(samples_class1[, "pass_rate"])
pass_rate_class2 <- as.matrix(samples_class2[, "pass_rate"])

# 繪製後驗分佈的密度圖
df_pass_rate <- data.frame(
  Pass_Rate = c(pass_rate_class1, pass_rate_class2),
  Class = rep(c("Class 1", "Class 2"), each = length(pass_rate_class1))
)

# 繪製密度圖
ggplot(df_pass_rate, aes(x = Pass_Rate, fill = Class)) +
  geom_density(alpha = 0.5, position = "identity") +
  labs(title = "Posterior Distributions of Pass Rates for Class 1 and Class 2",
       x = "Pass Rate", y = "Density") +
  scale_fill_manual(values = c("blue", "red")) +
  theme_minimal() +
  xlim(0, 1) +  # 限制x軸範圍
  theme(legend.position = "bottom")

