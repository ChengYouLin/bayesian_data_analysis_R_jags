#生成 theta
#model1_theta ~ uniform(0,1). 
#model2_theta ~ beta(50,50). (每次擲硬幣的結果正反皆為0.5)
theta1 <-  seq(0, 1, 0.1)
theta2 <-  rep(0.5, 11)

#model1_P(theta1) = 1 (uniform distribution)
#model2_P(theta2) = dbeta(theta2, 50, 50)
prior1 <- dbeta(theta1, 1, 1)
prior1
prior2 <- dbeta(theta2, 50, 50)
prior2


#已知投擲硬幣的 likelihood function -> binominal distribution
#Compute likelihood:
N <- 10  #投擲總次數10次
k <- 0:N #出現Heads的次數(範圍從0~10總共11種)

#colunmName = k i (i = 0~10)
#rowName = theta i (i = 1~11)
L1 <- sapply(k, function(i) dbinom(i, 10, theta1))
L1
L2 <- sapply(k, function(i) dbinom(i, 10, theta2))
L2


#計算 Marginal likelihood（在同個正面次數 k 下，將theta的所有可能性加總）:

#因為model1~uniform(0,1) -> P(theta1) = 1
#所以不需要再乘以prior1
ML1 <- colSums(L1)
ML1

#model2~beta(50,50) -> P(theta2) = dbeta(theta2, 50, 50)
L2Results <- L2*prior2
ML2 <- colSums(L2Results)
ML2

#比較兩個模型 marginal likelihood
library(ggplot2)

#model1
df_ml <- data.frame(k = k, ML1 = ML1)
ggplot(df_ml, aes(x = k, y = ML1)) +
  geom_line() +
  ggtitle("Model 1 Marginal Likelihood") +
  xlab("Number of Heads (k)") +
  ylab("Marginal Likelihood") +
  scale_x_continuous(breaks = 0:10, labels = 1:11)

#model2
df_ml <- data.frame(k = k, ML2 = ML2)
ggplot(df_ml, aes(x = k, y = ML2)) +
  geom_line() +
  ggtitle("Model 2 Marginal Likelihood") +
  xlab("Number of Heads (k)") +
  ylab("Marginal Likelihood") +
  scale_x_continuous(breaks = 0:10, labels = 1:11)

#model1 & model2
df_ml <- data.frame(k = k, ML1 = ML1, ML2 = ML2)
ggplot(df_ml, aes(x = k)) +
  geom_line(aes(y = ML1, color = "Model 1")) +
  geom_line(aes(y = ML2, color = "Model 2")) +
  ggtitle("Marginal Likelihood Comparison") +
  xlab("Number of Heads (k)") +
  ylab("Marginal Likelihood") +
  scale_color_manual(name = "Model", values = c("Model 1" = "blue", "Model 2" = "red"))+
  scale_x_continuous(breaks = 0:10, labels = 1:11)

#數據比較
df_ml <- data.frame(k = k, ML1 = ML1, ML2 = ML2)
df_ml$Higher_Model <- ifelse(df_ml$ML1 > df_ml$ML2, "Smith", "Mary")
df_ml

############################################

# 修正 theta 生成
theta1new <- seq(0, 1, length.out = 100)  # 使用更精細的 theta1 分佈
theta2new <- seq(0, 1, length.out = 100)  # 生成一個範圍來近似 Beta(50,50)

# Model 1 和 Model 2 的 prior 分佈
prior1new <- dbeta(theta1new, 1, 1)
prior2new <- dbeta(theta2new, 50, 50)

# 計算 Likelihood
L1new <- sapply(k, function(i) dbinom(i, N, theta1new))
L2new <- sapply(k, function(i) dbinom(i, N, theta2new))

# 計算 Marginal Likelihood
ML1new <- colSums(L1new)  # Model 1 需要乘以 prior1
ML2new <- colSums(L2new * prior2new)  # Model 2 正確地乘以 prior2

# 繪圖
df_ml_new <- data.frame(k = k, ML1 = ML1new, ML2 = ML2new)
ggplot(df_ml_new, aes(x = k)) +
  geom_line(aes(y = ML1new, color = "Model 1")) +
  geom_line(aes(y = ML2new, color = "Model 2")) +
  ggtitle("Marginal Likelihood Comparison") +
  xlab("Number of Heads (k)") +
  ylab("Marginal Likelihood") +
  scale_color_manual(name = "Model", values = c("Model 1" = "blue", "Model 2" = "red"))+
  scale_x_continuous(breaks = 0:10, labels = 1:11)

# 計算 marginal likelihood (ML1, ML2 如之前的步驟)
df_ml_new <- data.frame(k = k, ML1 = ML1new, ML2 = ML2new)
df_ml_new$Higher_Model_new <- ifelse(df_ml_new$ML1 > df_ml_new$ML2, "Smith", "Mary") 
df_ml_new

#比較先前的跟現在的higher_model
df_compare <- data.frame(k = k, Higher_Model = df_ml$Higher_Model, Higher_Model_new = df_ml_new$Higher_Model_new)
df_compare

