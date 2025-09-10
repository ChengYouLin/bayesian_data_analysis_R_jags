# Bayesian Data Analysis_HW3
### 111304019 統計三 林承佑

## 資料集載入
data <- data.frame(
  x = c(7.40473571144941, 17.6497736791, 9.33757986317165, 13.2378026526564, 6.9436755070042, 
        15.7764981393717, 11.8966632572311, 5.89709471606045, 13.9526676627386, 13.8249117074449, 
        4.88811746252635, 5.48246936255438, 8.19084402279933, 14.0240400687162, 3.42384604651546, 
        27.0554236491433, 37.7567755917271, 31.940323028466, 31.3179748285023, 26.2673491546033, 
        36.3225433250144, 32.0646328004528, 28.6088729806501, 30.9681747121419, 33.1074143446715, 
        24.5573237470279, 24.37632080271, 25.6311570604643, 34.2567955836628, 25.3266067239923),
  y = c(29.2877249196771, 29.1657287814752, 38.3779011236469, 23.3982173424425, 28.3186750878993, 
        30.8494126367219, 30.242903025507, 39.2528489534379, 19.9030404966472, 27.131242169942, 
        29.7330009971414, 27.1762753165257, 22.1384847744797, 30.1222803698608, 37.0600696795413, 
        8.43715997343054, 11.5311886575535, 18.5741052159817, 4.09769317227208, 7.27632300240922, 
        12.7070510098522, 10.8511045583098, 18.4093172356692, 0.658566928274945, 8.19560374993727, 
        8.11249630854235, 5.61923457123816, 1.1899395619793, 11.3936867134729, 15.3328592492473)
)

y <- data$y
x <- data$x

## 環境
library(ggplot2)
library(coda)
library(rjags)
library(tidyr)
library(ggmcmc)
library(gridExtra)
library(mvtnorm)
library(hdi)


############
## ITEM 1 ##
############

# Linear Regression

## 先用圖表查看他們的線性關係
library(ggplot2)
ggplot(data.frame(x=x,y=y),aes(x,y))+
  geom_point(shape=1)+
  geom_smooth(method=lm,se=F)

## 利用貝氏模型進行分析預測
datalist<-list(y=y,x=x,N=length(x))

modelString<-"
model{
    for(i in 1:N){
       mu[i]<-b0+b1*x[i]
       y[i]~dt(mu[i],1/sigma^2,tau)
       # Posterior predictive 
       pred[i]~dt(mu[i],1/sigma^2,tau)
    }
    # Priors
    b0~dnorm(0,0.0001)
    b1~dnorm(0,0.0001)
    sigma~dunif(0.001,1000)
    tau<-ntau+1
    ntau~dexp(1/29)
}"
writeLines(modelString,con="hw3_model1.txt")

hw3_model1 <- jags.model(file="hw3_model1.txt",data=datalist,
                         n.chains=2,n.adapt=1000)

update(hw3_model1,n.iter=10000,thin=10)
post_1<-coda.samples(hw3_model1,c("b0","b1","sigma","tau","pred"),
                     n.iter=10000,thin=10)
sample_1<-ggs(post_1)

b0 <- filter(sample_1,Parameter=="b0")$value
b1 <- filter(sample_1,Parameter=="b1")$value
sigma <- filter(sample_1,Parameter=="sigma")$value
tau <- filter(sample_1,Parameter=="tau")$value
predy <- sapply(1:length(y),function(j){
          temp<-paste0("pred[",j,"]")
          filter(sample_1,Parameter==temp)$value
        })

## 估計結果 和 圖形
fb0 <- ggplot(data.frame(b0=b0),aes(b0))+geom_density()
fb1 <- ggplot(data.frame(b1=b1),aes(b1))+geom_density()
fsigma <- ggplot(data.frame(sigma=sigma),aes(sigma))+geom_density()
ftau <- ggplot(data.frame(tau),aes(tau))+geom_density()

grid.arrange(fb0,fb1,fsigma,ftau,ncol=2)

## 比較估計MAP 和原始數據的差異

### 原始
c(mean(b0),mean(b1),mean(sigma),mean(tau))

### MAP 計算
Db0<-density(b0)
Db1<-density(b1)
Dsigma<-density(sigma)
Dtau<-density(tau)

c(Db0$x[which.max(Db0$y)], Db1$x[which.max(Db1$y)], Dsigma$x[which.max(Dsigma$y)], Dtau$x[which.max(Dtau$y)])

## 一般的迴歸結果
summary(lm(y~x))

### R_squared 
### check how well this model predicts the observed data
### -> between the predicted data and observed dat
prediction<-colMeans(predy)
SSE<-sum((y-prediction)^2)
SST<-sum((y-mean(y))^2)
R2<-(SST-SSE)/SST
R2

## 從圖中觀看預測和原本的結果
dd<-data.frame(y=c(y,prediction),x=c(x,x),group=rep(c("Obs","Pred"),each=length(y)))
ggplot(dd,aes(x,y))+
  geom_point(aes(color=group))+
  geom_smooth(data=subset(dd,group=="Obs"),aes(x,y),method=lm,se=F,color="black",size=0.5)

## 利用cor test 來看 prediction residual and predictor are independent
cor.test(y-prediction,x)

##############

## 估計真正的皮爾森相關係數
### 先用原始數據計算原始的相關係數(皮爾森)

mu <- c(mean(x), mean(y))
sigma <- c(sd(x), sd(y))
rho <- cor(x, y, method = "pearson")

cov_mat <- rbind(c(sigma[1]^2,rho*sigma[1]*sigma[2]),
                 c(rho*sigma[1]*sigma[2],sigma[2]^2))

set.seed(123)
v <- rmvnorm(30, mu, cov_mat)

colnames(v) <- c("x","y")

# 查看抽樣(多元常態)後的的分布狀態(散布圖)
ggplot(data=data.frame(v),aes(x=x,y=y))+
  geom_point()

## 建立貝氏模型估計皮爾森相關係數
## 查看我們的問題->  
## bivariate normal distribution and, 
## the multivariate normal distribution isn’t parameterized using  ρ

### 使用NORMAL!
datalist<-list(K=v,N1=dim(v)[1],N2=dim(v)[2])
modelString<-"
model{
   for(i in 1:N1){
      K[i,1:2]~dmnorm(mu,prec)
   }
   # Construct the covariance matrix
   prec<-inverse(cov)
   cov[1,1]<-sigma[1]^2
   cov[2,2]<-sigma[2]^2
   cov[1,2]<-sigma[1]*sigma[2]*rho
   cov[2,1]<-sigma[1]*sigma[2]*rho
   # Priors
   for(j in 1:N2){
      mu[j]~dnorm(0,1/10000)
      sigma[j]~dunif(0.001,1000)
   }
   rho~dunif(-1,1)
}"
writeLines(modelString,con="hw3_model2.txt")

hw3_model2 <-jags.model(file="hw3_model2.txt",data=datalist,
                        n.chains=2,n.adapt=1000)

update(hw3_model2,n.iter=1000)
post_2<-coda.samples(hw3_model2,c("mu","sigma","rho"),
                     n.iter=1000)
sample_2<-ggs(post_2)

rho<-filter(sample_2,Parameter=="rho")$value
mean(rho)

mus<-sapply(1:2,function(x){
  temp<-paste0("mu[",x,"]")
  filter(sample_2,Parameter==temp)$value
})
colMeans(mus)

colMeans(v)

apply(v,2,sd)



## Precision vs. Standard Deviation
###  μ and λ and λ=1/σ2
### prior distribution of λ as Γ distribution
### fitting with a mulinormal distribution

modelString<-"
model{
   for(i in 1:N1){
      K[i,1:2]~dmnorm(mu,precI)
   }
   precI<-inverse(prec)
   prec[1,1]<-sigma[1]^2
   prec[2,2]<-sigma[2]^2
   prec[1,2]<-rho*sigma[1]*sigma[2]
   prec[2,1]<-rho*sigma[1]*sigma[2]
   # Priors
   for(j in 1:N2){
      mu[j]~dnorm(0,0.0001)
      lambda[j]~dgamma(0.001,0.001)
      sigma[j]<-pow(lambda[j],-0.5)
   }
   rho~dunif(-1,1)
}"
writeLines(modelString,con="hw3_model3.txt")

hw3_model3 <-jags.model(file="hw3_model3.txt",data=datalist,
                        n.chains=2,n.adapt=1000)

update(hw3_model3,n.iter=1000)
post_3 <- coda.samples(hw3_model3,c("mu","sigma","rho"),n.iter=1000)

sample_3<-ggs(post_3)

rho <- filter(sample_3,Parameter=="rho")$value
mean(rho)

mus <- sapply(1:2,function(x){
  filter(sample_3,Parameter==paste0("mu[",x,"]"))$value
  })
colMeans(mus)

apply(v,2,mean)

sigmas <- sapply(1:2,function(x){
  filter(sample_3,Parameter==paste0("sigma[",x,"]"))$value
})
colMeans(sigmas)

apply(v,2,sd)

# Plot posterior distribution of rho
rho_values <- sample_3 %>% filter(Parameter == "rho") %>% pull(value)
ggplot(data.frame(rho = rho_values), aes(rho)) +
  geom_density() +
  theme_minimal() +
  labs(title = "Posterior Distribution of Correlation Coefficient (rho)", x = "rho", y = "Density")



## Pearson Correlation with Uncertainty
### measurement errors are taken into consideration
modelString<-"
model{
    for(i in 1:N1){
       t[i,1:2]~dmnorm(mu,precI)
       for(j in 1:N2){
          K[i,j]~dnorm(t[i,j],lambdaerror[j])
       }
    }
    # Priors
    for(j in 1:N2){
       mu[j]~dnorm(0,0.001)
       lambdaerror[j]~dgamma(0.001,0.001)
       lambda[j]~dgamma(0.001,0.001)
    }
    precI<-inverse(prec)
    prec[1,1]<-1/lambda[1]
    prec[2,2]<-1/lambda[2]
    prec[1,2]<-rho/(pow(lambda[1],0.5)*pow(lambda[2],0.5))
    prec[2,1]<-rho/(pow(lambda[1],0.5)*pow(lambda[2],0.5))
    rho~dunif(-1,1)
}"
writeLines(modelString,con="hw3_model4.txt")

hw3_model4 <-jags.model(file="hw3_model4.txt",data=datalist,
                        n.chains=2,n.adapt=1000)

update(hw3_model4,n.iter=1000)
post_4<-coda.samples(hw3_model4,c("mu","lambda","lambdaerror","rho"),
                     n.iter=1000)
sample_4<-ggs(post_4)
mus<-sapply(1:2,function(x){
  filter(sample_4,Parameter==paste0("mu[",x,"]"))$value
  })
colMeans(mus)

apply(v,2,mean)

lambdas<-sapply(1:2,function(x){
  filter(sample_4,Parameter==paste0("lambda[",x,"]"))$value
  })
sigmas<-1/lambdas^0.5
colMeans(sigmas)

apply(v,2,sd)

lambdaerrors<-sapply(1:2,function(x){
  filter(sample_4,Parameter==paste0("lambdaerror[",x,"]"))$value
  })
dim.sigmas<-1/lambdaerrors^0.5
colMeans(dim.sigmas)

rhos<-filter(sample_4,Parameter=="rho")$value
mean(rhos)

## Scatter Plot with Error Bars 結果用圖片呈現
xy.dta<-data.frame(x=v[,1],y=v[,2],errorx=rep(colMeans(dim.sigmas)[1],nrow(v)),
                   errory=rep(colMeans(dim.sigmas)[2],nrow(v)))
ggplot(xy.dta,aes(x=x,y=y))+
  geom_point(shape=1)+
  geom_errorbar(aes(xmin=x-errorx,xmax=x+errorx))+
  geom_errorbar(aes(ymin=y-errory,ymax=y+errory))



############
## ITEM 2 ##
############


datalist <- list(
  K = as.matrix(data),
  N1 = nrow(data)
)

modelString <- "
model {
  for(i in 1:N1) {
    g[i] ~ dbern(0.5)  # Prior for group membership (Bernoulli)
    mu_g[i, 1] <- mu[1, g[i]+1]
    mu_g[i, 2] <- mu[2, g[i]+1]
    K[i, 1:2] ~ dmnorm(mu_g[i, ], prec[ , , g[i]+1])
  }
  
  for(k in 1:2) {
    mu[1, k] ~ dnorm(0, 1/10000)
    mu[2, k] ~ dnorm(0, 1/10000)
    sigma[1, k] ~ dunif(0.001, 1000)
    sigma[2, k] ~ dunif(0.001, 1000)
    rho[k] ~ dunif(-1, 1)
    
    prec[1, 1, k] <- 1 / (sigma[1, k]^2)
    prec[2, 2, k] <- 1 / (sigma[2, k]^2)
    prec[1, 2, k] <- rho[k] / (sigma[1, k] * sigma[2, k])
    prec[2, 1, k] <- rho[k] / (sigma[1, k] * sigma[2, k])
  }
}
"
writeLines(modelString, con = "latent_group_model.txt")

jags_model2 <- jags.model(file = "latent_group_model.txt", data = datalist, n.chains = 2, n.adapt = 5000)
update(jags_model2, n.iter = 5000)

post_samples2 <- coda.samples(jags_model2, variable.names = c("mu", "sigma", "rho", "g"), n.iter = 5000)
sample_data2 <- ggs(post_samples2)

### 計算每個數據點的分群後驗機率
group_probs <- sample_data2 %>%
  filter(grepl("g\\[", Parameter)) %>%  # 僅提取 g[i]，排除其他可能的 g 變數
  mutate(index = as.numeric(gsub("g\\[|\\]", "", Parameter))) %>%  
  group_by(index) %>%
  summarize(prob = mean(value))

group_assignments <- ifelse(group_probs$prob > 0.5, 1, 0)

rho_group1 <- sample_data2 %>% filter(Parameter == "rho[1]") %>% pull(value)
rho_group2 <- sample_data2 %>% filter(Parameter == "rho[2]") %>% pull(value)

### Plot 
rho_data <- data.frame(
  rho = c(rho_group1, rho_group2),
  group = rep(c("Group 1", "Group 2"), each = length(rho_group1))
)
ggplot(rho_data, aes(rho, fill = group)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(title = "Posterior Distributions of Correlation Coefficients by Group", x = "rho", y = "Density")

## 加入HDI 解釋
hdi <- function(sample, cred_mass = 0.95) {
  sorted_sample <- sort(sample)
  ci_idx <- floor(cred_mass * length(sorted_sample))
  n_cis <- length(sorted_sample) - ci_idx
  ci_width <- sorted_sample[(ci_idx + 1):(ci_idx + n_cis)] - sorted_sample[1:n_cis]
  hdi_min <- sorted_sample[which.min(ci_width)]
  hdi_max <- sorted_sample[which.min(ci_width) + ci_idx]
  return(c(hdi_min, hdi_max))
}

### 計算群組 1 和群組 2 的 HDI
hdi_group1 <- hdi(rho_group1)
hdi_group2 <- hdi(rho_group2)

### 顯示 HDI 結果
cat("Group 1 HDI (95%): [", hdi_group1[1], ", ", hdi_group1[2], "]\n")
cat("Group 2 HDI (95%): [", hdi_group2[1], ", ", hdi_group2[2], "]\n")

### Plot
hdi_df <- data.frame(
  group = c("Group 1", "Group 2"),
  hdi_min = c(hdi_group1[1], hdi_group2[1]),
  hdi_max = c(hdi_group1[2], hdi_group2[2])
)
ggplot(rho_data, aes(rho, fill = group)) +
  geom_density(alpha = 0.5) +
  theme_minimal() +
  labs(
    title = "Posterior Distributions of Correlation Coefficients by Group",
    x = "rho",
    y = "Density"
  ) +
  # 添加 HDI 標記
  geom_vline(data = hdi_df, aes(xintercept = hdi_min, color = group), linetype = "dashed") +
  geom_vline(data = hdi_df, aes(xintercept = hdi_max, color = group), linetype = "dashed") +
  scale_color_manual(values = c("blue", "red")) +
  guides(fill = guide_legend(title = "Group"), color = guide_legend(title = "HDI Bounds")) +
  theme(legend.position = "top")


## 將數據分組處理觀察
data$group <- group_assignments

group1_data <- data %>% filter(group == 1)
group2_data <- data %>% filter(group == 0)

### 計算相關係數
corr_group1 <- cor(group1_data$x, group1_data$y)
corr_group2 <- cor(group2_data$x, group2_data$y)

print(paste("Group 1 Correlation Coefficient:", round(corr_group1, 2)))
print(paste("Group 2 Correlation Coefficient:", round(corr_group2, 2)))

### Plot
ggplot(data, aes(x = x, y = y, color = as.factor(group))) +
  geom_point(size = 3, alpha = 0.7) +
  theme_minimal() +
  labs(title = "Scatter Plot by Groups",
       x = "x", y = "y",
       color = "Group")


## 劃出原始、分組後的三條趨勢線
ggplot(data, aes(x = x, y = y)) +
  geom_point(aes(color = factor(group)), size = 3, alpha = 0.7) +  # 散布圖，按群組上色
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed", size = 1) +  # 全部數據的趨勢線
  geom_smooth(data = data[data$group == 0, ], aes(x = x, y = y), method = "lm", se = FALSE, color = "red", size = 1) +  # 第一組趨勢線
  geom_smooth(data = data[data$group == 1, ], aes(x = x, y = y), method = "lm", se = FALSE, color = "blue", size = 1) +  # 第二組趨勢線
  scale_color_manual(values = c("red", "blue"), labels = c("Group 1", "Group 2")) +
  labs(title = "Scatter Plot with Trend Lines",
       x = "X-axis", y = "Y-axis", color = "Group") +
  theme_minimal()


##  estimate the correlation coefficient for each group. 

# 定義函數以估計相關係數
estimate_rho <- function(group_data) {
  # 準備數據
  mu <- c(mean(group_data$x), mean(group_data$y))
  sigma <- c(sd(group_data$x), sd(group_data$y))
  rho <- cor(group_data$x, group_data$y, method = "pearson")
  cov_mat <- rbind(c(sigma[1]^2,rho*sigma[1]*sigma[2]),
                   c(rho*sigma[1]*sigma[2],sigma[2]^2))
  set.seed(123)
  v <- rmvnorm(30, mu, cov_mat)
  colnames(v) <- c("x","y")
  
  datalist<-list(K=v,N1=dim(v)[1],N2=dim(v)[2])
  
  # 使用先前的模型(LAMBDA)
  jags_model <- jags.model(file = "hw3_model3.txt", data = datalist, n.chains = 2, n.adapt = 1000)
  update(jags_model, n.iter = 1000)
  
  post_samples <- coda.samples(jags_model, variable.names = c("rho"), n.iter = 1000)
  
  # 提取 rho 的樣本
  rho_samples <- as.numeric(post_samples[[1]][, "rho"])
  
  # 計算 MAP (後驗最大值)
  density_rho <- density(rho_samples)
  map_rho <- density_rho$x[which.max(density_rho$y)]
  
  # RETURN
  list(mean_rho = mean(rho_samples), map_rho = map_rho, rho_samples = rho_samples)
}

## 分別估計(使用函數) 第一組和第二組數據的相關係數
group1_rho <- estimate_rho(group1_data)
group2_rho <- estimate_rho(group2_data)
original <- estimate_rho(data)

## 輸出
cat("Group 1 estimated rho (Mean):", group1_rho$mean_rho, "\n")
cat("Group 1 MAP of rho:", group1_rho$map_rho, "\n")
cat("Group 2 estimated rho (Mean):", group2_rho$mean_rho, "\n")
cat("Group 2 MAP of rho:", group2_rho$map_rho, "\n")

# Plot
rho_data <- data.frame(
  rho = c(group1_rho$rho_samples, group2_rho$rho_samples, original$rho_samples),
  group = rep(c("Group 1", "Group 2", "original"), each = length(group1_rho$rho_samples))
)
ggplot(rho_data, aes(rho, fill = group)) +
  geom_density(alpha = 0.5) +
  geom_vline(xintercept = group1_rho$map_rho, color = "red", linetype = "dashed", size = 1, show.legend = TRUE) +
  annotate("text", x = group1_rho$map_rho, y = 0.2, label = paste0("MAP: ", round(group1_rho$map_rho, 3)), color = "red", size = 4, hjust = -0.1) +
  geom_vline(xintercept = group2_rho$map_rho, color = "blue", linetype = "dashed", size = 1, show.legend = TRUE) +
  annotate("text", x = group2_rho$map_rho, y = 0.2, label = paste0("MAP: ", round(group2_rho$map_rho, 3)), color = "blue", size = 4, hjust = -0.1) +
  geom_vline(xintercept = original$map_rho, color = "azure4", linetype = "dashed", size = 1, show.legend = TRUE) +
  annotate("text", x = original$map_rho, y = 0.2, label = paste0("MAP: ", round(original$map_rho, 3)), color = "azure4", size = 4, hjust = -0.1) +
  theme_minimal() +
  labs(title = "Posterior Distributions of Correlation Coefficients",
       x = "rho", y = "Density", fill = "Group") +
  theme(legend.position = "top")
