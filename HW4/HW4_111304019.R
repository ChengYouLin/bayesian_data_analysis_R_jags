# 1131_貝氏資料分析_HW4
# 111304019 統計三 林承佑

# 設定環境
library(rjags)
library(ggmcmc)
library(dplyr)

# 載入資料
sti<-tibble(x=rep(1:4,each=2),y=c(2,3,1,4,1,4,2,3),
            category=c("B","B","A","B","A","B","A","A"))

AllResps<-matrix(c(0,0,0,0,8,8,8,8,
                   8,0,8,0,8,0,8,0,
                   0,0,3,3,5,5,8,8,
                   5,3,8,0,8,0,5,3),4,8,byrow=T)

datalist2<-list(Ns=4,Nt=8,Nk=8,Resp=AllResps,st=as.matrix(sti[,-3]))

# 建立模型

modelString1<-"
model{
   for(j in 1:Ns){
      for(i in 1:Nt){
         Resp[j,i]~dbin(pA[j,i],Nk)
         Pred[j,i]~dbin(pA[j,i],Nk)
         pA[j,i]<-pnorm(percept[j,i],c[j],tau)
         percept[j,i] <- (g[j] == 1) * a[j]*st[i,1]+ (g[j] == 0) * b[j]*st[i,2]
      }
   }
   # priors
   tau<-pow(sigma,-2)
   sigma~dunif(0,50)
   for(j in 1:Ns){
      a[j]~dnorm(0,0.001)
      b[j]~dnorm(0,0.001)
      c[j]~dnorm(0,0.001)
      g[j]~dbern(0.5)
   }
}"

writeLines(modelString1,con="grtHW.txt")
model <- jags.model("grtHW.txt",data=datalist2,n.chains=2)
update(model,n.iter=1000)

sample<-coda.samples(model, c("a","b","c","sigma","Pred", "g"), n.iter=1000)
post<-ggs(sample)
unique(post$Parameter)


# Check a, b, and c for each participant
as<-sapply(1:4,function(s){
  temp<-paste0("a[",s,"]")
  as<-post %>% filter(Parameter==temp) %>% pull(value)
  return(as)
})
a<-apply(as,2,function(s){
  ds<-density(s)
  return(ds$x[which.max(ds$y)])
})
bs<-sapply(1:4,function(s){
  temp<-paste0("b[",s,"]")
  bs<-post %>% filter(Parameter==temp) %>% pull(value)
  return(bs)
})
b<-apply(bs,2,function(s){
  ds<-density(s)
  return(ds$x[which.max(ds$y)])
})
cs<-sapply(1:4,function(s){
  temp<-paste0("c[",s,"]")
  cs<-post %>% filter(Parameter==temp) %>% pull(value)
  return(cs)
})
c<-apply(cs,2,function(s){
  ds<-density(s)
  return(ds$x[which.max(ds$y)])
})
rbind(a,b,c)
sigmas<-post %>% filter(Parameter=="sigma") %>% pull(value)
dsigmas<-density(sigmas)
dsigmas$x[which.max(dsigmas$y)]

# Show GRT predictions for each participant
MResps<-sapply(1:4,function(s){
  Resp<-sapply(1:8,function(i){
    temp<-paste0("Pred[",s,",",i,"]")
    resp<-post %>% filter(Parameter==temp) %>% pull(value)
    dresp<-density(resp)
    return(dresp$x[which.max(dresp$y)])
  })
  return(Resp)
})

# 提取每個參與者的 g 值
g_values <- sapply(1:4, function(k) {
  temp <- paste0("g[", k, "]")
  g_samples <- post %>% filter(Parameter == temp) %>% pull(value)
  # 找到 g 的後驗分布中最可能的值 (0 或 1)
  g_mode <- density(g_samples)$x[which.max(density(g_samples)$y)]
  round(g_mode)
})

# 修正資料框，加入 group 標籤
indiv.dta <- tibble(
  x = rep(sti$x, 8),
  y = rep(sti$y, 8),
  PA = c(c(MResps / 8), c(t(AllResps)) / 8),
  subj = as.factor(rep(rep(1:4, each = 8), 2)),
  cond = rep(c("GRT", "Human"), each = 32),
  group = as.factor(rep(rep(g_values, each = 8), 2)) 
)

# 視覺化，根據群組用填充顏色區分
indiv.dta %>%
  ggplot(aes(x, y, fill = PA)) +
  theme_bw() +
  theme(
    plot.background = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.text = element_text(size = 12, face = "bold"),
    panel.spacing = unit(1, "lines")
  ) +
  geom_raster() +
  geom_rect(
    data = distinct(indiv.dta, subj, group),
    inherit.aes = FALSE,
    aes(
      xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, color = group
    ),
    fill = NA, linewidth =3, alpha = 0.5
  ) +
  scale_color_manual(values = c("red", "green")) + # 使用不同顏色區分分組
  theme(strip.text = element_text(size = 8)) +
  facet_grid(subj ~ cond, labeller = labeller(subj = function(s) {
    paste0("Subject ", s)})) +
  scale_fill_gradient(name = "Predicted A") +
  labs(
    title = "GRT Predictions vs. Human Responses",
  )

# 輸出受試者的分組結果
group_assignment <- tibble(
  Participant = 1:4,
  Group = factor(g_values, labels = c("Group 0", "Group 1"))
)
group_assignment %>%
  knitr::kable(col.names = c("Participant", "Assigned Group"), align = "c")

