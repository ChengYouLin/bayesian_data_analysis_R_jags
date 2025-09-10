# Suppose possible theta values are a vector of numbers from 0.1 to 0.9 with interval size as 0.1
theta<-seq(0.1,0.9,0.1)
# Prior of theta in model 1
prior1<-dbeta(theta,1,1)
# Prior of theta in model 2
prior2<-dbeta(theta,50,50)
# Marginal likelihoods
M1<-sapply(0:10,function(x){
     ls<-sapply(1:length(theta),function(y)dbinom(x,10,theta[y])*prior1[y])
     return(ls)
})
M2<-sapply(0:10,function(x){
  ls<-sapply(1:length(theta),function(y)dbinom(x,10,theta[y])*prior2[y])
  return(ls)
})
# As the marginal likelihood of a model is the evidence for this model to predict the data, 
# evidence of M2 over evidence of M1 can be the index of the superiority of M2.
# For a clear demonstration, we plot the log of the superiority of M2 for each possible time of head.
# In this circumstance, when the log of evidence ratio is 0, that means these two models are equally
# good.
# The below figure clearly shows that M2 outperforms M1 for head times 3, 4, 5, 6, and 7, but not for 
# the cases with extreme head times. That is also true that M1 is not always favored, 
# although it has a relatively flexible hypothesis for the prarameter (i.e., theta).
library(dplyr)
library(ggplot2)
data<-tibble(x=0:10,y=log(colSums(M2)/colSums(M1)))
data %>% ggplot(aes(x,y))+geom_point(shape=1)+geom_line()+
  geom_hline(yintercept=0,lty=2,color="red")
