### date- 28july, 2024 ###modified
est_para_values = matrix(0,nrow = 2000, ncol = 5)
for (l in 1:2000)
{
  
  
p=0.2
q=0.3
d_true=0.2
bet=7    #shape
thet=3    #scale

para_True=c(p,q,d_true,bet,thet)
para_True

#Generates a sample of size n using for loop
n=300

xv=c()   # to store the generated values of the variable x

for(i in 1:n)
{
  z=rbinom(1,1,p)
  if(z==1)
  {
    x=0
  }
  if(z==0)
  {
    z=rbinom(1,1,q/(1-p))  ### check is it q or something else 
    if(z==1)
    {
      x=runif(1,0.00000000001,d_true)
    }
    if(z==0)
    {
      x=rgamma(1,shape = bet, scale = thet)
    }
  }
  xv[i]=x;
}
xv
summary(xv)
hist(xv)

hist(xv, breaks=seq(0, 53, by=0.1), 
     main="Histogram with Bin Width = 1", 
     xlab="Value", 
     ylab="Frequency", 
     col="skyblue", 
     border="black")

plot(density(xv))  #density plot of the sample
summary(xv)   #summary about the generated sample

####### estimation of p ####
zeros = xv[which(xv==0)]
p_est = length(zeros)/n
p_est   

######## non-zero values #######
xv_nozero = xv[which(xv>0)]
xv_nozero
hist(xv_nozero)
hist(xv_nozero, breaks = 100)
# Convert xv to matrix format with 1 column
xv_matrix <- matrix(xv_nozero, ncol = 1)  
xv_matrix

####### using deviance statistics #######
dv0=0.01;
n1=sum(xv_nozero<=dv0);
n1
while(n1==0)
{
  dv0=dv0+0.001;
  n1=sum(xv_nozero<=dv0);
}

dv=seq(dv0,1,by=0.01)
dv
bfdv=c()
lb1=c(0,0,0);  #mixture
ub1=c(1-p_est,Inf,Inf);
lb0=c(0,0);   #gamma
ub0=c(Inf,Inf);

gamma_pdf=function(x,para)  #pdf of gamma para=[beta,theta]
{
  t=dgamma(x, shape = para[1], scale = para[2] )
  return(t)
}

for(j in 1:length(dv))
{
  d=dv[j];
  n1=sum(xv_nozero<=d);
  log_lik1=function(param)  #param=(q,bet,thet)
  { 
    tt=-999999;
    p=p_est;
    q=param[1];  
    para=param[2:3];     #why is it taking 5 and 2??
    if(prod(para>0)==1)
    {
      sm=0;
      #sm1=0;
      sm2=0;
      for(i in 1:length(xv_matrix))
      { 
        sm2=0;
        xvt=xv_matrix[i];
        smt=(1-p-q)/(1-p)*gamma_pdf(xvt, para);
        # if(xvt==0){
        #   sm1=sm1+p
        # }
        if(xvt < d)
        {
          sm2=sm2+q/(d*(1-p));
          #sm2=q/(d*(1-p));
        }
        sm=sm+log(smt+sm2);
      }
      if(is.finite(sm)==1)
      {
        tt=sm;
      }
    }
    return(-tt);
  }
  mle1=optim(c(0.2,5,3),log_lik1,method = c("L-BFGS-B"),lower = lb1, upper = ub1, hessian=T)
  mle1
  
  log_lik0=function(param)  #param=(bet,thet)
  { 
    tt0=-999999;
    ss0=0;
    bet=param[1];
    thet=param[2];
    for(i in 1:n)
    {
      ss0=ss0+dgamma(xv[i],bet,thet,log=T);
    }
    if(is.finite(ss0))
    {
      tt0=-ss0;
    }
    return(-tt0);
  }
  mle0=optim(c(9,1),log_lik0,method = c("L-BFGS-B"),lower = lb0, upper = ub0, hessian=T)
  mle0
  
  bfdv[j]=-2*(mle1$value-mle0$value)
}  

bfdv
#dv
mxi=(1:length(bfdv))[bfdv==max(bfdv)];
mxi
dv[which(bfdv==max(bfdv))]

d_est=dv[mxi];
print(d_est)
bfdv[mxi];

##################
#### estimation of q,bet,theta #####
##################
#### estimation of q, bet, thet --- part 5(2)

n=length(xv)
gamma_pdf=function(x,paraa)  #pdf of gamma para=[beta,theta]
{
  t=dgamma(x, shape = paraa[1], scale = paraa[2] )
  return(t)
}
#xtv0=3
#btv0=c(1,2)
#gamma_pdf(xtv0,btv0)

llf=function(paraa)   #####log likelihood paraa=(q,bet,thet)
{   
  para_gamma=paraa[2:3];
  d=d_est;
  p=p_est;
  q=paraa[1];
  tt=-9999999;
  if(prod(para_gamma>0)==1)
  {
    sm=0;
    sm1=0;
    sm2=0;
    for(i in 1:n)
    {
      sm1=0
      sm2=0
      xvt=xv[i];
      smt=(1-p-q)*gamma_pdf(xvt, para_gamma);
      if(xvt==0){
        sm1=sm1+p
      }
      if(xvt>0 && xvt <d)
      {
        sm2=sm2+q/d;
      }
      sm=sm+log(smt+sm1+sm2);
    }
    if(is.finite(sm)==1)
    {
      tt=sm;
    }
  }
  return(-tt);
}

llf(c(0.1,8,2))

low0=c(0,0,0)
upp0=c(1-p_est,Inf,Inf)

# minv=9999999;
# minb=1:6;
# nnn=5;

betainit0=c(0.3,6,2);   #initial (q,bet,thet) 
optllf=optim(betainit0,llf,method = c("L-BFGS-B"),lower = low0, upper = upp0,hessian=T)
optllf

est_para_values[l,] = c(d_est,p_est,optllf$par)
print(est_para_values[l,])
}
#######################################################################

#mean
est_para = c()
for (i in 1:5) 
{
  est_para[i] = mean(est_para_values[,i])
}
est_para

#standard error
est_para_se = c()
for (i in 1:5) 
{
  est_para_se[i] = sqrt(var(est_para_values[,i]))
}
est_para_se

##### para_true = c(p,q,d,bet,thet) 
##### est_para_values = c(d_est,p_est,q,bet,thet)
#######
#### define -> true_parameter = c(d,p,q,bet,thet)

true_parameter = c(0.2,0.2,0.3,7,3)
true_parameter
#bias
est_para_bias = c()
for(i in 1:5)
{
  # bias = avg(p_est) - p
  est_para_bias[i] = est_para[i] - true_parameter[i] 
}
est_para_bias

#mse
est_para_mse = c()
for( i in 1:5)
{
  # mse = mean((p_est - p)^2)
  est_para_mse[i] = mean ((est_para_values[,i]- (true_parameter[i]))^2)
}
est_para_mse

# # confidence interval
# #0.025 -> 50th value
# est_para_conf1 = c()
# for(i in 1:5)
# {
#   est_para_conf1[i] = est_para_values[50,i]
# }
# est_para_conf1
# #0.975 -> 1955th value
# est_para_conf2 = c()
# for(i in 1:5)
# {
#   est_para_conf2[i] = est_para_values[1955,i]
# }
# est_para_conf2

# ###confidence intervals
# quan = c()
# for (i in 1:5)
# {
#    quan[i] = quantile(est_para_values[,i], probs = c(0.025,0.975))
# }
# quan

###confidence intervals
# Assuming est_para_values has 5 columns
quan <- matrix(NA, nrow = 2, ncol = 5)  # Pre-allocate a matrix for quantiles

for (i in 1:5) {
  quan[, i] <- quantile(est_para_values[, i], probs = c(0.025, 0.975))
}

quan

min(est_para_values[,1])
max(est_para_values[,1])

