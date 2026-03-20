#########################################
#########################################
# GDHT: Bayesian reanalysis - predictions
#########################################
#########################################

rm(list=ls())
library(tidyverse)
library(bayesmeta)
library(metafor)
library(ggrepel)
library(meta)
library(compareGroups)
options(scipen=9999)

setwd("T:/Research KAS/M. Huber/BAYESIAN REANALYSIS GOAL DIRECTED/predictive")

# outcomes
vars = c(
  "Mortality",
  "Sepsis",
  "Pneumonia",
  "UTI",
  "Ileus",
  "Reoperation",
  "Complications",
  "SSI",
  "AKI"
)

########################
########################
# Characteristics
########################
########################

df.trials <- data.frame()
for (variable in vars[1:length(vars)]){
  rm(df)
  df <- readxl::read_excel("T:/Research KAS/M. Huber/BAYESIAN REANALYSIS GOAL DIRECTED/lancetdata/data_gdht_20june2025.xlsx",sheet = variable)
  df.trials <- rbind(
    df.trials,
    df
  )
}
df.rcts <- df %>% 
  mutate(N = total.e+total.c) %>% 
  select(id,N) %>% 
  na.omit() %>% 
  unique()

createTable(
  compareGroups(~.,data=df.rcts)
)

########################
########################
# Figure 1: Illustration
# SSI
########################
########################
set.seed(335235)
variable = "Sepsis"
df.results <- data.frame()
rm(df)
df <- readxl::read_excel("T:/Research KAS/M. Huber/BAYESIAN REANALYSIS GOAL DIRECTED/lancetdata/data_gdht_20june2025.xlsx",sheet = variable)
df <- df %>% 
    transmute(
      id,
      n.control = total.c,
      n.treatment = total.e,
      control.event      = n.c,
      control.nonevent   = total.c-n.c,
      treatment.event    = n.e,
      treatment.nonevent = total.e-n.e
    ) %>% 
    mutate(
      n = control.event+control.nonevent+treatment.event+treatment.nonevent
    )
  
control.max   = df$n.control %>% max()
treatment.max = df$n.treatment %>% max()
trial.max=df$id[df$n.control==control.max]
df.new <- data.frame()
for (study in 1:nrow(df)){
      df.study <- df[study,]
      # single trial
      control.update = c(rep(1,df.study$control.event),rep(0,df.study$control.nonevent))
      while (length(control.update)<=(control.max-1)){
        control.update <- c(control.update,rbinom(1,1,p=rbeta(1,1+sum(control.update==1),1+sum(control.update==0))))
      }
      treatment.update = c(rep(1,df.study$treatment.event),rep(0,df.study$treatment.nonevent))
      while (length(treatment.update)<=(treatment.max-1)){
        treatment.update <- c(treatment.update,rbinom(1,1,p=rbeta(1,1+sum(treatment.update==1),1+sum(treatment.update==0))))
      }
      df.studynew         = data.frame(id=NA_character_,n.e=NA,total.e=NA,n.c=NA,total.c=NA,max.N=NA)
      df.studynew$n.e     <- sum(treatment.update)
      df.studynew$total.e <- length(treatment.update)
      df.studynew$n.c     <- sum(control.update)
      df.studynew$total.c <- length(control.update)
      df.studynew$id      <- df.study$id
      df.studynew$max.N   <- control.max+treatment.max
      
      df.new <- rbind(
        df.new,
        df.studynew
      )
}
df.new <- df.new %>% 
  mutate(
    id = case_when(
      id=="Wu 2024"~paste0("Sandham 2003 (original)"),
      TRUE~paste0(id, " (predicted)")
    )
  )

meta.freq = metabin(data=df.new,event.e = n.e, n.e = total.e, 
        event.c = n.c, n.c = total.c, studlab = id,
        method = "Inverse", sm = "OR",random = T,common=F,prediction=T)

meta.freq.fig1 <- meta.freq
png(file='figure1.png',res=300,width=1.1*2800,height=0.96*2400) # Open PNG device with specific file name
forest(meta.freq,layout = "RevMan5",sortvar = TE,)
dev.off() 


##########
##########
# Figure 2
##########
##########

df.results <- data.frame()
n = 1;
for (variable in vars[1:length(vars)]){
  print(variable)
  rm(df)
  df <- readxl::read_excel("T:/Research KAS/M. Huber/BAYESIAN REANALYSIS GOAL DIRECTED/lancetdata/data_gdht_20june2025.xlsx",sheet = variable)
  df <- df %>% 
    transmute(
      id,
      n.control = total.c,
      n.treatment = total.e,
      control.event      = n.c,
      control.nonevent   = total.c-n.c,
      treatment.event    = n.e,
      treatment.nonevent = total.e-n.e
      ) %>% 
    mutate(
      n = control.event+control.nonevent+treatment.event+treatment.nonevent
    )
  
  n.ens = 1e4
  control.max   = df$n.control %>% max()
  treatment.max = df$n.treatment %>% max()
  trial.max=df$id[df$n.control==control.max]
  for (ens in 1:n.ens){
  print(paste0(variable," : ",ens))
  df.new <- data.frame()
  for (study in 1:nrow(df)){
    df.study <- df[study,]
    # single trial
    control.update = c(rep(1,df.study$control.event),rep(0,df.study$control.nonevent))
    while (length(control.update)<=(control.max-1)){
      control.update <- c(control.update,rbinom(1,1,p=rbeta(1,1+sum(control.update==1),1+sum(control.update==0))))
    }
    treatment.update = c(rep(1,df.study$treatment.event),rep(0,df.study$treatment.nonevent))
    while (length(treatment.update)<=(treatment.max-1)){
      treatment.update <- c(treatment.update,rbinom(1,1,p=rbeta(1,1+sum(treatment.update==1),1+sum(treatment.update==0))))
    }
   df.studynew         = data.frame(id=NA_character_,n.e=NA,total.e=NA,n.c=NA,total.c=NA,max.N=NA)
   df.studynew$n.e     <- sum(treatment.update)
   df.studynew$total.e <- length(treatment.update)
   df.studynew$n.c     <- sum(control.update)
   df.studynew$total.c <- length(control.update)
   df.studynew$id      <- df.study$id
   df.studynew$max.N   <- control.max+treatment.max
   
   df.new <- rbind(
     df.new,
     df.studynew
   )
  }
  # df.es      <- escalc(measure="OR",ai=n.e, n1i=total.e,ci=n.c, n2i=total.c,slab=id,  data=df.new)
  # meta.freq  <- rma.uni(df.es, method="EB", knha=TRUE)
  meta.freq = metabin(data=df.new,event.e = n.e, n.e = total.e, 
                      event.c = n.c, n.c = total.c, studlab = id,
                      method = "Inverse", sm = "OR",random = T,common=F,prediction=T)
  df.results <- rbind(
    df.results,
    data.frame(
      outcome = variable,
      ens,
      or = meta.freq$TE.random %>% exp(),
      p = meta.freq$pval.random,
      trial.max,
      N = control.max+treatment.max))
  }
  save.image(file = "17mar2026.RData")
}

save.image(file = "17mar2026.RData")

# compute original P values

df.results.orig <- data.frame()
n = 1;
for (variable in vars[1:length(vars)]){
  print(variable)
  rm(df,df.es)
  df        <- readxl::read_excel("T:/Research KAS/M. Huber/BAYESIAN REANALYSIS GOAL DIRECTED/lancetdata/data_gdht_20june2025.xlsx",sheet = variable)
  # df.es     <- escalc(measure="OR",ai=n.e, n1i=total.e,ci=n.c, n2i=total.c,slab=id,  data=df)
  # meta.freq <- rma.uni(df.es, method="EB", knha=TRUE)
  meta.freq = metabin(data=df,event.e = n.e, n.e = total.e, 
                      event.c = n.c, n.c = total.c, studlab = id,
                      method = "Inverse", sm = "OR",random = T,common=F,prediction=T)
  df.results.orig <- rbind(
    df.results.orig,
      data.frame(
        outcome = variable,
        ens=1,
        or.orig = meta.freq$TE.random %>% exp(),
        p.orig = meta.freq$pval.random))
}

df.results.orig <- df.results.orig %>% 
  arrange(p.orig)
order.names <- df.results.orig$outcome
df.results.orig <- df.results.orig %>% 
  mutate(outcome=factor(outcome,levels = order.names))

df.size <- df.results %>% 
  select(outcome,N,trial.max) %>% 
  unique() %>% 
  mutate(outcome=factor(outcome,levels = order.names)) %>% 
  mutate(N=paste0("N:",N,"\n",trial.max))
  
fig2A <- df.results %>% 
  group_by(outcome) %>% 
  summarise(
    mymedian = median(or,na.rm=T),
    mylower  = quantile(or,c(0.025),na.rm=T),
    myupper  = quantile(or,c(1-0.025),na.rm=T)) %>% 
  mutate(outcome=factor(outcome,levels = order.names)) %>% 
  ggplot(aes(x=outcome,y=mymedian,ymin=mylower,ymax=myupper,color=outcome,fill=outcome))+
  geom_hline(yintercept=1,linetype="dashed",color="black")+
  geom_point(size=4)+
  geom_errorbar(width=0.2)+
  scale_y_continuous(limits = c(0.45,1.3),n.breaks = 10)+
  theme_bw()+
  ggsci::scale_color_npg()+
  geom_point(data=df.results.orig,aes(x=outcome,y=or.orig,ymin=NA,ymax=NA),size=4,color="black",shape=18,fill="black")+
  theme(
    text = element_text(size=16),
    legend.position = "none"
  )+
  geom_point(aes(x=6.5-1,y=0.47,ymin=NA,ymax=NA),size=4,color="black",shape=18,fill="black")+
   annotate(geom="text", x=8-0.9, y=0.47, label="Odds ratio based on original data",color="black",size=5)+
  xlab("Outcome")+
  ylab("Odds ratio\n(predicted trials with equal sample size)")+
  geom_text(
    data=df.size,aes(x=outcome,y=1.25,ymin=NA,ymax=NA,color=outcome,label=N),size=3.4
  )


fig2B <- df.results %>% 
  group_by(outcome) %>% 
  summarise(
    mymedian = median(p,na.rm=T),
    mylower  = quantile(p,c(0.025),na.rm=T),
    myupper  = quantile(p,c(1-0.025),na.rm=T)) %>% 
  mutate(outcome=factor(outcome,levels = order.names)) %>% 
  ggplot(aes(x=outcome,y=mymedian,ymin=mylower,ymax=myupper,color=outcome,fill=outcome))+
  geom_hline(yintercept=0.05,linetype="dashed",color="black")+
  geom_point(size=4)+
  geom_errorbar(width=0.2)+
  scale_y_log10(
    breaks = c(0.000001,0.00001,0.0001,0.001,0.01,0.05,0.1,0.2,0.5,1),
    labels = c("0.000001","0.00001","0.0001","0.001","0.01","0.05","0.1","0.2","0.5","1"))+
  theme_bw()+
  ggsci::scale_color_npg()+
  geom_point(data=df.results.orig,aes(x=outcome,y=p.orig,ymin=NA,ymax=NA),size=4,color="black",shape=18,fill="black")+
  theme(
    text = element_text(size=16),
    legend.position = "none"
  )+
  geom_point(aes(x=6.5,y=0.0001,ymin=NA,ymax=NA),size=4,color="black",shape=18,fill="black")+
  annotate(geom="text", x=8, y=0.0001, label="P-value based on original data",color="black",size=5)+
  xlab("Outcome")+
  ylab("P-value\n(predicted trials with equal sample size)")+
  geom_text(
    data=df.size,aes(x=outcome,y=4,ymin=NA,ymax=NA,color=outcome,label=N),size=3.4
  )

cowplot::plot_grid(
  fig2A,
  fig2B,
  labels = c("A","B"),
  align="v",
  nrow=2
)
  
ggsave("figure2.png",dpi=600,width=10.8,height=9)

#######################
# values for manuscript
#######################

rm(df)
df <- readxl::read_excel("T:/Research KAS/M. Huber/BAYESIAN REANALYSIS GOAL DIRECTED/lancetdata/data_gdht_20june2025.xlsx",sheet = "Sepsis")
df %>% 
  mutate(
    n = total.e+total.c
  ) %>% 
  summarise(
    mymin = min(n),
    mymax = max(n)
  )

meta.freq.fig1$pval.random

df <- readxl::read_excel("T:/Research KAS/M. Huber/BAYESIAN REANALYSIS GOAL DIRECTED/lancetdata/data_gdht_20june2025.xlsx",sheet = "Sepsis")
meta.freq.orig = metabin(data=df,event.e = n.e, n.e = total.e, 
                    event.c = n.c, n.c = total.c, studlab = id,
                    method = "Inverse", sm = "OR",random = T,common=F,prediction=T)

meta.freq.orig$pval.random
plot()
    
########################
# comparison of CI-width
########################

df.results.ci <- data.frame()
n = 1;
for (variable in vars[1:length(vars)]){
  print(variable)
  rm(df)
  df <- readxl::read_excel("T:/Research KAS/M. Huber/BAYESIAN REANALYSIS GOAL DIRECTED/lancetdata/data_gdht_20june2025.xlsx",sheet = variable)
  df <- df %>% 
    transmute(
      id,
      n.control = total.c,
      n.treatment = total.e,
      control.event      = n.c,
      control.nonevent   = total.c-n.c,
      treatment.event    = n.e,
      treatment.nonevent = total.e-n.e
    ) %>% 
    mutate(
      n = control.event+control.nonevent+treatment.event+treatment.nonevent
    )
  
  n.ens = 1e2
  control.max   = df$n.control %>% max()
  treatment.max = df$n.treatment %>% max()
  trial.max=df$id[df$n.control==control.max]
  for (ens in 1:n.ens){
    print(paste0(variable," : ",ens))
    df.new <- data.frame()
    for (study in 1:nrow(df)){
      df.study <- df[study,]
      # single trial
      control.update = c(rep(1,df.study$control.event),rep(0,df.study$control.nonevent))
      while (length(control.update)<=(control.max-1)){
        control.update <- c(control.update,rbinom(1,1,p=rbeta(1,1+sum(control.update==1),1+sum(control.update==0))))
      }
      treatment.update = c(rep(1,df.study$treatment.event),rep(0,df.study$treatment.nonevent))
      while (length(treatment.update)<=(treatment.max-1)){
        treatment.update <- c(treatment.update,rbinom(1,1,p=rbeta(1,1+sum(treatment.update==1),1+sum(treatment.update==0))))
      }
      df.studynew         = data.frame(id=NA_character_,n.e=NA,total.e=NA,n.c=NA,total.c=NA,max.N=NA)
      df.studynew$n.e     <- sum(treatment.update)
      df.studynew$total.e <- length(treatment.update)
      df.studynew$n.c     <- sum(control.update)
      df.studynew$total.c <- length(control.update)
      df.studynew$id      <- df.study$id
      df.studynew$max.N   <- control.max+treatment.max
      
      df.new <- rbind(
        df.new,
        df.studynew
      )
    }
    # df.es      <- escalc(measure="OR",ai=n.e, n1i=total.e,ci=n.c, n2i=total.c,slab=id,  data=df.new)
    # meta.freq  <- rma.uni(df.es, method="EB", knha=TRUE)
    meta.freq = metabin(data=df.new,event.e = n.e, n.e = total.e, 
                        event.c = n.c, n.c = total.c, studlab = id,
                        method = "Inverse", sm = "OR",random = T,common=F,prediction=T)
    df.results.ci <- rbind(
      df.results.ci,
      data.frame(
        ci.width = meta.freq$upper.random-meta.freq$lower.random,
        outcome = variable,
        ens,
        or = meta.freq$TE.random %>% exp(),
        p = meta.freq$pval.random,
        trial.max,
        N = control.max+treatment.max))
  }
}

df.results.orig.width <- data.frame()
n = 1;
for (variable in vars[1:length(vars)]){
  print(variable)
  rm(df,df.es)
  df        <- readxl::read_excel("T:/Research KAS/M. Huber/BAYESIAN REANALYSIS GOAL DIRECTED/lancetdata/data_gdht_20june2025.xlsx",sheet = variable)
  # df.es     <- escalc(measure="OR",ai=n.e, n1i=total.e,ci=n.c, n2i=total.c,slab=id,  data=df)
  # meta.freq <- rma.uni(df.es, method="EB", knha=TRUE)
  meta.freq = metabin(data=df,event.e = n.e, n.e = total.e, 
                      event.c = n.c, n.c = total.c, studlab = id,
                      method = "Inverse", sm = "OR",random = T,common=F,prediction=T)
  df.results.orig.width <- rbind(
    df.results.orig.width,
    data.frame(
      ci.width = meta.freq$upper.random-meta.freq$lower.random,
      outcome = variable,
      ens=1,
      or.orig = meta.freq$TE.random %>% exp(),
      p.orig = meta.freq$pval.random))
}

df.results.ci %>% 
  group_by(outcome) %>% 
  summarise(
    mean.width = mean(ci.width)) %>% 
  full_join(df.results.orig.width) %>% 
  ggplot(aes(x=ci.width,y=mean.width,color=outcome))+
  geom_point()+
  geom_abline(slope=1)

    