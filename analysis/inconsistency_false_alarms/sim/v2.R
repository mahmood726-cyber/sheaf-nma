suppressMessages({library(netmeta);library(metafor)}); d<-read.csv("v2.csv"); options(digits=10)
n<-netmeta(TE,seTE,t1,t2,id,data=d,sm="MD",common=TRUE,random=TRUE); cat("consistency tau2 DL",n$tau^2,"\n"); dd<-decomp.design(n); print(dd$Q.inc.random)
d$des<-paste(d$t1,d$t2); r<-rma(TE,sei=seTE,mods=~des-1,data=d,method="REML",control=list(threshold=1e-10)); cat("REML within",r$tau2,"DL within",rma(TE,sei=seTE,mods=~des-1,data=d,method="DL")$tau2,"\n")
