suppressMessages(library(netmeta)); cat("netmeta",as.character(packageVersion("netmeta")),"\n")
for(f in c("mixed","twoblocks")){ d<-read.csv(paste0(f,".csv")); d$id<-seq_len(nrow(d))
 n<-netmeta(TE,seTE,t1,t2,id,data=d,random=FALSE,common=TRUE,sm="MD")
 cat(f,"Q.inc",format(n$Q.inconsistency,digits=10),"df",n$df.Q.inconsistency,"p",n$pval.Q.inconsistency,"\n")
 ns<-netsplit(n); cat(" min nodesplit p",min(ns$compare.common$p,na.rm=TRUE),"\n")
 np<-try(netpath(n,common=TRUE)); if(!inherits(np,"try-error")) print(str(np,max.level=1,give.attr=FALSE)) }
