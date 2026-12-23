suppressMessages(library(netmeta))
for(f in c("mixed","twoblocks")){ d<-read.csv(paste0(f,".csv")); d$id<-seq_len(nrow(d))
 n<-netmeta(TE,seTE,t1,t2,id,data=d,random=FALSE,common=TRUE,sm="MD"); cm<-combn(n$trts,2)
 for(i in seq_len(ncol(cm))){ np<-try(netpath(n,node1=cm[1,i],node2=cm[2,i],random=FALSE),silent=TRUE)
  if(inherits(np,"try-error")) cat(f,cm[,i],"error/no paths\n") else cat(f,cm[,i],"Qpath",format(np$results$Q[1],digits=10),"df",np$results$df[1],"| global",format(n$Q.inconsistency,digits=10),n$df.Q.inconsistency,"\n")}}
