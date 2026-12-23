from net2 import *; import time
ed=[(0,1),(0,2),(0,3),(1,2),(2,3),(0,4),(4,5),(5,0)]; n=build(ed); K=[3,2,1,4,2,1,2,3]
a,e=run2(n,K,tau=.35,R=1,seed=11,dump=True); print(e.split('DATA')[0]); d=e.split('DATA')[1].split(); f=open('v2.csv','w'); f.write('id,t1,t2,TE,seTE\n')
for i in range(0,len(d),3): f.write(f"{i//3},T{ed[int(d[i])][0]},T{ed[int(d[i])][1]},{d[i+1]},{d[i+2]}\n")
f.close(); print(dict(zip(NM,a[0].round(6))),'neff',neff(n))
