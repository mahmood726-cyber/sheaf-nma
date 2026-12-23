import json,time
from concurrent.futures import ThreadPoolExecutor
from net2 import *
H=lambda n:[(0,i) for i in range(1,n)]
k5=[(i,j) for i in range(5) for j in range(i+1,5)]
G={'A star + triangles':(H(9)+[(1,2),(3,4),(5,6)],8),
 'C triangles + long loops':([(0,1),(0,2),(0,3),(1,2),(2,3),(0,4),(4,5),(5,6),(6,0),(0,7),(7,8),(8,9),(9,0)],3),
 'D dense + long loop':(k5+[(0,5),(5,6),(6,1)],9),
 'E complete (6)':([(i,j) for i in range(6) for j in range(i+1,6)],0)}
rng=np.random.default_rng(1); jobs=[]; sd=5000
def add(meta,n,K,**k):
    global sd; sd+=1; jobs.append((meta,n,list(map(int,K)),dict(k,seed=sd)))
for g,(ed,bad) in G.items():
    n=build(ed); un=rng.permutation(([1,1,1,2,3,6]*4)[:n['E']])
    Ks={'2':[2]*n['E'],'3':[3]*n['E'],'5':[5]*n['E'],'10':[10]*n['E'],'uneven':un}
    for kn,K in Ks.items():
        for tau in (0,.1,.2,.4): add(dict(g=g,k=kn,tau=tau,set='null'),n,K,tau=tau,R=20000,Rb=4000,nb=299)
    for kn in ('2','5','uneven'):
        for lab,kw in {'wide SE':dict(slo=.1,shi=.8),'t3 effects':dict(dist=1),'skewed effects':dict(dist=2)}.items():
            add(dict(g=g,k=kn,tau=.3,set='robust',v=lab),n,Ks[kn],tau=.3,R=20000,Rb=4000,nb=299,**kw)
        s=[0.]*n['E']; s[bad]=.8
        for tau in (0,.2):
            add(dict(g=g,k=kn,tau=tau,set='power',v='one'),n,Ks[kn],tau=tau,shift=s,R=20000,Rb=4000,nb=299)
            add(dict(g=g,k=kn,tau=tau,set='power',v='diffuse'),n,Ks[kn],tau=tau,om=.3,R=20000,Rb=4000,nb=299)
x=[x for x in json.load(open('topo.json')) if x['harm']>0][0]; n=build([tuple(e) for e in x['tree']['edges']]); K=x['tree']['k']
for tau in (0,.2,.4): add(dict(g='Social anxiety network',k='actual',tau=tau,set='null'),n,K,tau=tau,R=10000,Rb=1000,nb=199)
add(dict(g='Social anxiety network',k='actual',tau=.2,set='power',v='diffuse'),n,K,tau=.2,om=.3,R=10000,Rb=1000,nb=199)
def go(j):
    m,n,K,k=j; a=run2(n,K,**k); Rb=k['Rb']; r=dict(m,rank=n['B'],dfw=sum(K)-n['E'],m=neff(n))
    r['rej']={x:float(((a[:Rb] if 'boot' in x else a)[:,i]<.05).mean()) for i,x in enumerate(NM)}
    r['rej']['gate']=float(((a[:,4]<.05)&(a[:,7]<.05)).mean()); return r
t=time.time()
with ThreadPoolExecutor(2) as ex: res=list(ex.map(go,jobs))
json.dump(res,open('resfix.json','w')); print(len(res),'cells',round(time.time()-t),'s')
