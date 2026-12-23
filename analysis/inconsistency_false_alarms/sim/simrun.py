import numpy as np, json, time
from concurrent.futures import ThreadPoolExecutor
from net import *
R=20000
H=lambda n:[(0,i) for i in range(1,n)]
G={}
G['A star + triangles']=(H(9)+[(1,2),(3,4),(5,6)],8)                      # loops all via hub: rank3 tri3
sq=[(0,1),(1,2),(2,3),(3,0),(0,4),(0,5),(5,6)]; G['B one 4-loop']=(sq,0)       # rank1 harm1
mix=[(0,1),(0,2),(0,3),(1,2),(2,3),(0,4),(4,5),(5,6),(6,0),(0,7),(7,8),(8,9),(9,0)]; G['C 2 triangles + 2 long loops']=(mix,4)
k5=[(i,j) for i in range(5) for j in range(i+1,5)]
G['D dense core (K5) + 1 long loop']=(k5+[(0,5),(5,6),(6,1)],10)               # rank7 tri6 harm1
G['E complete K6']=([(i,j) for i in range(6) for j in range(i+1,6)],0)
nets={}
for nm,(ed,long_e) in G.items():
    n=build(ed); nets[nm]=n; print(nm,n['E'],'rank',n['B'],'tri',n['T'],'harm',n['B']-n['T'],flush=True)
# edge playing 'bad': one in a long loop (harmonic) and one in triangle
bad={'A star + triangles':{'triangle':8},'B one 4-loop':{'long':0},'C 2 triangles + 2 long loops':{'triangle':3,'long':6},
     'D dense core (K5) + 1 long loop':{'triangle':9,'long':11},'E complete K6':{'triangle':0}}
rng=np.random.default_rng(1); real=[1,1,1,2,3,6]
jobs=[]; sd=1000
for g,n in nets.items():
    for kn,K in {'2 per comparison':[2]*n['E'],'5 per comparison':[5]*n['E'],'uneven (1-6)':list(rng.permutation((real*4)[:n['E']]))}.items():
        for tau in (0,.2):
            for est in (1,2):   # 1 = tau2 estimated within design, 2 = tau2 known
                base=dict(g=g,k=kn,tau=tau,est=est,K=[int(x) for x in K])
                def J(kind,eff,sh,om):
                    global sd; sd+=1; jobs.append((dict(base,kind=kind,eff=eff),n,K,sh,tau,om,sd,est))
                z=[0.]*n['E']; J('null',0,z,0)
                for w,e in bad[g].items():
                    for dl in (.4,.8):
                        s=z.copy(); s[e]=dl; J(w,dl,s,0)
                for om in (.15,.3): J('diffuse',om,z,om)
def dotests(o):
    return o
def go(j):
    m,n,K,sh,tau,om,s,est=j; o=run(n,K,sh,tau,om,R*(5 if m['kind']=='null' else 1),s,est=est)
    T,B=n['T'],n['B']; h=B-T; ntest=int((np.array(n['bdf'])[n['blk']]>0).sum()); nb=sum(b>0 for b in n['bdf'])
    p={'DBT':o[:,0],'node':np.minimum(1,o[:,3]*ntest),'path':np.minimum(1,o[:,4]*nb),
       'hodge':(1-(1-np.minimum(o[:,1],o[:,2]))**2) if T and h else o[:,0]}
    p['curl']=o[:,1] if T else np.ones(len(o)); p['harm']=o[:,2] if h else np.ones(len(o)); p['node_raw']=o[:,3]
    return m,p
t=time.time(); crit={}; res=[]
with ThreadPoolExecutor(2) as ex:
    for m,p in ex.map(go,jobs):
        key=(m['g'],m['k'],m['tau'],m['est'])
        if m['kind']=='null': crit[key]={a:np.quantile(x,.05) for a,x in p.items()}
        r=dict(m); r['rej']={a:float((x<.05).mean()) for a,x in p.items()}
        r['adj']={a:float((x<=crit[key][a]).mean()) for a,x in p.items()}; res.append(r)
json.dump(res,open('res.json','w')); print('done',len(res),time.time()-t)
