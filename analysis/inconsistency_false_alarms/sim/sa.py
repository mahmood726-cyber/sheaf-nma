import json,numpy as np
from net import *
R=20000
for x in json.load(open('topo.json')):
    # independent homology check: b1 = E - rank(d1) - rank(d2)
    ed=x['tree']['edges']; G=nx.Graph([tuple(e) for e in ed]); V=list(G); E=[tuple(e) for e in ed]; ix={frozenset(e):(i,e) for i,e in enumerate(E)}
    d1=np.zeros((len(V),len(E)))
    for i,(a,b) in enumerate(E): d1[V.index(a),i]=-1; d1[V.index(b),i]=1
    tr=[c for c in nx.enumerate_all_cliques(G) if len(c)==3]; d2=np.zeros((len(E),max(1,len(tr))))
    for j,t in enumerate(tr):
        for a,b in ((t[0],t[1]),(t[1],t[2]),(t[2],t[0])): i,e=ix[frozenset((a,b))]; d2[i,j]=1 if e==(a,b) else -1
    assert not d2.size or abs(d1@d2).max()<1e-9
    b1=len(E)-np.linalg.matrix_rank(d1)-np.linalg.matrix_rank(d2); assert b1==x['harm'],(x['net'],b1)
print('homology cross-check ok')
x=[x for x in json.load(open('topo.json')) if x['harm']>0][0]; ed=[tuple(e) for e in x['tree']['edges']]; K=x['tree']['k']; n=build(ed); G=nx.Graph(ed)
br={frozenset(b) for b in nx.bridges(G)}
cand=[i for i,e in enumerate(ed) if frozenset(e) not in br and not list(nx.common_neighbors(G,*e))]
tri=[i for i,e in enumerate(ed) if list(nx.common_neighbors(G,*e))]
print(x['net'],'rank',n['B'],'tri',n['T'],'loop edges outside any triangle:',[(ed[i],K[i]) for i in cand])
def tests(o):
    m=int((np.array(n['bdf'])[n['blk']]>0).sum()); return dict(global_=o[:,0],hodge=1-(1-np.minimum(o[:,1],o[:,2]))**2,node=np.minimum(1,o[:,3]*m),harm=o[:,2])
z=[0.]*n['E']; rng=np.random.default_rng(3); tsel=list(rng.choice(tri,20,replace=False))
for est in (2,1):
  o=tests(run(n,K,z,.2,0,R*4,5,est=est)); cr={a:np.quantile(p,.05) for a,p in o.items()}; print('est' if est==1 else 'known','null',{a:round(100*(p<.05).mean(),1) for a,p in o.items()})
  for lab,S in (('long-loop edge',cand),('triangle edge',tsel)):
    acc=[]
    for j,i in enumerate(S):
        s=z.copy(); s[i]=1.0; p=tests(run(n,K,s,.2,0,8000,50+j,est=est)); acc.append({a:(q<=cr[a]).mean()*100 for a,q in p.items()})
    print('  ',lab,'shift 1.0 mean size-adjusted power',{a:round(np.mean([q[a] for q in acc]),1) for a in acc[0]})
  p=tests(run(n,K,z,.2,.3,R,9,est=est)); print('   diffuse .3',{a:round(100*(q<=cr[a]).mean(),1) for a,q in p.items()})
