import json,itertools
from collections import Counter
from net import *
D=json.load(open('nets.json')); res=[]
for nm,st in D.items():
    st=[sorted(set(a)) for a in st if len(set(a))>1]; cnt=Counter(p for a in st for p in itertools.combinations(a,2))
    G=nx.Graph(list(cnt)); comps=nx.number_connected_components(G); n=build(list(cnt))
    des={tuple(a) for a in st}; df=0
    dbt=sum(len(d)-1 for d in des)-(G.number_of_nodes()-comps)
    deg=sorted((d for _,d in G.degree()),reverse=True)
    res.append(dict(net=nm,T=G.number_of_nodes(),studies=len(st),multi=sum(len(a)>2 for a in st),comps=comps,edges=n['E'],rank=n['B'],tri=n['T'],harm=n['B']-n['T'],dbt=dbt,singles=sum(v==1 for v in cnt.values()),tree=dict(edges=[list(e) for e in cnt],k=list(cnt.values()))))
    r=res[-1]; print(f"{nm:42s} T{r['T']:3d} S{r['studies']:4d} multi{r['multi']:3d} c{comps} E{r['edges']:3d} rank{r['rank']:3d} tri{r['tri']:3d} HARM{r['harm']:2d} dbt{dbt:3d} single-study edges {r['singles']}")
json.dump(res,open('topo.json','w'))
print(len(res),'harm>0:',sum(r['harm']>0 for r in res),'rank>0',sum(r['rank']>0 for r in res),'curl&harm both:',sum(r['harm']>0 and r['tri']>0 for r in res))
