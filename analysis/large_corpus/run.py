"""Plan fixed before results: sheafnma.adjusted defaults (within-design tau2) unchanged; same studies for both rules;
primary set = networks with closed loops; observed flags compared with expected-by-chance on each network's own design."""
import json,sys,numpy as np,pandas as pd
from itertools import combinations
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0,str(__import__('pathlib').Path(__file__).resolve().parents[2]))
from sheafnma.adjusted import _Model,_studies
from sheafnma.core import build_coboundary
TH=2.6912
def one(n):
    o=dict(network=n['name'],era=n['era'],kind=n['kind'])
    try: st,ex=_studies(n); m=_Model(st)
    except ValueError as e: return dict(o,status=str(e)[:80])
    y=np.concatenate([s['y'] for s in st]); th,tc=m.tau2(y); t2=th if th is not None else (tc or 0.)
    A=[];ed=[]
    for s,sl in zip(st,m.sl):
        for i,j in combinations(range(len(s['arms'])),2):
            c=np.zeros(m.N); c[sl.start+j-1]=1
            if i: c[sl.start+i-1]=-1
            A.append(c); ed.append(dict(treat1=s['arms'][i],treat2=s['arms'][j],se=float(np.sqrt(c@m.S0@c))))
    A=np.array(A);se=np.array([e['se'] for e in ed]); F=build_coboundary(dict(nodes=m.treats,edges=ed)); M=(np.eye(len(se))-F@np.linalg.pinv(F))@(A/se[:,None])
    rng=np.random.default_rng([7,sum(ord(c)*(i+1) for i,c in enumerate(n['name']))])
    o.update(status='ok',treatments=len(m.treats),studies=len(st),multiarm=sum(len(s['arms'])>2 for s in st),excluded=len(ex),df_inc=m.df_inc,df_het=m.df_het,tau=t2**.5,v02=bool(np.abs(M@y).max()>TH))
    for lab,t in (('0',0.),('t',t2)):
        L=np.linalg.cholesky(m.S0+t*m.T); Y=L@rng.standard_normal((m.N,4000)); o['fa_v02_'+lab]=float((np.abs(M@Y).max(0)>TH).mean())
    if m.df_inc>0:
        r=m.tests(y); rc=m.tests(y,'consistency')
        o.update(method=r['local_method'],m=r['n_distinct'],p_global=r.get('p_global'),p_chi2=r.get('p_chi2'),p_raw=float(r['p'].min()),p_adj=float(r['p_adj'].min()),p_adj_cons=float(rc['p_adj'].min()),
                 rawcons=float(rc['p'].min()))
        L=np.linalg.cholesky(m.S0+t2*m.T); k=np.zeros(5); R=500
        for _ in range(R):
            e=L@rng.standard_normal(m.N); a=m.tests(e); b=m.tests(e,'consistency')
            k+=[a['p_adj'].min()<.05,a.get('p_global',1.)<.05,a.get('p_chi2',1.)<.05,b['p_adj'].min()<.05,b['p'].min()<.05]
        o.update(zip(('fa_local','fa_global','fa_chi2','fa_local_cons','fa_rawcons'),k/R))
    return o
if __name__=='__main__':
    N=json.load(open('nets.json'))
    with ProcessPoolExecutor(2) as ex: res=list(ex.map(one,N,chunksize=4))
    pd.DataFrame(res).to_csv('results/network_results.csv',index=False); print(len(res))
