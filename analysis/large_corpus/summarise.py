import pandas as pd,numpy as np
from scipy import stats
d=pd.read_csv('results/network_results.csv'); print(d.status.value_counts().to_string()); d=d[d.status=='ok']
def pb(p):  # Poisson-binomial pmf
    q=np.array([1.]); 
    for x in p: q=np.convolve(q,[1-x,x])
    return q
def row(lab,flag,fa,s):
    x=int(flag.sum()); e=fa.sum(); q=pb(fa); n=len(s); ci=stats.binomtest(x,n).proportion_ci(); print(f"{lab:28s} obs {x:3d}/{n} ({100*x/n:.1f}%, {100*ci.low:.1f}-{100*ci.high:.1f}) expected {e:6.1f} ({100*e/n:.1f}%) 95% range {np.searchsorted(q.cumsum(),.025)}-{np.searchsorted(q.cumsum(),.975)} P(>=obs) {q[x:].sum():.2g}")
def rep(s,t):
    print('\n##',t); print('median treatments',s.treatments.median(),'studies',s.studies.median(),'tau>0',(s.tau>0).mean().round(2))
    row('v0.2 rule (est tau)',s.v02,s.fa_v02_t.values,s); row('v0.2 rule (tau 0)',s.v02,s.fa_v02_0.values,s)
    row('corrected local',s.p_adj<.05,s.fa_local.values,s); g=s[s.p_global.notna()]; row('corrected global',g.p_global<.05,g.fa_global.values,g); row('usual global chi2',g.p_chi2<.05,g.fa_chi2.values,g)
    row('local, consistency tau2',s.p_adj_cons<.05,s.fa_local_cons.values,s); row('uncorrected node-split-like',s.rawcons<.05,s.fa_rawcons.values,s)
L=d[d.df_inc>0]; rep(L,'ALL with loops'); 
for e in L.era.unique(): rep(L[L.era==e],e)
for k in ('binary','continuous','contrast'): rep(L[L.kind==k],k)
T=d[d.df_inc==0]; print('\n## NO LOOPS (inconsistency impossible)'); row('v0.2 rule',T.v02,T.fa_v02_t.values,T)
c=(L.p_adj<.05)|(L.p_global<.05); print('\nany corrected flag',c.sum(),'both',((L.p_adj<.05)&(L.p_global<.05)).sum()); print('v02 vs corrected local\n',pd.crosstab(L.v02,L.p_adj<.05))
print('max fa local/global',L.fa_local.max(),L.fa_global.max(),'share fa_local>.07',(L.fa_local>.07).mean(),(L.fa_global>.07).mean())
print(L[c][['network','era','kind','treatments','studies','df_inc','df_het','tau','p_global','p_adj','p_adj_cons','fa_local']].sort_values('p_adj').round(4).to_string())
