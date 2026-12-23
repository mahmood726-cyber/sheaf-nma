import json,numpy as np
r=json.load(open('resfix.json')); T=list(r[0]['rej'])
def tab(sel,lab):
    s=[x for x in r if sel(x)]; print(f"\n{lab} (n={len(s)})")
    for t in T: v=[100*x['rej'][t] for x in s]; print(f"  {t:15s} mean{np.mean(v):6.1f} min{min(v):6.1f} max{max(v):6.1f}  share>6%: {np.mean(np.array(v)>6):.2f}")
S=lambda x:x['g'][0]!='S'
tab(lambda x:x['set']=='null' and S(x),'NULL all'); tab(lambda x:x['set']=='null' and S(x) and x['tau']==.0,'NULL tau 0')
tab(lambda x:x['set']=='null' and S(x) and x['k'] in('2','uneven') and x['tau']>0,'NULL few studies tau>0')
for v in ('wide SE','t3 effects','skewed effects'): tab(lambda x:x.get('v')==v,'ROBUST '+v)
print()
for x in r:
    if x['set']=='power' or not S(x): print(x['g'][:10],x['k'],x['tau'],x['set'],x.get('v',''),x['rank'],x['dfw'],{t:round(100*x['rej'][t],1) for t in ('DL_chi','cons_chi','F_HK','F_mHK','F_mult','boot','node_bonf','node_bonf_t','node_boot','node_cons_bonf','gate')})
