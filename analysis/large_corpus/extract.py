"""Parse public NMA workbooks (Shi et al. repository) into contrast networks. Every exclusion gets a reason."""
import glob,os,re,json,warnings,hashlib
from collections import Counter,defaultdict
from itertools import combinations
import numpy as np, pandas as pd, openpyxl
warnings.filterwarnings('ignore')
RATIO=[]
ROOT=os.environ.get('NMA_DATA','NMA-network-structure-analysis')+'/Empirical data/'
def num(x):
    try:
        v=float(str(x).replace(',','.').strip()); return v if np.isfinite(v) else None
    except: return None
def key(x):
    if x is None or (isinstance(x,float) and np.isnan(x)): return None
    s=str(x).strip(); s=re.sub(r'\.0$','',s); return s or None
def load(f):
    wb=openpyxl.load_workbook(f,data_only=True); ws=wb.worksheets[0]
    for w in wb.worksheets:
        if w.max_row>2 and w.max_column>2: ws=w; break
    rows=list(ws.iter_rows()); 
    hi=next(i for i,r in enumerate(rows) if sum(c.value is not None for c in r)>=3)
    head=[str(c.value).strip().lower() if c.value is not None else '' for c in rows[hi]]
    out=[];struck=0
    for r in rows[hi+1:]:
        vals=[c.value for c in r]
        if all(v is None for v in vals): continue
        if any(c.value is not None and c.font and c.font.strike for c in r[:8]): struck+=1; continue
        out.append(vals)
    return head,out,struck
def parse(f):
    h,rows,struck=load(f); ix={}
    for i,c in enumerate(h):
        if c and c not in ix: ix[c]=i
    g=lambda r,c: r[ix[c]] if c in ix and ix[c]<len(r) else None
    idc=next((c for c in ('id','studyid','study id') if c in ix),None)
    if idc is None: return None,'no study id',struck
    arms=defaultdict(list); con=defaultdict(list); kind=None
    if 't1' in ix and 't2' in ix and 'effect' in ix and 'se' in ix:
        kind='contrast'
        # Ratio scale? CIs symmetric on the log scale but not the natural scale -> take logs, SE from the CI
        lo=[];cc=next((c for c in ('cil','ci l') if c in ix),None);ch=next((c for c in ('cih','ci h') if c in ix),None)
        def ci(r):
            if cc and ch: return num(g(r,cc)),num(g(r,ch))
            if '95% ci' in ix:
                m=re.findall(r'\d+\.?\d*',str(g(r,'95% ci'))); return (float(m[0]),float(m[1])) if len(m)==2 else (None,None)
            return None,None
        nat=[];lg=[]
        for r in rows:
            y=num(g(r,'effect'));a,b=ci(r)
            if None in (y,a,b): continue
            if y>0 and a>0 and b>a: nat.append(abs((a+b)/2-y)/(b-a)); lg.append(abs((np.log(a)+np.log(b))/2-np.log(y))/(np.log(b)-np.log(a)))
            else: lg.append(9.);nat.append(0.)
        ratio=len(nat)>=2 and np.mean(lg)<np.mean(nat) and np.median(lg)<.05
        if ratio: RATIO.append(os.path.basename(f))
        for r in rows:
            if ratio and None not in ci(r) and num(g(r,'effect')):
                a,b=ci(r); s,t1,t2=key(g(r,idc)),key(g(r,'t1')),key(g(r,'t2'))
                if None in (s,t1,t2) or t1==t2 or a<=0 or b<=a: continue
                con[s].append((t1,t2,float(np.log(num(g(r,'effect')))),float((np.log(b)-np.log(a))/3.919928))); continue
            if ratio: continue
            s,a,b,y,se=key(g(r,idc)),key(g(r,'t1')),key(g(r,'t2')),num(g(r,'effect')),num(g(r,'se'))
            if None in (s,a,b,y,se) or se<=0 or a==b: continue
            con[s].append((a,b,y,se))
        if not con: return None,'contrast columns empty',struck
        return ('contrast',dict(con)),None,struck
    long='t' in ix
    if not long and 't1' not in ix: return None,'no treatment columns',struck
    has=lambda c: (c in ix) if long else (c+'1' in ix)
    if has('r') and has('n'): kind='binary'
    elif has('y') and has('n') and (has('sd')): kind='continuous'
    elif has('y') and has('se'): kind='continuous_se'
    elif has('r') and (has('e') or has('time') or has('pt')): return None,'rate data (not analysed)',struck
    else: return None,'no outcome data',struck
    def one(s,get):
        t=key(get('t'))
        if s is None or t is None: return
        if kind=='binary': v=(num(get('r')),num(get('n')))
        elif kind=='continuous': v=(num(get('y')),num(get('sd')),num(get('n')))
        else: v=(num(get('y')),num(get('se')))
        if None in v: return
        arms[s].append((t,)+v)
    for r in rows:
        s=key(g(r,idc))
        if long: one(s,lambda c:g(r,c))
        else:
            for k in range(1,12):
                if f't{k}' in ix: one(s,lambda c:g(r,f'{c}{k}'))
    if not arms: return None,'outcome columns empty',struck
    return (kind,dict(arms)),None,struck
def contrasts(kind,d):
    edges=[];drop=Counter()
    for s,a in d.items():
        if kind=='contrast':
            seen=set();bad=False
            for t1,t2,y,se in a:
                if frozenset((t1,t2)) in seen: bad=True
                seen.add(frozenset((t1,t2)))
            if bad: drop['same contrast twice in a study']+=1; continue
            edges+=[dict(study=s,treat1=t1,treat2=t2,effect=y,se=se) for t1,t2,y,se in a]; continue
        by=defaultdict(list)
        for x in a: by[x[0]].append(x[1:])
        m={}
        for t,v in by.items():
            if kind=='binary':
                r,n=sum(x[0] for x in v),sum(x[1] for x in v); m[t]=(r,n)
            elif kind=='continuous':
                n=sum(x[2] for x in v)
                if n<=0 or any(x[1]<=0 or x[2]<=0 for x in v): m=None; break
                mu=sum(x[0]*x[2] for x in v)/n; var=sum((x[2]-1)*x[1]**2 for x in v)/max(1,n-len(v)); m[t]=(mu,var/n)
            else:
                if any(x[1]<=0 for x in v): m=None; break
                w=[1/x[1]**2 for x in v]; m[t]=(sum(a_*b for a_,b in zip([x[0] for x in v],w))/sum(w),1/sum(w))
        if m is None: drop['non-positive SD or n']+=1; continue
        if len(m)<2: drop['one arm']+=1; continue
        if kind=='binary':
            if any(r<0 or n<=0 or r>n for r,n in m.values()): drop['impossible counts']+=1; continue
            if all(r==0 for r,n in m.values()) or all(r==n for r,n in m.values()): drop['no events or all events']+=1; continue
            c=.5 if any(r==0 or r==n for r,n in m.values()) else 0
            m={t:(np.log((r+c)/(n-r+c)),1/(r+c)+1/(n-r+c)) for t,(r,n) in m.items()}
        for t1,t2 in combinations(sorted(m),2):
            edges.append(dict(study=s,treat1=t1,treat2=t2,effect=m[t2][0]-m[t1][0],se=float(np.sqrt(m[t1][1]+m[t2][1]))))
    return edges,drop
def main():
    nets=[];log=[];seen={}
    for era,g in (('2000-2019',ROOT+'old_database/raw/*'),('2023',ROOT+'raw/*')):
        for f in sorted(glob.glob(g)):
            nm=os.path.basename(f).split('_dataset')[0].rsplit('.',1)[0]
            try: d,why,struck=parse(f)
            except Exception as e: log.append((era,nm,'unreadable: '+type(e).__name__+' '+str(e)[:60],0)); continue
            if why: log.append((era,nm,why,struck)); continue
            e,drop=contrasts(*d)
            if not e: log.append((era,nm,'no usable studies',struck)); continue
            # largest connected component
            adj=defaultdict(set)
            for x in e: adj[x['treat1']].add(x['treat2']); adj[x['treat2']].add(x['treat1'])
            comps=[];left=set(adj)
            while left:
                st=[left.pop()];c=set(st)
                while st:
                    for v in adj[st.pop()]:
                        if v not in c: c.add(v);st.append(v);left.discard(v)
                comps.append(c)
            big=max(comps,key=len); e=[x for x in e if x['treat1'] in big]
            sig=hashlib.md5(json.dumps(sorted((round(abs(x['effect']),5),round(x['se'],5)) for x in e)).encode()).hexdigest()
            if sig in seen: log.append((era,nm,'duplicate of '+seen[sig],struck)); continue
            seen[sig]=nm
            nets.append(dict(era=era,name=nm,kind=d[0],nodes=sorted(big),edges=e,dropped=dict(drop),components=len(comps),struck=struck)); log.append((era,nm,'extracted',struck))
    json.dump(nets,open('nets.json','w')); pd.DataFrame(log,columns=['era','network','status','struck_rows']).to_csv('results/extraction_log.csv',index=False)
    L=pd.DataFrame(log,columns=['era','network','status','struck']); L['s']=L.status.str.replace(r'duplicate of.*','duplicate',regex=True).str.slice(0,45); print(L.groupby(['era','s']).size()); print(L[L.struck>0])
    print(Counter((n['era'],n['kind']) for n in nets)); print('dropped studies',sum((Counter(n['dropped']) for n in nets),Counter()))
    print('converted from ratio scale:',RATIO)
    # sanity: scale problems
    for n in nets:
        ef=[abs(x['effect']) for x in n['edges']]
        if n['kind']=='binary' and max(ef)>9 : print('large logOR',n['name'],max(ef))
        if n['kind']=='contrast' and min(x['effect'] for x in n['edges'])>0.05 and len(n['edges'])>8: print('all-positive contrasts (ratio scale?)',n['name'],[round(x['effect'],2) for x in n['edges']][:8])
main()
