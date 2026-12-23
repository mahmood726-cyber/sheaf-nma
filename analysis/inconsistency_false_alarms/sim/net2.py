from net import *
NM=['DL_chi','REML_chi','cons_chi','F_HK','F_mHK','F_mult','boot','node_raw','node_bonf','node_bonf_t','node_boot','F_REML','node_cons_bonf','node_cons_raw']
def neff(n):
    """distinct comparisons: edges in series (same cut pair) give identical node-split tests"""
    C=n['C']; reps=[]
    for e in range(n['E']):
        c=C[:,e]
        if abs(c).max()<1e-9: continue
        c=c/np.linalg.norm(c)
        if not any(abs(abs(c@r)-1)<1e-9 for r in reps): reps.append(c)
    return len(reps)
def run2(n,K,shift=None,tau=0,om=0,slo=.15,shi=.45,dist=0,R=20000,Rb=0,nb=0,seed=1,dump=False):
    s=lambda x:' '.join(repr(float(i)) for i in x); shift=[0]*n['E'] if shift is None else shift
    t='\n'.join([f"{n['E']} {n['B']} {neff(n)}",' '.join(str(int(k)) for k in K)]+[s(r) for r in n['C']]+[s(shift),f"{tau} {om} {slo} {shi} {dist} {R} {Rb} {nb} {seed}"])
    o=subprocess.run(['./sim2']+(['d'] if dump else []),input=t.encode(),capture_output=True,check=True)
    a=np.frombuffer(o.stdout,np.float32).reshape(R,-1).astype(float); return (a,o.stderr.decode()) if dump else a
