import numpy as np,subprocess,json
from net import *
nets={'mixed':[(1,2),(1,3),(1,4),(2,3),(3,4),(1,5),(5,6),(6,7),(7,4)],
 'twoblocks':[(1,2),(2,3),(1,3),(3,4),(4,5),(5,6),(6,7),(7,4),(4,6)]}
out=[]
for nm,ed in nets.items():
    n=build(ed); r=subprocess.run(['./sim','d'],input=cfg(n,[1]*n['E'],[.5]+[0]*(n['E']-1),0,0,1,7,est=0).encode(),capture_output=True)
    v=r.stderr.decode().split(); q=v.index('Q'); y=v[1:q]
    open(nm+'.csv','w').write('t1,t2,TE,seTE\n'+''.join(f"T{a},T{b},{float(y[2*i])},{float(y[2*i+1])**.5!r}\n" for i,(a,b) in enumerate(ed)))
    p=np.frombuffer(r.stdout,np.float32)
    print(nm,'rank',n['B'],'tri',n['T'],'Qtot,Qcurl',v[q+1:q+3],'node pmin',v[q+4],'blockQ',v[q+6:],'p',p)
