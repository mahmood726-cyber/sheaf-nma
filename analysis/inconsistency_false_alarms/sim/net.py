import numpy as np, networkx as nx, itertools, subprocess
def build(edges):
    """edges: list (a,b). Cycle basis with triangle-generated rows first; blocks."""
    G=nx.Graph(); G.add_edges_from(edges); idx={}
    for i,(a,b) in enumerate(edges): idx[(a,b)]=(i,1); idx[(b,a)]=(i,-1)
    E=len(edges); rows=[]
    def vec(cyc):
        v=np.zeros(E)
        for a,b in zip(cyc,cyc[1:]+cyc[:1]): i,s=idx[(a,b)]; v[i]+=s
        return v
    def add(v):
        if np.linalg.matrix_rank(np.array(rows+[v]))>len(rows): rows.append(v)
    for t in [c for c in nx.enumerate_all_cliques(G) if len(c)==3]: add(vec(t))
    T=len(rows)
    for c in nx.cycle_basis(G): add(vec(c))
    B=len(rows); assert B==E-G.number_of_nodes()+nx.number_connected_components(G)
    blk=np.zeros(E,int); bdf=[]
    for l,es in enumerate(nx.biconnected_component_edges(G)):
        es=list(es)
        for a,b in es: blk[idx[(a,b)][0]]=l
        bdf.append(len(es)-len({x for e in es for x in e})+1)
    return dict(edges=edges,E=E,B=B,T=T,C=np.array(rows).reshape(B,E),blk=blk,bdf=bdf)
def cfg(n,K,shift,tau,om,R,seed,est=1,slo=.15,shi=.45):
    f=lambda x:' '.join(repr(float(i)) if isinstance(i,(float,np.floating)) else str(int(i)) for i in x)
    return '\n'.join([f"{n['E']} {n['B']} {n['T']} {len(n['bdf'])}",f(K),f(n['blk']),f(n['bdf'])]+[f(r) for r in n['C']]+[f(shift),f"{tau} {om} {slo} {shi} {est} {R} {seed}"])+'\n'
def run(n,K,shift,tau,om,R,seed,**k):
    o=subprocess.run(['./sim'],input=cfg(n,K,shift,tau,om,R,seed,**k).encode(),capture_output=True,check=True).stdout
    return np.frombuffer(o,np.float32).reshape(R,5).astype(float)
