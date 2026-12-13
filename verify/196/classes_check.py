import numpy as np, sys, hashlib, time
sys.path.insert(0,'.')
from rebuild import build, idx, L, R
from multiprocessing import Pool
import igraph as ig
J=np.ones((196,196),int); I=np.eye(196,dtype=int)
SQ=[1,2,4]
def gmap(c,b):
    # vertex map (y,x,a)->(cy+b, cx+4b, ca); mask site (y,u)->(cy+b,cu)
    perm=np.zeros(196,int)
    for y in range(7):
        for x in range(7):
            for a in L:
                perm[idx(y,x,a)]=idx(c*y+b,c*x+4*b,(c*a)%7)
    return perm
def mmap(m,c,b):
    out=0
    for y in range(7):
        for j,u in enumerate(SQ):
            if m>>(3*y+j)&1:
                y2=(c*y+b)%7; u2=(c*u)%7; out|=1<<(3*y2+SQ.index(u2))
    return out
def adj(m):
    G,H=build(m); return (J+H)//2-I
def canon(m):
    A=adj(m); g=ig.Graph.Adjacency(A.tolist(),mode='undirected')
    p=g.canonical_permutation(sh="fl")
    inv=np.argsort(p); B=A[np.ix_(inv,inv)]
    return m, hashlib.sha256(np.packbits(B).tobytes()).hexdigest(), int(g.count_automorphisms(sh="fl"))
if __name__=="__main__":
    grp=[(c,b) for c in SQ for b in range(7)]
    # 1. lifts are isomorphisms
    rng=np.random.default_rng(7)
    for m in [0,1,0x1a2b3]+[int(t) for t in rng.integers(0,1<<21,3)]:
        A=adj(m)
        for c,b in grp:
            p=gmap(c,b); A2=adj(mmap(m,c,b))
            P=np.zeros((196,196),int); P[p,np.arange(196)]=1
            assert (P@A@P.T==A2).all(), (m,c,b)
    print("all 21 lifts are isomorphisms on 6 masks")
    # 2. orbit reps by my own action
    seen=np.zeros(1<<21,bool); reps=[]
    tbl={}
    for m in range(1<<21):
        if seen[m]: continue
        orb={mmap(m,c,b) for c,b in grp}
        for o in orb: seen[o]=True
        reps.append((m,len(orb)))
    print("orbits",len(reps)); sys.stdout.flush()
    t=time.time()
    with Pool(8) as pool:
        res=pool.map(canon,[m for m,_ in reps],chunksize=200)
    hs={}
    for m,h,a in res: hs.setdefault(h,[]).append(m)
    print("distinct canonical forms",len(hs),"time",round(time.time()-t))
    from collections import Counter
    sz=dict(reps)
    print("aut distribution",sorted(Counter(a for _,_,a in res).items()))
    print("aut*orbit==21 always:",all(a*sz[m]==21 for m,_,a in res))
