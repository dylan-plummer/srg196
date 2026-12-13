import numpy as np, sys, itertools
sys.path.insert(0,'.')
from rebuild import build
def test(m):
    G,H=build(m); n=196
    pairs=np.array([(i,j) for i in range(n) for j in range(i+1,n)])
    Rm=(H[pairs[:,0]]*H[pairs[:,1]]).astype(np.float32)
    hits=set(); maxother=0
    for s in range(0,len(pairs),2000):
        M=np.abs(Rm[s:s+2000]@Rm.T)
        for a,b in zip(*np.nonzero(M>=150)):
            i,j=pairs[s+a]; k,l=pairs[b]
            q=frozenset((i,j,k,l))
            if len(q)<4: continue
            v=int(M[a,b])
            if v==188: hits.add(q)
            else: maxother=max(maxother,v)
    sites={frozenset(range(4*t,4*t+4)) for t in range(49)}
    return hits==sites, len(hits), maxother
rng=np.random.default_rng(3)
for m in [0,0x1fffff,0x049249,7,1,0x01a2b3]+[int(t) for t in rng.integers(0,1<<21,4)]:
    print(hex(m),*test(m),flush=True)
