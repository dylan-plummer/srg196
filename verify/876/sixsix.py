import numpy as np, itertools as it
X2=np.load('X2.npy'); V=73
q=11; sq={(x*x)%q for x in range(1,q)}
H=np.ones((12,12),int); H[1:,1:]=[[1 if (i-j)%q in sq else -1 for j in range(q)] for i in range(q)]
# M(A): largest set of columns pairwise orthogonal-or-parallel on a row set A, |A|=6
best=0
for A in it.combinations(range(12),6):
    Gm=H[list(A)].T@H[list(A)]
    ok=(Gm==0)|(np.abs(Gm)==6)
    # max clique in graph ok (12 vertices) brute force
    for size in range(12,best,-1):
        found=any(all(ok[i,j] for i,j in it.combinations(C,2)) for C in it.combinations(range(12),size))
        if found: best=max(best,size); break
print('max columns pairwise orth-or-parallel on a 6-set:',best)
cls={}
for r in range(V):
    for s in range(V):
        if r!=s:
            nz=np.argwhere(X2[12*r:12*r+12,12*s:12*s+12])
            cls[r,s]=(int(nz[0][0]),int(nz[0][1])) if len(nz)==1 else None   # (slot at r, slot at s)
worst=99
for s,t in it.permutations(range(V),2):
    js=set()
    for r in range(V):
        if r in (s,t) or cls[r,s] is None or cls[r,t] is None: continue
        if cls[r,s][0]!=cls[r,t][0]: js.add(cls[r,s][1])
    worst=min(worst,len(js))
print('min over ordered (s,t) of #distinct s-slots used by good r:',worst)
