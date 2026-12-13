import numpy as np, itertools as it
X2=np.load('X2.npy'); V=73
marked=set(np.load('marked.npy').tolist())
slot={}; half={r:set() for r in range(V)}
for r in range(V):
    for s in range(V):
        if r!=s:
            nz=np.argwhere(X2[12*r:12*r+12,12*s:12*s+12])
            if len(nz)==1: slot[r,s]=int(nz[0][0])
            else: slot[r,s]=None; half[r].add(s)
bad=[]
for s,t,u in it.combinations(range(V),3):
    if not any(r not in (s,t,u) and r not in marked and len({slot[r,s],slot[r,t],slot[r,u]})==3 for r in range(V)): bad.append((s,t,u))
print('bad triples',len(bad), 'all of form x,x+24,x+48:', all(t-s==24 and u-t==24 for s,t,u in bad))
def allowed(w):
    w=sorted(x for x in w if x)
    return w==[12] or w==[6,6] or w==[1]*12
surv=[]
for tri in bad:
    for a in it.product(range(1,11),repeat=3):
        if sum(a)!=12: continue
        ok=True
        for r in range(V):
            if r in tri or any(p in tri for p in half[r]): continue   # clean r only
            w=[0]*12
            for s,x in zip(tri,a): w[slot[r,s]]+=x
            if not allowed(w): ok=False; break
        if ok: surv.append((tri,a))
print('surviving (triangle, part sizes):',len(surv), surv[:6])
# slot pattern of clean r on a triangle
tri=bad[0]; pats={}
for r in range(V):
    if r in tri or any(p in tri for p in half[r]): continue
    k=tuple(slot[r,s] for s in tri); pats[len(set(k))]=pats.get(len(set(k)),0)+1
print('distinct-slot counts for clean r on',tri,pats)
