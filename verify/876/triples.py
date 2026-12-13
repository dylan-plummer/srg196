import numpy as np, itertools as it
X2=np.load('X2.npy'); V=73
marked=set(np.load('marked.npy').tolist())
slot={}
for r in range(V):
    for s in range(V):
        if r!=s:
            nz=np.argwhere(X2[12*r:12*r+12,12*s:12*s+12])
            slot[r,s]=int(nz[0][0]) if len(nz)==1 else None
unm=[r for r in range(V) if r not in marked]
assert all(slot[r,s] is not None for r in unm for s in range(V) if s!=r)
print('unmarked (all-single) sites:',len(unm))
mn=99; arg=None; hist={}
for s,t,u in it.combinations(range(V),3):
    c=sum(1 for r in unm if r not in (s,t,u) and len({slot[r,s],slot[r,t],slot[r,u]})==3)
    hist[c]=hist.get(c,0)+1
    if c<mn: mn,arg=c,(s,t,u)
print('min over ALL triples (incl. the 24 excluded {x,x+24,x+48}) of #unmarked r separating them:',mn,'at',arg)
print(sorted(hist.items())[:8])
