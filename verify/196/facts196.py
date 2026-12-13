# Independent check of the finite facts behind the 196 site recovery (Lemma 4.2, Sec. 4 of note/srg196.tex).
import numpy as np, sys, itertools
sys.path.insert(0,'.')
from rebuild import Y, L, R
S=49
f=np.full((S,S),-1); s=np.zeros((S,S),int)
for i in range(S):
    for t in range(S):
        if i==t: continue
        b=Y[4*i:4*i+4,4*t:4*t+4]; p,q=[int(v[0]) for v in np.nonzero(b)]
        f[i,t]=L[p]; s[i,t]=b[p,q]
u=[(x-4*y)%7 for y in range(7) for x in range(7)]   # site index 7y+x
# (a) two odd sites
a=min(sum(f[t,i]!=f[t,j] for t in range(S) if t not in (i,j)) for i in range(S) for j in range(S) if i<j)
print("(a) min #t with f(t,i)!=f(t,j):",a)
# (b) two doubled sites
P2=list(itertools.combinations(L,2))
def h(P,x): return 1 if x in P else -1
b=0
for i in range(S):
    for j in range(S):
        if i==j: continue
        T=[t for t in range(S) if t not in (i,j)]
        for P in P2:
            for Q in P2:
                b=max(b,abs(sum(h(P,f[i,t])*h(Q,f[j,t]) for t in T)))
print("(b) max |sum h_P h_Q|:",b)
# (c) four distinct sites containing 0
def nonzero_type(labs):
    c=np.bincount([L.index(x) for x in labs],minlength=4)
    if (c%2==0).all(): return 'even'
    if (c==1).all(): return 'dist'
    return None
exc=[]; mn=99
for trip in itertools.combinations(range(1,S),3):
    Q=(0,)+trip
    z=sum(nonzero_type([f[t,i] for i in Q]) is None for t in range(S) if t not in Q)
    if z<18: exc.append((Q,z))
    else: mn=min(mn,z)
print("(c) min zero sums for non-exceptional:",mn,"; exceptional sets:",[e[0] for e in exc])
P0=[7*j+j for j in (0,1,2,5)]
# (d) refined minority for P_z = P0 + (0,z)
for zz in range(7):
    Q=[7*(q//7)+((q%7)+zz)%7 for q in P0]
    ret=[]
    for t in range(S):
        if t in Q: continue
        ty=nonzero_type([f[t,i] for i in Q])
        if ty=='even': ret.append((t,1))
        elif ty=='dist' and u[t] not in R: ret.append((t,-1))
    best=99
    for hs in itertools.product([1,-1],repeat=12):
        H=[dict(zip(L,(1,)+hs[3*k:3*k+3])) for k in range(4)]
        sg=[eta*np.prod([s[i,t]*H[k][f[i,t]] for k,i in enumerate(Q)]) for t,eta in ret]
        pos=sum(1 for x in sg if x>0); best=min(best,pos,len(sg)-pos)
    print(f"(d) z={zz} retained {len(ret)} min minority {best}")
