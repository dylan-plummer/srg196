# Finite checks for the counting lemma (slot-order freedom), mask 0.
import numpy as np, itertools as it, igraph as ig
X2=np.load('X2.npy'); N=876; V=73; site=np.arange(N)//12
# --- (F1): weights on the 12 columns of a Hadamard matrix of order 12
q=11; sq={(x*x)%q for x in range(1,q)}
H=np.ones((12,12),int); H[1:,1:]=[[1 if (i-j)%q in sq else -1 for j in range(q)] for i in range(q)]
P=np.array([H[x]*H[y] for x,y in it.combinations(range(12),2)])   # 66 row-product vectors
def comps(n,k):
    if k==1: yield (n,); return
    for i in range(n+1):
        for c in comps(n-i,k-1): yield (i,)+c
W=np.array(list(comps(12,12)),dtype=np.int64); print('weight vectors',len(W))
ip=W@P.T; ok=np.all((ip==0)|(np.abs(ip)==12),axis=1)
sol=W[ok]; print('(F1) solutions',len(sol),'all of the forms 12e_k, 6e_k+6e_l, 1:',all(sorted(int(c) for c in w if c) in ([12],[6,6],[1]*12) for w in sol))
# --- contacts: for sites r!=s: list of slot pairs with nonzero X
def contact(r,s):
    B=X2[12*r:12*r+12,12*s:12*s+12]; nz=np.argwhere(B)
    return nz
single={}; 
for r in range(V):
    for s in range(V):
        if r!=s:
            nz=contact(r,s)
            single[r,s]= int(nz[0][0]) if len(nz)==1 else None
minc=99; worst=None
for s,t in it.combinations(range(V),2):
    c=sum(1 for r in range(V) if r not in (s,t) and single[r,s] is not None and single[r,t] is not None and single[r,s]!=single[r,t])
    if c<minc: minc,worst=c,(s,t)
print('min number of good r over site pairs',minc,'at',worst)
# --- unsigned automorphisms of X preserving the site partition (upper bound: ignore signs)
edges=[]; colors=[]
for i in range(N): colors.append(1 if X2[i,i]==6 else 0)       # slot colored by diagonal
for s in range(V): colors.append(2)                             # site vertices
nv=N+V
for i in range(N): edges.append((i,N+site[i]))
for i,j in zip(*np.nonzero(np.triu(X2,1))):
    c=3 if abs(X2[i,j])==2 else 4                                # |X|=1 vs 1/2, via subdivision vertex
    edges.append((i,nv)); edges.append((nv,j)); colors.append(c); nv+=1
G=ig.Graph(n=nv,edges=edges)
print('|Aut| of unsigned site-structured X:',G.count_automorphisms(color=colors,sh='fl'))
# --- Hadamard automorphisms: column group of Aut(H)
# graph: row vertices (i,+-), column vertices (j,+-); edge (i,a)-(j,b) iff a*b*H[i,j]=1; pair edges
ed=[];col=[]
R=lambda i,a: 2*i+(a<0); C=lambda j,b: 24+2*j+(b<0)
for i in range(12):
    for j in range(12):
        for a in (1,-1):
            for b in (1,-1):
                if a*b*H[i,j]==1: ed.append((R(i,a),C(j,b)))
for i in range(12): ed.append((R(i,1),R(i,-1))); ed.append((C(i,1),C(i,-1)))
col=[0]*24+[1]*24
GH=ig.Graph(n=48,edges=ed)
print('|Aut(H12)| (signed pairs):',GH.count_automorphisms(color=col,sh='fl'))
from collections import Counter
print(Counter(tuple(sorted(w[w>0])) for w in sol))
