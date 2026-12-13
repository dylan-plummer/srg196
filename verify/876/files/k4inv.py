"""Edge 4-clique counts, vertex signatures (sorted incident-edge 4-clique counts; pairwise distinct => |Aut| = 1)
and 2-ranks of all graphs in graphs/876.  argv: REPO"""
import sys, os, glob, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from g6 import read_g6
REPO=sys.argv[1]
def rank2(A):
    rows=[int(''.join(map(str,r[::-1])),2) for r in A]
    piv={}; r=0
    for x in rows:
        while x:
            h=x.bit_length()-1
            if h in piv: x^=piv[h]
            else: piv[h]=x; r+=1; break
    return r
for f in sorted(glob.glob(os.path.join(REPO,'graphs/876/*.g6'))):
    A=read_g6(f); n=len(A); Af=A.astype(np.float64)
    E=np.zeros((n,n))
    for u in range(n):
        N=np.flatnonzero(A[u]); B=Af[np.ix_(N,N)]
        d=np.einsum('ij,ji->i',B@B,B)/2
        E[u,N]=d
    E=np.rint(E).astype(np.int64)
    assert (E==E.T).all()
    k4=int(E.sum())//12; assert E.sum()%12==0
    sig=[tuple(sorted(E[u,np.flatnonzero(A[u])])) for u in range(n)]
    nm=os.path.basename(f)
    addI = '_425_' in nm
    rk=rank2(A+np.eye(n,dtype=np.int64)*addI)
    print(nm,'K4',k4,'vertex signatures distinct:',len(set(sig))==n,'2-rank'+(' (A+I)' if addI else ''),rk,flush=True)
