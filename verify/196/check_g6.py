import numpy as np, sys, itertools
sys.path.insert(0,'.')
from rebuild import build
P='../../graphs/196/'
def g6(path):
    s=open(path).read().strip().encode()
    if s[0]==126: n=((s[1]-63)<<12)|((s[2]-63)<<6)|(s[3]-63); body=s[4:]
    else: n=s[0]-63; body=s[1:]
    bits=[]
    for c in body:
        v=c-63; bits+= [(v>>(5-k))&1 for k in range(6)]
    A=np.zeros((n,n),int); k=0
    for j in range(1,n):
        for i in range(j):
            A[i,j]=A[j,i]=bits[k]; k+=1
    return A
J=np.ones((196,196),int); I=np.eye(196,dtype=int)
masks={'A':0,'B':0x1fffff,'C':0x049249,'D':7,'E':1,'F':0x01a2b3}
import igraph as ig
for n,m in masks.items():
    A=g6(P+f'srg196_90_{n}.g6')
    G,H=build(m); Am=(J+H)//2-I
    same=(A==Am).all()
    ok=(A@A==48*I-2*A+42*J).all() and (A.sum(1)==90).all() and (np.diag(A)==0).all()
    g=ig.Graph.Adjacency(A.tolist(),mode='undirected')
    aut=g.count_automorphisms_vf2() if False else None
    print(n,hex(m),'srg ok' if ok else 'FAIL','matches rebuild' if same else 'DIFFERS')
Ac=g6(P+'srg196_105_A.g6'); G,H=build(0)
print('complement A matches (J-H)/2:',(Ac==(J-H)//2).all())
Hf=np.array([[int(t) for t in l.replace('+','1 ').replace('-','-1 ').split()] for l in open(P+'RSHCD196_minus.txt') if l.strip() and not l.startswith('#')])
print('RSHCD file shape',Hf.shape, 'equals H(mask0):', Hf.shape==(196,196) and (Hf==H).all())
