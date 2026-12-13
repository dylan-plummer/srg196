import sys, glob, numpy as np, igraph as ig, hashlib
def g6(path):
    s=open(path,'rb').read().strip()
    d=[c-63 for c in s]
    if d[0]==63:
        n=(d[1]<<12)|(d[2]<<6)|d[3]; d=d[4:]
    else: n=d[0]; d=d[1:]
    bits=[(x>>(5-i))&1 for x in d for i in range(6)]
    A=np.zeros((n,n),dtype=np.int64); t=0
    for j in range(1,n):
        for i in range(j):
            A[i,j]=A[j,i]=bits[t]; t+=1
    assert not any(bits[t:])
    return A
P={'875_432':(875,432,210,216),'876_420':(876,420,198,204),'876_425':(876,425,208,204)}
canon={}
for f in sorted(glob.glob(sys.argv[1]+'/srg*.g6')):
    key=f.split('srg')[-1][:7]; v,k,l,m=P[key]
    A=g6(f); n=len(A); I=np.eye(n,dtype=np.int64); J=np.ones((n,n),dtype=np.int64)
    ok = n==v and (A.sum(1)==k).all() and (np.diag(A)==0).all() and \
         (A@A == k*I + l*A + m*(J-I-A)).all()
    G=ig.Graph.Adjacency(A.tolist(),mode='undirected')
    aut=G.count_automorphisms(sh="fl")
    cf=hashlib.sha256(np.array(G.get_adjacency_sparse()[G.canonical_permutation(sh="fl")] if False else 0).tobytes()).hexdigest() if False else None
    perm=G.canonical_permutation(sh="fl"); H=G.permute_vertices(perm)
    h=hashlib.sha256(str(sorted(H.get_edgelist())).encode()).hexdigest()[:16]
    canon.setdefault(key,[]).append(h)
    print(f.split('/')[-1], 'SRG' if ok else 'FAIL', '|Aut|=',aut, 'canon',h, flush=True)
for k,v in canon.items(): print(k,'distinct classes',len(set(v)),'of',len(v))
# cross-row: any 876/420 iso to 876/425 complement? (different degrees, no) ; descendants handled elsewhere
