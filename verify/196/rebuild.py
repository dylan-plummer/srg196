# Independent rebuild of RSHCD(196,-) from note/srg196.tex only.
import numpy as np, sys
R=[1,2,4]; L=[0,1,2,4]; Li={a:i for i,a in enumerate(L)}
Z=np.zeros((7,7),int)
for x in range(7): Z[x,(x+1)%7]=1
def zp(k): return np.linalg.matrix_power(Z,k%7)
I7=np.eye(7,dtype=int)
d={a:3*I7-zp(a)-zp(-a) for a in R}
p={a:zp(a)+zp(4*a)-zp(5*a) for a in R}
q={a:I7+p[a] for a in R}
X=np.zeros((28,28),int)
def put(a,b,M):
    i,j=Li[a],Li[b]; X[7*i:7*i+7,7*j:7*j+7]=M; X[7*j:7*j+7,7*i:7*i+7]=M.T
X[0:7,0:7]=4*I7
for a in R:
    put(a,a,d[a]); put(a,(2*a)%7,p[a]); put(a,0,q[a])
assert (X==X.T).all()
assert (X@X==7*X).all(), "X^2 != 7X"
print("X^2=7X ok; rank",np.linalg.matrix_rank(X), "eig", sorted(set(np.round(np.linalg.eigvalsh(X),6))))
# Y on 49 sites x 4 labels; index (site=(y,x), label a) -> 4*(7y+x)+Li[a]
def idx(y,x,a): return 4*(7*(y%7)+(x%7))+Li[a]
Y=np.zeros((196,196),int)
for t in range(7):
    for a in L:
        for x in range(7):
            for b in L:
                for x2 in range(7):
                    v=X[7*Li[a]+x,7*Li[b]+x2]
                    if v: Y[idx(t+a,x,a),idx(t+b,x2,b)]+=v
assert (Y==Y.T).all() and (Y@Y==7*Y).all()
# local structure
for s in range(49):
    blk=Y[4*s:4*s+4,4*s:4*s+4]
    assert (blk==3*np.eye(4,dtype=int)+np.diag([1,0,0,0])).all()
    for t in range(49):
        if t==s: continue
        b=Y[4*s:4*s+4,4*t:4*t+4]
        assert np.count_nonzero(b)==1 and abs(b).sum()==1, (s,t,b)
print("Y: diag blocks 3I+e0e0^T, every site pair exactly one +-1 link")
w=np.zeros(196,int)
for y in range(7):
    for x in range(7):
        u=(x-4*y)%7
        if u in R: w[idx(y,x,(2*u)%7)]=4
        else: w[4*(7*y+x):4*(7*y+x)+4]=-2
assert (Y@w==7*w).all(); print("Yw=7w ok")
C=np.ones((4,4),int)-2*np.eye(4,dtype=int)
def build(mask=0):
    Bm=np.zeros((196,196),int)
    for y in range(7):
        for x in range(7):
            u=(x-4*y)%7; s=7*y+x
            if u in R:
                c=C[:,Li[(2*u)%7]]; M=np.diag(c)@C
                j=R.index(u)
                if mask>>(3*y+j)&1: M=M.copy(); M[:,0]*=-1
            else: M=-C
            Bm[4*s:4*s+4,4*s:4*s+4]=M
    assert (Bm.T@np.ones(196,int)==w).all()
    G=Bm@Y@Bm.T
    H=14*np.eye(196,dtype=int)-G
    return G,H
if __name__=="__main__":
    G,H=build(0)
    J=np.ones((196,196),int); I=np.eye(196,dtype=int)
    assert (np.diag(G)==13).all() and set(np.unique(G-13*I))<= {-1,0,1} and (abs(G-13*I)+I==J).all()
    assert (G@G==28*G).all() and (G.sum(1)==28).all()
    assert (H==H.T).all() and (np.diag(H)==1).all() and (abs(H)==1).all()
    assert (H@H==196*I).all() and (H.sum(1)==-14).all()
    A=(J+H)//2-I
    assert (A@A==48*I-2*A+42*J).all() and (A.sum(1)==90).all()
    Ac=(J-H)//2
    assert (Ac@Ac==49*I+56*J).all() and (np.diag(Ac)==0).all()
    print("mask 0: H symmetric Hadamard diag +1 rowsum -14; srg(196,90,40,42); complement srg(196,105,56,56)")
    np.save("A0.npy",A)
    # all 2^21 masks change only column signs at u in R sites: spot check random masks
    rng=np.random.default_rng(1)
    for m in [0x1fffff,0x049249,7,1,0x01a2b3]+list(rng.integers(0,1<<21,20)):
        G,H=build(int(m)); A=(J+H)//2-I
        assert (H@H==196*I).all() and (H.sum(1)==-14).all() and (np.diag(H)==1).all() and (H==H.T).all()
        assert (A@A==48*I-2*A+42*J).all()
    print("25 masks ok")
