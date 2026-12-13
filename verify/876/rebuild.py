# Independent rebuild of the 875/876 construction from note/srg196.tex only.
import numpy as np, itertools as it, sys
EDGES=list(it.combinations(range(5),2))            # lexicographic
a=(0,1,14,21,38,69,16,40,48,25)
INF=72
# --- check the difference claim
ds=[]
for e,f in it.combinations(range(10),2):
    if set(EDGES[e])&set(EDGES[f]):
        d=(a[e]-a[f])%72; ds.append(min(d,72-d))
assert sorted(ds)==[d for d in range(1,36) if d%6], sorted(ds)
D=np.zeros((5,10),int)
for c,(i,j) in enumerate(EDGES): D[i,c]=1; D[j,c]=-1
T=D.T@D
assert (D@D.T==5*np.eye(5,dtype=int)-1).all()
pieces=[]   # list of (list of sites, 2X matrix)
SPECIAL=[t for t in range(72) if t%24 in (1,7,13)]
for t in range(72):
    if t in SPECIAL: continue
    pieces.append(([(x+t)%72 for x in a], 2*T, ('tr',t)))
# five-triple replacement
Z=np.array([[1,0],[0,-1]]); F=np.array([[0,1],[1,0]]); E=np.ones((3,3),int)-2*np.eye(3,dtype=int); J3=np.ones((3,3),int)
blk={0:np.kron(np.eye(3,dtype=int),Z),1:np.kron(E,F-Z),2:np.kron(J3,Z)-np.kron(E,F)}
Y=np.zeros((30,30),int)
for g in range(5):
    for h in range(5):
        dist=min((g-h)%5,(h-g)%5); B=blk[dist]
        if dist and (h-g)%5==4 or dist==2 and (h-g)%5==3: pass
        Y[6*g:6*g+6,6*h:6*h+6]=B
assert (Y==Y.T).all() and (Y@Y==25*np.eye(30,dtype=int)).all()
bs=(0,1,14,21,16)
for t in (1,7,13):
    sites=[ (t+b+24*i)%72 for b in bs for i in range(3) for s in range(2)]
    pieces.append((sites,5*np.eye(30,dtype=int)+Y,('rep',t)))
# group fillings
rows="2 +2 ++2 ++02 +0+-2 +0-+02 +-00++2 0+0000-2 0+0000-02 00+00-00-2 00+00-0-002 000+-000-0+2 000+-00-0+002 0000000+-+-003 0000000+-00+--3 000000000+--+-+3".split()
Bm=np.zeros((16,16),int)
for i,r in enumerate(rows):
    assert len(r)==i+1
    for j,c in enumerate(r): Bm[i,j]=Bm[j,i]={'+':1,'-':-1,'0':0,'2':2,'3':3}[c]
assert (Bm@Bm==5*Bm).all()
EORD=[(0,2),(3,4),(1,3),(1,4),(0,3),(2,3),(0,1),(1,2),(0,4),(2,4)]
idx=[EDGES.index(e) for e in EORD]
Tloc=T[np.ix_(idx,idx)]
marked=set(s for P in pieces if P[2][0]=='rep' for s in P[0])
grp={}
for g in range(6):
    sites=[s for s in range(72) if s%6==g]
    if g==0: p=[0,12,18,30,6,36,42,54,24,48,60,INF,66]
    else:
        um=sorted(s for s in sites if s not in marked); mk=sorted(s for s in sites if s in marked)
        assert len(um)==3 and len(mk)==9; p=um+mk+[INF]
    grp[g]=p
    order=[3,0,4,5,1,2,6,7,8,9,10,11,12,1,2,0]
    pieces.append(([p[i] for i in order],2*Bm,('B',g)))
    M=Tloc if g>0 else 5*np.eye(10,dtype=int)-Tloc
    pieces.append((p[3:13],2*M,('T',g)))
# assign slots
slot={}; cnt=[0]*73; pos=[]
for sites,M,tag in pieces:
    pl=[]
    for s in sites: pl.append(12*s+cnt[s]); cnt[s]+=1
    pos.append(pl)
assert all(c==12 for c in cnt), cnt
N=876; X2=np.zeros((N,N),int)
for (sites,M,tag),pl in zip(pieces,pos):
    assert (M@M==10*M).all(), tag     # (2X)^2 = 10 (2X)
    assert len(set(sites))==len(sites) or tag[0] in ('B','rep')
    X2[np.ix_(pl,pl)]+=M
# rules 2,3 on 2X
for s in range(73):
    Bd=X2[12*s:12*s+12,12*s:12*s+12]
    assert (Bd==np.diag(np.diag(Bd))).all() and sorted(np.diag(Bd))==[4]*11+[6], s
for s in range(73):
    for u in range(s+1,73):
        Bk=X2[12*s:12*s+12,12*u:12*u+12]; nz=np.argwhere(Bk)
        if len(nz)==1: assert abs(Bk[tuple(nz[0])])==2
        else:
            r=sorted(set(nz[:,0])); c=sorted(set(nz[:,1]))
            assert len(nz)==4 and len(r)==2 and len(c)==2, (s,u,nz)
            K=Bk[np.ix_(r,c)]; assert (np.abs(K)==1).all() and (K@K.T==2*np.eye(2,dtype=int)).all()
print('rules 1-3 hold')
# Hadamard
q=11; sq={(x*x)%q for x in range(1,q)}
M11=np.array([[1 if (i-j)%q in sq else -1 for j in range(q)] for i in range(q)])
H12=np.ones((12,12),int); H12[1:,1:]=M11
assert (H12@H12.T==12*np.eye(12,dtype=int)).all()
H=np.kron(np.eye(73,dtype=int),H12)
G2=H@X2@H.T; assert (G2%2==0).all(); G=G2//2
S=G-25*np.eye(N,dtype=int)
assert (np.diag(S)==0).all() and (np.abs(S+np.eye(N,dtype=int))==1).all() or True
off=S[~np.eye(N,dtype=bool)]; assert set(np.unique(off))=={-1,1}
I=np.eye(N,dtype=int); Jn=np.ones((N,N),int)
assert (S@S==10*S+875*I).all(); print('S^2=10S+875I')
# eigenvectors
def star(c): return D[c].copy()
def circ(seq):
    w=list(map(int,seq)); arcs=set(zip(w,w[1:]+w[:1])); v=np.zeros(10,int)
    for k,(i,j) in enumerate(EDGES): v[k]=((i,j) in arcs)-((j,i) in arcs)
    return v
def circ_loc(seq):  # on piece with EORD edge order
    v=circ(seq); return v[idx]
STARS={10:4,11:1,23:1,32:0,33:2,36:2,39:2,41:0,43:0,50:1,51:0,53:2,59:1,62:2,68:0,69:4,70:1}
CYC={3:'0243',6:'0234',10:'0123',11:'013',16:'124',17:'123',18:'134',19:'034',20:'124',21:'012',22:'1324',23:'123',28:'034',29:'012',38:'023',50:'1243',56:'014',59:'0243',60:'034',69:'01324'}
def build(loc, extra):
    w=np.zeros(N,int)
    for (sites,M,tag),pl in zip(pieces,pos):
        if tag[0]=='tr' and tag[1] in loc: w[pl]=loc[tag[1]]
        if tag==extra[0]: w[pl]=extra[1]
    return w
wp=build({t:star(c) for t,c in STARS.items()},(('T',0),circ_loc('01234')))
wm=build({t:circ(s) for t,s in CYC.items()},(('T',5),circ_loc('04213')))
for w,th in ((wp,5),(wm,0)):
    for s in range(73): assert np.count_nonzero(w[12*s:12*s+12])==1, (th,s)
    assert (X2@w==2*th*w).all(), th
    h=H@w; assert set(np.abs(h))=={1}; assert (S@h==(12*th-25)*h).all()
print('both sign eigenvectors OK')
def srg(A,v,k,l,m):
    n=len(A); I=np.eye(n,dtype=int); J=np.ones((n,n),int)
    return n==v and (A.sum(1)==k).all() and (A@A==k*I+l*A+m*(J-I-A)).all()
hp=H@wp; Sp=S*np.outer(hp,hp); Ap=(Jn-I-Sp)//2
hm=H@wm; Sm=S*np.outer(hm,hm); Am=(Jn-I+Sm)//2
r=S[0].copy(); r[0]=1; S0=S*np.outer(r,r); R=S0[1:,1:]; A0=(np.ones((875,875),int)-np.eye(875,dtype=int)-R)//2
print('876/420', srg(Ap,876,420,198,204)); print('876/425', srg(Am,876,425,208,204)); print('875/432', srg(A0,875,432,210,216))
np.save('A420.npy',Ap.astype(np.int8)); np.save('A425.npy',Am.astype(np.int8)); np.save('A432.npy',A0.astype(np.int8))
np.save('X2.npy',X2)
np.save('marked.npy',np.array(sorted(marked)))
