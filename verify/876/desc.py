import numpy as np
Ap=np.load('A420.npy').astype(int); Am=np.load('A425.npy').astype(int); A0=np.load('A432.npy').astype(int)
def isolate_delete(A):
    n=len(A); s=np.where(A[0]==1,-1,1); s[0]=1
    S=(np.ones((n,n),int)-np.eye(n,dtype=int)-2*A)*np.outer(s,s)   # Seidel, -1 = adjacent
    B=(np.ones((n,n),int)-np.eye(n,dtype=int)-S)//2
    assert B[0].sum()==0; return B[1:,1:]
print('desc(420)==A0',(isolate_delete(Ap)==A0).all())
C=1-np.eye(876,dtype=int)-Am
print('desc(compl 425)==A0',(isolate_delete(C)==A0).all())
