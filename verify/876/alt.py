import numpy as np, re
src=open('../../construct/construct876.py').read()
txt=re.search(r'ALTERNATE = """(.*?)"""',src,re.S).group(1)
rows=txt.split(); n=len(rows)
M=np.zeros((n,n),int)
for i,r in enumerate(rows):
    assert len(r)==i+1
    for j,c in enumerate(r): M[i,j]=M[j,i]={'+':1,'-':-1,'0':0,'2':2,'3':3}[c]
print('size',n,'X^2=5X',(M@M==5*M).all(),'diag',sorted(np.diag(M)))
# compare support pattern with the main five-triple Y-piece: site pairing of slots unknown; report row nonzero counts
print('offdiag entries',sorted(set(M[~np.eye(n,dtype=bool)].tolist())))
