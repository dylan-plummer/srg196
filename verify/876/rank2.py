import glob
def rows_g6(path, addI=False):
    s=open(path,'rb').read().strip(); d=[c-63 for c in s]
    n=(d[1]<<12)|(d[2]<<6)|d[3]; d=d[4:]
    bits=[(x>>(5-i))&1 for x in d for i in range(6)]
    R=[0]*n; t=0
    for j in range(1,n):
        for i in range(j):
            if bits[t]: R[i]|=1<<j; R[j]|=1<<i
            t+=1
    if addI: R=[r^(1<<i) for i,r in enumerate(R)]
    return R
def rank(R):
    piv={}; r=0
    for x in R:
        while x:
            h=x.bit_length()-1
            if h in piv: x^=piv[h]
            else: piv[h]=x; r+=1; break
    return r
for f in sorted(glob.glob('../../graphs/876/srg*.g6')):
    m=int(f[-4]); h=bin(m).count('1')
    if '875' in f: print(f[3:], rank(rows_g6(f)), 'claimed', 156-4*h)
    elif '_420_' in f: print(f[3:], rank(rows_g6(f)), 'claimed', 158-4*h)
    else: print(f[3:], 'A+I', rank(rows_g6(f,True)), 'claimed', 158-4*h)
