"""Construct eight triples of SRGs. Python 3.10+, standard library only."""
from argparse import ArgumentParser
from itertools import combinations, product
from pathlib import Path

# A site is in Z/72 or is infinity, denoted by 72. Each has 12 slots.
EDGES = tuple(combinations(range(5), 2))
LOCAL = ((0,2),(3,4),(1,3),(1,4),(0,3),(2,3),(0,1),(1,2),(0,4),(2,4))
START = (0,1,14,21,38,69,16,40,48,25)
SPECIAL = (1,7,13)
# Lower triangle including the diagonal. These constants record X.
SMALL = """
2 +2 ++2 ++02 +0+-2 +0-+02 +-00++2 0+0000-2 0+0000-02
00+00-00-2 00+00-0-002 000+-000-0+2 000+-00-0+002
0000000+-+-003 0000000+-00+--3 000000000+--+-+3
"""
# Optional second 15-site filling. The main example 0 uses only SMALL.
ALTERNATE = """
2 03 002 0003 00003 000002 00+0002 -0000-03 00+000002 +0000-0003
00+00000002 -0000+000003 00+000+0+0-02 +0000+00000003
00+000+0-0+0002 -0000-0000000003 00+000-0+0+000002 +0000-000000000003
0000-00000-0+000003 0+0+000+0-00000-0+02 0000-000-00000+000003
0+0+000-000-0-000-0002 0000+0+000000000-000003 0+0+00000+0+0+0+00000002
0000-0+000000000-0-0-0-03 0-0+00000-0-0+0+0000000002
0000+00000-0+00000-0+0-0003 0-0+000+0+00000-0-0000000002
0000+000-00000+000+0-0-000003 0-0+000-000+0-000+000000000002
"""

# A star center or a directed circuit on the K5 of a translate.
STARS = {10:4, 11:1, 23:1, 32:0, 33:2, 36:2, 39:2, 41:0, 43:0,
         50:1, 51:0, 53:2, 59:1, 62:2, 68:0, 69:4, 70:1}
CYCLES = {3:'0243', 6:'0234', 10:'0123', 11:'013', 16:'124', 17:'123',
          18:'134', 19:'034', 20:'124', 21:'012', 22:'1324', 23:'123',
          28:'034', 29:'012', 38:'023', 50:'1243', 56:'014', 59:'0243',
          60:'034', 69:'01324'}

def lower(text):
    """Decode twice the symmetric matrix."""
    rows = text.split()
    M = [[0]*len(rows) for _ in rows]
    for i, row in enumerate(rows):
        assert len(row) == i+1
        for j, c in enumerate(row):
            M[i][j] = M[j][i] = 2*('-0+23'.index(c)-1)
    return M

def triangular(edges, dual=False):
    """Twice the edge Gram matrix, optionally replaced by 10I minus it."""
    D = [[int(a == i)-int(b == i) for i in range(5)] for a,b in edges]
    T = [[2*sum(x*y for x,y in zip(u,v)) for u in D] for v in D]
    if dual:
        return [[10*(i == j)-x for j,x in enumerate(row)] for i,row in enumerate(T)]
    return T

def five_triples():
    """Return 2X = 5I + Y. The 2 by 2 matrices are Z and F."""
    Z, F = ((1,0),(0,-1)), ((0,1),(1,0))
    indices = list(product(range(5), range(3), range(2)))
    def y(g,i,a,h,j,b):
        z, f, e = Z[a][b], F[a][b], 1-2*(i == j)
        if g == h:
            return (i == j)*z
        if (g-h)%5 in (1,4):
            return e*(f-z)
        return z-e*f
    return [[5*(p == q)+y(*p,*q) for q in indices] for p in indices]

def circuit(edges, seq):
    w = list(map(int,seq))
    arcs = set(zip(w,w[1:]+w[:1]))
    return [int((i,j) in arcs)-int((j,i) in arcs) for i,j in edges]

def tiles(mask=0):
    """Yield sites in slot order, 2X, and local witnesses for eigenvalues 10 and 0."""
    marked = set()
    T = triangular(EDGES)
    for t in range(72):
        if t%24 in SPECIAL:
            if t >= 24:
                continue
            sites = [(a+t+b)%72 for a in (0,1,14,21,16) for b in (0,24,48)]
            assert not marked.intersection(sites)
            marked.update(sites)
            M = lower(ALTERNATE) if (mask >> SPECIAL.index(t)) & 1 else five_triples()
            yield [x for x in sites for _ in range(2)], M, [0]*30, [0]*30
        else:
            sites = [(x+t)%72 for x in START]
            star = [int(i == STARS.get(t))-int(j == STARS.get(t)) for i,j in EDGES]
            yield sites, T, star, circuit(EDGES,CYCLES.get(t,''))
    assert len(marked) == 45
    for g in range(6):
        if g == 0:
            sites = [0,12,18,30,6,36,42,54,24,48,60,72,66]
        else:
            sites = sorted(range(g,72,6),key=marked.__contains__)+[72]
            assert all(x in marked for x in sites[3:12])
        # First three sites supply two slots each, remaining ten supply one each.
        s = [sites[i] for i in (3,0,4,5,1,2,6,7,8,9,10,11,12,1,2,0)]
        yield s, lower(SMALL), [0]*16, [0]*16
        high = circuit(LOCAL,'01234' if g == 0 else '')
        low = circuit(LOCAL,'04213' if g == 5 else '')
        yield sites[3:], triangular(LOCAL,dual=(g == 0)), high, low

def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))

def frame(mask=0):
    """Return S and sign eigenvectors for eigenvalues 35 and -25."""
    # The columns of a normalized Paley Hadamard.
    H = [[1]*12]+[[1]+[1 if (i-j)%11 in (1,3,4,5,9) else -1
                        for i in range(11)] for j in range(11)]
    assert all(dot(x,y) == 12*(i == j)
               for i,x in enumerate(H) for j,y in enumerate(H))
    counts = [0]*73
    diags = [[] for _ in counts]
    high, low = [0]*876, [0]*876
    A = [[0]*876 for _ in high]
    for sites,M,p,q in tiles(mask):
        assert len(sites) == len(M) == len(p) == len(q)
        assert M == list(map(list,zip(*M)))
        for i,row in enumerate(M):
            assert [dot(row,r) for r in M] == [10*x for x in row]
            assert dot(row,p) == 10*p[i] and dot(row,q) == 0
        cols = []
        for i,s in enumerate(sites):
            h = H[counts[s]]
            cols.append(h)
            counts[s] += 1
            diags[s].append(M[i][i])
            for vec,z in ((high,p[i]),(low,q[i])):
                if z:
                    assert not vec[12*s] and abs(z) == 1
                    vec[12*s:12*s+12] = [z*x for x in h]
        # Accumulate twice the Gram matrix, without dense matrix multiplication.
        for i,row in enumerate(M):
            for j,v in enumerate(row):
                if not v:
                    continue
                assert i == j or sites[i] != sites[j]
                b = 12*sites[j]
                for u,x in enumerate(cols[i]):
                    r = A[12*sites[i]+u]
                    for w,y in enumerate(cols[j]):
                        r[b+w] += x*v*y
    assert all(sorted(d) == [4]*11+[6] for d in diags)
    assert set(high) == set(low) == {-1,1}
    S = []
    for i,row in enumerate(A):
        assert row[i] == 50 and all(abs(x) == 2 for j,x in enumerate(row) if j != i)
        row[i] = 0
        r = [x//2 for x in row]
        assert dot(r,high) == 35*high[i] and dot(r,low) == -25*low[i]
        S.append(r)
    return S,high,low

def graph6(S,signs,target,skip=0):
    n = len(S)-skip
    out = bytearray([126]+[63+((n>>i)&63) for i in (12,6,0)])
    value = bits = 0
    for j in range(skip,len(S)):
        for i in range(skip,j):
            value = 2*value + (S[i][j]*signs[i]*signs[j] == target)
            bits += 1
            if bits == 6:
                out.append(63+value)
                value = bits = 0
    if bits:
        out.append(63+(value<<(6-bits)))
    return bytes(out)+b'\n'

def examples(mask):
    S,high,low = frame(mask)
    yield '875_432', graph6(S,S[0],-1,skip=1)
    yield '876_420', graph6(S,high,-1)
    yield '876_425', graph6(S,low,1)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so all checks are enabled')
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,default=Path('.'))
    args = ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    for label in range(8):
        for name,data in examples(label):
            path = args.out/f'srg{name}_{label}.g6'
            path.write_bytes(data)
            print(path)
