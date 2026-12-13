"""Standalone graph6 verifier for the 24 examples. No imports from the builder."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

def decode(data):
    raw = data.removesuffix(b'\n')
    assert raw[:1] == b'~' and raw[1] != 126 and all(63 <= b <= 126 for b in raw)
    n = ((raw[1]-63)<<12) + ((raw[2]-63)<<6) + raw[3]-63
    m = n*(n-1)//2
    assert len(raw) == 4+(m+5)//6
    bits = iter((b-63)>>k & 1 for b in raw[4:] for k in range(5,-1,-1))
    rows = [0]*n
    for j in range(n):
        for i in range(j):
            if next(bits):
                rows[i] |= 1<<j
                rows[j] |= 1<<i
    assert list(bits) == [0]*(-m%6)
    return rows

def four_cliques(A):
    # Every clique has a unique decreasing ordering i > j > k > l.
    lower = [r & ((1<<i)-1) for i,r in enumerate(A)]
    count = 0
    for a in lower:
        while a:
            j = a.bit_length()-1
            a ^= 1<<j
            c = a & lower[j]
            while c:
                k = c.bit_length()-1
                c ^= 1<<k
                count += (c & lower[k]).bit_count()
    return count

def rank(rows):
    pivots = {}
    for x in rows:
        while x:
            i = x.bit_length()-1
            if i not in pivots:
                pivots[i] = x
                break
            x ^= pivots[i]
    return len(pivots)

def has_clique(A,P,r):
    """Does the induced subgraph on the bit set P contain a clique of size r?"""
    if r == 0:
        return True
    if P.bit_count() < r:
        return False
    # Greedily remove r-1 independent sets. A clique must meet what remains.
    Q = P
    for _ in range(r-1):
        R = Q
        while R:
            v = R.bit_length()-1
            Q ^= 1<<v
            R &= Q & ~A[v]
        if not Q:
            return False
    while Q:
        v = Q.bit_length()-1
        Q ^= 1<<v
        P ^= 1<<v
        if has_clique(A,P & A[v],r-1):
            return True
    return False

def check(path,n,k,lam,mu,cliques):
    data = path.read_bytes()
    rows = decode(data)
    assert len(rows) == n
    counts = [0,0]
    for i,r in enumerate(rows):
        assert r.bit_count() == k and not (r>>i & 1)
        for j in range(i):
            edge = r>>j & 1
            assert edge == (rows[j]>>i & 1)
            assert (r & rows[j]).bit_count() == (lam if edge else mu), (path,i,j)
            counts[edge] += 1
    assert counts == [n*(n-1-k)//2,n*k//2]
    binary = rank(rows if k != 425 else [r ^ (1<<i) for i,r in enumerate(rows)])
    if n == 875:
        assert not has_clique(rows,rows[0],24), '25-clique through vertex 0'
    value = four_cliques(rows) if cliques else None
    print(path.name,sha256(data).hexdigest())
    print(f'{n} degrees {k}, {counts[1]} edges at {lam}, {counts[0]} nonedges at {mu}, binary rank {binary}',flush=True)
    return rows,(binary,value)

def descendant(A):
    # Switch at the neighbors of vertex 0, isolate it and remove it.
    universe = (1<<len(A))-1
    side = A[0]
    return [(r ^ (side ^ (universe if side>>i & 1 else 0)))>>1
            for i,r in enumerate(A) if i]

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so all checks are enabled')
    ap = ArgumentParser(description=__doc__)
    ap.add_argument('directory',type=Path,nargs='?',default=Path('.'))
    ap.add_argument('--cliques',action='store_true',help='also count all four-cliques')
    args = ap.parse_args()
    results = []
    for label in range(8):
        graphs,counts = [],[]
        for n,k,lam,mu in [(875,432,210,216),(876,420,198,204),(876,425,208,204)]:
            graph,c = check(args.directory/f'srg{n}_{k}_{label}.g6',n,k,lam,mu,args.cliques)
            graphs.append(graph)
            counts.append(c)
        H,G,L = graphs
        assert H == descendant(G)
        assert H == descendant([r ^ ((1<<876)-1) ^ (1<<i) for i,r in enumerate(L)])
        print(label,'both labeled descendants agree exactly')
        assert [b for b,c in counts] == [j-4*label.bit_count() for j in (156,158,158)]
        print('Ranks and optional four-clique counts',counts,flush=True)
        results.append(counts)
    for row in zip(*results):
        print('Distinct invariant values',len(set(row)))
