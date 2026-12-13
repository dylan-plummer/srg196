"""F3, F4, F5 on X (mask 0), plus data for F6; X-symmetry and Aut(H0) checks."""
import sys, numpy as np
from itertools import combinations, product
from collections import Counter
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from mybuild import *

MASK = int(sys.argv[1]) if len(sys.argv) > 1 else 0
X2, owner, pcs, marked = build_X(MASK)
N = 73
# contact info: single[r][s] = (slot of r, slot of s) or None if half
single = {}
half = set()
for r in range(N):
    for s in range(N):
        if r == s: continue
        bb = X2[12 * r:12 * r + 12, 12 * s:12 * s + 12]
        nz = np.argwhere(bb)
        if len(nz) == 1:
            single[(r, s)] = (int(nz[0][0]), int(nz[0][1]))
        else:
            assert len(nz) == 4
            half.add((r, s))
unmarked = [r for r in range(N) if r not in marked]
print('mask', MASK, 'marked', len(marked), 'unmarked', len(unmarked), 'half pairs (ordered)', len(half))
# single-contact degree per slot
deg = Counter()
for (r, s), (k, j) in single.items():
    deg[(r, k)] += 1
print('max number of single contacts at one slot', max(deg.values()), 'distribution', Counter(deg.values()))

# F3
minF3 = 99
for s in range(N):
    for t in range(N):
        if s == t: continue
        slots = set()
        for r in range(N):
            if r in (s, t): continue
            if (r, s) in single and (r, t) in single and single[(r, s)][0] != single[(r, t)][0]:
                slots.add(single[(s, r)][0])
        minF3 = min(minF3, len(slots))
print('F3: min over ordered pairs of #distinct slots of s used by good sites =', minF3)

# F4
special = set(frozenset((x, x + 24, x + 48)) for x in range(24))
slotof = np.full((N, N), -1, dtype=int)  # slotof[r, s] = slot of r carrying single contact with s
for (r, s), (k, j) in single.items():
    slotof[r, s] = k
U = np.array(unmarked)
minF4 = 99; cnt = 0
for tri in combinations(range(N), 3):
    if frozenset(tri) in special: continue
    a, b, c = tri
    ka, kb, kc = slotof[U, a], slotof[U, b], slotof[U, c]
    good = (ka != kb) & (kb != kc) & (ka != kc) & (ka >= 0) & (kb >= 0) & (kc >= 0)
    notin = ~np.isin(U, tri)
    n = int((good & notin).sum())
    minF4 = min(minF4, n); cnt += 1
print('F4: triples checked', cnt, 'min #unmarked further sites with 3 distinct slots =', minF4)

# F5
def isform(w):
    nz = sorted(x for x in w if x)
    return nz == [12] or nz == [6, 6] or nz == [1] * 12
fails = []
worst = 99
for x in range(24):
    tri = (x, x + 24, x + 48)
    clean = [r for r in range(N) if r not in tri and all((r, s) in single for s in tri)]
    for p in range(1, 11):
        for q in range(1, 12 - p):
            sz = (p, q, 12 - p - q)
            nwit = 0
            for r in clean:
                w = [0] * 12
                for s, m in zip(tri, sz):
                    w[slotof[r, s]] += m
                if not isform(w): nwit += 1
            worst = min(worst, nwit)
            if nwit == 0: fails.append((tri, sz))
print('F5: failures', fails[:5], len(fails), 'min #witnesses', worst)
np.save(f'slotof_{MASK}.npy', slotof)
np.save(f'marked_{MASK}.npy', np.array(sorted(marked)))
