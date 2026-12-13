import sys, numpy as np
from itertools import combinations
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from mybuild import H0

H = H0
# F1
comps = []
for c in combinations(range(23), 11):
    prev = -1; w = []
    for x in c:
        w.append(x - prev - 1); prev = x
    w.append(22 - prev)
    comps.append(w)
W = np.array(comps, dtype=np.int16)
print('number of w', len(W), 'all sum 12', bool(np.all(W.sum(1) == 12)))
P = np.array([H[x] * H[y] for x, y in combinations(range(12), 2)]).T  # 12 x 66
V = W @ P
ok = np.all((V == 0) | (V == 12) | (V == -12), axis=1)
sols = W[ok]
def form(w):
    nz = sorted(w[w > 0])
    if nz == [12]: return '12e'
    if nz == [6, 6]: return '6e+6e'
    if nz == [1] * 12: return 'ones'
    return 'OTHER ' + str(w)
from collections import Counter
print('F1 solutions', len(sols), Counter(form(w) for w in sols))
# F2
mx = 0; worst = None
for R in combinations(range(12), 6):
    C = H[list(R)]
    ip = C.T @ C
    adj = (ip == 0) | (np.abs(ip) == 6)
    best = 1
    for k in range(2, 13):
        found = False
        for S in combinations(range(12), k):
            if all(adj[a, b] for a, b in combinations(S, 2)):
                found = True; break
        if found: best = k
        else: break
    if best > mx: mx, worst = best, R
print('F2: 924 row sets, max size of pairwise orth-or-pm-equal column set =', mx, 'e.g. rows', worst)
# sign patterns claim
bad = []
for k, l in combinations(range(12), 2):
    pats = set(zip(H[:, k], H[:, l]))
    if len(pats) < 4: bad.append((k, l, len(pats)))
print('(not used in the proof) column pairs of H0 NOT showing all four sign patterns:', bad)
