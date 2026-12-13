"""F6 by an exact custom backtracking (independent of CP-SAT).
Let u be the first unmarked site not in T (exists: 28 unmarked > 12). u is applicable, so T is
either the union of two slot classes of u, or a transversal of the 12 slot classes of u.
Leaves are checked against the full condition (all r, marked included)."""
import sys, numpy as np
from itertools import combinations
MASK = int(sys.argv[1]) if len(sys.argv) > 1 else 0
slotof = np.load(f'slotof_{MASK}.npy'); marked = set(np.load(f'marked_{MASK}.npy').tolist())
N = 73
unm = [r for r in range(N) if r not in marked]
halfp = {r: [s for s in range(N) if s != r and slotof[r, s] < 0] for r in range(N)}

def ok_vec(cnt):
    nz = sorted(c for c in cnt if c)
    return nz == [1] * 12 or nz == [6, 6] or nz == [12]

def full_check(T):
    Ts = set(T)
    for r in range(N):
        if r in Ts or any(s in Ts for s in halfp[r]):
            continue
        cnt = [0] * 12
        for s in T: cnt[slotof[r, s]] += 1
        if not ok_vec(cnt):
            return False
    return True

sols = []; leaves = 0; nodes = 0
for i, u in enumerate(unm):
    forced = unm[:i]
    cls = [[s for s in range(N) if s != u and slotof[u, s] == k] for k in range(12)]
    assert all(len(c) == 6 for c in cls)
    # branch A: union of two classes
    for k, l in combinations(range(12), 2):
        T = cls[k] + cls[l]
        if all(f in T for f in forced) and not any(f in T for f in unm[i:i + 1]):
            # u not in T automatically; also require unm[:i] in T and u = first unmarked not in T
            leaves += 1
            if full_check(T): sols.append(T)
    # branch B: transversal
    fc = {}
    bad = False
    for f in forced:
        k = slotof[u, f]
        if k in fc: bad = True
        fc[k] = f
    if bad: continue
    order = sorted(range(12), key=lambda k: (k not in fc, k))
    # pruning state: counts for unmarked r decided-not-in-T
    def rec(j, T, excluded):
        global nodes, leaves
        nodes += 1
        # prune: for each unmarked r decided not in T (r != u): counts so far must be extendable
        for r in excluded:
            cnt = [0] * 12
            for s in T: cnt[slotof[r, s]] += 1
            nz = [c for c in cnt if c]
            if max(nz, default=0) >= 2 and len(nz) > 2: return
            if len(nz) > 2 and max(nz) > 1: return
            if max(nz, default=0) > 6: return
        if j == 12:
            leaves += 1
            if full_check(T): sols.append(list(T))
            return
        k = order[j]
        choices = [fc[k]] if k in fc else cls[k]
        for c in choices:
            if c in unm and unm.index(c) < i and c not in fc.values():
                continue
            # elements of class k not chosen and unmarked become excluded
            newex = excluded + [s for s in cls[k] if s != c and s in unm and s not in forced]
            if any(s in forced for s in cls[k] if s != c):
                continue
            rec(j + 1, T + [c], newex)
    rec(0, [], [u])
print('mask', MASK, 'leaves', leaves, 'nodes', nodes, 'solutions', len(sols), sols[:3])
