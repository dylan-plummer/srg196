"""Positive control: relaxations of F6 with u=site 0 forced out of T and only sites in CTRL constrained.
Count all solutions by (a) CP-SAT enumeration, (b) the custom backtracking (branch i=0 only)."""
import sys, numpy as np
from itertools import combinations
from ortools.sat.python import cp_model
slotof = np.load('slotof_0.npy'); marked = set(np.load('marked_0.npy').tolist())
N = 73
unm = [r for r in range(N) if r not in marked]
CTRL = [int(a) for a in sys.argv[1].split(',')]
assert 0 in CTRL
halfp = {r: [s for s in range(N) if s != r and slotof[r, s] < 0] for r in range(N)}

def ok_vec(cnt):
    nz = sorted(c for c in cnt if c)
    return nz == [1] * 12 or nz == [6, 6] or nz == [12]

def full_check(T):
    Ts = set(T)
    for r in CTRL:
        if r in Ts or any(s in Ts for s in halfp[r]): continue
        cnt = [0] * 12
        for s in T: cnt[slotof[r, s]] += 1
        if not ok_vec(cnt): return False
    return True

# (b) custom
u = 0
cls = [[s for s in range(N) if s != u and slotof[u, s] == k] for k in range(12)]
solsB = set()
for k, l in combinations(range(12), 2):
    T = cls[k] + cls[l]
    if full_check(T): solsB.add(frozenset(T))
def rec(j, T, excluded):
    for r in excluded:
        cnt = [0] * 12
        for s in T: cnt[slotof[r, s]] += 1
        nz = [c for c in cnt if c]
        if len(nz) > 2 and max(nz) > 1: return
        if max(nz, default=0) > 6: return
    if j == 12:
        if full_check(T): solsB.add(frozenset(T))
        return
    for c in cls[j]:
        rec(j + 1, T + [c], excluded + [s for s in cls[j] if s != c and s in unm and s in CTRL])
rec(0, [], [0])
# (a) CP-SAT enumerate
m = cp_model.CpModel()
x = [m.NewBoolVar(f'x{s}') for s in range(N)]
m.Add(sum(x) == 12); m.Add(x[0] == 0)
for r in CTRL:
    app = m.NewBoolVar('')
    lits = [x[r]] + [x[s] for s in halfp[r]]
    m.AddBoolOr(lits + [app])
    for l in lits: m.AddImplication(app, l.Not())
    cl = [[s for s in range(N) if s != r and slotof[r, s] == k] for k in range(12)]
    c = [sum(x[s] for s in q) for q in cl]
    o, t, uu = m.NewBoolVar(''), m.NewBoolVar(''), m.NewBoolVar('')
    m.AddBoolOr([app.Not(), o, t, uu])
    y = [m.NewBoolVar('') for k in range(12)]; z = [m.NewBoolVar('') for k in range(12)]
    m.Add(sum(y) == 2).OnlyEnforceIf(t); m.Add(sum(z) == 1).OnlyEnforceIf(uu)
    for k in range(12):
        if cl[k]:
            m.Add(c[k] == 1).OnlyEnforceIf(o)
            m.Add(c[k] == 6).OnlyEnforceIf([t, y[k]]); m.Add(c[k] == 0).OnlyEnforceIf([t, y[k].Not()])
            m.Add(c[k] == 12).OnlyEnforceIf([uu, z[k]]); m.Add(c[k] == 0).OnlyEnforceIf([uu, z[k].Not()])
        else:
            m.AddBoolOr([o.Not()]); m.AddBoolOr([t.Not(), y[k].Not()]); m.AddBoolOr([uu.Not(), z[k].Not()])

sols=[sorted(t) for t in solsB]
print('custom solutions', sols)
# completeness: exclude the custom solutions, ask CP-SAT for another one
for t in sols:
    m.AddBoolOr([x[i].Not() for i in t] + [x[i] for i in range(N) if i not in t])
sv = cp_model.CpSolver(); sv.parameters.num_workers = 4; sv.parameters.max_time_in_seconds = 3000
st = sv.Solve(m); print('other solutions besides custom ones:', sv.StatusName(st))
if st in (cp_model.FEASIBLE, cp_model.OPTIMAL): print([i for i in range(N) if sv.Value(x[i])])
