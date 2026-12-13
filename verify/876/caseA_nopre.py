# Case A: U meets 12 sites in one vertex each. z_s = 1 if site s meets U.
import numpy as np
from ortools.sat.python import cp_model
X2=np.load('X2.npy'); V=73
slot={}; half={r:set() for r in range(V)}
for r in range(V):
    for s in range(V):
        if r!=s:
            nz=np.argwhere(X2[12*r:12*r+12,12*s:12*s+12])
            if len(nz)==1: slot[r,s]=int(nz[0][0])
            else: slot[r,s]=None; half[r].add(s)
print('max slot class size', max(sum(1 for s in range(V) if s!=r and slot[r,s]==k) for r in range(V) for k in range(12)))
m=cp_model.CpModel(); z=[m.NewBoolVar(f'z{s}') for s in range(V)]
m.Add(sum(z)==12)
for r in range(V):
    clean=m.NewBoolVar('')
    lits=[z[r]]+[z[p] for p in half[r]]
    m.AddBoolAnd([l.Not() for l in lits]).OnlyEnforceIf(clean); m.AddBoolOr(lits).OnlyEnforceIf(clean.Not())
    n=[sum(z[s] for s in range(V) if s!=r and slot[r,s]==k) for k in range(12)]
    t12=[m.NewBoolVar('') for _ in range(12)]; t6=[m.NewBoolVar('') for _ in range(12)]
    for k in range(12):
        m.Add(n[k]==12).OnlyEnforceIf(t12[k]); m.Add(n[k]==6).OnlyEnforceIf(t6[k])
    a=m.NewBoolVar(''); b=m.NewBoolVar(''); c=m.NewBoolVar('')
    m.AddExactlyOne([a,b,c,clean.Not()])
    m.Add(sum(t12)==1).OnlyEnforceIf(a); m.Add(sum(t6)==2).OnlyEnforceIf(b)
    for k in range(12): m.Add(n[k]==1).OnlyEnforceIf(c)
solver=cp_model.CpSolver(); solver.parameters.num_workers=1; solver.parameters.cp_model_presolve=False; solver.parameters.max_time_in_seconds=3000
st=solver.Solve(m); print('case A:',solver.StatusName(st), 'time %.1fs'%solver.WallTime())
if st in (cp_model.OPTIMAL,cp_model.FEASIBLE): print([s for s in range(V) if solver.Value(z[s])])
