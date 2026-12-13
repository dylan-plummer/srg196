"""(1) Aut(H0) order and the column image A; (2) symmetries of X: permutations of slots preserving site
partition, diagonal and |X|; also variants (no site partition; signed version)."""
import sys, numpy as np, igraph as ig, subprocess
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from mybuild import *

# (1) Hadamard graph: rows r_i^e (i,e) -> 2*i+(e<0), cols c_j^d -> 24 + 2*j+(d<0)
edges = []
for i in range(12):
    for e in (1, -1):
        for j in range(12):
            for d in (1, -1):
                if e * d * H0[i, j] == 1:
                    edges.append((2 * i + (e < 0), 24 + 2 * j + (d < 0)))
g = ig.Graph(n=48, edges=edges)
col = [0] * 24 + [1] * 24
print('|Aut(H0)| (bliss, row/col colored)', g.count_automorphisms(color=col))
gens = g.automorphism_group(color=col)
# image on columns: column j -> pair {24+2j, 24+2j+1}
colgens = []
for p in gens:
    q = []
    for j in range(12):
        im = p[24 + 2 * j]
        q.append((im - 24) // 2)
    colgens.append(q)
gapgens = ','.join('PermList([' + ','.join(str(v + 1) for v in q) + '])' for q in colgens)
gfull = ','.join('PermList([' + ','.join(str(v + 1) for v in p) + '])' for p in gens)
gap = f'G:=Group({gfull});; Print("full order ",Size(G),"\\n"); A:=Group({gapgens});; Print("A order ",Size(A)," transitivity ",Transitivity(A,[1..12]),"\\n");'
open('aut_h0.g', 'w').write(gap + '\nQUIT;\n')

# (2) symmetry of X (mask 0)
for mask in (0,):
    X2, owner, pcs, marked = build_X(mask)
    n = 876
    vcol = []
    E = []
    # slot vertices 0..875 colored by diagonal; site vertices 876..948 color 2; half-weight edges subdivided (color 3)
    for v in range(n):
        vcol.append(0 if X2[v, v] == 4 else 1)
    for s in range(73):
        vcol.append(2)
        for k in range(12): E.append((876 + s, 12 * s + k))
    nxt = 876 + 73
    nsingle = nhalf = 0
    for a_ in range(n):
        for b_ in range(a_ + 1, n):
            v = abs(X2[a_, b_])
            if v == 2:
                E.append((a_, b_)); nsingle += 1
            elif v == 1:
                E.append((a_, nxt)); E.append((nxt, b_)); vcol.append(3); nxt += 1; nhalf += 1
            else:
                assert v == 0
    gX = ig.Graph(n=nxt, edges=E)
    print('mask', mask, 'single entries', nsingle, 'half entries', nhalf,
          '|Aut(|X|, sites, diag)|', gX.count_automorphisms(color=vcol))
    # without the site partition (just |X| and diag) for information
    gY = ig.Graph(n=nxt, edges=[e for e in E if not (876 <= e[0] < 949)])
    vc2 = vcol[:]
    print('   |Aut(|X|, diag)| without site vertices (site vertices isolated)', gY.count_automorphisms(color=vc2))
