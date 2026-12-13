import sys; sys.path.insert(0,'.')
import numpy as np, igraph as ig
from g6io import g6
for n in 'ABCDEF':
    A=g6(f'../../graphs/196/srg196_90_{n}.g6'); g=ig.Graph.Adjacency(A.tolist(),mode='undirected')
    k4=len(g.cliques(4,4)); aut=g.count_automorphisms(sh="fl")
    gc=g.complementer(loops=False); k4c=len(gc.cliques(4,4))
    print(n,k4,k4c,aut,flush=True)
