"""Clique number of the neighborhood of vertex 0 in every graph of order 875 in graphs/876.
argv: REPO"""
import sys, os, glob, time, numpy as np, igraph as ig
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from g6 import read_g6
for f in sorted(glob.glob(os.path.join(sys.argv[1], 'graphs/876/srg875_432_*.g6'))):
    A = read_g6(f); N = np.flatnonzero(A[0]); t = time.time()
    G = ig.Graph.Adjacency(A[np.ix_(N, N)].tolist(), mode='undirected')
    w = G.clique_number(); assert w == 12, (f, w)
    print(os.path.basename(f), 'deg', len(N), 'clique number of N(0):', w, 'time %.0fs' % (time.time() - t), flush=True)
