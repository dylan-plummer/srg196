"""Independent rebuild of the order-876 graphs from the paper (Sec. 5) + README conventions,
compare bit for bit with graphs/876, for all nu = 0..7.
argv: REPO [NU list, e.g. 0,3]"""
import sys, os, itertools as it, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from g6 import read_g6, is_srg
REPO = sys.argv[1]
NU = [int(a) for a in sys.argv[2].split(",")] if len(sys.argv) > 2 else list(range(8))
E = list(it.combinations(range(5), 2))
D = np.zeros((5, 10), dtype=np.int64)
for c, (i, j) in enumerate(E): D[i, c] = 1; D[j, c] = -1
Th = D.T @ D
assert (Th @ Th == 5*Th).all()
beta = [0, 1, 14, 21, 38, 69, 16, 40, 48, 25]
# Psi
Z2 = np.diag([1, -1]); F2 = np.array([[0, 1], [1, 0]]); C3 = np.ones((3, 3), dtype=np.int64) - 2*np.eye(3, dtype=np.int64)
J3 = np.ones((3, 3), dtype=np.int64); I3 = np.eye(3, dtype=np.int64)
B = {0: np.kron(I3, Z2), 1: np.kron(C3, F2 - Z2), 2: np.kron(J3, Z2) - np.kron(C3, F2)}
Psi = np.zeros((30, 30), dtype=np.int64)
for g in range(5):
    for h in range(5):
        d = min((g - h) % 5, (h - g) % 5)
        Psi[6*g:6*g+6, 6*h:6*h+6] = B[d]
assert (Psi == Psi.T).all() and (Psi @ Psi == 25*np.eye(30, dtype=np.int64)).all()
XPsi2 = 5*np.eye(30, dtype=np.int64) + Psi   # = 2 X_Psi
def lower(txt, n):
    rows = txt.split(); assert len(rows) == n
    M = np.zeros((n, n), dtype=np.int64)
    for i, r in enumerate(rows):
        assert len(r) == i + 1
        for j, ch in enumerate(r):
            M[i, j] = M[j, i] = {'+': 1, '-': -1}.get(ch, None) if ch in '+-' else int(ch)
    return M
PHI = lower("2 +2 ++2 ++02 +0+-2 +0-+02 +-00++2 0+0000-2 0+0000-02 00+00-00-2 00+00-0-002 000+-000-0+2 "
            "000+-00-0+002 0000000+-+-003 0000000+-00+--3 000000000+--+-+3", 16)
assert (PHI @ PHI == 5*PHI).all()
# X' from README
readme = open(os.path.join(REPO, 'README.md')).read()
blk = readme.split('```')[1]
XPR = lower(blk, 30)
assert (XPR @ XPR == 5*XPR).all()
def build_X(nu):
    pieces = []   # (sites per slot, 2*matrix)
    for t in range(72):
        if t % 24 in (1, 7, 13) and t >= 24: continue
        if t in (1, 7, 13):
            sites = []
            for r in (0, 1, 14, 21, 16):
                tri = [(t + r + 24*i) % 72 for i in range(3)]
                for s in tri: sites += [s, s]
            use_alt = (nu >> (1, 7, 13).index(t)) & 1
            pieces.append((sites, 2*XPR if use_alt else XPsi2, ('rep', t)))
            continue
        pieces.append(([(b + t) % 72 for b in beta], 2*Th, ('tr', t)))
    marked = set(s for P in pieces if P[2][0] == 'rep' for s in P[0])
    lab = [(0, 2), (3, 4), (1, 3), (1, 4), (0, 3), (2, 3), (0, 1), (1, 2), (0, 4), (2, 4)]
    perm = [E.index(e) for e in lab]
    for k in range(6):
        if k == 0:
            pi = [0, 12, 18, 30, 6, 36, 42, 54, 24, 48, 60, 72, 66]
        else:
            cl = [s for s in range(72) if s % 6 == k]
            pi = sorted(s for s in cl if s not in marked) + sorted(s for s in cl if s in marked) + [72]
        order = [3, 0, 4, 5, 1, 2, 6, 7, 8, 9, 10, 11, 12, 1, 2, 0]
        pieces.append(([pi[i] for i in order], 2*PHI, ('phi', k)))
        T = Th if k > 0 else 5*np.eye(10, dtype=np.int64) - Th
        pieces.append((pi[3:13], 2*T[np.ix_(perm, perm)], ('tile', k)))
    used = [0]*73; X2 = np.zeros((876, 876), dtype=np.int64); pos = []
    for sites, M, tag in pieces:
        idx = []
        for s in sites:
            idx.append(12*s + used[s]); used[s] += 1
        X2[np.ix_(idx, idx)] += M; pos.append(idx)
    assert used == [12]*73
    assert (X2 @ X2 == 10*X2).all()
    return X2, pieces, pos, perm
q = 11; sq = {(x*x) % q for x in range(1, q)}
H12 = np.ones((12, 12), dtype=np.int64)
for i in range(11):
    for j in range(11): H12[1+i, 1+j] = 1 if (i - j) % q in sq else -1
assert (H12 @ H12.T == 12*np.eye(12, dtype=np.int64)).all()
H = np.kron(np.eye(73, dtype=np.int64), H12)
STARS = {10: 4, 11: 1, 23: 1, 32: 0, 33: 2, 36: 2, 39: 2, 41: 0, 43: 0, 50: 1, 51: 0, 53: 2, 59: 1, 62: 2, 68: 0, 69: 4, 70: 1}
CIRC = {3: '0243', 6: '0234', 10: '0123', 11: '013', 16: '124', 17: '123', 18: '134', 19: '034', 20: '124', 21: '012',
        22: '1324', 23: '123', 28: '034', 29: '012', 38: '023', 50: '1243', 56: '014', 59: '0243', 60: '034', 69: '01324'}
def zO(seq):
    v = [int(c) for c in seq]; arcs = list(zip(v, v[1:] + v[:1])); z = np.zeros(10, dtype=np.int64)
    for a, b in arcs:
        if a < b: z[E.index((a, b))] += 1
        else: z[E.index((b, a))] -= 1
    return z
I = np.eye(876, dtype=np.int64); Jn = np.ones((876, 876), dtype=np.int64)
for nu in NU:
    X2, pieces, pos, perm = build_X(nu)
    G2 = H @ X2 @ H.T; assert (G2 % 2 == 0).all(); G = G2//2
    S = G - 25*I
    assert (np.diag(S) == 0).all() and set(np.unique(S[~np.eye(876, dtype=bool)])) == {-1, 1}
    assert (S @ S == 10*S + 875*I).all()
    wp = np.zeros(876, dtype=np.int64); wm = np.zeros(876, dtype=np.int64)
    for (sites, M, tag), idx in zip(pieces, pos):
        if tag[0] == 'tr' and tag[1] in STARS: wp[idx] = D[STARS[tag[1]]]
        if tag[0] == 'tr' and tag[1] in CIRC: wm[idx] = zO(CIRC[tag[1]])
        if tag == ('tile', 0): wp[idx] = zO('01234')[perm]
        if tag == ('tile', 5): wm[idx] = zO('04213')[perm]
    for w, th in ((wp, 5), (wm, 0)):
        assert all(np.count_nonzero(w[12*s:12*s+12]) == 1 for s in range(73))
        assert (X2 @ w == 2*th*w).all()
    vp = H @ wp; vm = H @ wm
    Ap = (Jn - I - S*np.outer(vp, vp))//2
    Am = (Jn - I - S*np.outer(vm, vm))//2
    s0 = S[0].copy(); s0[0] = 1
    S0 = (S*np.outer(s0, s0))[1:, 1:]
    A0 = (np.ones((875, 875), dtype=np.int64) - np.eye(875, dtype=np.int64) - S0)//2
    out = [nu]
    for name, A, par in (('875_432', A0, (875, 432, 210, 216)), ('876_420', Ap, (876, 420, 198, 204)),
                         ('876_425', Jn - I - Am, (876, 425, 208, 204))):
        F = read_g6(os.path.join(REPO, 'graphs/876', f'srg{name}_{nu}.g6'))
        out.append((name, 'file srg', is_srg(F, *par), 'rebuild==file', bool((F == A).all())))
    out.append(('A- degree', set(Am.sum(1).tolist())))
    assert all(x[2] and x[4] for x in out[1:4]), out
    print(*out, flush=True)
