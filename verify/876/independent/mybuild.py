"""Independent reconstruction of X from the text of note/srg196.tex (second independent reconstruction).
Written from the paper only; does not import the authors' scripts.
Slot numbering convention follows the README Conventions ("order of first use")."""
import numpy as np
from itertools import combinations

EDGES = [(i, j) for i in range(5) for j in range(i + 1, 5)]  # lex order
EIDX = {e: k for k, e in enumerate(EDGES)}

def Dmat():
    D = np.zeros((5, 10), dtype=int)
    for k, (i, j) in enumerate(EDGES):
        D[i, k] = 1; D[j, k] = -1
    return D

D = Dmat()
T = D.T @ D

def parse_lower(rows, n):
    M = np.zeros((n, n), dtype=int)
    assert len(rows) == n, len(rows)
    for i, r in enumerate(rows):
        assert len(r) == i + 1, (i, r)
        for j, ch in enumerate(r):
            v = {'+': 1, '-': -1}.get(ch)
            if v is None:
                v = int(ch)
            M[i, j] = v; M[j, i] = v
    return M

B_ROWS = "2 +2 ++2 ++02 +0+-2 +0-+02 +-00++2 0+0000-2 0+0000-02 00+00-00-2 00+00-0-002 000+-000-0+2 000+-00-0+002 0000000+-+-003 0000000+-00+--3 000000000+--+-+3".split()
B = parse_lower(B_ROWS, 16)

XP_ROWS = ("2 03 002 0003 00003 000002 00+0002 -0000-03 00+000002 "
           "+0000-0003 00+00000002 -0000+000003 00+000+0+0-02 "
           "+0000+00000003 00+000+0-0+0002 -0000-0000000003 "
           "00+000-0+0+000002 +0000-000000000003 0000-00000-0+000003 "
           "0+0+000+0-00000-0+02 0000-000-00000+000003 "
           "0+0+000-000-0-000-0002 0000+0+000000000-000003 "
           "0+0+00000+0+0+0+00000002 0000-0+000000000-0-0-0-03 "
           "0-0+00000-0-0+0+0000000002 0000+00000-0+00000-0+0-0003 "
           "0-0+000+0+00000-0-0000000002 0000+000-00000+000+0-0-000003 "
           "0-0+000-000+0-000+000000000002").split()
XP = parse_lower(XP_ROWS, 30)

# five-triple piece
Z = np.array([[1, 0], [0, -1]]); F = np.array([[0, 1], [1, 0]])
I3 = np.eye(3, dtype=int); J3 = np.ones((3, 3), dtype=int); E = J3 - 2 * I3
blk = {0: np.kron(I3, Z), 1: np.kron(E, F - Z), 2: np.kron(J3, Z) - np.kron(E, F)}
Y = np.zeros((30, 30), dtype=int)
for g in range(5):
    for h in range(5):
        dist = min((g - h) % 5, (h - g) % 5)
        Y[6 * g:6 * g + 6, 6 * h:6 * h + 6] = blk[dist]
XY2 = 5 * np.eye(30, dtype=int) + Y  # = 2 X_Y

A_START = [0, 1, 14, 21, 38, 69, 16, 40, 48, 25]
INF = 72
NSITES = 73
REPL_T = [1, 7, 13]
BVALS = [0, 1, 14, 21, 16]


def pieces(mask=0, order='paper'):
    """Return list of pieces: (name, list of site per slot, matrix (scaled by 2 => int), scale)."""
    out = []
    repl = {}
    for t in REPL_T:
        sites = []
        for b in BVALS:
            for i in range(3):
                s = (t + b + 24 * i) % 72
                sites += [s, s]
        repl[t] = sites
    marked = set(s for t in REPL_T for s in repl[t])
    trans = []
    for t in range(72):
        if t % 24 in REPL_T:
            if t in REPL_T:
                idx = REPL_T.index(t)
                if (mask >> idx) & 1:
                    trans.append(('XP%d' % t, repl[t], 2 * XP))
                else:
                    trans.append(('XY%d' % t, repl[t], XY2.copy()))
            continue
        trans.append(('tau%d' % t, [(A_START[k] + t) % 72 for k in range(10)], 2 * T))
    fills = []
    for g in range(6):
        if g == 0:
            p = [0, 12, 18, 30, 6, 36, 42, 54, 24, 48, 60, INF, 66]
        else:
            grp = [x for x in range(72) if x % 6 == g]
            un = sorted(x for x in grp if x not in marked)
            mk = sorted(x for x in grp if x in marked)
            assert len(un) == 3 and len(mk) == 9
            p = un + mk + [INF]
        bsites = [p[3], p[0], p[4], p[5], p[1], p[2]] + p[6:13] + [p[1], p[2], p[0]]
        fills.append(('B%d' % g, bsites, 2 * B))
        lab = [(0, 2), (3, 4), (1, 3), (1, 4), (0, 3), (2, 3), (0, 1), (1, 2), (0, 4), (2, 4)]
        # tile: slot for point p_{3+m} is edge lab[m]; T indexed by lex edges
        perm = [EIDX[e] for e in lab]
        Tt = T if g > 0 else 5 * np.eye(10, dtype=int) - T
        M = Tt[np.ix_(perm, perm)]
        fills.append(('tile%d' % g, p[3:13], 2 * M))
    if order == 'paper':
        return trans + fills, marked
    elif order == 'alt':  # all translates first, then replacements, then fillings
        tr = [x for x in trans if x[0].startswith('tau')]
        rp = [x for x in trans if not x[0].startswith('tau')]
        return tr + rp + fills, marked
    raise ValueError


def build_X(mask=0, order='paper'):
    """Return X2 = 2X (integer), site-of-slot array (slot index = 12*site+local), piece list."""
    pcs, marked = pieces(mask, order)
    used = [0] * NSITES
    X2 = np.zeros((876, 876), dtype=int)
    owner = np.full(876, -1)
    slotinfo = []
    for pi, (name, sites, M) in enumerate(pcs):
        idx = []
        for s in sites:
            k = used[s]; used[s] += 1
            assert k < 12, (name, s)
            idx.append(12 * s + k)
        idx = np.array(idx)
        assert np.all(owner[idx] == -1)
        owner[idx] = pi
        X2[np.ix_(idx, idx)] += M
        slotinfo.append((name, idx))
    assert all(u == 12 for u in used), used
    return X2, owner, pcs, marked


def paley12():
    q = 11
    sq = set((x * x) % q for x in range(1, q))
    H = np.ones((12, 12), dtype=int)
    for i in range(11):
        for j in range(11):
            H[1 + i, 1 + j] = 1 if ((i - j) % q) in sq else -1
    return H

H0 = paley12()
