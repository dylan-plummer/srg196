"""Construct SRG(196,90,40,42) using only standard Python 3.

The vertex 4*(7*y+x)+i has label (y,x,L[i]). Bit 3*y+j toggles
column 0 at (y,4*y+R[j]) over F_7. See note/srg196.pdf, Section 3.
"""
import argparse
from hashlib import sha256
from pathlib import Path

R = (1, 2, 4)
L = (0,) + R
N = 196
EXAMPLES = {
    "A": 0,
    "B": (1 << 21) - 1,
    "C": sum(1 << (3*y) for y in range(7)),
    "D": 7,
    "E": 1,
    "F": 0x1A2B3,
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def site(y, x):
    return 7*(y % 7) + x % 7


def piece():
    """Index (a,x) by 7*L.index(a)+x. Store the four circulant block rows."""
    X = [[0]*28 for _ in range(28)]

    def add(a, b, k, val, transpose=False):
        for x in range(7):
            i, j = 7*L.index(a)+x, 7*L.index(b)+(x+k) % 7
            X[i][j] += val
            if transpose:
                X[j][i] += val

    add(0, 0, 0, 4)
    for a in R:
        add(a, a, 0, 3)
        add(a, a, a, -1)
        add(a, a, -a, -1)
        add(a, 0, 0, 1, True)
        for k, v in [(a, 1), (4*a, 1), (5*a, -1)]:
            add(a, 2*a % 7, k, v, True)
            add(a, 0, k, v, True)
    for i, row in enumerate(X):
        for j, col in enumerate(X):
            require(row[j] == col[i], "symmetry")
            require(sum(a*b for a, b in zip(row, col)) == 7*row[j], "X^2 = 7X")
    return X


def expanded():
    X = piece()
    Y = [[0]*N for _ in range(N)]
    for t in range(7):
        pos = [4*site(t+a, x)+i for i, a in enumerate(L) for x in range(7)]
        for i, p in enumerate(pos):
            for j, q in enumerate(pos):
                Y[p][q] = X[i][j]
    for i in range(49):
        for j in range(i):
            require(sum(abs(Y[4*i+a][4*j+b]) for a in range(4) for b in range(4)) == 1,
                    "intersite link")
    return Y


def local(y, x, mask):
    u = (x-4*y) % 7
    C = [[1 - 2*(i == j) for j in L] for i in L]
    if u not in R:
        return [[-v for v in row] for row in C]
    f = -1 if mask >> (3*y + R.index(u)) & 1 else 1
    return [[v*row[L.index(2*u % 7)]*(f if j == 0 else 1)
             for j, v in enumerate(row)] for row in C]


def matrices(mask=0):
    """Return the adjacency matrix A and negative regular Hadamard matrix H."""
    require(0 <= mask < 2**21, "invalid mask")
    B = [local(*divmod(s, 7), mask) for s in range(49)]
    Y = expanded()
    w = [sum(col) for b in B for col in zip(*b)]
    require(all(sum(c*d for c, d in zip(row, w)) == 7*q for row, q in zip(Y, w)),
            "switching vector")
    G = [[0]*N for _ in range(N)]
    for p, row in enumerate(Y):
        for q, val in enumerate(row):
            if val == 0:
                continue
            for i in range(4):
                for j in range(4):
                    G[p//4*4+i][q//4*4+j] += val*B[p//4][i][p % 4]*B[q//4][j][q % 4]
    H = [[14*(i == j)-x for j, x in enumerate(row)] for i, row in enumerate(G)]
    require(all(set(row) == {-1, 1} and row[i] == 1 and sum(row) == -14
                for i, row in enumerate(H)), "Hadamard entries and row sums")
    A = [[(1+x)//2 - (i == j) for j, x in enumerate(row)] for i, row in enumerate(H)]
    require(all(sum(row) == 90 and row[i] == 0 for i, row in enumerate(A)), "degrees")
    require(all(A[i][j] == A[j][i] for i in range(N) for j in range(i)), "adjacency symmetry")
    return A, H


def graph6(A):
    out = bytearray([126, 63, 66, 67])  # 196 = 3*64+4
    bits = [A[i][j] for j in range(N) for i in range(j)]
    bits.extend([0]*(-len(bits) % 6))
    for i in range(0, len(bits), 6):
        out.append(63 + sum(x << (5-j) for j, x in enumerate(bits[i:i+6])))
    return bytes(out) + b"\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mask", type=lambda s: int(s, 0), help="one 21-bit choice, decimal or 0x...")
    ap.add_argument("--out", type=Path, default=Path(__file__).resolve().parent)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    cases = EXAMPLES if args.mask is None else {f"m{args.mask:06x}": args.mask}
    for name, mask in cases.items():
        A, H = matrices(mask)
        data = graph6(A)
        fn = f"srg196_90_{name}.g6"
        (args.out/fn).write_bytes(data)
        print(f"{fn}  mask={mask:#08x}  SHA256={sha256(data).hexdigest()}")
        if name == "A":
            (args.out/"RSHCD196_minus.txt").write_text(
                "".join("".join("+" if v == 1 else "-" for v in row)+"\n" for row in H))
            (args.out/"srg196_105_A.g6").write_bytes(
                graph6([[(1-v)//2 for v in row] for row in H]))


if __name__ == "__main__":
    main()
