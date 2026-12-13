"""Independent graph6 check. No constructor, numerical libraries, or assertions."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
from sys import argv


def check(condition, message):
    if not condition:
        raise ValueError(message)


def decode(path):
    raw = path.read_bytes().rstrip(b"\r\n")
    check(raw[0] == 126 and raw[1] != 126, "bad graph6 header")
    check(all(63 <= c <= 126 for c in raw), "bad graph6 character")
    n = sum((raw[i] - 63)*64**(3-i) for i in (1, 2, 3))
    check(n == 196 and len(raw) == 4 + (n*(n-1)//2 + 5)//6, "wrong order or length")
    bits = iter(bit for c in raw[4:] for bit in format(c-63, "06b"))
    N = [set() for _ in range(n)]
    for j in range(n):
        for i in range(j):
            if next(bits) == "1":
                N[i].add(j)
                N[j].add(i)
    check(set(bits) <= {"0"}, "bad padding")
    return N


def srg(N, k, lam, mu):
    check(len(N) == 196, "order")
    check(all(len(row) == k and i not in row for i, row in enumerate(N)), "degree or loop")
    counts = Counter()
    cliques = 0
    for i, row in enumerate(N):
        for j in range(i):
            edge = j in row
            check(edge == (i in N[j]), "asymmetry")
            common = row & N[j]
            check(len(common) == (lam if edge else mu), f"bad common neighbors at {i},{j}")
            counts[edge, len(common)] += 1
            if edge:
                # Count cliques with the two largest vertices i and j.
                earlier = {x for x in common if x < j}
                for x in earlier:
                    cliques += sum(y < x for y in N[x] & earlier)
    check(counts == Counter({(True, lam): 98*k, (False, mu): 98*(195-k)}), "pair totals")
    return cliques


def hadamard(N):
    full = (1 << 196) - 1
    # Negative entries of H=2(A+I)-J. Inner products by symmetric difference.
    neg = [full ^ (1 << i) ^ sum(1 << j for j in row) for i, row in enumerate(N)]
    check(all(196-2*z.bit_count() == -14 and not (z >> i & 1)
              for i, z in enumerate(neg)), "row sum or diagonal")
    for i, a in enumerate(neg):
        for b in neg[:i]:
            check((a ^ b).bit_count() == 98, "nonorthogonal pair")
    return ["".join("-" if z >> i & 1 else "+" for i in range(196)) for z in neg]


def main():
    here = Path(__file__).resolve().parent.parent / "graphs" / "196"
    paths = [Path(s) for s in argv[1:]] or sorted(here.glob("srg196_90_?.g6"))
    check(len(paths) == 6 or len(argv) > 1, "missing sample")
    for path in paths:
        N = decode(path)
        c = srg(N, 90, 40, 42)
        comp = [set(range(196)) - row - {i} for i, row in enumerate(N)]
        d = srg(comp, 105, 56, 56)
        H = hadamard(N)
        if path.name == "srg196_90_A.g6" and len(argv) == 1:
            check(H == (here/"RSHCD196_minus.txt").read_text().splitlines(), "matrix file")
            check(comp == decode(here/"srg196_105_A.g6"), "complement file")
        print(path.name, "PASS", f"K4={c}", f"complement_K4={d}",
              "SHA256="+sha256(path.read_bytes()).hexdigest())
    print("Per graph: 196 vertices, 8820 edges with 40 common neighbors,"
          " 10290 nonedges with 42. Complement and RSHCD(196,-) verified.")


if __name__ == "__main__":
    main()
