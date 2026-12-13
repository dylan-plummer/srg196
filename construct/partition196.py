"""Finite checks in the isomorphism proof, independent of the constructor.
For four rows from a single site, the absolute row-product sum is 188.
This code checks bounds on all other multiplicities. No graph isomorphism
software is used. Integer encoding of (y,x) is 7*y+x.
"""
from itertools import combinations, product
from collections import Counter

R = (1, 2, 4)
sites = set(range(49))


def require(b):
    if not b:
        raise RuntimeError("certificate failure")


def link(i, j):
    """Label on the i side, and sign of the off-diagonal X entry."""
    y, x = divmod(i, 7)
    v, z = divmod(j, 7)
    a, b = (v-y) % 7, (z-x) % 7
    if a == 0:
        return (b if b in R else 7-b), -1
    slope = b * pow(a, -1, 7) % 7
    sign = -1 if slope in (2, 5) else 1
    if a in R:
        return (a if slope in (1, 4, 5) else 0), sign
    d = 7-a
    return (2*d % 7 if slope in (1, 4, 5) else d), sign


F = {(i, j): link(i, j)[0] for i in sites for j in sites if i != j}
for (i, j), a in F.items():
    require((i//7-a) % 7 == (j//7-F[j, i]) % 7)
    require(link(i, j)[1] == link(j, i)[1])


def split(i):
    y, x = divmod(i, 7)
    return (x-4*y) % 7 in R


def zero_sum(t, P):
    # Product of four columns of the local order-4 Hadamard B has zero
    # sum unless the four labels occur evenly or are all different.
    vals = Counter(F[t, i] for i in P)
    return len(vals) < 4 and any(x % 2 for x in vals.values())


def translate(P, y=0, x=0):
    return tuple(sorted(7*((s//7+y) % 7)+(s+x) % 7 for s in P))


def exception(P):
    # Keep only destination sites where the four target columns have a
    # fixed product. This includes all sites with two equal pairs of labels
    # and all unsplit sites. On four distinct columns of -C the product is -1.
    T = [t for t in sites.difference(P)
         if not split(t) or len({F[t, i] for i in P}) < 4]
    require(not any(zero_sum(t, P) for t in T))
    negatives = 0
    for t in T:
        sg = -1 if len({F[t, i] for i in P}) == 4 else 1
        for i in P:
            sg *= link(i, t)[1]
        if sg == -1:
            negatives |= 1 << t
    # Enlarge the set of possible source rows to arbitrary signs on
    # the four slots, modulo an overall sign at each source.
    words = {negatives}
    for i in P:
        for a in R:
            mask = sum(1 << t for t in T if F[i, t] == a)
            words |= {w ^ mask for w in words}
    minority = min(min(w.bit_count(), len(T)-w.bit_count()) for w in words)
    require(minority >= 4)
    return len(T), minority


def main():
    others = range(1, 49)
    # Exactly two sites of odd multiplicity. At most one additional site
    # can be present, so at most one of these zeros must be discounted.
    b = min(sum(F[t, 0] != F[t, i] for t in sites-{0, i}) for i in others)
    require(b == 28)
    print("Two odd sites, minimum disagreements", b)

    # Two rows at each of two sites. A pair of distinct rows of a Hadamard
    # has two agreements, two disagreements, independent of column flips.
    pairs = list(combinations((0,)+R, 2))
    b = max(abs(sum(1 if (F[0,t] in p) == (F[i,t] in q) else -1
                    for t in sites-{0,i})) for i in others for p, q in product(pairs, repeat=2))
    require(b == 15)
    print("Two doubled sites, maximum absolute external sum in units of four", b)

    # For the zero-sum count all translations preserve labels.
    P0 = (0, 8, 16, 40)
    baseline = set()
    for s in P0:
        baseline.add(translate(P0, -(s//7), -(s % 7)))
    exceptional = set()
    minimum = 49
    for tail in combinations(others, 3):
        P = (0,) + tail
        n = sum(zero_sum(t, P) for t in sites.difference(P))
        if n < 3:
            exceptional.add(P)
        else:
            minimum = min(minimum, n)
    require(exceptional == baseline and minimum == 18)
    print("Exceptional sets containing 0", sorted(exceptional))
    print("Other sets of four distinct sites, minimum zero sums", minimum)
    # Translations by (b,4b) preserve u, so seven representatives suffice.
    print("Exceptional translates, sizes and minimum minority counts")
    for z in range(7):
        print(z, *exception(translate(P0, 0, z)))
    print("PASS")


if __name__ == "__main__":
    main()
