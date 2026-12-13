"""One mask per isomorphism class for the order-196 family of note/srg196.pdf.
With --csv write the representative masks and the orders of their automorphism
groups. To build a graph use construct196.py --mask 0x... --out DIRECTORY.
"""
from collections import Counter
from itertools import product
import argparse
from pathlib import Path

R = (1, 2, 4)


def tables(a, b):
    images = [1 << (3*((a*y+b) % 7) + R.index(a*u % 7)) for y in range(7) for u in R]
    return tuple([sum(bit for j, bit in enumerate(images[k:k+7]) if w >> j & 1)
                  for w in range(128)] for k in (0, 7, 14))


ACTION = [tables(a, b) for a in R for b in range(7)]


def orbit(m):
    return {X[m & 127] | Y[m >> 7 & 127] | Z[m >> 14] for X, Y, Z in ACTION}


def representatives():
    used = bytearray(1 << 21)
    for m in range(1 << 21):
        if used[m]:
            continue
        words = orbit(m)
        for x in words:
            if used[x]:
                raise RuntimeError("overlapping orbits")
            used[x] = 1
        yield m, 21 // len(words)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", type=Path)
    args = ap.parse_args()
    entries = list(representatives())
    counts = Counter(a for _, a in entries)
    if counts != {1: 99822, 3: 126, 7: 2, 21: 2}:
        raise RuntimeError(counts)
    if args.csv:
        with args.csv.open("w", encoding="ascii") as f:
            f.write("mask,aut_order\n")
            for m, a in entries:
                f.write(f"{m:#08x},{a}\n")
    print("Classes", len(entries))
    print("Aut order, classes, labeled masks")
    for a, n in sorted(counts.items()):
        print(a, n, n*(21//a))


if __name__ == "__main__":
    main()
