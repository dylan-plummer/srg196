# A negative regular symmetric Hadamard matrix of order 196, and an equiangular tight frame of 876 vectors

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25167340.svg)](https://doi.org/10.5281/zenodo.25167340)

Graphs, code and a preprint (`note/srg196.pdf`) for the results below (Dylan Plummer, 13 December 2026).

Archived on Zenodo: [doi:10.5281/zenodo.25167340](https://doi.org/10.5281/zenodo.25167340).

## Results

| object | status in Brouwer's table (checked 13 Dec 2026) | here |
|---|---|---|
| RSHCD(196, −): symmetric Hadamard matrix, diagonal +1, row sums −14 | open ("RSHCD–?") | explicit; `graphs/196/RSHCD196_minus.txt` |
| srg(196, 90, 40, 42) and complement (196, 105, 56, 56) | open | exactly 99,952 isomorphism classes in the family (Theorem 1.2) |
| real ETF of 876 vectors in R^365 (regular two-graph, Seidel eigenvalues 35, −25) | no construction listed by Fickus–Mixon | explicit |
| srg(875, 432, 210, 216), srg(876, 420, 198, 204), srg(876, 450, 228, 234) and complements | open | at least 5040^73 > 1.89 · 10^270 classes each (Theorem 1.3); 24 explicit graphs |

- **RSHCD(196, −).**
  - Its existence was claimed by Ionin and Shrikhande (Thm 8.2.26(iii)) and quoted in Brouwer–Haemers, *Spectra of Graphs*, §10.5.1.
  - Cohen and Pasechnik (Des. Codes Cryptogr. 84 (2017), §7) could not reproduce it, and the errata to *Spectra of Graphs* correct (196, ±1) to (196, 1) on p. 160.
  - u = 7 is the smallest open case of RSHCD(4u², −) in Brouwer's table.
- **The construction is local.**
  - There are 49 sites in F₇², each with four slots.
  - Seven copies of a 28 × 28 matrix X₀ with X₀² = 7X₀ give every pair of sites exactly one ±1 contact.
  - At each site sits a Hadamard matrix of order 4, chosen so that its column sums form a 7-eigenvector of X.
  - The same principle with order-12 Hadamard matrices at 73 sites gives the ETF of 876 vectors.
- **Credit.** Both constructions, and the count of Theorem 1.2, were found by GPT 6.3 Astra (OpenAI). The independent audits, the count for order 876, the figures and a first draft of the text were produced with Claude Opus 5.5 (Anthropic). The author has verified every proof and computational claim.

## Layout

- `note/`: the preprint (`srg196.tex`, `srg196.pdf`, TikZ figures in `figures/`).
- `graphs/196/`:
  - `srg196_90_{A..F}.g6`: the six graphs of Table 1;
  - `srg196_105_A.g6`: the complement of A;
  - `RSHCD196_minus.txt`: the matrix M for A, rows of `+`/`-`;
  - `classes.csv`: one mask and the automorphism group order for each of the 99,952 classes. Each mask is the smallest in its orbit, so the Table 1 masks need not appear literally.
- `graphs/876/`: `srg875_432_ν.g6`, `srg876_420_ν.g6`, `srg876_425_ν.g6` for ν = 0..7 (see *Order-876 variants* below). The degree-425 file is the complement of A₋ (degree 450) in the note.
- `construct/`: the original generators and verifiers (`construct196.py`, `verify196.py`, `partition196.py`, `classes196.py`, `construct876.py`, `verify876.py`). They use only the standard library.
- `verify/196/`, `verify/876/`: independent checks, written from the note.
  - `verify/196/rebuild.py` and `check_g6.py` reconstruct X from the text and compare with every file in `graphs/196` bit for bit. `classes_check.py` (FULL) computes bliss canonical forms of all 99,952 classes; `classes_check.log` is its output.
  - `verify/876/rebuild.py` reconstructs X for ν = 0 and checks the srg identities; `verify/876/files/compare_files.py` rebuilds all eight variants and compares with all 24 files in `graphs/876` bit for bit; `files/k4inv.py` and `files/clq_all.py` (FULL) give the invariants below, with reference outputs `*.out`.
  - The other scripts check the lemmas named in `verify_all.sh`. `caseA.py` and `caseA_nopre.py` show with CP-SAT, with and without presolve, that (F6) has no solution.
  - `verify/876/independent/` is a second, separate reconstruction with its own checks of (F1)–(F7), including the exact backtracking proof of (F6) described in the note (no solutions). As a control, when only ten specific sites are constrained, backtracking finds six solutions, CP-SAT finds no others (`f6_crossval2`) and accepts all six (`f6_crossval3`). `symm.py` also writes an optional GAP script `aut_h0.g` for the group 𝒞 ≅ M₁₂ (order 95,040).
- `verify_all.sh`: runs everything. The scripts print their results for comparison with the note; the rebuilds and file comparisons assert.
  - `./verify_all.sh`: main checks, about 15–30 minutes.
  - `FULL=1 ./verify_all.sh` also computes canonical forms of all 99,952 classes (about 2 hours on 8 cores), bliss |Aut| of the 24 order-876 graphs (about 1.5 hours) and the variant invariants below.

Requirements: Python 3.10+, numpy, python-igraph (with bliss), ortools (tested with 9.15); GAP only for the optional `aut_h0.g`.

**Regenerating the data.** `python3 construct/construct196.py --out DIR` writes the six graphs of Table 1, the complement and the matrix file (`--mask 0x...` for any other member); `python3 construct/verify196.py` checks `graphs/196`; `python3 construct/classes196.py --csv FILE` writes `classes.csv`; `python3 construct/partition196.py` checks the finite facts of Lemma 4.2; `python3 construct/construct876.py --out DIR` writes the 24 order-876 files and `python3 construct/verify876.py graphs/876` checks them. These scripts use only the standard library and reproduce the files byte for byte.

## Order-876 variants (not needed for the theorems)

**Integral replacement.** The thirty-slot matrix X_Ψ of the note can be replaced by an integral matrix X′ with the analogous properties:
- X′² = 5X′ and rank 15;
- one slot with diagonal 3 and one with diagonal 2 at each site (unlike X_Ψ, the slot with diagonal 3 is k = 1 at some sites);
- no contact inside a triple, and a *single* ±1 contact between any two sites in different triples.

Using X′ for any subset of the three replacements gives a matrix satisfying (R1)–(R3). The sign vectors of Prop. 5.4 vanish on the replacements, so the existence proof holds for each of the 2³ choices. They are indexed by ν ∈ {0, …, 7}: the binary digits of ν, from the least significant, select X′ at t = 1, 7, 13. The note's construction is ν = 0.

Lower triangle of X′, row by row including the diagonal (`+` = 1, `-` = −1), with slot 6g + 2i + k for site i of triple g and slot k:

```
2
03
002
0003
00003
000002
00+0002
-0000-03
00+000002
+0000-0003
00+00000002
-0000+000003
00+000+0+0-02
+0000+00000003
00+000+0-0+0002
-0000-0000000003
00+000-0+0+000002
+0000-000000000003
0000-00000-0+000003
0+0+000+0-00000-0+02
0000-000-00000+000003
0+0+000-000-0-000-0002
0000+0+000000000-000003
0+0+00000+0+0+0+00000002
0000-0+000000000-0-0-0-03
0-0+00000-0-0+0+0000000002
0000+00000-0+00000-0+0-0003
0-0+000+0+00000-0-0000000002
0000+000-00000+000+0-0-000003
0-0+000-000+0-000+000000000002
```

**Invariants.** Numbers of 4-cliques in the files `graphs/876/*_ν.g6`. The last column is the complement of A₋.

| ν | (875,432,210,216) | (876,420,198,204) | (876,425,208,204) |
|---|---:|---:|---:|
| 0 | 330981644 | 277207704 | 330006004 |
| 1 | 330982784 | 277207344 | 330005696 |
| 2 | 330983232 | 277207736 | 330005220 |
| 3 | 330984276 | 277207360 | 330004544 |
| 4 | 330980368 | 277207556 | 330005840 |
| 5 | 330981556 | 277207036 | 330005676 |
| 6 | 330981348 | 277207764 | 330004528 |
| 7 | 330982440 | 277207228 | 330003996 |

- **Non-isomorphism and symmetry.**
  - In each column the eight graphs are pairwise non-isomorphic (the counts differ).
  - Each graph has trivial automorphism group. At every vertex, sort the 4-clique counts of the incident edges; these sorted lists are pairwise distinct, so every automorphism fixes every vertex. bliss independently reports |Aut| = 1 for all 24 graphs.
- **2-ranks.** If ν has b binary digits equal to 1, the three columns have 2-ranks 156 − 4b, 158 − 4b, and 158 − 4b (the last for A + I, as the degree is odd).
- **Clique number.** In all eight graphs of order 875, the neighborhood of vertex 0 has clique number 12.

## Conventions

- **Order 196.**
  - The vertex at site (y, x) in row ℓ of H_s is numbered 4(7y + x) + i, where ℓ is the i-th element of (0, 1, 2, 4).
  - A mask is a 21-bit integer. Bit 3y + j means that column 0 of H_s is negated at the site (y, 4y + 2^j).
- **Order 876.**
  - Vertex 12s + x is row x of H_s, for s ∈ Z₇₂, and ∞ = 72.
  - Slot k at each site uses column k of the bordered Paley matrix H₁₂.
  - Slots at a site are numbered in order of first use. The pieces are taken in this order:
    1. the translates for t = 0, 1, …, 71, with the replacement X_Ψ (or X′) at t = 1, 7, 13 and nothing at t ≡ 1, 7, 13 (mod 24), t ≥ 24;
    2. then, for each class κ = 0, …, 5, the copy of Φ followed by the root tile.
  - Inside a piece, slots are taken in the order listed in the note; the sites of a triple of a replacement are t + r, t + r + 24, t + r + 48 (mod 72).
  - The order-875 graph is the descendant at vertex 0: switch so that vertex 0 is isolated, delete it, and number the remaining vertices 0, …, 874 in order.

## License

CC BY 4.0 (see `LICENSE` and `LICENSE-CC-BY-4.0.txt`).
