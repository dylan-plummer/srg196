#!/usr/bin/env bash
# Run the verification scripts. Needs Python 3.10+ with numpy, python-igraph (bliss) and ortools.
# Scripts print their results; compare them with the note and README. Assertions stop the run on a
# wrong rebuild or file comparison.
# Usage: ./verify_all.sh          main checks (about 15-30 minutes)
#        FULL=1 ./verify_all.sh   also: canonical forms of all 99,952 classes (about 2 hours on 8 cores),
#                                 bliss |Aut| of the 24 order-876 graphs (about 1.5 hours), the README
#                                 variant invariants (4-cliques, vertex signatures, 2-ranks) and clique numbers
set -euo pipefail
PY=${PY:-python3}
ROOT=$(cd "$(dirname "$0")" && pwd)
export MPLCONFIGDIR=${MPLCONFIGDIR:-$(mktemp -d)}

echo "== order 196: rebuild from the note, compare with graphs/196"
cd "$ROOT/verify/196"
$PY rebuild.py
$PY check_g6.py
echo "== order 196: Lemma 4.2 (G1)-(G4)"
$PY facts196.py
echo "== order 196: Table 1 (4-cliques, automorphism orders)"
$PY inv196.py
echo "== order 196: Lemma 4.3 directly on ten graphs"
$PY sites188.py
if [ "${FULL:-0}" = 1 ]; then
  echo "== order 196: Theorem 1.2, canonical forms of all orbit representatives"
  $PY classes_check.py
fi

echo "== order 876: rebuild from the note"
cd "$ROOT/verify/876"
$PY rebuild.py
$PY desc.py
$PY rank2.py
$PY alt.py
echo "== order 876: third reconstruction, compare with all 24 files in graphs/876 bit for bit"
$PY files/compare_files.py "$ROOT"
echo "== order 876: Lemma 5.5 (F1)-(F7)"
$PY countchecks.py
$PY sixsix.py
$PY triples.py
$PY caseB.py
echo "== order 876: (F6) by CP-SAT, with and without presolve"
$PY caseA.py
$PY caseA_nopre.py
echo "== order 876: second reconstruction with its own checks of (F1)-(F7), exact (F6) backtracking"
cd "$ROOT/verify/876/independent"
$PY facts.py 0
$PY f1f2.py
$PY f6_search.py 0
$PY symm.py
echo "== order 876: control for (F6): only ten sites constrained; CP-SAT finds no solution besides"
echo "   the six found by backtracking (crossval2) and accepts all six (crossval3)"
$PY f6_crossval2.py 0,6,9,11,12,16,18,19,20,24
$PY f6_crossval3.py 0,6,9,11,12,16,18,19,20,24
if [ "${FULL:-0}" = 1 ]; then
  cd "$ROOT/verify/876"
  echo "== order 876: bliss |Aut| and canonical forms of the 24 graphs"
  $PY check_g6.py ../../graphs/876
  echo "== order 876: README variants: 4-cliques, vertex signatures, 2-ranks; clique number of N(0)"
  $PY files/k4inv.py "$ROOT"
  $PY files/clq_all.py "$ROOT"
fi
echo "ALL DONE"
