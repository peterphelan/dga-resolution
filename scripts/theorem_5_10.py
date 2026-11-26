"""Theorem 5.10: for n < 5 the resolution of K_n has a DGA structure in every characteristic.

For n <= 2 there is nothing to check. On K_3 the Leibniz rule determines the product. On K_4 it
leaves C0, C1, C2, and the thesis takes C0 = -1/2, C1 = 1/2, C2 = -1/2 in characteristic 0 and
C0 = C1 = C2 = 0 in every characteristic (C2 as in code 6.2, i.e. the C2 of Lemma 5.6 minus 1).
For each choice the Leibniz rule, associativity and graded commutativity are checked on all pairs
and triples of generators.

    python scripts/theorem_5_10.py
"""

import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from dga.product import Product, log
from dga.resolution import complete_graph

# Products from the dictionary of code 6.4 (C0 = C1 = C2 = 0) shown after the proof.
THESIS = [
    ("e[1,2]f[1,1]", "e[1,3,4]f[1,2]", "x1*e[1,2,3,4]f[1,3] + y1*e[1,2,3,4]f[2,2]"),
    ("e[1,2]f[1,1]", "e[1,3,4]f[2,1]", "y1*e[1,2,3,4]f[3,1]"),
    ("e[1,2]f[1,1]", "e[2,3,4]f[1,2]", "x2*e[1,2,3,4]f[1,3] + y2*e[1,2,3,4]f[2,2]"),
    ("e[1,2]f[1,1]", "e[2,3,4]f[2,1]", "y2*e[1,2,3,4]f[3,1]"),
    ("e[1,3]f[1,1]", "e[1,2,4]f[1,2]", "-x1*e[1,2,3,4]f[1,3] - y1*e[1,2,3,4]f[2,2]"),
]


def check(P, chars):
    for p in chars:
        bad = P.verify(p)
        assert not bad, f"{bad} violations"
        log(f"==> {P.res.name}, char {p}: the Leibniz rule, associativity and graded commutativity hold")


res = complete_graph(3)
res.check()
check(Product(res), (0, 2, 3))

res = complete_graph(4)
res.check()
keys = Product(res, symmetric=True).keys          # C0, C1, C2
for C0, C1, C2 in ((Fraction(-1, 2), Fraction(1, 2), Fraction(-1, 2)), (0, 0, 0)):
    print(f"\nK_4 with C0 = {C0}, C1 = {C1}, C2 = {C2}")
    P = Product(res, dict(zip(keys, (C0, C1, C2 + 1))))
    if C0 or C1 or C2:
        check(P, (0,))
        continue
    for a, b, thesis in THESIS:
        assert P.mul(res.parse(a), res.parse(b)) == res.parse(thesis)
    log("==> the products listed in the thesis agree")
    assert all(isinstance(k, int) for X in P.table.values() for p in X.values() for k in p.values())
    check(P, (0, 2, 3))
    log("==> all coefficients are integers, so the axioms hold over Z and hence in every characteristic")
