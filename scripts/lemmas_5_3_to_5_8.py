"""Lemma 5.1 and Lemmas 5.3 to 5.8: the products on K_5 that the Leibniz rule leaves with one free
coefficient each, in the labelling of the thesis.

The Leibniz rule is solved over Z with pivots +-1, so each product holds in every characteristic;
this is why Lemmas 5.3 (characteristic 0) and 5.4 (characteristics 2 and 3) agree.

    python scripts/lemmas_5_3_to_5_8.py
"""

import os
import sys
from itertools import product as cartesian

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from dga.algebra import eadd
from dga.product import Product, log
from dga.resolution import complete_graph

LEMMAS = [
    ("5.3, 5.4", "e[1,2]f[1,1]", "e[3,4]f[1,1]",
     "C0*y4*e[1,2,3]f[2,1] - C0*y3*e[1,2,4]f[2,1] + (1 + C0)*y2*e[1,3,4]f[2,1] - (1 + C0)*y1*e[2,3,4]f[2,1]"
     " - (1 + C0)*x4*e[1,2,3]f[1,2] + (1 + C0)*x3*e[1,2,4]f[1,2] - C0*x2*e[1,3,4]f[1,2] + C0*x1*e[2,3,4]f[1,2]"),
    ("5.5", "e[1,3]f[1,1]", "e[2,4]f[1,1]",
     "C1*x1*e[2,3,4]f[1,2] + (1 - C1)*x2*e[1,3,4]f[1,2] + C1*x3*e[1,2,4]f[1,2] + (1 - C1)*x4*e[1,2,3]f[1,2]"
     " + (1 - C1)*y1*e[2,3,4]f[2,1] + C1*y2*e[1,3,4]f[2,1] + (1 - C1)*y3*e[1,2,4]f[2,1] + C1*y4*e[1,2,3]f[2,1]"),
    ("5.6", "e[1,4]f[1,1]", "e[2,3]f[1,1]",
     "(C2 - 1)*x1*e[2,3,4]f[1,2] - C2*x2*e[1,3,4]f[1,2] + C2*x3*e[1,2,4]f[1,2] + (1 - C2)*x4*e[1,2,3]f[1,2]"
     " - C2*y1*e[2,3,4]f[2,1] + (C2 - 1)*y2*e[1,3,4]f[2,1] + (1 - C2)*y3*e[1,2,4]f[2,1] + C2*y4*e[1,2,3]f[2,1]"),
    ("5.7", "e[1,2]f[1,1]", "e[1,3]f[1,1]", "x1*e[1,2,3]f[1,2] + y1*e[1,2,3]f[2,1]"),
    ("5.7", "e[1,2]f[1,1]", "e[2,3]f[1,1]", "x2*e[1,2,3]f[1,2] + y2*e[1,2,3]f[2,1]"),
    ("5.7", "e[1,3]f[1,1]", "e[2,3]f[1,1]", "x3*e[1,2,3]f[1,2] + y3*e[1,2,3]f[2,1]"),
    ("5.8", "e[1,2]f[1,1]", "e[3,4,5]f[1,2]",
     "(-C3 + C0)*x1*e[2,3,4,5]f[1,3] + (C3 - C0)*x2*e[1,3,4,5]f[1,3] + (-C3 + C0 + 1)*x3*e[1,2,4,5]f[1,3]"
     " + (C3 - C0 - 1)*x4*e[1,2,3,5]f[1,3] + (-C3 + C0 + 1)*x5*e[1,2,3,4]f[1,3]"
     " + (C3 - C0 - 1)*y1*e[2,3,4,5]f[2,2] + (-C3 + C0 + 1)*y2*e[1,3,4,5]f[2,2] + C3*y3*e[1,2,4,5]f[2,2]"
     " + (-C3)*y4*e[1,2,3,5]f[2,2] + C3*y5*e[1,2,3,4]f[2,2]"),
    ("5.8", "e[1,2]f[1,1]", "e[3,4,5]f[2,1]",
     "(-C4)*x1*e[2,3,4,5]f[2,2] + C4*x2*e[1,3,4,5]f[2,2] + (-C4 - C0)*x3*e[1,2,4,5]f[2,2]"
     " + (C4 + C0)*x4*e[1,2,3,5]f[2,2] + (-C4 - C0)*x5*e[1,2,3,4]f[2,2]"
     " + (C4 - 1)*y1*e[2,3,4,5]f[3,1] + (1 - C4)*y2*e[1,3,4,5]f[3,1] + C4*y3*e[1,2,4,5]f[3,1]"
     " + (-C4)*y4*e[1,2,3,5]f[3,1] + C4*y5*e[1,2,3,4]f[3,1]"),
]

for n in range(2, 8):
    complete_graph(n).check()
log("==> Lemma 5.1: d^2 = 0 on the resolution of K_n for n = 2, ..., 7")

# Relabelled copies of a product share a parameter, as in the thesis: C0, C1, C2 for the three
# shapes of disjoint degree 1 pairs, and C3, ..., C22 for the disjoint (degree 1) x (degree 2) pairs.
res = complete_graph(5)
P = Product(res, symmetric=True)
for lemma, a, b, thesis in LEMMAS:
    uv = P.mul(res.parse(a), res.parse(b))
    assert uv == res.parse(thesis), f"Lemma {lemma} does not agree with the thesis"
    print(f"\nLemma {lemma}: {a} * {b} =\n    " + res.estr(uv, "\n  + "))
log("==> Lemmas 5.3 to 5.8 agree with the thesis")

G = [g for F in res.gens[1:] for g in F]
pairs = [(u, v) for u, v in cartesian(G, G) if res.hdeg[u] + res.hdeg[v] <= res.top]
for u, v in pairs:
    assert not eadd(res.d(P.basis(u, v)), P.leibniz(u, v), -1), f"Leibniz fails on {res.gstr(u)} * {res.gstr(v)}"
log(f"==> the Leibniz rule holds identically in C0, ..., C{len(P.keys) - 1} on all {len(pairs)} pairs of "
    "generators of K_5 whose product has degree at most 4")
