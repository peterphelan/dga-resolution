"""Theorem 5.2: in characteristic 2 or 3 the resolution of K_n, n >= 5, has no multigraded DGA
structure. Since K_5 sits inside K_n, it is enough to treat K_5.

Part 1 repeats the proof in the thesis: the associators of the 13 triples listed there, in the
parameters C0, ..., C22, give the 26 equations of the proof; their Groebner basis over Z contains
2*C17 + 2*C22 + 1 and 3*C22 + 2, so there is no solution mod 2 or mod 3, while over Q the unique
solution is (5.11).

Part 2 repeats the computation without assuming that relabelled copies of a product share a
parameter: every product on K_5 gets its own parameters (35 in all), and all associators of degree
3 are used. Again there is no solution in characteristic 2 or 3.

    python scripts/theorem_5_2.py
"""

import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from dga.product import Product, log
from dga.resolution import complete_graph
from dga.solve import GF, QQ, ZZ, PolynomialRing, associativity

# The 13 triples of the proof, each with the two equations the thesis reads off its associator.
TRIPLES = [
    ("1,3 1,5 2,4", "C2*C6+C2+C6+C14+1", "C1*C2-C2*C5+C1+C13"),
    ("1,5 1,2 3,4", "C0*C10+C10-C18", "C0*C9+C17"),
    ("1,3 2,4 1,5", "C2*C6+C1*C10+C2+C6-C10+1", "C1*C2-C2*C5-C1*C9+C1"),
    ("1,5 3,5 2,4", "C1*C10+C14", "C1*C9-2*C1-C9-C13+1"),
    ("1,5 2,3 2,4", "C2*C14+C2-C10+1", "C1*C2+C2*C13+C1-C2+C9+C13-1"),
    ("1,5 2,5 3,4", "C2*C10+C10-C18", "C2*C9+C0-C2+C17"),
    ("1,5 2,4 3,4", "C2*C18-C2+C10-1", "C0*C2+C2*C17+C0+C2-C9+C17+1"),
    ("2,3 1,4 2,5", "C1*C12+C2*C16-C1", "C1*C2+C1*C11+C2*C15+C1-C11+C15"),
    ("2,5 1,3 4,5", "C0*C16+C1*C22", "C0*C15+C1*C21+C0+C1+C15-C21"),
    ("2,3 1,4 4,5", "C2*C22+C12+C22", "C2*C21-C11"),
    ("1,2 3,4 4,5", "C0*C22-C4", "C0*C21+C3+C21"),
    ("1,4 3,5 2,5", "C1*C16+C8", "C1*C15+C1+C2-C7-C15"),
    ("2,4 1,2 3,5", "C0*C14+C0+C14+C20", "C0*C1+C0*C13-C0-C19"),
]

GROEBNER = """C17*C22-2*C22^2+1, C0-C17-4*C22-2, C1-C17-C22-1, C2-C17-4*C22-2, C3+C17+2*C22+1,
    C4+2*C22+1, C5-C17+C22+1, C6+C22+1, C7-C17, C8+2*C22+1, C9-4*C22-3, C10-2*C22-2, C11-C17,
    C12-C22-1, C13+C17, C14+C22+1, C15+C22+1, C16-C22, 2*C17+2*C22+1, C18-4*C22-3, C19+2*C22+1,
    C20+C22, C21-2*C22-1, 3*C22+2"""

# (5.11), C0 to C22
SOLUTION = "-1/2 1/2 -1/2 1/6 1/3 -1/6 -1/3 1/6 1/3 1/3 2/3 1/6 1/3 -1/6 -1/3 -1/3 -2/3 1/6 1/3 1/3 2/3 -1/3 -2/3"

print("Part 1: the proof in the thesis\n")
res = complete_graph(5)
P = Product(res, symmetric=True)
R = PolynomialRing(ZZ, 23, "C")
C = R.gens()
# Code 6.2 writes C2 for the parameter of Lemma 5.6 minus 1, and the equations of the thesis follow it.
shifted = C[:2] + (C[2] + 1,) + C[3:]


def sage(p):
    return sum(k * R.prod(shifted[v] for v in m) for m, k in p.items())


equations = []
for triple, *thesis in TRIPLES:
    u, v, w = ((tuple(int(i) - 1 for i in I.split(",")), 1, 1) for I in triple.split())
    coefficients = {sage(p) for p in P.associator(u, v, w).values()}
    e1, e2 = map(R, thesis)
    combinations = {s * e1 + r * e2 for s in (-1, 0, 1) for r in (-1, 0, 1)}
    assert {e1, -e1} & coefficients and {e2, -e2} & coefficients and coefficients <= combinations
    equations += [e1, e2]
    print("    " + " * ".join(f"e[{I}]f[1,1]" for I in triple.split()) + f":   {e1} = 0,   {e2} = 0")
log("==> each associator gives the two equations of the thesis (its other coefficients are +-1 times "
    "one of them or their sum or difference)")

# A Groebner basis over Z is not unique, so the ideals are compared rather than the bases.
G = R.ideal(equations).groebner_basis()
assert R.ideal(G) == R.ideal([R(g.strip()) for g in GROEBNER.split(",")])
print("\nGroebner basis over Z (it generates the same ideal as the basis printed in the thesis):\n    "
      + "\n    ".join(map(str, G)))
for p in (2, 3):
    assert PolynomialRing(GF(p), 23, "C").ideal(equations).groebner_basis() == [1]
    log(f"==> mod {p} the ideal contains 1: the 26 equations have no solution in characteristic {p}")
RQ = PolynomialRing(QQ, 23, "C")
points = RQ.ideal(equations).variety()
values = [Fraction(v) for v in SOLUTION.split()]
assert len(points) == 1 and [Fraction(str(points[0][c])) for c in RQ.gens()] == values
log("==> over Q the 26 equations have the single solution (5.11): "
    + ", ".join(f"C{k} = {v}" for k, v in enumerate(values)))

print("\nPart 2: independent parameters for every product, and all triples of degree 3\n")
P = Product(res)
for p in (2, 3):
    S, t, dim = associativity(P, p)
    assert dim < 0 and t == 3
    log(f"==> {res.name}, char {p}: associativity in degree 3 has no solution in the {len(P.keys)} parameters, "
        "so no multigraded DGA structure exists on K_n for n >= 5 (Theorem 5.2)")
