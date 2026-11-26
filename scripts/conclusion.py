"""Chapter 6: the products in characteristic 0 shown in the conclusion.

Associativity on K_5 fixes every parameter, with the values (5.11) on each relabelled copy; with
these fixed on every copy of K_5, associativity on K_6 fixes the rest, and the products below are
computed from the result.

    python scripts/conclusion.py
"""

import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from dga.product import Product, log
from dga.solve import solved

SOLUTION = "-1/2 1/2 -1/2 1/6 1/3 -1/6 -1/3 1/6 1/3 1/3 2/3 1/6 1/3 -1/6 -1/3 -1/3 -2/3 1/6 1/3 1/3 2/3 -1/3 -2/3"

K5 = [
    ("e[1,2]f[1,1]", "e[3,4]f[1,1]",
     "-1/2*x1*e[2,3,4]f[1,2] + 1/2*x2*e[1,3,4]f[1,2] + 1/2*x3*e[1,2,4]f[1,2] - 1/2*x4*e[1,2,3]f[1,2]"
     " - 1/2*y1*e[2,3,4]f[2,1] + 1/2*y2*e[1,3,4]f[2,1] + 1/2*y3*e[1,2,4]f[2,1] - 1/2*y4*e[1,2,3]f[2,1]"),
    ("e[2,4]f[1,1]", "e[1,3,5]f[1,2]",
     "-1/3*x1*e[2,3,4,5]f[1,3] - 2/3*x2*e[1,3,4,5]f[1,3] - 1/3*x3*e[1,2,4,5]f[1,3]"
     " - 2/3*x4*e[1,2,3,5]f[1,3] - 1/3*x5*e[1,2,3,4]f[1,3] - 1/6*y1*e[2,3,4,5]f[2,2]"
     " - 1/3*y2*e[1,3,4,5]f[2,2] - 1/6*y3*e[1,2,4,5]f[2,2] - 1/3*y4*e[1,2,3,5]f[2,2] - 1/6*y5*e[1,2,3,4]f[2,2]"),
    ("e[2,4]f[1,1]", "e[1,3,5]f[2,1]",
     "-1/6*x1*e[2,3,4,5]f[2,2] - 1/3*x2*e[1,3,4,5]f[2,2] - 1/6*x3*e[1,2,4,5]f[2,2]"
     " - 1/3*x4*e[1,2,3,5]f[2,2] - 1/6*x5*e[1,2,3,4]f[2,2] - 1/3*y1*e[2,3,4,5]f[3,1]"
     " - 2/3*y2*e[1,3,4,5]f[3,1] - 1/3*y3*e[1,2,4,5]f[3,1] - 2/3*y4*e[1,2,3,5]f[3,1] - 1/3*y5*e[1,2,3,4]f[3,1]"),
    ("e[1,3]f[1,1]", "e[2,4,5]f[1,2]",
     "2/3*x1*e[2,3,4,5]f[1,3] + 1/3*x2*e[1,3,4,5]f[1,3] + 2/3*x3*e[1,2,4,5]f[1,3]"
     " + 1/3*x4*e[1,2,3,5]f[1,3] - 1/3*x5*e[1,2,3,4]f[1,3] + 1/3*y1*e[2,3,4,5]f[2,2]"
     " + 1/6*y2*e[1,3,4,5]f[2,2] + 1/3*y3*e[1,2,4,5]f[2,2] + 1/6*y4*e[1,2,3,5]f[2,2] - 1/6*y5*e[1,2,3,4]f[2,2]"),
]

# The thesis labels the terms of the second product f[1,4] and f[2,3], as in the first; by degree
# they are f[2,3] and f[3,2].
K6 = [
    ("e[1,2,3]f[1,2]", "e[4,5,6]f[1,2]",
     "1/2*x1*e[2,3,4,5,6]f[1,4] - 1/2*x2*e[1,3,4,5,6]f[1,4] + 1/2*x3*e[1,2,4,5,6]f[1,4]"
     " + 1/2*x4*e[1,2,3,5,6]f[1,4] - 1/2*x5*e[1,2,3,4,6]f[1,4] + 1/2*x6*e[1,2,3,4,5]f[1,4]"
     " + 1/6*y1*e[2,3,4,5,6]f[2,3] - 1/6*y2*e[1,3,4,5,6]f[2,3] + 1/6*y3*e[1,2,4,5,6]f[2,3]"
     " + 1/6*y4*e[1,2,3,5,6]f[2,3] - 1/6*y5*e[1,2,3,4,6]f[2,3] + 1/6*y6*e[1,2,3,4,5]f[2,3]"),
    ("e[1,2,3]f[1,2]", "e[4,5,6]f[2,1]",
     "1/6*x1*e[2,3,4,5,6]f[2,3] - 1/6*x2*e[1,3,4,5,6]f[2,3] + 1/6*x3*e[1,2,4,5,6]f[2,3]"
     " + 1/6*x4*e[1,2,3,5,6]f[2,3] - 1/6*x5*e[1,2,3,4,6]f[2,3] + 1/6*x6*e[1,2,3,4,5]f[2,3]"
     " + 1/6*y1*e[2,3,4,5,6]f[3,2] - 1/6*y2*e[1,3,4,5,6]f[3,2] + 1/6*y3*e[1,2,4,5,6]f[3,2]"
     " + 1/6*y4*e[1,2,3,5,6]f[3,2] - 1/6*y5*e[1,2,3,4,6]f[3,2] + 1/6*y6*e[1,2,3,4,5]f[3,2]"),
]

for n, products in ((5, K5), (6, K6)):
    P, known = solved(n)
    res = P.res
    if n == 5:
        keys = Product(res, symmetric=True).keys      # C0, ..., C22
        values = [Fraction(v) for v in SOLUTION.split()]
        values[2] += 1                                # (5.11) uses the C2 of code 6.2
        assert [known[k] for k in keys] == values
        log("==> every relabelled copy of a product on K_5 has the same coefficients, the values (5.11)")
    for a, b, thesis in products:
        uv = P.mul(res.parse(a), res.parse(b))
        assert uv == res.parse(thesis), f"{a} * {b} does not agree with the thesis"
        print(f"\n{a} * {b} =\n    " + res.estr(uv, "\n  + "))
    log(f"==> the products on {res.name} agree with the thesis")
