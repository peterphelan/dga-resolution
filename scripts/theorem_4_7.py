"""Chapter 4: the resolution of the initial ideal in(J_{K_n}) and the product of Theorem 4.7.

Checks d^2 = 0 (Lemma 4.1), prints the products of degree 1 generators on K_4 given at the end of
Section 4.2 next to those in the thesis, and checks the DGA axioms for the Morse product on
K_3, ..., K_N.

    python scripts/theorem_4_7.py        # N = 7
    python scripts/theorem_4_7.py 5
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from dga.morse import MorseProduct
from dga.product import log
from dga.resolution import initial_ideal

# Section 4.2, page 45. The thesis computed these with the sign-free code 4.2, so only the terms,
# not their signs, are expected to agree.
THESIS = [
    ("e[1,2]f[1,1]", "e[1,3]f[1,1]", "-x1*e[1,2,3]f[1,2]"),
    ("e[1,2]f[1,1]", "e[2,3]f[1,1]", "-x2*e[1,2,3]f[1,2] + y2*e[1,2,3]f[2,1]"),
    ("e[1,3]f[1,1]", "e[2,3]f[1,1]", "y3*e[1,2,3]f[2,1]"),
    ("e[1,2]f[1,1]", "e[3,4]f[1,1]", "-x3*e[1,2,4]f[1,2] + y2*e[1,3,4]f[2,1]"),
    ("e[1,3]f[1,1]", "e[2,4]f[1,1]", "-x2*e[1,3,4]f[1,2] + y3*e[1,2,4]f[2,1]"),
    ("e[1,4]f[1,1]", "e[2,3]f[1,1]", "-x2*e[1,3,4]f[1,2] + y4*e[1,2,3]f[2,1]"),
]

N = int(sys.argv[1]) if len(sys.argv) > 1 else 7

res = initial_ideal(4)
P = MorseProduct(res)
print("Products of degree 1 generators on in(K_4), Section 4.2:")
for a, b, thesis in THESIS:
    uv = P.mul(res.parse(a), res.parse(b))
    expected = res.parse(thesis)
    same = uv == expected
    assert same or uv.keys() == expected.keys(), f"{a} * {b} has different terms from the thesis"
    print(f"    {a} * {b} = {res.estr(uv)}")
    if not same:
        print(f"        thesis: {thesis}  (same terms, different signs)")

for n in range(3, N + 1):
    res = initial_ideal(n)
    res.check()
    bad = MorseProduct(res).verify()
    log(f"==> {res.name}: d^2 = 0 and the Morse product " + (f"FAILS ({bad} violations)" if bad else
        "satisfies the Leibniz rule, associativity and graded commutativity (Lemma 4.1, Theorem 4.7)"))
