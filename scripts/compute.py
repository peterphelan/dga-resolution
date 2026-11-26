"""Compute differentials, products and associators of elements entered on the command line.

    python scripts/compute.py 5 d "e[1,2,3]f[2,1]"
    python scripts/compute.py 5 product "e[1,2]f[1,1]" "e[3,4,5]f[1,2]" --symmetric
    python scripts/compute.py 5 associator "e[1,3]f[1,1]" "e[1,5]f[1,1]" "e[2,4]f[1,1]" --symmetric
    python scripts/compute.py 6 product "e[1,2,3]f[1,2]" "e[4,5,6]f[2,1]" --solved
    python scripts/compute.py 4 product "e[1,2]f[1,1]" "e[2,3]f[1,1]" --initial

By default the resolution is that of J_{K_n} (Chapter 5) and a product is the general multigraded
one of Section 5.2, with free parameters C0, C1, ... left by the Leibniz rule. With --initial the
resolution is that of in(J_{K_n}) (Chapter 4) with the product of Theorem 4.7.
"""

import argparse
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from dga.algebra import eadd
from dga.morse import MorseProduct
from dga.product import Product
from dga.resolution import complete_graph, initial_ideal
from dga.solve import solved

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("n", type=int, help="number of vertices")
ap.add_argument("operation", choices=["d", "product", "associator"],
                help="d(X); X * Y * ... from left to right; or X * (Y * Z) - (X * Y) * Z")
ap.add_argument("elements", nargs="+", help='e.g. "e[1,2]f[1,1]" or "x1*e[2,3]f[1,1] - y2*e[1,3]f[1,1]"')
group = ap.add_mutually_exclusive_group()
group.add_argument("--initial", action="store_true", help="the initial ideal and the product of Theorem 4.7")
group.add_argument("--symmetric", action="store_true",
                   help="relabelled copies of a product share their parameters, as in the thesis (C0, ..., C22 on K_5)")
group.add_argument("--solved", action="store_true",
                   help="parameters fixed by associativity in characteristic 0 (n = 5 or 6, Chapter 6)")
args = ap.parse_args()

count = {"d": 1, "associator": 3}.get(args.operation)
if count and len(args.elements) != count or args.operation == "product" and len(args.elements) < 2:
    ap.error(f"wrong number of elements for {args.operation}")
if args.solved and args.n not in (5, 6):
    ap.error("--solved is for n = 5 or 6")

if args.initial:
    P = MorseProduct(initial_ideal(args.n))
elif args.solved:
    P, _ = solved(args.n)
else:
    P = Product(complete_graph(args.n), symmetric=args.symmetric)
res = P.res
try:
    X = [res.parse(s) for s in args.elements]
except (ValueError, IndexError) as e:
    ap.error(f"could not read the elements: {e}")

if args.operation == "d":
    name, result = f"d({args.elements[0]})", res.d(X[0])
elif args.operation == "product":
    name, result = " * ".join(args.elements), X[0]
    for Y in X[1:]:
        result = P.mul(result, Y)
else:
    a, b, c = args.elements
    name = f"{a} * ({b} * {c}) - ({a} * {b}) * {c}"
    result = eadd(P.mul(X[0], P.mul(X[1], X[2])), P.mul(P.mul(X[0], X[1]), X[2]), -1)

print(f"\n{name} =\n    " + res.estr(result, "\n  + "))
used = sorted({i for p in result.values() for m in p for i in m if i < len(P.meaning)})
if used:
    print("\nwhere")
    for i in used:
        u, v, term = P.meaning[i]
        copies = " and its relabelled copies" if args.symmetric else ""
        print(f"    C{i} is the coefficient of {res.estr({term: {(): 1}})} in {res.gstr(u)} * {res.gstr(v)}{copies}")
