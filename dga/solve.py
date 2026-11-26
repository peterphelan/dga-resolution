"""Solve associativity systems with Singular's Groebner bases, through Sage.

Works inside Sage, or in plain Python after `pip install passagemath-singular`.
"""

from fractions import Fraction
from math import lcm

from .product import Product
from .resolution import complete_graph

try:
    from sage.all import GF, QQ, ZZ, PolynomialRing  # ZZ is used by scripts/theorem_5_2.py
except ImportError:
    from sage.all__sagemath_singular import GF, QQ, ZZ, PolynomialRing


def ring(nvars, base):
    return PolynomialRing(base, max(nvars, 1), "c")


def polys(R, eqs):
    """Equations ({monomial: coefficient} dicts in the variable indices) as elements of R."""
    x = R.gens()
    return [sum(k * R.prod(x[v] for v in m) for m, k in dict(eq).items()) for eq in eqs]


def substitute(eq, forced, p):
    """Plug forced values into eq, then reduce mod p (p > 0) or clear denominators (p = 0)."""
    out = {}
    for m, k in eq.items():
        for v in m:
            if v in forced:
                k *= forced[v]
        rest = tuple(v for v in m if v not in forced)
        out[rest] = out.get(rest, 0) + k
    scale = 1 if p else lcm(*(k.denominator for k in out.values()))
    return {m: k for m, k in ((m, int(k * scale) % p if p else int(k * scale)) for m, k in out.items()) if k}


class System:
    """Polynomial equations in c_0..c_{nvars-1} over QQ (char 0) or GF(char), solved as they arrive.

    Equations are buffered and folded into a Groebner basis one chunk at a time. Whenever the basis
    pins a variable to a single value, that value is substituted into every later equation before
    it is stored; in the large, highly redundant systems that associativity produces, almost all
    later equations then vanish on the spot and never reach Singular.
    """

    def __init__(self, nvars, char=0, chunk=2000):
        self.nvars, self.char, self.chunk = nvars, char, chunk
        self.R = ring(nvars, GF(char) if char else QQ)
        self.G, self.forced, self.buffer = [], {}, set()

    def add(self, eqs):
        for eq in eqs:
            q = substitute(eq, self.forced, self.char)
            if q:
                self.buffer.add(frozenset(q.items()))
                if len(self.buffer) >= self.chunk:
                    self.flush()

    def flush(self):
        if not self.buffer:
            return
        self.G = list(self.R.ideal(self.G + polys(self.R, self.buffer)).groebner_basis())
        self.buffer = set()
        for g in self.G:
            if g.degree() == 1 and g.nvariables() == 1:
                a = -g.constant_coefficient() / g.lc()
                a = int(a) if self.char else Fraction(int(a.numerator()), int(a.denominator()))
                self.forced[self.R.gens().index(g.lm())] = a if self.char or a.denominator > 1 else int(a)

    def solve(self):
        """Returns (dim, degree): the dimension of the solution set over the algebraic closure
        (-1 if empty) and, when dim = 0, its number of points counted with multiplicity."""
        self.flush()
        if self.G and self.G[0].is_constant():
            return -1, 0
        I = self.R.ideal(self.G or [self.R.zero()])
        dim = I.dimension() - (self.nvars == 0)
        return dim, (I.vector_space_dimension() if dim == 0 and self.nvars else None)


def associativity(P, char=0):
    """Solve the associativity conditions of the product P degree by degree, stopping at the first
    degree where they have no solution. Returns the System, the last degree used and the dimension
    of the solution set (-1 if there is none)."""
    S = System(len(P.keys), char)
    for t in range(3, P.res.top + 1):
        S.add(P.equations(t, char))
        dim, _ = S.solve()
        if dim < 0:
            break
    return S, t, dim


def solved(n):
    """The product on K_n (n = 5 or 6) in characteristic 0 with every parameter fixed by
    associativity, working up from K_5: a structure on K_6 restricts to one on each copy of K_5.
    Returns the product and the values found, keyed by shape (see Product)."""
    known = {}
    for m in range(5, n + 1):
        P = Product(complete_graph(m), known)
        S, t, dim = associativity(P)
        assert len(S.forced) == len(P.keys), f"associativity leaves parameters of K_{m} undetermined"
        known = {**known, **P.by_shape(S.forced)}
    return Product(complete_graph(n), known), known
