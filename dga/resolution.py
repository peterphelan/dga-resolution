"""Multigraded free resolutions over R = K[x_1..x_n, y_1..y_n], given by generators and a differential.

Ring variables are indexed 0..2n-1: x_i is i and y_i is n+i (vertices are 0-based internally and
printed 1-based). A Resolution only needs the generators of each F_i, the differential of each
generator, and a multigrading for which the differential is homogeneous; everything else in the
package (products, Leibniz, associativity) is derived from that data.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations

from .algebra import ONE, eadd, mmul, pmul, pstr

UNIT = ((), 0, 0)  # generator of F_0 = R


class Resolution:
    def __init__(self, name, n, gens, diff, vdeg, gdeg):
        self.name, self.n = name, n
        self.gens = gens                                  # gens[i]: sorted generators of F_i
        self.top = len(gens) - 1
        self.hdeg = {g: i for i, F in enumerate(gens) for g in F}
        self.diff = {g: diff(g) for g in self.hdeg}       # generator -> {(monomial, generator): int}
        self.vdeg = vdeg                                  # multidegree of each ring variable
        self.gdeg = {g: gdeg(g) for g in self.hdeg}       # multidegree of each generator

    def d(self, X):
        out = {}
        for (m, g), p in X.items():
            for (m2, g2), k in self.diff[g].items():
                eadd(out, {(mmul(m, m2), g2): p}, k)
        return out

    def deg(self, *gens):
        return tuple(map(sum, zip(*(self.gdeg[g] for g in gens))))

    @lru_cache(None)
    def monomials(self, D, start=0):
        """All ring monomials of multidegree D in the variables start, start+1, ..."""
        if not any(D):
            return [()]
        out = []
        for v in range(start, 2 * self.n):
            E = tuple(a - b for a, b in zip(D, self.vdeg[v]))
            if min(E) >= 0:
                out += [(v,) + m for m in self.monomials(E, v)]
        return out

    @lru_cache(None)
    def terms(self, i, D):
        """All (monomial, generator) pairs of F_i in multidegree D: the ansatz for a product landing there."""
        if i > self.top:
            return []
        out = []
        for g in self.gens[i]:
            E = tuple(a - b for a, b in zip(D, self.gdeg[g]))
            if min(E) >= 0:
                out += [(m, g) for m in self.monomials(E)]
        return sorted(out)

    def canon(self, *gens):
        """Relabel the vertices of some generators by their rank in the union of the supports.

        The complete-graph resolutions are invariant under order-preserving relabelling, so generator
        tuples with the same canonical form have 'the same' products; symmetric mode relies on this.
        """
        rank = {v: k for k, v in enumerate(sorted({v for g in gens for v in g[0]}))}
        return tuple((tuple(rank[v] for v in I), a, b) for I, a, b in gens)

    def check(self):
        """d^2 = 0 and d homogeneous, on every generator."""
        for g in self.hdeg:
            dg = {t: {(): k} for t, k in self.diff[g].items()}
            assert not self.d(dg), f"d^2 != 0 on {self.gstr(g)}"
            for m, g2 in dg:
                D = tuple(map(sum, zip(self.gdeg[g2], *(self.vdeg[v] for v in m))))
                assert D == self.gdeg[g], f"d is not homogeneous on {self.gstr(g)}"

    def parse(self, text):
        """An element written as it is printed, e.g. "x1*y2*e[3,4]f[1,1] - (C0 + 1/2)*e[1,2]f[1,1]".

        Factors are joined by *: integers or fractions, parameters C0, C1, ..., ring variables
        x1..xn, y1..yn (with an optional power, x1^2), generators e[i,j,...]f[a,b], and
        parenthesised elements. At most one factor of each term may be a generator.
        """
        out = {}
        for sign, term in _split(text.replace(" ", ""), "+-"):
            X = {((), UNIT): {(): sign}}
            for factor in (f for _, f in _split(term, "*")):
                X = self._times(X, self._factor(factor))
            eadd(out, X)
        return out

    def _factor(self, f):
        if f.startswith("("):
            return self.parse(f[1:-1])
        if f.startswith("e["):
            I, ab = f[2:].split("]f[")
            g = (tuple(int(v) - 1 for v in I.split(",")), *map(int, ab.rstrip("]").split(",")))
            if g not in self.hdeg:
                raise ValueError(f"{f} is not a generator of the resolution of {self.name}")
            return {((), g): ONE}
        name, _, power = f.partition("^")
        k = int(power or 1)
        if name[0] in "xy":
            if not 1 <= int(name[1:]) <= self.n:
                raise ValueError(f"{name} is not a variable of the ring of {self.name}")
            v = int(name[1:]) - 1 + self.n * (name[0] == "y")
            return {((v,) * k, UNIT): ONE}
        if name[0] in "Cc":
            return {((), UNIT): {(int(name[1:]),) * k: 1}}
        q = Fraction(name) ** k
        return {((), UNIT): {(): int(q) if q.denominator == 1 else q}}

    @staticmethod
    def _times(X, Y):
        out = {}
        for (m1, g1), p1 in X.items():
            for (m2, g2), p2 in Y.items():
                if g1 != UNIT and g2 != UNIT:
                    raise ValueError("a term can contain at most one generator")
                eadd(out, {(mmul(m1, m2), g2 if g1 == UNIT else g1): pmul(p1, p2)})
        return out

    # ---- printing, in the notation of the thesis ----

    def mstr(self, m):
        name = lambda v: f"x{v + 1}" if v < self.n else f"y{v - self.n + 1}"
        return "*".join(name(v) + (f"^{m.count(v)}" if m.count(v) > 1 else "") for v in sorted(set(m)))

    def gstr(self, g):
        I, a, b = g
        return f"e[{','.join(str(v + 1) for v in I)}]f[{a},{b}]" if I else "1"

    def estr(self, X, sep=" + "):
        parts = []
        for (m, g), p in sorted(X.items()):
            c = pstr(p)
            body = "*".join(s for s in (self.mstr(m), self.gstr(g) if g[0] else "") if s)
            if not body:
                parts.append(c if len(p) == 1 else f"({c})")
            elif c in ("1", "-1"):
                parts.append(c[:-1] + body)
            else:
                parts.append(f"{c if len(p) == 1 else f'({c})'}*{body}")
        return sep.join(parts).replace("+ -", "- ") or "0"


def _split(text, seps):
    """Split text at the characters in seps that lie outside brackets; a leading + or - becomes a
    sign. Returns a list of (sign, piece)."""
    pieces, depth, start, sign = [], 0, 0, 1
    for k, ch in enumerate(text + seps[0]):
        if ch in "([":
            depth += 1
        elif ch in ")]":
            depth -= 1
        elif depth == 0 and ch in seps:
            if k > start:
                pieces.append((sign, text[start:k]))
                sign = 1
            sign *= -1 if ch == "-" else 1
            start = k + 1
    return pieces


def _generators(n):
    """e_I f_{a,b} with |I| = j+1 and a+b = j+1 in homological degree j, stored as (I, a, b)."""
    return [[UNIT]] + [[(I, a, j + 1 - a) for I in combinations(range(n), j + 1) for a in range(1, j + 1)]
                       for j in range(1, n)]


def complete_graph(n):
    """Minimal free resolution of the binomial edge ideal of K_n (thesis Section 5.1).

    Signs follow the thesis code (0-based position k): d(e_I f_{a,b}) =
    sum_k (-1)^k ( x_{i_k} e_{I - i_k} f_{a-1,b}  -  y_{i_k} e_{I - i_k} f_{a,b-1} ).
    Graded by N^n x N^2: x_i and y_i carry the vertex degree e_i plus (1,0) resp. (0,1).
    """
    def diff(g):
        I, a, b = g
        if len(I) == 2:
            i, j = I
            return {((i, n + j), UNIT): 1, ((j, n + i), UNIT): -1}
        out = {}
        for k, v in enumerate(I):
            J, s = I[:k] + I[k + 1:], (-1) ** k
            if a > 1:
                out[(v,), (J, a - 1, b)] = s
            if b > 1:
                out[(n + v,), (J, a, b - 1)] = -s
        return out

    def e(i):
        return tuple(int(k == i) for k in range(n))

    vdeg = [e(i) + (1, 0) for i in range(n)] + [e(i) + (0, 1) for i in range(n)]
    gdeg = lambda g: tuple(int(v in g[0]) for v in range(n)) + g[1:]
    return Resolution(f"K_{n}", n, _generators(n), diff, vdeg, gdeg)


def initial_ideal(n):
    """Minimal free resolution of in(J_{K_n}) = (x_i y_j : i < j) (thesis Section 4.1), N^{2n}-graded.

    e_I f_{a,b} has the degree of x_{i_1}..x_{i_a} y_{i_{a+1}}..y_{i_{a+b}}; the differential removes
    an x-index from the first a positions or a y-index from the last b positions.
    """
    def diff(g):
        I, a, b = g
        if len(I) == 2:
            return {((I[0], n + I[1]), UNIT): 1}
        out = {}
        for k, v in enumerate(I):
            J, s = I[:k] + I[k + 1:], (-1) ** k
            if k < a and a > 1:
                out[(v,), (J, a - 1, b)] = -s
            if k >= a and b > 1:
                out[(n + v,), (J, a, b - 1)] = s
        return out

    def gdeg(g):
        support = {v + n * (k >= g[1]) for k, v in enumerate(g[0])}
        return tuple(int(v in support) for v in range(2 * n))

    vdeg = [tuple(int(k == v) for k in range(2 * n)) for v in range(2 * n)]
    return Resolution(f"in(K_{n})", n, _generators(n), diff, vdeg, gdeg)
