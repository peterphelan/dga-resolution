"""The product of Theorem 4.7 on the resolution of in(J_{K_n}), built with algebraic Morse theory.

The Morse matching of Section 4.1 pairs a cell m*g with a cell of one degree higher; its splitting
homotopy phi (equations (1) and (2) of Section 2.3) lifts the product of R to the resolution:
u * v = phi(d(u) * v + (-1)^|u| u * d(v)) for generators u, v (Theorem 4.3).
"""

from .algebra import eadd
from .product import Product


def remove(m, *variables):
    m = list(m)
    for v in variables:
        m.remove(v)
    return tuple(m)


def partner(res, m, g):
    """The cell matched with the cell m*g in the next homological degree, and the coefficient of
    m*g in its differential (always +-1); None if m*g is not in M^-."""
    n = res.n
    xs = [v for v in m if v < n]
    ys = [v - n for v in m if v >= n]
    if not g[0]:
        if xs and ys and xs[0] < ys[-1]:
            i, j = xs[0], ys[-1]
            return (remove(m, i, n + j), ((i, j), 1, 1)), 1
        return None
    I, a, b = g
    if xs and xs[0] < I[0]:
        s = xs[0]
        return (remove(m, s), ((s,) + I, a + 1, b)), -1
    if a == 1 and ys and ys[-1] > I[-1]:
        r = ys[-1]
        return (remove(m, n + r), (I + (r,), 1, b + 1)), (-1) ** len(I)
    return None


def homotopy(res, X):
    """phi(X): phi(t) = c*b - phi(c*d(b) - t) when t is in M^-, matched with b, and c = 1/(coefficient
    of t in d(b)); phi(t) = 0 otherwise. This terminates because the matching is a Morse matching."""
    out = {}
    while X:
        up, low = {}, {}
        for t, p in X.items():
            match = partner(res, *t)
            if match:
                eadd(up, {match[0]: p}, match[1])
                low[t] = p
        eadd(out, up)
        X = eadd(low, res.d(up), -1)
    return out


class MorseProduct(Product):
    """The product of Theorem 4.7, computed on demand and remembered."""

    def __init__(self, res):
        self.res, self.table, self.keys, self.meaning = res, {}, [], []

    def basis(self, u, v):
        if not (self.res.hdeg[u] and self.res.hdeg[v]):
            return super().basis(u, v)
        if (u, v) not in self.table:
            fits = self.res.hdeg[u] + self.res.hdeg[v] <= self.res.top
            self.table[u, v] = homotopy(self.res, self.leibniz(u, v)) if fits else {}
        return self.table[u, v]
