"""The general multigraded product on a resolution, with its unknown coefficients as parameters.

For generators u, v the product u*v is a combination of every (monomial, generator) term of the
right multidegree. The Leibniz rule d(u*v) = d(u)*v + (-1)^|u| u*d(v) is linear in those
coefficients, so it is solved exactly, pair by pair in increasing degree; whatever it leaves
undetermined becomes a named parameter. Every product coefficient is then an affine function of
the parameters, and associativity is a system of quadratic equations in them.
"""

import time
from itertools import combinations_with_replacement as cwr, product as cartesian

from .algebra import ONE, eadd, mmul, padd, pmul

T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:7.1f}s] {msg}", flush=True)


class Product:
    def __init__(self, res, known=None, symmetric=False):
        """known: {key: value} fixes parameters in advance, typically the forced values found for a
        smaller graph. A key is (u, v, k), the k-th free coefficient of u*v, or the same with (u, v)
        replaced by its shape res.canon(u, v), which fixes every relabelled copy at once.
        symmetric: also give relabelled copies of a pair the same parameter. This is an assumption
        unless the copies are known to agree, e.g. because the smaller graph has a unique solution."""
        self.res, self.known, self.symmetric = res, known or {}, symmetric
        self.keys, self.index, self.pdegs, self.table = [], {}, set(), {}
        self.meaning = []  # meaning[i] = (u, v, term): parameter i is the coefficient of term in u*v
        for level in range(2, res.top + 1):
            before = len(self.keys)
            pairs = [(u, v) for i in range(1, level // 2 + 1)
                     for u, v in cartesian(res.gens[i], res.gens[level - i]) if (i, u) <= (level - i, v)]
            for u, v in pairs:
                self._solve(u, v)
            log(f"{res.name} level {level}: Leibniz solved for {len(pairs)} pairs, "
                f"{len(self.keys) - before} new parameters")

    def unit(self, g):
        return {((), g): ONE}

    def basis(self, u, v):
        """Product of two generators."""
        if not self.res.hdeg[u]:
            return self.unit(v)
        if not self.res.hdeg[v]:
            return self.unit(u)
        return self.table.get((u, v), {})

    def mul(self, X, Y):
        out = {}
        for (m1, g1), p1 in X.items():
            for (m2, g2), p2 in Y.items():
                p, m = pmul(p1, p2), mmul(m1, m2)
                for (m3, g3), p3 in self.basis(g1, g2).items():
                    eadd(out, {(mmul(m, m3), g3): pmul(p, p3)})
        return out

    def leibniz(self, u, v):
        """d(u)*v + (-1)^|u| u*d(v) for generators u, v."""
        U, V = self.unit(u), self.unit(v)
        return eadd(self.mul(self.res.d(U), V), self.mul(U, self.res.d(V)), (-1) ** self.res.hdeg[u])

    def associator(self, u, v, w):
        """(u*v)*w - u*(v*w) for generators u, v, w."""
        U, V, W = self.unit(u), self.unit(v), self.unit(w)
        return eadd(self.mul(self.mul(U, V), W), self.mul(U, self.mul(V, W)), -1)

    def _param(self, u, v, k, term):
        shape = self.res.canon(u, v) + (k,)
        for key in ((u, v, k), shape):
            if key in self.known:
                return {(): self.known[key]} if self.known[key] else {}
        key = shape if self.symmetric else (u, v, k)
        if key not in self.index:
            self.index[key] = len(self.keys)
            self.keys.append(key)
            self.meaning.append((u, v, term))
        self.pdegs.add(self.res.deg(u, v))
        return {(self.index[key],): 1}

    def _solve(self, u, v):
        """Solve the Leibniz rule for u*v and store it (and v*u, by graded commutativity)."""
        res = self.res
        i, j = res.hdeg[u], res.hdeg[v]
        if u == v and i % 2:
            return  # u*u = 0 in odd degree
        terms = res.terms(i + j, res.deg(u, v))
        rhs = self.leibniz(u, v)
        cols = {}
        for c, (m, g) in enumerate(terms):
            for (m2, g2), k in res.diff[g].items():
                cols.setdefault((mmul(m, m2), g2), {})[c] = k
        rows = [[cols.get(t, {}), dict(rhs.get(t, {}))] for t in cols.keys() | rhs.keys()]

        # Gauss-Jordan over Z, left to right; columns without a pivot are the free coefficients.
        # Pivots are required to be +-1, which makes the solution valid in every characteristic.
        pivots, free = [], []
        for c in range(len(terms)):
            live = [R for R in rows if c in R[0]]
            P = next((R for R in live if abs(R[0][c]) == 1), None)
            if P is None:
                assert not live, f"no unit pivot in {res.gstr(u)} * {res.gstr(v)}"
                free.append(c)
                continue
            rows.remove(P)
            for R in rows + [Q for _, Q in pivots]:
                if c in R[0]:
                    k = -R[0][c] * P[0][c]
                    padd(R[1], P[1], k)
                    padd(R[0], P[0], k)
            pivots.append((c, P))
        assert not any(R[1] for R in rows), f"Leibniz rule is unsolvable for {res.gstr(u)} * {res.gstr(v)}"

        sol = {c: self._param(u, v, k, terms[c]) for k, c in enumerate(free)}
        for c, P in pivots:
            a = dict(P[1])
            for f in free:
                if f in P[0]:
                    padd(a, sol[f], -P[0][f])
            sol[c] = {m: k * P[0][c] for m, k in a.items()}
        uv = {terms[c]: a for c, a in sol.items() if a}
        self.table[u, v] = uv
        if u != v:
            self.table[v, u] = {t: {m: k * (-1) ** (i * j) for m, k in a.items()} for t, a in uv.items()}

    def triples(self, t):
        """Unordered triples of generators of total homological degree t whose multidegree admits terms."""
        res = self.res
        for i, j, k in cwr(range(1, t), 3):
            if i + j + k == t:
                for u, v, w in cartesian(res.gens[i], res.gens[j], res.gens[k]):
                    if not (i == j and u > v or j == k and v > w) and res.terms(t, res.deg(u, v, w)):
                        yield u, v, w

    def equations(self, t, char=0):
        """Yield the associativity conditions (polynomials that must vanish, reduced mod char) from
        triples of generators of total homological degree t.

        Graded commutativity leaves two independent associators per unordered triple {u, v, w};
        we take (u*v)*w - u*(v*w) and (v*u)*w - v*(u*w). A triple is skipped when no free parameter
        can occur in it (a parameter of u*v only occurs in multidegrees >= deg u + deg v) or, in
        symmetric mode, when a relabelled copy was already done.
        """
        res, seen, n = self.res, set(), 0
        for u, v, w in self.triples(t):
            D = res.deg(u, v, w)
            if not any(all(a <= b for a, b in zip(E, D)) for E in self.pdegs):
                continue
            if self.symmetric:
                shape = res.canon(u, v, w)
                if shape in seen:
                    continue
                seen.add(shape)
            n += 1
            for A in (self.associator(u, v, w), self.associator(v, u, w)):
                for p in A.values():
                    yield {m: c % char for m, c in p.items() if c % char} if char else p
        log(f"{res.name} associativity in degree {t}: {n} triples")

    def by_shape(self, values):
        """Turn {parameter index: value} into {shape key: value}, for use as `known` on a larger
        graph. A shape is kept only if every relabelled copy of it has a value."""
        copies = {}
        for i, key in enumerate(self.keys):
            shape = key if self.symmetric else self.res.canon(*key[:2]) + key[2:]
            copies.setdefault(shape, []).append(values.get(i))
        assert all(None in v or len(set(v)) == 1 for v in copies.values()), "relabelled copies disagree"
        return {s: v[0] for s, v in copies.items() if None not in v}

    def verify(self, char=0):
        """Count violations of the DGA axioms, straight from the definitions: the Leibniz rule and
        graded commutativity on all ordered pairs of generators, and associativity on the two
        associators per unordered triple that, given commutativity, imply all the others."""
        res = self.res
        G = [g for F in res.gens[1:] for g in F]
        zero = lambda X: all(not (k % char if char else k) for p in X.values() for k in p.values())
        bad = n = 0
        for u, v in cartesian(G, G):
            if res.hdeg[u] + res.hdeg[v] <= res.top + 1:
                uv = self.mul(self.unit(u), self.unit(v))
                bad += not zero(eadd(res.d(uv), self.leibniz(u, v), -1))
                bad += u == v and res.hdeg[u] % 2 == 1 and not zero(uv)
                bad += not zero(eadd(uv, self.basis(v, u), -(-1) ** (res.hdeg[u] * res.hdeg[v])))
        log(f"{res.name}: Leibniz rule and graded commutativity checked on all pairs of {len(G)} generators")
        for t in range(3, res.top + 1):
            for u, v, w in self.triples(t):
                n += 1
                bad += sum(not zero(A) for A in (self.associator(u, v, w), self.associator(v, u, w)))
        log(f"{res.name}: associativity checked on {n} triples (all others vanish by degree)")
        return bad
