"""Sparse arithmetic on plain Python data.

A monomial is a sorted tuple of variable indices (with repetition), so () is 1.
A polynomial is a dict {monomial: coefficient}; coefficients are ints or Fractions.
An element of a free module is a dict {(ring monomial, generator): polynomial},
where the polynomial is a coefficient in the unknown parameters of a product.
"""

ONE = {(): 1}


def mmul(a, b):
    return tuple(sorted(a + b)) if a and b else a or b


def padd(p, q, c=1):
    """p += c*q in place (zero entries are dropped); returns p."""
    for m, k in q.items():
        s = p.get(m, 0) + c * k
        if s:
            p[m] = s
        elif m in p:
            del p[m]
    return p


def pmul(p, q):
    out = {}
    for m1, k1 in p.items():
        for m2, k2 in q.items():
            padd(out, {mmul(m1, m2): k1 * k2})
    return out


def eadd(X, Y, c=1):
    """X += c*Y in place for module elements; returns X."""
    for t, p in Y.items():
        if not padd(X.setdefault(t, {}), p, c):
            del X[t]
    return X


def pstr(p, name="C{}".format):
    """Human-readable polynomial, e.g. 'C0 - C3 + 1'."""
    out = ""
    for m, k in sorted(p.items(), key=lambda t: (-len(t[0]), t[0])):
        mon = "*".join(name(v) for v in m)
        mag = abs(k)
        body = mon if mon and mag == 1 else f"{mag}*{mon}" if mon else f"{mag}"
        out += (" - " if k < 0 else " + ") + body
    return ("-" if out.startswith(" - ") else "") + out[3:] if out else "0"
