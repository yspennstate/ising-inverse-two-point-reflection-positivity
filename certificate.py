"""Exact check that the four rational functions in the proof of the bound q > 1/8 are positive for 1/5 <= t <= 1/4."""
import sympy as sp

t, x = sp.symbols("t x")
W, r, M = sp.Rational(15164, 10000), sp.Rational(21, 5), sp.Rational(1, 40)
J = (W + (2 * r + r**2) * (W - 1)) / 6


def tau(s):
    return sp.cancel(((1 + t)**s - (1 - t)**s) / ((1 + t)**s + (1 - t)**s)) if s else sp.Integer(0)


def function(s):
    u = tau(s)
    b = 1 - u**2 - (1 + t**2 - t * s * u / 3) / (8 * t)
    a = 1 + sp.Rational(7, 5) * s * u + sp.Rational(49, 100) * s**2 - J / (t + t**3 / 3)
    return sp.cancel(sp.together(b + M * a))


def positive(poly):
    p = sp.Poly(poly, t)
    n = p.degree()
    q = sp.Poly(sum(c * (sp.Rational(1, 5) + x / 4)**m[0] * (1 + x)**(n - m[0]) for m, c in p.terms()), x)
    c = q.all_coeffs()
    return len(c) == n + 1 and (all(v > 0 for v in c) or all(v < 0 for v in c)), sp.sign(c[0]), n


for s in (0, 2, 4, 6):
    f = function(s)
    (ok1, s1, n1), (ok2, s2, n2) = map(positive, sp.fraction(f))
    assert ok1 and ok2 and s1 == s2
    low = min(f.subs(t, sp.Rational(1, 5) + sp.Rational(i, 500)) for i in range(26))
    print("s =", s, " degrees", n1, n2, " coefficients of one sign: yes   smallest grid value", sp.N(low, 5))
print("certificate verified")
