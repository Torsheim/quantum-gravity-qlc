"""Exact polynomial checks for the codimension-two triangle-balance theorem.

Run: python verify_balance_dimension.py
Requires Python 3 and SymPy (tested with SymPy 1.14).
All polynomial gcds are computed over the rationals.
"""
import sympy as sp

a, b, t = sp.symbols("a b t")
r = (sp.Integer(1), a, b)
D = a*b
g = tuple(x**2*(sum(r)-2*x) for x in r)

def coprime(f, h):
    if f.gcd(h).total_degree() != 0:
        raise ArithmeticError(f"nonconstant gcd: {f.gcd(h).as_expr()}")

def edge(i, j, z, U, V):
    # u_i = U_i/V_i. Return numerator and denominator without cancellation.
    return (z[i]*U[j]**2*V[i]**2 + z[j]*U[i]**2*V[j]**2,
            U[i]*U[j]*V[i]*V[j])

for s in (-1, 1):
    n = -(2*D*s + sum(g))
    z = tuple(sp.cancel(n*gi/D**2) for gi in g)
    m = sp.cancel(s+n/D)
    # A nonzero t-resultant. Both input degrees in t are bounded by eight.
    shape = {a: sp.Rational(3, 2), b: 2}
    zs = tuple(x.subs(shape) for x in z)
    ms = m.subs(shape)
    rs = tuple(x.subs(shape) for x in r)
    U = tuple(t*ri-zi for ri, zi in zip(rs, zs))
    V = tuple(t*ri-1 for ri in rs)
    A, Ad = edge(0, 1, zs, U, V)
    B, Bd = edge(1, 2, zs, U, V)
    H = sp.Poly(A*B + 4*zs[1]*Ad*Bd, t, domain=sp.QQ)
    L = sp.Poly(ms*A*B+(zs[1]+zs[2])*A*Bd+(zs[0]+zs[1])*B*Ad,
                t, domain=sp.QQ)
    if (H.degree(), L.degree()) != (8, 8):
        raise ArithmeticError("degree lost in t-resultant witness")
    coprime(H, L)
    # A positive-dimensional t-fibre forces the values at infinity to vanish.
    def poly(expr):
        return sp.Poly(expr, a, b, domain=sp.QQ)
    def numerator(expr):
        return poly(sp.fraction(sp.cancel(expr))[0])
    H_inf = (z[0]+z[1])*(z[1]+z[2])+4*z[1]
    coprime(numerator(m+2), numerator(H_inf))
    # For y_j=1, z_j=1 and u_j=1. The two endpoint cases are isomorphic.
    # Scale z by D^2 throughout, avoiding large rational symbolic expressions.
    Z = tuple(poly(n*gi) for gi in g)
    for j in (0, 1):
        u = tuple(sp.Integer(1) if i == j else
                  sp.cancel((r[i]-z[i]*r[j])/(r[i]-r[j]))
                  for i in range(3))
        U = tuple(poly(sp.fraction(ui)[0]) for ui in u)
        V = tuple(poly(sp.fraction(ui)[1]) for ui in u)
        A, Ad = edge(0, 1, Z, U, V)
        B, Bd = edge(1, 2, Z, U, V)
        # A/(D^2 Ad) and B/(D^2 Bd) are the true path edge pairings.
        H = A*B + 4*Z[1]*poly(D**2)*Ad*Bd
        coprime(numerator(z[j]-1), H)
    print(f"s={s:+d}: degree-(8,8) coprime witness; vertical and both unit-coordinate gcds constant")
