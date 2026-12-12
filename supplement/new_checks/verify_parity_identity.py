"""Exact Gaussian-rational test of the nonlinear checkerboard deformation.

Use Python 3 with SymPy. The two-slice input obeys the temporal chart and
spatial edge constraints. Its spatial blocks deliberately violate the
involution equations, so the diagonal comparison tests nonzero residuals.
The loops below evaluate the unreduced metric and star equations directly
at all sixteen vertices for two independent nonzero perturbations.
"""
from itertools import product
from sympy.polys.domains import QQ_I

def q(n, d=1):
    return QQ_I(n) / QQ_I(d)

I = QQ_I(0, 1)
directions = range(4)
spatial = range(3)
ratios = [q(4,3), q(12,11), q(3,4)]
scales = [q(3), q(2), q(5), q(7)]
h = [[scales[0]] + [-scales[i+1] for i in spatial],
     [scales[0]] + [-scales[i+1]*ratios[i] for i in spatial]]
m = q(3,7)
u = [q(2,5), q(-2,3), q(3,2)]
z = [1 - (v-1)**2 / r for r, v in zip(ratios, u)]
Y = [u, [1+(v-1)/r for r,v in zip(ratios, u)]]
X = [[v/w for v,w in zip(z, yy)] for yy in Y]

M = [[[q(2,7),q(4,5),q(0)], [q(6,5),q(-3,8),q(5,4)],
      [q(0),q(3,4),q(1,2)]],
     [[q(-1,9),q(1,3),q(9,5)], [q(5,3),q(3,7),q(11,8)],
      [q(1,5),q(5,8),q(-4,11)]]]
P = [[[m, *X[t]], *[[Y[t][i], *M[t][i]] for i in spatial]]
     for t in (0,1)]

def delta(i, j):
    return int(i == j)

def baseline(t, i, j, k):
    if i == j == k:
        return 1 + P[t][i][i]
    if i in (j,k):
        other = k if i == j else j
        return P[t ^ (i==0)][i][other]
    if j == k:
        return h[t][j]*P[t][j][i]/h[t][i]
    return q(0)

def shifted(v, i):
    return v ^ (1<<i)

def mm(matrix, i, j):
    return sum(matrix[i][k]*matrix[k][j] for k in directions)

def test(b):
    C = {}
    Q = [[[delta(i,j)-baseline(t,i,j,j) for j in directions]
          for i in directions] for t in (0,1)]
    for v,i,j,k in product(range(16),directions,directions,directions):
        sign = -1 if v.bit_count()%2 else 1
        C[v,i,j,k] = baseline(v&1,i,j,k) + I*b*sign*int(i==j==k)

    def sigma(v,i,j,a,d):
        equal_degree = ((1<<i)^(1<<j)) == ((1<<a)^(1<<d))
        return delta(j,a)*delta(i,d) - int(equal_degree)*C[v,i,a,d]

    nonzero = [0,0]
    for v,p,d,r in product(range(16),directions,directions,directions):
        t=v&1
        E = delta(d,r)*(h[shifted(v,p)&1][r]-h[t][r]) + h[t][r]*C[v,r,p,d]
        T = C[v,r,p,d]
        for i,j in product(directions, repeat=2):
            E += h[t][i]*C[shifted(v,i),i,j,r]*sigma(v,i,j,p,d)
            coeff=C[shifted(shifted(v,i),j),r,i,j]
            conj=QQ_I.dtype(coeff.x, -coeff.y)
            T += conj*sigma(v,j,i,p,d)
        expected_E = expected_T = q(0)
        if p==d:
            expected_E = -h[t][p]*(mm(P[t],p,r)-(1-b*b)*delta(p,r))
            expected_T = (1-b*b)*delta(r,p)-mm(Q[t],r,p)
        if (E,T) != (expected_E,expected_T):
            raise AssertionError((b,v,p,d,r,E,expected_E,T,expected_T))
        nonzero[0] += bool(E)
        nonzero[1] += bool(T)
    if min(nonzero) == 0:
        raise AssertionError("off-involution diagonal residuals should be nonzero")
    print(f"b={b}: 1024 metric and 1024 star components agree; "
          f"{nonzero[0]} metric and {nonzero[1]} star components are nonzero.")

if __name__ == "__main__":
    for strength in (q(0), q(2,7), q(-3,5)):
        test(strength)
