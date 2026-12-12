"""Certified exceptional QLC; standard Python 3 only. Execute with python3."""
from fractions import Fraction as F
from itertools import combinations

# Directed rounding to the fixed grid 10^-32 after each arithmetic operation.
SCALE = 10**32


class I:
    def __init__(self, lo=0, hi=None):
        lo, hi = F(lo), F(lo if hi is None else hi)
        self.lo = (lo * SCALE).__floor__()
        self.hi = (hi * SCALE).__ceil__()
        assert self.lo <= self.hi

    @classmethod
    def raw(cls, lo, hi):
        result = cls.__new__(cls)
        result.lo, result.hi = lo, hi
        return result

    def __add__(self, other):
        other = interval(other)
        return I.raw(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return I.raw(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-interval(other))

    def __rsub__(self, other):
        return interval(other) - self

    def __mul__(self, other):
        other = interval(other)
        ends = [x*y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return I.raw(min(ends)//SCALE, -((-max(ends))//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        assert other.nonzero()
        return self * I(F(SCALE, other.hi), F(SCALE, other.lo))

    def __rtruediv__(self, other):
        return interval(other)/self

    def nonzero(self):
        return self.lo*self.hi > 0

    def bound(self):
        return F(max(abs(self.lo), abs(self.hi)), SCALE)

    def inside(self, lo, hi):
        return F(lo)*SCALE < self.lo <= self.hi < F(hi)*SCALE


def interval(x):
    return x if isinstance(x, I) else I(x)


class Jet:
    """Enclose a value and its derivatives in the three parameters (a,b,c)."""
    def __init__(self, v, d=(0,0,0)):
        self.v, self.d = interval(v), tuple(map(interval, d))

    def __add__(self, other):
        other = jet(other)
        return Jet(self.v + other.v, [x+y for x,y in zip(self.d, other.d)])

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, [-x for x in self.d])

    def __sub__(self, other):
        return self + (-jet(other))

    def __rsub__(self, other):
        return jet(other) - self

    def __mul__(self, other):
        other = jet(other)
        return Jet(self.v*other.v, [x*other.v+self.v*y for x,y in zip(self.d, other.d)])

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = jet(other)
        value = self.v/other.v
        return Jet(value, [(x - value*y)/other.v for x,y in zip(self.d, other.d)])

    def __rtruediv__(self, other):
        return jet(other)/self


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


def equations(a, b, c, sign=1):
    y = [a*c, c, b*c]
    D = y[0]*y[1]*y[2]
    beta = [v*(sum(y)-2*v)/(2*D) for v in y]
    k = -4*(sign+sum(v*h for v,h in zip(y,beta)))
    m = sign+k/2
    x = [k*h for h in beta]
    z = [v*w for v,w in zip(y,x)]
    q = [(1-w)/((v-1)*(v-1)) for v,w in zip(y,z)]
    u = [1+v*(w-1) for v,w in zip(q,y)]
    X0 = [w/v for w,v in zip(z,u)]
    A = X0[0]*u[1]+X0[1]*u[0]
    B = X0[1]*u[2]+X0[2]*u[1]
    L = m+(z[0]+z[1])/A+(z[1]+z[2])/B
    H = A*B+4*z[1]
    E = sum(x[i]*x[i]*(y[(i+1)%3]*y[(i+1)%3]-y[(i-1)%3]*y[(i-1)%3]) for i in range(3))
    d = [u[i]/y[i] for i in range(3)]
    units = [item for i in range(3) for item in (d[i],q[i]-d[i],q[i]-d[i]*d[i])]
    units.extend((sum(z), A, B, E))
    for i,j in ((0,1),(1,2)):
        norm = X0[i]*u[j]+X0[j]*u[i]
        units.extend((2*X0[j]*u[i]/norm, 2*X0[i]*u[j]/norm))
    for i,j in combinations(range(3),2):
        units.extend((y[i]*x[j]/(m-sign), y[j]*x[i]/(m-sign)))
    assert len(units)==23
    return (L,H), q, units


def check(sign, v, K, ratios, lower, tangent):
    v = [F(x) for x in v]
    radius = F(1,10**10)
    K = [[F(x) for x in row] for row in K]
    assert K[0][0]*K[1][1] != K[1][0]*K[0][1]
    f0, _, _ = equations(I(2), *(I(t) for t in v), sign=sign)
    center_error = max(sum(K[i][t]*f0[t] for t in range(2)).bound() for i in range(2))
    a = Jet(2,(1,0,0))
    b,c = [Jet(I(v[i]-radius,v[i]+radius), d)
           for i,d in enumerate(((0,1,0),(0,0,1)))]
    fs, qs, units = equations(a,b,c,sign)
    assert all(h.v.nonzero() and min(abs(h.v.lo),abs(h.v.hi)) > F(lower)*SCALE for h in units)
    for t, (lo,hi) in zip(qs, ratios):
        assert t.v.inside(lo,hi)
    derivative_norm = max(sum((int(i==j)-sum(K[i][t]*fs[t].d[j+1] for t in range(2))).bound()
                              for j in range(2)) for i in range(2))
    assert center_error < F(1,10**13) and derivative_norm < F(1,1000)
    assert center_error + radius*derivative_norm < radius

    # Tangent along the local zero set as a varies, from Cramer's rule.
    (l,h) = fs
    la,lb,lc = l.d
    ha,hb,hc = h.d
    det = lb*hc-lc*hb
    assert det.nonzero()
    db = (-la*hc+lc*ha)/det
    dc = (-lb*ha+la*hb)/det
    qa,qb,qc = qs[0].d
    dq = qa+qb*db+qc*dc
    print("certified q1 derivative interval endpoints:",F(dq.lo,SCALE),F(dq.hi,SCALE))
    assert dq.inside(*tangent)
    print("PASS: contraction, path and triangle units, positive distinct ratios, nonconstant metric arc.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check(1, ("-2.036824013762368", "-0.329608417919346"),
          (("-0.010526","0.157857"),("0.101471","-1.197090")),
          (("0.478","0.480"),("0.580","0.582"),("4.181","4.184")),
          "0.1", ("0.158","0.162"))
    check(-1, ("3.360090717700111", "1.286764151068049"),
          (("0.237496","-0.027293"),("0.233489","0.107745")),
          (("0.090","0.092"),("7.809","7.812"),("0.119","0.122")),
          "0.015", ("-0.187","-0.186"))
