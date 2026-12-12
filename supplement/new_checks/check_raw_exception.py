"""Cross-check the interval enclosure of 256 unreduced QLC components.

Place beside verify_exception.py (or add its directory to PYTHONPATH).
Containment of zero is a consistency check; existence follows from the
contraction and exact block reconstruction in the manuscript.
"""
from fractions import Fraction as F
from itertools import product
from verify_exception import I

def check(s, centre):
    radius = F(1,10**10)
    b,c = [I(z-radius, z+radius) for z in map(F,centre)]
    Y = [2*c, c, b*c]
    # Closed form at a=2, computed independently of the jet evaluator.
    k = (b*b*b-3*b*b-9*b+3)/b - 4*(s-1)
    z = [(b-1)*k/b, (b+1)*k/(4*b), -(b-3)*b*k/4]
    m = s+k/2
    X = [v/w for v,w in zip(z,Y)]
    q = [(1-w)/((v-1)*(v-1)) for v,w in zip(Y,z)]
    u = [(v-w)/(v-1) for v,w in zip(Y,z)]
    X0 = [w/v for w,v in zip(z,u)]
    A = X0[0]*u[1]+X0[1]*u[0]
    B = X0[1]*u[2]+X0[2]*u[1]
    p,h = 2*X0[1]*u[0]/A, 2*X0[2]*u[1]/B
    path = [[-m-2*z[1]/A, p, 0],
            [2-p, -m-2*z[0]/A-2*z[2]/B, h],
            [0, 2-h, -m-2*z[1]/B]]
    triangle = [[s*int(i==j)+Y[i]*X[j]/(m-s) for j in range(3)] for i in range(3)]
    P = [ [[m]+xx]+[[yy[i]]+row for i,row in enumerate(rows)]
          for xx,yy,rows in [(X0,u,path),(X,Y,triangle)] ]
    hmetric = [[I(1), I(-1), I(-1), I(-1)], [I(1)]+[-t for t in q]]
    C = {}
    directions = range(4)
    vertex = range(2)
    for t,i,j,l in product(vertex,directions,directions,directions):
        if i==j==l:
            v=1+P[t][i][i]
        elif i in (j,l):
            other = l if i==j else j
            v=P[1-t if i==0 else t][i][other]
        elif j==l:
            # W_ij= (H_j / H_i) P_ji, including the time column.
            v=hmetric[t][j]*P[t][j][i]/hmetric[t][i]
        else: v=0
        C[t,i,j,l] = v
    def sigma(t,i,j,a,b):
        same = ((1<<i)^(1<<j))==((1<<a)^(1<<b))
        return int(j==a and i==b) - (C[t,i,a,b] if same else 0)
    residuals = []
    for t,a,b,r in product(vertex,directions,directions,directions):
        E=int(b==r)*(hmetric[t^(a==0)][r]-hmetric[t][r])+hmetric[t][r]*C[t,r,a,b]
        T=C[t,r,a,b]
        for i,j in product(directions,directions):
            E+=hmetric[t][i]*C[t^(i==0),i,j,r]*sigma(t,i,j,a,b)
            T+=C[t^(i==0)^(j==0),r,i,j]*sigma(t,j,i,a,b)
        residuals.extend((E,T))
    assert len(residuals)==256
    assert all(not (v if isinstance(v,I) else I(v)).nonzero() for v in residuals)
    print('All 256 intervals contain 0; largest magnitude bound:',
          float(max((v if isinstance(v,I) else I(v)).bound() for v in residuals)))
if __name__=='__main__':
    check(1, ('-2.036824013762368', '-0.329608417919346'))
    check(-1, ('3.360090717700111', '1.286764151068049'))
