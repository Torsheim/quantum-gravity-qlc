"""Certify nonstationarity of the ordinary wave trace on each parity branch.

Usage: python verify_arc_spectra.py /path/to/qlc_release
Requires python-flint. The release provides the full modular centre witness.
"""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from flint import fmpz_mod_poly_ctx, fq_default_ctx

class Jet:
    """x + dx*epsilon over an exact finite extension, epsilon^2=0."""
    def __init__(self,x,dx=0): self.x,self.dx=x,dx
    def __add__(self,y):
        if not isinstance(y,Jet): y=Jet(y)
        return Jet(self.x+y.x,self.dx+y.dx)
    __radd__=__add__
    def __neg__(self): return Jet(-self.x,-self.dx)
    def __sub__(self,y): return self + (-y)
    def __rsub__(self,y): return y+(-self)
    def __mul__(self,y):
        if not isinstance(y,Jet): y=Jet(y)
        return Jet(self.x*y.x,self.dx*y.x+self.x*y.dx)
    __rmul__=__mul__
    def inverse(self):
        inv=self.x**-1
        return Jet(inv,-self.dx*inv*inv)
    def __truediv__(self,y):
        if not isinstance(y,Jet): y=Jet(self.x*0 + y)
        return self*y.inverse()
    def __rtruediv__(self,y): return self.inverse()*y

def solve(A,B):
    M=[list(row)+[b] for row,b in zip(A,B)]
    for j in range(len(M)):
        def nonzero(z):
            return (z.x if isinstance(z, Jet) else z)!=0
        k=next(i for i in range(j,len(M)) if nonzero(M[i][j]))
        M[k],M[j]=M[j],M[k]
        piv=M[j][j]
        M[j][j:]=[v/piv for v in M[j][j:]]
        for i in range(len(M)):
            if i!=j:
                mul=M[i][j]
                M[i][j:]=[v-mul*w for v,w in zip(M[i][j:],M[j][j:])]
    return [row[-1] for row in M]

def evaluate(u,m,c,field):
    z0=Jet(field(0))
    one=Jet(field(1))
    q=[one*4/3,one*12/11,one*3/4]
    alpha=[qi-(ui-1)*(ui-1) for qi,ui in zip(q,u)]
    beta=[qi+ui-1 for qi,ui in zip(q,u)]
    z=[v/qi for v,qi in zip(alpha,q)]
    X=[v/ui for v,ui in zip(z,u)]
    x=[v/w for v,w in zip(alpha,beta)]
    y=[w/qi for w,qi in zip(beta,q)]
    A=X[0]*u[1]+X[1]*u[0];B=X[1]*u[2]+X[2]*u[1]
    p=2*X[1]*u[0]/A;s=2*X[2]*u[1]/B
    P0=[[-m-2*z[1]/A,p,z0],
        [2-p,-m-2*z[0]/A-2*z[2]/B,s],
        [z0,2-s,-m-2*z[1]/B]]
    T=[[y[0],z0,z0,y[1],y[2],z0],[z0,y[1],z0,-y[0],z0,y[2]],
       [z0,z0,y[2],z0,-y[0],-y[1]],[x[0],z0,z0,-x[1],-x[2],z0],
       [z0,x[1],z0,x[0],z0,-x[2]],[one,one,one,z0,z0,z0]]
    a,b,d,p,r,s=solve(T,[-m*y[0],-m*y[1]-2*y[0],-m*y[2]-2*y[0]-2*y[1],
                         -m*x[0]-2*x[1]-2*x[2],-m*x[1]-2*x[2],-m])
    P1=[[a,p,r],[2-p,b,s],[2-r,2-s,d]]
    def G(M):
        return sum(M[i][j]*M[j][i] for i in range(3) for j in range(3))-m*m-2*c
    eqs=[m*m+sum(z)-c,m+sum(P0[i][i] for i in range(3)),G(P0),G(P1)]
    def tr(t,xx,yy,M):
        P=[[m,*xx]]+[[yi,*row] for yi,row in zip(yy,M)]
        h=[one]+([-one]*3 if t==0 else [-v for v in q])
        return -8*sum((sum(P[j][i] for j in range(4))-1)/h[i] for i in range(4))
    tau=tr(0,X,u,P0)+tr(1,x,y,P1)
    return eqs,tau

def check(path):
    raw=(path/'certificates/centre/candidate_mod101.json').read_bytes()
    assert sha256(raw).hexdigest()=='27644afbf3cb8863f5064dfc8bf8ce08f148bed38770e42374c70c73f0f42ac5'
    data=json.loads(raw)
    total=0
    norms=[]
    for comp in data['components']:
        deg=len(comp['h'])-1
        field=fq_default_ctx(modulus=fmpz_mod_poly_ctx(101)(comp['h']),fq_type='FQ_NMOD')
        u=[field(comp['coordinates'][f'u{i}']) for i in range(1,4)]
        q=[field(4)/3,field(12)/11,field(3)/4]
        z=[(qi-(v-1)**2)/qi for v,qi in zip(u,q)]
        A=z[0]*u[1]/u[0]+z[1]*u[0]/u[1]
        B=z[1]*u[2]/u[1]+z[2]*u[1]/u[2]
        m=-(z[0]+z[1])/A-(z[1]+z[2])/B
        base=u+[m,field(1)]
        deriv=[];wave=[]
        for j in range(5):
            v=[Jet(x,field(int(i==j))) for i,x in enumerate(base)]
            eqs,tau=evaluate(v[:3],v[3],v[4],field)
            assert all(e.x==0 for e in eqs)
            deriv.append([e.dx for e in eqs]);wave.append(tau.dx)
        speed=solve(list(zip(*deriv[:4])),[-v for v in deriv[4]])
        slope=wave[4]+sum(v*w for v,w in zip(wave[:4],speed))
        assert slope!=0
        total+=deg
        norms.append(int((-slope).norm()))
        print('degree',deg,'nonzero',str(slope) if deg<=2 else True)
    assert total==512
    assert norms==[46,30,79,48,75,46,18,50,86,1,17]
    print('Norms of d(trace)/d(b^2) modulo 101:', norms)
    print('All 512 wave trace slopes are nonzero.')
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run with assertions enabled')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('release',type=Path)
    check(parser.parse_args().release)
