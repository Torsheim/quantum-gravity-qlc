"""Fixed-metric parity example. Uses the directed grid module verify_exception."""
from fractions import Fraction as Q
from verify_exception import I, Jet, SCALE

# Override jet's default vector length via four explicitly seeded derivatives.
class J(Jet):
    def __init__(self, v, d=(0,0,0,0)):
        super().__init__(v,d)
    def __add__(self, other):
        other = lift(other)
        return J(self.v+other.v,[x+y for x,y in zip(self.d,other.d)])
    __radd__ = __add__
    def __neg__(self):
        return J(-self.v,[-x for x in self.d])
    def __sub__(self, other):
        return self + (-lift(other))
    def __rsub__(self, other):
        return lift(other)-self
    def __mul__(self, other):
        other=lift(other)
        return J(self.v*other.v,[x*other.v+self.v*y for x,y in zip(self.d,other.d)])
    __rmul__ = __mul__
    def __truediv__(self, other):
        other=lift(other)
        value=self.v/other.v
        return J(value,[(x-value*y)/other.v for x,y in zip(self.d,other.d)])
    def __rtruediv__(self, other):
        return lift(other)/self
def lift(x):
    return x if isinstance(x,J) else J(x)


def residuals(v, as_number, power, trace=False):
    u1,u2,u3,m=v
    u=v[:3]
    q=[as_number(Q(4,3)),as_number(Q(12,11)),as_number(Q(3,4))]
    alpha=[h-(w-1)*(w-1) for h,w in zip(q,u)]
    beta=[h+w-1 for h,w in zip(q,u)]
    z=[a/h for a,h in zip(alpha,q)]
    x0=[y/v for y,v in zip(z,u)]
    x1=[a/b for a,b in zip(alpha,beta)]
    y1=[b/h for b,h in zip(beta,q)]
    def complete(x,y,triangle,flow):
        M=[[0]*3 for _ in range(3)]
        for i,j,sign in ((0,1,1),(1,2,1),(0,2,-1)):
            if (i,j)==(0,2) and not triangle:
                continue
            A=x[i]*y[j]+x[j]*y[i]
            M[i][j]=(2*x[j]*y[i]+sign*flow)/A
            M[j][i]=2-M[i][j]
        for i in range(3):
            M[i][i]=-m-sum(M[i][j]*y[j] for j in range(3) if j!=i)/y[i]
        return M
    def tau(M):
        return m+sum(M[i][i] for i in range(3))
    def g(M):
        return sum(M[i][j]*M[j][i] for i in range(3) for j in range(3))-m*m-2*power
    path=complete(x0,u,False,0)
    test0=tau(complete(x1,y1,True,0));test1=tau(complete(x1,y1,True,1))
    tri=complete(x1,y1,True,-test0/(test1-test0))
    if trace:
        # W=I+diag(h)^(-1) P^T diag(h); f=i*b*omega adds zero to
        # the full function-space trace after summing the spatial vertices.
        total=0
        for t,(x,y,M) in enumerate(((x0,u,path),(x1,y1,tri))):
            h=[1]+([-1]*3 if t==0 else [-v for v in q])
            col_sums=[m+sum(y)]+[x[i]+sum(M[j][i] for j in range(3)) for i in range(3)]
            total=total+sum((entry-1)/weight for entry,weight in zip(col_sums,h))
        return -8*total
    d=[h*w/b for h,w,b in zip(q,u,beta)]
    units=[s for i in range(3) for s in (d[i],q[i]-d[i],q[i]-d[i]*d[i])]
    E=sum(x1[i]*x1[i]*(y1[(i+1)%3]*y1[(i+1)%3]-y1[(i-1)%3]*y1[(i-1)%3]) for i in range(3))
    units.extend((sum(z), x0[0]*u[1]+x0[1]*u[0], x0[1]*u[2]+x0[2]*u[1], E))
    units.extend(M[i][j] for M in (path,tri) for i in range(3) for j in range(3) if i!=j and not (M is path and {i,j}=={0,2}))
    return [m*m+sum(z)-power,tau(path),g(path),g(tri)], units

K0 = [[Q(s) for s in row.split()] for row in (
    "0.028165 -0.109540 -0.025511 0.021713",
    "0.207815 -0.364918 0.053518 -0.019456",
    "0.378240 -0.589471 -0.171479 -0.065688",
    "0.254129 -0.850078 -0.139998 -0.062765")]
def contraction(center,rad,power,K):
    p=[I(x) for x in center]
    vals, _=residuals(p,I,power)
    err=max(sum(K[i][j]*vals[j] for j in range(4)).bound() for i in range(4))
    box=[I(x-rad,x+rad) for x in center]
    V=[J(x,[int(i==j) for j in range(4)]) for i,x in enumerate(box)]
    f,units=residuals(V,J,J(power))
    lip=max(sum((int(i==j)-sum(K[i][k]*f[k].d[j] for k in range(4))).bound()
                for j in range(4)) for i in range(4))
    umin=min(min(abs(Q(x.v.lo,SCALE)),abs(Q(x.v.hi,SCALE))) for x in units)
    assert len(units)==23 and all(x.v.nonzero() for x in units)
    return err,lip,umin

def row(xs):
    return tuple(Q(x) for x in xs.split())

worked = row("-0.4187284043 -0.4102925777 -0.4005416805 -1.9869902124")
small = row("-0.418730461233966 -0.410320169676764 -0.400532072388224 -1.986975072362409")
large = row("-0.418933726007885 -0.413073520588534 -0.399568717129137 -1.985480258719133")
Klarge = [row(s) for s in (
    "0.028313 -0.109626 -0.025678 0.021768",
    "0.209619 -0.367584 0.055158 -0.019811",
    "0.377947 -0.588417 -0.172222 -0.066019",
    "0.255322 -0.851604 -0.139645 -0.063306")]
def check():
    # Quadratic Lagrange predictor in t=b^2, interpolating the three centres.
    a,z = Q(1,10000),Q(1,100)
    def predict(t):
        return [x*(t-a)*(t-z)/(a*z) + y*t*(t-z)/(a*(a-z)) + w*t*(t-a)/(z*(z-a))
                for x,y,w in zip(worked,small,large)]
    n = 4096
    r = Q(4,10**6)
    centers=[]
    for i in range(n):
        centre=predict(z*Q(2*i+1,2*n))
        power=I(1-z*Q(i+1,n),1-z*Q(i,n))
        e,l,umin=contraction(centre,r,power,K0)
        assert l<Q(15,100) and e+r*l<r/2 and umin>Q(1,10)
        centers.append(centre)
    # At a common endpoint the root lies in the inner half of the old
    # box and hence in the next full box, which has a unique root.
    assert all(max(abs(x-y) for x,y in zip(p,q))<r/2 for p,q in zip(centers,centers[1:]))
    assert max(abs(x-y) for x,y in zip(worked,centers[0]))+Q(1,10**9)<r
    fine=Q(1,10**10)
    for point,i in ((small, int(a*n/z)), (large, n-1)):
        assert max(abs(x-y) for x,y in zip(point,centers[i]))+fine<r
    for center,power,K in ((small,Q(9999,10000),K0),(large,Q(99,100),Klarge)):
        e,l,umin=contraction(center,fine,I(power),K)
        assert e<Q(1,10**13) and l<Q(1,1000) and e+fine*l<fine
        assert umin>Q(1,10)
    for ctr,rad,pw,enclosure in ((worked,Q(1,10**9),Q(1),("272.67936","272.67942")),
                                  (large,fine,Q(99,100),("272.60943","272.60945"))):
        trace=residuals([I(t-rad,t+rad) for t in ctr],I,I(pw),trace=True)
        assert trace.inside(*enclosure)
    print("PASS: full wave trace endpoints certify an interval of distinct spectra.")
    print("PASS: 4096 overlapping interval slabs from b=0 to b=0.1;")
    print("certified radius 1e-10 boxes at b=0.01 and b=0.1, all 23 units >0.1.")

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
