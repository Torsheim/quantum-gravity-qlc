"""Independent 16-vertex check of Walsh Jacobians by quadratic polarization at p=101."""
from itertools import product
import json
import os
from pathlib import Path
import sys

P=101
D=range(4)


def original(C, Cbar, h, x, p, q, r):
    """Rows E_{pqr}, T^p_{qr}. All coefficients are in a single vertex frame."""
    metric=(h[x^(1<<p)][r] - h[x][r])*int(q==r) + h[x][r]*C[x,r,p,q]
    star=C[x,p,q,r]
    for i,j in product(D, repeat=2):
        if (1<<i)^(1<<j) == (1<<p)^(1<<q):
            sigma=int(p==j and q==i)-C[x,i,p,q]
            metric+=h[x][i]*C[x^(1<<i),i,j,r]*sigma
        if (1<<i)^(1<<j) == (1<<q)^(1<<r):
            sigma=int(q==i and r==j)-C[x,j,q,r]
            star+=Cbar[x^(1<<i)^(1<<j),p,i,j]*sigma
    return metric%P,star%P


def run(release, program):
    sys.path.insert(0,str(program.parent))
    import verify_rigidity as calc
    from flint import fq_default_ctx, fmpz_mod_poly_ctx
    os.environ['QLC_SUBMISSION_ROOT']=str(release)
    sys.path.insert(0,str(release/'examples/worked_connection'))
    import pilot
    witness=json.loads((release/'certificates/centre/candidate_mod101.json').read_text())['components'][0]
    assert len(witness['h'])==2
    field=fq_default_ctx(modulus=fmpz_mod_poly_ctx(P)(witness['h']),fq_type='FQ_NMOD')
    e=pilot.circuit(field(witness['coordinates']['u3']), field)
    h,vals=calc.coefficients(field,pilot.blocks(e,field)[2],[e[f'q{i}'] for i in (1,2,3)])
    weights=[[int(v) for v in h[x&1]] for x in range(16)]
    keys=sorted(vals)
    V={k:int(v) for k,v in vals.items()}
    # Deterministic generic direction in the slots of each character space.
    v=[(67*(j+1)**3+17*j+13)%P for j in range(len(keys))]
    data=dict(zip(keys,v))
    for mask in range(8):
        def ch(x): return (-1)**(((x>>1)&mask).bit_count())
        cplus,cminus={},{}
        for x,i,j,k in product(range(16),D,D,D):
            if j==k==i: key=(x&1,i,'U',i)
            elif j==k: key=(x&1,i,'w',j)
            elif i==j: key=(x&1,i,'v',k)
            elif i==k: key=(x&1,i,'v',j)
            else: key=None
            base=V.get(key,0); dif=ch(x)*data.get(key,0)
            cplus[x,i,j,k]=(base+dif)%P
            cminus[x,i,j,k]=(base-dif)%P
        for conjugate in (1,-1):
            mats=list(calc.jacobian_rows(field,h,vals,mask,conjugate))
            assert len(mats)==256
            for x,p,q,r in product(range(16),D,D,D):
                cbplus,cbminus=(cplus,cminus) if conjugate==1 else (cminus,cplus)
                plus=original(cplus,cbplus,weights,x,p,q,r)
                minus=original(cminus,cbminus,weights,x,p,q,r)
                for i in range(2):
                    row=mats[128*i+64*(x&1)+16*p+4*q+r]
                    result=ch(x)*sum(int(coef)*v[j] for j,coef in row.items())
                    assert (2*result-plus[i]+minus[i])%P==0,(x,p,q,r,i,mask,conjugate)
    print("32768 exact polarization checks passed at the first linear residue point.")

if __name__=='__main__': run(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
