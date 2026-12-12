"""Compute the first wave-trace derivative in b^2 on the integrated parity curve."""
from itertools import product
import importlib.util
import argparse
import json
import os
from pathlib import Path
from flint import fmpz_mod_poly_ctx, fq_default_ctx
from verify_rigidity import coefficients, jacobian_rows, slots

D=range(4)


def solve(rows, rhs, size, field):
    pivots={}
    for row, value in zip(rows, rhs, strict=True):
        while row:
            j=min(row)
            if j not in pivots:
                inv=row.pop(j)**-1
                pivots[j]=({k:y*inv for k,y in row.items()},value*inv)
                break
            tail,known=pivots[j]
            factor=row.pop(j)
            value-=factor*known
            for k,y in tail.items():
                a=row.get(k,field(0))-factor*y
                if a.is_zero():
                    row.pop(k,None)
                else:
                    row[k]=a
        else:
            if not value.is_zero():
                raise ValueError('Inconsistent quadratic correction')
    if len(pivots)!=size:
        raise ValueError('Non-unique quadratic correction')
    ans=[None]*size
    for j in reversed(range(size)):
        tail,known=pivots[j]
        ans[j]=known-sum((val*ans[k] for k,val in tail.items()),field(0))
    return ans


def run(root):
    os.environ['QLC_SUBMISSION_ROOT']=str(root)
    spec=importlib.util.spec_from_file_location('qlc_baseline',root/'examples/worked_connection/pilot.py')
    pilot=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pilot)
    data=json.loads((root/'certificates/centre/candidate_mod101.json').read_text())
    for comp in data['components']:
        field=fq_default_ctx(modulus=fmpz_mod_poly_ctx(101)(comp['h']),fq_type='FQ_NMOD')
        e=pilot.circuit(field(comp['coordinates']['u3']),field)
        h,vals=coefficients(field,pilot.blocks(e,field)[2],[e['q'+str(i)] for i in (1,2,3)])
        rhs_metric=[h[t][p]*int(p==q==r) for t,p,q,r in product(range(2),D,D,D)]
        rhs_star=[field(int(a==p==q)) for t,a,p,q in product(range(2),D,D,D)]
        sol=solve(jacobian_rows(field,h,vals,0,star=1),rhs_metric+rhs_star,56,field)
        deriv=dict(zip(sorted(vals),sol))
        value=-8*sum((deriv[slots(t,i,j,j)]/h[t][j] for t,i,j in product(range(2),D,D)),field(0))
        if value.is_zero():
            raise ValueError('Stationary trace modulo 101')
        print(len(comp['h'])-1, int(value.norm()), flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('release',type=Path)
    run(parser.parse_args().release.resolve())
