"""Check four analytic tangent directions against the unreduced Jacobian rows.

Place beside verify_rigidity.py and supply the extracted qlc_release directory.
"""
import argparse
import importlib.util
import json
import os
from hashlib import sha256
from pathlib import Path
from flint import fmpz_mod_poly_ctx, fq_default_ctx
from verify_rigidity import coefficients, jacobian_rows


def verify(release):
    os.environ['QLC_SUBMISSION_ROOT'] = str(release)
    spec = importlib.util.spec_from_file_location(
        'qlc_reconstruction', release/'examples/worked_connection/pilot.py')
    pilot = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pilot)
    raw = (release/'certificates/centre/candidate_mod101.json').read_bytes()
    if sha256(raw).hexdigest() != '27644afbf3cb8863f5064dfc8bf8ce08f148bed38770e42374c70c73f0f42ac5':
        raise ValueError('Unexpected centre witness')
    for comp in json.loads(raw)['components']:
        field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(101)(comp['h']), fq_type='FQ_NMOD')
        e = pilot.circuit(field(comp['coordinates']['u3']), field)
        blocks = pilot.blocks(e, field)[2]
        metric, vals = coefficients(field, blocks, [e[f'q{i}'] for i in (1,2,3)])
        cols = sorted(vals)
        rows = list(jacobian_rows(field,metric,vals,7,-1))
        if len(rows) != 256:
            raise ValueError('Incomplete Jacobian')
        # In the spatial parity basis the total-parity diagonal has
        # opposite signs on opposite time slices.
        vectors = [{slot: field((-1)**slot[0] if slot[2]=='U' else 0)
                    for slot in cols}]
        for t,alpha,beta in ((0,field(1),field(0)), (0,field(0),field(1)),
                             (1,blocks[1][0][0],field(1))):
            P = blocks[t]
            m = P[0][0]
            S = sum(P[0][j]*P[j][0] for j in range(1,4))
            vector = {slot: field(0) for slot in cols}
            for i in range(1,4):
                for j in range(1,4):
                    n = alpha*int(i==j) + beta*P[i][j] + (m*beta-alpha)*P[i][0]*P[0][j]/S
                    if i==j:
                        vector[t,i,'U',i] = n
                    else:
                        vector[t,i,'v',j] = n
                        vector[t,j,'w',i] = metric[t][i]*n/metric[t][j]
            vectors.append(vector)
        for vector in vectors:
            if any(sum(coef*vector[cols[j]] for j,coef in row.items()) != 0 for row in rows):
                raise ValueError('A tangent vector fails a raw equation')
        print('degree',len(comp['h'])-1,': four vectors satisfy all 256 rows')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('release',type=Path)
    verify(parser.parse_args().release.resolve())
