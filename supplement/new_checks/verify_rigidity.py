"""Verify unrestricted fixed-metric tangent ranks over the complete 101-adic residue witness."""
import argparse
import importlib.util
import json
from hashlib import sha256
from itertools import product
from pathlib import Path
from flint import fmpz_mod_poly_ctx, fq_default_ctx

D = range(4)


def slots(t, i, j, k):
    """At fixed i: one U, three v, three w; lower indices are symmetric."""
    if j == k == i:
        return (t, i, 'U', i)
    if j == k:
        return (t, i, 'w', j)
    if i in (j, k):
        return (t, i, 'v', k if i == j else j)
    return None


def coefficients(field, blocks, q):
    h = [[field(1)] + [-field(1)] * 3, [field(1)] + [-a for a in q]]
    vals = {}
    for t, i, j in product(range(2), D, D):
        if i == j:
            vals[t, i, 'U', i] = 1 + blocks[t][i][i]
            continue
        vals[t, i, 'v', j] = blocks[1-t if i == 0 else t][i][j]
        if i == 0:
            w = -h[1-t][j]*(1-blocks[1-t][j][0]) + h[t][j]
        elif j == 0:
            w = blocks[t][0][i] / h[t][i]
        else:
            w = h[t][j]*blocks[t][j][i]/h[t][i]
        vals[t, i, 'w', j] = w
    return h, vals


def jacobian_rows(field, h, vals, mask, star=0):
    """Differentiate E directly. No localized equations or support restrictions."""
    cols = {a: i for i, a in enumerate(sorted(vals))}
    zero, one = field(0), field(1)
    signs = [1] + [(-1 if mask & (1 << n) else 1) for n in range(3)]
    def update(row, var, c):
        if var is not None and not c.is_zero():
            j = cols[var]
            entry = row.get(j, zero) + c
            if not entry.is_zero(): row[j] = entry
            elif j in row: del row[j]
    for t,p,q,r in product(range(2), D, D, D):
        row = {}
        res = (h[t ^ (p == 0)][r]-h[t][r]) * int(q == r)
        var = slots(t,r,p,q)
        update(row, var, h[t][r])
        res += h[t][r] * vals.get(var, zero)
        for i,j in product(D,repeat=2):
            if ((1 << i) ^ (1 << j)) != ((1 << p) ^ (1 << q)):
                continue
            shifted = slots(t ^ (i == 0),i,j,r)
            at_sigma = slots(t,i,p,q)
            cshift = vals.get(shifted, zero)
            sig = one * int(p == j and q == i) - vals.get(at_sigma, zero)
            update(row, shifted, signs[i]*h[t][i]*sig)
            update(row, at_sigma, -h[t][i]*cshift)
            res += h[t][i]*cshift*sig
        if not res.is_zero(): raise ValueError(f"Base point fails original metric equation {t,p,q,r} ({res})")
        yield row

    if star:
        for t,a,p,q in product(range(2), D, D, D):
            row = {}
            first = slots(t,a,p,q)
            update(row, first, one)
            res = vals.get(first,zero)
            for j,k in product(D, repeat=2):
                if ((1 << j) ^ (1 << k)) != ((1 << p) ^ (1 << q)):
                    continue
                time = t ^ (j == 0) ^ (k == 0)
                c_slot = slots(time,a,j,k)
                sig_slot = slots(t,k,p,q)
                sig = one * int(p == j and q == k) - vals.get(sig_slot,zero)
                base_c = vals.get(c_slot,zero)
                update(row,c_slot,star*signs[j]*signs[k]*sig)
                update(row,sig_slot,-base_c)
                res += base_c*sig
            if not res.is_zero(): raise ValueError("Base point fails original star equation")
            yield row


def rank(rows):
    pivots = {}
    for row in rows:
        while row:
            j = min(row)
            if j not in pivots:
                inv = row[j] ** -1
                pivots[j] = {k:v*inv for k,v in row.items() if k != j}
                break
            c = row.pop(j)
            for k,v in pivots[j].items():
                w = row.get(k,0) - c*v
                if not w.is_zero(): row[k] = w
                elif k in row: del row[k]
    return len(pivots)


def run(root):
    import os
    os.environ['QLC_SUBMISSION_ROOT'] = str(root.resolve())
    spec=importlib.util.spec_from_file_location('qlc_reconstruction', root/'examples/worked_connection/pilot.py')
    pilot=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(pilot)
    witness = (root/'certificates/centre/candidate_mod101.json').read_bytes()
    if sha256(witness).hexdigest() != '27644afbf3cb8863f5064dfc8bf8ce08f148bed38770e42374c70c73f0f42ac5':
        raise ValueError("Unexpected coordinate witness")
    data = json.loads(witness)
    if data['prime'] != 101 or sum(len(c['h'])-1 for c in data['components']) != 512:
        raise ValueError("Incorrect residue witness characteristic or degree")
    for comp in data['components']:
        field = fq_default_ctx(modulus=fmpz_mod_poly_ctx(101)(comp['h']), fq_type='FQ_NMOD')
        e=pilot.circuit(field(comp['coordinates']['u3']), field)
        if any(e[n] != field(comp['coordinates'][n]) for n in ['u1','u2','u3']):
            raise ValueError("Modular coordinates mismatch")
        h,vals=coefficients(field, pilot.blocks(e,field)[2], [e['q'+str(i)] for i in (1,2,3)])
        ranks=[rank(jacobian_rows(field,h,vals,mask)) for mask in range(8)]
        extras = [rank(jacobian_rows(field,h,vals,7,star)) for star in (1,-1)]
        if ranks != [56]*7+[49] or extras != [56,49]:
            raise ValueError(f"Unexpected ranks {ranks}, {extras}")
        print(len(comp['h'])-1, ranks, extras, flush=True)


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('release', type=Path)
    run(parser.parse_args().release)
