"""30 November: exact Walsh controls on a test family, not on sampled QLCs."""

import sympy as s


def zero(matrix):
    return all(s.expand(entry) == 0 for entry in matrix)


def operator(rates):
    matrix = s.zeros(16)
    for v in range(16):
        for i, rate in enumerate(rates[v & 1]):
            matrix[v, v ^ (1 << i)] += rate
            matrix[v, v] -= rate
    return matrix


def block(rates, mask):
    result = s.zeros(2)
    for t, row in enumerate(rates):
        result[t, 1 - t] = row[0]
        result[t, t] = -row[0] - 2 * sum(row[i + 1] for i in range(3) if mask & (1 << i))
    return result


def audit():
    b = s.symbols("b", real=True)
    x = s.symbols("x")
    h = [[1, -1, -1, -1], [1, -s.Rational(4, 3), -s.Rational(12, 11), -s.Rational(3, 4)]]
    inverse_h = [[s.S.One / z for z in row] for row in h]
    rates = [[-2 - b**2, -3, -5, -7], [-11, -13, -17, -19]]
    omega = s.diag(*[(-1) ** v.bit_count() for v in range(16)])
    drift = operator(inverse_h)
    wave = operator(rates) + s.I * b * omega * drift
    translation = s.zeros(16)
    for v in range(16):
        translation[v, v ^ 2] = 1

    translated = translation * wave * translation
    if not zero(translated - s.conjugate(wave)) or not zero(translated - wave.subs(b, -b)):
        raise ValueError("Translation symmetry failed")
    if not zero(wave * s.ones(16, 1)):
        raise ValueError("Nonzero row sum")
    if zero(omega * drift - drift * omega):
        raise ValueError("Reversed operator order went undetected")
    if s.im(wave[0, 0]) != 2 * b:
        raise ValueError("Imaginary diagonal control failed")

    # Omega couples the complementary spatial masks, with an extra temporal sign.
    sign = s.diag(1, -1)
    polynomials = []
    for m in range(4):
        n = m ^ 7
        basis = s.zeros(16, 4)
        for v in range(16):
            for k, mask in enumerate((m, n)):
                basis[v, 2 * k + (v & 1)] = (-1) ** ((v >> 1) & mask).bit_count()
        top = block(rates, m).row_join(s.I * b * sign * block(inverse_h, n))
        bottom = (s.I * b * sign * block(inverse_h, m)).row_join(block(rates, n))
        reduced = top.col_join(bottom)
        if not zero(wave * basis - basis * reduced):
            raise ValueError(f"Incorrect action on masks {m}, {n}")
        p = s.expand(reduced.charpoly(x).as_expr())
        if s.expand(p - p.subs(b, -b)) != 0:
            raise ValueError("Characteristic polynomial is not even in b")
        if s.expand(p - s.conjugate(p).subs(s.conjugate(x), x)) != 0:
            raise ValueError("Nonreal characteristic coefficient")
        polynomials.append(str(p))

    return {
        "status": "PASS",
        "sympy": s.__version__,
        "checks": [
            "16 vertex row sums",
            "translation conjugation and sign symmetry",
            "four full Walsh action identities",
            "four real even quartics",
            "nonzero imaginary diagonal",
            "reversed Omega D mutation rejected",
        ],
        "control_characteristic_polynomials": polynomials,
        "scope": "Exact control family; not a QLC point or a finite-amplitude spectrum certificate",
    }
