"""23 November: enclose the eight real Walsh blocks at the worked centre."""

from fractions import Fraction as Q
from math import isqrt


class Interval:
    """Rational endpoints. Only the square root needs directed rounding."""

    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = self.lo if hi is None else Q(hi)
        if self.hi < self.lo:
            raise ValueError("Reversed interval")

    def __add__(self, other):
        other = interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + -interval(other)

    def __rsub__(self, other):
        return interval(other) + -self

    def __mul__(self, other):
        other = interval(other)
        products = [x * y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = interval(other)
        if other.lo <= 0 <= other.hi:
            raise ValueError("Zero in denominator interval")
        return self * Interval(1 / other.hi, 1 / other.lo)

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Interval(low, max(self.lo**2, self.hi**2))

    def sqrt(self):
        if self.lo < 0:
            raise ValueError("Negative radicand")
        scale = 10**18
        lo = isqrt(self.lo.numerator * scale**2 // self.lo.denominator)
        hi = isqrt(self.hi.numerator * scale**2 // self.hi.denominator) + 1
        result = Interval(Q(lo, scale), Q(hi, scale))
        if result.lo**2 > self.lo or result.hi**2 < self.hi:
            raise ArithmeticError("Incorrect square root rounding")
        return result

    def decimals(self):
        scale = 10**8

        def decimal(n):
            sign = "-" if n < 0 else ""
            return f"{sign}{abs(n) // scale}.{abs(n) % scale:08d}"

        return [decimal(self.lo * scale // 1), decimal(-((-self.hi * scale) // 1))]


def interval(value):
    return value if isinstance(value, Interval) else Interval(value)


def enclosure(node):
    bounds = node["outward_decimal_enclosure"]
    return Interval(bounds["lower"], bounds["upper"])


def coefficients(data):
    """Contract the reconstructed column sums using the two metric slices."""
    nodes = data["all_53_nodes"]
    q = [Q(4, 3), Q(12, 11), Q(3, 4)]
    rows = []
    for t, prefix in enumerate(("u", "Y")):
        y = [enclosure(nodes[f"{prefix}{i}"]) for i in range(1, 4)]
        row = [enclosure(nodes["m"]) - 1 + sum(y)]
        for i in range(3):
            x = enclosure(data["temporal_v0a"][f"slice_{1 - t}"][i])
            col = sum(enclosure(data[f"M{t}"][j][i]) for j in range(3))
            row.append((1 - x - col) / (1 if t == 0 else q[i]))
        rows.append(row)
    if any(z.hi >= 0 for row in rows for z in row):
        raise ValueError("All eight coefficients must be strictly negative")
    return rows


def diagonal(row, mask):
    return -row[0] - 2 * sum(row[i + 1] for i in range(3) if mask & (1 << i))


def controls():
    """Check the index convention using an independent rational test matrix."""
    rates = [[-2, -3, -5, -7], [-11, -13, -17, -19]]
    vertices = range(16)
    weights = [Q(2, 11) if v & 1 else Q(1) for v in vertices]
    matrix = [[0] * 16 for _ in vertices]
    for v in vertices:
        for i, rate in enumerate(rates[v & 1]):
            matrix[v][v ^ (1 << i)] += rate
            matrix[v][v] -= rate
    for v in vertices:
        for j in vertices:
            if weights[v] * matrix[v][j] != weights[j] * matrix[j][v]:
                raise ValueError("Weighted balance control failed")
    if all(matrix[v][j] == matrix[j][v] for v in vertices for j in vertices):
        raise ValueError("Counting measure incorrectly passed the balance check")

    for mask in range(8):
        signs = [(-1) ** ((v >> 1) & mask).bit_count() for v in vertices]
        for source in range(2):
            for v in vertices:
                rates_here = rates[v & 1]
                expected = rates_here[0] if v & 1 != source else diagonal(rates_here, mask)
                action = sum(matrix[v][j] * signs[j] for j in range(source, 16, 2))
                if action != signs[v] * expected:
                    raise ValueError("Walsh action control failed")


def audit(data, digest):
    controls()
    rows = coefficients(data)
    temporal = [row[0] for row in rows]
    rho = temporal[0] / temporal[1]
    blocks, eigenvalues = [], []
    for mask in range(8):
        a, d = (diagonal(row, mask) for row in rows)
        delta = (a - d).square() + 4 * temporal[0] * temporal[1]
        if delta.lo <= 0:
            raise ValueError("Nonpositive discriminant")
        if mask == 0:
            pair = [Interval(0), -sum(temporal)]  # exact constant mode
        else:
            root = delta.sqrt()
            pair = [(a + d - root) / 2, (a + d + root) / 2]
        eigenvalues.extend((z, mask, j) for j, z in enumerate(pair))
        blocks.append({"mask": mask, "discriminant": delta.decimals(),
                       "eigenvalues": [z.decimals() for z in pair]})

    eigenvalues.sort(key=lambda item: item[0].lo)
    if any(x[0].hi >= y[0].lo for x, y in zip(eigenvalues, eigenvalues[1:])):
        raise ValueError("Overlapping eigenvalue enclosures")
    if eigenvalues[0][0].decimals() != ["0.00000000"] * 2 or eigenvalues[1][0].lo <= Q(344, 100):
        raise ValueError("Incorrect inertia or insufficient gap")
    return {
        "status": "PASS",
        "source_sha256": digest,
        "b": [[z.decimals() for z in row] for row in rows],
        "weight_ratio_rho": rho.decimals(),
        "blocks": blocks,
        "ordered_eigenvalues": [
            {"mask": mask, "branch": j, "enclosure": z.decimals()}
            for z, mask, j in eigenvalues
        ],
        "gap": eigenvalues[1][0].decimals(),
        "all_16_simple": True,
        "inertia_positive_zero_negative": [15, 1, 0],
        "controls": ["256 balance entries", "256 Walsh entries", "counting-measure mutation rejected"],
        "scope": "Exact interval consequences of the inherited worked-point enclosure; no 204-point spectral census",
    }
