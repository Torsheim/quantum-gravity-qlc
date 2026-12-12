"""7 December: one uniform enclosure of the worked parity arc."""

from fractions import Fraction as Q

# verify.py checks and loads the two 26 November modules from supplement/new_checks.
from verify_fixed_metric_example import I, K0, SCALE, contraction, residuals, worked

AMPLITUDE = Q(1, 1000)
RADIUS = Q(4, 10**6)
DISK = Q(1, 4)
CONDITION = Q(101, 100)
RATIOS = [Q(4, 3), Q(12, 11), Q(3, 4)]
METRIC = [[Q(1), Q(-1), Q(-1), Q(-1)], [Q(1), *(-q for q in RATIOS)]]


def endpoints(v):
    return [str(Q(v.lo, SCALE)), str(Q(v.hi, SCALE))]


def upper(v, n=8):
    scale = 10**n
    return str(Q(-((-v * scale) // 1), scale))


def complete(x, y, m, triangle, flow):
    matrix = [[I(0) for _ in range(3)] for _ in range(3)]
    for i, j, sign in [(0, 1, 1), (1, 2, 1), (0, 2, -1)]:
        if not triangle and (i, j) == (0, 2):
            continue
        denominator = x[i] * y[j] + x[j] * y[i]
        matrix[i][j] = (2 * x[j] * y[i] + sign * flow) / denominator
        matrix[j][i] = 2 - matrix[i][j]
    for i in range(3):
        matrix[i][i] = -m - sum(matrix[i][j] * y[j] for j in range(3) if i != j) / y[i]
    return matrix


def coefficients(box):
    u, m = box[:3], box[3]
    z = [1 - (v - 1) * (v - 1) / q for v, q in zip(u, RATIOS)]
    x0 = [w / v for w, v in zip(z, u)]
    y1 = [1 + (v - 1) / q for v, q in zip(u, RATIOS)]
    x1 = [w / y for w, y in zip(z, y1)]

    def trace(flow):
        matrix = complete(x1, y1, m, True, flow)
        return m + sum(matrix[i][i] for i in range(3))

    path = complete(x0, u, m, False, 0)
    t0, t1 = trace(0), trace(1)
    triangle = complete(x1, y1, m, True, -t0 / (t1 - t0))
    rows = []
    for t, (x, y, matrix) in enumerate(((x0, u, path), (x1, y1, triangle))):
        columns = [m + sum(y)] + [x[i] + sum(matrix[j][i] for j in range(3)) for i in range(3)]
        rows.append([(v - 1) / h for v, h in zip(columns, METRIC[t])])
    return rows


def check_norm(bound):
    if bound >= DISK:
        raise ValueError("Spectral separation norm threshold exceeded")


def certify(data, base):
    if not __debug__:
        raise RuntimeError("Assertions required by the directed-grid arithmetic")
    nodes = data["all_53_nodes"]
    for name, centre in zip(("u1", "u2", "u3", "m"), worked, strict=True):
        root = nodes[name]["outward_decimal_enclosure"]
        if not centre - RADIUS < Q(root["lower"]) <= Q(root["upper"]) < centre + RADIUS:
            raise ValueError(f"{name} outside the contraction box")

    eigenvalues = [list(map(Q, pair["enclosure"])) for pair in base["ordered_eigenvalues"]]
    separation = min(eigenvalues[i + 1][0] - eigenvalues[i][1] for i in range(15))
    if separation <= 2 * DISK:
        raise ValueError("Base eigenvalue disks overlap")
    low, high = map(Q, base["weight_ratio_rho"])
    if not 1 < low <= high < CONDITION**2:
        raise ValueError("Similarity condition bound failed")

    power = I(1 - AMPLITUDE**2, 1)
    err, lip, unit_min = contraction(worked, RADIUS, power, K0)
    if lip >= Q(15, 100) or err + lip * RADIUS >= RADIUS:
        raise ValueError("Uniform contraction failed")
    if unit_min <= Q(1, 10):
        raise ValueError("Insufficient separation of the 23 regularity factors from zero")

    box = [I(x - RADIUS, x + RADIUS) for x in worked]
    rows = coefficients(box)
    # A consistency test: the two trace enclosures must intersect.
    tau = -8 * sum(sum(row) for row in rows)
    inherited = residuals(box, I, power, trace=True)
    if tau.lo > inherited.hi or inherited.lo > tau.hi:
        raise ValueError("Inconsistent trace enclosures")

    widths = [[Q(v.hi - v.lo, SCALE) for v in row] for row in rows]
    row_bound = max(
        2 * sum(widths[t]) + 2 * AMPLITUDE * sum(abs(1 / h) for h in METRIC[t])
        for t in range(2)
    )
    # The 16-dimensional Euclidean operator norm is at most four times the row norm.
    norm_bound = CONDITION * 4 * row_bound
    check_norm(norm_bound)
    return {
        "status": "PASS",
        "amplitude": str(AMPLITUDE),
        "coordinate_radius": str(RADIUS),
        "contraction_error_upper": upper(err, 12),
        "contraction_lipschitz_upper": upper(lip),
        "selfmap_bound_upper": upper(err + lip * RADIUS, 12),
        "unit_abs_lower": str(unit_min),
        "coefficient_intervals": [[endpoints(v) for v in row] for row in rows],
        "coefficient_width_upper": [[upper(v) for v in row] for row in widths],
        "row_norm_bound_upper": upper(row_bound),
        "similarity_norm_bound_upper": upper(norm_bound),
        "disc_radius": str(DISK),
        "base_min_separation_lower": str(separation),
        "gap_lower": str(eigenvalues[1][0] - DISK),
        "scope": "Uniform enclosure on |b|<=1/1000; inherited QLC reconstruction and base spectrum",
    }
