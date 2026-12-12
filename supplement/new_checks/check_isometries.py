"""Check the fixed-metric group inside all 384 automorphisms of the four-cube."""
from fractions import Fraction as Q
from itertools import permutations, product


def metric_group(scales, ratios):
    vertices = list(product(range(2), repeat=4))
    profiles = [(scales[0], scales[0])]
    profiles.extend((-a, -a * r) for a, r in zip(scales[1:], ratios))
    accepted = set()
    for axes in permutations(range(4)):
        time_preimage = axes.index(0)
        for shift in vertices:
            if all(
                profiles[i][x[0]] == profiles[axes[i]][x[time_preimage] ^ shift[0]]
                for x in vertices for i in range(4)
            ):
                accepted.add((axes, shift))
    return accepted


def check(scales, ratios, spatial_permutations):
    actual = metric_group(scales, ratios)
    expected = {
        ((0,) + p, (0,) + b)
        for p in spatial_permutations for b in product(range(2), repeat=3)
    }
    if actual != expected:
        raise AssertionError((actual - expected, expected - actual))
    print(f"Group order {len(actual)} verified for scales {scales}, ratios {ratios}.")


if __name__ == "__main__":
    check((1, 1, 1, 1), (Q(4, 3), Q(12, 11), Q(3, 4)), [(1, 2, 3)])
    check((4, 2, 2, 1), (Q(3), Q(3), Q(1, 3)), [(1, 2, 3), (2, 1, 3)])
    check((1, 1, 1, 1), (-1, -1, -1), permutations((1, 2, 3)))
