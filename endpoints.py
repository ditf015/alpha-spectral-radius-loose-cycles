"""Endpoint computations from the path recurrence at t = 1/2."""

from math import prod

from sympy import Rational, S

HALF = S.Half

# Proposition 4.7, in manuscript order within each family.
VERTEX_CASES = ((1, 1, 1, 1), (2, 2, 2), (1, 3, 3), (1, 2, 5))
EDGE_CASES = ((2, 3, 4), (2, 2, 7), (1, 5, 6), (1, 4, 8), (1, 3, 14), (1, 1, 2, 2))
# All G cases have left arm lengths [1,1]. Each row gives q, [c,d], z and Psi.
BRIDGE_CASES = (
    (0, (1, 4), Rational(10, 9), S.One),
    (6, (1, 3), Rational(16, 15), S.One),
)

# The three other endpoint comparisons in Theorem 5.1.
EXTRA_EDGES = (((1, 1, 1, 5), Rational(63, 64)), ((3, 3, 3), Rational(125, 128)))
EXTRA_BRIDGE = (0, (2, 2), Rational(9, 8), Rational(63, 64))


def path_value(length: int) -> Rational:
    """Compute f^(length-1)(1/2) and compare with the closed form."""
    if length < 1:
        raise ValueError("a pendent path must have positive length")
    x = HALF
    for _ in range(length - 1):
        x = 1 / (2 - x)
    if x != Rational(length, length + 1):
        raise ValueError(f"path recurrence failed at length {length}")
    return x


def phi(lengths: tuple[int, ...]) -> Rational:
    return HALF ** (len(lengths) - 2) * prod(2 - path_value(n) for n in lengths)


def bridge(q: int, right: tuple[int, int]) -> tuple[Rational, Rational]:
    """Return z and Psi, propagating from e_R towards e_L (including q = 0)."""
    if q < 0:
        raise ValueError("q must be nonnegative")
    z = 1 / (HALF * prod(2 - path_value(n) for n in right))
    if not 0 < z < Rational(q + 2, q + 1):
        raise ValueError(f"z = {z} outside the positivity interval for q = {q}")
    x = z
    for _ in range(q):
        x = 1 / (2 - x)
        if not 0 < x < 2:
            raise ValueError(f"nonpositive connecting incidence for q = {q}")
    left = HALF * (2 - path_value(1)) ** 2
    return z, left * (2 - x)


def check_endpoints() -> dict[str, Rational]:
    """Check the common vertex sum, Phi or Psi, and both bridge conditions."""
    results = {}

    def record(name, value, expected):
        if value != expected:
            raise ValueError(f"{name}: expected {expected}, obtained {value}")
        results[name] = value

    for lengths in VERTEX_CASES:
        # The required vertex sum is 2 at t = 1/2, also for degree four.
        record(f"S_v{lengths}", sum(map(path_value, lengths)), 2)
    for lengths in EDGE_CASES:
        record(f"S_e{lengths}", phi(lengths), 1)
    for lengths, expected in EXTRA_EDGES:
        record(f"S_e{lengths}", phi(lengths), expected)
    for q, right, expected_z, expected_psi in (*BRIDGE_CASES, EXTRA_BRIDGE):
        z, psi = bridge(q, right)
        if z != expected_z:
            raise ValueError(
                f"G({q}, {right}): expected z = {expected_z}, obtained {z}"
            )
        record(f"G({q}; [1,1]:[{right[0]},{right[1]}])", psi, expected_psi)
    if len(results) != 15:
        raise ValueError("expected 15 distinct endpoint comparisons")
    return results
