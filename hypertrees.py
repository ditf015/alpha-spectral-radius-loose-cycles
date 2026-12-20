"""Normalized incidence differences for the four hypertrees in Theorem 5.1."""

from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from math import prod

from sympy import Expr, Float, Poly, Rational, S, Symbol, cancel, factor, sympify

t = Symbol("t")
HALF = S.Half
LOW, HIGH = Rational(8, 9), Rational(10, 9)


@dataclass(frozen=True)
class Hypertree:
    """An edge lists a(v,e) at its non-leaves. Fill to size k with fresh leaves of weight 1."""

    k: int
    edges: dict[str, dict[str, Expr]]


def pendent(roots: str) -> dict[str, dict[str, Expr]]:
    """One pendent edge per occurrence of a root (so 'vv' gives two at v)."""
    return {f"p{i}": {v: t} for i, v in enumerate(roots, 1)}


def examples() -> dict[str, Hypertree]:
    """Each call creates fresh edge dictionaries, in the order of the definitions."""
    u = 2 - t
    return {
        "H1": Hypertree(
            4,
            {
                "central": {"v": S.One, "a": u, "b": u, "c": u},
                **pendent("vvabc"),
            },
        ),
        "H2": Hypertree(
            4,
            {
                "left": {"v": HIGH, "a": u, "b": u, "c": u},
                "right": {"v": LOW, "d": u, "e": u},
                **pendent("abcde"),
            },
        ),
        "H3": Hypertree(
            3,
            {
                "central": {"v": LOW, "a": u, "b": u},
                "vw": {"v": 1 / u, "w": u},  # length-two arm ends at p4
                **pendent("vabw"),
            },
        ),
        "H4": Hypertree(
            3,
            {
                "left": {"x": LOW, "a": u, "b": u},
                "middle": {"x": HIGH, "y": HIGH, "z": u},
                "right": {"y": LOW, "c": u, "d": u},
                **pendent("abcdz"),
            },
        ),
    }


def has_interior_root(polynomial: Expr) -> bool:
    """Count distinct roots exactly after removing both endpoint factors."""
    p = Poly(polynomial, t, domain="QQ")
    if p.is_zero:
        return True
    for endpoint in (S.Zero, HALF):
        linear = Poly(t - endpoint, t, domain="QQ")
        while p.eval(endpoint) == 0:
            p = p.exquo(linear)
    return p.count_roots(0, HALF) != 0


@lru_cache(maxsize=None, typed=True)
def interval_sign(value: Expr) -> int:
    """Return the strict sign on (0, 1/2), or 0 for the zero function.

    The inputs are reduced rational functions. A pole or even an isolated
    interior zero of a nonzero function is a failed check.
    """
    expr = sympify(value)
    if expr.has(Float):
        raise ValueError(f"inexact input: {expr}")
    num, den = cancel(expr).as_numer_denom()
    if has_interior_root(den):
        raise ValueError(f"interior pole: {expr}")
    if num == 0:
        return 0
    if has_interior_root(num):
        raise ValueError(f"interior zero: {expr}")
    return 1 if expr.subs(t, Rational(1, 4)) > 0 else -1


def differences(tree: Hypertree) -> dict[str, Expr]:
    """Check the tree and positivity, then compute every R_v and R_e."""
    if tree.k < 3 or not tree.edges:
        raise ValueError("expected a nonempty k-uniform hypertree with k >= 3")
    incident = defaultdict(list)
    leaves = 0
    result = {}
    for name, edge in tree.edges.items():
        s = len(edge)
        if not 1 <= s <= tree.k:
            raise ValueError(f"{name}: invalid number of non-leaves")
        leaves += tree.k - s
        for v, value in edge.items():
            if interval_sign(value) != 1:
                raise ValueError(f"nonpositive value at ({v}, {name})")
            incident[v].append(value)
        result[f"edge {name}"] = cancel(t ** (s - 2) * prod(edge.values()) - 1)

    # After adding the fresh leaves, connectivity and |V| = 1 + (k-1)|E|
    # say precisely that the incidence graph is a tree.
    reached = {next(iter(incident))}
    while True:
        before = len(reached)
        for edge in tree.edges.values():
            if reached.intersection(edge):
                reached.update(edge)
        if len(reached) == before:
            break
    if len(reached) != len(incident):
        raise ValueError("disconnected incidence graph")
    if leaves + len(incident) != 1 + (tree.k - 1) * len(tree.edges):
        raise ValueError("cycle in incidence graph")

    for v, values in incident.items():
        d = len(values)
        if d < 2:
            raise ValueError(f"declared non-leaf {v} has degree one")
        result[f"vertex {v}"] = cancel(2 * (d - 1) - (d - 2) / t - sum(values))
    return result


def strict_differences(residuals: dict[str, Expr]) -> dict[str, Expr]:
    """Require all differences to be nonpositive and at least one negative."""
    strict = {}
    for name, value in residuals.items():
        sign = interval_sign(value)
        if sign > 0:
            raise ValueError(f"positive difference at {name}: {value}")
        if sign < 0:
            strict[name] = factor(value)
    if not strict:
        raise ValueError("no strict inequality")
    return strict
