"""Complete real elliptic integrals in the modulus convention. See docs/elliptic.md."""

from math import inf, pi, sqrt
from sys import float_info


def _complement(k):
    if type(k) not in (int, float) or not -1 <= k <= 1:
        raise ValueError("Expected a modulus in [-1, 1]")
    return sqrt((1 - k) * (1 + k))


def _complete(k_prime, second_kind=False):
    # Arithmetic–geometric mean and the E/K correction, DLMF §19.8(i).
    if k_prime == 0:
        return 1.0 if second_kind else inf
    a, b, weight = 1.0, k_prime, 1.0
    ratio = (1 + b * b) / 2 if second_kind else 1.0
    while abs(a - b) > float_info.epsilon * a:
        if second_kind:
            ratio -= weight * ((a - b) / 2)**2
        a, b = (a + b) / 2, sqrt(a * b)
        weight *= 2
    return pi * ratio / (a + b)


def elliptic_k(k):
    """First kind, K(k), for |k| ≤ 1. Returns +∞ at either endpoint."""
    return _complete(_complement(k))


def elliptic_e(k):
    """Second kind, E(k), for |k| ≤ 1. Returns 1 at either endpoint."""
    return _complete(_complement(k), second_kind=True)


def elliptic_k_from_complement(k_prime):
    """K(k) from k′ = √(1 − k²) in [0, 1], even when k would round to one."""
    if type(k_prime) not in (int, float) or not 0 <= k_prime <= 1:
        raise ValueError("Expected a complementary modulus in [0, 1]")
    return _complete(k_prime)
