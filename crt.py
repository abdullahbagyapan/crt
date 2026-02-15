from sympy import mod_inverse
from math import prod, gcd
from itertools import combinations


def crt(a, m):
    """
    Solve x ≡ a_i (mod m_i) for pairwise coprime moduli.

    Returns (x, M) where:
        x is the unique solution modulo M = product(m_i)
    """

    if len(a) != len(m):
        raise ValueError("a and m must have the same length")

    if any(mi <= 1 for mi in m):
        raise ValueError("Each modulus must be > 1")

    # pairwise coprime check
    for mi, mj in combinations(m, 2):
        if gcd(mi, mj) != 1:
            raise ValueError("Moduli are not pairwise coprime")

    # reduce residues
    a = [ai % mi for ai, mi in zip(a, m)]

    # ---------- CRT construction ----------
    M = prod(m)
    x = 0

    for ai, mi in zip(a, m):
        Mi = M // mi
        inv = mod_inverse(Mi, mi)
        x += ai * Mi * inv

    return x % M, M
