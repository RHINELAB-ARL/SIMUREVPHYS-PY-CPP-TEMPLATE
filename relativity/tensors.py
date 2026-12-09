from __future__ import annotations

from typing import Sequence


def compute_christoffel_and_ricci(metric, coords: Sequence):
    """Symbolic Christoffel symbols Gamma^lam_{mu nu} and Ricci tensor R_{mu nu} via SymPy."""
    import sympy as sp

    n = len(coords)
    g = sp.Matrix(metric)
    g_inv = g.inv()

    gamma = [[[sp.Integer(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for lam in range(n):
        for mu in range(n):
            for nu in range(n):
                s = sum(
                    g_inv[lam, sig]
                    * (sp.diff(g[nu, sig], coords[mu]) + sp.diff(g[mu, sig], coords[nu]) - sp.diff(g[mu, nu], coords[sig]))
                    for sig in range(n)
                )
                gamma[lam][mu][nu] = sp.simplify(sp.Rational(1, 2) * s)

    ricci = sp.zeros(n, n)
    for mu in range(n):
        for nu in range(n):
            val = sum(
                sp.diff(gamma[lam][mu][nu], coords[lam]) - sp.diff(gamma[lam][mu][lam], coords[nu])
                for lam in range(n)
            )
            for lam in range(n):
                for sig in range(n):
                    val += gamma[lam][lam][sig] * gamma[sig][mu][nu] - gamma[lam][nu][sig] * gamma[sig][mu][lam]
            ricci[mu, nu] = sp.simplify(val)

    return gamma, ricci
