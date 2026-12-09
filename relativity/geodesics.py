from __future__ import annotations

from typing import Tuple
import numpy as np
from scipy.integrate import solve_ivp


def kerr_metric(r: float, theta: float, M: float = 1.0, a: float = 0.0) -> np.ndarray:
    """Boyer-Lindquist covariant metric g_{mu nu} in (-,+,+,+), G=c=1."""
    s = np.sin(theta)
    c = np.cos(theta)
    s2 = s * s
    sigma = r * r + a * a * c * c
    delta = r * r - 2.0 * M * r + a * a
    g = np.zeros((4, 4), dtype=np.float64)
    g[0, 0] = -(1.0 - (2.0 * M * r) / sigma)
    g[0, 3] = g[3, 0] = -(2.0 * M * a * r * s2) / sigma
    g[1, 1] = sigma / delta
    g[2, 2] = sigma
    g[3, 3] = (r * r + a * a + (2.0 * M * a * a * r * s2) / sigma) * s2
    return g


def integrate_schwarzschild_orbit(
    r0: float,
    M: float = 1.0,
    tau_end: float = 200.0,
    n_points: int = 1000,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Long-time equatorial Schwarzschild circular timelike geodesic via DOP853."""
    ut0 = 1.0 / np.sqrt(1.0 - 3.0 * M / r0)
    uphi0 = np.sqrt(M / (r0 ** 3)) * ut0
    E0 = (1.0 - 2.0 * M / r0) * ut0
    L0 = (r0 ** 2) * uphi0

    def rhs(_tau: float, y: np.ndarray) -> np.ndarray:
        r, phi, ur, uphi = y
        f = 1.0 - 2.0 * M / r
        ut = E0 / f
        dr = ur
        dphi = uphi
        dur = -(M / (r ** 2)) * f * (ut ** 2) + (M / (r ** 2 * f)) * (ur ** 2) + r * f * (uphi ** 2)
        duphi = -2.0 * (ur / r) * uphi
        return np.array([dr, dphi, dur, duphi], dtype=np.float64)

    y0 = np.array([r0, 0.0, 0.0, uphi0], dtype=np.float64)
    tau_eval = np.linspace(0.0, tau_end, n_points)
    sol = solve_ivp(rhs, (0.0, tau_end), y0, method="DOP853", t_eval=tau_eval, rtol=1e-11, atol=1e-13)
    if not sol.success:
        raise RuntimeError(sol.message)
    L_hist = (sol.y[0] ** 2) * sol.y[3]
    return sol.t, sol.y, np.abs(L_hist - L0) / L0
