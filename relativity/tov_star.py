from __future__ import annotations

from typing import Tuple
import numpy as np
from scipy.integrate import solve_ivp


def integrate_tov_polytrope(
    rho_c: float,
    K: float = 100.0,
    gamma: float = 2.0,
    r_max: float = 20.0,
) -> Tuple[float, float]:
    """Integrate Tolman-Oppenheimer-Volkoff (TOV) equations in G=c=1 units.

    Returns (R_star, M_star) for a polytropic EoS P = K * rho^gamma.
    """
    p_c = K * (rho_c ** gamma)
    p_stop = 1e-12 * p_c

    def eos_eps(p: float) -> float:
        if p <= 0.0:
            return 0.0
        rho = (p / K) ** (1.0 / gamma)
        return rho + p / (gamma - 1.0)

    def rhs(r: float, y: np.ndarray) -> np.ndarray:
        m, p = y
        if p <= 0.0:
            return np.array([0.0, 0.0])
        eps = eos_eps(p)
        dm = 4.0 * np.pi * (r ** 2) * eps
        denom = r * (r - 2.0 * m)
        if denom <= 1e-14:
            return np.array([dm, 0.0])
        dp = -((eps + p) * (m + 4.0 * np.pi * (r ** 3) * p)) / denom
        return np.array([dm, dp])

    def surface_event(_r: float, y: np.ndarray) -> float:
        return y[1] - p_stop

    surface_event.terminal = True
    surface_event.direction = -1

    r0 = 1e-5
    eps_c = eos_eps(p_c)
    m0 = (4.0 / 3.0) * np.pi * (r0 ** 3) * eps_c
    sol = solve_ivp(rhs, (r0, r_max), np.array([m0, p_c]), events=surface_event, rtol=1e-9, atol=1e-12)
    if sol.t_events[0].size > 0:
        return float(sol.t_events[0][0]), float(sol.y_events[0][0][0])
    return float(sol.t[-1]), float(sol.y[0, -1])
