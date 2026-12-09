from __future__ import annotations

import sys
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from relativity.geodesics import integrate_schwarzschild_orbit, kerr_metric
from relativity.tov_star import integrate_tov_polytrope


def test_long_time_schwarzschild_orbit_and_killing_invariant():
    tau, y, L_rel_drift = integrate_schwarzschild_orbit(r0=10.0, M=1.0, tau_end=300.0, n_points=1000)
    assert tau[-1] == 300.0
    assert np.max(np.abs(y[0] - 10.0)) < 1e-8
    assert np.max(L_rel_drift) < 1e-9


def test_kerr_frame_dragging_angular_velocity():
    # ZAMO frame-dragging omega = -g_{t phi} / g_{phi phi} > 0 for a > 0
    g = kerr_metric(r=4.0, theta=np.pi / 2.0, M=1.0, a=0.9)
    omega = -g[0, 3] / g[3, 3]
    assert omega > 0.0


def test_tov_polytrope_neutron_star_buchdahl_bound():
    # Physical relativistic star must satisfy compactness 2M/R < 8/9 (Buchdahl theorem)
    R_star, M_star = integrate_tov_polytrope(rho_c=1.28e-3, K=100.0, gamma=2.0)
    assert R_star > 0.0 and M_star > 0.0
    assert (2.0 * M_star / R_star) < (8.0 / 9.0)
