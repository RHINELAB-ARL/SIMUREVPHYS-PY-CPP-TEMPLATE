#include <cassert>
#include <cmath>
#include <iostream>

#include "relativity/adm_bssn.hpp"
#include "relativity/metric_geodesics.hpp"
#include "relativity/minkowski.hpp"

int main() {
    // 1. Lorentz boost invariance of Minkowski interval
    const relativity::Vec4 p{5.0, 3.0, 0.0, 0.0};  // p^2 = -25 + 9 = -16 (m=4)
    const auto p_boosted = relativity::lorentz_boost(p, 0.6, -0.3, 0.2);
    assert(std::abs(p_boosted.norm2() - p.norm2()) < 1e-12);
    const auto p_back = relativity::lorentz_boost(p_boosted, -0.6, 0.3, -0.2);
    assert(std::abs(p_back.t - p.t) < 1e-12 && std::abs(p_back.x - p.x) < 1e-12);

    // 2. Long-time Schwarzschild circular timelike orbit at r = 10M
    const relativity::KerrMetric schw{1.0, 0.0};
    const double r0 = 10.0;
    const double M = 1.0;
    const double ut0 = 1.0 / std::sqrt(1.0 - 3.0 * M / r0);
    const double uphi0 = std::sqrt(M / (r0 * r0 * r0)) * ut0;
    relativity::State8 st{0.0, r0, M_PI / 2.0, 0.0, ut0, 0.0, 0.0, uphi0};

    assert(std::abs(relativity::four_velocity_norm(schw, st) - (-1.0)) < 1e-12);
    for (int step = 0; step < 5000; ++step) {
        st = relativity::rk4_geodesic_step(schw, st, 0.05);
    }
    assert(std::abs(st[1] - r0) < 1e-6);
    assert(std::abs(relativity::four_velocity_norm(schw, st) - (-1.0)) < 1e-8);

    // 3. ADM flat-slice Hamiltonian constraint check
    relativity::ADMPoint flat{};
    assert(std::abs(relativity::adm_flat_hamiltonian_constraint(flat)) < 1e-15);

    std::cout << "All C++20 relativistic physics tests passed! (r_final=" << st[1] << ")\n";
    return 0;
}
