#pragma once

#include <array>
#include <cstddef>
#include <vector>

namespace relativity {

/// 3+1 ADM spacetime decomposition variables at a grid point:
/// lapse alpha, shift beta^i, spatial 3-metric gamma_{ij}, extrinsic curvature K_{ij}.
struct ADMPoint {
    double alpha{1.0};
    std::array<double, 3> beta{0.0, 0.0, 0.0};
    std::array<double, 6> gamma{1.0, 0.0, 0.0, 1.0, 0.0, 1.0};  // xx, xy, xz, yy, yz, zz
    std::array<double, 6> K{0.0, 0.0, 0.0, 0.0, 0.0, 0.0};      // xx, xy, xz, yy, yz, zz
};

/// Vacuum ADM Hamiltonian constraint residual H = R^(3) + K^2 - K_{ij} K^{ij}
/// for a flat spatial slice (R^(3) = 0) with diagonal metric.
[[nodiscard]] inline double adm_flat_hamiltonian_constraint(const ADMPoint& pt) noexcept {
    const double gxx = pt.gamma[0], gyy = pt.gamma[3], gzz = pt.gamma[5];
    const double trace_K = pt.K[0] / gxx + pt.K[3] / gyy + pt.K[5] / gzz;
    const double KijKij =
        (pt.K[0] * pt.K[0]) / (gxx * gxx) +
        (pt.K[3] * pt.K[3]) / (gyy * gyy) +
        (pt.K[5] * pt.K[5]) / (gzz * gzz) +
        2.0 * (pt.K[1] * pt.K[1]) / (gxx * gyy) +
        2.0 * (pt.K[2] * pt.K[2]) / (gxx * gzz) +
        2.0 * (pt.K[4] * pt.K[4]) / (gyy * gzz);
    return trace_K * trace_K - KijKij;
}

}  // namespace relativity
