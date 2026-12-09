#pragma once

#include <array>
#include <cmath>
#include <stdexcept>

namespace relativity {

/// 4-vector in Minkowski spacetime with mostly-plus signature (-, +, +, +), c = 1.
struct Vec4 {
    double t{0.0}, x{0.0}, y{0.0}, z{0.0};

    constexpr Vec4() = default;
    constexpr Vec4(double t_, double x_, double y_, double z_)
        : t(t_), x(x_), y(y_), z(z_) {}

    [[nodiscard]] constexpr double minkowski_dot(const Vec4& o) const noexcept {
        return -t * o.t + x * o.x + y * o.y + z * o.z;
    }

    [[nodiscard]] constexpr double norm2() const noexcept {
        return minkowski_dot(*this);
    }
};

/// Apply exact 3D Lorentz boost with velocity beta = (bx, by, bz), |beta| < 1.
inline Vec4 lorentz_boost(const Vec4& v, double bx, double by, double bz) {
    const double b2 = bx * bx + by * by + bz * bz;
    if (b2 >= 1.0) throw std::invalid_argument("Lorentz boost requires |beta| < 1.");
    if (b2 == 0.0) return v;

    const double gamma = 1.0 / std::sqrt(1.0 - b2);
    const double b_dot_x = bx * v.x + by * v.y + bz * v.z;
    const double factor = (gamma - 1.0) * b_dot_x / b2 - gamma * v.t;

    return {
        gamma * (v.t - b_dot_x),
        v.x + factor * bx,
        v.y + factor * by,
        v.z + factor * bz
    };
}

}  // namespace relativity
