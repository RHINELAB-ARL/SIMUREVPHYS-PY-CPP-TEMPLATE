#pragma once

#include <array>
#include <cmath>
#include <cstddef>

namespace relativity {

using Mat4 = std::array<std::array<double, 4>, 4>;
using State8 = std::array<double, 8>;  // [t, r, theta, phi, ut, ur, utheta, uphi]

/// Kerr metric in Boyer-Lindquist coordinates (G = c = 1), signature (-, +, +, +).
/// Reduces to Schwarzschild when spin a = 0.
struct KerrMetric {
    double M{1.0};
    double a{0.0};

    [[nodiscard]] Mat4 covariant(const std::array<double, 4>& x) const noexcept {
        const double r = x[1];
        const double th = x[2];
        const double s = std::sin(th);
        const double c = std::cos(th);
        const double s2 = s * s;
        const double sigma = r * r + a * a * c * c;
        const double delta = r * r - 2.0 * M * r + a * a;

        Mat4 g{};
        g[0][0] = -(1.0 - (2.0 * M * r) / sigma);
        g[0][3] = g[3][0] = -(2.0 * M * a * r * s2) / sigma;
        g[1][1] = sigma / delta;
        g[2][2] = sigma;
        g[3][3] = (r * r + a * a + (2.0 * M * a * a * r * s2) / sigma) * s2;
        return g;
    }
};

/// Invert a symmetric 4x4 metric via Gauss-Jordan elimination.
inline Mat4 invert_4x4(Mat4 m) noexcept {
    Mat4 inv{};
    for (int i = 0; i < 4; ++i) inv[i][i] = 1.0;

    for (int col = 0; col < 4; ++col) {
        int piv = col;
        for (int row = col + 1; row < 4; ++row) {
            if (std::abs(m[row][col]) > std::abs(m[piv][col])) piv = row;
        }
        std::swap(m[col], m[piv]);
        std::swap(inv[col], inv[piv]);

        const double div = m[col][col];
        for (int j = 0; j < 4; ++j) {
            m[col][j] /= div;
            inv[col][j] /= div;
        }
        for (int row = 0; row < 4; ++row) {
            if (row == col) continue;
            const double factor = m[row][col];
            for (int j = 0; j < 4; ++j) {
                m[row][j] -= factor * m[col][j];
                inv[row][j] -= factor * inv[col][j];
            }
        }
    }
    return inv;
}

/// Compute 4-velocity norm g_{mu nu} u^mu u^nu (-1 timelike, 0 null).
template <typename Metric>
double four_velocity_norm(const Metric& metric, const State8& st) noexcept {
    const std::array<double, 4> x{st[0], st[1], st[2], st[3]};
    const auto g = metric.covariant(x);
    double sum = 0.0;
    for (int mu = 0; mu < 4; ++mu) {
        for (int nu = 0; nu < 4; ++nu) {
            sum += g[mu][nu] * st[4 + mu] * st[4 + nu];
        }
    }
    return sum;
}

/// Geodesic RHS: dx^mu/dlambda = u^mu, du^lambda/dlambda = -Gamma^lambda_{mu nu} u^mu u^nu.
template <typename Metric>
State8 geodesic_rhs(const Metric& metric, const State8& st, double eps = 1e-6) noexcept {
    const std::array<double, 4> x{st[0], st[1], st[2], st[3]};
    const auto g_inv = invert_4x4(metric.covariant(x));

    // Partial derivatives dg[sigma][mu][nu] = d(g_{mu nu}) / dx^sigma
    double dg[4][4][4]{};
    for (int sig = 0; sig < 4; ++sig) {
        auto xp = x;
        auto xm = x;
        xp[sig] += eps;
        xm[sig] -= eps;
        const auto gp = metric.covariant(xp);
        const auto gm = metric.covariant(xm);
        for (int mu = 0; mu < 4; ++mu) {
            for (int nu = 0; nu < 4; ++nu) {
                dg[sig][mu][nu] = (gp[mu][nu] - gm[mu][nu]) / (2.0 * eps);
            }
        }
    }

    State8 rhs{};
    for (int mu = 0; mu < 4; ++mu) rhs[mu] = st[4 + mu];

    for (int lam = 0; lam < 4; ++lam) {
        double acc = 0.0;
        for (int mu = 0; mu < 4; ++mu) {
            for (int nu = 0; nu < 4; ++nu) {
                double gamma = 0.0;
                for (int sig = 0; sig < 4; ++sig) {
                    gamma += 0.5 * g_inv[lam][sig] * (dg[mu][nu][sig] + dg[nu][mu][sig] - dg[sig][mu][nu]);
                }
                acc -= gamma * st[4 + mu] * st[4 + nu];
            }
        }
        rhs[4 + lam] = acc;
    }
    return rhs;
}

/// 4th-order Runge-Kutta geodesic step.
template <typename Metric>
State8 rk4_geodesic_step(const Metric& metric, const State8& st, double dlam) noexcept {
    auto add = [](const State8& a, const State8& b, double s) {
        State8 out{};
        for (std::size_t i = 0; i < 8; ++i) out[i] = a[i] + s * b[i];
        return out;
    };
    const auto k1 = geodesic_rhs(metric, st);
    const auto k2 = geodesic_rhs(metric, add(st, k1, 0.5 * dlam));
    const auto k3 = geodesic_rhs(metric, add(st, k2, 0.5 * dlam));
    const auto k4 = geodesic_rhs(metric, add(st, k3, dlam));

    State8 next{};
    for (std::size_t i = 0; i < 8; ++i) {
        next[i] = st[i] + (dlam / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
    }
    return next;
}

}  // namespace relativity
