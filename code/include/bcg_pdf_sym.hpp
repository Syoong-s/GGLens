#pragma once

#include <mpi.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace bcg {
struct PdfResult { double value = 0, fit_sigma = 0, chi2 = 0; };

// ==========================================
// Function: f77_bin
// Method: First upper edge >= |x| wins, including nonmonotonic refinements.
// ==========================================
inline int f77_bin(double value, const std::vector<double> &edges) {
    for (int k = 0; k < static_cast<int>(edges.size()); ++k)
        if (value <= edges[k]) return k;
    return static_cast<int>(edges.size());
}

struct PdfSearchInterval {
    double lo = 0, hi = 0;
    bool valid = false;
};

// ==========================================
// Function: pdf_search_interval
// Method: Scale the seed width around sum(G)/sum(D) and reject invalid intervals.
// ==========================================
inline PdfSearchInterval pdf_search_interval(long double mean, long double residual_squares,
                                             long double response_squares, double search_scale) {
    if (!(std::isfinite(search_scale) && search_scale > 0.0)) return {};
    if (!(std::isfinite(mean) && std::isfinite(residual_squares) &&
          std::isfinite(response_squares) && residual_squares > 0 && response_squares > 0)) return {};
    const long double width = std::sqrt(residual_squares / response_squares);
    if (!(width > 0 && std::isfinite(width))) return {};
    const long double half_width = search_scale * width;
    if (!std::isfinite(half_width)) return {};
    const double lo = static_cast<double>(mean - half_width);
    const double hi = static_cast<double>(mean + half_width);
    if (!(std::isfinite(lo) && std::isfinite(hi) && hi > lo && std::isfinite(hi - lo))) return {};
    return {lo, hi, true};
}

// Coefficients remain in u=(trial-center)/scale coordinates. Mapping the vertex
// and its curvature error directly avoids cancellation in global coefficients.
struct QuadraticFit {
    std::array<double, 3> coefficients{};
    double center = 0, scale = 0;
    double operator[](std::size_t i) const { return coefficients[i]; }
    double vertex() const {
        return std::fma(-coefficients[1] / (2 * coefficients[0]), scale, center);
    }
    double sigma() const { return scale / std::sqrt(2 * coefficients[0]); }
};

// ==========================================
// Function: solve_quadratic
// Method: Local-coordinate least-squares fit through a 3x3 normal system.
// ==========================================
inline QuadraticFit solve_quadratic(const std::vector<double> &c,
                                    const std::vector<double> &y) {
    if (c.size() < 3 || c.size() != y.size()) return {};
    const double center = c[c.size()/2];
    const double scale = c.back() - c.front();
    if (!(std::isfinite(center) && std::isfinite(scale) && scale > 0)) return {};
    long double s[5] = {}, t[3] = {};
    for (std::size_t i = 0; i < c.size(); ++i) {
        if (!(std::isfinite(c[i]) && std::isfinite(y[i]))) return {};
        const long double u = (static_cast<long double>(c[i]) - center) / scale;
        const long double u2 = u*u;
        s[0] += 1; s[1] += u; s[2] += u2; s[3] += u2*u; s[4] += u2*u2;
        t[0] += y[i]; t[1] += u*y[i]; t[2] += u2*y[i];
    }
    long double a[3][4] = {{s[4], s[3], s[2], t[2]},
                           {s[3], s[2], s[1], t[1]},
                           {s[2], s[1], s[0], t[0]}};
    for (int col = 0; col < 3; ++col) {
        int pivot = col;
        for (int row = col+1; row < 3; ++row)
            if (std::abs(a[row][col]) > std::abs(a[pivot][col])) pivot = row;
        if (std::abs(a[pivot][col]) < 1e-20) return {};
        for (int j = col; j < 4; ++j) std::swap(a[col][j], a[pivot][j]);
        const long double div = a[col][col];
        for (int j = col; j < 4; ++j) a[col][j] /= div;
        for (int row = 0; row < 3; ++row) if (row != col) {
            const long double f = a[row][col];
            for (int j = col; j < 4; ++j) a[row][j] -= f * a[col][j];
        }
    }
    return {{static_cast<double>(a[0][3]), static_cast<double>(a[1][3]),
             static_cast<double>(a[2][3])}, center, scale};
}

} // namespace bcg
