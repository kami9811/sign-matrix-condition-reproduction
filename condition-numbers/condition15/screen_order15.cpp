#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int n = 15;
template<class T> using Vector = std::array<T,n>;
template<class T> using Matrix = Vector<Vector<T>>;
using I = __int128;

Matrix<int> gram(const std::string& graph) {
    if (graph.size() != 19 || graph[0] != 'N')
        throw std::runtime_error("expected order-15 graph6");
    Matrix<int> g{};
    int k = 0;
    for (int j = 0; j < n; ++j) {
        g[j][j] = 15;
        for (int i = 0; i < j; ++i, ++k) {
            const int edge = ((graph[1 + k / 6] - 63) >> (5 - k % 6)) & 1;
            g[i][j] = g[j][i] = -1 + 4 * edge;
        }
    }
    return g;
}

struct Extremes {
    Vector<int> low, high;
};

// Floating-point Jacobi iteration proposes vectors. All rejection tests
// recompute both Rayleigh quotients in integer arithmetic.
Extremes propose(const Matrix<int>& g, int order) {
    Matrix<double> a{}, q{};
    for (int i = 0; i < order; ++i) {
        q[i][i] = 1;
        for (int j = 0; j < order; ++j) a[i][j] = g[i][j];
    }
    for (int sweep = 0; sweep < 12; ++sweep) {
        bool changed = false;
        for (int i = 0; i < order; ++i)
            for (int j = i+1; j < order; ++j) {
                if (std::abs(a[i][j]) < 1e-11) continue;
                changed = true;
                const double tau = (a[j][j] - a[i][i]) / (2 * a[i][j]);
                const double t = std::copysign(1.0,tau) /
                                (std::abs(tau) + std::hypot(1.0,tau));
                const double c = 1 / std::sqrt(1 + t*t), s = c*t;
                a[i][i] -= t*a[i][j];
                a[j][j] += t*a[i][j];
                a[i][j] = a[j][i] = 0;
                for (int k = 0; k < order; ++k) {
                    if (k != i && k != j) {
                        const double x = a[k][i], y = a[k][j];
                        a[k][i] = a[i][k] = c*x-s*y;
                        a[k][j] = a[j][k] = s*x+c*y;
                    }
                    const double x = q[k][i], y = q[k][j];
                    q[k][i] = c*x-s*y;
                    q[k][j] = s*x+c*y;
                }
            }
        if (!changed) break;
    }
    int lo = 0, hi = 0;
    for (int i = 1; i < order; ++i) {
        if (a[i][i] < a[lo][lo]) lo = i;
        if (a[i][i] > a[hi][hi]) hi = i;
    }
    Extremes out{};
    for (int i = 0; i < order; ++i) {
        out.low[i] = std::lround(1000000*q[i][lo]);
        out.high[i] = std::lround(1000000*q[i][hi]);
    }
    return out;
}

struct Quotient {
    I numerator, denominator;
};

Quotient rayleigh(const Matrix<int>& g, const Vector<int>& v, int order) {
    Quotient r{};
    for (int i = 0; i < order; ++i) {
        r.denominator += I(v[i])*v[i];
        for (int j = 0; j < order; ++j) r.numerator += I(v[i])*g[i][j]*v[j];
    }
    if (r.denominator == 0) throw std::runtime_error("zero witness vector");
    return r;
}

bool strict_rejection(const Matrix<int>& g) {
    const auto extremes = propose(g, n);
    const auto lo = rayleigh(g, extremes.low, n);
    const auto hi = rayleigh(g, extremes.high, n);
    return 3 * hi.numerator * lo.denominator > 7 * lo.numerator * hi.denominator;
}

I positive_determinant(const Matrix<int>& g) {
    // The absolute row norm is <19. Bordered minors have magnitude at most
    // 19^15 by Hadamard, and products of two minors used here are <2^120.
    Matrix<I> a{};
    for (int i = 0; i < n; ++i)
        for (int j = i; j < n; ++j)
            a[i][j] = g[i][j];

    I previous = 1;
    for (int i = 0; i < n; ++i) {
        const I pivot = a[i][i];
        if (pivot <= 0) return 0;
        for (int j = i + 1; j < n; ++j)
            for (int k = j; k < n; ++k) {
                const I next = pivot * a[j][k] - a[i][j] * a[i][k];
                if (next % previous != 0) throw std::runtime_error("non-exact Bareiss division");
                a[j][k] = next / previous;
            }
        previous = pivot;
    }
    return previous;
}

int main() {
    int graphs = 0, positive = 0, square = 0, rejected = 0, retained = 0;
    const I normalizer = I(1) << (2 * (n - 1));
    for (std::string label; std::cin >> label;) {
        ++graphs;
        const auto g = gram(label);
        const I determinant = positive_determinant(g);
        if (!determinant) continue;
        ++positive;
        if (determinant % normalizer != 0) continue;
        const auto norm_square = static_cast<long long>(determinant / normalizer);
        auto norm_det = static_cast<long long>(std::sqrt(static_cast<double>(norm_square)));
        while ((norm_det + 1) * (norm_det + 1) <= norm_square) ++norm_det;
        while (norm_det * norm_det > norm_square) --norm_det;
        if (norm_det * norm_det != norm_square) continue;
        ++square;
        if (strict_rejection(g)) {
            ++rejected;
            continue;
        }
        ++retained;
        std::cout << label << " " << norm_det << '\n';
    }
    std::cerr << "graphs=" << graphs << " positive=" << positive << " square=" << square
              << " ratio-rejected=" << rejected << " retained=" << retained << '\n';
}
