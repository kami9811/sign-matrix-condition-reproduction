#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

constexpr int n = 9;
template<class T> using Vector = std::array<T,n>;
template<class T> using Matrix = Vector<Vector<T>>;
using I = __int128;

Matrix<int> gram(const std::string& graph) {
    if (graph.size() != 7 || graph[0] != 'H')
        throw std::runtime_error("expected order-nine graph6");
    Matrix<int> g{};
    int k = 0;
    for (int j = 0; j < n; ++j) {
        g[j][j] = 9;
        for (int i = 0; i < j; ++i, ++k) {
            const int edge = ((graph[1 + k / 6] - 63) >> (5 - k % 6)) & 1;
            g[i][j] = g[j][i] = 1 - 4 * edge;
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
        out.low[i] = std::lround(1000*q[i][lo]);
        out.high[i] = std::lround(1000*q[i][hi]);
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

int rejection(const Matrix<int>& g, const Extremes& e, int order) {
    const auto lo = rayleigh(g,e.low,order);
    if (lo.numerator <= 0) return 1;
    const auto hi = rayleigh(g,e.high,order);
    const I right = lo.numerator * hi.denominator;
    const I left = 8 * hi.numerator * lo.denominator - 21 * right;
    // The right side is positive. Both sides fit comfortably in int128:
    // each denominator is <= 9e6 and |numerator| <= 243e6.
    return left > 0 && left*left > 41*right*right ? 2 : 0;
}

long long determinant(const Matrix<int>& g) {
    Matrix<I> a{};
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) a[i][j] = g[i][j];
    int sign = 1;
    I previous = 1;
    for (int k = 0; k < n-1; ++k) {
        if (a[k][k] == 0) {
            int p = k+1;
            while (p < n && a[p][k] == 0) ++p;
            if (p == n) return 0;
            std::swap(a[k], a[p]);
            sign = -sign;
        }
        const I pivot = a[k][k];
        for (int i = k+1; i < n; ++i)
            for (int j = k+1; j < n; ++j) {
                const I next = pivot*a[i][j] - a[i][k]*a[k][j];
                if (next % previous != 0)
                    throw std::runtime_error("non-exact Bareiss division");
                a[i][j] = next / previous;
            }
        previous = pivot;
    }
    return sign * static_cast<long long>(a[n-1][n-1]);
}

int distance(int a, int b) { return __builtin_popcount(a ^ b); }

bool extend(const Matrix<int>& g, Vector<int>& rows,
            const Vector<std::vector<int>>& choices, int assigned) {
    if (assigned == n) return true;
    int next = -1;
    for (int i = 0; i < n; ++i) {
        if (rows[i] >= 0) continue;
        if (choices[i].empty()) return false;
        if (next < 0 || choices[i].size() < choices[next].size()) next = i;
    }
    for (const int mask : choices[next]) {
        rows[next] = mask;
        auto filtered = choices;
        for (int i = 0; i < n; ++i) {
            if (rows[i] >= 0) continue;
            auto& candidates = filtered[i];
            const int required = (9-g[i][next])/2;
            candidates.erase(std::remove_if(candidates.begin(), candidates.end(),
                [&](int x) { return distance(x,mask) != required; }), candidates.end());
        }
        if (extend(g, rows, filtered, assigned+1)) return true;
        rows[next] = -1;
    }
    return false;
}

Vector<int> factor(const Matrix<int>& g) {
    Vector<int> rows;
    rows.fill(-1);
    rows[0] = 0;
    rows[1] = (1 << ((9-g[0][1])/2)) - 1;
    Vector<std::vector<int>> choices;
    for (int i = 2; i < n; ++i)
        for (int x = 0; x < (1 << n); ++x)
            if (distance(x, rows[0]) == (9-g[i][0])/2 &&
                distance(x, rows[1]) == (9-g[i][1])/2)
                choices[i].push_back(x);
    if (!extend(g,rows,choices,2)) rows.fill(-1);
    return rows;
}

struct Layer {
    int tested = 0, nonpositive = 0, ratio = 0, retained = 0;
};

void augment(Matrix<int>& g, int order, std::array<Layer,n+1>& stats,
             int& empty, int& matching) {
    if (order == n) {
        int edges = 0;
        bool maximum_degree_one = true;
        for (int i = 0; i < n; ++i) {
            int degree = 0;
            for (int j = 0; j < n; ++j) degree += g[i][j] == -3;
            edges += degree;
            if (degree > 1) maximum_degree_one = false;
        }
        if (edges == 0) ++empty;
        else if (edges == 8 && maximum_degree_one) ++matching;
        else throw std::runtime_error("unexpected terminal graph");
        return;
    }
    auto& layer = stats[order + 1];
    g[order][order] = 9;
    for (int mask = 0; mask < (1 << order); ++mask) {
        for (int i = 0; i < order; ++i)
            g[i][order] = g[order][i] = (mask & (1 << i)) ? -3 : 1;
        ++layer.tested;
        const int certificate = rejection(g,propose(g,order+1),order+1);
        if (certificate == 1) { ++layer.nonpositive; continue; }
        if (certificate == 2) { ++layer.ratio; continue; }
        ++layer.retained;
        augment(g,order+1,stats,empty,matching);
    }
}

int labelled() {
    Matrix<int> g{};
    std::array<Layer,n+1> stats{};
    int empty = 0, matching = 0;
    augment(g,0,stats,empty,matching);
    std::cout << "order tested nonpositive ratio retained\n";
    for (int order = 1; order <= n; ++order) {
        const auto& l = stats[order];
        std::cout << order << ' ' << l.tested << ' ' << l.nonpositive << ' '
                  << l.ratio << ' ' << l.retained << '\n';
    }
    std::cout << "empty " << empty << ", four-edge matching " << matching << '\n';
    return (empty == 1 && matching == 945) ? 0 : 1;
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--labelled") return labelled();
    if (argc != 1) throw std::runtime_error("expected no arguments or --labelled");

    std::string graph;
    int total = 0, nonpositive = 0, ratio = 0, singular = 0, pending = 0, factored = 0;
    while (std::cin >> graph) {
        ++total;
        const auto g = gram(graph);
        const int certificate = rejection(g,propose(g,n),n);
        if (certificate == 1) { ++nonpositive; continue; }
        if (certificate == 2) { ++ratio; continue; }
        const long long d = determinant(g);
        if (d == 0) { ++singular; continue; }
        ++pending;
        std::cout << graph << ' ' << d;
        const auto rows = factor(g);
        if (rows[0] >= 0) {
            ++factored;
            for (int i = 0; i < n; ++i) {
                std::cout << ' ' << rows[i];
                for (int j = 0; j < n; ++j)
                    if (9 - 2*distance(rows[i], rows[j]) != g[i][j])
                        throw std::runtime_error("factor has the wrong Gram");
            }
        }
        std::cout << '\n';
    }
    std::cerr << "total " << total << ", nonpositive witness " << nonpositive
              << ", ratio witness " << ratio << ", singular " << singular
              << ", pending " << pending << ", factored " << factored << '\n';
    if (total != 274668) return 1;
}
