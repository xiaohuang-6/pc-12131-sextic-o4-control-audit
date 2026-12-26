// Portable ISO C++17 repaired solver for PC-12131
// Dimensionless finite-volume sextic O(4) radial control model:
//   U(z) = (a/2) z^2 - (c/3) z^3 + (b/4) z^4 + (1/6) z^6
//   phi(z) = -V * (U(z) - h * z)
//
// Modes:
//   --mode=audit   (default) Spectral composite Gauss-Legendre split at z=0
//                  (and stationary points), shifted log-weight including
//                  3*log|z|, centered central moments (mu2, mu3, mu4),
//                  cancellation-free fourth cumulant k4 = mu4 - 3*mu2^2,
//                  skewness B3, centered kurtosis B4, uncentered Binder U4.
//   --mode=legacy  Bit-faithful algorithm replay of archived 2048-bin midpoint
//                  rule on [-2.5, 2.5] with legacy uncentered k4 formula.
//   --mode=o4      Exact zero-mode 4-component O(4) vector integral on [0, L]
//                  with angular average 2*I_1(V*h*r)/(V*h*r).
//
// Build: g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror solve_fixed.cpp -o solve_fixed

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;

struct GLRule {
    std::vector<double> x;
    std::vector<double> w;
};

// Compute n-point Gauss-Legendre rule on [-1, 1] using Newton iteration.
GLRule make_gl(int n) {
    GLRule rule;
    rule.x.resize(static_cast<std::size_t>(n));
    rule.w.resize(static_cast<std::size_t>(n));
    const int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(kPi * (static_cast<double>(i) + 0.75) / (static_cast<double>(n) + 0.5));
        double pp = 0.0;
        for (int iter = 0; iter < 64; ++iter) {
            double p1 = 1.0;
            double p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / static_cast<double>(j);
            }
            pp = static_cast<double>(n) * (z * p1 - p2) / (z * z - 1.0);
            const double dz = p1 / pp;
            z -= dz;
            if (std::abs(dz) <= 1e-15 * (1.0 + std::abs(z))) {
                break;
            }
        }
        const std::size_t lo = static_cast<std::size_t>(i);
        const std::size_t hi = static_cast<std::size_t>(n - 1 - i);
        rule.x[lo] = -z;
        rule.x[hi] = z;
        const double wt = 2.0 / ((1.0 - z * z) * pp * pp);
        rule.w[lo] = wt;
        rule.w[hi] = wt;
    }
    return rule;
}

inline double potential(double z, double a, double b, double c) {
    return z * z * (0.5 * a + z * (-c / 3.0 + z * (0.25 * b + z * z / 6.0)));
}

inline double phi_fn(double z, double a, double b, double c, double h, double V) {
    return -V * (potential(z, a, b, c) - h * z);
}

// Compute log(2 * I_1(u) / u) accurately for all u >= 0 without overflow/cancellation.
// Uses strictly positive Taylor series for u <= 32 and Hankel asymptotic expansion for u > 32.
double log_2I1_over_u(double u) {
    if (u <= 0.0) {
        return 0.0;
    }
    if (u <= 32.0) {
        const double t = 0.25 * u * u;
        double term = 1.0;
        double sum = 1.0;
        for (int k = 1; k <= 120; ++k) {
            term *= t / (static_cast<double>(k) * static_cast<double>(k + 1));
            sum += term;
            if (term <= 1e-16 * sum) {
                break;
            }
        }
        return std::log(sum);
    }
    // Hankel asymptotic expansion for exp(-u) * I_1(u) (valid to < 1e-15 for u > 32).
    // a_k(nu) = prod_{j=1}^k (4*nu^2 - (2j-1)^2) / (j * 8^j), with nu = 1 -> 4*nu^2 = 4.
    double term = 1.0;
    double sum = 1.0;
    for (int k = 1; k <= 24; ++k) {
        const double odd = static_cast<double>(2 * k - 1);
        term *= -(4.0 - odd * odd) / (8.0 * static_cast<double>(k) * u);
        sum += term;
        if (std::abs(term) <= 1e-16 * std::abs(sum)) {
            break;
        }
    }
    // log(2 * I_1(u) / u) = u + log(2 / u) - 0.5*log(2*pi*u) + log(sum)
    return u + std::log(2.0 / u) - 0.5 * std::log(2.0 * kPi * u) + std::log(sum);
}

// Compute Bessel ratio I_n(u) / I_1(u) via Miller-type continued fraction for u > 0.
double bessel_ratio_next(int n, double u) {
    // Returns I_{n+1}(u) / I_n(u) = 1 / (2(n+1)/u + 1 / (2(n+2)/u + ...))
    const int kmax = std::max(80, static_cast<int>(u) + 80);
    double r = 0.0;
    for (int k = kmax; k >= n + 1; --k) {
        r = 1.0 / (2.0 * static_cast<double>(k) / u + r);
    }
    return r;
}

struct RowResult {
    double M = 0.0;
    double chi = 0.0;
    double k4 = 0.0;
    double U4 = 0.0;
    double B4 = 0.0;
    double B3 = 0.0;
    double V3k4 = 0.0;
};

// Build sorted unique breakpoints clipped to [lo_bound, hi_bound].
std::vector<double> clipped_breaks(std::vector<double> raw, double lo_bound, double hi_bound) {
    raw.push_back(lo_bound);
    raw.push_back(hi_bound);
    for (double& x : raw) {
        x = std::max(lo_bound, std::min(hi_bound, x));
    }
    std::sort(raw.begin(), raw.end());
    std::vector<double> out;
    for (double x : raw) {
        if (out.empty() || x - out.back() > 1e-14) {
            out.push_back(x);
        }
    }
    return out;
}

// Build composite Gauss-Legendre quadrature nodes on [lo, hi] split into panels.
void append_composite_gl(std::vector<double>& z_out, std::vector<double>& w_out,
                         double lo, double hi, int panels, const GLRule& gl) {
    const double dz = (hi - lo) / static_cast<double>(panels);
    for (int p = 0; p < panels; ++p) {
        const double a = lo + static_cast<double>(p) * dz;
        const double mid = a + 0.5 * dz;
        const double half = 0.5 * dz;
        for (std::size_t k = 0; k < gl.x.size(); ++k) {
            z_out.push_back(mid + half * gl.x[k]);
            w_out.push_back(half * gl.w[k]);
        }
    }
}

RowResult solve_audit_point(double a, double b, double c, double h, double V, double L, int power) {
    // Build composite panels strictly split at z = 0 (eliminates |z|^3 kink discontinuity)
    // with denser clustering near [0, 1.2] where Boltzmann mass sits for V in [32, 4096].
    static const GLRule gl = make_gl(16);
    std::vector<double> zs;
    std::vector<double> ws;
    zs.reserve(512);
    ws.reserve(512);
    std::vector<double> raw_breaks = {-L, -1.5, -0.8, -0.4, -0.15, -0.05, 0.0, 0.05, 0.15, 0.4, 0.8, 1.5, L};
    if (a < 0.0 && std::abs(c) < 1e-15 && b > 0.0) {
        const double r2 = (-b + std::sqrt(b * b - 4.0 * a)) * 0.5;
        if (r2 > 0.0) {
            const double rstar = std::sqrt(r2);
            raw_breaks.push_back(-rstar);
            raw_breaks.push_back(rstar);
        }
    }
    // Locate positive/negative stationary peaks of U(z) - h z to cluster panels around narrow spikes at large V.
    for (double init : {-1.0, 1.0}) {
        double zs_pk = init;
        for (int it = 0; it < 20; ++it) {
            const double d1 = a * zs_pk - c * zs_pk * zs_pk + b * zs_pk * zs_pk * zs_pk +
                              zs_pk * zs_pk * zs_pk * zs_pk * zs_pk - h;
            const double d2 = a - 2.0 * c * zs_pk + 3.0 * b * zs_pk * zs_pk +
                              5.0 * zs_pk * zs_pk * zs_pk * zs_pk;
            if (std::abs(d2) < 1e-12) break;
            const double step = d1 / d2;
            zs_pk -= std::max(-0.5, std::min(0.5, step));
            if (std::abs(step) < 1e-13) break;
        }
        const double d2 = a - 2.0 * c * zs_pk + 3.0 * b * zs_pk * zs_pk +
                          5.0 * zs_pk * zs_pk * zs_pk * zs_pk;
        if (d2 > 0.0 && std::abs(zs_pk) <= L) {
            const double sig = 1.0 / std::sqrt(V * d2);
            for (double mult : {-16.0, -10.0, -5.0, 0.0, 5.0, 10.0, 16.0}) {
                raw_breaks.push_back(zs_pk + mult * sig);
            }
        }
    }
    const std::vector<double> breaks = clipped_breaks(raw_breaks, -L, L);
    for (std::size_t i = 0; i + 1 < breaks.size(); ++i) {
        append_composite_gl(zs, ws, breaks[i], breaks[i + 1], 2, gl);
    }
    const std::size_t n = zs.size();
    std::vector<double> lw(n);
    double maxl = -std::numeric_limits<double>::infinity();
    for (std::size_t j = 0; j < n; ++j) {
        const double z = zs[j];
        const double jac_log = (power > 0) ? (static_cast<double>(power) * std::log(std::abs(z))) : 0.0;
        const double val = std::log(ws[j]) + jac_log + phi_fn(z, a, b, c, h, V);
        lw[j] = val;
        if (val > maxl) {
            maxl = val;
        }
    }
    std::vector<double> wt(n);
    double Z = 0.0;
    double s1 = 0.0;
    double s2 = 0.0;
    double s4 = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        const double wj = std::exp(lw[j] - maxl);
        wt[j] = wj;
        const double z = zs[j];
        const double z2 = z * z;
        Z += wj;
        s1 += wj * z;
        s2 += wj * z2;
        s4 += wj * z2 * z2;
    }
    const double M = s1 / Z;
    const double M2 = s2 / Z;
    const double M4 = s4 / Z;

    // Second pass: centered central moments (immune to catastrophic cancellation).
    double c2 = 0.0;
    double c3 = 0.0;
    double c4 = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        const double d = zs[j] - M;
        const double d2 = d * d;
        const double wj = wt[j];
        c2 += wj * d2;
        c3 += wj * d2 * d;
        c4 += wj * d2 * d2;
    }
    const double mu2 = c2 / Z;
    const double mu3 = c3 / Z;
    const double mu4 = c4 / Z;

    RowResult out;
    out.M = M;
    out.chi = V * mu2;
    out.k4 = mu4 - 3.0 * mu2 * mu2;
    out.U4 = 1.0 - M4 / (3.0 * M2 * M2);
    out.B4 = mu4 / (mu2 * mu2);
    out.B3 = mu3 / (mu2 * std::sqrt(mu2));
    out.V3k4 = V * V * V * out.k4;
    return out;
}

RowResult solve_legacy_point(double a, double b, double c, double h, double V, int bins, int power) {
    double maxl = -1e300;
    for (int j = 0; j < bins; ++j) {
        const double z = 5.0 * (static_cast<double>(j) + 0.5) / static_cast<double>(bins) - 2.5;
        maxl = std::max(maxl, phi_fn(z, a, b, c, h, V));
    }
    double Z = 0.0, M = 0.0, M2 = 0.0, M3 = 0.0, M4 = 0.0;
    for (int j = 0; j < bins; ++j) {
        const double z = 5.0 * (static_cast<double>(j) + 0.5) / static_cast<double>(bins) - 2.5;
        double w = std::exp(phi_fn(z, a, b, c, h, V) - maxl);
        if (power > 0) {
            w *= std::pow(std::abs(z), static_cast<double>(power));
        }
        Z += w;
        M += w * z;
        M2 += w * z * z;
        M3 += w * z * z * z;
        M4 += w * z * z * z * z;
    }
    M /= Z;
    M2 /= Z;
    M3 /= Z;
    M4 /= Z;
    const double var = M2 - M * M;
    const double k4 = M4 - 4.0 * M3 * M + 6.0 * M2 * M * M - 3.0 * std::pow(M, 4) - 3.0 * var * var;

    RowResult out;
    out.M = M;
    out.chi = var * V;
    out.k4 = k4;
    out.U4 = 1.0 - M4 / (3.0 * M2 * M2);
    out.B4 = std::numeric_limits<double>::quiet_NaN();
    out.B3 = std::numeric_limits<double>::quiet_NaN();
    out.V3k4 = V * V * V * k4;
    return out;
}

// Exact zero-mode 4-component O(4) vector integral:
//   Z = 2*pi^2 * int_0^L r^3 exp(-V U(r)) * [2 I_1(V h r) / (V h r)] dr
// Longitudinal field along e_1: phi_1 = r cos(theta), exact conditional S^3 moments:
//   E[cos^k(theta) | r, u=V*h*r] computed via I_{1+j}(u)/I_1(u) recurrence.
RowResult solve_o4_point(double a, double b, double c, double h, double V, double L) {
    static const GLRule gl = make_gl(16);
    std::vector<double> rs;
    std::vector<double> ws;
    std::vector<double> raw_breaks = {0.0, 0.05, 0.15, 0.4, 0.8, 1.5, L};
    if (a < 0.0 && std::abs(c) < 1e-15 && b > 0.0) {
        const double r2 = (-b + std::sqrt(b * b - 4.0 * a)) * 0.5;
        if (r2 > 0.0) {
            const double rstar = std::sqrt(r2);
            raw_breaks.push_back(rstar);
            const double d2 = a + 3.0 * b * r2 + 5.0 * r2 * r2;
            if (d2 > 0.0) {
                const double sig = 1.0 / std::sqrt(V * d2);
                for (double mult : {-16.0, -10.0, -5.0, 5.0, 10.0, 16.0}) {
                    raw_breaks.push_back(rstar + mult * sig);
                }
            }
        }
    }
    const std::vector<double> breaks = clipped_breaks(raw_breaks, 0.0, L);
    for (std::size_t i = 0; i + 1 < breaks.size(); ++i) {
        append_composite_gl(rs, ws, breaks[i], breaks[i + 1], 3, gl);
    }
    const std::size_t n = rs.size();
    std::vector<double> lw(n);
    double maxl = -std::numeric_limits<double>::infinity();
    for (std::size_t j = 0; j < n; ++j) {
        const double r = rs[j];
        const double u = V * h * r;
        const double val = std::log(ws[j]) + 3.0 * std::log(r) - V * potential(r, a, b, c) + log_2I1_over_u(u);
        lw[j] = val;
        if (val > maxl) {
            maxl = val;
        }
    }
    std::vector<double> wt(n), cc1(n), cc2(n), cc3(n), cc4(n);
    double Z = 0.0, m1 = 0.0, m2 = 0.0, m4 = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        const double r = rs[j];
        const double wj = std::exp(lw[j] - maxl);
        wt[j] = wj;
        const double u = V * h * r;
        double c1 = 0.0, c2 = 0.25, c3 = 0.0, c4 = 0.125;
        if (u > 1e-12) {
            if (u >= 4.0) {
                // Exact S^3 von Mises-Fisher angular moments using Bessel ratio q = I_2(u)/I_1(u).
                const double q = bessel_ratio_next(1, u);
                const double qp = 1.0 - q * q - 3.0 * q / u;
                c1 = q;
                c2 = 1.0 - 3.0 * q / u;
                c3 = q - 3.0 * (1.0 - 4.0 * q / u) / u;
                const double c3p = qp + 3.0 * (1.0 - 4.0 * q / u) / (u * u) -
                                   (3.0 / u) * (-4.0 * qp / u + 4.0 * q / (u * u));
                c4 = c3p + q * c3;
            } else {
                // Strictly positive power series for g(u) = 2 I_1(u)/u and its derivatives.
                double g0 = 0.0, g1 = 0.0, g2 = 0.0, g3 = 0.0, g4 = 0.0;
                double fac = 1.0;
                for (int m = 0; m <= 40; ++m) {
                    if (m > 0) {
                        fac *= (0.25 * u * u) / (static_cast<double>(m) * static_cast<double>(m + 1));
                    }
                    const double p2 = static_cast<double>(2 * m);
                    g0 += fac;
                    if (m >= 1) {
                        g1 += fac * (p2 / u);
                        g2 += fac * (p2 * (p2 - 1.0) / (u * u));
                    }
                    if (m >= 2) {
                        g3 += fac * (p2 * (p2 - 1.0) * (p2 - 2.0) / (u * u * u));
                        g4 += fac * (p2 * (p2 - 1.0) * (p2 - 2.0) * (p2 - 3.0) / (u * u * u * u));
                    }
                }
                c1 = g1 / g0;
                c2 = g2 / g0;
                c3 = g3 / g0;
                c4 = g4 / g0;
            }
        }
        cc1[j] = c1; cc2[j] = c2; cc3[j] = c3; cc4[j] = c4;
        const double r2 = r * r;
        Z += wj;
        m1 += wj * r * c1;
        m2 += wj * r2 * c2;
        m4 += wj * r2 * r2 * c4;
    }
    m1 /= Z;
    m2 /= Z;
    m4 /= Z;
    // Exact centered moments via binomial expansion of E[(r cos(theta) - m1)^k | r, u].
    double s_mu2 = 0.0, s_mu3 = 0.0, s_mu4 = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
        const double r = rs[j];
        const double r2 = r * r;
        const double wj = wt[j];
        const double rc1 = r * cc1[j];
        const double rc2 = r2 * cc2[j];
        const double rc3 = r2 * r * cc3[j];
        const double rc4 = r2 * r2 * cc4[j];
        const double m1_2 = m1 * m1;
        const double m1_3 = m1_2 * m1;
        const double m1_4 = m1_2 * m1_2;
        s_mu2 += wj * (rc2 - 2.0 * m1 * rc1 + m1_2);
        s_mu3 += wj * (rc3 - 3.0 * m1 * rc2 + 3.0 * m1_2 * rc1 - m1_3);
        s_mu4 += wj * (rc4 - 4.0 * m1 * rc3 + 6.0 * m1_2 * rc2 - 4.0 * m1_3 * rc1 + m1_4);
    }
    const double mu2 = s_mu2 / Z;
    const double mu3 = s_mu3 / Z;
    const double mu4 = s_mu4 / Z;

    RowResult out;
    out.M = m1;
    out.chi = V * mu2;
    out.k4 = mu4 - 3.0 * mu2 * mu2;
    out.U4 = 1.0 - m4 / (3.0 * m2 * m2);
    out.B4 = mu4 / (mu2 * mu2);
    out.B3 = mu3 / (mu2 * std::sqrt(mu2));
    out.V3k4 = V * V * V * out.k4;
    return out;
}

void print_json_num(std::ostream& os, double v) {
    if (std::isfinite(v)) {
        os << v;
    } else {
        os << "null";
    }
}

void print_single_json(const std::string& mode, double a, double b, double c, double h, double V, double L,
                       const RowResult& r, int prec) {
    std::cout << std::setprecision(prec)
              << "{\"mode\":\"" << mode << "\""
              << ",\"a\":" << a << ",\"b\":" << b << ",\"c\":" << c << ",\"h\":" << h
              << ",\"V\":" << V << ",\"L\":" << L
              << ",\"M\":"; print_json_num(std::cout, r.M);
    std::cout << ",\"chi\":"; print_json_num(std::cout, r.chi);
    std::cout << ",\"k4\":"; print_json_num(std::cout, r.k4);
    std::cout << ",\"U4\":"; print_json_num(std::cout, r.U4);
    std::cout << ",\"B4\":"; print_json_num(std::cout, r.B4);
    std::cout << ",\"B3\":"; print_json_num(std::cout, r.B3);
    std::cout << ",\"V3k4\":"; print_json_num(std::cout, r.V3k4);
    std::cout << "}\n";
}

double parse_double(const std::string& s, const std::string& flag) {
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0' || !std::isfinite(v)) {
        throw std::invalid_argument("Invalid numeric value for " + flag + ": " + s);
    }
    return v;
}

int parse_int(const std::string& s, const std::string& flag) {
    char* end = nullptr;
    const long v = std::strtol(s.c_str(), &end, 10);
    if (end == s.c_str() || *end != '\0' || v < std::numeric_limits<int>::min() ||
        v > std::numeric_limits<int>::max()) {
        throw std::invalid_argument("Invalid integer value for " + flag + ": " + s);
    }
    return static_cast<int>(v);
}

void print_usage(std::ostream& os) {
    os << "Usage:\n"
       << "  solve_fixed --mode=<audit|legacy|o4> --single a b c h V [L] [--prec=17] [--bins=2048]\n"
       << "  solve_fixed --mode=<audit|legacy|o4> --grid N t out.json [--prec=17] [--bins=2048] [--L=2.5]\n"
       << "  solve_fixed --help\n";
}

} // namespace

int main(int argc, char** argv) {
    try {
        std::string mode = "audit";
        bool single = false;
        bool grid = false;
        int prec = 17;
        int bins = 2048;
        double L = 2.5;
        std::vector<std::string> pos;

        for (int i = 1; i < argc; ++i) {
            const std::string arg = argv[i];
            if (arg == "--help" || arg == "-h") {
                print_usage(std::cout);
                return 0;
            } else if (arg.rfind("--mode=", 0) == 0) {
                mode = arg.substr(7);
            } else if (arg.rfind("--prec=", 0) == 0) {
                prec = parse_int(arg.substr(7), "--prec");
            } else if (arg.rfind("--bins=", 0) == 0) {
                bins = parse_int(arg.substr(7), "--bins");
            } else if (arg.rfind("--L=", 0) == 0) {
                L = parse_double(arg.substr(4), "--L");
            } else if (arg == "--single") {
                single = true;
            } else if (arg == "--grid") {
                grid = true;
            } else if (arg.rfind("-", 0) == 0 && arg.size() > 1 && !std::isdigit(static_cast<unsigned char>(arg[1])) &&
                       arg[1] != '.') {
                throw std::invalid_argument("Unknown option: " + arg);
            } else {
                pos.push_back(arg);
            }
        }

        if (mode != "audit" && mode != "legacy" && mode != "o4") {
            throw std::invalid_argument("Unsupported --mode: " + mode);
        }
        if (prec < 1 || prec > 20 || bins <= 0 || !(L > 0.0)) {
            throw std::invalid_argument("Parameters must satisfy 1<=prec<=20, bins>0, L>0");
        }
        if (single == grid) {
            throw std::invalid_argument("Specify exactly one of --single or --grid (or --help)");
        }

        if (single) {
            if (pos.size() != 5 && pos.size() != 6) {
                throw std::invalid_argument("--single expects: a b c h V [L]");
            }
            const double a = parse_double(pos[0], "a");
            const double b = parse_double(pos[1], "b");
            const double c = parse_double(pos[2], "c");
            const double h = parse_double(pos[3], "h");
            const double V = parse_double(pos[4], "V");
            const double L_use = (pos.size() == 6) ? parse_double(pos[5], "L") : L;
            if (!(V > 0.0) || !(L_use > 0.0)) {
                throw std::invalid_argument("Require V > 0 and L > 0");
            }
            RowResult r;
            if (mode == "audit") {
                r = solve_audit_point(a, b, c, h, V, L_use, 3);
            } else if (mode == "legacy") {
                r = solve_legacy_point(a, b, c, h, V, bins, 3);
            } else {
                r = solve_o4_point(a, b, c, h, V, L_use);
            }
            print_single_json(mode, a, b, c, h, V, L_use, r, prec);
            return 0;
        }

        if (pos.size() != 3) {
            throw std::invalid_argument("--grid expects: N t out.json");
        }
        const int N = parse_int(pos[0], "N");
        const int t = parse_int(pos[1], "t");
        const std::string out_path = pos[2];
        if (N <= 0 || t < 0 || t > 20) {
            throw std::invalid_argument("Require N > 0 and 0 <= t <= 20");
        }
        const double V = static_cast<double>(32LL << t);
        std::ofstream ofs(out_path);
        if (!ofs) {
            throw std::runtime_error("Cannot open output file: " + out_path);
        }
        ofs << "{\"pc\":12131,\"mode\":\"" << mode << "\",\"V\":" << static_cast<long long>(32LL << t)
            << ",\"columns\":\"x y a b c h mean susceptibility cumulant4 Binder B4 B3 V3k4\",\"rows\":[";
        ofs << std::setprecision(prec);
        for (int i = 0; i < N * N; ++i) {
            const double x = (static_cast<double>(i % N) + 0.5) / static_cast<double>(N);
            const double y = (static_cast<double>(i / N) + 0.5) / static_cast<double>(N);
            const double a = 1.2 * (x - 0.5);
            const double b = 1.0;
            const double c = 0.0;
            const double h = 0.04 * y * y;
            RowResult r;
            if (mode == "audit") {
                r = solve_audit_point(a, b, c, h, V, L, 3);
            } else if (mode == "legacy") {
                r = solve_legacy_point(a, b, c, h, V, bins, 3);
            } else {
                r = solve_o4_point(a, b, c, h, V, L);
            }
            if (i > 0) {
                ofs << ',';
            }
            ofs << '[' << x << ',' << y << ',' << a << ',' << b << ',' << c << ',' << h << ','
                << r.M << ',' << r.chi << ',' << r.k4 << ',' << r.U4 << ',';
            if (std::isfinite(r.B4)) ofs << r.B4; else ofs << "null";
            ofs << ',';
            if (std::isfinite(r.B3)) ofs << r.B3; else ofs << "null";
            ofs << ',' << r.V3k4 << ']';
        }
        ofs << "]}";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        print_usage(std::cerr);
        return 1;
    }
}
