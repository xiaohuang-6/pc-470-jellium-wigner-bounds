// PC-470: Crystallization density and magnetic phases of dilute 3D jellium
// Variational and Fixed-Node Diffusion Quantum Monte Carlo (VMC / FN-DMC)
// with exact 3D Ewald summation, cusp-exact C2-smooth Slater-Jastrow
// wavefunctions, Sherman-Morrison updates, UNR drift limiting, and
// OpenMP multi-walker parallelization.
//
// Phases supported:
//   fluid_unpol  : closed-shell paramagnetic electron gas (zeta = 0)
//   fluid_pol    : closed-shell ferromagnetic electron gas (zeta = 1)
//   bcc_afm      : antiferromagnetic BCC Wigner crystal (alternating sublattices)
//   bcc_fm       : ferromagnetic BCC Wigner crystal (all spins aligned)
//
// Units: Hartree atomic units (hbar = m_e = e = 4*pi*eps_0 = 1).
// Both Ha/electron and Ry/electron are reported in the JSON output.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>

namespace {

constexpr double PI = 3.1415926535897932384626433832795;
constexpr double TWO_PI = 2.0 * PI;
constexpr double SQRT_PI = 1.7724538509055160272981674833411;

enum class Phase {
    FLUID_UNPOL,
    FLUID_POL,
    BCC_AFM,
    BCC_FM
};

std::string phase_name(Phase p) {
    switch (p) {
        case Phase::FLUID_UNPOL: return "fluid_unpol";
        case Phase::FLUID_POL:   return "fluid_pol";
        case Phase::BCC_AFM:     return "bcc_afm";
        case Phase::BCC_FM:      return "bcc_fm";
    }
    return "unknown";
}

bool is_crystal(Phase p) {
    return p == Phase::BCC_AFM || p == Phase::BCC_FM;
}

bool parse_phase(const std::string& s, Phase& p) {
    if (s == "fluid_unpol") { p = Phase::FLUID_UNPOL; return true; }
    if (s == "fluid_pol")   { p = Phase::FLUID_POL;   return true; }
    if (s == "bcc_afm")     { p = Phase::BCC_AFM;     return true; }
    if (s == "bcc_fm")      { p = Phase::BCC_FM;      return true; }
    return false;
}

struct Vec3 {
    double x = 0.0, y = 0.0, z = 0.0;
    Vec3() = default;
    Vec3(double x_, double y_, double z_) : x(x_), y(y_), z(z_) {}
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    Vec3& operator+=(const Vec3& o) { x += o.x; y += o.y; z += o.z; return *this; }
    Vec3& operator-=(const Vec3& o) { x -= o.x; y -= o.y; z -= o.z; return *this; }
    double norm2() const { return x * x + y * y + z * z; }
    double norm() const { return std::sqrt(norm2()); }
    double dot(const Vec3& o) const { return x * o.x + y * o.y + z * o.z; }
};

inline Vec3 minimum_image(const Vec3& d, double L, double invL) {
    return {
        d.x - L * std::round(d.x * invL),
        d.y - L * std::round(d.y * invL),
        d.z - L * std::round(d.z * invL)
    };
}

inline void wrap_box(Vec3& r, double L) {
    r.x -= L * std::floor(r.x / L);
    r.y -= L * std::floor(r.y / L);
    r.z -= L * std::floor(r.z / L);
}

// Fast, reproducible xoshiro256** PRNG
struct Rng {
    uint64_t s[4];
    explicit Rng(uint64_t seed = 123456789ULL) {
        uint64_t z = seed + 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < 4; ++i) {
            z += 0x9e3779b97f4a7c15ULL;
            uint64_t x = z;
            x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
            x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
            s[i] = x ^ (x >> 31);
        }
    }
    static inline uint64_t rotl(uint64_t x, int k) {
        return (x << k) | (x >> (64 - k));
    }
    inline uint64_t next_u64() {
        const uint64_t result = rotl(s[1] * 5, 7) * 9;
        const uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = rotl(s[3], 45);
        return result;
    }
    inline double uniform() {
        return (next_u64() >> 11) * (1.0 / 9007199254740992.0);
    }
    bool has_spare = false;
    double spare = 0.0;
    inline double normal() {
        if (has_spare) {
            has_spare = false;
            return spare;
        }
        double u, v, r2;
        do {
            u = 2.0 * uniform() - 1.0;
            v = 2.0 * uniform() - 1.0;
            r2 = u * u + v * v;
        } while (r2 >= 1.0 || r2 == 0.0);
        double fac = std::sqrt(-2.0 * std::log(r2) / r2);
        spare = v * fac;
        has_spare = true;
        return u * fac;
    }
};

// Simple dense matrix inverse via Gauss-Jordan with partial pivoting
bool invert_matrix(int n, const std::vector<double>& A, std::vector<double>& Ainv, double& det_sign) {
    Ainv.assign(n * n, 0.0);
    std::vector<double> M(A);
    for (int i = 0; i < n; ++i) Ainv[i * n + i] = 1.0;
    det_sign = 1.0;

    for (int col = 0; col < n; ++col) {
        int piv = col;
        double maxv = std::abs(M[col * n + col]);
        for (int row = col + 1; row < n; ++row) {
            double v = std::abs(M[row * n + col]);
            if (v > maxv) { maxv = v; piv = row; }
        }
        if (maxv < 1e-18) return false;
        if (piv != col) {
            det_sign = -det_sign;
            for (int j = 0; j < n; ++j) {
                std::swap(M[col * n + j], M[piv * n + j]);
                std::swap(Ainv[col * n + j], Ainv[piv * n + j]);
            }
        }
        double inv_p = 1.0 / M[col * n + col];
        if (M[col * n + col] < 0.0) det_sign = -det_sign;
        for (int j = 0; j < n; ++j) {
            M[col * n + j] *= inv_p;
            Ainv[col * n + j] *= inv_p;
        }
        for (int row = 0; row < n; ++row) {
            if (row == col) continue;
            double fac = M[row * n + col];
            if (fac == 0.0) continue;
            for (int j = 0; j < n; ++j) {
                M[row * n + j] -= fac * M[col * n + j];
                Ainv[row * n + j] -= fac * Ainv[col * n + j];
            }
        }
    }
    return true;
}

// 3D Ewald summation precomputed data for a cubic box of side L and N electrons
struct EwaldData {
    int N = 0;
    double L = 1.0;
    double invL = 1.0;
    double vol = 1.0;
    double kappa = 1.0;
    double rc = 0.5;
    double const_term = 0.0;
    std::vector<Vec3> kvecs;
    std::vector<double> kweights; // (4*pi/V) * exp(-k^2/(4*kappa^2)) / k^2 (factor 2 for half-space)

    void init(int N_, double L_, double kappa_L = 7.0, int kmax_n = 7) {
        N = N_;
        L = L_;
        invL = 1.0 / L;
        vol = L * L * L;
        kappa = kappa_L / L;
        rc = 0.5 * L;

        // Real-space Madelung sum (for n != 0)
        double mad_real = 0.0;
        for (int nx = -2; nx <= 2; ++nx) {
            for (int ny = -2; ny <= 2; ++ny) {
                for (int nz = -2; nz <= 2; ++nz) {
                    if (nx == 0 && ny == 0 && nz == 0) continue;
                    double r = L * std::sqrt(double(nx * nx + ny * ny + nz * nz));
                    mad_real += std::erfc(kappa * r) / r;
                }
            }
        }
        // Reciprocal-space vectors (half-space for symmetry k <-> -k)
        kvecs.clear();
        kweights.clear();
        double two_pi_L = TWO_PI / L;
        double inv_4k2 = 1.0 / (4.0 * kappa * kappa);
        int kcut2 = kmax_n * kmax_n;
        double pre = 4.0 * PI / vol;
        double mad_recip = 0.0;

        for (int nx = 0; nx <= kmax_n; ++nx) {
            for (int ny = -kmax_n; ny <= kmax_n; ++ny) {
                for (int nz = -kmax_n; nz <= kmax_n; ++nz) {
                    int n2 = nx * nx + ny * ny + nz * nz;
                    if (n2 == 0 || n2 > kcut2) continue;
                    if (nx == 0 && (ny < 0 || (ny == 0 && nz <= 0))) continue;
                    Vec3 k(nx * two_pi_L, ny * two_pi_L, nz * two_pi_L);
                    double k2 = k.norm2();
                    double w = pre * std::exp(-k2 * inv_4k2) / k2;
                    kvecs.push_back(k);
                    kweights.push_back(w); // pair (+k, -k): in sum |rho_k|^2, factor 2 cancels 1/2
                    mad_recip += 2.0 * w;
                }
            }
        }
        // Total constant term:
        // (N/2) * (mad_real - 2*kappa/sqrt(pi)) - (N^2 * pi) / (2 * kappa^2 * V)
        // Note: V_recip = sum_{k in half-space} kweight_k * |rho_k|^2
        //   Wait: (1/2) * sum_{k != 0} (4*pi/V) exp(-k^2/4k^2)/k^2 |rho_k|^2
        //       = sum_{k in half-space} w_k * |rho_k|^2
        //   And mad_recip = sum_{k != 0} w_k is ALREADY included in |rho_k|^2 diagonal (i=j)!
        (void)mad_recip;
        const_term = 0.5 * N * (mad_real - 2.0 * kappa / SQRT_PI)
                   - 0.5 * double(N) * double(N) * PI / (kappa * kappa * vol);
    }

    double potential(const std::vector<Vec3>& pos) const {
        double v_real = 0.0;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                Vec3 d = minimum_image(pos[i] - pos[j], L, invL);
                double r = d.norm();
                if (r < 1e-12) return 1e12;
                v_real += std::erfc(kappa * r) / r;
            }
        }
        double v_recip = 0.0;
        const size_t nk = kvecs.size();
        for (size_t m = 0; m < nk; ++m) {
            const Vec3& k = kvecs[m];
            double sc = 0.0, ss = 0.0;
            for (int i = 0; i < N; ++i) {
                double kr = k.x * pos[i].x + k.y * pos[i].y + k.z * pos[i].z;
                sc += std::cos(kr);
                ss += std::sin(kr);
            }
            v_recip += kweights[m] * (sc * sc + ss * ss);
        }
        return v_real + v_recip + const_term;
    }
};

// C2-smooth, strictly monotonic, cusp-exact Yukawa Jastrow pair function:
// u(r) = (-a/b * exp(-b*r)) * f(r / rc),  f(x) = (1-x)^3 * (1 + 3x + 6x^2)
// Satisfies u'(0) = a, u'(r) > 0 for all r < rc, and u(rc) = u'(rc) = u''(rc) = 0.
struct JastrowPair {
    double a = 0.5;
    double b = 0.5;
    double rc = 1.0;
    double inv_rc = 1.0;

    inline void eval(double r, double& u, double& du, double& d2u) const {
        if (r >= rc) {
            u = 0.0; du = 0.0; d2u = 0.0;
            return;
        }
        double x = r * inv_rc;
        double x2 = x * x;
        double x3 = x2 * x;
        double x4 = x3 * x;
        double x5 = x4 * x;
        double f = 1.0 - 10.0 * x3 + 15.0 * x4 - 6.0 * x5;
        double df = (-30.0 * x2 + 60.0 * x3 - 30.0 * x4) * inv_rc;
        double d2f = (-60.0 * x + 180.0 * x2 - 120.0 * x3) * (inv_rc * inv_rc);

        double eb = std::exp(-b * r);
        double g = -(a / b) * eb;
        double dg = a * eb;
        double d2g = -a * b * eb;

        u = g * f;
        du = dg * f + g * df;
        d2u = d2g * f + 2.0 * dg * df + g * d2f;
    }
};

// Generate integer plane-wave shells for real cos/sin basis
struct PWOrbital {
    Vec3 k;
    int kind; // 0 = const (1), 1 = cos(k.r), 2 = sin(k.r)
};

std::vector<PWOrbital> build_closed_shell_pw(int M, double L) {
    // Generate (nx, ny, nz) sorted by n^2
    std::vector<std::array<int, 3>> vecs;
    int nmax = 1;
    while ((2 * nmax + 1) * (2 * nmax + 1) * (2 * nmax + 1) < M * 4) ++nmax;
    nmax = std::max(nmax, 3);
    for (int nx = -nmax; nx <= nmax; ++nx) {
        for (int ny = -nmax; ny <= nmax; ++ny) {
            for (int nz = -nmax; nz <= nmax; ++nz) {
                vecs.push_back({nx, ny, nz});
            }
        }
    }
    std::sort(vecs.begin(), vecs.end(), [](const auto& a, const auto& b) {
        int a2 = a[0]*a[0] + a[1]*a[1] + a[2]*a[2];
        int b2 = b[0]*b[0] + b[1]*b[1] + b[2]*b[2];
        if (a2 != b2) return a2 < b2;
        if (a[0] != b[0]) return a[0] < b[0];
        if (a[1] != b[1]) return a[1] < b[1];
        return a[2] < b[2];
    });
    double two_pi_L = TWO_PI / L;
    std::vector<PWOrbital> orbs;
    orbs.reserve(M);
    // k = 0 orbital
    orbs.push_back({Vec3(0, 0, 0), 0});
    for (const auto& v : vecs) {
        if ((int)orbs.size() >= M) break;
        int nx = v[0], ny = v[1], nz = v[2];
        if (nx == 0 && ny == 0 && nz == 0) continue;
        // Take half-space representative and add both cos and sin
        if (nx > 0 || (nx == 0 && (ny > 0 || (ny == 0 && nz > 0)))) {
            Vec3 k(nx * two_pi_L, ny * two_pi_L, nz * two_pi_L);
            orbs.push_back({k, 1});
            if ((int)orbs.size() < M) orbs.push_back({k, 2});
        }
    }
    return orbs;
}

// Build BCC lattice sites for N = 2 * nc^3
void build_bcc_sites(int nc, double L, Phase phase,
                     std::vector<Vec3>& sites_up, std::vector<Vec3>& sites_dn) {
    sites_up.clear();
    sites_dn.clear();
    double a = L / nc;
    for (int i = 0; i < nc; ++i) {
        for (int j = 0; j < nc; ++j) {
            for (int k = 0; k < nc; ++k) {
                Vec3 r1((i + 0.25) * a, (j + 0.25) * a, (k + 0.25) * a);
                Vec3 r2((i + 0.75) * a, (j + 0.75) * a, (k + 0.75) * a);
                wrap_box(r1, L);
                wrap_box(r2, L);
                if (phase == Phase::BCC_AFM) {
                    sites_up.push_back(r1);
                    sites_dn.push_back(r2);
                } else {
                    sites_up.push_back(r1);
                    sites_up.push_back(r2);
                }
            }
        }
    }
}

struct SystemConfig {
    Phase phase = Phase::FLUID_UNPOL;
    int N = 54;
    int Nup = 27;
    int Ndn = 27;
    int nc = 3;
    double rs = 100.0;
    double L = 1.0;
    double invL = 1.0;
    double b_anti = 0.5;
    double b_para = 0.5;
    double gamma_gauss = 0.0; // crystal Gaussian exponent (in 1/Bohr^2)
    EwaldData ewald;
    std::vector<PWOrbital> pw_up;
    std::vector<PWOrbital> pw_dn;
    std::vector<Vec3> sites_up;
    std::vector<Vec3> sites_dn;

    void setup(Phase p, int N_, double rs_, double b_anti_, double b_para_, double gamma_) {
        phase = p;
        N = N_;
        rs = rs_;
        b_anti = b_anti_;
        b_para = b_para_;
        gamma_gauss = gamma_;
        L = std::cbrt(4.0 * PI * N / 3.0) * rs;
        invL = 1.0 / L;
        ewald.init(N, L, 8.0, 9);

        if (phase == Phase::FLUID_UNPOL) {
            Nup = N / 2;
            Ndn = N - Nup;
            pw_up = build_closed_shell_pw(Nup, L);
            pw_dn = build_closed_shell_pw(Ndn, L);
        } else if (phase == Phase::FLUID_POL) {
            Nup = N;
            Ndn = 0;
            pw_up = build_closed_shell_pw(Nup, L);
            pw_dn.clear();
        } else {
            nc = int(std::round(std::cbrt(double(N) / 2.0)));
            if (2 * nc * nc * nc != N) {
                std::cerr << "Error: BCC crystal requires N = 2*nc^3, got " << N << "\n";
                std::exit(1);
            }
            build_bcc_sites(nc, L, phase, sites_up, sites_dn);
            Nup = (int)sites_up.size();
            Ndn = (int)sites_dn.size();
        }
    }

    inline void eval_orbital(int spin, int orb_j, const Vec3& r,
                             double& val, Vec3& grad, double& lap) const {
        if (!is_crystal(phase)) {
            const PWOrbital& o = (spin == 0) ? pw_up[orb_j] : pw_dn[orb_j];
            if (o.kind == 0) {
                val = 1.0; grad = {0, 0, 0}; lap = 0.0;
            } else {
                double kr = o.k.x * r.x + o.k.y * r.y + o.k.z * r.z;
                double k2 = o.k.norm2();
                if (o.kind == 1) {
                    val = std::cos(kr);
                    double s = -std::sin(kr);
                    grad = {s * o.k.x, s * o.k.y, s * o.k.z};
                    lap = -k2 * val;
                } else {
                    val = std::sin(kr);
                    double c = std::cos(kr);
                    grad = {c * o.k.x, c * o.k.y, c * o.k.z};
                    lap = -k2 * val;
                }
            }
        } else {
            const Vec3& c = (spin == 0) ? sites_up[orb_j] : sites_dn[orb_j];
            Vec3 d = minimum_image(r - c, L, invL);
            double r2 = d.norm2();
            double e = std::exp(-gamma_gauss * r2);
            val = e;
            double m = -2.0 * gamma_gauss * e;
            grad = {m * d.x, m * d.y, m * d.z};
            lap = (4.0 * gamma_gauss * gamma_gauss * r2 - 6.0 * gamma_gauss) * e;
        }
    }

    inline double eval_orbital_val(int spin, int orb_j, const Vec3& r) const {
        if (!is_crystal(phase)) {
            const PWOrbital& o = (spin == 0) ? pw_up[orb_j] : pw_dn[orb_j];
            if (o.kind == 0) return 1.0;
            double kr = o.k.x * r.x + o.k.y * r.y + o.k.z * r.z;
            return (o.kind == 1) ? std::cos(kr) : std::sin(kr);
        } else {
            const Vec3& c = (spin == 0) ? sites_up[orb_j] : sites_dn[orb_j];
            Vec3 d = minimum_image(r - c, L, invL);
            return std::exp(-gamma_gauss * d.norm2());
        }
    }
};

struct Walker {
    std::vector<Vec3> pos;
    std::vector<double> Dinv_up;
    std::vector<double> Dinv_dn;
    double eloc = 0.0;
    double weight = 1.0;
    std::vector<Vec3> drift;

    void init_positions(const SystemConfig& cfg, Rng& rng) {
        pos.resize(cfg.N);
        if (is_crystal(cfg.phase)) {
            double sigma = 1.0 / std::sqrt(2.0 * cfg.gamma_gauss);
            for (int i = 0; i < cfg.Nup; ++i) {
                pos[i] = cfg.sites_up[i] + Vec3(rng.normal() * sigma * 0.5,
                                                 rng.normal() * sigma * 0.5,
                                                 rng.normal() * sigma * 0.5);
                wrap_box(pos[i], cfg.L);
            }
            for (int i = 0; i < cfg.Ndn; ++i) {
                int idx = cfg.Nup + i;
                pos[idx] = cfg.sites_dn[i] + Vec3(rng.normal() * sigma * 0.5,
                                                  rng.normal() * sigma * 0.5,
                                                  rng.normal() * sigma * 0.5);
                wrap_box(pos[idx], cfg.L);
            }
        } else {
            for (int i = 0; i < cfg.N; ++i) {
                pos[i] = {rng.uniform() * cfg.L, rng.uniform() * cfg.L, rng.uniform() * cfg.L};
            }
        }
        drift.assign(cfg.N, Vec3(0, 0, 0));
    }

    bool rebuild_inverses(const SystemConfig& cfg) {
        if (cfg.Nup > 0) {
            std::vector<double> D(cfg.Nup * cfg.Nup);
            for (int i = 0; i < cfg.Nup; ++i)
                for (int j = 0; j < cfg.Nup; ++j)
                    D[i * cfg.Nup + j] = cfg.eval_orbital_val(0, j, pos[i]);
            double sgn;
            if (!invert_matrix(cfg.Nup, D, Dinv_up, sgn)) return false;
        }
        if (cfg.Ndn > 0) {
            std::vector<double> D(cfg.Ndn * cfg.Ndn);
            for (int i = 0; i < cfg.Ndn; ++i)
                for (int j = 0; j < cfg.Ndn; ++j)
                    D[i * cfg.Ndn + j] = cfg.eval_orbital_val(1, j, pos[cfg.Nup + i]);
            double sgn;
            if (!invert_matrix(cfg.Ndn, D, Dinv_dn, sgn)) return false;
        }
        return true;
    }

    // Compute exact local energy and drift vector for all electrons
    double compute_eloc_and_drift(const SystemConfig& cfg) {
        const int N = cfg.N;
        const int Nup = cfg.Nup;
        JastrowPair j_anti{0.5, cfg.b_anti, 0.5 * cfg.L, 2.0 / cfg.L};
        JastrowPair j_para{0.25, cfg.b_para, 0.5 * cfg.L, 2.0 / cfg.L};

        std::vector<Vec3> gJ(N, Vec3(0, 0, 0));
        double lapJ = 0.0;
        for (int i = 0; i < N; ++i) {
            int si = (i < Nup) ? 0 : 1;
            for (int j = i + 1; j < N; ++j) {
                int sj = (j < Nup) ? 0 : 1;
                Vec3 d = minimum_image(pos[i] - pos[j], cfg.L, cfg.invL);
                double r = d.norm();
                if (r < 1e-12) continue;
                double u, du, d2u;
                if (si == sj) j_para.eval(r, u, du, d2u);
                else          j_anti.eval(r, u, du, d2u);
                double invr = 1.0 / r;
                Vec3 gr = d * (du * invr);
                gJ[i] += gr;
                gJ[j] -= gr;
                lapJ += 2.0 * (d2u + 2.0 * du * invr);
            }
        }

        double kin = 0.0;
        double gJ2 = 0.0;
        double cross = 0.0;
        drift.resize(N);

        for (int i = 0; i < N; ++i) {
            int spin = (i < Nup) ? 0 : 1;
            int li = (spin == 0) ? i : (i - Nup);
            int M = (spin == 0) ? Nup : cfg.Ndn;
            const std::vector<double>& Dinv = (spin == 0) ? Dinv_up : Dinv_dn;

            Vec3 gD(0, 0, 0);
            double lapD = 0.0;
            for (int j = 0; j < M; ++j) {
                double val, lap;
                Vec3 gr;
                cfg.eval_orbital(spin, j, pos[i], val, gr, lap);
                double c = Dinv[j * M + li];
                gD += gr * c;
                lapD += lap * c;
            }
            drift[i] = gD + gJ[i];
            kin += -0.5 * lapD;
            gJ2 += gJ[i].norm2();
            cross += gD.dot(gJ[i]);
        }

        double v_ewald = cfg.ewald.potential(pos);
        eloc = kin - 0.5 * (lapJ + gJ2 + 2.0 * cross) + v_ewald;
        return eloc;
    }

    // Compute Jastrow change when electron i moves from old_r to new_r
    double delta_jastrow(const SystemConfig& cfg, int i, const Vec3& old_r, const Vec3& new_r) const {
        const int N = cfg.N;
        const int Nup = cfg.Nup;
        int si = (i < Nup) ? 0 : 1;
        JastrowPair j_anti{0.5, cfg.b_anti, 0.5 * cfg.L, 2.0 / cfg.L};
        JastrowPair j_para{0.25, cfg.b_para, 0.5 * cfg.L, 2.0 / cfg.L};
        double dJ = 0.0;
        for (int j = 0; j < N; ++j) {
            if (j == i) continue;
            int sj = (j < Nup) ? 0 : 1;
            const JastrowPair& jp = (si == sj) ? j_para : j_anti;
            double ro = minimum_image(old_r - pos[j], cfg.L, cfg.invL).norm();
            double rn = minimum_image(new_r - pos[j], cfg.L, cfg.invL).norm();
            double uo, un, tmp1, tmp2;
            jp.eval(ro, uo, tmp1, tmp2);
            jp.eval(rn, un, tmp1, tmp2);
            dJ += (un - uo);
        }
        return dJ;
    }

    // Compute Slater ratio and new column values for moving electron i to new_r
    double slater_ratio(const SystemConfig& cfg, int i, const Vec3& new_r,
                        std::vector<double>& new_row) const {
        int spin = (i < cfg.Nup) ? 0 : 1;
        int li = (spin == 0) ? i : (i - cfg.Nup);
        int M = (spin == 0) ? cfg.Nup : cfg.Ndn;
        const std::vector<double>& Dinv = (spin == 0) ? Dinv_up : Dinv_dn;
        new_row.resize(M);
        double R = 0.0;
        for (int j = 0; j < M; ++j) {
            double v = cfg.eval_orbital_val(spin, j, new_r);
            new_row[j] = v;
            R += Dinv[j * M + li] * v;
        }
        return R;
    }

    // Sherman-Morrison update of Dinv after accepting move of electron i
    void accept_sherman_morrison(const SystemConfig& cfg, int i, const std::vector<double>& new_row, double R) {
        int spin = (i < cfg.Nup) ? 0 : 1;
        int li = (spin == 0) ? i : (i - cfg.Nup);
        int M = (spin == 0) ? cfg.Nup : cfg.Ndn;
        std::vector<double>& Dinv = (spin == 0) ? Dinv_up : Dinv_dn;

        std::vector<double> u(M, 0.0);
        for (int k = 0; k < M; ++k) {
            if (k == li) continue;
            double s = 0.0;
            for (int j = 0; j < M; ++j) s += new_row[j] * Dinv[j * M + k];
            u[k] = s;
        }
        double invR = 1.0 / R;
        for (int j = 0; j < M; ++j) {
            double dj = Dinv[j * M + li] * invR;
            Dinv[j * M + li] = dj;
            for (int k = 0; k < M; ++k) {
                if (k == li) continue;
                Dinv[j * M + k] -= dj * u[k];
            }
        }
    }

    // Compute drift vector ONLY for electron i (for fast DMC backward move)
    Vec3 compute_single_drift(const SystemConfig& cfg, int i) const {
        int spin = (i < cfg.Nup) ? 0 : 1;
        int li = (spin == 0) ? i : (i - cfg.Nup);
        int M = (spin == 0) ? cfg.Nup : cfg.Ndn;
        const std::vector<double>& Dinv = (spin == 0) ? Dinv_up : Dinv_dn;

        Vec3 gD(0, 0, 0);
        for (int j = 0; j < M; ++j) {
            double val, lap;
            Vec3 gr;
            cfg.eval_orbital(spin, j, pos[i], val, gr, lap);
            gD += gr * Dinv[j * M + li];
        }
        JastrowPair j_anti{0.5, cfg.b_anti, 0.5 * cfg.L, 2.0 / cfg.L};
        JastrowPair j_para{0.25, cfg.b_para, 0.5 * cfg.L, 2.0 / cfg.L};
        Vec3 gJ(0, 0, 0);
        for (int j = 0; j < cfg.N; ++j) {
            if (j == i) continue;
            int sj = (j < cfg.Nup) ? 0 : 1;
            Vec3 d = minimum_image(pos[i] - pos[j], cfg.L, cfg.invL);
            double r = d.norm();
            if (r < 1e-12) continue;
            double u, du, d2u;
            if (spin == sj) j_para.eval(r, u, du, d2u);
            else            j_anti.eval(r, u, du, d2u);
            gJ += d * (du / r);
        }
        return gD + gJ;
    }
};

// UNR drift velocity limiting (Umrigar, Nightingale, Runge 1993)
inline Vec3 limit_drift(const Vec3& v, double tau, double a = 1.0) {
    double v2 = v.norm2();
    double av2t = a * v2 * tau;
    if (av2t < 1e-12) return v;
    double fac = (-1.0 + std::sqrt(1.0 + 2.0 * av2t)) / av2t;
    return v * fac;
}

// Blocking error estimate for a correlated time series
void stats_with_blocking(const std::vector<double>& data, double& mean, double& err, double& var) {
    size_t n = data.size();
    if (n == 0) { mean = 0; err = 0; var = 0; return; }
    mean = 0.0;
    for (double x : data) mean += x;
    mean /= double(n);
    var = 0.0;
    for (double x : data) { double d = x - mean; var += d * d; }
    var /= double(std::max<size_t>(1, n - 1));
    if (n < 8) {
        err = std::sqrt(var / double(n));
        return;
    }
    // Flyvbjerg-Petersen blocking: take the maximum error estimate across blockings
    // while at least 16 blocks remain.
    std::vector<double> b = data;
    double max_err2 = var / double(n);
    while (b.size() >= 32) {
        size_t nb = b.size() / 2;
        std::vector<double> next(nb);
        for (size_t i = 0; i < nb; ++i) next[i] = 0.5 * (b[2 * i] + b[2 * i + 1]);
        double bm = 0.0;
        for (double x : next) bm += x;
        bm /= double(nb);
        double bv = 0.0;
        for (double x : next) { double d = x - bm; bv += d * d; }
        bv /= double(nb - 1);
        double e2 = bv / double(nb);
        if (e2 > max_err2) max_err2 = e2;
        b.swap(next);
    }
    err = std::sqrt(max_err2);
}

struct RunResult {
    double e_per_e = 0.0;
    double err_per_e = 0.0;
    double var_per_e = 0.0;
    double acc_rate = 0.0;
    double avg_walkers = 0.0;
};

// Parallel VMC runner
RunResult run_vmc(const SystemConfig& cfg, int n_walkers, int n_equil, int n_steps,
                  double step_size, uint64_t seed, std::vector<Walker>* out_walkers = nullptr) {
    std::vector<Walker> walkers(n_walkers);
    std::vector<double> step_energies(n_steps, 0.0);
    double total_acc = 0.0;
    double total_moves = 0.0;

    #pragma omp parallel reduction(+:total_acc,total_moves)
    {
        int tid = omp_get_thread_num();
        Rng rng(seed + 1000003ULL * (uint64_t)(tid + 1));
        std::vector<double> new_row;

        #pragma omp for schedule(static)
        for (int w = 0; w < n_walkers; ++w) {
            Rng wrng(seed + 7919ULL * (uint64_t)(w + 1));
            walkers[w].init_positions(cfg, wrng);
            int tries = 0;
            while (!walkers[w].rebuild_inverses(cfg) && tries < 20) {
                walkers[w].init_positions(cfg, wrng);
                ++tries;
            }
            for (int step = 0; step < n_equil; ++step) {
                for (int i = 0; i < cfg.N; ++i) {
                    Vec3 old_r = walkers[w].pos[i];
                    Vec3 new_r = old_r + Vec3(wrng.normal() * step_size,
                                              wrng.normal() * step_size,
                                              wrng.normal() * step_size);
                    wrap_box(new_r, cfg.L);
                    double R = walkers[w].slater_ratio(cfg, i, new_r, new_row);
                    if (std::abs(R) < 1e-14) continue;
                    double dJ = walkers[w].delta_jastrow(cfg, i, old_r, new_r);
                    double prob = R * R * std::exp(2.0 * dJ);
                    if (prob >= 1.0 || wrng.uniform() < prob) {
                        walkers[w].pos[i] = new_r;
                        walkers[w].accept_sherman_morrison(cfg, i, new_row, R);
                    }
                }
                if ((step + 1) % 40 == 0) walkers[w].rebuild_inverses(cfg);
            }
        }
        (void)rng;
    }

    for (int step = 0; step < n_steps; ++step) {
        double e_sum = 0.0;
        #pragma omp parallel for schedule(static) reduction(+:e_sum,total_acc,total_moves)
        for (int w = 0; w < n_walkers; ++w) {
            Rng wrng(seed + 104729ULL * (uint64_t)(w + 1) + 31337ULL * (uint64_t)(step + 1));
            std::vector<double> new_row;
            for (int i = 0; i < cfg.N; ++i) {
                total_moves += 1.0;
                Vec3 old_r = walkers[w].pos[i];
                Vec3 new_r = old_r + Vec3(wrng.normal() * step_size,
                                          wrng.normal() * step_size,
                                          wrng.normal() * step_size);
                wrap_box(new_r, cfg.L);
                double R = walkers[w].slater_ratio(cfg, i, new_r, new_row);
                if (std::abs(R) < 1e-14) continue;
                double dJ = walkers[w].delta_jastrow(cfg, i, old_r, new_r);
                double prob = R * R * std::exp(2.0 * dJ);
                if (prob >= 1.0 || wrng.uniform() < prob) {
                    walkers[w].pos[i] = new_r;
                    walkers[w].accept_sherman_morrison(cfg, i, new_row, R);
                    total_acc += 1.0;
                }
            }
            if ((step + 1) % 40 == 0) walkers[w].rebuild_inverses(cfg);
            e_sum += walkers[w].compute_eloc_and_drift(cfg) / double(cfg.N);
        }
        step_energies[step] = e_sum / double(n_walkers);
    }

    RunResult res;
    stats_with_blocking(step_energies, res.e_per_e, res.err_per_e, res.var_per_e);
    res.acc_rate = (total_moves > 0.0) ? total_acc / total_moves : 0.0;
    res.avg_walkers = double(n_walkers);
    if (out_walkers) *out_walkers = std::move(walkers);
    return res;
}

// Parallel Fixed-Node DMC runner with UNR drift limiting and population control
RunResult run_dmc(const SystemConfig& cfg, std::vector<Walker> walkers,
                  int target_walkers, int n_equil, int n_steps, double tau,
                  double e_vmc_per_e, uint64_t seed) {
    double e_ref = e_vmc_per_e * double(cfg.N);
    double sigma_step = std::sqrt(tau);
    double inv_2tau = 0.5 / tau;
    double e_cut = 10.0 * std::sqrt(double(cfg.N)) / std::sqrt(tau);

    std::vector<double> step_energies;
    step_energies.reserve(n_steps);
    double total_acc = 0.0;
    double total_moves = 0.0;
    double sum_nw = 0.0;

    int total_steps = n_equil + n_steps;
    Rng master_rng(seed + 9999991ULL);

    for (int step = 0; step < total_steps; ++step) {
        const int nw = (int)walkers.size();
        std::vector<double> elocs(nw, e_ref);
        std::vector<double> weights(nw, 1.0);
        double step_acc = 0.0;
        double step_moves = 0.0;

        #pragma omp parallel for schedule(static) reduction(+:step_acc,step_moves)
        for (int w = 0; w < nw; ++w) {
            Rng wrng(seed + 1299709ULL * (uint64_t)(w + 1) + 7907ULL * (uint64_t)(step + 1));
            std::vector<double> new_row;
            double e_old = walkers[w].eloc;

            for (int i = 0; i < cfg.N; ++i) {
                step_moves += 1.0;
                Vec3 old_r = walkers[w].pos[i];
                Vec3 v_old = walkers[w].compute_single_drift(cfg, i);
                Vec3 v_old_lim = limit_drift(v_old, tau, 1.0);
                Vec3 chi(wrng.normal() * sigma_step,
                         wrng.normal() * sigma_step,
                         wrng.normal() * sigma_step);
                Vec3 disp = v_old_lim * tau + chi;
                Vec3 new_r = old_r + disp;
                wrap_box(new_r, cfg.L);

                double R = walkers[w].slater_ratio(cfg, i, new_r, new_row);
                // Fixed-node condition: reject crossing the nodal surface
                if (R <= 0.0) continue;

                double dJ = walkers[w].delta_jastrow(cfg, i, old_r, new_r);
                double psi2 = R * R * std::exp(2.0 * dJ);

                // Save old state temporarily to compute backward drift
                std::vector<double> Dinv_backup = (i < cfg.Nup) ? walkers[w].Dinv_up : walkers[w].Dinv_dn;
                walkers[w].pos[i] = new_r;
                walkers[w].accept_sherman_morrison(cfg, i, new_row, R);
                Vec3 v_new = walkers[w].compute_single_drift(cfg, i);
                Vec3 v_new_lim = limit_drift(v_new, tau, 1.0);

                Vec3 back = minimum_image(old_r - new_r, cfg.L, cfg.invL) - v_new_lim * tau;
                Vec3 fwd  = minimum_image(new_r - old_r, cfg.L, cfg.invL) - v_old_lim * tau;
                double log_G = -inv_2tau * (back.norm2() - fwd.norm2());
                double acc_prob = psi2 * std::exp(std::clamp(log_G, -50.0, 50.0));

                if (acc_prob >= 1.0 || wrng.uniform() < acc_prob) {
                    step_acc += 1.0;
                } else {
                    // Reject: restore position and inverse matrix
                    walkers[w].pos[i] = old_r;
                    if (i < cfg.Nup) walkers[w].Dinv_up.swap(Dinv_backup);
                    else             walkers[w].Dinv_dn.swap(Dinv_backup);
                }
            }

            if ((step + 1) % 30 == 0) {
                if (!walkers[w].rebuild_inverses(cfg)) {
                    elocs[w] = e_ref;
                    weights[w] = 0.0;
                    continue;
                }
            }
            double e_new = walkers[w].compute_eloc_and_drift(cfg);
            if (!std::isfinite(e_new)) {
                elocs[w] = e_ref;
                weights[w] = 0.0;
                continue;
            }
            // UNR energy clipping for stability
            double d_old = std::clamp(e_old - e_ref, -e_cut, e_cut);
            double d_new = std::clamp(e_new - e_ref, -e_cut, e_cut);
            double wgt = std::exp(-0.5 * tau * (d_old + d_new));
            weights[w] = std::clamp(wgt, 0.0, 3.0);
            elocs[w] = e_new;
        }

        // Accumulate mixed estimator
        double w_sum = 0.0;
        double ew_sum = 0.0;
        for (int w = 0; w < nw; ++w) {
            w_sum += weights[w];
            ew_sum += weights[w] * elocs[w];
        }
        double e_avg = (w_sum > 0.0) ? (ew_sum / w_sum) : e_ref;
        if (step >= n_equil) {
            step_energies.push_back(e_avg / double(cfg.N));
            total_acc += step_acc;
            total_moves += step_moves;
            sum_nw += double(nw);
        }

        // Population control branching
        double nw_ratio = std::max(0.25, std::min(4.0, double(nw) / double(target_walkers)));
        e_ref = e_avg - (0.2 / tau) * std::log(nw_ratio);

        std::vector<Walker> next_walkers;
        next_walkers.reserve(target_walkers * 2);
        for (int w = 0; w < nw; ++w) {
            int n_copies = int(std::floor(weights[w] + master_rng.uniform()));
            if (n_copies > 3) n_copies = 3;
            for (int c = 0; c < n_copies; ++c) {
                next_walkers.push_back(walkers[w]);
            }
        }
        // Keep population bounded cleanly if needed
        if (next_walkers.empty()) {
            next_walkers = walkers;
        } else if ((int)next_walkers.size() > 2 * target_walkers) {
            while ((int)next_walkers.size() > target_walkers) {
                int idx = int(master_rng.uniform() * next_walkers.size());
                next_walkers[idx] = next_walkers.back();
                next_walkers.pop_back();
            }
        }
        walkers.swap(next_walkers);
    }

    RunResult res;
    stats_with_blocking(step_energies, res.e_per_e, res.err_per_e, res.var_per_e);
    res.acc_rate = (total_moves > 0.0) ? total_acc / total_moves : 0.0;
    res.avg_walkers = (n_steps > 0) ? sum_nw / double(n_steps) : double(target_walkers);
    return res;
}

// Coarse-to-fine VMC parameter optimization
void optimize_params(SystemConfig& cfg, int n_walkers, int n_equil, int n_steps,
                     double vmc_step, uint64_t seed,
                     double& best_b_anti, double& best_b_para, double& best_gamma,
                     double& best_e) {
    // Natural scales at density r_s:
    // Jastrow inverse length b ~ 1 / sqrt(r_s)
    // Crystal Gaussian exponent gamma ~ 0.5 / r_s^(3/2)
    double b0 = 0.25 / std::sqrt(cfg.rs);
    std::vector<double> b_grid = {0.6 * b0, 1.0 * b0, 1.6 * b0, 2.5 * b0};
    best_b_anti = b0;
    best_b_para = b0;
    best_gamma = is_crystal(cfg.phase) ? (0.45 / std::pow(cfg.rs, 1.5)) : 0.0;
    best_e = std::numeric_limits<double>::infinity();

    if (is_crystal(cfg.phase)) {
        double g0 = best_gamma;
        std::vector<double> g_grid = {0.55 * g0, 0.85 * g0, 1.2 * g0, 1.7 * g0};
        for (double g : g_grid) {
            cfg.setup(cfg.phase, cfg.N, cfg.rs, best_b_anti, best_b_para, g);
            RunResult r = run_vmc(cfg, n_walkers, n_equil, n_steps, vmc_step, seed + 17);
            if (r.e_per_e < best_e) { best_e = r.e_per_e; best_gamma = g; }
        }
    }
    for (double b : b_grid) {
        cfg.setup(cfg.phase, cfg.N, cfg.rs, b, b, best_gamma);
        RunResult r = run_vmc(cfg, n_walkers, n_equil, n_steps, vmc_step, seed + 31);
        if (r.e_per_e < best_e) {
            best_e = r.e_per_e;
            best_b_anti = b;
            best_b_para = b;
        }
    }
    // Fine check for b_para if unpolarized/crystal_afm
    if (cfg.Ndn > 0) {
        std::vector<double> bp_grid = {0.7 * best_b_anti, best_b_anti, 1.4 * best_b_anti};
        for (double bp : bp_grid) {
            cfg.setup(cfg.phase, cfg.N, cfg.rs, best_b_anti, bp, best_gamma);
            RunResult r = run_vmc(cfg, n_walkers, n_equil, n_steps, vmc_step, seed + 53);
            if (r.e_per_e < best_e) { best_e = r.e_per_e; best_b_para = bp; }
        }
    }
    cfg.setup(cfg.phase, cfg.N, cfg.rs, best_b_anti, best_b_para, best_gamma);
}

// Compute ideal BCC static Madelung energy (for Ewald validation)
double bcc_madelung_energy_per_e(int nc, double rs) {
    int N = 2 * nc * nc * nc;
    double L = std::cbrt(4.0 * PI * N / 3.0) * rs;
    EwaldData ew;
    ew.init(N, L, 8.0, 9);
    std::vector<Vec3> up, dn;
    build_bcc_sites(nc, L, Phase::BCC_AFM, up, dn);
    std::vector<Vec3> pos = up;
    pos.insert(pos.end(), dn.begin(), dn.end());
    return ew.potential(pos) / double(N);
}

void print_usage(const char* prog) {
    std::cerr << "Usage: " << prog << " [options]\n"
              << "  --phase NAME        fluid_unpol|fluid_pol|bcc_afm|bcc_fm (default: bcc_afm)\n"
              << "  --N INT             number of electrons (default: 54)\n"
              << "  --rs LIST           comma-separated r_s values (default: 100)\n"
              << "  --opt-walkers INT   VMC opt walkers (default: 64)\n"
              << "  --opt-steps INT     VMC opt steps (default: 40)\n"
              << "  --vmc-walkers INT   VMC walkers (default: 256)\n"
              << "  --vmc-equil INT     VMC equil steps (default: 100)\n"
              << "  --vmc-steps INT     VMC prod steps (default: 200)\n"
              << "  --dmc-walkers INT   DMC target walkers (default: 256)\n"
              << "  --dmc-equil INT     DMC equil steps (default: 200)\n"
              << "  --dmc-steps INT     DMC prod steps (default: 400)\n"
              << "  --tau FLOAT         DMC time step in Ha^-1 (default: 0 => auto scale with r_s)\n"
              << "  --tau2 FLOAT        Optional 2nd DMC time step (default: 0 => tau/2)\n"
              << "  --seed INT          RNG seed (default: 42)\n"
              << "  --out FILE          Output JSON path (default: results.json)\n";
}

} // namespace

int main(int argc, char** argv) {
    std::string phase_str = "bcc_afm";
    int N = 54;
    std::string rs_list_str = "100";
    int opt_walkers = 64, opt_steps = 40;
    int vmc_walkers = 256, vmc_equil = 100, vmc_steps = 200;
    int dmc_walkers = 256, dmc_equil = 200, dmc_steps = 400;
    double tau_in = 0.0, tau2_in = 0.0;
    uint64_t seed = 42;
    std::string out_path = "results.json";

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--phase" && i + 1 < argc) phase_str = argv[++i];
        else if (a == "--N" && i + 1 < argc) N = std::stoi(argv[++i]);
        else if (a == "--rs" && i + 1 < argc) rs_list_str = argv[++i];
        else if (a == "--opt-walkers" && i + 1 < argc) opt_walkers = std::stoi(argv[++i]);
        else if (a == "--opt-steps" && i + 1 < argc) opt_steps = std::stoi(argv[++i]);
        else if (a == "--vmc-walkers" && i + 1 < argc) vmc_walkers = std::stoi(argv[++i]);
        else if (a == "--vmc-equil" && i + 1 < argc) vmc_equil = std::stoi(argv[++i]);
        else if (a == "--vmc-steps" && i + 1 < argc) vmc_steps = std::stoi(argv[++i]);
        else if (a == "--dmc-walkers" && i + 1 < argc) dmc_walkers = std::stoi(argv[++i]);
        else if (a == "--dmc-equil" && i + 1 < argc) dmc_equil = std::stoi(argv[++i]);
        else if (a == "--dmc-steps" && i + 1 < argc) dmc_steps = std::stoi(argv[++i]);
        else if (a == "--tau" && i + 1 < argc) tau_in = std::stod(argv[++i]);
        else if (a == "--tau2" && i + 1 < argc) tau2_in = std::stod(argv[++i]);
        else if (a == "--seed" && i + 1 < argc) seed = std::stoull(argv[++i]);
        else if (a == "--out" && i + 1 < argc) out_path = argv[++i];
        else if (a == "--help" || a == "-h") { print_usage(argv[0]); return 0; }
        else { std::cerr << "Unknown argument: " << a << "\n"; print_usage(argv[0]); return 1; }
    }

    Phase phase;
    if (!parse_phase(phase_str, phase)) {
        std::cerr << "Invalid phase: " << phase_str << "\n";
        return 1;
    }

    std::vector<double> rs_vals;
    {
        std::stringstream ss(rs_list_str);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            if (!tok.empty()) rs_vals.push_back(std::stod(tok));
        }
    }
    if (rs_vals.empty()) {
        std::cerr << "Empty r_s list\n";
        return 1;
    }

    int n_threads = omp_get_max_threads();
    double e_mad_check = bcc_madelung_energy_per_e(2, 1.0); // rs * E_Mad/N in Ha

    std::cout << "PC-470 3D Jellium VMC/FN-DMC\n"
              << "  phase=" << phase_str << " N=" << N << " threads=" << n_threads
              << " seed=" << seed << "\n"
              << "  Ewald BCC Madelung check: rs*E/N = " << std::setprecision(10) << e_mad_check
              << " Ha (exact: -0.8959292556 Ha)\n";

    std::ofstream out(out_path);
    if (!out) {
        std::cerr << "Failed to open output file: " << out_path << "\n";
        return 1;
    }

    out << std::setprecision(12);
    out << "{\n";
    out << "  \"pc\": \"PC-470\",\n";
    out << "  \"method\": \"Slater-Jastrow VMC + Fixed-Node DMC (Ewald, UNR drift limiting, C2 cusp-exact Jastrow)\",\n";
    out << "  \"phase\": \"" << phase_str << "\",\n";
    out << "  \"N\": " << N << ",\n";
    out << "  \"omp_threads\": " << n_threads << ",\n";
    out << "  \"seed\": " << seed << ",\n";
    out << "  \"ewald_madelung_check_ha\": " << e_mad_check << ",\n";
    out << "  \"ewald_madelung_exact_ha\": -0.8959292556,\n";
    out << "  \"config\": {\n";
    out << "    \"opt_walkers\": " << opt_walkers << ", \"opt_steps\": " << opt_steps << ",\n";
    out << "    \"vmc_walkers\": " << vmc_walkers << ", \"vmc_equil\": " << vmc_equil << ", \"vmc_steps\": " << vmc_steps << ",\n";
    out << "    \"dmc_walkers\": " << dmc_walkers << ", \"dmc_equil\": " << dmc_equil << ", \"dmc_steps\": " << dmc_steps << "\n";
    out << "  },\n";
    out << "  \"results\": [\n";

    for (size_t ir = 0; ir < rs_vals.size(); ++ir) {
        double rs = rs_vals[ir];
        double vmc_step = is_crystal(phase) ? (0.12 * std::pow(rs, 0.75)) : (0.35 * std::pow(rs, 0.75));
        double tau1 = (tau_in > 0.0) ? tau_in : (0.04 * rs);
        double tau2 = (tau2_in > 0.0) ? tau2_in : (0.5 * tau1);

        SystemConfig cfg;
        double b_anti = 0.7 / std::sqrt(rs);
        double b_para = b_anti;
        double gamma = is_crystal(phase) ? (0.45 / std::pow(rs, 1.5)) : 0.0;
        cfg.setup(phase, N, rs, b_anti, b_para, gamma);

        double opt_e = 0.0;
        uint64_t rseed = seed + 10007ULL * (uint64_t)(ir + 1);
        optimize_params(cfg, opt_walkers, std::max(20, opt_steps / 2), opt_steps,
                        vmc_step, rseed, b_anti, b_para, gamma, opt_e);

        std::vector<Walker> eq_walkers;
        RunResult vmc_res = run_vmc(cfg, std::max(vmc_walkers, dmc_walkers), vmc_equil, vmc_steps,
                                    vmc_step, rseed + 101, &eq_walkers);

        std::vector<Walker> dmc_init1(eq_walkers.begin(), eq_walkers.begin() + std::min<int>((int)eq_walkers.size(), dmc_walkers));
        std::vector<Walker> dmc_init2 = dmc_init1;

        RunResult dmc1 = run_dmc(cfg, std::move(dmc_init1), dmc_walkers, dmc_equil, dmc_steps,
                                 tau1, vmc_res.e_per_e, rseed + 211);
        RunResult dmc2 = run_dmc(cfg, std::move(dmc_init2), dmc_walkers, dmc_equil, dmc_steps,
                                 tau2, vmc_res.e_per_e, rseed + 307);

        // Linear tau -> 0 extrapolation
        double e_extrap = 2.0 * dmc2.e_per_e - dmc1.e_per_e;
        double err_extrap = std::sqrt(4.0 * dmc2.err_per_e * dmc2.err_per_e + dmc1.err_per_e * dmc1.err_per_e);

        std::cout << "  r_s=" << rs
                  << " | b=(" << std::setprecision(4) << b_anti << "," << b_para << ") gamma=" << gamma
                  << " | VMC=" << std::setprecision(8) << vmc_res.e_per_e << "+/-" << vmc_res.err_per_e
                  << " | DMC(tau=" << tau1 << ")=" << dmc1.e_per_e << "+/-" << dmc1.err_per_e
                  << " | DMC(tau=" << tau2 << ")=" << dmc2.e_per_e << "+/-" << dmc2.err_per_e
                  << " | extrap=" << e_extrap << "+/-" << err_extrap << " Ha/e\n";

        out << "    {\n";
        out << "      \"rs\": " << rs << ",\n";
        out << "      \"L_bohr\": " << cfg.L << ",\n";
        out << "      \"params\": {\"b_anti\": " << b_anti << ", \"b_para\": " << b_para << ", \"gamma\": " << gamma << "},\n";
        out << "      \"vmc\": {\"e_ha\": " << vmc_res.e_per_e << ", \"err_ha\": " << vmc_res.err_per_e
            << ", \"e_ry\": " << (2.0 * vmc_res.e_per_e) << ", \"err_ry\": " << (2.0 * vmc_res.err_per_e)
            << ", \"var_ha2\": " << vmc_res.var_per_e << ", \"acc\": " << vmc_res.acc_rate << "},\n";
        out << "      \"dmc_tau1\": {\"tau\": " << tau1 << ", \"e_ha\": " << dmc1.e_per_e << ", \"err_ha\": " << dmc1.err_per_e
            << ", \"e_ry\": " << (2.0 * dmc1.e_per_e) << ", \"err_ry\": " << (2.0 * dmc1.err_per_e)
            << ", \"acc\": " << dmc1.acc_rate << ", \"avg_walkers\": " << dmc1.avg_walkers << "},\n";
        out << "      \"dmc_tau2\": {\"tau\": " << tau2 << ", \"e_ha\": " << dmc2.e_per_e << ", \"err_ha\": " << dmc2.err_per_e
            << ", \"e_ry\": " << (2.0 * dmc2.e_per_e) << ", \"err_ry\": " << (2.0 * dmc2.err_per_e)
            << ", \"acc\": " << dmc2.acc_rate << ", \"avg_walkers\": " << dmc2.avg_walkers << "},\n";
        out << "      \"dmc_tau0_extrap\": {\"e_ha\": " << e_extrap << ", \"err_ha\": " << err_extrap
            << ", \"e_ry\": " << (2.0 * e_extrap) << ", \"err_ry\": " << (2.0 * err_extrap) << "}\n";
        out << "    }" << (ir + 1 < rs_vals.size() ? "," : "") << "\n";
    }

    out << "  ]\n";
    out << "}\n";
    out.close();
    return 0;
}
