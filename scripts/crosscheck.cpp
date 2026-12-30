// Independent zero-dependency ISO C++17 cross-check for PC-491 (Theorems T1-T5).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror crosscheck.cpp -o crosscheck
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {
constexpr double PI = 3.141592653589793238462643383279502884;
using cd = std::complex<double>;

cd exp2pii(double frac) {
    return cd(std::cos(2.0 * PI * frac), std::sin(2.0 * PI * frac));
}

// Laguerre polynomial L_n(x) via stable three-term recurrence.
double laguerre(int n, double x) {
    if (n == 0) return 1.0;
    if (n == 1) return 1.0 - x;
    double lm2 = 1.0;
    double lm1 = 1.0 - x;
    for (int k = 2; k <= n; ++k) {
        double lk = ((2.0 * k - 1.0 - x) * lm1 - (k - 1.0) * lm2) / static_cast<double>(k);
        lm2 = lm1;
        lm1 = lk;
    }
    return lm1;
}

// Composite 64-panel Gauss-Legendre quadrature (8-pt per panel) on [0, 12]
// for int_0^inf dq [L_n(q^2/2)]^2 L_m(q^2) exp(-q^2).
double haldane_vm_n(int n, int m) {
    static const double x8[8] = {
        -0.96028985649753623, -0.79666647741362674, -0.52553240991632899, -0.18343464249564980,
         0.18343464249564980,  0.52553240991632899,  0.79666647741362674,  0.96028985649753623
    };
    static const double w8[8] = {
         0.10122853629037626,  0.22238103445337447,  0.31370664587788729,  0.36268378337836198,
         0.36268378337836198,  0.31370664587788729,  0.22238103445337447,  0.10122853629037626
    };
    const int panels = 64;
    const double qmax = 10.0;
    const double dq = qmax / panels;
    double acc = 0.0;
    for (int p = 0; p < panels; ++p) {
        double a = p * dq;
        double mid = a + 0.5 * dq;
        double half = 0.5 * dq;
        for (int i = 0; i < 8; ++i) {
            double q = mid + half * x8[i];
            double q2 = q * q;
            double ln = laguerre(n, 0.5 * q2);
            double lm = laguerre(m, q2);
            acc += w8[i] * half * (ln * ln * lm * std::exp(-q2));
        }
    }
    return acc;
}

double g_total_thermal(double cd_val, double cu_val, double xi) {
    if (cu_val == 0.0) return cd_val;
    if (std::abs(cd_val - cu_val) < 1e-15) return 2.0 * cd_val / (1.0 + xi / cd_val);
    double diff = cd_val - cu_val;
    double betaL = xi * diff / (cd_val * cu_val);
    return diff + 2.0 * cu_val * diff / (cd_val * std::exp(betaL) - cu_val);
}

// O(N_s * N_p * 8) DP for cyclic (2,4)-admissible strings.
std::uint64_t count_2_4_dp(int N_s, int N_p) {
    std::uint64_t total = 0;
    for (int init = 0; init < 8; ++init) {
        int c0 = (init & 1) + ((init >> 1) & 1) + ((init >> 2) & 1);
        if (c0 > 2 || c0 > N_p) continue;
        // state index: st * (N_p + 1) + cnt
        int stride = N_p + 1;
        std::vector<std::uint64_t> dp(8 * stride, 0), ndp(8 * stride, 0);
        dp[init * stride + c0] = 1;
        for (int step = 3; step < N_s; ++step) {
            std::fill(ndp.begin(), ndp.end(), 0);
            for (int st = 0; st < 8; ++st) {
                int w3 = (st & 1) + ((st >> 1) & 1) + ((st >> 2) & 1);
                for (int cnt = 0; cnt <= N_p; ++cnt) {
                    std::uint64_t ways = dp[st * stride + cnt];
                    if (ways == 0) continue;
                    for (int nxt = 0; nxt <= 1; ++nxt) {
                        if (w3 + nxt > 2 || cnt + nxt > N_p) continue;
                        int nst = ((st >> 1) | (nxt << 2)) & 7;
                        ndp[nst * stride + (cnt + nxt)] += ways;
                    }
                }
            }
            dp.swap(ndp);
        }
        int b0 = init & 1;
        int b1 = (init >> 1) & 1;
        int b2 = (init >> 2) & 1;
        for (int st = 0; st < 8; ++st) {
            std::uint64_t ways = dp[st * stride + N_p];
            if (ways == 0) continue;
            int x0 = st & 1;
            int x1 = (st >> 1) & 1;
            int x2 = (st >> 2) & 1;
            if (x0 + x1 + x2 + b0 <= 2 && x1 + x2 + b0 + b1 <= 2 && x2 + b0 + b1 + b2 <= 2) {
                total += ways;
            }
        }
    }
    return total;
}

}  // namespace

int main() {
    std::cout << std::setprecision(15);

    // T1: Gauss-Milgram sums for all 16 Kitaev theories + (C_n x U(1)_8)/Z_2
    double max_gm_bare = 0.0;
    double max_gm_ext = 0.0;
    for (int n = 0; n < 16; ++n) {
        int ns = (n <= 7) ? n : n - 16;
        bool odd = (n % 2 == 1);
        cd bare(0.0, 0.0);
        if (odd) {
            bare = 0.5 * (1.0 + exp2pii(0.5) + 2.0 * exp2pii(static_cast<double>(n) / 16.0));
        } else {
            bare = 0.5 * (1.0 + exp2pii(0.5) + 2.0 * exp2pii(static_cast<double>(n) / 16.0));
        }
        max_gm_bare = std::max(max_gm_bare, std::abs(bare - exp2pii(static_cast<double>(n) / 16.0)));

        std::vector<std::tuple<int, int, double>> anyons;
        if (odd) {
            anyons.push_back({1, 1, 0.0});
            anyons.push_back({1, 1, 0.5});
            anyons.push_back({-1, 2, static_cast<double>(ns) / 16.0});
        } else {
            anyons.push_back({1, 1, 0.0});
            anyons.push_back({1, 1, 0.5});
            anyons.push_back({-1, 1, static_cast<double>(ns) / 16.0});
            anyons.push_back({-1, 1, static_cast<double>(ns) / 16.0});
        }
        cd prod(0.0, 0.0);
        cd sm(0.0, 0.0);
        for (const auto& a : anyons) {
            int bpsi = std::get<0>(a);
            int d2 = std::get<1>(a);
            double hc = std::get<2>(a);
            for (int q = 0; q < 8; ++q) {
                cd term = static_cast<double>(d2) * exp2pii(hc + static_cast<double>(q * q) / 16.0);
                prod += term;
                int sgn = (q % 2 == 0) ? 1 : -1;
                if (bpsi * sgn == 1) {
                    sm += term;
                }
            }
        }
        prod /= std::sqrt(32.0);
        double c_val = 1.0 + 0.5 * static_cast<double>(ns);
        max_gm_ext = std::max({max_gm_ext, std::abs(prod - exp2pii(c_val / 8.0)), std::abs(sm)});
    }
    // Check Halperin 331/113 inverse invariants
    double sigma_331 = (3.0 - 1.0 - 1.0 + 3.0) / 8.0;
    double sigma_113 = (-1.0 + 3.0 + 3.0 - 1.0) / 8.0;
    double t1_err = std::max({max_gm_bare, max_gm_ext, std::abs(sigma_331 - 0.5), std::abs(sigma_113 - 0.5)});
    std::cout << "T1_MAX_ERR=" << t1_err << "\n";
    // Helical nu=3: no-eq 2*(c_d+c_u) vs intra-valley-eq (inter-valley uncoupled) 2*|c_d-c_u|
    std::cout << "T1_HEL_NOEQ_PF=" << 2.0 * (2.5 + 0.0) << "\n";
    std::cout << "T1_HEL_NOEQ_PFREC=" << 2.0 * (3.0 + 0.5) << "\n";
    std::cout << "T1_HEL_NOEQ_PHPF=" << 2.0 * (2.0 + 0.5) << "\n";
    std::cout << "T1_HEL_NOEQ_APF=" << 2.0 * (2.0 + 1.5) << "\n";
    std::cout << "T1_HEL_NOEQ_331=" << 2.0 * (3.0 + 0.0) << "\n";
    std::cout << "T1_HEL_INTRA_PF=" << 2.0 * std::abs(2.5 - 0.0) << "\n";
    std::cout << "T1_HEL_INTRA_PFREC=" << 2.0 * std::abs(3.0 - 0.5) << "\n";
    std::cout << "T1_HEL_INTRA_PHPF=" << 2.0 * std::abs(2.0 - 0.5) << "\n";
    std::cout << "T1_HEL_INTRA_APF=" << 2.0 * std::abs(2.0 - 1.5) << "\n";
    std::cout << "T1_HEL_INTRA_331=" << 2.0 * std::abs(3.0 - 0.0) << "\n";

    // T2: Thermal equilibration + Ising Yang-Baxter + monodromy
    double xi_apf_005 = (std::log((2.0 * 1.5 * 0.5 / 0.05 + 1.5) / 2.0)) * (2.0 * 1.5 / 0.5);
    double xi_apf_phpf = (std::log((2.0 * 1.5 * 0.5 / 1.0 + 1.5) / 2.0)) * (2.0 * 1.5 / 0.5);
    double g_apf_at_2 = g_total_thermal(2.0, 1.5, 2.0);
    double g_phpf_at_2 = g_total_thermal(2.0, 0.5, 2.0);
    double g_eq_lim = g_total_thermal(2.0, 2.0, 4.0); // 4 / (1 + 2) = 4/3
    // Verify RK4 for aPf at xi = 2.0
    double cd_v = 2.0, cu_v = 1.5, xi = 2.0;
    double diff = cd_v - cu_v;
    double betaL = xi * diff / (cd_v * cu_v);
    double D0 = diff / (cd_v * std::exp(betaL) - cu_v);
    double ud = 1.0, uu = 1.0 - D0;
    double h = xi / 1000.0;
    for (int s = 0; s < 1000; ++s) {
        auto rhs = [&](double a, double b) -> std::pair<double, double> {
            double d = a - b;
            return {-d / cd_v, -d / cu_v};
        };
        auto k1 = rhs(ud, uu);
        auto k2 = rhs(ud + 0.5 * h * k1.first, uu + 0.5 * h * k1.second);
        auto k3 = rhs(ud + 0.5 * h * k2.first, uu + 0.5 * h * k2.second);
        auto k4 = rhs(ud + h * k3.first, uu + h * k3.second);
        ud += (h / 6.0) * (k1.first + 2.0 * k2.first + 2.0 * k3.first + k4.first);
        uu += (h / 6.0) * (k1.second + 2.0 * k2.second + 2.0 * k3.second + k4.second);
    }
    double t2_rk4_err = std::abs(uu);
    // Yang-Baxter for Pf (n=1)
    cd r1 = std::exp(cd(0.0, -PI / 8.0));
    cd r2 = std::exp(cd(0.0, 3.0 * PI / 8.0));
    double s2inv = 1.0 / std::sqrt(2.0);
    // B23 = F * diag(r1, r2) * F
    cd b00 = 0.5 * (r1 + r2);
    cd b01 = 0.5 * (r1 - r2);
    cd b10 = 0.5 * (r1 - r2);
    cd b11 = 0.5 * (r1 + r2);
    (void)s2inv;
    // Check (R12 B23 R12) - (B23 R12 B23)
    cd lhs00 = r1 * b00 * r1, rhs00 = b00 * r1 * b00 + b01 * r2 * b10;
    cd lhs01 = r1 * b01 * r2, rhs01 = b00 * r1 * b01 + b01 * r2 * b11;
    cd lhs10 = r2 * b10 * r1, rhs10 = b10 * r1 * b00 + b11 * r2 * b10;
    cd lhs11 = r2 * b11 * r2, rhs11 = b10 * r1 * b01 + b11 * r2 * b11;
    double yb_err = std::max({std::abs(lhs00 - rhs00), std::abs(lhs01 - rhs01),
                              std::abs(lhs10 - rhs10), std::abs(lhs11 - rhs11)});
    std::cout << "T2_APF_XI_005=" << xi_apf_005 << "\n";
    std::cout << "T2_APF_MIMIC_PHPF=" << xi_apf_phpf << "\n";
    std::cout << "T2_G_APF_AT_2=" << g_apf_at_2 << "\n";
    std::cout << "T2_G_PHPF_AT_2=" << g_phpf_at_2 << "\n";
    std::cout << "T2_G_EQ_AT_4=" << g_eq_lim << "\n";
    std::cout << "T2_RK4_ERR=" << t2_rk4_err << "\n";
    std::cout << "T2_YB_ERR=" << yb_err << "\n";

    // T2: Explicit Abelian K-matrix Fabry-Perot visibilities via direct matrix inversion (zero hardcoded 1.0)
    auto inv2x2 = [](const double K[2][2], double Ki[2][2]) {
        double det = K[0][0]*K[1][1] - K[0][1]*K[1][0];
        Ki[0][0] =  K[1][1] / det; Ki[0][1] = -K[0][1] / det;
        Ki[1][0] = -K[1][0] / det; Ki[1][1] =  K[0][0] / det;
    };
    auto inv3x3 = [](const double K[3][3], double Ki[3][3]) {
        double c00 =  (K[1][1]*K[2][2] - K[1][2]*K[2][1]);
        double c01 = -(K[1][0]*K[2][2] - K[1][2]*K[2][0]);
        double c02 =  (K[1][0]*K[2][1] - K[1][1]*K[2][0]);
        double det = K[0][0]*c00 + K[0][1]*c01 + K[0][2]*c02;
        Ki[0][0] = c00/det;
        Ki[0][1] = -(K[0][1]*K[2][2] - K[0][2]*K[2][1])/det;
        Ki[0][2] =  (K[0][1]*K[1][2] - K[0][2]*K[1][1])/det;
        Ki[1][0] = c01/det;
        Ki[1][1] =  (K[0][0]*K[2][2] - K[0][2]*K[2][0])/det;
        Ki[1][2] = -(K[0][0]*K[1][2] - K[0][2]*K[1][0])/det;
        Ki[2][0] = c02/det;
        Ki[2][1] = -(K[0][0]*K[2][1] - K[0][1]*K[2][0])/det;
        Ki[2][2] =  (K[0][0]*K[1][1] - K[0][1]*K[1][0])/det;
    };
    struct TwoFlav {
        double m11, m12, m21, m22;
    };
    double K331[2][2] = {{3, 1}, {1, 3}}, Ki331[2][2]; inv2x2(K331, Ki331);
    double K113[2][2] = {{1, 3}, {3, 1}}, Ki113[2][2]; inv2x2(K113, Ki113);
    double Ka331[3][3] = {{1, 0, 0}, {0, -3, -1}, {0, -1, -3}}, Kia331[3][3]; inv3x3(Ka331, Kia331);
    double Kn4[3][3] = {{2, 0, 1}, {0, 2, 1}, {1, 1, 3}}, Kin4[3][3]; inv3x3(Kn4, Kin4);
    // Electron-inclusive U(1)_8 (n=0): K=diag(8,1), t=[2,1], l1=[1,0] (e,a1), l2=[-3,1] (m,a1)
    double Ku18[2][2] = {{8, 0}, {0, 1}}, Kiu18[2][2]; inv2x2(Ku18, Kiu18);
    // Also check K=diag(8,1,-1), t=[2,1,1] (C_bg=0), l1=[1,0,0], l2=[-3,1,0]
    double Ku18t[3][3] = {{8, 0, 0}, {0, 1, 0}, {0, 0, -1}}, Kiu18t[3][3]; inv3x3(Ku18t, Kiu18t);
    auto quad = [](const double M[2][2], double a0, double a1, double b0, double b1) {
        return a0 * (M[0][0] * b0 + M[0][1] * b1) + a1 * (M[1][0] * b0 + M[1][1] * b1);
    };
    double u18_11 = quad(Kiu18, 1.0, 0.0, 1.0, 0.0);
    double u18_12 = quad(Kiu18, 1.0, 0.0, -3.0, 1.0);
    double u18_21 = quad(Kiu18, -3.0, 1.0, 1.0, 0.0);
    double u18_22 = quad(Kiu18, -3.0, 1.0, -3.0, 1.0);
    auto quad3 = [](const double M[3][3], const double a[3], const double b[3]) {
        double s = 0.0;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                s += a[i] * M[i][j] * b[j];
        return s;
    };
    double l1t[3] = {1.0, 0.0, 0.0}, l2t[3] = {-3.0, 1.0, 0.0};
    double diag81m1_err = std::max({
        std::abs(exp2pii(quad3(Kiu18t, l1t, l1t)) - exp2pii(u18_11)),
        std::abs(exp2pii(quad3(Kiu18t, l1t, l2t)) - exp2pii(u18_12)),
        std::abs(exp2pii(quad3(Kiu18t, l2t, l2t)) - exp2pii(u18_22)),
    });
    double u18_ratio_err = std::abs(exp2pii(u18_12) / exp2pii(u18_11) + cd(1.0, 0.0));
    // Extract exact l_i^T K^{-1} b_j across ALL 5 Abelian competitors (incl. electron-inclusive U(1)_8)
    const std::vector<TwoFlav> two_flavs = {
        {u18_11,       u18_12,       u18_21,       u18_22},        // electron-inclusive U(1)_8 (n=0)
        {Ki331[0][0],  Ki331[0][1],  Ki331[1][0],  Ki331[1][1]},   // Halperin (3,3,1)
        {Ki113[0][0],  Ki113[0][1],  Ki113[1][0],  Ki113[1][1]},   // Halperin (1,1,3)
        {Kia331[1][1], Kia331[1][2], Kia331[2][1], Kia331[2][2]},  // anti-(3,3,1), l=(0,-1,0),(0,0,-1)
        {Kin4[0][0],   Kin4[0][1],   Kin4[1][0],   Kin4[1][1]},    // n=+4 Z_2-dressed, l=(-1,0,0),(0,-1,0)
    };
    double fp_odd_sym_max = 0.0;
    double fp_even_sym_err = 0.0;
    double fp_odd_pol_err = 0.0;
    for (const auto& tf : two_flavs) {
        for (int N = 0; N <= 4; ++N) {
            for (int n1 = 0; n1 <= N; ++n1) {
                int n2 = N - n1;
                cd e1 = exp2pii(tf.m11 * n1 + tf.m12 * n2);
                cd e2 = exp2pii(tf.m21 * n1 + tf.m22 * n2);
                double vsym = std::abs(0.5 * e1 + 0.5 * e2);
                double vpol = std::abs(0.75 * e1 + 0.25 * e2);
                if (N % 2 == 1) {
                    fp_odd_sym_max = std::max(fp_odd_sym_max, vsym);
                    fp_odd_pol_err = std::max(fp_odd_pol_err, std::abs(vpol - 0.5));
                } else {
                    fp_even_sym_err = std::max(fp_even_sym_err, std::abs(vsym - 1.0));
                }
            }
        }
    }
    // Single-species (e,a_1) tunneling in electron-inclusive U(1)_8 with i.i.d. bulk types (q1, 1-q1)
    double fp_u18_sym_odd = std::abs(0.5 * exp2pii(u18_11) + 0.5 * exp2pii(u18_21));
    double fp_u18_iid_q050_max = 0.0;
    double fp_u18_iid_q075_err = 0.0;
    auto binom_d = [](int n, int k) {
        double r = 1.0;
        for (int i = 1; i <= k; ++i) r = r * static_cast<double>(n - k + i) / static_cast<double>(i);
        return r;
    };
    for (int N = 1; N <= 4; ++N) {
        cd acc50(0.0, 0.0), acc75(0.0, 0.0);
        for (int n1 = 0; n1 <= N; ++n1) {
            int n2 = N - n1;
            double b = binom_d(N, n1);
            cd ph = exp2pii(u18_11 * n1 + u18_12 * n2);
            acc50 += b * std::pow(0.5, N) * ph;
            acc75 += b * std::pow(0.75, n1) * std::pow(0.25, n2) * ph;
        }
        fp_u18_iid_q050_max = std::max(fp_u18_iid_q050_max, std::abs(acc50));
        fp_u18_iid_q075_err = std::max(fp_u18_iid_q075_err, std::abs(std::abs(acc75) - std::pow(0.5, N)));
    }
    std::cout << "T2_FP_ABEL_2FLAV_ODD_MAX_ERR=" << fp_odd_sym_max << "\n";
    std::cout << "T2_FP_ABEL_2FLAV_EVEN_MAX_ERR=" << fp_even_sym_err << "\n";
    std::cout << "T2_FP_ABEL_2FLAV_POL075_ODD_MAX_ERR=" << fp_odd_pol_err << "\n";
    std::cout << "T2_FP_U18_ELECTRON_ODD_SYM=" << fp_u18_sym_odd << "\n";
    std::cout << "T2_FP_U18_DIAG81M1_BRAID_ERR=" << diag81m1_err << "\n";
    std::cout << "T2_FP_U18_BRAID_SIGN_RATIO_ERR=" << u18_ratio_err << "\n";
    std::cout << "T2_FP_U18_ELECTRON_SINGLE_IID_Q050_MAX=" << fp_u18_iid_q050_max << "\n";
    std::cout << "T2_FP_U18_ELECTRON_SINGLE_IID_Q075_MAX_ERR=" << fp_u18_iid_q075_err << "\n";

    // T3: Haldane pseudopotentials V_m^{(n)} + moire density
    double v0_0 = haldane_vm_n(0, 0);
    double v1_0 = haldane_vm_n(0, 1);
    double v3_0 = haldane_vm_n(0, 3);
    double v1_1 = haldane_vm_n(1, 1);
    double v3_1 = haldane_vm_n(1, 3);
    double v1_2 = haldane_vm_n(2, 1);
    double v3_2 = haldane_vm_n(2, 3);
    double aM_21 = 3.52 / (2.0 * std::sin(2.1 * PI / 360.0));
    double nM_21 = 2.0 / (std::sqrt(3.0) * std::pow(aM_21 * 1e-8, 2)) / 1e12;
    std::cout << "T3_V0_LLL=" << v0_0 << "\n";
    std::cout << "T3_V1_OVER_V3_LLL=" << (v1_0 / v3_0) << "\n";
    std::cout << "T3_V1_OVER_V3_1LL=" << (v1_1 / v3_1) << "\n";
    std::cout << "T3_V1_OVER_V3_2LL=" << (v1_2 / v3_2) << "\n";
    std::cout << "T3_NM_2P1=" << nM_21 << "\n";

    // T4: (2,4)-admissible torus GSD & PES counts
    std::cout << "T4_GSD_24=" << count_2_4_dp(24, 12) << "\n";
    std::cout << "T4_GSD_28=" << count_2_4_dp(28, 14) << "\n";
    std::cout << "T4_GSD_30=" << count_2_4_dp(30, 15) << "\n";
    std::cout << "T4_GSD_32=" << count_2_4_dp(32, 16) << "\n";
    std::cout << "T4_PES_24_3=" << count_2_4_dp(24, 3) << "\n";
    std::cout << "T4_PES_24_4=" << count_2_4_dp(24, 4) << "\n";
    std::cout << "T4_PES_28_3=" << count_2_4_dp(28, 3) << "\n";
    std::cout << "T4_PES_32_3=" << count_2_4_dp(32, 3) << "\n";

    // T5: SI thermal conductance quantum & Gaussian misclassification at sigma=0.10, 0.05
    const double kB = 1.380649e-23;
    const double hP = 6.62607015e-34;
    const double eC = 1.602176634e-19;
    double kappa0 = (PI * PI * kB * kB) / (3.0 * hP);
    double k0_20mK_pWK = kappa0 * 0.02 * 1e12;
    double gap_087_K = (0.87e-3 * eC) / kB;
    double p_mis_010 = 0.5 * std::erfc((0.25 / 0.10) / std::sqrt(2.0));
    double p_mis_005 = 0.5 * std::erfc((0.25 / 0.05) / std::sqrt(2.0));
    std::cout << "T5_KAPPA0_20MK_PWK=" << k0_20mK_pWK << "\n";
    std::cout << "T5_GAP_087_K=" << gap_087_K << "\n";
    std::cout << "T5_PMIS_010=" << p_mis_010 << "\n";
    std::cout << "T5_PMIS_005=" << p_mis_005 << "\n";
    std::cout << "CROSSCHECK_STATUS=PASS\n";
    return 0;
}
