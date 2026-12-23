#include "special.hpp"
#include "validate.hpp"
#include <cmath>
#include <algorithm>
#include <limits>
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_sf_legendre.h>
#ifdef MIEPY_VALIDATE_GAUNT
#include <cassert>
#include <iostream>
#endif

using std::complex;
using namespace std::complex_literals;

double factorial(double n) {
    return std::tgamma(n+1);
}

// j_{n+1}(z)/j_n(z) from its continued fraction, evaluated using the modified Lentz method
template <typename T>
static T spherical_jn_ratio(int n, T z) {
    const double tiny = 1e-300;
    const double eps = std::numeric_limits<double>::epsilon();

    T f = double(2*n + 3)/z;
    T C = f;
    T D = 0;

    for (int i = 2; i < 100000; i++) {
        T b = double(2*n + 2*i + 1)/z;
        D = b - D;
        C = b - 1.0/C;
        if (std::abs(D) < tiny) D = tiny;
        if (std::abs(C) < tiny) C = tiny;
        D = 1.0/D;

        T delta = C*D;
        f *= delta;
        if (std::abs(delta - 1.0) < 2*eps)
            break;
    }

    return 1.0/f;
}

// j_n(z) for n >= 0 and T = double or complex<double>
//
// Upward recursion in n multiplies rounding errors by up to ~|y_n/j_n|, which diverges as z -> 0:
// it is only used where that factor is of order 1. Otherwise, j_n is the minimal solution of the
// recurrence and is obtained by recursing downward and normalizing with j_0 or j_1.
template <typename T>
static T spherical_jn_stable(int n, T z) {
    const double z_abs = std::abs(z);
    if (!std::isfinite(z_abs))
        return std::numeric_limits<double>::quiet_NaN();

    // leading term of the power series
    if (z_abs < 1e-8) {
        T jn = 1;
        for (int i = 1; i <= n; i++)
            jn *= z/double(2*i + 1);
        return jn;
    }

    const T j0 = std::sin(z)/z;
    if (n == 0)
        return j0;
    const T j1 = (j0 - std::cos(z))/z;

    const bool is_real = std::imag(z) == 0;
    if (n <= z_abs && (is_real || double(n)*n <= z_abs)) {
        T jn_2p = j0;
        T jn_p = j1;
        for (int i = 2; i <= n; i++) {
            T jn = double(2*i - 1)/z*jn_p - jn_2p;
            jn_2p = jn_p;
            jn_p = jn;
        }
        return jn_p;
    }

    // f_n = scale*j_n, recursing down to f_1 and f_0
    double scale = 1;
    T f_next = spherical_jn_ratio(n, z);
    T f = 1;
    for (int i = n; i > 0; i--) {
        T f_prev = double(2*i + 1)/z*f - f_next;
        f_next = f;
        f = f_prev;

        if (std::abs(f) > 1e200) {
            f *= 1e-200;
            f_next *= 1e-200;
            scale *= 1e-200;
        }
    }

    // near a zero of j_0, j_1 is the accurate normalization (and vice versa)
    if (std::abs(j0) >= std::abs(j1))
        return scale*(j0/f);
    return scale*(j1/f_next);
}

complex<double> spherical_jn(int n, complex<double> z, bool derivative) {
    require(n >= 0, "spherical_jn: n must be non-negative");

    if (!derivative)
        return spherical_jn_stable(n, z);
    if (n == 0)
        return -spherical_jn_stable(1, z);
    if (z == 0.0)
        return (n == 1) ? 1/3.0 : 0.0;
    return spherical_jn_stable(n-1, z) - double(n+1)/z*spherical_jn_stable(n, z);
}

// y_n is the dominant solution of the recurrence, so that upward recursion is stable
double spherical_yn(int n, double z, bool derivative) {
    require(n >= 0, "spherical_yn: n must be non-negative");

    if (derivative) {
        if (n == 0)
            return -spherical_yn(1, z);
        return spherical_yn(n-1, z) - (n+1)/z*spherical_yn(n, z);
    }

    if (z == 0)
        return -std::numeric_limits<double>::infinity();

    double yn_2p = -cos(z)/z;
    if (n == 0)
        return yn_2p;

    double yn_p = (yn_2p - sin(z))/z;
    for (int i = 2; i <= n; i++) {
        if (std::isinf(yn_p))
            return yn_p;
        double yn = (2*i - 1)/z*yn_p - yn_2p;
        yn_2p = yn_p;
        yn_p = yn;
    }

    return yn_p;
}

complex<double> spherical_hn(int n, double z, bool derivative) {
    require(n >= 0, "spherical_hn: n must be non-negative");

    if (!derivative)
        return complex<double>(spherical_jn_stable(n, z), spherical_yn(n, z));
    if (n == 0)
        return -spherical_hn(1, z);
    return spherical_hn(n-1, z) - (n+1)/z*spherical_hn(n, z);
}

ComplexArray spherical_hn_recursion(int nmax, double z) {
    //return complex<double>(gsl_sf_bessel_jl(n, z), gsl_sf_bessel_yl(n, z));
    double sin_z = sin(z);
    double cos_z = cos(z);
    Array jn(nmax+1);
    Array yn(nmax+1);

    jn(0) = sin_z/z;
    yn(0) = -cos_z/z;

    jn(1) = jn(0)/z + yn(0);
    yn(1) = yn(0)/z - jn(0);

    for (int i = 2; i <= nmax; i++) {
        jn(i) = (2*i - 1)/z*jn(i-1) - jn(i-2);

        yn(i) = (2*i - 1)/z*yn(i-1) - yn(i-2);
    }

    ComplexArray ret = jn + 1.0i*yn;
    return ret;
}


complex<double> spherical_hn_2(int n, double z, bool derivative) {
    return std::conj(spherical_hn(n, z, derivative));
}

double riccati_1(int n, double z, bool derivative) {
    require(n >= 0, "riccati_1: n must be non-negative");

    if (!derivative)
        return z*spherical_jn_stable(n, z);
    if (n == 0)
        return cos(z);
    return z*spherical_jn_stable(n-1, z) - n*spherical_jn_stable(n, z);
}

double riccati_2(int n, double z, bool derivative) {
    require(n >= 0, "riccati_2: n must be non-negative");

    if (n == 0)
        return derivative ? -sin(z) : cos(z);
    if (z == 0)
        return derivative ? -std::numeric_limits<double>::infinity() : std::numeric_limits<double>::infinity();
    if (!derivative)
        return -z*spherical_yn(n, z);
    return n*spherical_yn(n, z) - z*spherical_yn(n-1, z);
}

double riccati_3(int n, double z, bool derivative) {
    return riccati_2(n, z, derivative) - riccati_1(n, z, derivative);
}

// P_n^m for m >= 0 (without the Condon-Shortley phase), where cos_theta = z and sin_theta = sqrt(1 - z^2)
// If over_sin is true, compute P_n^m/sin(theta) for m >= 1, which is finite at the poles
static double legendre(int n, int m, double cos_theta, double sin_theta, bool over_sin=false) {
    if (m > n)
        return 0;

    double p_2p = 1;
    for (int i = 1; i <= m; i++) {
        p_2p *= 2*i - 1;
        if (!(over_sin && i == 1))
            p_2p *= sin_theta;
    }
    if (n == m)
        return p_2p;

    double p_p = (2*m + 1)*cos_theta*p_2p;
    for (int i = m + 2; i <= n; i++) {
        double p = ((2*i - 1)*cos_theta*p_p - (i + m - 1)*p_2p)/(i - m);
        p_2p = p_p;
        p_p = p;
    }

    return p_p;
}

// P_n^{-m}/P_n^m for m > 0
static double legendre_negative_factor(int n, int m) {
    return ((m % 2 == 0) ? 1 : -1)*factorial(n-m)/factorial(n+m);
}

double associated_legendre(int n, int m, double z, bool derivative) {
    require(n >= 0, "associated_legendre: n must be non-negative");

    if (!derivative) {
        if (abs(m) > n)
            return 0;
        if (!(std::abs(z) <= 1))
            return std::numeric_limits<double>::quiet_NaN();

        double leg = legendre(n, abs(m), z, sqrt((1 - z)*(1 + z)));
        return (m < 0) ? legendre_negative_factor(n, -m)*leg : leg;
    }
    // TODO: implement
    else {
        return 0;
    }
}

Array associated_legendre_recursion(int nmax, double z) {
    auto size = gsl_sf_legendre_array_n(nmax);
    double *result = new double[size];
    gsl_sf_legendre_array(GSL_SF_LEGENDRE_NONE, nmax, z, result);

    Array ret(nmax*(nmax+2) + 1);

    for (int n = 0; n <= nmax; n++) {
        for (int m = -n; m <= n; m++) {
            auto index = gsl_sf_legendre_array_index(n, abs(m));
            double leg = result[index];

            if (m < 0) {
                double factor = pow(-1, m)*factorial(n+m)/factorial(n-m);
                leg *= factor;
            }

            int idx = n*(n+2) - n + m;
            ret(idx) = leg;
        }
    }

    delete[] result;
    return ret;
}

// pi and tau are evaluated using expressions that remain finite and accurate near theta = 0 and PI,
// rather than dividing by sin(theta) or differentiating P_n^m(z) at z = +/-1
double pi_func(int n, int m, double theta) {
    require(n >= 0, "pi_func: n must be non-negative");

    if (m == 0 || abs(m) > n)
        return 0;

    double sin_theta = (theta == PI) ? 0 : sin(theta);
    double sign = (sin_theta < 0) ? -1 : 1;
    double ret = sign*m*legendre(n, abs(m), cos(theta), std::abs(sin_theta), true);
    return (m < 0) ? legendre_negative_factor(n, -m)*ret : ret;
}

double tau_func(int n, int m, double theta) {
    require(n >= 0, "tau_func: n must be non-negative");

    if (abs(m) > n)
        return 0;

    double z = cos(theta);
    double sin_theta = (theta == PI) ? 0 : sin(theta);
    double sign = (sin_theta < 0) ? -1 : 1;
    double s = std::abs(sin_theta);

    if (m == 0)
        return -sign*legendre(n, 1, z, s);

    int M = abs(m);
    double ret = sign*0.5*(double(n + M)*(n - M + 1)*legendre(n, M-1, z, s) - legendre(n, M+1, z, s));
    return (m < 0) ? legendre_negative_factor(n, M)*ret : ret;
}

double wigner_3j(int j1, int j2, int j3, int m1, int m2, int m3) {
    require(j1 >= 0 && j2 >= 0 && j3 >= 0, "wigner_3j: j1, j2, and j3 must be non-negative");
    return gsl_sf_coupling_3j(2*j1, 2*j2, 2*j3, 2*m1, 2*m2, 2*m3);
}

double a_func(int m, int n, int u, int v, int p) {
    double numerator   = factorial(n+m)*factorial(v+u)*factorial(p-m-u);
    double denominator = factorial(n-m)*factorial(v-u)*factorial(p+m+u);
    double factor = pow(-1, m+u)*(2*p+1)*sqrt(numerator/denominator);

    double w1 = wigner_3j(n, v, p, 0, 0, 0);
    double w2 = wigner_3j(n, v, p, m, u, -m-u);

    return factor*w1*w2;
}

double b_func(int m, int n, int u, int v, int p) {
    double numerator   = factorial(n+m)*factorial(v+u)*factorial(p-m-u+1);
    double denominator = factorial(n-m)*factorial(v-u)*factorial(p+m+u+1);
    double factor = pow(-1, m+u)*(2*p+3)*sqrt(numerator/denominator);

    double w1 = wigner_3j(n, v, p, 0, 0, 0);
    double w2 = wigner_3j(n, v, p+1, m, u, -m-u);

    return factor*w1*w2;
}

wigner_3j_batch_result wigner_3j_batch(int j2, int j3, int m1, int m2, int m3) {
    wigner_3j_batch_result result;

    if (m1 + m2 + m3 != 0) {
        result.jmin = 0;
        result.jmax = -1;
        return result;
    }

    result.jmin = std::max(abs(j2 - j3), abs(m1));
    result.jmax = j2 + j3;
    int size = result.jmax - result.jmin + 1;

    if (size <= 0) {
        return result;
    }

    result.values.resize(size);

    if (size <= 2) {
        for (int i = 0; i < size; i++) {
            result.values[i] = wigner_3j(result.jmin + i, j2, j3, m1, m2, m3);
        }
        return result;
    }

    // Seed with 2 GSL calls
    result.values[0] = wigner_3j(result.jmin, j2, j3, m1, m2, m3);
    result.values[1] = wigner_3j(result.jmin + 1, j2, j3, m1, m2, m3);

    // Forward recursion via Schulten-Gordon three-term recurrence
    // j*s(j+1)*f(j+1) + (2j+1)*t(j)*f(j) + (j+1)*s(j)*f(j-1) = 0
    // where s(j) = sqrt[(j^2-(j2-j3)^2) * ((j2+j3+1)^2-j^2) * (j^2-m1^2)]
    //       t(j) = -m1*(j2(j2+1)-j3(j3+1)) + (m3-m2)*j*(j+1)
    // => f(j+1) = [-(j+1)*s(j)*f(j-1) - (2j+1)*t(j)*f(j)] / [j*s(j+1)]
    int d23 = j2 - j3;
    int s23p1 = j2 + j3 + 1;
    double j2j3_term = double(j2) * (j2 + 1) - double(j3) * (j3 + 1);
    double m_diff = m3 - m2;

    for (int i = 1; i < size - 1; i++) {
        int j = result.jmin + i;
        double j_d = j;
        double jp1_d = j + 1.0;

        double sj_sq = (j_d * j_d - double(d23) * d23) * (double(s23p1) * s23p1 - j_d * j_d)
                     * (j_d * j_d - double(m1) * m1);
        double sj = sqrt(std::max(0.0, sj_sq));

        double sjp1_sq = (jp1_d * jp1_d - double(d23) * d23) * (double(s23p1) * s23p1 - jp1_d * jp1_d)
                       * (jp1_d * jp1_d - double(m1) * m1);
        double sjp1 = sqrt(std::max(0.0, sjp1_sq));

        double A_coeff = jp1_d * sj;
        double B_coeff = (2.0 * j + 1) * (-double(m1) * j2j3_term + m_diff * j_d * jp1_d);
        double C_coeff = j_d * sjp1;

        if (std::abs(C_coeff) < 1e-30) {
            result.values[i + 1] = wigner_3j(j + 1, j2, j3, m1, m2, m3);
        } else {
            result.values[i + 1] = (-A_coeff * result.values[i - 1] - B_coeff * result.values[i]) / C_coeff;
        }
    }

    return result;
}

gaunt_result gaunt_batch(int m, int n, int u, int v) {
    gaunt_result result;

    int qmax_A = std::min({n, v, (n + v - abs(m + u)) / 2});
    int qmax_B = std::min({n, v, (n + v + 1 - abs(m + u)) / 2});

    result.a_vals.resize(qmax_A + 1);
    result.b_vals.resize(qmax_B + 1);
    result.b_vals[0] = 0.0;

    // Batch compute the two Wigner 3j sequences using column permutation symmetry:
    // W3j(n,v,p, 0,0,0) = W3j(p,n,v, 0,0,0) — batch over p as first argument
    auto w3j_zero = wigner_3j_batch(n, v, 0, 0, 0);

    // W3j(n,v,p, m,u,-(m+u)) = W3j(p,n,v, -(m+u),m,u) — batch over p as first argument
    auto w3j_mu = wigner_3j_batch(n, v, -(m + u), m, u);

    // Precompute shared factorial terms
    double fac_nm = factorial(n + m);
    double fac_n_m = factorial(n - m);
    double fac_vu = factorial(v + u);
    double fac_v_u = factorial(v - u);
    double sign = pow(-1, m + u);

    // Compute a_func values
    for (int q = 0; q <= qmax_A; q++) {
        int p = n + v - 2 * q;
        double fac_ratio = fac_nm * fac_vu * factorial(p - m - u) / (fac_n_m * fac_v_u * factorial(p + m + u));
        double factor = sign * (2 * p + 1) * sqrt(fac_ratio);

        double w1 = w3j_zero.values[p - w3j_zero.jmin];
        double w2 = w3j_mu.values[p - w3j_mu.jmin];

        result.a_vals[q] = factor * w1 * w2;

#ifdef MIEPY_VALIDATE_GAUNT
        double ref = a_func(m, n, u, v, p);
        double abs_err = std::abs(result.a_vals[q] - ref);
        double max_mag = std::max(std::abs(ref), std::abs(result.a_vals[q]));
        double rel_err = (max_mag > 1e-12) ? abs_err / max_mag : 0.0;
        if (rel_err > 1e-8) {
            std::cerr << "gaunt_batch a_vals mismatch: m=" << m << " n=" << n << " u=" << u << " v=" << v
                      << " p=" << p << " batch=" << result.a_vals[q] << " ref=" << ref
                      << " abs_err=" << abs_err << " rel_err=" << rel_err << "\n";
            assert(false);
        }
#endif
    }

    // Compute b_func values
    for (int q = 1; q <= qmax_B; q++) {
        int p = n + v - 2 * q;
        double fac_ratio = fac_nm * fac_vu * factorial(p - m - u + 1) / (fac_n_m * fac_v_u * factorial(p + m + u + 1));
        double factor = sign * (2 * p + 3) * sqrt(fac_ratio);

        double w1 = w3j_zero.values[p - w3j_zero.jmin];
        double w2 = w3j_mu.values[(p + 1) - w3j_mu.jmin];

        result.b_vals[q] = factor * w1 * w2;

#ifdef MIEPY_VALIDATE_GAUNT
        double ref = b_func(m, n, u, v, p);
        double abs_err = std::abs(result.b_vals[q] - ref);
        double max_mag = std::max(std::abs(ref), std::abs(result.b_vals[q]));
        double rel_err = (max_mag > 1e-12) ? abs_err / max_mag : 0.0;
        if (rel_err > 1e-8) {
            std::cerr << "gaunt_batch b_vals mismatch: m=" << m << " n=" << n << " u=" << u << " v=" << v
                      << " p=" << p << " batch=" << result.b_vals[q] << " ref=" << ref
                      << " abs_err=" << abs_err << " rel_err=" << rel_err << "\n";
            assert(false);
        }
#endif
    }

    return result;
}
