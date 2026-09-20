#pragma once
// Closed-form hydrogenic wavefunctions in atomic units (Z = 1, a0 = 1).
// ψ_nlm = R_nl(r) Y_lm(θ, φ)
// R_nl uses associated Laguerre L_{n-l-1}^{2l+1}; angular part is spherical harmonics.
// Real orbitals use the standard chemistry combinations (px, py, pz, …).

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace hydro {

constexpr double kPi = 3.1415926535897932384626433832795;
constexpr int kNMax = 3;  // v1 UI / sampling range

inline double factorial(int n) {
  if (n <= 1) return 1.0;
  double f = 1.0;
  for (int i = 2; i <= n; ++i) f *= static_cast<double>(i);
  return f;
}

// Associated Laguerre L_k^α(x) via recurrence.
inline double laguerre(int k, int alpha, double x) {
  if (k <= 0) return 1.0;
  if (k == 1) return 1.0 + static_cast<double>(alpha) - x;
  double Lkm2 = 1.0;
  double Lkm1 = 1.0 + static_cast<double>(alpha) - x;
  for (int i = 1; i < k; ++i) {
    const double L =
        ((2.0 * i + 1.0 + alpha - x) * Lkm1 - (i + alpha) * Lkm2) / (i + 1.0);
    Lkm2 = Lkm1;
    Lkm1 = L;
  }
  return Lkm1;
}

// Associated Legendre P_l^m(x), m >= 0, Condon–Shortley phase.
inline double assoc_legendre(int l, int m, double x) {
  if (m < 0 || l < m) return 0.0;
  double pmm = 1.0;
  if (m > 0) {
    const double somx2 = std::sqrt(std::max(0.0, 1.0 - x * x));
    double odd = 1.0;
    for (int i = 1; i <= m; ++i) {
      pmm *= -odd * somx2;
      odd += 2.0;
    }
  }
  if (l == m) return pmm;
  double pmmp1 = x * (2.0 * m + 1.0) * pmm;
  if (l == m + 1) return pmmp1;
  double pll = 0.0;
  for (int ll = m + 2; ll <= l; ++ll) {
    pll = ((2.0 * ll - 1.0) * x * pmmp1 - (ll + m - 1.0) * pmm) / (ll - m);
    pmm = pmmp1;
    pmmp1 = pll;
  }
  return pll;
}

inline bool valid_nlm(int n, int l, int m) {
  return n >= 1 && n <= 8 && l >= 0 && l < n && m >= -l && m <= l;
}

// Mean radius ⟨r⟩_{nl} = [3n² − l(l+1)] / 2  (Z = 1, a.u.)
inline double expect_r(int n, int l) {
  return 0.5 * (3.0 * n * n - l * (l + 1.0));
}

inline double rmax_for(int n, int l) {
  return 3.2 * expect_r(n, l) + 2.0;
}

// E_n = −1 / (2 n²) Hartree  (∝ −1/n²)
inline double energy_hartree(int n) {
  if (n < 1) return 0.0;
  return -0.5 / (static_cast<double>(n) * n);
}

inline double energy_eV(int n) {
  return energy_hartree(n) * 27.211386245988;
}

inline double radial_R(int n, int l, double r) {
  if (!valid_nlm(n, l, 0) || r < 0.0) return 0.0;
  const double rho = 2.0 * r / static_cast<double>(n);
  const double N = std::sqrt(std::pow(2.0 / n, 3.0) * factorial(n - l - 1) /
                             (2.0 * n * factorial(n + l)));
  const double rho_l = (l == 0) ? 1.0 : std::pow(rho, l);
  return N * std::exp(-0.5 * rho) * rho_l * laguerre(n - l - 1, 2 * l + 1, rho);
}

// Real spherical harmonics, chemistry convention (positive cartesian forms).
// m encoding: 0 → z-aligned; +|m| cosine (x, xz, x²−y²); −|m| sine (y, yz, xy).
inline double ylm_real(int l, int m, double x, double y, double z, double r) {
  const double inv_sqrt_pi = 1.0 / std::sqrt(kPi);
  if (l == 0) return 0.5 * inv_sqrt_pi;
  if (r < 1e-18) return 0.0;
  const double ir = 1.0 / r;
  const double nx = x * ir;
  const double ny = y * ir;
  const double nz = z * ir;
  if (l == 1) {
    const double a = std::sqrt(3.0 / (4.0 * kPi));
    if (m == 0) return a * nz;
    if (m == 1) return a * nx;
    if (m == -1) return a * ny;
  }
  if (l == 2) {
    if (m == 0) return std::sqrt(5.0 / (16.0 * kPi)) * (3.0 * nz * nz - 1.0);
    if (m == 1) return std::sqrt(15.0 / (4.0 * kPi)) * nx * nz;
    if (m == -1) return std::sqrt(15.0 / (4.0 * kPi)) * ny * nz;
    if (m == 2) return std::sqrt(15.0 / (16.0 * kPi)) * (nx * nx - ny * ny);
    if (m == -2) return std::sqrt(15.0 / (4.0 * kPi)) * nx * ny;
  }
  return 0.0;
}

inline void ylm_complex(int l, int m, double x, double y, double z, double r,
                        double* re, double* im) {
  if (l == 0) {
    *re = 0.5 / std::sqrt(kPi);
    *im = 0.0;
    return;
  }
  if (r < 1e-18) {
    *re = 0.0;
    *im = 0.0;
    return;
  }
  const int am = m < 0 ? -m : m;
  const double ct = z / r;
  const double phi = std::atan2(y, x);
  const double P = assoc_legendre(l, am, ct);
  const double N = std::sqrt((2.0 * l + 1.0) / (4.0 * kPi) * factorial(l - am) /
                             factorial(l + am));
  const double mag = N * P;
  const double Re_pos = mag * std::cos(am * phi);
  const double Im_pos = mag * std::sin(am * phi);
  if (m >= 0) {
    *re = Re_pos;
    *im = Im_pos;
  } else {
    const double sign = (am % 2) ? -1.0 : 1.0;  // (−1)^|m|
    *re = sign * Re_pos;
    *im = -sign * Im_pos;
  }
}

struct Psi {
  double re;
  double im;
};

inline Psi psi_at(int n, int l, int m, int real_mode, double x, double y,
                  double z) {
  Psi out{0.0, 0.0};
  if (!valid_nlm(n, l, m)) return out;
  const double r = std::sqrt(x * x + y * y + z * z);
  const double R = radial_R(n, l, r);
  if (real_mode) {
    out.re = R * ylm_real(l, m, x, y, z, r);
    out.im = 0.0;
  } else {
    double yr = 0.0, yi = 0.0;
    ylm_complex(l, m, x, y, z, r, &yr, &yi);
    out.re = R * yr;
    out.im = R * yi;
  }
  return out;
}

inline double psi2_at(int n, int l, int m, int real_mode, double x, double y,
                      double z) {
  const Psi p = psi_at(n, l, m, real_mode, x, y, z);
  return p.re * p.re + p.im * p.im;
}

inline double abs_psi_at(int n, int l, int m, int real_mode, double x, double y,
                         double z) {
  return std::sqrt(psi2_at(n, l, m, real_mode, x, y, z));
}

// ---------------------------------------------------------------------------
// H₂ LCAO-MO illustration (not full CI / not the exact two-electron H₂
// wavefunction). One-electron MOs from 1s atomic orbitals on nuclei A, B.
//
// Nuclei on z: A at (0,0,−R/2), B at (0,0,+R/2).
//   σ_g  bonding     = (ψ_A + ψ_B) / √(2(1+S))
//   σ_u* antibonding = (ψ_A − ψ_B) / √(2(1−S))
// Overlap S = ⟨1s_A|1s_B⟩ = e^{−R}(1 + R + R²/3)  (analytic, Z = 1).
// Experimental H₂ bond length ≈ 1.40 a₀ (0.74 Å).
// ---------------------------------------------------------------------------

constexpr double kH2Req = 1.40;   // a₀, near experimental equilibrium
constexpr double kH2Rfar = 7.50;  // a₀, well-separated 1s clouds

inline double ao_1s(double x, double y, double z) {
  return psi_at(1, 0, 0, 1, x, y, z).re;
}

// Analytic 1s–1s overlap on Z = 1 hydrogen.
inline double h2_overlap_1s(double R) {
  R = std::fabs(R);
  if (R < 1e-12) return 1.0;
  return std::exp(-R) * (1.0 + R + R * R / 3.0);
}

inline double h2_rmax_for(double R) {
  return 0.5 * std::fabs(R) + rmax_for(1, 0);
}

// bonding != 0 → σ_g; bonding == 0 → σ_u*.
inline Psi h2_mo_at(double R, int bonding, double x, double y, double z) {
  const double half = 0.5 * R;
  const double a = ao_1s(x, y, z + half);  // A at z = −R/2
  const double b = ao_1s(x, y, z - half);  // B at z = +R/2
  const double S = h2_overlap_1s(R);
  const double den = bonding ? (1.0 + S) : (1.0 - S);
  const double nrm = 1.0 / std::sqrt(std::max(2.0 * den, 1e-18));
  const double psi = bonding ? nrm * (a + b) : nrm * (a - b);
  return Psi{psi, 0.0};
}

inline double h2_psi2_at(double R, int bonding, double x, double y, double z) {
  const Psi p = h2_mo_at(R, bonding, x, y, z);
  return p.re * p.re + p.im * p.im;
}

}  // namespace hydro
