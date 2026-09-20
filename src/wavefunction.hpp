#pragma once
// Closed-form hydrogenic wavefunctions in atomic units (a0 = 1).
// ψ_nlm = R_nl(r) Y_lm(θ, φ) with nuclear charge replaced by Z_eff
// (Slater-type screening / hydrogenic Z_eff approximation).
// CR-017: this is the legacy method=zeff path. Default visualization is
// Hartree–Fock / STO-3G (src/hf.hpp) — not exact multi-e; no correlation.
// For Z = 1 this is the exact H-atom solution. For Z = 2…8 (He–O) it is
// NOT an exact multi-electron eigenfunction.
// R_nl uses associated Laguerre L_{n-l-1}^{2l+1}; angular part is spherical harmonics.
// Real orbitals use the standard chemistry combinations (px, py, pz, …).

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstring>

namespace hydro {

constexpr double kPi = 3.1415926535897932384626433832795;
constexpr double kHartreeEV = 27.211386245988;
constexpr int kNMax = 3;  // v1 UI / sampling range
constexpr int kZMax = 8;  // CR-004: H…O
constexpr const char* kZeffNote = "hydrogenic Z_eff approx — not exact multi-e";
constexpr const char* kZeffNoteLong =
    "Slater-type screening / hydrogenic Z_eff approximation — not exact multi-e";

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

inline bool valid_Z(int Z) { return Z >= 1 && Z <= kZMax; }

struct Element {
  int Z;
  const char* symbol;
  const char* name;
};

constexpr Element kElements[kZMax] = {
    {1, "H", "Hydrogen"}, {2, "He", "Helium"},    {3, "Li", "Lithium"},
    {4, "Be", "Beryllium"}, {5, "B", "Boron"},     {6, "C", "Carbon"},
    {7, "N", "Nitrogen"}, {8, "O", "Oxygen"},
};

inline const Element* element_by_Z(int Z) {
  if (!valid_Z(Z)) return nullptr;
  return &kElements[Z - 1];
}

inline const Element* element_by_symbol_or_name(const char* s) {
  if (!s || !s[0]) return nullptr;
  auto same_ci = [](const char* a, const char* b) {
    if (!a || !b) return false;
    while (*a && *b) {
      const unsigned char ca = static_cast<unsigned char>(*a++);
      const unsigned char cb = static_cast<unsigned char>(*b++);
      if (std::tolower(ca) != std::tolower(cb)) return false;
    }
    return *a == 0 && *b == 0;
  };
  for (const Element& e : kElements) {
    if (same_ci(s, e.symbol) || same_ci(s, e.name)) return &e;
  }
  return nullptr;
}

// ---------------------------------------------------------------------------
// Slater-type screening / hydrogenic Z_eff approximation (CR-004).
// NOT an exact multi-electron atom. Fixed table, no per-frame invention.
//
// Z_eff = max(Z − σ, 1.0) for one electron in the shown (n,ℓ); other electrons
// stay in the ground configuration of element Z:
//   H 1s¹, He 1s², Li 1s²2s¹, Be 1s²2s², B 1s²2s²2p¹, C …2p², N …2p³, O …2p⁴.
// Slater groups: (1s); (2s,2p); (3s,3p); (3d).
// ns/np: 0.30 per other 1s; 0.35 per other same-group; 0.85 per n−1; 1.00 inner.
// nd:    0.35 per other same-group; 1.00 per all inner.
// Floor 1.0 = fully screened Rydberg limit of a neutral atom (empty n=3 of
// H–O would otherwise give Z_eff ≤ 0). Hydrogen is exact (all entries 1.00).
// Occupied-subshell values match the usual textbook Slater table
// (He 1s 1.70, Li 2s 1.30, C 2s/2p 3.25, O 2s/2p 4.55, …).
//
// Columns: 1s, 2s, 2p, 3s, 3p, 3d.  Rows: Z = 1…8 (H…O).
// ---------------------------------------------------------------------------
constexpr double kZeffTable[kZMax][6] = {
    {1.00, 1.00, 1.00, 1.00, 1.00, 1.00},  // H
    {1.70, 1.00, 1.00, 1.00, 1.00, 1.00},  // He
    {2.70, 1.30, 1.00, 1.00, 1.00, 1.00},  // Li
    {3.70, 1.95, 1.60, 1.00, 1.00, 1.00},  // Be
    {4.70, 2.60, 2.60, 1.00, 1.00, 1.00},  // B
    {5.70, 3.25, 3.25, 1.00, 1.00, 1.00},  // C
    {6.70, 3.90, 3.90, 1.00, 1.00, 1.00},  // N
    {7.70, 4.55, 4.55, 1.00, 1.00, 1.00},  // O
};

inline int zeff_col(int n, int l) {
  if (n == 1 && l == 0) return 0;
  if (n == 2 && l == 0) return 1;
  if (n == 2 && l == 1) return 2;
  if (n == 3 && l == 0) return 3;
  if (n == 3 && l == 1) return 4;
  if (n == 3 && l == 2) return 5;
  return -1;
}

// Z_eff for the orbital being shown (n,ℓ) of element Z. 0 if out of range.
inline double zeff_for(int Z, int n, int l) {
  if (!valid_Z(Z) || n < 1 || l < 0 || l >= n) return 0.0;
  const int col = zeff_col(n, l);
  if (col >= 0) return kZeffTable[Z - 1][col];
  // n = 4…8 is allowed by valid_nlm but outside the CR-004 table:
  // fully screened Rydberg floor (same as empty n=3).
  if (n <= 8) return 1.0;
  return 0.0;
}

inline double sanitize_zeff(double zeff) {
  if (!(zeff > 0.0) || !std::isfinite(zeff)) return 1.0;
  return zeff;
}

// Mean radius ⟨r⟩_{nl} = [3n² − l(l+1)] / (2 Z_eff)  a₀
inline double expect_r(int n, int l, double zeff = 1.0) {
  zeff = sanitize_zeff(zeff);
  return (3.0 * n * n - l * (l + 1.0)) / (2.0 * zeff);
}

// View box: Z=1 formula scaled as 1/Z_eff.
inline double rmax_for(int n, int l, double zeff = 1.0) {
  zeff = sanitize_zeff(zeff);
  return (3.2 * expect_r(n, l, 1.0) + 2.0) / zeff;
}

// E = −Z_eff² / (2 n²) Hartree  (hydrogenic)
inline double energy_hartree(int n, double zeff = 1.0) {
  if (n < 1) return 0.0;
  zeff = sanitize_zeff(zeff);
  return -(zeff * zeff) / (2.0 * static_cast<double>(n) * n);
}

inline double energy_eV(int n, double zeff = 1.0) {
  return energy_hartree(n, zeff) * kHartreeEV;
}

// Hydrogenic R_nl(r; Z_eff): ρ = 2 Z_eff r / n, times Z_eff^{3/2} in N.
inline double radial_R(int n, int l, double r, double zeff = 1.0) {
  if (!valid_nlm(n, l, 0) || r < 0.0) return 0.0;
  zeff = sanitize_zeff(zeff);
  const double rho = 2.0 * zeff * r / static_cast<double>(n);
  const double N = std::sqrt(std::pow(2.0 * zeff / n, 3.0) * factorial(n - l - 1) /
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
                  double z, double zeff = 1.0) {
  Psi out{0.0, 0.0};
  if (!valid_nlm(n, l, m)) return out;
  const double r = std::sqrt(x * x + y * y + z * z);
  const double R = radial_R(n, l, r, zeff);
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
                      double z, double zeff = 1.0) {
  const Psi p = psi_at(n, l, m, real_mode, x, y, z, zeff);
  return p.re * p.re + p.im * p.im;
}

inline double abs_psi_at(int n, int l, int m, int real_mode, double x, double y,
                         double z, double zeff = 1.0) {
  return std::sqrt(psi2_at(n, l, m, real_mode, x, y, z, zeff));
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
