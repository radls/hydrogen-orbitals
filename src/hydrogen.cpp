#include "wavefunction.hpp"
#include "hf.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>

#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#define KEEP EMSCRIPTEN_KEEPALIVE
#else
#define KEEP
#endif

namespace {

struct Rng {
  std::uint64_t s;
  explicit Rng(std::uint32_t seed) {
    s = seed ? (seed | 1ull) : 0x9E3779B97F4A7C15ull;
    // scramble
    s ^= s >> 30;
    s *= 0xbf58476d1ce4e5b9ull;
    s ^= s >> 27;
    s *= 0x94d049bb133111ebull;
    s ^= s >> 31;
    if (s == 0) s = 1;
  }
  std::uint32_t nextu() {
    std::uint64_t x = s;
    x ^= x >> 12;
    x ^= x << 25;
    x ^= x >> 27;
    s = x;
    return static_cast<std::uint32_t>((x * 0x2545F4914F6CDD1Dull) >> 32);
  }
  double next() { return nextu() * (1.0 / 4294967296.0); }
};

constexpr int kCdfBins = 2048;
double g_cdf[kCdfBins];
double g_r[kCdfBins];
int g_cdf_n = -1;
int g_cdf_l = -1;
double g_cdf_rmax = 0.0;
double g_cdf_zeff = -1.0;
float g_last_absmax = 1.f;

int clamp_Z(int Z) {
  if (Z < 1) return 1;
  if (Z > hydro::kZMax) return hydro::kZMax;
  return Z;
}

double zeff_of(int Z, int n, int l) {
  const double z = hydro::zeff_for(clamp_Z(Z), n, l);
  return z > 0.0 ? z : 1.0;
}

// Marching-edges iso grid. 96³ ≈ 0.88M cells; shared (not re-entrant).
constexpr int kShellGridMax = 96;
float g_shell_rho[kShellGridMax * kShellGridMax * kShellGridMax];
std::uint8_t g_shell_sign[kShellGridMax * kShellGridMax * kShellGridMax];

void build_radial_cdf(int n, int l, double rmax, double zeff = 1.0) {
  zeff = hydro::sanitize_zeff(zeff);
  if (g_cdf_n == n && g_cdf_l == l && g_cdf_rmax == rmax && g_cdf_zeff == zeff) return;
  g_cdf_n = n;
  g_cdf_l = l;
  g_cdf_rmax = rmax;
  g_cdf_zeff = zeff;
  const double dr = rmax / (kCdfBins - 1);
  double acc = 0.0;
  g_cdf[0] = 0.0;
  g_r[0] = 0.0;
  double prev = 0.0;
  for (int i = 1; i < kCdfBins; ++i) {
    const double r = dr * i;
    g_r[i] = r;
    const double R = hydro::radial_R(n, l, r, zeff);
    const double pdf = r * r * R * R;
    acc += 0.5 * (prev + pdf) * dr;
    g_cdf[i] = acc;
    prev = pdf;
  }
  if (acc <= 0.0) {
    for (int i = 0; i < kCdfBins; ++i) g_cdf[i] = static_cast<double>(i) / (kCdfBins - 1);
    return;
  }
  for (int i = 0; i < kCdfBins; ++i) g_cdf[i] /= acc;
  g_cdf[kCdfBins - 1] = 1.0;
}

double sample_r(Rng& rng) {
  const double u = rng.next();
  int lo = 0, hi = kCdfBins - 1;
  while (lo < hi) {
    const int mid = (lo + hi) >> 1;
    if (g_cdf[mid] < u) lo = mid + 1;
    else hi = mid;
  }
  const int i = std::max(1, lo);
  const double c0 = g_cdf[i - 1];
  const double c1 = g_cdf[i];
  const double t = (c1 > c0) ? (u - c0) / (c1 - c0) : 0.0;
  return g_r[i - 1] + t * (g_r[i] - g_r[i - 1]);
}

void sphere_dir(Rng& rng, double& x, double& y, double& z) {
  const double cz = 2.0 * rng.next() - 1.0;
  const double phi = 2.0 * hydro::kPi * rng.next();
  const double s = std::sqrt(std::max(0.0, 1.0 - cz * cz));
  x = s * std::cos(phi);
  y = s * std::sin(phi);
  z = cz;
}

double y2_of_dir(int l, int m, int real_mode, double x, double y, double z) {
  if (real_mode) {
    const double a = hydro::ylm_real(l, m, x, y, z, 1.0);
    return a * a;
  }
  double yr = 0, yi = 0;
  hydro::ylm_complex(l, m, x, y, z, 1.0, &yr, &yi);
  return yr * yr + yi * yi;
}

double estimate_y2max(int l, int m, int real_mode, Rng& rng) {
  double mx = 0.0;
  for (int i = 0; i < 4000; ++i) {
    double x, y, z;
    sphere_dir(rng, x, y, z);
    mx = std::max(mx, y2_of_dir(l, m, real_mode, x, y, z));
  }
  return mx * 1.15 + 1e-18;
}

float signed_weight(const hydro::Psi& p, int square) {
  const double mag2 = p.re * p.re + p.im * p.im;
  const double mag = std::sqrt(mag2);
  const double w = square ? mag2 : mag;
  if (p.im == 0.0 && p.re == 0.0) return 0.f;
  // Real orbitals: sign of ψ. Complex: keep positive (phase stored separately).
  if (std::fabs(p.im) < 1e-18 * (1.0 + mag)) {
    return static_cast<float>(std::copysign(w, p.re));
  }
  return static_cast<float>(w);
}

}  // namespace

extern "C" {

KEEP double hydro_zeff(int Z, int n, int l) { return hydro::zeff_for(Z, n, l); }
KEEP double hydro_energy(int n, int l, int Z) {
  return hydro::energy_hartree(n, zeff_of(Z, n, l));
}
KEEP double hydro_energy_ev(int n, int l, int Z) {
  return hydro::energy_eV(n, zeff_of(Z, n, l));
}
KEEP double hydro_rmax(int n, int l, int Z) {
  return hydro::rmax_for(n, l, zeff_of(Z, n, l));
}
KEEP double hydro_expect_r(int n, int l, int Z) {
  return hydro::expect_r(n, l, zeff_of(Z, n, l));
}
KEEP float hydro_last_absmax(void) { return g_last_absmax; }

KEEP double hydro_psi_re(int n, int l, int m, int real_mode, int Z, double x,
                         double y, double z) {
  return hydro::psi_at(n, l, m, real_mode, x, y, z, zeff_of(Z, n, l)).re;
}

KEEP double hydro_psi_im(int n, int l, int m, int real_mode, int Z, double x,
                         double y, double z) {
  return hydro::psi_at(n, l, m, real_mode, x, y, z, zeff_of(Z, n, l)).im;
}

KEEP int hydro_cloud(int n, int l, int m, int real_mode, int square, int Z,
                     int npoints, unsigned int seed, float* out_xyz,
                     float* out_aux) {
  if (!hydro::valid_nlm(n, l, m) || npoints <= 0 || !out_xyz || !out_aux) return 0;
  const double zeff = zeff_of(Z, n, l);
  const double rmax = hydro::rmax_for(n, l, zeff);
  Rng rng(seed ? seed : 0xC0FFEEu);
  build_radial_cdf(n, l, rmax, zeff);
  const double y2max = estimate_y2max(l, m, real_mode, rng);

  int filled = 0;
  int guard = 0;
  const int max_guard = npoints * 80 + 10000;
  while (filled < npoints && guard < max_guard) {
    ++guard;
    const double r = sample_r(rng);
    double dx, dy, dz;
    sphere_dir(rng, dx, dy, dz);
    const double y2 = y2_of_dir(l, m, real_mode, dx, dy, dz);
    if (rng.next() * y2max > y2) continue;
    const double x = r * dx;
    const double y = r * dy;
    const double z = r * dz;
    const hydro::Psi p = hydro::psi_at(n, l, m, real_mode, x, y, z, zeff);
    out_xyz[3 * filled + 0] = static_cast<float>(x);
    out_xyz[3 * filled + 1] = static_cast<float>(y);
    out_xyz[3 * filled + 2] = static_cast<float>(z);
    if (real_mode) {
      out_aux[filled] = signed_weight(p, square);
    } else {
      out_aux[filled] = static_cast<float>(std::atan2(p.im, p.re));
    }
    ++filled;
  }
  return filled;
}

KEEP int hydro_shell(int n, int l, int m, int real_mode, int square, int Z,
                     int grid, float iso_frac, int max_points, float* out_xyz,
                     float* out_aux) {
  if (!hydro::valid_nlm(n, l, m) || !out_xyz || !out_aux || max_points <= 0)
    return 0;
  grid = std::max(16, std::min(grid, kShellGridMax));
  const double zeff = zeff_of(Z, n, l);
  const double rmax = hydro::rmax_for(n, l, zeff);
  const int N = grid;
  float* rho = g_shell_rho;
  std::uint8_t* signbit = g_shell_sign;
  float mx = 0.f;
  const double extent = rmax;
  const double h = (2.0 * extent) / (N - 1);
  for (int iz = 0; iz < N; ++iz) {
    const double z = -extent + h * iz;
    for (int iy = 0; iy < N; ++iy) {
      const double y = -extent + h * iy;
      for (int ix = 0; ix < N; ++ix) {
        const double x = -extent + h * ix;
        const hydro::Psi p = hydro::psi_at(n, l, m, real_mode, x, y, z, zeff);
        const double mag2 = p.re * p.re + p.im * p.im;
        const float val = static_cast<float>(square ? mag2 : std::sqrt(mag2));
        const int idx = (iz * N + iy) * N + ix;
        rho[idx] = val;
        signbit[idx] = (p.re >= 0.0) ? 1 : 0;
        if (val > mx) mx = val;
      }
    }
  }
  g_last_absmax = mx;
  const float iso = std::max(mx * std::max(iso_frac, 0.005f), 1e-12f);
  int filled = 0;
  auto emit = [&](double x, double y, double z, float s) {
    if (filled >= max_points) return;
    out_xyz[3 * filled + 0] = static_cast<float>(x);
    out_xyz[3 * filled + 1] = static_cast<float>(y);
    out_xyz[3 * filled + 2] = static_cast<float>(z);
    out_aux[filled] = s;
    ++filled;
  };
  auto coord = [&](int i) { return -extent + h * i; };
  auto idx3 = [&](int ix, int iy, int iz) { return (iz * N + iy) * N + ix; };

  for (int iz = 0; iz < N && filled < max_points; ++iz) {
    for (int iy = 0; iy < N && filled < max_points; ++iy) {
      for (int ix = 0; ix < N && filled < max_points; ++ix) {
        const int i0 = idx3(ix, iy, iz);
        const float a = rho[i0];
        const float sgn = signbit[i0] ? 1.f : -1.f;
        auto edge = [&](int jx, int jy, int jz) {
          if (jx < 0 || jy < 0 || jz < 0 || jx >= N || jy >= N || jz >= N) return;
          const float b = rho[idx3(jx, jy, jz)];
          if ((a >= iso) == (b >= iso)) return;
          const float t = (iso - a) / (b - a + 1e-20f);
          const double x = coord(ix) + t * (coord(jx) - coord(ix));
          const double y = coord(iy) + t * (coord(jy) - coord(iy));
          const double z = coord(iz) + t * (coord(jz) - coord(iz));
          emit(x, y, z, sgn * iso);
        };
        edge(ix + 1, iy, iz);
        edge(ix, iy + 1, iz);
        edge(ix, iy, iz + 1);
      }
    }
  }
  return filled;
}

KEEP void hydro_slice(int n, int l, int m, int real_mode, int square, int Z,
                      int plane, int width, int height, float* out) {
  g_last_absmax = 0.f;
  if (!hydro::valid_nlm(n, l, m) || width <= 0 || height <= 0 || !out) return;
  const double zeff = zeff_of(Z, n, l);
  const double rmax = hydro::rmax_for(n, l, zeff);
  float absmax = 0.f;
  for (int j = 0; j < height; ++j) {
    const double v = (0.5 - (j + 0.5) / height) * 2.0;  // +up
    for (int i = 0; i < width; ++i) {
      const double u = ((i + 0.5) / width) * 2.0 - 1.0;
      double x = 0, y = 0, z = 0;
      if (plane == 0) {  // xy, z = 0
        x = u * rmax;
        y = v * rmax;
      } else if (plane == 1) {  // xz, y = 0
        x = u * rmax;
        z = v * rmax;
      } else {  // yz, x = 0
        y = u * rmax;
        z = v * rmax;
      }
      const hydro::Psi p = hydro::psi_at(n, l, m, real_mode, x, y, z, zeff);
      const float w = signed_weight(p, square);
      out[j * width + i] = w;
      absmax = std::max(absmax, std::fabs(w));
    }
  }
  g_last_absmax = absmax;
}

// ---- H₂ LCAO-MO sampling (nuclei on z at ±R/2) ----

KEEP double h2_overlap(double R) { return hydro::h2_overlap_1s(R); }
KEEP double h2_rmax(double R) { return hydro::h2_rmax_for(R); }
KEEP double h2_req(void) { return hydro::kH2Req; }
KEEP double h2_rfar(void) { return hydro::kH2Rfar; }

KEEP double h2_psi_re(double R, int bonding, double x, double y, double z) {
  return hydro::h2_mo_at(R, bonding, x, y, z).re;
}

KEEP double h2_psi2(double R, int bonding, double x, double y, double z) {
  return hydro::h2_psi2_at(R, bonding, x, y, z);
}

KEEP int h2_cloud(double R, int bonding, int square, int npoints,
                  unsigned int seed, float* out_xyz, float* out_aux) {
  if (npoints <= 0 || !out_xyz || !out_aux || !(R > 0.0) || !std::isfinite(R))
    return 0;
  R = std::max(0.05, std::min(R, 40.0));
  const double S = hydro::h2_overlap_1s(R);
  const double zA = -0.5 * R;
  const double zB = 0.5 * R;
  // Proposal q = (ψ_A² + ψ_B²)/2;  |ψ_MO|² / q ≤ 2 / (1±S).
  const double den = bonding ? (1.0 + S) : (1.0 - S);
  const double M = 2.0 / std::max(den, 1e-8) + 0.08;

  Rng rng(seed ? seed : 0x4832B0ADu);
  build_radial_cdf(1, 0, hydro::rmax_for(1, 0, 1.0), 1.0);

  int filled = 0;
  int guard = 0;
  const int max_guard = npoints * 80 + 20000;
  while (filled < npoints && guard < max_guard) {
    ++guard;
    const double zc = (rng.next() < 0.5) ? zA : zB;
    const double r = sample_r(rng);
    double dx, dy, dz;
    sphere_dir(rng, dx, dy, dz);
    const double x = r * dx;
    const double y = r * dy;
    const double z = r * dz + zc;

    const hydro::Psi p = hydro::h2_mo_at(R, bonding, x, y, z);
    const double rho = p.re * p.re;
    const double a = hydro::ao_1s(x, y, z - zA);
    const double b = hydro::ao_1s(x, y, z - zB);
    const double q = 0.5 * (a * a + b * b);
    if (q <= 1e-30) continue;
    if (rng.next() * M * q > rho) continue;

    out_xyz[3 * filled + 0] = static_cast<float>(x);
    out_xyz[3 * filled + 1] = static_cast<float>(y);
    out_xyz[3 * filled + 2] = static_cast<float>(z);
    out_aux[filled] = signed_weight(p, square);
    ++filled;
  }
  return filled;
}

KEEP int h2_shell(double R, int bonding, int square, int grid, float iso_frac,
                  int max_points, float* out_xyz, float* out_aux) {
  if (!out_xyz || !out_aux || max_points <= 0 || !(R > 0.0) || !std::isfinite(R))
    return 0;
  R = std::max(0.05, std::min(R, 40.0));
  grid = std::max(16, std::min(grid, kShellGridMax));
  const double extent = hydro::h2_rmax_for(R);
  const int N = grid;
  float* rho = g_shell_rho;
  std::uint8_t* signbit = g_shell_sign;
  float mx = 0.f;
  const double h = (2.0 * extent) / (N - 1);
  for (int iz = 0; iz < N; ++iz) {
    const double z = -extent + h * iz;
    for (int iy = 0; iy < N; ++iy) {
      const double y = -extent + h * iy;
      for (int ix = 0; ix < N; ++ix) {
        const double x = -extent + h * ix;
        const hydro::Psi p = hydro::h2_mo_at(R, bonding, x, y, z);
        const double mag2 = p.re * p.re;
        const float val = static_cast<float>(square ? mag2 : std::sqrt(mag2));
        const int idx = (iz * N + iy) * N + ix;
        rho[idx] = val;
        signbit[idx] = (p.re >= 0.0) ? 1 : 0;
        if (val > mx) mx = val;
      }
    }
  }
  g_last_absmax = mx;
  const float iso = std::max(mx * std::max(iso_frac, 0.005f), 1e-12f);
  int filled = 0;
  auto emit = [&](double x, double y, double z, float s) {
    if (filled >= max_points) return;
    out_xyz[3 * filled + 0] = static_cast<float>(x);
    out_xyz[3 * filled + 1] = static_cast<float>(y);
    out_xyz[3 * filled + 2] = static_cast<float>(z);
    out_aux[filled] = s;
    ++filled;
  };
  auto coord = [&](int i) { return -extent + h * i; };
  auto idx3 = [&](int ix, int iy, int iz) { return (iz * N + iy) * N + ix; };

  for (int iz = 0; iz < N && filled < max_points; ++iz) {
    for (int iy = 0; iy < N && filled < max_points; ++iy) {
      for (int ix = 0; ix < N && filled < max_points; ++ix) {
        const int i0 = idx3(ix, iy, iz);
        const float a = rho[i0];
        const float sgn = signbit[i0] ? 1.f : -1.f;
        auto edge = [&](int jx, int jy, int jz) {
          if (jx < 0 || jy < 0 || jz < 0 || jx >= N || jy >= N || jz >= N) return;
          const float b = rho[idx3(jx, jy, jz)];
          if ((a >= iso) == (b >= iso)) return;
          const float t = (iso - a) / (b - a + 1e-20f);
          const double x = coord(ix) + t * (coord(jx) - coord(ix));
          const double y = coord(iy) + t * (coord(jy) - coord(iy));
          const double z = coord(iz) + t * (coord(jz) - coord(iz));
          emit(x, y, z, sgn * iso);
        };
        edge(ix + 1, iy, iz);
        edge(ix, iy + 1, iz);
        edge(ix, iy, iz + 1);
      }
    }
  }
  return filled;
}

KEEP void h2_slice(double R, int bonding, int square, int plane, int width,
                   int height, double extent, float* out) {
  g_last_absmax = 0.f;
  if (width <= 0 || height <= 0 || !out || !(R > 0.0) || !std::isfinite(R)) return;
  R = std::max(0.05, std::min(R, 40.0));
  if (!(extent > 0.0) || !std::isfinite(extent)) extent = hydro::h2_rmax_for(R);
  float absmax = 0.f;
  for (int j = 0; j < height; ++j) {
    const double v = (0.5 - (j + 0.5) / height) * 2.0;
    for (int i = 0; i < width; ++i) {
      const double u = ((i + 0.5) / width) * 2.0 - 1.0;
      double x = 0, y = 0, z = 0;
      if (plane == 0) {
        x = u * extent;
        y = v * extent;
      } else if (plane == 1) {
        x = u * extent;
        z = v * extent;
      } else {
        y = u * extent;
        z = v * extent;
      }
      const hydro::Psi p = hydro::h2_mo_at(R, bonding, x, y, z);
      const float w = signed_weight(p, square);
      out[j * width + i] = w;
      absmax = std::max(absmax, std::fabs(w));
    }
  }
  g_last_absmax = absmax;
}

// ---- Hartree–Fock / STO-3G (CR-017) ----------------------------------------
// Atomic MOs for Z=1…8; H₂ RHF under Born–Oppenheimer. Sampling reuses the
// shell/slice patterns of the hydrogenic path; clouds use Metropolis–Hastings
// on |ψ_i|² (no closed-form radial CDF for a general MO).

KEEP int hf_atom_nmo(int Z) { return hf::atom(Z).nmo; }
KEEP int hf_atom_nbf(int Z) { return hf::atom(Z).nbf; }
KEEP int hf_atom_uhf(int Z) { return hf::atom(Z).uhf ? 1 : 0; }
KEEP int hf_atom_converged(int Z) { return hf::atom(Z).converged ? 1 : 0; }
KEEP int hf_atom_homo(int Z) { return hf::homo_index(hf::atom(Z)); }
KEEP int hf_atom_kind(int Z, int mo) {
  const hf::AtomHF& a = hf::atom(Z);
  mo = hf::clamp_mo(a, mo);
  if (mo < static_cast<int>(a.kind.size())) return a.kind[static_cast<size_t>(mo)];
  return 0;
}
KEEP int hf_atom_na(int Z) { return hf::atom(Z).n_alpha; }
KEEP int hf_atom_nb(int Z) { return hf::atom(Z).n_beta; }
KEEP double hf_atom_energy(int Z) { return hf::atom(Z).E; }
KEEP double hf_atom_energy_sto3g(int Z) { return hf::atom(Z).E_sto3g; }
KEEP double hf_atom_s2(int Z) { return hf::atom(Z).S2; }
KEEP double hf_atom_eps(int Z, int mo) {
  const hf::AtomHF& a = hf::atom(Z);
  mo = hf::clamp_mo(a, mo);
  return a.eps[static_cast<size_t>(mo)];
}
KEEP double hf_atom_occ(int Z, int mo) {
  const hf::AtomHF& a = hf::atom(Z);
  mo = hf::clamp_mo(a, mo);
  return a.occ[static_cast<size_t>(mo)];
}
KEEP double hf_atom_psi(int Z, int mo, double x, double y, double z) {
  return hf::psi_mo(hf::atom(Z), mo, x, y, z);
}
KEEP double hf_atom_rmax(int Z, int mo) { return hf::rmax_mo(hf::atom(Z), mo); }

KEEP int hf_atom_cloud(int Z, int mo, int square, int npoints, unsigned int seed,
                       float* out_xyz, float* out_aux) {
  if (npoints <= 0 || !out_xyz || !out_aux) return 0;
  const hf::AtomHF& a = hf::atom(Z);
  mo = hf::clamp_mo(a, mo);
  if (a.exact_H) {
    return hydro_cloud(1, 0, 0, 1, square, 1, npoints, seed, out_xyz, out_aux);
  }
  const double rmax = hf::rmax_mo(a, mo);
  Rng rng(seed ? seed : 0xA11F0Cu);
  double x = 0.0, y = 0.0, z = 0.35 * rmax;
  double rho = 0.0;
  for (int t = 0; t < 400; ++t) {
    const double tx = (rng.next() * 2.0 - 1.0) * rmax;
    const double ty = (rng.next() * 2.0 - 1.0) * rmax;
    const double tz = (rng.next() * 2.0 - 1.0) * rmax;
    const double p = hf::psi_mo(a, mo, tx, ty, tz);
    const double r = p * p;
    if (r > rho) {
      rho = r;
      x = tx;
      y = ty;
      z = tz;
    }
  }
  if (rho < 1e-22) return 0;
  const double step = rmax * 0.16;
  const int burn = 120;
  int filled = 0;
  int guard = 0;
  const int max_guard = npoints * 60 + 20000;
  while (filled < npoints && guard < max_guard) {
    ++guard;
    const double nx = x + (rng.next() * 2.0 - 1.0) * step;
    const double ny = y + (rng.next() * 2.0 - 1.0) * step;
    const double nz = z + (rng.next() * 2.0 - 1.0) * step;
    if (nx * nx + ny * ny + nz * nz > 2.6 * rmax * rmax) continue;
    const double p = hf::psi_mo(a, mo, nx, ny, nz);
    const double nrho = p * p;
    if (nrho >= rho || rng.next() * rho < nrho) {
      x = nx;
      y = ny;
      z = nz;
      rho = std::max(nrho, 1e-30);
    }
    if (guard < burn || ((guard - burn) % 2 != 0)) continue;
    const double pe = hf::psi_mo(a, mo, x, y, z);
    out_xyz[3 * filled + 0] = static_cast<float>(x);
    out_xyz[3 * filled + 1] = static_cast<float>(y);
    out_xyz[3 * filled + 2] = static_cast<float>(z);
    out_aux[filled] = signed_weight(hydro::Psi{pe, 0.0}, square);
    ++filled;
  }
  return filled;
}

KEEP int hf_atom_shell(int Z, int mo, int square, int grid, float iso_frac, int max_points,
                       float* out_xyz, float* out_aux) {
  if (!out_xyz || !out_aux || max_points <= 0) return 0;
  const hf::AtomHF& a = hf::atom(Z);
  mo = hf::clamp_mo(a, mo);
  grid = std::max(16, std::min(grid, kShellGridMax));
  const double extent = hf::rmax_mo(a, mo);
  const int N = grid;
  float* rho = g_shell_rho;
  std::uint8_t* signbit = g_shell_sign;
  float mx = 0.f;
  const double h = (2.0 * extent) / (N - 1);
  for (int iz = 0; iz < N; ++iz) {
    const double z = -extent + h * iz;
    for (int iy = 0; iy < N; ++iy) {
      const double y = -extent + h * iy;
      for (int ix = 0; ix < N; ++ix) {
        const double x = -extent + h * ix;
        const double p = hf::psi_mo(a, mo, x, y, z);
        const double mag2 = p * p;
        const float val = static_cast<float>(square ? mag2 : std::fabs(p));
        const int idx = (iz * N + iy) * N + ix;
        rho[idx] = val;
        signbit[idx] = (p >= 0.0) ? 1 : 0;
        if (val > mx) mx = val;
      }
    }
  }
  g_last_absmax = mx;
  const float iso = std::max(mx * std::max(iso_frac, 0.005f), 1e-12f);
  int filled = 0;
  auto emit = [&](double x, double y, double z, float s) {
    if (filled >= max_points) return;
    out_xyz[3 * filled + 0] = static_cast<float>(x);
    out_xyz[3 * filled + 1] = static_cast<float>(y);
    out_xyz[3 * filled + 2] = static_cast<float>(z);
    out_aux[filled] = s;
    ++filled;
  };
  auto coord = [&](int i) { return -extent + h * i; };
  auto idx3 = [&](int ix, int iy, int iz) { return (iz * N + iy) * N + ix; };
  for (int iz = 0; iz < N && filled < max_points; ++iz) {
    for (int iy = 0; iy < N && filled < max_points; ++iy) {
      for (int ix = 0; ix < N && filled < max_points; ++ix) {
        const int i0 = idx3(ix, iy, iz);
        const float aa = rho[i0];
        const float sgn = signbit[i0] ? 1.f : -1.f;
        auto edge = [&](int jx, int jy, int jz) {
          if (jx < 0 || jy < 0 || jz < 0 || jx >= N || jy >= N || jz >= N) return;
          const float b = rho[idx3(jx, jy, jz)];
          if ((aa >= iso) == (b >= iso)) return;
          const float t = (iso - aa) / (b - aa + 1e-20f);
          emit(coord(ix) + t * (coord(jx) - coord(ix)),
               coord(iy) + t * (coord(jy) - coord(iy)),
               coord(iz) + t * (coord(jz) - coord(iz)), sgn * iso);
        };
        edge(ix + 1, iy, iz);
        edge(ix, iy + 1, iz);
        edge(ix, iy, iz + 1);
      }
    }
  }
  return filled;
}

KEEP void hf_atom_slice(int Z, int mo, int square, int plane, int width, int height,
                        float* out) {
  g_last_absmax = 0.f;
  if (width <= 0 || height <= 0 || !out) return;
  const hf::AtomHF& a = hf::atom(Z);
  mo = hf::clamp_mo(a, mo);
  const double rmax = hf::rmax_mo(a, mo);
  float absmax = 0.f;
  for (int j = 0; j < height; ++j) {
    const double v = (0.5 - (j + 0.5) / height) * 2.0;
    for (int i = 0; i < width; ++i) {
      const double u = ((i + 0.5) / width) * 2.0 - 1.0;
      double x = 0, y = 0, z = 0;
      if (plane == 0) {
        x = u * rmax;
        y = v * rmax;
      } else if (plane == 1) {
        x = u * rmax;
        z = v * rmax;
      } else {
        y = u * rmax;
        z = v * rmax;
      }
      const double p = hf::psi_mo(a, mo, x, y, z);
      const float w = signed_weight(hydro::Psi{p, 0.0}, square);
      out[j * width + i] = w;
      absmax = std::max(absmax, std::fabs(w));
    }
  }
  g_last_absmax = absmax;
}

KEEP double hf_h2_energy(double R) { return hf::h2(R).E; }
KEEP double hf_h2_eps(double R, int mo) {
  const hf::H2HF& m = hf::h2(R);
  if (mo < 0) mo = 0;
  if (mo > 1) mo = 1;
  return m.eps[mo];
}
KEEP double hf_h2_psi(double R, int mo, double x, double y, double z) {
  if (mo < 0) mo = 0;
  if (mo > 1) mo = 1;
  return hf::psi_h2(hf::h2(R), mo, x, y, z);
}
KEEP double hf_h2_rmax(double R) { return hf::rmax_h2(hf::h2(R)); }

KEEP int hf_h2_cloud(double R, int mo, int square, int npoints, unsigned int seed,
                     float* out_xyz, float* out_aux) {
  if (npoints <= 0 || !out_xyz || !out_aux || !(R > 0.0) || !std::isfinite(R)) return 0;
  if (mo < 0) mo = 0;
  if (mo > 1) mo = 1;
  const hf::H2HF& m = hf::h2(R);
  const double rmax = hf::rmax_h2(m);
  Rng rng(seed ? seed : 0x120017u);
  const double zA = -0.5 * m.R;
  const double zB = 0.5 * m.R;
  double x = 0.0, y = 0.0, z = (mo == 0) ? 0.0 : 0.35 * m.R;
  double rho = 0.0;
  for (int t = 0; t < 300; ++t) {
    const double zc = (rng.next() < 0.5) ? zA : zB;
    const double tx = (rng.next() * 2.0 - 1.0) * 2.5;
    const double ty = (rng.next() * 2.0 - 1.0) * 2.5;
    const double tz = zc + (rng.next() * 2.0 - 1.0) * 2.5;
    const double p = hf::psi_h2(m, mo, tx, ty, tz);
    const double r = p * p;
    if (r > rho) {
      rho = r;
      x = tx;
      y = ty;
      z = tz;
    }
  }
  if (rho < 1e-22) return 0;
  const double step = rmax * 0.12;
  int filled = 0;
  int guard = 0;
  const int burn = 100;
  const int max_guard = npoints * 60 + 20000;
  while (filled < npoints && guard < max_guard) {
    ++guard;
    const double nx = x + (rng.next() * 2.0 - 1.0) * step;
    const double ny = y + (rng.next() * 2.0 - 1.0) * step;
    const double nz = z + (rng.next() * 2.0 - 1.0) * step;
    const double p = hf::psi_h2(m, mo, nx, ny, nz);
    const double nrho = p * p;
    if (nrho >= rho || rng.next() * rho < nrho) {
      x = nx;
      y = ny;
      z = nz;
      rho = std::max(nrho, 1e-30);
    }
    if (guard < burn || ((guard - burn) % 2 != 0)) continue;
    const double pe = hf::psi_h2(m, mo, x, y, z);
    out_xyz[3 * filled + 0] = static_cast<float>(x);
    out_xyz[3 * filled + 1] = static_cast<float>(y);
    out_xyz[3 * filled + 2] = static_cast<float>(z);
    out_aux[filled] = signed_weight(hydro::Psi{pe, 0.0}, square);
    ++filled;
  }
  return filled;
}

KEEP int hf_h2_shell(double R, int mo, int square, int grid, float iso_frac, int max_points,
                     float* out_xyz, float* out_aux) {
  if (!out_xyz || !out_aux || max_points <= 0 || !(R > 0.0) || !std::isfinite(R)) return 0;
  if (mo < 0) mo = 0;
  if (mo > 1) mo = 1;
  const hf::H2HF& m = hf::h2(R);
  grid = std::max(16, std::min(grid, kShellGridMax));
  const double extent = hf::rmax_h2(m);
  const int N = grid;
  float* rho = g_shell_rho;
  std::uint8_t* signbit = g_shell_sign;
  float mx = 0.f;
  const double h = (2.0 * extent) / (N - 1);
  for (int iz = 0; iz < N; ++iz) {
    const double z = -extent + h * iz;
    for (int iy = 0; iy < N; ++iy) {
      const double y = -extent + h * iy;
      for (int ix = 0; ix < N; ++ix) {
        const double x = -extent + h * ix;
        const double p = hf::psi_h2(m, mo, x, y, z);
        const float val = static_cast<float>(square ? p * p : std::fabs(p));
        const int idx = (iz * N + iy) * N + ix;
        rho[idx] = val;
        signbit[idx] = (p >= 0.0) ? 1 : 0;
        if (val > mx) mx = val;
      }
    }
  }
  g_last_absmax = mx;
  const float iso = std::max(mx * std::max(iso_frac, 0.005f), 1e-12f);
  int filled = 0;
  auto emit = [&](double x, double y, double z, float s) {
    if (filled >= max_points) return;
    out_xyz[3 * filled + 0] = static_cast<float>(x);
    out_xyz[3 * filled + 1] = static_cast<float>(y);
    out_xyz[3 * filled + 2] = static_cast<float>(z);
    out_aux[filled] = s;
    ++filled;
  };
  auto coord = [&](int i) { return -extent + h * i; };
  auto idx3 = [&](int ix, int iy, int iz) { return (iz * N + iy) * N + ix; };
  for (int iz = 0; iz < N && filled < max_points; ++iz) {
    for (int iy = 0; iy < N && filled < max_points; ++iy) {
      for (int ix = 0; ix < N && filled < max_points; ++ix) {
        const int i0 = idx3(ix, iy, iz);
        const float aa = rho[i0];
        const float sgn = signbit[i0] ? 1.f : -1.f;
        auto edge = [&](int jx, int jy, int jz) {
          if (jx < 0 || jy < 0 || jz < 0 || jx >= N || jy >= N || jz >= N) return;
          const float b = rho[idx3(jx, jy, jz)];
          if ((aa >= iso) == (b >= iso)) return;
          const float t = (iso - aa) / (b - aa + 1e-20f);
          emit(coord(ix) + t * (coord(jx) - coord(ix)),
               coord(iy) + t * (coord(jy) - coord(iy)),
               coord(iz) + t * (coord(jz) - coord(iz)), sgn * iso);
        };
        edge(ix + 1, iy, iz);
        edge(ix, iy + 1, iz);
        edge(ix, iy, iz + 1);
      }
    }
  }
  return filled;
}

KEEP int hf_mol_n(void) { return hf::kNMolecules; }
KEEP int hf_mol_nmo(int mol) { return hf::molecule(mol).nmo; }
KEEP int hf_mol_nbf(int mol) { return hf::molecule(mol).nbf; }
KEEP int hf_mol_uhf(int mol) { return hf::molecule(mol).uhf ? 1 : 0; }
KEEP int hf_mol_converged(int mol) { return hf::molecule(mol).converged ? 1 : 0; }
KEEP int hf_mol_homo(int mol) { return hf::homo_index_mol(hf::molecule(mol)); }
KEEP int hf_mol_kind(int mol, int mo) {
  const hf::MolHF& m = hf::molecule(mol);
  mo = hf::clamp_mo_mol(m, mo);
  if (mo < static_cast<int>(m.kind.size())) return m.kind[static_cast<size_t>(mo)];
  return 0;
}
KEEP int hf_mol_na(int mol) { return hf::molecule(mol).n_alpha; }
KEEP int hf_mol_nb(int mol) { return hf::molecule(mol).n_beta; }
KEEP int hf_mol_nelec(int mol) { return hf::molecule(mol).n_elec; }
KEEP int hf_mol_charge(int mol) { return hf::molecule(mol).charge; }
KEEP int hf_mol_mult(int mol) { return hf::molecule(mol).multiplicity; }
KEEP int hf_mol_natom(int mol) { return hf::molecule(mol).natom; }
KEEP int hf_mol_nZ(int mol, int i) {
  const hf::MolHF& m = hf::molecule(mol);
  if (i < 0 || i >= m.natom) return 0;
  return m.nuclei[static_cast<size_t>(i)].Z;
}
KEEP double hf_mol_nx(int mol, int i) {
  const hf::MolHF& m = hf::molecule(mol);
  if (i < 0 || i >= m.natom) return 0.0;
  return m.nuclei[static_cast<size_t>(i)].x;
}
KEEP double hf_mol_ny(int mol, int i) {
  const hf::MolHF& m = hf::molecule(mol);
  if (i < 0 || i >= m.natom) return 0.0;
  return m.nuclei[static_cast<size_t>(i)].y;
}
KEEP double hf_mol_nz(int mol, int i) {
  const hf::MolHF& m = hf::molecule(mol);
  if (i < 0 || i >= m.natom) return 0.0;
  return m.nuclei[static_cast<size_t>(i)].z;
}
KEEP double hf_mol_energy(int mol) { return hf::molecule(mol).E; }
KEEP double hf_mol_s2(int mol) { return hf::molecule(mol).S2; }
KEEP double hf_mol_eps(int mol, int mo) {
  const hf::MolHF& m = hf::molecule(mol);
  mo = hf::clamp_mo_mol(m, mo);
  return m.eps[static_cast<size_t>(mo)];
}
KEEP double hf_mol_occ(int mol, int mo) {
  const hf::MolHF& m = hf::molecule(mol);
  mo = hf::clamp_mo_mol(m, mo);
  return m.occ[static_cast<size_t>(mo)];
}
KEEP double hf_mol_psi(int mol, int mo, double x, double y, double z) {
  return hf::psi_mol(hf::molecule(mol), mo, x, y, z);
}
KEEP double hf_mol_rmax(int mol, int mo) {
  const hf::MolHF& m = hf::molecule(mol);
  return hf::rmax_mol(m, hf::clamp_mo_mol(m, mo));
}

KEEP int hf_mol_cloud(int mol, int mo, int square, int npoints, unsigned int seed,
                      float* out_xyz, float* out_aux) {
  if (npoints <= 0 || !out_xyz || !out_aux) return 0;
  const hf::MolHF& m = hf::molecule(mol);
  mo = hf::clamp_mo_mol(m, mo);
  const double rmax = hf::rmax_mol(m, mo);
  Rng rng(seed ? seed : 0xC01817u);
  double x = 0.0, y = 0.0, z = 0.0;
  if (m.natom > 0) {
    x = m.nuclei[0].x;
    y = m.nuclei[0].y;
    z = m.nuclei[0].z;
  }
  double rho = 0.0;
  for (int t = 0; t < 500; ++t) {
    const hf::Nucleus& a = m.nuclei[static_cast<size_t>(t % std::max(1, m.natom))];
    const double tx = a.x + (rng.next() * 2.0 - 1.0) * 2.2;
    const double ty = a.y + (rng.next() * 2.0 - 1.0) * 2.2;
    const double tz = a.z + (rng.next() * 2.0 - 1.0) * 2.2;
    const double p = hf::psi_mol(m, mo, tx, ty, tz);
    const double r = p * p;
    if (r > rho) {
      rho = r;
      x = tx;
      y = ty;
      z = tz;
    }
  }
  if (rho < 1e-22) return 0;
  const double step = rmax * 0.14;
  const int burn = 140;
  int filled = 0;
  int guard = 0;
  const int max_guard = npoints * 60 + 20000;
  while (filled < npoints && guard < max_guard) {
    ++guard;
    const double nx = x + (rng.next() * 2.0 - 1.0) * step;
    const double ny = y + (rng.next() * 2.0 - 1.0) * step;
    const double nz = z + (rng.next() * 2.0 - 1.0) * step;
    if (nx * nx + ny * ny + nz * nz > 2.8 * rmax * rmax) continue;
    const double p = hf::psi_mol(m, mo, nx, ny, nz);
    const double nrho = p * p;
    if (nrho >= rho || rng.next() * rho < nrho) {
      x = nx;
      y = ny;
      z = nz;
      rho = std::max(nrho, 1e-30);
    }
    if (guard < burn || ((guard - burn) % 2 != 0)) continue;
    const double pe = hf::psi_mol(m, mo, x, y, z);
    out_xyz[3 * filled + 0] = static_cast<float>(x);
    out_xyz[3 * filled + 1] = static_cast<float>(y);
    out_xyz[3 * filled + 2] = static_cast<float>(z);
    out_aux[filled] = signed_weight(hydro::Psi{pe, 0.0}, square);
    ++filled;
  }
  return filled;
}

KEEP int hf_mol_shell(int mol, int mo, int square, int grid, float iso_frac, int max_points,
                      float* out_xyz, float* out_aux) {
  if (!out_xyz || !out_aux || max_points <= 0) return 0;
  const hf::MolHF& m = hf::molecule(mol);
  mo = hf::clamp_mo_mol(m, mo);
  grid = std::max(16, std::min(grid, kShellGridMax));
  const double extent = hf::rmax_mol(m, mo);
  const int N = grid;
  float* rho = g_shell_rho;
  std::uint8_t* signbit = g_shell_sign;
  float mx = 0.f;
  const double h = (2.0 * extent) / (N - 1);
  for (int iz = 0; iz < N; ++iz) {
    const double z = -extent + h * iz;
    for (int iy = 0; iy < N; ++iy) {
      const double y = -extent + h * iy;
      for (int ix = 0; ix < N; ++ix) {
        const double x = -extent + h * ix;
        const double p = hf::psi_mol(m, mo, x, y, z);
        const float val = static_cast<float>(square ? p * p : std::fabs(p));
        const int idx = (iz * N + iy) * N + ix;
        rho[idx] = val;
        signbit[idx] = (p >= 0.0) ? 1 : 0;
        if (val > mx) mx = val;
      }
    }
  }
  g_last_absmax = mx;
  const float iso = std::max(mx * std::max(iso_frac, 0.005f), 1e-12f);
  int filled = 0;
  auto emit = [&](double x, double y, double z, float s) {
    if (filled >= max_points) return;
    out_xyz[3 * filled + 0] = static_cast<float>(x);
    out_xyz[3 * filled + 1] = static_cast<float>(y);
    out_xyz[3 * filled + 2] = static_cast<float>(z);
    out_aux[filled] = s;
    ++filled;
  };
  auto coord = [&](int i) { return -extent + h * i; };
  auto idx3 = [&](int ix, int iy, int iz) { return (iz * N + iy) * N + ix; };
  for (int iz = 0; iz < N && filled < max_points; ++iz) {
    for (int iy = 0; iy < N && filled < max_points; ++iy) {
      for (int ix = 0; ix < N && filled < max_points; ++ix) {
        const int i0 = idx3(ix, iy, iz);
        const float aa = rho[i0];
        const float sgn = signbit[i0] ? 1.f : -1.f;
        auto edge = [&](int jx, int jy, int jz) {
          if (jx < 0 || jy < 0 || jz < 0 || jx >= N || jy >= N || jz >= N) return;
          const float b = rho[idx3(jx, jy, jz)];
          if ((aa >= iso) == (b >= iso)) return;
          const float t = (iso - aa) / (b - aa + 1e-20f);
          emit(coord(ix) + t * (coord(jx) - coord(ix)),
               coord(iy) + t * (coord(jy) - coord(iy)),
               coord(iz) + t * (coord(jz) - coord(iz)), sgn * iso);
        };
        edge(ix + 1, iy, iz);
        edge(ix, iy + 1, iz);
        edge(ix, iy, iz + 1);
      }
    }
  }
  return filled;
}

KEEP void hf_mol_slice(int mol, int mo, int square, int plane, int width, int height,
                       float* out) {
  g_last_absmax = 0.f;
  if (width <= 0 || height <= 0 || !out) return;
  const hf::MolHF& m = hf::molecule(mol);
  mo = hf::clamp_mo_mol(m, mo);
  const double rmax = hf::rmax_mol(m, mo);
  float absmax = 0.f;
  for (int j = 0; j < height; ++j) {
    const double v = (0.5 - (j + 0.5) / height) * 2.0;
    for (int i = 0; i < width; ++i) {
      const double u = ((i + 0.5) / width) * 2.0 - 1.0;
      double x = 0, y = 0, z = 0;
      if (plane == 0) {
        x = u * rmax;
        y = v * rmax;
      } else if (plane == 1) {
        x = u * rmax;
        z = v * rmax;
      } else {
        y = u * rmax;
        z = v * rmax;
      }
      const double p = hf::psi_mol(m, mo, x, y, z);
      const float w = signed_weight(hydro::Psi{p, 0.0}, square);
      out[j * width + i] = w;
      absmax = std::max(absmax, std::fabs(w));
    }
  }
  g_last_absmax = absmax;
}

KEEP void hf_h2_slice(double R, int mo, int square, int plane, int width, int height,
                      double extent, float* out) {
  g_last_absmax = 0.f;
  if (width <= 0 || height <= 0 || !out || !(R > 0.0) || !std::isfinite(R)) return;
  if (mo < 0) mo = 0;
  if (mo > 1) mo = 1;
  const hf::H2HF& m = hf::h2(R);
  if (!(extent > 0.0) || !std::isfinite(extent)) extent = hf::rmax_h2(m);
  float absmax = 0.f;
  for (int j = 0; j < height; ++j) {
    const double v = (0.5 - (j + 0.5) / height) * 2.0;
    for (int i = 0; i < width; ++i) {
      const double u = ((i + 0.5) / width) * 2.0 - 1.0;
      double x = 0, y = 0, z = 0;
      if (plane == 0) {
        x = u * extent;
        y = v * extent;
      } else if (plane == 1) {
        x = u * extent;
        z = v * extent;
      } else {
        y = u * extent;
        z = v * extent;
      }
      const double p = hf::psi_h2(m, mo, x, y, z);
      const float w = signed_weight(hydro::Psi{p, 0.0}, square);
      out[j * width + i] = w;
      absmax = std::max(absmax, std::fabs(w));
    }
  }
  g_last_absmax = absmax;
}

}  // extern "C"
