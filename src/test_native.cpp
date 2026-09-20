#include "wavefunction.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>

static int g_fail = 0;

static void expect_near(const char* name, double got, double want, double tol) {
  const double err = std::fabs(got - want);
  if (err > tol) {
    std::fprintf(stderr, "FAIL %s: got %.12g want %.12g (err %.3g)\n", name, got, want, err);
    ++g_fail;
  } else {
    std::printf("ok   %s  (%.8g)\n", name, got);
  }
}

int main() {
  using namespace hydro;
  const double pi = kPi;

  expect_near("R10(0)", radial_R(1, 0, 0.0), 2.0, 1e-12);
  expect_near("R20(0)", radial_R(2, 0, 0.0), 1.0 / std::sqrt(2.0), 1e-12);
  expect_near("R21(0)", radial_R(2, 1, 0.0), 0.0, 1e-12);
  expect_near("R30(0)", radial_R(3, 0, 0.0), 2.0 / (3.0 * std::sqrt(3.0)), 1e-12);
  expect_near("R32(0)", radial_R(3, 2, 0.0), 0.0, 1e-12);

  const double psi100 = psi_at(1, 0, 0, 1, 0, 0, 0).re;
  expect_near("psi_100(0)", psi100, 1.0 / std::sqrt(pi), 1e-12);
  expect_near("|psi_100(0)|^2", psi100 * psi100, 1.0 / pi, 1e-12);

  expect_near("E1 Hartree", energy_hartree(1), -0.5, 1e-15);
  expect_near("E2 / E1", energy_hartree(2) / energy_hartree(1), 0.25, 1e-15);
  expect_near("E3 ∝ 1/n^2", energy_hartree(3), -0.5 / 9.0, 1e-15);

  // Slater-type Z_eff table (hydrogenic approx — not exact multi-e)
  expect_near("Z_eff H 1s", zeff_for(1, 1, 0), 1.00, 1e-12);
  expect_near("Z_eff He 1s", zeff_for(2, 1, 0), 1.70, 1e-12);
  expect_near("Z_eff Li 2s", zeff_for(3, 2, 0), 1.30, 1e-12);
  expect_near("Z_eff C 2p", zeff_for(6, 2, 1), 3.25, 1e-12);
  expect_near("Z_eff O 2p", zeff_for(8, 2, 1), 4.55, 1e-12);
  expect_near("Z_eff C 3d (virtual floor)", zeff_for(6, 3, 2), 1.00, 1e-12);
  expect_near("E He 1s = -Z_eff^2/2", energy_hartree(1, zeff_for(2, 1, 0)),
              -(1.70 * 1.70) / 2.0, 1e-12);
  expect_near("⟨r⟩ C 2p = 5/Z_eff", expect_r(2, 1, zeff_for(6, 2, 1)),
              5.0 / 3.25, 1e-12);
  expect_near("rmax scales 1/Z_eff", rmax_for(2, 1, 3.25) * 3.25, rmax_for(2, 1, 1.0),
              1e-12);
  {
    const double zeff = zeff_for(2, 1, 0);
    const double psi0 = psi_at(1, 0, 0, 1, 0, 0, 0, zeff).re;
    expect_near("He 1s ψ(0) = Z_eff^{3/2}/√π", psi0,
                std::pow(zeff, 1.5) / std::sqrt(pi), 1e-12);
  }

  // 2pz positive on +z, node in xy plane
  const double pz_plus = psi_at(2, 1, 0, 1, 0, 0, 2).re;
  const double pz_minus = psi_at(2, 1, 0, 1, 0, 0, -2).re;
  const double pz_xy = psi_at(2, 1, 0, 1, 1, 0, 0).re;
  if (!(pz_plus > 0 && pz_minus < 0)) {
    std::fprintf(stderr, "FAIL 2pz sign lobes\n");
    ++g_fail;
  } else {
    std::printf("ok   2pz opposite lobes\n");
  }
  expect_near("2pz nodal xy", pz_xy, 0.0, 1e-12);

  const double px_plus = psi_at(2, 1, 1, 1, 2, 0, 0).re;
  const double py_plus = psi_at(2, 1, -1, 1, 0, 2, 0).re;
  if (!(px_plus > 0 && py_plus > 0)) {
    std::fprintf(stderr, "FAIL px/py signs\n");
    ++g_fail;
  } else {
    std::printf("ok   2px / 2py cartesian signs\n");
  }

  // Complex 2p m=±1: |ψ|² axisymmetric about z (same at +x and +y)
  const double c_x = psi2_at(2, 1, 1, 0, 1.5, 0, 0);
  const double c_y = psi2_at(2, 1, 1, 0, 0, 1.5, 0);
  expect_near("complex 2p |Y|^2 axial", c_x, c_y, 1e-12);

  // Real 2px is NOT equal at +x vs +y
  const double r_x = psi2_at(2, 1, 1, 1, 1.5, 0, 0);
  const double r_y = psi2_at(2, 1, 1, 1, 0, 1.5, 0);
  if (!(r_x > 10.0 * r_y)) {
    std::fprintf(stderr, "FAIL 2px should concentrate on x (got %g vs %g)\n", r_x, r_y);
    ++g_fail;
  } else {
    std::printf("ok   2px real vs axial\n");
  }

  // Crude Monte Carlo normalisation of |ψ_100|² in a large cube
  const double R = 12.0;
  const int N = 80;
  const double h = 2.0 * R / N;
  double acc = 0.0;
  for (int iz = 0; iz < N; ++iz) {
    const double z = -R + (iz + 0.5) * h;
    for (int iy = 0; iy < N; ++iy) {
      const double y = -R + (iy + 0.5) * h;
      for (int ix = 0; ix < N; ++ix) {
        const double x = -R + (ix + 0.5) * h;
        acc += psi2_at(1, 0, 0, 1, x, y, z);
      }
    }
  }
  acc *= h * h * h;
  expect_near("1s ∫|ψ|² dV ~ 1", acc, 1.0, 0.02);

  double acc2p = 0.0;
  const double R2 = 20.0;
  const double h2 = 2.0 * R2 / N;
  for (int iz = 0; iz < N; ++iz) {
    const double z = -R2 + (iz + 0.5) * h2;
    for (int iy = 0; iy < N; ++iy) {
      const double y = -R2 + (iy + 0.5) * h2;
      for (int ix = 0; ix < N; ++ix) {
        const double x = -R2 + (ix + 0.5) * h2;
        acc2p += psi2_at(2, 1, 0, 1, x, y, z);
      }
    }
  }
  acc2p *= h2 * h2 * h2;
  expect_near("2pz ∫|ψ|² dV ~ 1", acc2p, 1.0, 0.05);

  // ---- H₂ LCAO-MO (σ_g / σ_u*) ----
  expect_near("S(0)=1", h2_overlap_1s(0.0), 1.0, 1e-12);
  expect_near("S(∞)~0", h2_overlap_1s(20.0), 0.0, 1e-6);
  // S(2) = e^{-2}(1+2+4/3) ≈ 0.586453
  expect_near("S(2 a0)", h2_overlap_1s(2.0),
              std::exp(-2.0) * (1.0 + 2.0 + 4.0 / 3.0), 1e-12);
  if (!(h2_overlap_1s(1.4) > h2_overlap_1s(3.0) &&
        h2_overlap_1s(3.0) > h2_overlap_1s(6.0))) {
    std::fprintf(stderr, "FAIL S(R) should fall with R\n");
    ++g_fail;
  } else {
    std::printf("ok   S(R) decreases\n");
  }

  const double Req = kH2Req;
  const double psi_g_plus = h2_mo_at(Req, 1, 0, 0, 0.4).re;
  const double psi_g_minus = h2_mo_at(Req, 1, 0, 0, -0.4).re;
  expect_near("σ_g even in z", psi_g_plus, psi_g_minus, 1e-12);

  const double psi_u_plus = h2_mo_at(Req, 0, 0, 0, 0.4).re;
  const double psi_u_minus = h2_mo_at(Req, 0, 0, 0, -0.4).re;
  expect_near("σ_u odd in z", psi_u_plus, -psi_u_minus, 1e-12);
  expect_near("σ_u node at origin", h2_mo_at(Req, 0, 0, 0, 0).re, 0.0, 1e-12);

  const double rho_mid = h2_psi2_at(Req, 1, 0, 0, 0);
  const double rho_out = h2_psi2_at(Req, 1, 0, 0, Req);  // R/2 beyond B
  if (!(rho_mid > 1.5 * rho_out)) {
    std::fprintf(stderr, "FAIL σ_g density should concentrate between nuclei (mid %g vs out %g)\n",
                 rho_mid, rho_out);
    ++g_fail;
  } else {
    std::printf("ok   σ_g density between nuclei (%.4g > %.4g)\n", rho_mid, rho_out);
  }
  const double rho_u_mid = h2_psi2_at(Req, 0, 0, 0, 0);
  if (!(rho_u_mid < 1e-18)) {
    std::fprintf(stderr, "FAIL σ_u* midpoint density %g\n", rho_u_mid);
    ++g_fail;
  } else {
    std::printf("ok   σ_u* nodal plane\n");
  }

  // Crude ∫|ψ_σg|² dV ~ 1 at equilibrium
  {
    const double box = 10.0;
    const int N = 64;
    const double h = 2.0 * box / N;
    double accg = 0.0, accu = 0.0;
    for (int iz = 0; iz < N; ++iz) {
      const double z = -box + (iz + 0.5) * h;
      for (int iy = 0; iy < N; ++iy) {
        const double y = -box + (iy + 0.5) * h;
        for (int ix = 0; ix < N; ++ix) {
          const double x = -box + (ix + 0.5) * h;
          accg += h2_psi2_at(Req, 1, x, y, z);
          accu += h2_psi2_at(Req, 0, x, y, z);
        }
      }
    }
    accg *= h * h * h;
    accu *= h * h * h;
    expect_near("σ_g ∫|ψ|² dV ~ 1", accg, 1.0, 0.05);
    expect_near("σ_u* ∫|ψ|² dV ~ 1", accu, 1.0, 0.05);
  }

  if (g_fail) {
    std::fprintf(stderr, "\n%d check(s) failed\n", g_fail);
    return 1;
  }
  std::printf("\nall native checks passed\n");
  return 0;
}
