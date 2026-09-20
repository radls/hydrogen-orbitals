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

  if (g_fail) {
    std::fprintf(stderr, "\n%d check(s) failed\n", g_fail);
    return 1;
  }
  std::printf("\nall native checks passed\n");
  return 0;
}
