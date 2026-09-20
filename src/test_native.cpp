#include "wavefunction.hpp"
#include "hf.hpp"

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

  // ---- Hartree–Fock / STO-3G (CR-017) ----
  // H: exact hydrogenic under method=hf (one-electron). STO-3G HF ~ −0.4666.
  {
    const hf::AtomHF& h = hf::atom(1);
    expect_near("H HF E (exact 1e)", h.E, -0.5, 1e-12);
    expect_near("H STO-3G E_HF ballpark", h.E_sto3g, -0.46658185, 5e-4);
    expect_near("H 1s ψ(0)", hf::psi_mo(h, 0, 0, 0, 0), 1.0 / std::sqrt(pi), 1e-10);
  }
  {
    const hf::AtomHF& he = hf::atom(2);
    // Textbook He RHF/STO-3G ≈ −2.8078 Ha (this engine −2.807784).
    expect_near("He HF/STO-3G E_HF", he.E, -2.807784, 0.05);
    if (!he.converged) {
      std::fprintf(stderr, "FAIL He SCF did not converge\n");
      ++g_fail;
    } else {
      std::printf("ok   He SCF converged (%d iters)\n", he.iters);
    }
    const double p0 = hf::psi_mo(he, 0, 0, 0, 0);
    const double p1 = hf::psi_mo(he, 0, 0, 0, 1.0);
    const double p2 = hf::psi_mo(he, 0, 0, 0, 2.0);
    if (!(p0 * p1 > 0.0 && p1 * p2 > 0.0 && std::fabs(p0) > 1e-6)) {
      std::fprintf(stderr, "FAIL He 1s should have no radial node (ψ(0)=%g ψ(1)=%g ψ(2)=%g)\n",
                   p0, p1, p2);
      ++g_fail;
    } else {
      std::printf("ok   He 1s no radial node\n");
    }
  }
  {
    const hf::AtomHF& be = hf::atom(4);
    expect_near("Be HF/STO-3G E_HF", be.E, -14.35188, 0.05);
    int mo2s = 1;
    for (int i = 0; i < be.nmo; ++i) {
      if (be.kind[static_cast<size_t>(i)] == hf::kMoKind2s) {
        mo2s = i;
        break;
      }
    }
    const double p0 = hf::psi_mo(be, mo2s, 0, 0, 0);
    double p_neg = 0.0;
    bool node = false;
    for (int k = 1; k <= 40; ++k) {
      const double r = 0.15 * k;
      const double pr = hf::psi_mo(be, mo2s, 0, 0, r);
      if (p0 * pr < 0.0) {
        node = true;
        p_neg = pr;
        break;
      }
    }
    if (!node) {
      std::fprintf(stderr, "FAIL Be 2s should have a radial node (ψ(0)=%g)\n", p0);
      ++g_fail;
    } else {
      std::printf("ok   Be 2s radial node (ψ(0)=%.4g, far=%.4g)\n", p0, p_neg);
    }
  }
  {
    const hf::AtomHF& c = hf::atom(6);
    expect_near("C UHF/STO-3G E_HF", c.E, -37.218, 0.15);
    expect_near("C ⟨S²⟩ triplet", c.S2, 2.0, 0.05);
    int mop = 2;
    for (int i = 0; i < c.nmo; ++i) {
      if (c.occ[static_cast<size_t>(i)] > 0.5 && c.kind[static_cast<size_t>(i)] >= hf::kMoKind2px) {
        mop = i;
        break;
      }
    }
    const double pz = hf::psi_mo(c, mop, 0, 0, 1.0);
    const double pzm = hf::psi_mo(c, mop, 0, 0, -1.0);
    const double px = hf::psi_mo(c, mop, 1.0, 0, 0);
    const double py = hf::psi_mo(c, mop, 0, 1.0, 0);
    const bool odd_z = (pz * pzm < 0.0) && std::fabs(pz + pzm) < 1e-8 * (1.0 + std::fabs(pz));
    const bool odd_x = (px * hf::psi_mo(c, mop, -1.0, 0, 0) < 0.0);
    const bool odd_y = (py * hf::psi_mo(c, mop, 0, -1.0, 0) < 0.0);
    if (!(odd_z || odd_x || odd_y)) {
      std::fprintf(stderr, "FAIL C 2p should be odd (angular node); ψ(+z)=%g ψ(-z)=%g\n", pz, pzm);
      ++g_fail;
    } else {
      std::printf("ok   C 2p angular node (mo %d %s)\n", mop, hf::mo_kind_name(c.kind[mop]));
    }
  }
  {
    const hf::H2HF& m = hf::h2(1.4);
    const double twoH = 2.0 * hf::atom(1).E;  // 2 × (−0.5) = −1.0
    if (!(m.E < twoH - 0.02)) {
      std::fprintf(stderr, "FAIL H2 E_HF=%g should be below 2 E(H)=%g\n", m.E, twoH);
      ++g_fail;
    } else {
      std::printf("ok   H2 E_HF=%.6f < 2 E(H)=%.2f\n", m.E, twoH);
    }
    expect_near("H2 HF/STO-3G E(R=1.4)", m.E, -1.1167, 0.05);
    const double u0 = hf::psi_h2(m, 1, 0, 0, 0);
    const double up = hf::psi_h2(m, 1, 0, 0, 0.4);
    const double um = hf::psi_h2(m, 1, 0, 0, -0.4);
    expect_near("H2 antibonding node at midpoint", u0, 0.0, 1e-8);
    if (!(up * um < 0.0)) {
      std::fprintf(stderr, "FAIL H2 σ_u* should be odd in z\n");
      ++g_fail;
    } else {
      std::printf("ok   H2 antibonding nodal midplane\n");
    }
    const double g0 = hf::psi_h2(m, 0, 0, 0, 0);
    if (!(std::fabs(g0) > 1e-4)) {
      std::fprintf(stderr, "FAIL H2 bonding should be nonzero at midpoint (%g)\n", g0);
      ++g_fail;
    } else {
      std::printf("ok   H2 bonding density at midpoint (ψ=%.4g)\n", g0);
    }
    if (!m.converged) {
      std::fprintf(stderr, "FAIL H2 SCF did not converge\n");
      ++g_fail;
    }
  }

  // ---- Molecules HF/STO-3G (CR-018) ----
  {
    if (hf::mol_index("h2o") != hf::kMolH2O || hf::mol_index("O2") != hf::kMolO2 ||
        hf::mol_index("CO2") != hf::kMolCO2 || hf::mol_index("co3^2-") != hf::kMolCO3 ||
        hf::mol_index("nope") != -1) {
      std::fprintf(stderr, "FAIL mol_index mapping\n");
      ++g_fail;
    } else {
      std::printf("ok   mol_index h2o/o2/co2/co3\n");
    }
  }
  {
    const hf::MolHF& w = hf::molecule(hf::kMolH2O);
    if (!w.converged) {
      std::fprintf(stderr, "FAIL H2O SCF did not converge (%d iters)\n", w.iters);
      ++g_fail;
    } else {
      std::printf("ok   H2O SCF converged (%d iters)\n", w.iters);
    }
    expect_near("H2O n_elec", static_cast<double>(w.n_elec), 10.0, 1e-12);
    expect_near("H2O charge", static_cast<double>(w.charge), 0.0, 1e-12);
    expect_near("H2O HF/STO-3G E_HF", w.E, -74.963, 0.15);
    const int homo = hf::homo_index_mol(w);
    const int lumo = homo + 1;
    if (!(w.occ[static_cast<size_t>(homo)] > 0.5) ||
        !(lumo < w.nmo && w.occ[static_cast<size_t>(lumo)] < 0.5) ||
        !(w.eps[static_cast<size_t>(homo)] < w.eps[static_cast<size_t>(lumo)])) {
      std::fprintf(stderr, "FAIL H2O HOMO/LUMO not sane (homo=%d epsH=%g epsL=%g)\n", homo,
                   w.eps[static_cast<size_t>(homo)],
                   lumo < w.nmo ? w.eps[static_cast<size_t>(lumo)] : 0.0);
      ++g_fail;
    } else {
      std::printf("ok   H2O HOMO=%d ε=%.4f < LUMO ε=%.4f\n", homo,
                  w.eps[static_cast<size_t>(homo)], w.eps[static_cast<size_t>(lumo)]);
    }
    // HOMO is the oxygen b1 lone pair (2p_y) at this C2v orientation.
    const double py = hf::psi_mol(w, homo, 0.0, 1.0, 0.0);
    const double pym = hf::psi_mol(w, homo, 0.0, -1.0, 0.0);
    if (!(py * pym < 0.0) || !(std::fabs(py + pym) < 1e-8 * (1.0 + std::fabs(py)))) {
      std::fprintf(stderr, "FAIL H2O HOMO should be odd in y (ψ(+y)=%g ψ(-y)=%g)\n", py, pym);
      ++g_fail;
    } else {
      std::printf("ok   H2O HOMO nodal (odd in y)\n");
    }
  }
  {
    const hf::MolHF& o2 = hf::molecule(hf::kMolO2);
    if (!o2.converged) {
      std::fprintf(stderr, "FAIL O2 SCF did not converge\n");
      ++g_fail;
    } else {
      std::printf("ok   O2 SCF converged (%d iters)\n", o2.iters);
    }
    if (!o2.uhf) {
      std::fprintf(stderr, "FAIL O2 should be UHF triplet\n");
      ++g_fail;
    }
    expect_near("O2 n_elec", static_cast<double>(o2.n_elec), 16.0, 1e-12);
    expect_near("O2 n_alpha", static_cast<double>(o2.n_alpha), 9.0, 1e-12);
    expect_near("O2 n_beta", static_cast<double>(o2.n_beta), 7.0, 1e-12);
    expect_near("O2 multiplicity", static_cast<double>(o2.multiplicity), 3.0, 1e-12);
    expect_near("O2 ⟨S²⟩ triplet", o2.S2, 2.0, 0.15);
    expect_near("O2 HF/STO-3G E_HF", o2.E, -147.38, 0.5);
  }
  {
    const hf::MolHF& c = hf::molecule(hf::kMolCO2);
    if (!c.converged) {
      std::fprintf(stderr, "FAIL CO2 SCF did not converge\n");
      ++g_fail;
    } else {
      std::printf("ok   CO2 SCF converged (%d iters)\n", c.iters);
    }
    expect_near("CO2 n_elec", static_cast<double>(c.n_elec), 22.0, 1e-12);
    expect_near("CO2 charge", static_cast<double>(c.charge), 0.0, 1e-12);
    expect_near("CO2 HF/STO-3G E_HF", c.E, -185.065, 0.4);
    // Linear: C at origin, O on ±z; a π MO is odd in x or y.
    bool node = false;
    for (int mo = 0; mo < c.nmo && !node; ++mo) {
      if (c.occ[static_cast<size_t>(mo)] < 0.5) continue;
      const double px = hf::psi_mol(c, mo, 1.0, 0.0, 0.0);
      const double pxm = hf::psi_mol(c, mo, -1.0, 0.0, 0.0);
      const double py = hf::psi_mol(c, mo, 0.0, 1.0, 0.0);
      const double pym = hf::psi_mol(c, mo, 0.0, -1.0, 0.0);
      if ((px * pxm < 0.0 && std::fabs(px) > 1e-4) || (py * pym < 0.0 && std::fabs(py) > 1e-4)) {
        node = true;
      }
    }
    if (!node) {
      std::fprintf(stderr, "FAIL CO2 occupied MO should have a π node\n");
      ++g_fail;
    } else {
      std::printf("ok   CO2 occupied π nodal plane\n");
    }
  }
  {
    const hf::MolHF& c = hf::molecule(hf::kMolCO3);
    if (!c.converged) {
      std::fprintf(stderr, "FAIL CO3 SCF did not converge\n");
      ++g_fail;
    } else {
      std::printf("ok   CO3^2- SCF converged (%d iters)\n", c.iters);
    }
    expect_near("CO3 charge", static_cast<double>(c.charge), -2.0, 1e-12);
    expect_near("CO3 Z_sum", static_cast<double>(c.Z_sum), 30.0, 1e-12);
    expect_near("CO3 n_elec = Z_sum - charge", static_cast<double>(c.n_elec), 32.0, 1e-12);
    expect_near("CO3 n_alpha", static_cast<double>(c.n_alpha), 16.0, 1e-12);
    expect_near("CO3 n_beta", static_cast<double>(c.n_beta), 16.0, 1e-12);
    if (c.n_elec != c.Z_sum - c.charge) {
      std::fprintf(stderr, "FAIL CO3 electron count formula n_elec=%d Z_sum=%d charge=%d\n",
                   c.n_elec, c.Z_sum, c.charge);
      ++g_fail;
    }
    if (!(c.Vnn > 50.0)) {
      std::fprintf(stderr, "FAIL CO3 Vnn=%g should be nuclear-only repulsion\n", c.Vnn);
      ++g_fail;
    } else {
      std::printf("ok   CO3 Vnn=%.4f (nuclear, charge is electronic)\n", c.Vnn);
    }
    expect_near("CO3 HF/STO-3G E_HF", c.E, -258.30, 0.8);
    // Planar D3h in xy: some occupied MO odd in z (π).
    bool node = false;
    for (int mo = 8; mo < c.nmo && !node; ++mo) {
      if (c.occ[static_cast<size_t>(mo)] < 0.5) continue;
      const double pz = hf::psi_mol(c, mo, 0.0, 0.0, 1.0);
      const double pzm = hf::psi_mol(c, mo, 0.0, 0.0, -1.0);
      if (pz * pzm < 0.0 && std::fabs(pz) > 1e-4) node = true;
    }
    if (!node) {
      std::fprintf(stderr, "FAIL CO3 occupied π should be odd in z\n");
      ++g_fail;
    } else {
      std::printf("ok   CO3 occupied π nodal (odd in z)\n");
    }
  }

  if (g_fail) {
    std::fprintf(stderr, "\n%d check(s) failed\n", g_fail);
    return 1;
  }
  std::printf("\nall native checks passed\n");
  return 0;
}
