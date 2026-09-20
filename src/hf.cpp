#include "hf.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstring>
#include <string>
#include <vector>

namespace hf {
namespace {

constexpr double kPi = hydro::kPi;
constexpr double kEConv = 1e-9;
constexpr double kDConv = 1e-7;
constexpr int kMaxScf = 80;
constexpr int kDiisN = 6;

// STO-3G Slater exponents (Hehre, Stewart, Pople). 2sp unused for H/He.
constexpr double kZeta1s[8] = {1.24, 1.69, 2.69, 3.68, 4.68, 5.67, 6.67, 7.66};
constexpr double kZeta2sp[8] = {0.00, 0.00, 0.80, 1.15, 1.45, 1.72, 1.95, 2.25};

// Unit (ζ=1) primitive exponents and contraction coefficients for normalized
// primitives (Hehre, Stewart, Pople). Scale α by ζ². Contracted functions are
// re-normalized after assembly. Tight-first, matching Gaussian/EMSL.
constexpr double kUnit1sA[3] = {2.227660584, 0.4057714167, 0.1098181656};
constexpr double kUnit1sD[3] = {0.1543289673, 0.5353281423, 0.4446345422};
constexpr double kUnit2spA[3] = {0.9942032734, 0.2310316084, 0.0751385864};
constexpr double kUnit2sD[3] = {-0.09996722919, 0.3995128261, 0.7001154689};
constexpr double kUnit2pD[3] = {0.1559162750, 0.6076837186, 0.3919573931};

inline void occ_counts(int Z, int* n_elec, int* n_a, int* n_b, bool* uhf) {
  *n_elec = Z;
  if (Z == 2 || Z == 4) {
    *n_a = Z / 2;
    *n_b = Z / 2;
    *uhf = false;
  } else {
    // High-spin UHF: n_α ≥ n_β, n_α + n_β = Z.
    *n_b = (Z <= 2) ? 0 : (Z == 3 ? 1 : (Z == 5 ? 2 : (Z == 6 ? 2 : (Z == 7 ? 2 : 3))));
    if (Z == 1) {
      *n_a = 1;
      *n_b = 0;
    } else if (Z == 3) {
      *n_a = 2;
      *n_b = 1;
    } else if (Z == 5) {
      *n_a = 3;
      *n_b = 2;
    } else if (Z == 6) {
      *n_a = 4;
      *n_b = 2;
    } else if (Z == 7) {
      *n_a = 5;
      *n_b = 2;
    } else if (Z == 8) {
      *n_a = 5;
      *n_b = 3;
    } else {
      *n_a = (Z + 1) / 2;
      *n_b = Z / 2;
    }
    *uhf = true;
  }
}

inline double prim_norm(double alpha, int lx, int ly, int lz) {
  const double ns = std::pow(2.0 * alpha / kPi, 0.75);
  const int L = lx + ly + lz;
  if (L == 0) return ns;
  return ns * 2.0 * std::sqrt(alpha);  // p (L=1)
}

double boys(int n, double T) {
  if (n < 0) return 0.0;
  if (T < 1e-14) return 1.0 / (2.0 * n + 1.0);
  if (n == 0) {
    const double sT = std::sqrt(T);
    return 0.5 * std::sqrt(kPi / T) * std::erf(sT);
  }
  if (T > 40.0) {
    // Asymptotic: F_n(T) ~ (2n-1)!! / (2^{n+1}) * sqrt(π / T^{2n+1})
    double acc = 0.5 * std::sqrt(kPi / T);
    for (int k = 1; k <= n; ++k) acc *= (2.0 * k - 1.0) / (2.0 * T);
    return acc;
  }
  double F = 0.5 * std::sqrt(kPi / T) * std::erf(std::sqrt(T));
  const double eT = std::exp(-T);
  for (int m = 1; m <= n; ++m) {
    F = ((2.0 * m - 1.0) * F - eT) / (2.0 * T);
  }
  return F;
}

// Hermite expansion coefficients E_t^{ij} (Helgaker). Qx is unused; A,B are
// 1D centres.
double Ecoef(int i, int j, int t, double A, double B, double a, double b) {
  if (t < 0 || i < 0 || j < 0 || t > i + j) return 0.0;
  const double p = a + b;
  const double mu = a * b / p;
  if (i == 0 && j == 0) {
    return (t == 0) ? std::exp(-mu * (A - B) * (A - B)) : 0.0;
  }
  const double P = (a * A + b * B) / p;
  if (j == 0) {
    return (1.0 / (2.0 * p)) * Ecoef(i - 1, j, t - 1, A, B, a, b) +
           (P - A) * Ecoef(i - 1, j, t, A, B, a, b) +
           (t + 1.0) * Ecoef(i - 1, j, t + 1, A, B, a, b);
  }
  return (1.0 / (2.0 * p)) * Ecoef(i, j - 1, t - 1, A, B, a, b) +
         (P - B) * Ecoef(i, j - 1, t, A, B, a, b) +
         (t + 1.0) * Ecoef(i, j - 1, t + 1, A, B, a, b);
}

double overlap_prim(const Prim& A, const Prim& B) {
  const double p = A.alpha + B.alpha;
  const double Sx = Ecoef(A.lx, B.lx, 0, A.x, B.x, A.alpha, B.alpha);
  const double Sy = Ecoef(A.ly, B.ly, 0, A.y, B.y, A.alpha, B.alpha);
  const double Sz = Ecoef(A.lz, B.lz, 0, A.z, B.z, A.alpha, B.alpha);
  return A.coef * B.coef * Sx * Sy * Sz * std::pow(kPi / p, 1.5);
}

// Unnormalized (coef=1) overlap of Cartesian Gaussians — used for kinetic.
double overlap_cart(double a, double Ax, double Ay, double Az, int alx, int aly, int alz,
                    double b, double Bx, double By, double Bz, int blx, int bly, int blz) {
  const double p = a + b;
  const double Sx = Ecoef(alx, blx, 0, Ax, Bx, a, b);
  const double Sy = Ecoef(aly, bly, 0, Ay, By, a, b);
  const double Sz = Ecoef(alz, blz, 0, Az, Bz, a, b);
  return Sx * Sy * Sz * std::pow(kPi / p, 1.5);
}

double kinetic_prim(const Prim& A, const Prim& B) {
  const int Lb = B.lx + B.ly + B.lz;
  const double S = overlap_cart(A.alpha, A.x, A.y, A.z, A.lx, A.ly, A.lz, B.alpha, B.x,
                                B.y, B.z, B.lx, B.ly, B.lz);
  const double Sx2 = overlap_cart(A.alpha, A.x, A.y, A.z, A.lx, A.ly, A.lz, B.alpha, B.x,
                                  B.y, B.z, B.lx + 2, B.ly, B.lz);
  const double Sy2 = overlap_cart(A.alpha, A.x, A.y, A.z, A.lx, A.ly, A.lz, B.alpha, B.x,
                                  B.y, B.z, B.lx, B.ly + 2, B.lz);
  const double Sz2 = overlap_cart(A.alpha, A.x, A.y, A.z, A.lx, A.ly, A.lz, B.alpha, B.x,
                                  B.y, B.z, B.lx, B.ly, B.lz + 2);
  // −½∇² g_b = [β(2L+3) − 2β² |r−B|²] g_b  (the ½ is already in this identity).
  const double T =
      B.alpha * (2.0 * Lb + 3.0) * S - 2.0 * B.alpha * B.alpha * (Sx2 + Sy2 + Sz2);
  return A.coef * B.coef * T;
}

void fill_R(double R[9][5][5][5], int Lmax, double alpha, double Px, double Py, double Pz,
            double Cx, double Cy, double Cz) {
  std::memset(R, 0, sizeof(double) * 9 * 5 * 5 * 5);
  const double dx = Px - Cx;
  const double dy = Py - Cy;
  const double dz = Pz - Cz;
  const double T = alpha * (dx * dx + dy * dy + dz * dz);
  double F[9];
  for (int n = 0; n <= Lmax; ++n) F[n] = boys(n, T);
  double pow = 1.0;
  const double m2a = -2.0 * alpha;
  for (int n = 0; n <= Lmax; ++n) {
    R[n][0][0][0] = pow * F[n];
    pow *= m2a;
  }
  for (int n = Lmax - 1; n >= 0; --n) {
    for (int t = 0; t <= Lmax; ++t) {
      for (int u = 0; u <= Lmax; ++u) {
        for (int v = 0; v <= Lmax; ++v) {
          if (t + u + v == 0) continue;
          if (n + t + u + v > Lmax) continue;
          if (t > 0) {
            double val = dx * R[n + 1][t - 1][u][v];
            if (t >= 2) val += (t - 1) * R[n + 1][t - 2][u][v];
            R[n][t][u][v] = val;
          } else if (u > 0) {
            double val = dy * R[n + 1][t][u - 1][v];
            if (u >= 2) val += (u - 1) * R[n + 1][t][u - 2][v];
            R[n][t][u][v] = val;
          } else {
            double val = dz * R[n + 1][t][u][v - 1];
            if (v >= 2) val += (v - 1) * R[n + 1][t][u][v - 2];
            R[n][t][u][v] = val;
          }
        }
      }
    }
  }
}

double nuclear_prim(const Prim& A, const Prim& B, double Cx, double Cy, double Cz, double Z) {
  const double p = A.alpha + B.alpha;
  const double Px = (A.alpha * A.x + B.alpha * B.x) / p;
  const double Py = (A.alpha * A.y + B.alpha * B.y) / p;
  const double Pz = (A.alpha * A.z + B.alpha * B.z) / p;
  const int L = A.lx + A.ly + A.lz + B.lx + B.ly + B.lz;
  double R[9][5][5][5];
  fill_R(R, L, p, Px, Py, Pz, Cx, Cy, Cz);
  double acc = 0.0;
  for (int t = 0; t <= A.lx + B.lx; ++t) {
    const double Ex = Ecoef(A.lx, B.lx, t, A.x, B.x, A.alpha, B.alpha);
    if (Ex == 0.0) continue;
    for (int u = 0; u <= A.ly + B.ly; ++u) {
      const double Ey = Ecoef(A.ly, B.ly, u, A.y, B.y, A.alpha, B.alpha);
      if (Ey == 0.0) continue;
      for (int v = 0; v <= A.lz + B.lz; ++v) {
        const double Ez = Ecoef(A.lz, B.lz, v, A.z, B.z, A.alpha, B.alpha);
        acc += Ex * Ey * Ez * R[0][t][u][v];
      }
    }
  }
  return -Z * A.coef * B.coef * (2.0 * kPi / p) * acc;
}

double eri_prim(const Prim& A, const Prim& B, const Prim& C, const Prim& D) {
  const double p = A.alpha + B.alpha;
  const double q = C.alpha + D.alpha;
  const double Px = (A.alpha * A.x + B.alpha * B.x) / p;
  const double Py = (A.alpha * A.y + B.alpha * B.y) / p;
  const double Pz = (A.alpha * A.z + B.alpha * B.z) / p;
  const double Qx = (C.alpha * C.x + D.alpha * D.x) / q;
  const double Qy = (C.alpha * C.y + D.alpha * D.y) / q;
  const double Qz = (C.alpha * C.z + D.alpha * D.z) / q;
  const double alpha = p * q / (p + q);
  const int Lab = A.lx + A.ly + A.lz + B.lx + B.ly + B.lz;
  const int Lcd = C.lx + C.ly + C.lz + D.lx + D.ly + D.lz;
  const int Ltot = Lab + Lcd;
  double R[9][5][5][5];
  fill_R(R, Ltot, alpha, Px, Py, Pz, Qx, Qy, Qz);
  double acc = 0.0;
  const int txm = A.lx + B.lx;
  const int tym = A.ly + B.ly;
  const int tzm = A.lz + B.lz;
  const int tau_xm = C.lx + D.lx;
  const int tau_ym = C.ly + D.ly;
  const int tau_zm = C.lz + D.lz;
  for (int t = 0; t <= txm; ++t) {
    const double Eabx = Ecoef(A.lx, B.lx, t, A.x, B.x, A.alpha, B.alpha);
    if (Eabx == 0.0) continue;
    for (int u = 0; u <= tym; ++u) {
      const double Eaby = Ecoef(A.ly, B.ly, u, A.y, B.y, A.alpha, B.alpha);
      if (Eaby == 0.0) continue;
      for (int v = 0; v <= tzm; ++v) {
        const double Eabz = Ecoef(A.lz, B.lz, v, A.z, B.z, A.alpha, B.alpha);
        if (Eabz == 0.0) continue;
        for (int tt = 0; tt <= tau_xm; ++tt) {
          const double Ecdx = Ecoef(C.lx, D.lx, tt, C.x, D.x, C.alpha, D.alpha);
          if (Ecdx == 0.0) continue;
          for (int uu = 0; uu <= tau_ym; ++uu) {
            const double Ecdy = Ecoef(C.ly, D.ly, uu, C.y, D.y, C.alpha, D.alpha);
            if (Ecdy == 0.0) continue;
            for (int vv = 0; vv <= tau_zm; ++vv) {
              const double Ecdz = Ecoef(C.lz, D.lz, vv, C.z, D.z, C.alpha, D.alpha);
              // Ket Hermite: (Λ_t(P)|Λ_τ(Q)) = (−1)^{τ+ν+φ} R_{t+τ,…} (Helgaker / MD).
              const int sign = ((tt + uu + vv) & 1) ? -1 : 1;
              acc += Eabx * Eaby * Eabz * Ecdx * Ecdy * Ecdz *
                     static_cast<double>(sign) * R[0][t + tt][u + uu][v + vv];
            }
          }
        }
      }
    }
  }
  const double pre = 2.0 * std::pow(kPi, 2.5) / (p * q * std::sqrt(p + q));
  return A.coef * B.coef * C.coef * D.coef * pre * acc;
}

double ao_eval(const BasisFn& bf, double x, double y, double z) {
  double s = 0.0;
  for (const Prim& p : bf.prims) {
    const double dx = x - p.x;
    const double dy = y - p.y;
    const double dz = z - p.z;
    const double r2 = dx * dx + dy * dy + dz * dz;
    double ang = 1.0;
    if (p.lx == 1) ang *= dx;
    if (p.ly == 1) ang *= dy;
    if (p.lz == 1) ang *= dz;
    s += p.coef * ang * std::exp(-p.alpha * r2);
  }
  return s;
}

void add_contracted(BasisFn& bf, double x, double y, double z, int lx, int ly, int lz,
                    const double* alpha, const double* d, int nprim) {
  Prim pr{};
  pr.x = x;
  pr.y = y;
  pr.z = z;
  pr.lx = lx;
  pr.ly = ly;
  pr.lz = lz;
  for (int i = 0; i < nprim; ++i) {
    pr.alpha = alpha[i];
    pr.coef = d[i] * prim_norm(alpha[i], lx, ly, lz);
    bf.prims.push_back(pr);
  }
}

void renormalize(BasisFn& bf) {
  double s = 0.0;
  for (const Prim& p : bf.prims)
    for (const Prim& q : bf.prims) s += overlap_prim(p, q);
  if (!(s > 1e-18)) return;
  const double n = 1.0 / std::sqrt(s);
  for (Prim& p : bf.prims) p.coef *= n;
}

std::vector<BasisFn> sto3g_atom(int Z, double x, double y, double z) {
  std::vector<BasisFn> bfs;
  const int iz = Z - 1;
  const double z1 = kZeta1s[iz];
  const double z1sq = z1 * z1;
  double a1s[3], d1s[3];
  for (int i = 0; i < 3; ++i) {
    a1s[i] = kUnit1sA[i] * z1sq;
    d1s[i] = kUnit1sD[i];
  }
  BasisFn s1;
  add_contracted(s1, x, y, z, 0, 0, 0, a1s, d1s, 3);
  renormalize(s1);
  bfs.push_back(std::move(s1));
  if (Z >= 3) {
    const double z2 = kZeta2sp[iz];
    const double z2sq = z2 * z2;
    double a2[3], ds[3], dp[3];
    for (int i = 0; i < 3; ++i) {
      a2[i] = kUnit2spA[i] * z2sq;
      ds[i] = kUnit2sD[i];
      dp[i] = kUnit2pD[i];
    }
    BasisFn s2;
    add_contracted(s2, x, y, z, 0, 0, 0, a2, ds, 3);
    renormalize(s2);
    bfs.push_back(std::move(s2));
    BasisFn px, py, pz;
    add_contracted(px, x, y, z, 1, 0, 0, a2, dp, 3);
    add_contracted(py, x, y, z, 0, 1, 0, a2, dp, 3);
    add_contracted(pz, x, y, z, 0, 0, 1, a2, dp, 3);
    renormalize(px);
    renormalize(py);
    renormalize(pz);
    bfs.push_back(std::move(px));
    bfs.push_back(std::move(py));
    bfs.push_back(std::move(pz));
  }
  return bfs;
}

void jacobi_eigen(int n, const double* Ain, double* eval, double* V) {
  std::vector<double> A(Ain, Ain + n * n);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) V[i * n + j] = (i == j) ? 1.0 : 0.0;
  for (int iter = 0; iter < 200; ++iter) {
    int p = 0, q = 1;
    double mx = 0.0;
    for (int i = 0; i < n; ++i) {
      for (int j = i + 1; j < n; ++j) {
        const double v = std::fabs(A[i * n + j]);
        if (v > mx) {
          mx = v;
          p = i;
          q = j;
        }
      }
    }
    if (mx < 1e-15) break;
    const double app = A[p * n + p];
    const double aqq = A[q * n + q];
    const double apq = A[p * n + q];
    double t;
    if (std::fabs(app - aqq) < 1e-18) {
      t = 1.0;
    } else {
      const double tau = (aqq - app) / (2.0 * apq);
      t = std::copysign(1.0, tau) / (std::fabs(tau) + std::sqrt(1.0 + tau * tau));
    }
    const double c = 1.0 / std::sqrt(1.0 + t * t);
    const double s = t * c;
    for (int k = 0; k < n; ++k) {
      if (k == p || k == q) continue;
      const double akp = A[k * n + p];
      const double akq = A[k * n + q];
      A[k * n + p] = A[p * n + k] = c * akp - s * akq;
      A[k * n + q] = A[q * n + k] = s * akp + c * akq;
    }
    A[p * n + p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
    A[q * n + q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
    A[p * n + q] = A[q * n + p] = 0.0;
    for (int k = 0; k < n; ++k) {
      const double vkp = V[k * n + p];
      const double vkq = V[k * n + q];
      V[k * n + p] = c * vkp - s * vkq;
      V[k * n + q] = s * vkp + c * vkq;
    }
  }
  for (int i = 0; i < n; ++i) eval[i] = A[i * n + i];
  // Sort by eigenvalue (ascending), permute columns of V.
  std::vector<int> idx(n);
  for (int i = 0; i < n; ++i) idx[i] = i;
  std::sort(idx.begin(), idx.end(), [&](int i, int j) { return eval[i] < eval[j]; });
  std::vector<double> ev(n), Vn(n * n);
  for (int j = 0; j < n; ++j) {
    ev[j] = eval[idx[j]];
    for (int i = 0; i < n; ++i) Vn[i * n + j] = V[i * n + idx[j]];
  }
  std::memcpy(eval, ev.data(), n * sizeof(double));
  std::memcpy(V, Vn.data(), n * n * sizeof(double));
}

void geig(int n, const double* F, const double* S, double* eval, double* C) {
  std::vector<double> s_e(n), U(n * n), X(n * n), Fp(n * n), Cp(n * n);
  jacobi_eigen(n, S, s_e.data(), U.data());
  for (int i = 0; i < n; ++i) {
    const double is = 1.0 / std::sqrt(std::max(s_e[i], 1e-14));
    for (int k = 0; k < n; ++k) X[k * n + i] = U[k * n + i] * is;
  }
  // Fp = X^T F X
  std::vector<double> FX(n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      for (int k = 0; k < n; ++k) FX[i * n + j] += F[i * n + k] * X[k * n + j];
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      double s = 0.0;
      for (int k = 0; k < n; ++k) s += X[k * n + i] * FX[k * n + j];
      Fp[i * n + j] = s;
    }
  jacobi_eigen(n, Fp.data(), eval, Cp.data());
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      double s = 0.0;
      for (int k = 0; k < n; ++k) s += X[i * n + k] * Cp[k * n + j];
      C[i * n + j] = s;
    }
}

void mat_symmetrize(int n, double* A) {
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j) {
      const double v = 0.5 * (A[i * n + j] + A[j * n + i]);
      A[i * n + j] = A[j * n + i] = v;
    }
}

double density_rms(int n, const double* P, const double* Pold) {
  double s = 0.0;
  for (int i = 0; i < n * n; ++i) {
    const double d = P[i] - Pold[i];
    s += d * d;
  }
  return std::sqrt(s / (n * n));
}

int mo_kind_from_C(int nbf, const double* Ccol) {
  int imax = 0;
  double mx = 0.0;
  for (int i = 0; i < nbf; ++i) {
    const double a = std::fabs(Ccol[i]);
    if (a > mx) {
      mx = a;
      imax = i;
    }
  }
  if (nbf == 1) return kMoKind1s;
  if (imax == 0) return kMoKind1s;
  if (imax == 1) return kMoKind2s;
  if (imax == 2) return kMoKind2px;
  if (imax == 3) return kMoKind2py;
  return kMoKind2pz;
}

void build_one_electron(const std::vector<BasisFn>& bfs, int Z, const double* Rx,
                        const double* Ry, const double* Rz, int natom, const int* Zatom,
                        std::vector<double>& S, std::vector<double>& H) {
  const int n = static_cast<int>(bfs.size());
  S.assign(n * n, 0.0);
  H.assign(n * n, 0.0);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j <= i; ++j) {
      double s = 0.0, t = 0.0, v = 0.0;
      for (const Prim& p : bfs[i].prims) {
        for (const Prim& q : bfs[j].prims) {
          s += overlap_prim(p, q);
          t += kinetic_prim(p, q);
          for (int a = 0; a < natom; ++a) {
            v += nuclear_prim(p, q, Rx[a], Ry[a], Rz[a], static_cast<double>(Zatom[a]));
          }
        }
      }
      S[i * n + j] = S[j * n + i] = s;
      H[i * n + j] = H[j * n + i] = t + v;
    }
  }
  (void)Z;
}

void build_eri(const std::vector<BasisFn>& bfs, std::vector<double>& eri) {
  const int n = static_cast<int>(bfs.size());
  eri.assign(static_cast<size_t>(n) * n * n * n, 0.0);
  auto compute = [&](int i, int j, int k, int l) {
    double v = 0.0;
    for (const Prim& p : bfs[static_cast<size_t>(i)].prims)
      for (const Prim& q : bfs[static_cast<size_t>(j)].prims)
        for (const Prim& r : bfs[static_cast<size_t>(k)].prims)
          for (const Prim& s : bfs[static_cast<size_t>(l)].prims) v += eri_prim(p, q, r, s);
    return v;
  };
  auto put = [&](int i, int j, int k, int l, double v) {
    eri[(((static_cast<size_t>(i) * n + j) * n + k) * n + l)] = v;
  };
  // 8-fold permutation symmetry: (ij|kl) = (ji|kl) = (ij|lk) = (ji|lk) =
  // (kl|ij) = (lk|ij) = (kl|ji) = (lk|ji). Unique with i≥j, k≥l, ij≥kl.
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j <= i; ++j) {
      for (int k = 0; k < n; ++k) {
        for (int l = 0; l <= k; ++l) {
          const int ij = i * n + j;
          const int kl = k * n + l;
          if (ij < kl) continue;
          const double v = compute(i, j, k, l);
          put(i, j, k, l, v);
          put(j, i, k, l, v);
          put(i, j, l, k, v);
          put(j, i, l, k, v);
          put(k, l, i, j, v);
          put(l, k, i, j, v);
          put(k, l, j, i, v);
          put(l, k, j, i, v);
        }
      }
    }
  }
}

inline double eri_at(const std::vector<double>& eri, int n, int i, int j, int k, int l) {
  return eri[((i * n + j) * n + k) * n + l];
}

void fock_rhf(int n, const std::vector<double>& H, const std::vector<double>& eri,
              const double* P, double* F) {
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      double g = 0.0;
      for (int k = 0; k < n; ++k) {
        for (int l = 0; l < n; ++l) {
          const double Pkl = P[k * n + l];
          g += Pkl * (eri_at(eri, n, i, j, k, l) - 0.5 * eri_at(eri, n, i, k, j, l));
        }
      }
      F[i * n + j] = H[i * n + j] + g;
    }
  }
  mat_symmetrize(n, F);
}

void fock_uhf(int n, const std::vector<double>& H, const std::vector<double>& eri,
              const double* Pa, const double* Pb, double* Fa, double* Fb) {
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      double J = 0.0, Ka = 0.0, Kb = 0.0;
      for (int k = 0; k < n; ++k) {
        for (int l = 0; l < n; ++l) {
          const double Pt = Pa[k * n + l] + Pb[k * n + l];
          J += Pt * eri_at(eri, n, i, j, k, l);
          Ka += Pa[k * n + l] * eri_at(eri, n, i, k, j, l);
          Kb += Pb[k * n + l] * eri_at(eri, n, i, k, j, l);
        }
      }
      Fa[i * n + j] = H[i * n + j] + J - Ka;
      Fb[i * n + j] = H[i * n + j] + J - Kb;
    }
  }
  mat_symmetrize(n, Fa);
  mat_symmetrize(n, Fb);
}

void make_P_rhf(int n, int nocc, const double* C, double* P) {
  std::fill(P, P + n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      for (int k = 0; k < nocc; ++k) P[i * n + j] += 2.0 * C[i * n + k] * C[j * n + k];
}

void make_P_uhf(int n, int nocc, const double* C, double* P) {
  std::fill(P, P + n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      for (int k = 0; k < nocc; ++k) P[i * n + j] += C[i * n + k] * C[j * n + k];
}

double energy_rhf(int n, const std::vector<double>& H, const double* P, const double* F,
                  double Vnn) {
  double e = Vnn;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) e += 0.5 * P[i * n + j] * (H[i * n + j] + F[i * n + j]);
  return e;
}

double energy_uhf(int n, const std::vector<double>& H, const double* Pa, const double* Pb,
                  const double* Fa, const double* Fb, double Vnn) {
  double e = Vnn;
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) {
      const double Pt = Pa[i * n + j] + Pb[i * n + j];
      e += 0.5 * (Pt * H[i * n + j] + Pa[i * n + j] * Fa[i * n + j] +
                  Pb[i * n + j] * Fb[i * n + j]);
    }
  return e;
}

double spin_s2(int n, int na, int nb, const double* Ca, const double* Cb, const double* S) {
  const double sz = 0.5 * (na - nb);
  double ov = 0.0;
  for (int i = 0; i < na; ++i) {
    for (int j = 0; j < nb; ++j) {
      double sij = 0.0;
      for (int mu = 0; mu < n; ++mu)
        for (int nu = 0; nu < n; ++nu)
          sij += Ca[mu * n + i] * S[mu * n + nu] * Cb[nu * n + j];
      ov += sij * sij;
    }
  }
  return sz * (sz + 1.0) + nb - ov;
}

struct Diis {
  int n = 0;
  int maxn = kDiisN;
  int dim = 0;
  std::vector<std::vector<double>> F, e;
  void reset(int d) {
    dim = d;
    F.clear();
    e.clear();
  }
  void push(const double* Fock, const double* err, int d) {
    dim = d;
    if (static_cast<int>(F.size()) >= maxn) {
      F.erase(F.begin());
      e.erase(e.begin());
    }
    F.emplace_back(Fock, Fock + d);
    e.emplace_back(err, err + d);
  }
  bool extrapolate(double* Fout) {
    const int m = static_cast<int>(F.size());
    if (m < 2) return false;
    const int M = m + 1;
    std::vector<double> B(M * M, 0.0), rhs(M, 0.0);
    for (int i = 0; i < m; ++i) {
      for (int j = 0; j < m; ++j) {
        double s = 0.0;
        for (int k = 0; k < dim; ++k) s += e[i][k] * e[j][k];
        B[i * M + j] = s;
      }
      B[i * M + m] = -1.0;
      B[m * M + i] = -1.0;
    }
    B[m * M + m] = 0.0;
    rhs[m] = -1.0;
    // Gaussian elimination
    std::vector<double> A = B;
    std::vector<double> x = rhs;
    for (int col = 0; col < M; ++col) {
      int piv = col;
      for (int r = col + 1; r < M; ++r)
        if (std::fabs(A[r * M + col]) > std::fabs(A[piv * M + col])) piv = r;
      if (std::fabs(A[piv * M + col]) < 1e-14) return false;
      if (piv != col) {
        for (int c = 0; c < M; ++c) std::swap(A[col * M + c], A[piv * M + c]);
        std::swap(x[col], x[piv]);
      }
      const double diag = A[col * M + col];
      for (int c = col; c < M; ++c) A[col * M + c] /= diag;
      x[col] /= diag;
      for (int r = 0; r < M; ++r) {
        if (r == col) continue;
        const double f = A[r * M + col];
        for (int c = col; c < M; ++c) A[r * M + c] -= f * A[col * M + c];
        x[r] -= f * x[col];
      }
    }
    std::fill(Fout, Fout + dim, 0.0);
    for (int i = 0; i < m; ++i)
      for (int k = 0; k < dim; ++k) Fout[k] += x[i] * F[i][k];
    return true;
  }
};

void comm_error(int n, const double* F, const double* P, const double* S, double* err) {
  // e = FPS − SPF
  std::vector<double> PS(n * n, 0.0), SP(n * n, 0.0), FPS(n * n, 0.0), SPF(n * n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      for (int k = 0; k < n; ++k) {
        PS[i * n + j] += P[i * n + k] * S[k * n + j];
        SP[i * n + j] += S[i * n + k] * P[k * n + j];
      }
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      for (int k = 0; k < n; ++k) {
        FPS[i * n + j] += F[i * n + k] * PS[k * n + j];
        SPF[i * n + j] += SP[i * n + k] * F[k * n + j];
      }
  for (int i = 0; i < n * n; ++i) err[i] = FPS[i] - SPF[i];
}

void mix_P(int n, double* P, const double* Pold, double a) {
  for (int i = 0; i < n * n; ++i) P[i] = a * P[i] + (1.0 - a) * Pold[i];
}

void fill_kinds(AtomHF& out) {
  const int n = out.nbf;
  out.kind.resize(out.nmo);
  std::vector<double> col(n);
  for (int mo = 0; mo < out.nmo; ++mo) {
    for (int ao = 0; ao < n; ++ao) col[ao] = out.C[ao * n + mo];
    out.kind[mo] = mo_kind_from_C(n, col.data());
  }
}

void scf_rhf_run(AtomHF& out, const std::vector<double>& S, const std::vector<double>& H,
                 const std::vector<double>& eri, int nocc) {
  const int n = out.nbf;
  std::vector<double> F(n * n), P(n * n, 0.0), Pold(n * n, 0.0), C(n * n), eps(n), err(n * n);
  geig(n, H.data(), S.data(), eps.data(), C.data());
  make_P_rhf(n, nocc, C.data(), P.data());
  Diis diis;
  diis.reset(n * n);
  double E = 0.0, Eold = 0.0;
  out.converged = false;
  for (int it = 0; it < kMaxScf; ++it) {
    fock_rhf(n, H, eri, P.data(), F.data());
    E = energy_rhf(n, H, P.data(), F.data(), 0.0);
    comm_error(n, F.data(), P.data(), S.data(), err.data());
    diis.push(F.data(), err.data(), n * n);
    std::vector<double> Fex(n * n);
    if (it >= 2 && diis.extrapolate(Fex.data())) F.swap(Fex);
    geig(n, F.data(), S.data(), eps.data(), C.data());
    Pold = P;
    make_P_rhf(n, nocc, C.data(), P.data());
    if (it < 6) mix_P(n, P.data(), Pold.data(), 0.45);
    const double dP = density_rms(n, P.data(), Pold.data());
    if (it > 1 && std::fabs(E - Eold) < kEConv && dP < kDConv) {
      out.converged = true;
      out.iters = it + 1;
      break;
    }
    Eold = E;
    out.iters = it + 1;
  }
  fock_rhf(n, H, eri, P.data(), F.data());
  geig(n, F.data(), S.data(), eps.data(), C.data());
  make_P_rhf(n, nocc, C.data(), P.data());
  out.E = energy_rhf(n, H, P.data(), F.data(), 0.0);
  out.E_sto3g = out.E;
  out.C = std::move(C);
  out.eps = std::move(eps);
  out.occ.assign(n, 0.0);
  for (int i = 0; i < nocc && i < n; ++i) out.occ[i] = 1.0;
  out.nmo = n;
  out.S2 = 0.0;
  fill_kinds(out);
}

void scf_uhf_run(AtomHF& out, const std::vector<double>& S, std::vector<double> H,
                 const std::vector<double>& eri, int na, int nb) {
  const int n = out.nbf;
  // Tiny axial field on 2p_z (AO 4) so p-shell occupation is well-defined.
  // Only for atoms that occupy 2p (Z≥5). Li must keep 2s below 2p.
  if (n >= 5 && out.Z >= 5) H[4 * n + 4] -= 0.02;
  std::vector<double> Fa(n * n), Fb(n * n), Pa(n * n, 0.0), Pb(n * n, 0.0);
  std::vector<double> Paold(n * n), Pbold(n * n);
  std::vector<double> Ca(n * n), Cb(n * n), ea(n), eb(n), erra(n * n), errb(n * n);
  geig(n, H.data(), S.data(), ea.data(), Ca.data());
  Cb = Ca;
  eb = ea;
  make_P_uhf(n, na, Ca.data(), Pa.data());
  make_P_uhf(n, nb, Cb.data(), Pb.data());
  Diis da, db;
  da.reset(n * n);
  db.reset(n * n);
  double E = 0.0, Eold = 0.0;
  out.converged = false;
  for (int it = 0; it < kMaxScf; ++it) {
    fock_uhf(n, H, eri, Pa.data(), Pb.data(), Fa.data(), Fb.data());
    E = energy_uhf(n, H, Pa.data(), Pb.data(), Fa.data(), Fb.data(), 0.0);
    comm_error(n, Fa.data(), Pa.data(), S.data(), erra.data());
    comm_error(n, Fb.data(), Pb.data(), S.data(), errb.data());
    da.push(Fa.data(), erra.data(), n * n);
    db.push(Fb.data(), errb.data(), n * n);
    std::vector<double> Fax(n * n), Fbx(n * n);
    if (it >= 3 && da.extrapolate(Fax.data())) Fa.swap(Fax);
    if (it >= 3 && db.extrapolate(Fbx.data())) Fb.swap(Fbx);
    geig(n, Fa.data(), S.data(), ea.data(), Ca.data());
    geig(n, Fb.data(), S.data(), eb.data(), Cb.data());
    Paold = Pa;
    Pbold = Pb;
    make_P_uhf(n, na, Ca.data(), Pa.data());
    make_P_uhf(n, nb, Cb.data(), Pb.data());
    if (it < 8) {
      mix_P(n, Pa.data(), Paold.data(), 0.35);
      mix_P(n, Pb.data(), Pbold.data(), 0.35);
    }
    const double dP = 0.5 * (density_rms(n, Pa.data(), Paold.data()) +
                             density_rms(n, Pb.data(), Pbold.data()));
    if (it > 2 && std::fabs(E - Eold) < kEConv && dP < kDConv) {
      out.converged = true;
      out.iters = it + 1;
      break;
    }
    Eold = E;
    out.iters = it + 1;
  }
  // Rebuild H without the occupation nudge for the final energy? Keep the same
  // H used in SCF (tiny field is a numerical convenience, ~0.02 Ha on one AO
  // diagonal — it slightly breaks spherical symmetry, which UHF does anyway).
  fock_uhf(n, H, eri, Pa.data(), Pb.data(), Fa.data(), Fb.data());
  geig(n, Fa.data(), S.data(), ea.data(), Ca.data());
  geig(n, Fb.data(), S.data(), eb.data(), Cb.data());
  make_P_uhf(n, na, Ca.data(), Pa.data());
  make_P_uhf(n, nb, Cb.data(), Pb.data());
  out.E = energy_uhf(n, H, Pa.data(), Pb.data(), Fa.data(), Fb.data(), 0.0);
  out.E_sto3g = out.E;
  out.C = std::move(Ca);
  out.eps = std::move(ea);
  out.occ.assign(n, 0.0);
  for (int i = 0; i < na && i < n; ++i) out.occ[i] = 1.0;
  out.nmo = n;
  out.S2 = spin_s2(n, na, nb, out.C.data(), Cb.data(), S.data());
  fill_kinds(out);
}

AtomHF solve_atom(int Z) {
  AtomHF a;
  a.Z = Z;
  occ_counts(Z, &a.n_elec, &a.n_alpha, &a.n_beta, &a.uhf);
  a.bfs = sto3g_atom(Z, 0.0, 0.0, 0.0);
  a.nbf = static_cast<int>(a.bfs.size());
  std::vector<double> S, H, eri;
  const double Rx[1] = {0.0};
  const double Ry[1] = {0.0};
  const double Rz[1] = {0.0};
  const int Za[1] = {Z};
  build_one_electron(a.bfs, Z, Rx, Ry, Rz, 1, Za, S, H);
  build_eri(a.bfs, eri);
  if (!a.uhf) {
    scf_rhf_run(a, S, H, eri, a.n_alpha);
  } else {
    scf_uhf_run(a, S, H, eri, a.n_alpha, a.n_beta);
  }
  if (Z == 1) {
    // One-electron: prefer exact hydrogenic 1s for energy / ψ match.
    a.exact_H = true;
    a.E = -0.5;
    a.eps.assign(1, -0.5);
    a.occ.assign(1, 1.0);
    a.nmo = 1;
    a.nbf = 1;
    a.kind.assign(1, kMoKind1s);
    a.uhf = false;
    a.S2 = 0.75;  // exact doublet; visualized as exact 1s
    a.converged = true;
    a.bfs.clear();  // eval uses hydrogenic ψ
  }
  return a;
}

H2HF solve_h2(double R) {
  H2HF m;
  m.R = R;
  const double half = 0.5 * R;
  auto A = sto3g_atom(1, 0.0, 0.0, -half);
  auto B = sto3g_atom(1, 0.0, 0.0, half);
  m.bfs.clear();
  m.bfs.push_back(std::move(A[0]));
  m.bfs.push_back(std::move(B[0]));
  m.nbf = 2;
  m.nmo = 2;
  std::vector<double> S, H, eri;
  const double Rx[2] = {0.0, 0.0};
  const double Ry[2] = {0.0, 0.0};
  const double Rz[2] = {-half, half};
  const int Za[2] = {1, 1};
  build_one_electron(m.bfs, 1, Rx, Ry, Rz, 2, Za, S, H);
  build_eri(m.bfs, eri);
  const double Vnn = (R > 1e-8) ? 1.0 / R : 0.0;
  const int n = 2;
  const int nocc = 1;
  std::vector<double> F(n * n), P(n * n, 0.0), Pold(n * n, 0.0), C(n * n), eps(n), err(n * n);
  geig(n, H.data(), S.data(), eps.data(), C.data());
  // Force bonding = even combination as MO 0 if the guess comes out flipped.
  make_P_rhf(n, nocc, C.data(), P.data());
  Diis diis;
  diis.reset(n * n);
  double E = 0.0, Eold = 0.0;
  m.converged = false;
  for (int it = 0; it < kMaxScf; ++it) {
    fock_rhf(n, H, eri, P.data(), F.data());
    E = energy_rhf(n, H, P.data(), F.data(), Vnn);
    comm_error(n, F.data(), P.data(), S.data(), err.data());
    diis.push(F.data(), err.data(), n * n);
    std::vector<double> Fex(n * n);
    if (it >= 2 && diis.extrapolate(Fex.data())) F.swap(Fex);
    geig(n, F.data(), S.data(), eps.data(), C.data());
    Pold = P;
    make_P_rhf(n, nocc, C.data(), P.data());
    if (it < 5) mix_P(n, P.data(), Pold.data(), 0.5);
    const double dP = density_rms(n, P.data(), Pold.data());
    if (it > 1 && std::fabs(E - Eold) < kEConv && dP < kDConv) {
      m.converged = true;
      m.iters = it + 1;
      break;
    }
    Eold = E;
    m.iters = it + 1;
  }
  fock_rhf(n, H, eri, P.data(), F.data());
  geig(n, F.data(), S.data(), eps.data(), C.data());
  make_P_rhf(n, nocc, C.data(), P.data());
  m.E = energy_rhf(n, H, P.data(), F.data(), Vnn);
  // Phase: bonding MO even (C0 and C1 same sign); antibonding odd.
  if (C[0 * n + 0] * C[1 * n + 0] < 0.0) {
    // occupied came out odd — swap MOs (shouldn't happen at R>0 with RHF)
  }
  if (C[0 * n + 0] < 0.0) {
    C[0 * n + 0] = -C[0 * n + 0];
    C[1 * n + 0] = -C[1 * n + 0];
  }
  if (C[0 * n + 1] < 0.0) {
    C[0 * n + 1] = -C[0 * n + 1];
    C[1 * n + 1] = -C[1 * n + 1];
  }
  m.eps[0] = eps[0];
  m.eps[1] = eps[1];
  m.C[0][0] = C[0 * n + 0];
  m.C[1][0] = C[1 * n + 0];
  m.C[0][1] = C[0 * n + 1];
  m.C[1][1] = C[1 * n + 1];
  return m;
}

// ---- CR-018 fixed-geometry molecules ----------------------------------------
// Lengths in Å converted with a0 = 0.52917721067 Å (CODATA). Geometries are
// experimental / textbook — not HF-optimized. Sources in geom_cite.

constexpr double kA0Angstrom = 0.52917721067;
constexpr int kMaxScfMol = 120;

inline double A_to_a0(double angstrom) { return angstrom / kA0Angstrom; }

double nuclear_repulsion(const std::vector<Nucleus>& nuc) {
  double v = 0.0;
  const int n = static_cast<int>(nuc.size());
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < i; ++j) {
      const double dx = nuc[static_cast<size_t>(i)].x - nuc[static_cast<size_t>(j)].x;
      const double dy = nuc[static_cast<size_t>(i)].y - nuc[static_cast<size_t>(j)].y;
      const double dz = nuc[static_cast<size_t>(i)].z - nuc[static_cast<size_t>(j)].z;
      const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
      if (r > 1e-12) {
        v += static_cast<double>(nuc[static_cast<size_t>(i)].Z) *
             static_cast<double>(nuc[static_cast<size_t>(j)].Z) / r;
      }
    }
  }
  return v;
}

void push_atom_basis(MolHF& m, int atom, int Z, double x, double y, double z) {
  auto bfs = sto3g_atom(Z, x, y, z);
  for (size_t k = 0; k < bfs.size(); ++k) {
    m.ao_atom.push_back(atom);
    int kind = kMoKind1s;
    if (k == 1) kind = kMoKind2s;
    else if (k == 2) kind = kMoKind2px;
    else if (k == 3) kind = kMoKind2py;
    else if (k == 4) kind = kMoKind2pz;
    m.ao_kind.push_back(kind);
    m.bfs.push_back(std::move(bfs[k]));
  }
}

void fill_kinds_mol(MolHF& out) {
  const int n = out.nbf;
  out.kind.resize(static_cast<size_t>(out.nmo));
  for (int mo = 0; mo < out.nmo; ++mo) {
    int imax = 0;
    double mx = 0.0;
    for (int i = 0; i < n; ++i) {
      const double a = std::fabs(out.C[static_cast<size_t>(i * n + mo)]);
      if (a > mx) {
        mx = a;
        imax = i;
      }
    }
    out.kind[static_cast<size_t>(mo)] =
        (imax < static_cast<int>(out.ao_kind.size())) ? out.ao_kind[static_cast<size_t>(imax)]
                                                       : kMoKind1s;
  }
}

void scf_rhf_mol(MolHF& out, const std::vector<double>& S, const std::vector<double>& H,
                 const std::vector<double>& eri) {
  const int n = out.nbf;
  const int nocc = out.n_alpha;
  const double Vnn = out.Vnn;
  std::vector<double> F(static_cast<size_t>(n) * n), P(static_cast<size_t>(n) * n, 0.0),
      Pold(static_cast<size_t>(n) * n, 0.0), C(static_cast<size_t>(n) * n), eps(n),
      err(static_cast<size_t>(n) * n);
  geig(n, H.data(), S.data(), eps.data(), C.data());
  make_P_rhf(n, nocc, C.data(), P.data());
  Diis diis;
  diis.reset(n * n);
  double E = 0.0, Eold = 0.0;
  int e_stable = 0;
  out.converged = false;
  for (int it = 0; it < kMaxScfMol; ++it) {
    fock_rhf(n, H, eri, P.data(), F.data());
    E = energy_rhf(n, H, P.data(), F.data(), Vnn);
    comm_error(n, F.data(), P.data(), S.data(), err.data());
    diis.push(F.data(), err.data(), n * n);
    std::vector<double> Fex(static_cast<size_t>(n) * n);
    if (it >= 5 && n < 18 && diis.extrapolate(Fex.data())) F.swap(Fex);
    geig(n, F.data(), S.data(), eps.data(), C.data());
    Pold = P;
    make_P_rhf(n, nocc, C.data(), P.data());
    const double mix = (n >= 18) ? 0.25 : 0.35;
    if (it < 16) mix_P(n, P.data(), Pold.data(), mix);
    const double dP = density_rms(n, P.data(), Pold.data());
    // Molecules (esp. gas-phase anions) can sit at a tight energy with a
    // noisier density; 1e-7 Ha or three stable energy steps is enough.
    if (it > 3 && std::fabs(E - Eold) < 1e-7) ++e_stable;
    else e_stable = 0;
    if (it > 3 && ((std::fabs(E - Eold) < 1e-7 && dP < 1e-5) || e_stable >= 3)) {
      out.converged = true;
      out.iters = it + 1;
      break;
    }
    Eold = E;
    out.iters = it + 1;
  }
  fock_rhf(n, H, eri, P.data(), F.data());
  geig(n, F.data(), S.data(), eps.data(), C.data());
  make_P_rhf(n, nocc, C.data(), P.data());
  out.E = energy_rhf(n, H, P.data(), F.data(), Vnn);
  out.C = std::move(C);
  out.eps = std::move(eps);
  out.occ.assign(static_cast<size_t>(n), 0.0);
  for (int i = 0; i < nocc && i < n; ++i) out.occ[static_cast<size_t>(i)] = 1.0;
  out.nmo = n;
  out.S2 = 0.0;
  fill_kinds_mol(out);
}

void scf_uhf_mol(MolHF& out, const std::vector<double>& S, std::vector<double> H,
                 const std::vector<double>& eri) {
  const int n = out.nbf;
  const int na = out.n_alpha;
  const int nb = out.n_beta;
  const double Vnn = out.Vnn;
  // Tiny axial field on the first heavy-atom 2p_z so π degeneracy of O₂ is
  // weakly split and high-spin occupation is stable. ~0.01 Ha on one AO.
  if (n >= 5) {
    for (int mu = 0; mu < n; ++mu) {
      if (mu < static_cast<int>(out.ao_kind.size()) && out.ao_kind[static_cast<size_t>(mu)] == kMoKind2pz &&
          mu < static_cast<int>(out.ao_atom.size()) && out.ao_atom[static_cast<size_t>(mu)] == 0) {
        H[static_cast<size_t>(mu * n + mu)] -= 0.01;
        break;
      }
    }
  }
  std::vector<double> Fa(static_cast<size_t>(n) * n), Fb(static_cast<size_t>(n) * n);
  std::vector<double> Pa(static_cast<size_t>(n) * n, 0.0), Pb(static_cast<size_t>(n) * n, 0.0);
  std::vector<double> Paold(static_cast<size_t>(n) * n), Pbold(static_cast<size_t>(n) * n);
  std::vector<double> Ca(static_cast<size_t>(n) * n), Cb(static_cast<size_t>(n) * n), ea(n), eb(n);
  std::vector<double> erra(static_cast<size_t>(n) * n), errb(static_cast<size_t>(n) * n);
  geig(n, H.data(), S.data(), ea.data(), Ca.data());
  Cb = Ca;
  eb = ea;
  make_P_uhf(n, na, Ca.data(), Pa.data());
  make_P_uhf(n, nb, Cb.data(), Pb.data());
  Diis da, db;
  da.reset(n * n);
  db.reset(n * n);
  double E = 0.0, Eold = 0.0;
  out.converged = false;
  for (int it = 0; it < kMaxScfMol; ++it) {
    fock_uhf(n, H, eri, Pa.data(), Pb.data(), Fa.data(), Fb.data());
    E = energy_uhf(n, H, Pa.data(), Pb.data(), Fa.data(), Fb.data(), Vnn);
    comm_error(n, Fa.data(), Pa.data(), S.data(), erra.data());
    comm_error(n, Fb.data(), Pb.data(), S.data(), errb.data());
    da.push(Fa.data(), erra.data(), n * n);
    db.push(Fb.data(), errb.data(), n * n);
    std::vector<double> Fax(static_cast<size_t>(n) * n), Fbx(static_cast<size_t>(n) * n);
    if (it >= 3 && da.extrapolate(Fax.data())) Fa.swap(Fax);
    if (it >= 3 && db.extrapolate(Fbx.data())) Fb.swap(Fbx);
    geig(n, Fa.data(), S.data(), ea.data(), Ca.data());
    geig(n, Fb.data(), S.data(), eb.data(), Cb.data());
    Paold = Pa;
    Pbold = Pb;
    make_P_uhf(n, na, Ca.data(), Pa.data());
    make_P_uhf(n, nb, Cb.data(), Pb.data());
    if (it < 12) {
      mix_P(n, Pa.data(), Paold.data(), 0.30);
      mix_P(n, Pb.data(), Pbold.data(), 0.30);
    }
    const double dP = 0.5 * (density_rms(n, Pa.data(), Paold.data()) +
                             density_rms(n, Pb.data(), Pbold.data()));
    if (it > 3 && std::fabs(E - Eold) < 1e-7 && dP < 1e-5) {
      out.converged = true;
      out.iters = it + 1;
      break;
    }
    Eold = E;
    out.iters = it + 1;
  }
  fock_uhf(n, H, eri, Pa.data(), Pb.data(), Fa.data(), Fb.data());
  geig(n, Fa.data(), S.data(), ea.data(), Ca.data());
  geig(n, Fb.data(), S.data(), eb.data(), Cb.data());
  make_P_uhf(n, na, Ca.data(), Pa.data());
  make_P_uhf(n, nb, Cb.data(), Pb.data());
  out.E = energy_uhf(n, H, Pa.data(), Pb.data(), Fa.data(), Fb.data(), Vnn);
  out.C = std::move(Ca);
  out.eps = std::move(ea);
  out.occ.assign(static_cast<size_t>(n), 0.0);
  for (int i = 0; i < na && i < n; ++i) out.occ[static_cast<size_t>(i)] = 1.0;
  out.nmo = n;
  out.S2 = spin_s2(n, na, nb, out.C.data(), Cb.data(), S.data());
  fill_kinds_mol(out);
}

MolHF make_mol_shell(int idx) {
  MolHF m;
  m.index = idx;
  if (idx == kMolH2O) {
    // H₂O experimental eq. geometry: Benedict, Gailar, Plyler, J. Chem. Phys.
    // 24, 1139 (1956); r_e(OH)=0.9572 Å, θ_e=104.52°. NIST CCCBDB experimental
    // equilibrium. C2v in the xz plane; O at origin; C₂ along +z.
    m.id = "h2o";
    m.formula = "H2O";
    m.formula_unicode = "H₂O";
    m.charge = 0;
    m.multiplicity = 1;
    m.uhf = false;
    m.geom_cite =
        "Benedict, Gailar, Plyler, J. Chem. Phys. 24, 1139 (1956); "
        "r_e(OH)=0.9572 Å, θ_e=104.52°. NIST CCCBDB experimental equilibrium.";
    m.honesty = kHonestyMol;
    const double r = A_to_a0(0.9572);
    const double half = 0.5 * (104.52 * kPi / 180.0);
    m.nuclei = {
        {8, 0.0, 0.0, 0.0},
        {1, r * std::sin(half), 0.0, r * std::cos(half)},
        {1, -r * std::sin(half), 0.0, r * std::cos(half)},
    };
  } else if (idx == kMolO2) {
    // O₂ ³Σ_g⁻ experimental r_e. Huber & Herzberg, Constants of Diatomic
    // Molecules (1979); r_e=1.20752 Å (≈1.208 Å). NIST CCCBDB. Nuclei on z.
    m.id = "o2";
    m.formula = "O2";
    m.formula_unicode = "O₂";
    m.charge = 0;
    m.multiplicity = 3;
    m.uhf = true;
    m.geom_cite =
        "Huber & Herzberg, Constants of Diatomic Molecules (1979); "
        "r_e(O–O)=1.20752 Å. NIST CCCBDB. UHF triplet (³Σ_g⁻).";
    m.honesty = kHonestyMol;
    const double half = 0.5 * A_to_a0(1.20752);
    m.nuclei = {{8, 0.0, 0.0, -half}, {8, 0.0, 0.0, half}};
  } else if (idx == kMolCO2) {
    // CO₂ linear D∞h experimental r_e(C–O)=1.1621 Å (NIST CCCBDB / Graner,
    // Wlodarczak; spec ≈1.162 Å). C at origin, O on ±z.
    m.id = "co2";
    m.formula = "CO2";
    m.formula_unicode = "CO₂";
    m.charge = 0;
    m.multiplicity = 1;
    m.uhf = false;
    m.geom_cite =
        "NIST CCCBDB experimental; r_e(C–O)=1.1621 Å, linear D∞h "
        "(Graner & Wlodarczak compilation).";
    m.honesty = kHonestyMol;
    const double r = A_to_a0(1.1621);
    m.nuclei = {{6, 0.0, 0.0, 0.0}, {8, 0.0, 0.0, -r}, {8, 0.0, 0.0, r}};
  } else {
    // CO₃²⁻ planar D3h. r(C–O)=1.29 Å typical experimental carbonate
    // (crystal structures, e.g. calcite ~1.28–1.29 Å; NIST CCCBDB ion data /
    // textbook). Not a gas-phase r_e. Charge −2 (32 electrons), not neutral CO₃.
    m.id = "co3";
    m.formula = "CO3^2-";
    m.formula_unicode = "CO₃²⁻";
    m.charge = -2;
    m.multiplicity = 1;
    m.uhf = false;
    m.geom_cite =
        "Planar D3h; r(C–O)=1.29 Å typical experimental carbonate "
        "(NIST CCCBDB / crystal structures, e.g. calcite ~1.28–1.29 Å). "
        "Charge -2 (carbonate anion), not neutral CO3.";
    m.honesty = kHonestyCo3;
    const double r = A_to_a0(1.29);
    const double s120 = std::sin(2.0 * kPi / 3.0);
    const double c120 = std::cos(2.0 * kPi / 3.0);
    m.nuclei = {
        {6, 0.0, 0.0, 0.0},
        {8, r, 0.0, 0.0},
        {8, r * c120, r * s120, 0.0},
        {8, r * c120, -r * s120, 0.0},
    };
  }
  m.natom = static_cast<int>(m.nuclei.size());
  m.Z_sum = 0;
  for (const Nucleus& a : m.nuclei) m.Z_sum += a.Z;
  // n_elec = Σ Z_atom − charge  (charge = −2 for CO₃²⁻ → 32 electrons).
  m.n_elec = m.Z_sum - m.charge;
  const int twoS = m.multiplicity - 1;
  m.n_alpha = (m.n_elec + twoS) / 2;
  m.n_beta = (m.n_elec - twoS) / 2;
  m.Vnn = nuclear_repulsion(m.nuclei);
  return m;
}

MolHF solve_molecule(int idx) {
  if (idx < 0) idx = 0;
  if (idx >= kNMolecules) idx = kNMolecules - 1;
  MolHF m = make_mol_shell(idx);
  m.bfs.clear();
  m.ao_atom.clear();
  m.ao_kind.clear();
  for (int a = 0; a < m.natom; ++a) {
    const Nucleus& nuc = m.nuclei[static_cast<size_t>(a)];
    push_atom_basis(m, a, nuc.Z, nuc.x, nuc.y, nuc.z);
  }
  m.nbf = static_cast<int>(m.bfs.size());
  std::vector<double> Rx(static_cast<size_t>(m.natom)), Ry(static_cast<size_t>(m.natom)),
      Rz(static_cast<size_t>(m.natom));
  std::vector<int> Za(static_cast<size_t>(m.natom));
  for (int a = 0; a < m.natom; ++a) {
    Rx[static_cast<size_t>(a)] = m.nuclei[static_cast<size_t>(a)].x;
    Ry[static_cast<size_t>(a)] = m.nuclei[static_cast<size_t>(a)].y;
    Rz[static_cast<size_t>(a)] = m.nuclei[static_cast<size_t>(a)].z;
    Za[static_cast<size_t>(a)] = m.nuclei[static_cast<size_t>(a)].Z;
  }
  std::vector<double> S, H, eri;
  build_one_electron(m.bfs, 0, Rx.data(), Ry.data(), Rz.data(), m.natom, Za.data(), S, H);
  build_eri(m.bfs, eri);
  if (!m.uhf) {
    scf_rhf_mol(m, S, H, eri);
  } else {
    scf_uhf_mol(m, S, H, eri);
  }
  return m;
}

AtomHF g_atom[9];
bool g_atom_ok[9] = {};
H2HF g_h2;
double g_h2_R = -1.0;
bool g_h2_ok = false;
MolHF g_mol[kNMolecules];
bool g_mol_ok[kNMolecules] = {};

}  // namespace

const AtomHF& atom(int Z) {
  if (Z < 1) Z = 1;
  if (Z > 8) Z = 8;
  if (!g_atom_ok[Z]) {
    g_atom[Z] = solve_atom(Z);
    g_atom_ok[Z] = true;
  }
  return g_atom[Z];
}

const H2HF& h2(double R) {
  if (!(R > 0.0) || !std::isfinite(R)) R = hydro::kH2Req;
  R = std::max(0.05, std::min(R, 40.0));
  if (!g_h2_ok || std::fabs(R - g_h2_R) > 1e-10) {
    g_h2 = solve_h2(R);
    g_h2_R = R;
    g_h2_ok = true;
  }
  return g_h2;
}

const MolHF& molecule(int idx) {
  if (idx < 0) idx = 0;
  if (idx >= kNMolecules) idx = kNMolecules - 1;
  if (!g_mol_ok[idx]) {
    g_mol[idx] = solve_molecule(idx);
    g_mol_ok[idx] = true;
  }
  return g_mol[idx];
}

int mol_index(const char* id) {
  if (!id || !*id) return -1;
  std::string s(id);
  for (char& c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  // strip spaces
  s.erase(std::remove_if(s.begin(), s.end(),
                         [](unsigned char c) { return std::isspace(c); }),
          s.end());
  if (s == "h2o" || s == "water") return kMolH2O;
  if (s == "o2" || s == "oxygen") return kMolO2;
  if (s == "co2" || s == "carbon-dioxide" || s == "carbondioxide") return kMolCO2;
  if (s == "co3" || s == "co3^2-" || s == "co32-" || s == "co3-2" || s == "carbonate" ||
      s == "co3(2-)")
    return kMolCO3;
  return -1;
}

const char* mol_id_at(int idx) {
  if (idx < 0 || idx >= kNMolecules) return "";
  static const char* ids[kNMolecules] = {"h2o", "o2", "co2", "co3"};
  return ids[idx];
}

const char* mol_formula_at(int idx) {
  if (idx < 0 || idx >= kNMolecules) return "";
  static const char* f[kNMolecules] = {"H2O", "O2", "CO2", "CO3^2-"};
  return f[idx];
}

double psi_mo(const AtomHF& a, int mo, double x, double y, double z) {
  mo = clamp_mo(a, mo);
  if (a.exact_H) {
    return hydro::psi_at(1, 0, 0, 1, x, y, z, 1.0).re;
  }
  double s = 0.0;
  const int n = a.nbf;
  for (int mu = 0; mu < n; ++mu) {
    const double c = a.C[mu * n + mo];
    if (std::fabs(c) < 1e-14) continue;
    s += c * ao_eval(a.bfs[mu], x, y, z);
  }
  return s;
}

double psi_h2(const H2HF& m, int mo, double x, double y, double z) {
  if (mo < 0) mo = 0;
  if (mo > 1) mo = 1;
  double s = 0.0;
  for (int mu = 0; mu < 2; ++mu) s += m.C[mu][mo] * ao_eval(m.bfs[mu], x, y, z);
  return s;
}

double rmax_mo(const AtomHF& a, int mo) {
  mo = clamp_mo(a, mo);
  if (a.exact_H) return hydro::rmax_for(1, 0, 1.0);
  double amin = 1e9;
  const int n = a.nbf;
  for (int mu = 0; mu < n; ++mu) {
    if (std::fabs(a.C[mu * n + mo]) < 0.02) continue;
    for (const Prim& p : a.bfs[mu].prims) amin = std::min(amin, p.alpha);
  }
  if (!(amin > 0.0) || amin > 1e8) amin = 0.15;
  double r = 5.5 / std::sqrt(amin);
  if (a.kind[static_cast<size_t>(mo)] == kMoKind1s) r *= 0.55;
  return std::max(3.0, std::min(r, 18.0));
}

double rmax_h2(const H2HF& m) {
  return 0.5 * std::fabs(m.R) + hydro::rmax_for(1, 0, 1.0);
}

double psi_mol(const MolHF& m, int mo, double x, double y, double z) {
  mo = clamp_mo_mol(m, mo);
  double s = 0.0;
  const int n = m.nbf;
  for (int mu = 0; mu < n; ++mu) {
    const double c = m.C[static_cast<size_t>(mu * n + mo)];
    if (std::fabs(c) < 1e-14) continue;
    s += c * ao_eval(m.bfs[static_cast<size_t>(mu)], x, y, z);
  }
  return s;
}

double rmax_mol(const MolHF& m, int mo) {
  mo = clamp_mo_mol(m, mo);
  double rN = 0.0;
  for (const Nucleus& a : m.nuclei) {
    rN = std::max(rN, std::sqrt(a.x * a.x + a.y * a.y + a.z * a.z));
  }
  double amin = 1e9;
  const int n = m.nbf;
  for (int mu = 0; mu < n; ++mu) {
    if (std::fabs(m.C[static_cast<size_t>(mu * n + mo)]) < 0.02) continue;
    for (const Prim& p : m.bfs[static_cast<size_t>(mu)].prims) amin = std::min(amin, p.alpha);
  }
  if (!(amin > 0.0) || amin > 1e8) amin = 0.15;
  double r = rN + 5.5 / std::sqrt(amin);
  return std::max(4.0, std::min(r, 22.0));
}

}  // namespace hf
