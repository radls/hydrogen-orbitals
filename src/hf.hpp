#pragma once
// Hartree–Fock / SCF for Z = 1…8 (H–O), H₂, and fixed-geometry molecules
// (CR-017 atoms/H₂; CR-018 H₂O, O₂, CO₂, CO₃²⁻). STO-3G only.
//
// Policy:
//   Closed shells (He, Be): RHF (Roothaan–Hall).
//   Open shells (Li, B, C, N, O): UHF; visualize α MOs by default; report E_HF
//   and ⟨S²⟩.
//   H (Z=1): one-electron — exact hydrogenic 1s (E = −1/2) when method=hf.
//   STO-3G HF for H is also computed for comparison (~ −0.4666 Ha).
//   H₂: RHF under Born–Oppenheimer; bonding/antibonding = occupied/virtual HF
//   MOs. Not full CI.
//   Molecules (CR-018): H₂O RHF singlet; O₂ UHF triplet (³Σ_g⁻); CO₂ RHF
//   singlet; CO₃²⁻ RHF singlet (carbonate anion, charge −2 — not neutral CO₃).
//
// Honesty (atoms): "Hartree–Fock / STO-3G — not exact multi-e; no correlation."
// Honesty (molecules): "Hartree–Fock / STO-3G — not exact; no correlation; not full CI."
// 3-21G / correlation methods / geometry opt are out of scope (future).

#include "wavefunction.hpp"

#include <string>
#include <vector>

namespace hf {

constexpr const char* kHonesty =
    "Hartree–Fock / STO-3G — not exact multi-e; no correlation.";
constexpr const char* kHonestyH2 = "HF BO — not full CI";
constexpr const char* kHonestyH2Long =
    "Hartree–Fock / STO-3G under Born–Oppenheimer — not full CI / not exact H₂.";
constexpr const char* kHonestyMol =
    "Hartree–Fock / STO-3G — not exact; no correlation; not full CI.";
constexpr const char* kHonestyCo3 =
    "Hartree–Fock / STO-3G — not exact; no correlation; not full CI. "
    "CO3 is the carbonate anion CO3^2- (charge -2), not neutral CO3.";
constexpr const char* kBasisName = "STO-3G";
constexpr int kNMolecules = 4;
constexpr int kMolH2O = 0;
constexpr int kMolO2 = 1;
constexpr int kMolCO2 = 2;
constexpr int kMolCO3 = 3;
constexpr int kNbfMax = 5;  // Li–O: 1s,2s,2px,2py,2pz
constexpr int kMoKind1s = 0;
constexpr int kMoKind2s = 1;
constexpr int kMoKind2px = 2;
constexpr int kMoKind2py = 3;
constexpr int kMoKind2pz = 4;
constexpr int kMoKindSg = 5;
constexpr int kMoKindSu = 6;

inline const char* mo_kind_name(int kind) {
  switch (kind) {
    case kMoKind1s:
      return "1s";
    case kMoKind2s:
      return "2s";
    case kMoKind2px:
      return "2p_x";
    case kMoKind2py:
      return "2p_y";
    case kMoKind2pz:
      return "2p_z";
    case kMoKindSg:
      return "σ_g";
    case kMoKindSu:
      return "σ_u*";
    default:
      return "MO";
  }
}

inline const char* policy_for_Z(int Z) {
  if (Z == 1) return "exact hydrogenic (one-electron)";
  if (Z == 2 || Z == 4) return "RHF";
  return "UHF";
}

struct Prim {
  double x, y, z;
  double alpha;
  double coef;  // contraction × primitive norm × contracted-function norm
  int lx, ly, lz;
};

struct BasisFn {
  std::vector<Prim> prims;
};

struct AtomHF {
  int Z = 1;
  bool uhf = false;
  bool exact_H = false;  // Z=1 visualized as exact 1s
  int nbf = 0;
  int nmo = 0;
  int n_alpha = 0;
  int n_beta = 0;
  int n_elec = 0;
  double E = 0.0;          // E_HF (exact −0.5 for Z=1)
  double E_sto3g = 0.0;    // STO-3G HF energy even for Z=1
  double S2 = 0.0;
  bool converged = false;
  int iters = 0;
  std::vector<double> eps;      // α orbital energies, length nmo
  std::vector<double> occ;      // α occupations (1 or 0)
  std::vector<double> C;        // nbf × nmo, column-major α MO coeffs
  std::vector<int> kind;        // dominant AO label per MO
  std::vector<BasisFn> bfs;
};

struct H2HF {
  double R = 1.4;
  int nbf = 2;
  int nmo = 2;
  double E = 0.0;
  double eps[2] = {0.0, 0.0};
  double C[2][2] = {{0.0, 0.0}, {0.0, 0.0}};  // C[ao][mo]
  bool converged = false;
  int iters = 0;
  std::vector<BasisFn> bfs;  // 1s_A, 1s_B
};

struct Nucleus {
  int Z = 0;
  double x = 0.0, y = 0.0, z = 0.0;
};

struct MolHF {
  int index = 0;
  const char* id = "";
  const char* formula = "";
  const char* formula_unicode = "";
  int charge = 0;
  int multiplicity = 1;  // 2S+1
  bool uhf = false;
  int natom = 0;
  int nbf = 0;
  int nmo = 0;
  int n_alpha = 0;
  int n_beta = 0;
  int n_elec = 0;
  int Z_sum = 0;
  double E = 0.0;
  double S2 = 0.0;
  double Vnn = 0.0;
  bool converged = false;
  int iters = 0;
  std::vector<Nucleus> nuclei;
  std::vector<double> eps;   // α orbital energies
  std::vector<double> occ;   // α occupations (1 or 0)
  std::vector<double> C;     // nbf × nmo, column-major α MO coeffs
  std::vector<int> kind;     // dominant AO kind per MO
  std::vector<int> ao_atom;  // atom index of each AO
  std::vector<int> ao_kind;  // 1s/2s/2p_* of each AO
  std::vector<BasisFn> bfs;
  const char* geom_cite = "";
  const char* honesty = kHonestyMol;
};

// Cached SCF. Re-solves if Z / R / molecule index changed.
const AtomHF& atom(int Z);
const H2HF& h2(double R);
const MolHF& molecule(int idx);
int mol_index(const char* id);  // -1 if unknown
const char* mol_id_at(int idx);
const char* mol_formula_at(int idx);

double psi_mo(const AtomHF& a, int mo, double x, double y, double z);
double psi_h2(const H2HF& m, int mo, double x, double y, double z);
double psi_mol(const MolHF& m, int mo, double x, double y, double z);
double rmax_mo(const AtomHF& a, int mo);
double rmax_h2(const H2HF& m);
double rmax_mol(const MolHF& m, int mo);

inline int clamp_mo(const AtomHF& a, int mo) {
  if (a.nmo <= 0) return 0;
  if (mo < 0) return 0;
  if (mo >= a.nmo) return a.nmo - 1;
  return mo;
}

inline int homo_index(const AtomHF& a) {
  int h = 0;
  for (int i = 0; i < a.nmo; ++i) {
    if (i < static_cast<int>(a.occ.size()) && a.occ[static_cast<size_t>(i)] > 0.5) h = i;
  }
  return h;
}

inline int n_virtual(const AtomHF& a) {
  int n = 0;
  for (int i = 0; i < a.nmo; ++i) {
    if (i >= static_cast<int>(a.occ.size()) || a.occ[static_cast<size_t>(i)] < 0.5) ++n;
  }
  return n;
}

inline int clamp_mo_mol(const MolHF& m, int mo) {
  if (m.nmo <= 0) return 0;
  if (mo < 0) return 0;
  if (mo >= m.nmo) return m.nmo - 1;
  return mo;
}

inline int homo_index_mol(const MolHF& m) {
  int h = 0;
  for (int i = 0; i < m.nmo; ++i) {
    if (i < static_cast<int>(m.occ.size()) && m.occ[static_cast<size_t>(i)] > 0.5) h = i;
  }
  return h;
}

inline const char* policy_for_mol(const MolHF& m) { return m.uhf ? "UHF" : "RHF"; }

}  // namespace hf
