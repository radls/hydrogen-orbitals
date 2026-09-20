# Hydrogen orbitals

**Version 0.5.0** — personal project for Richard / radls. Not Lippert.

A small browser app that evaluates **Hartree–Fock / STO-3G** molecular orbitals
as the probability density **|ψ<sub>i</sub>(r)|²**, not Bohr planetary orbits.
**Z = 1…8 (H–O)** plus **H₂**, **H₂O**, **O₂**, **CO₂**, and **CO₃²⁻**.
Default **method=hf**: closed shells (He, Be) are **RHF**;
open shells (Li, B, C, N, O) are **UHF** (α MOs; E_HF and ⟨S²⟩). H (Z=1) is
the exact one-electron 1s. Molecules: H₂O/CO₂ RHF singlets; O₂ UHF triplet;
**CO₃²⁻ is the carbonate anion (charge −2), not neutral CO₃.**
**Honesty:** Hartree–Fock / STO-3G — not exact; no correlation; not full CI.
Toggle **Z_eff hydrogenic** for the CR-004 Slater cartoons (atoms/H₂ only).
The wavefunction is computed in C++ and compiled to WebAssembly.

v0.2.0 added an **H₂ bond** mode. **v0.4.0** replaced the default atomic
picture with real HF/STO-3G MOs. **v0.5.0** adds fixed-geometry molecules.
A local **AI API** (`./ho-api`, **0.6.0-api**, see `docs/AI_API.md`) is
available for agents.

## What it is

Default **Hartree–Fock / STO-3G** MOs in atomic units (ℏ = m<sub>e</sub> = e =
a<sub>0</sub> = 1):

```
ψ_i(r) = Σ_μ C_μi χ_μ(r)     χ = contracted Gaussians (STO-3G)
```

- **He, Be:** RHF (Roothaan–Hall).
- **Li, B, C, N, O:** UHF; the visualizer shows α MOs and reports E_HF, ε_i, ⟨S²⟩.
- **H:** exact hydrogenic 1s (one-electron). STO-3G HF E ≈ −0.4666 vs exact −0.5.
- **Honesty:** Hartree–Fock / STO-3G — not exact multi-e; no correlation.
- Basis **STO-3G** only (3-21G is future).

The 3D cloud is sampled from |ψ_i|²; colour is the **sign of ψ**. Toggle
**Z_eff hydrogenic** for the old Slater cartoons (E = −Z_eff²/(2n²)).

Atomic mode covers **Z = 1…8** (H…O). STO-3G has 1 AO (H, He) or 5 AOs
(Li–O: 1s, 2s, 2p_x, 2p_y, 2p_z). Virtuals in that space are listed. Element
picker is disabled in H₂ and molecule modes (H only / molecule picker).

## Molecules (HF / STO-3G)

Fixed geometries (experimental or textbook; cited in code and `docs/AI_API.md`):

| id | formula | charge | policy | geometry |
|----|---------|--------|--------|----------|
| h2o | H₂O | 0 | RHF singlet | r(OH)=0.9572 Å, ∠HOH=104.52° (Benedict, Gailar, Plyler 1956 / CCCBDB) |
| o2 | O₂ | 0 | UHF triplet | r_e=1.20752 Å (Huber & Herzberg / CCCBDB); report ⟨S²⟩ |
| co2 | CO₂ | 0 | RHF singlet | linear, r(C–O)=1.1621 Å (CCCBDB) |
| co3 | **CO₃²⁻** | **−2** | RHF singlet | planar D3h, r(C–O)=1.29 Å (carbonate / CCCBDB); not neutral CO₃ |

**Hartree–Fock / STO-3G — not exact; no correlation; not full CI.** Gas-phase
CO₃²⁻ has an unbound HOMO at this level (no continuum solvent). No geometry
optimization UI (CR-005 is out of scope).

## H₂ bond (HF / STO-3G)

Two H atoms on z at ±R/2, each with a STO-3G 1s. **RHF** under the
Born–Oppenheimer approximation. Bonding σ_g is the occupied HF MO;
antibonding σ_u* is the virtual. Scrub R from ~7.5 a₀ to 1.40 a₀.

**HF BO — not full CI.** Not the exact two-electron H₂ ground state (no
correlation). RHF dissociates incorrectly at large R. `method=zeff` keeps the
old LCAO 1s cartoon.

Out of scope: CI/CCSD, DFT, Z>8, 3-21G, CR-005 molecule builder, relativistic.

## Build

Emscripten is required. On this machine:

```bash
source ~/.local/emsdk/emsdk_env.sh
./build.sh
# or: make
```

That runs `em++ -O3` on `src/hydrogen.cpp` + `src/hf.cpp` and writes
`hydrogen.js` + `hydrogen.wasm` next to `index.html`.

Native sanity checks of the closed forms, HF/STO-3G energies, nodes, H₂, and
the four CR-018 molecules:

```bash
make test
```

## Local AI API

A small native HTTP server (`ho-api`) exposes the same C++ core as JSON on
`http://127.0.0.1:8787` (localhost only, no auth). The web UI is **v0.5.0**;
the API reports `0.6.0-api`. See **`docs/AI_API.md`** for endpoints, HF policy
(RHF/UHF), molecules (`/v0/molecules`, `mode=molecule&molecule=h2o|o2|co2|co3`),
curl examples, the UI drive (`/v0/ui/set` with `method`, `Z`, `mo`, `molecule`),
and the in-browser WASM `cwrap` names.

```bash
make api          # uses ~/.local/bin/g++ when present (or g++ / Apple clang++)
./ho-api --port 8787
curl http://127.0.0.1:8787/health
```

## Serve

WASM cannot load from `file://`. From the project directory:

```bash
python3 -m http.server 8080
```

Then open `http://localhost:8080/`. Switch to **H₂ bond**, press **Play**.

## Layout

| Path | Role |
| --- | --- |
| `src/wavefunction.hpp` | Closed-form R<sub>nl</sub>, Y<sub>ℓm</sub>, Z_eff table, H₂ LCAO |
| `src/hf.hpp` / `src/hf.cpp` | STO-3G basis, integrals, RHF/UHF SCF, H₂ HF, MO eval |
| `src/hydrogen.cpp` | WASM exports: Z_eff + HF eval/cloud/shell/slice |
| `src/api.cpp` | Native localhost JSON API (`ho-api`, `make api`) |
| `src/test_native.cpp` | g++ checks (Z_eff, HF energies, nodes, H₂) |
| `docs/AI_API.md` | API endpoints, curl, WASM `cwrap` names |
| `index.html`, `app.js`, `style.css` | UI (atomic orbitals + H₂ bond mode) |
| `Makefile`, `build.sh` | `emcc -O3` + native `ho-api` |

## Notes

- Real orbitals are linear combinations of ±m complex eigenstates (degenerate
  in n for hydrogen). They are not extra energy eigenstates with a new m;
  they are the usual pictures in chemistry textbooks.
- Complex m densities are axisymmetric about z because |e<sup>imφ</sup>| = 1.
- Distances in the UI are Bohr radii a₀.
- H₂ mode samples |ψ_MO|² in C++ (WASM); the renderer stays JS/WebGL.
