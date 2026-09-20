# Hydrogen orbitals

**Version 0.3.0** — personal project for Richard / radls. Not Lippert.

A small browser app that evaluates **hydrogenic electron orbitals** as the
probability density **|ψ<sub>nlm</sub>(r,θ,φ)|²**, not Bohr planetary orbits.
**Z = 1…8 (H–O)** and **n ≤ 3**. Z = 1 is the exact H-atom solution; Z = 2…8
uses **Slater-type Z_eff** (hydrogenic Z_eff approx — **not** exact multi-e).
The wavefunction is computed in C++ and compiled to WebAssembly. A thin JS +
WebGL front end draws a 3D point cloud or isosurface and a 2D planar slice.

v0.2.0 added an **H₂ bond** mode: an LCAO illustration of two H 1s orbitals
approaching to form a σ molecular orbital (H only, Z = 1). v0.2.2–0.2.4 were
usability, density, camera, and UI↔API drive. **v0.3.0** adds the H–O element
picker and Z_eff physics. A local **AI API** (`./ho-api`, **0.4.0-api**, see
`docs/AI_API.md`) is available for agents.

## What it is

Hydrogenic orbitals in **atomic units** (ℏ = m<sub>e</sub> = e = a<sub>0</sub> = 1)
with effective nuclear charge **Z_eff(Z, n, ℓ)** (Slater-type screening):

```
ψ_nlm(r, θ, φ) = R_nl(r; Z_eff) Y_lm(θ, φ)
ρ = 2 Z_eff r / n
```

- Radial part **R<sub>nl</sub>**: associated Laguerre polynomials
  L<sub>n−ℓ−1</sub><sup>2ℓ+1</sup>(ρ), with hydrogenic normalisation including
  Z_eff<sup>3/2</sup>.
- Angular part: spherical harmonics Y<sub>ℓm</sub>, or the standard **real**
  combinations used in chemistry (p<sub>x</sub>, p<sub>y</sub>, p<sub>z</sub>,
  d<sub>z²</sub>, d<sub>xz</sub>, d<sub>yz</sub>, d<sub>x²−y²</sub>, d<sub>xy</sub>).

Energy in this approximation:

```
E = −Z_eff² / (2 n²) Hartree
⟨r⟩ = [3n² − ℓ(ℓ+1)] / (2 Z_eff) a₀
```

For **hydrogen (Z = 1)** this is exact (Z_eff = 1, E<sub>n</sub> = −1/(2n²)).
For **He–O** it is **not** an exact multi-electron eigenfunction.

|ψ|² is the probability density of finding the electron. The 3D cloud is
sampled from that density; colour on real orbitals is the **sign of ψ**
(lobes), not a planetary trajectory.

Atomic mode covers **n ≤ 3** for **Z = 1…8** (H, He, Li, Be, B, C, N, O):
1s; 2s, 2p; 3s, 3p, 3d. Element picker is disabled in H₂ mode (H only).

## H₂ bond (LCAO illustration)

A second mode, **H₂ bond**, places two H **1s** atomic orbitals on nuclei A
and B along z, a distance **R(t)** apart, and forms the usual one-electron MOs:

```
σ_g  bonding     ≈ (ψ_1s(A) + ψ_1s(B)) / √(2(1+S))
σ_u* antibonding ≈ (ψ_1s(A) − ψ_1s(B)) / √(2(1−S))
```

The overlap **S = ⟨1s_A|1s_B⟩ = e<sup>−R</sup>(1 + R + R²/3)** is the analytic
Z = 1 hydrogen 1s–1s integral (also checked numerically in `make test`).

Play / pause / scrub animates R from well-separated clouds (~7.5 a₀) down to
the experimental H₂ bond length (~1.40 a₀). Bonding |ψ<sub>MO</sub>|²
concentrates between the two nuclear markers; antibonding has a nodal plane
at the midpoint.

This is **not** full configuration interaction, **not** the exact two-electron
H₂ ground state, and **not** a classical balls-and-sticks model. It is the
textbook LCAO picture of σ bond formation as a probability density.

Out of scope: exact multi-electron atoms (beyond hydrogenic Z_eff),
time-dependent packets, spectroscopy, VR, molecules other than the H₂ LCAO
cartoon.

## Build

Emscripten is required. On this machine:

```bash
source ~/.local/emsdk/emsdk_env.sh
./build.sh
# or: make
```

That runs `emcc -O3` on `src/hydrogen.cpp` and writes `hydrogen.js` +
`hydrogen.wasm` next to `index.html`.

Native sanity checks of the closed forms and H₂ LCAO symmetry (no WASM):

```bash
make test
```

## Local AI API

A small native HTTP server (`ho-api`) exposes the same C++ core as JSON on
`http://127.0.0.1:8787` (localhost only, no auth). The web UI is **v0.3.0**;
the API reports `0.4.0-api`. See **`docs/AI_API.md`** for endpoints, the Z_eff
table, curl examples, the UI drive (`/v0/ui/set` with `Z` / `element`), and
the in-browser WASM `cwrap` names.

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
| `src/wavefunction.hpp` | Closed-form R<sub>nl</sub>, Y<sub>ℓm</sub>, real orbitals, H₂ LCAO |
| `src/hydrogen.cpp` | WASM exports: eval, cloud sample, isosurface, 2D slice, H₂ sampling |
| `src/api.cpp` | Native localhost JSON API (`ho-api`, `make api`) |
| `src/test_native.cpp` | g++ checks (R(0), E_n, signs, σ_g/σ_u symmetry, normalisation) |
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
