# Hydrogen orbitals

**Version 0.1.0** — personal project for Richard / radls. Not Lippert.

A small browser app that evaluates hydrogen **electron orbitals** as the
probability density **|ψ<sub>nlm</sub>(r,θ,φ)|²**, not Bohr planetary orbits.
The wavefunction is computed in C++ (closed-form hydrogenic functions) and
compiled to WebAssembly. A thin JS + WebGL front end draws a 3D point cloud
or isosurface and a 2D planar slice.

## What it is

Stationary states of the hydrogen atom (one electron, Coulomb potential) in
**atomic units** (ℏ = m<sub>e</sub> = e = a<sub>0</sub> = 1, Z = 1):

```
ψ_nlm(r, θ, φ) = R_nl(r) Y_lm(θ, φ)
```

- Radial part **R<sub>nl</sub>**: associated Laguerre polynomials
  L<sub>n−ℓ−1</sub><sup>2ℓ+1</sup>(2r/n), with the usual hydrogenic
  normalisation.
- Angular part: spherical harmonics Y<sub>ℓm</sub>, or the standard **real**
  combinations used in chemistry (p<sub>x</sub>, p<sub>y</sub>, p<sub>z</sub>,
  d<sub>z²</sub>, d<sub>xz</sub>, d<sub>yz</sub>, d<sub>x²−y²</sub>, d<sub>xy</sub>).

Energy depends only on n:

```
E_n = −1/(2 n²) Hartree = −13.6 eV / n²
E_n ∝ −1/n²
```

|ψ|² is the probability density of finding the electron. The 3D cloud is
sampled from that density; colour on real orbitals is the **sign of ψ**
(lobes), not a planetary trajectory.

v1 covers **n ≤ 3**: 1s; 2s, 2p (m = −1,0,1); 3s, 3p, 3d (m = −2…2).

Out of scope: multi-electron atoms, time-dependent packets, spectroscopy, VR.

## Build

Emscripten is required. On this machine:

```bash
source /home/box/.local/emsdk/emsdk_env.sh
./build.sh
# or: make
```

That runs `emcc -O3` on `src/hydrogen.cpp` and writes `hydrogen.js` +
`hydrogen.wasm` next to `index.html`.

Native sanity checks of the closed forms (no WASM):

```bash
make test
```

## Serve

WASM cannot load from `file://`. From the project directory:

```bash
python3 -m http.server 8080
```

Then open `http://localhost:8080/`.

## Layout

| Path | Role |
| --- | --- |
| `src/wavefunction.hpp` | Closed-form R<sub>nl</sub>, Y<sub>ℓm</sub>, real orbitals |
| `src/hydrogen.cpp` | WASM exports: eval, cloud sample, isosurface, 2D slice |
| `src/test_native.cpp` | g++ checks (R(0), E_n, signs, crude normalisation) |
| `index.html`, `app.js`, `style.css` | UI |
| `Makefile`, `build.sh` | `emcc -O3` |

## Notes

- Real orbitals are linear combinations of ±m complex eigenstates (degenerate
  in n for hydrogen). They are not extra energy eigenstates with a new m;
  they are the usual pictures in chemistry textbooks.
- Complex m densities are axisymmetric about z because |e<sup>imφ</sup>| = 1.
- Distances in the UI are Bohr radii a₀.
