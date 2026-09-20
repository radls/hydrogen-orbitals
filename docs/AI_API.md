# AI API v0 — hydrogen-orbitals

Local JSON HTTP API so agents can call the **C++ orbital core** without the
browser. **No authentication.** The process binds **127.0.0.1 only**.

The web UI is **v0.5.0**. This API reports **`0.6.0-api`**.

Default origin (browser poller and curl): **`http://127.0.0.1:8787`**. Localhost
only — there is no remote endpoint.

Units are atomic units (a₀ = 1, Hartree). **Default `method=hf`**: Hartree–Fock /
STO-3G MOs for **Z = 1…8 (H–O)**, **H₂**, and the CR-018 molecules **H₂O, O₂,
CO₂, CO₃²⁻**. Closed shells (He, Be) are **RHF**; open shells (Li, B, C, N, O)
are **UHF** (α MOs, report E_HF and ⟨S²⟩). H (Z=1) is the **exact hydrogenic 1s**
(one-electron). H₂ is RHF under Born–Oppenheimer — **not full CI**. Molecules:
H₂O and CO₂ RHF singlets; O₂ UHF triplet (report ⟨S²⟩); **CO₃²⁻ is the carbonate
anion (charge −2), not neutral CO₃**.

**Honesty bar (required):** `Hartree–Fock / STO-3G — not exact; no correlation; not full CI.`
Atoms still use `… not exact multi-e; no correlation.` Basis is **STO-3G** only
(3-21G is future). Pass **`method=zeff`** for the legacy Slater-type Z_eff
hydrogenic cartoons (CR-004; atoms/H₂ only — molecules are HF).

## Build / run

Needs a C++17 compiler. On the build VM use the user-space wrapper
`~/.local/bin/g++` (g++-14). On a Mac, Homebrew `g++` or Apple `clang++` is
fine (`CXX=c++ make api`). No Emscripten.

```bash
make api
./ho-api                  # http://127.0.0.1:8787
./ho-api --port 8787
```

`make api` does **not** rebuild the WASM module. The server is single-threaded
because cloud sampling in `src/hydrogen.cpp` uses process-global CDF state.

Stop with Ctrl-C. CORS is open (`Access-Control-Allow-Origin: *`) so a page on
`http://127.0.0.1:8080` can `fetch` the API; the socket still only accepts
localhost connections.

## Endpoints

Base: `http://127.0.0.1:8787`

Invalid or missing query parameters → **400** `{"error":"…"}`.
Unknown path → **404**. Methods other than GET / POST / CORS `OPTIONS` → **405**.
POST is only accepted on `/v0/ui/set` and `/v0/ui/ack` (compute routes stay GET).

| Method | Path | JSON |
|--------|------|------|
| GET | `/health` | `{ok, version, name, method_default, basis, honesty}` **0.6.0-api** |
| GET | `/v0/modes` | `{modes:["atom","h2","molecule"], method_default:"hf", honesty, descriptions}` |
| GET | `/v0/molecules` | `{molecules:[{id, formula, charge, multiplicity, policy, …}], honesty}` |
| GET | `/v0/hf/info` | `{method, basis, policy:{H:…,He:RHF,…}, honesty, molecules}` alias `/v0/hf` |
| GET | `/v0/mos?Z=` | `{mos:[{mo, name, eps, occ}, …], E_HF, S2, policy}` HF MO list. `mode=molecule&molecule=` for molecules |
| GET | `/v0/orbitals` | `{orbitals:[{n,l,m,id,name}, …]}` Z_eff UI grid |
| GET | `/v0/elements` | `{elements:[{Z, symbol, name}, …], note}` Z = 1…8 (H–O) |
| GET | `/v0/zeff?Z=&n=&l=` | `{Z, n, l, Z_eff, element, note}` Slater table |
| GET | `/v0/energy?method=hf&Z=` | `{E_HF, hartree, eps, occ, mo, policy, S2, note}` optional `mo=` (default HOMO). `method=zeff` still needs `n=`. **Molecules:** `mode=molecule&molecule=h2o\|o2\|co2\|co3` |
| GET | `/v0/rmax?method=hf&Z=&mo=` | `{rmax_a0, …}` HF view box (also `mode=molecule`) |
| GET | `/v0/expect_r?n=&l=&Z=` | Z_eff ⟨r⟩ only (closed form) |
| GET | `/v0/psi?method=hf&Z=&mo=&x=&y=&z=` | `{re, im:0, E_HF, eps, …}` (also `mode=molecule`) |
| GET | `/v0/density?method=hf&Z=&mo=&x=&y=&z=` | `{value, …}` (also `mode=molecule`) |
| GET | `/v0/cloud?method=hf&Z=&mo=&npoints=` | HF MO cloud; cap 2000. Molecules include `nuclei` |
| GET | `/v0/slice?method=hf&Z=&mo=` | HF MO slice (also `mode=molecule`) |
| GET | `/v0/shell?method=hf&Z=&mo=` | HF MO isosurface. Alias: `/v0/isosurface` (also `mode=molecule`) |
| GET | `/v0/h2/constants` | `{R_eq, R_far}` |
| GET | `/v0/h2/overlap?R=` | `{R, S}` LCAO analytic overlap |
| GET | `/v0/h2/energy?method=hf&R=` | `{E_HF, eps_bonding, eps_antibonding, note}` |
| GET | `/v0/h2/psi2?R=&bonding=1&x=&y=&z=` | HF MO if `method=hf` (default); LCAO if `method=zeff` |
| GET | `/v0/h2/cloud?R=&bonding=1` | HF or LCAO cloud + `nuclei` |
| GET | `/v0/h2/slice?R=&bonding=1` | slice |
| GET | `/v0/h2/shell?R=&bonding=1` | isosurface. Alias: `/v0/h2/isosurface` |
| GET | `/v0/ui/state` | `{rev, desired:{…}, applied:{…}}` UI drive snapshot |
| GET or POST | `/v0/ui/set` | partial update of desired UI state (query and/or JSON body); returns the state |
| GET or POST | `/v0/ui/ack` | `{rev}` — browser reports the applied revision |

### Flags and ranges

| Param | Default | Notes |
|-------|---------|--------|
| `method` | `hf` | `hf` (Hartree–Fock / STO-3G) or `zeff` (legacy Slater hydrogenic / LCAO H₂) |
| `basis` | `sto-3g` | v0 only STO-3G; anything else → 400 (`3-21G is future`) |
| `mo` | HOMO | HF MO index (0-based). Occupied + virtuals in the STO-3G space |
| `Z` | `1` | integer 1..8 (H…O). Atomic endpoints only. Invalid → 400 |
| `element` | — | symbol or name (`C`, `carbon`). If both `Z` and `element` are set they must agree |
| `n` | required for `zeff` | integer 1..8 (`valid_nlm`; UI and Z_eff table use n≤3). Not required for `method=hf` |
| `l`,`m` | required for `zeff` | `0 ≤ l < n`, `−l ≤ m ≤ l`. `/v0/energy?method=zeff` defaults `l=0` |
| `real` | `1` | `0` or `1`. Chemistry real combinations vs complex Y_ℓm |
| `square` | `1` | `1` → \|ψ\|², `0` → \|ψ\| |
| `x`,`y`,`z` | required for ψ / density | finite Bohr radii |
| `npoints` | `500` | positive integer; **capped at 2000**. `npoints_requested` is the uncapped value |
| `seed` | core default | unsigned 32-bit; omit or `0` uses the same defaults as WASM |
| `R` | required for H₂ | overlap: `0 ≤ R ≤ 40`; ψ²/cloud: `0 < R ≤ 40` (a₀) |
| `bonding` | `1` | `1` σ_g, `0` σ_u* |
| `mode` | `atom` | `atom`, `h2`, or `molecule`. If `molecule=` is set without `mode`, the compute routes treat it as molecule |
| `molecule` | — | `h2o`, `o2`, `co2`, `co3` (aliases: `water`, `carbonate`, `co3^2-`). Required for molecule mode |
| `plane` | `1` (xz) | `0`/`xy`, `1`/`xz`, `2`/`yz` |
| `width`,`height` | `64` | positive integers; **capped at 128** |
| `grid` | `32` | isosurface sampling grid; clamped 16..96 (same as WASM) |
| `iso` | `0.08` | fraction of max for the isosurface (0–1). Values 1–100 are treated as percent |
| `max_points` | `500` | isosurface point cap; **capped at 2000**. `npoints` is accepted as an alias |
| `extent` | H₂ view box | optional H₂ slice half-width (a₀) |

Cloud `aux`: real orbitals / H₂ → signed weight (`sign(ψ) · |ψ|²` or `|ψ|`);
complex atomic → `atan2(im, re)` phase. H₂ `nuclei` are A, B on z at `±R/2`.

Named orbitals in `/v0/orbitals` match `ORBITALS` in `app.js` (1s … 3d_xy).

## Z_eff table (Slater-type screening)

Fixed table in `src/wavefunction.hpp` (`hydro::kZeffTable` / `zeff_for`).
**No per-frame invention.** Hydrogenic evaluation uses ρ = 2 Z_eff r / n
and a Z_eff^{3/2} radial factor; E = −Z_eff² / (2 n²) Hartree;
⟨r⟩ = [3n² − ℓ(ℓ+1)] / (2 Z_eff) a₀; rmax scales as 1/Z_eff.

Z_eff = max(Z − σ, 1.0) for one electron in the shown (n,ℓ); other electrons
in the ground configuration of Z. Floor 1.0 is the fully screened Rydberg
limit of a neutral atom (empty n=3 of H–O). Hydrogen is exact (all 1.00).

| Z | 1s | 2s | 2p | 3s | 3p | 3d |
|---|----|----|----|----|----|-----|
| 1 H | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 2 He | 1.70 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| 3 Li | 2.70 | 1.30 | 1.00 | 1.00 | 1.00 | 1.00 |
| 4 Be | 3.70 | 1.95 | 1.60 | 1.00 | 1.00 | 1.00 |
| 5 B | 4.70 | 2.60 | 2.60 | 1.00 | 1.00 | 1.00 |
| 6 C | 5.70 | 3.25 | 3.25 | 1.00 | 1.00 | 1.00 |
| 7 N | 6.70 | 3.90 | 3.90 | 1.00 | 1.00 | 1.00 |
| 8 O | 7.70 | 4.55 | 4.55 | 1.00 | 1.00 | 1.00 |

## Molecules (CR-018) — fixed geometries

HF/STO-3G at **fixed** geometries (not optimized). `n_elec = Σ Z_atom − charge`.
Honesty: `Hartree–Fock / STO-3G — not exact; no correlation; not full CI.`

| id | formula | charge | 2S+1 | policy | geometry (sources) |
|----|---------|--------|------|--------|-------------------|
| h2o | H₂O | 0 | 1 | RHF | r_e(OH)=0.9572 Å, θ_e=104.52°. Benedict, Gailar, Plyler, J. Chem. Phys. **24**, 1139 (1956); NIST CCCBDB experimental equilibrium. C2v in the xz plane. |
| o2 | O₂ | 0 | 3 | UHF | r_e=1.20752 Å. Huber & Herzberg, *Constants of Diatomic Molecules* (1979); NIST CCCBDB. Nuclei on z. Report ⟨S²⟩ (~2). |
| co2 | CO₂ | 0 | 1 | RHF | Linear D∞h, r_e(C–O)=1.1621 Å. NIST CCCBDB (Graner & Wlodarczak compilation). C at origin, O on ±z. |
| co3 | **CO₃²⁻** | **−2** | 1 | RHF | Planar D3h, r(C–O)=1.29 Å typical experimental carbonate (NIST CCCBDB / crystal structures, e.g. calcite ~1.28–1.29 Å). **Not a gas-phase r_e. Not neutral CO₃.** 32 electrons. Gas-phase dianion HOMO is unbound at HF/STO-3G (no solvent). |

H₂ from CR-017 is unchanged (RHF BO, not full CI).

Occupied-subshell values match the usual textbook Slater table
(He 1s 1.70, Li 2s 1.30, C 2s/2p 3.25, O 2s/2p 4.55). Empty n=3 is the
Rydberg floor. This is **not** an exact multi-electron atom.

Slice `values` are row-major floats (`values[j * width + i]`), same signed
weight as the WASM `_hydro_slice` / `_h2_slice` fill. `absmax` is
`max |values|` (and equals `hydro_last_absmax()` after the call).

## UI drive (CR-009)

`ho-api` holds a **desired UI state**. The browser (when the page is served
from localhost) polls `GET /v0/ui/state` every ~250 ms and, when `rev` is
newer than the last applied revision, copies the desired fields onto the live
visualizer (mode, method, basis, Z/element, molecule, mo, n/ℓ/m/real, H₂ bonding + R, vis, square, npoints, iso) and
calls `resetCamera()` if `reset_camera` is true. It then `POST /v0/ui/ack`
with that `rev`. If the API is down, polling fails quietly (chip **API drive:
off**); there is no console-spam loop. H₂ mode forces **Z = 1** (H-only).
Molecule mode forces **method=hf** (Z_eff is atom/H₂ only). Element picker is
atom-only. Drive must switch element/MO under HF: `method=hf&Z=6&mo=3`, and
molecules: `mode=molecule&molecule=co3&mo=0`.

Default origin used by `app.js` (constant, not configurable in v0):

```
http://127.0.0.1:8787
```

`GET /v0/ui/state` returns:

```json
{
  "rev": 3,
  "desired": {
    "mode": "atom",
    "method": "hf", "basis": "sto-3g",
    "molecule": "h2o", "charge": 0, "multiplicity": 1,
    "Z": 1, "element": "H", "Z_eff": 1,
    "n": 2, "l": 1, "m": 0, "mo": 0, "real": 1,
    "bonding": 1, "R": 7.5, "h2t": 0,
    "vis": "cloud", "square": 1,
    "npoints": 22000, "iso": 0.08,
    "reset_camera": false, "rev": 3
  },
  "applied": { "…same keys…", "rev": 3 }
}
```

`rev` is a monotonic integer, bumped on every `/v0/ui/set` that includes at
least one recognized field. Partial updates are OK. `Z` (1…8) or `element`
(symbol or name) select the atom; `Z_eff` in the snapshot is computed from
the current `(Z, n, ℓ)` table (read-only). Setting `mode=h2` forces `Z=1`. Setting `mode=molecule` forces `method=hf`.
`molecule` is one of `h2o|o2|co2|co3`.
`reset_camera` is **one-shot**: the browser applies it, then clears the flag
via `/v0/ui/ack`, or the next poll after it has been served auto-clears it
(no extra rev bump).

`POST /v0/ui/set` accepts a JSON object body. `GET /v0/ui/set?...` is the
query equivalent (easy curl). JSON `true`/`false` and `0`/`1` both work for
flags. Setting `R` also updates `h2t` (smoothstep inverse of the UI transport);
setting `h2t` (0–1) updates `R`. UI `n` is clamped to 1..3 (the visualizer
grid). `npoints` here is the **visualizer** point count (not the HTTP cloud
cap). Both set and ack return the same JSON as `/v0/ui/state`.

## curl examples

```bash
curl -s http://127.0.0.1:8787/health
# {"ok":true,"version":"0.6.0-api","name":"hydrogen-orbitals","method_default":"hf","basis":"STO-3G",…}

curl -s http://127.0.0.1:8787/v0/hf/info
curl -s 'http://127.0.0.1:8787/v0/energy?method=hf&Z=2'
# He RHF/STO-3G E_HF ≈ −2.8078 Ha
curl -s 'http://127.0.0.1:8787/v0/mos?Z=6'
curl -s 'http://127.0.0.1:8787/v0/h2/energy?method=hf&R=1.4'
# H₂ RHF/STO-3G E_HF ≈ −1.117 Ha  (below 2×E(H))

curl -s http://127.0.0.1:8787/v0/modes
curl -s http://127.0.0.1:8787/v0/orbitals
curl -s http://127.0.0.1:8787/v0/elements

curl -s 'http://127.0.0.1:8787/v0/zeff?Z=6&n=2&l=1'
# {"Z":6,"n":2,"l":1,"Z_eff":3.25,"element":"C","note":"Slater-type screening / hydrogenic Z_eff approximation — not exact multi-e"}

curl -s 'http://127.0.0.1:8787/v0/energy?n=1&Z=1'
# hartree = -0.5   (exact H 1s)
curl -s 'http://127.0.0.1:8787/v0/energy?n=1&Z=2'
# hartree = -Z_eff^2/2 = -1.445   (He 1s, Z_eff = 1.70)
curl -s 'http://127.0.0.1:8787/v0/energy?n=1&element=He'

curl -s 'http://127.0.0.1:8787/v0/rmax?n=2&l=1'
curl -s 'http://127.0.0.1:8787/v0/expect_r?n=2&l=1'
# {"n":2,"l":1,…,"expect_r_a0":5}   (Z=1)
curl -s 'http://127.0.0.1:8787/v0/expect_r?n=2&l=1&Z=6'
# ⟨r⟩ = 5 / 3.25

curl -s 'http://127.0.0.1:8787/v0/psi?n=1&l=0&m=0&real=1&x=0&y=0&z=0'
# {"re":0.564189583548,"im":0}     # 1/√π

curl -s 'http://127.0.0.1:8787/v0/density?n=1&l=0&m=0&square=1&x=0&y=0&z=0'
# {"value":0.318309886184}         # 1/π

curl -s 'http://127.0.0.1:8787/v0/cloud?n=2&l=1&m=0&real=1&square=1&npoints=8&seed=1'

curl -s http://127.0.0.1:8787/v0/h2/constants
# {"R_eq":1.4,"R_far":7.5}

curl -s 'http://127.0.0.1:8787/v0/h2/overlap?R=1.4'
curl -s 'http://127.0.0.1:8787/v0/h2/psi2?R=1.4&bonding=1&x=0&y=0&z=0'
curl -s 'http://127.0.0.1:8787/v0/h2/cloud?R=1.4&bonding=1&square=1&npoints=8&seed=1'

curl -s 'http://127.0.0.1:8787/v0/slice?n=2&l=1&m=0&real=1&square=1&plane=1&width=16&height=16'
curl -s 'http://127.0.0.1:8787/v0/shell?n=2&l=1&m=0&iso=0.08&grid=24&max_points=32'
curl -s 'http://127.0.0.1:8787/v0/h2/slice?R=1.4&bonding=1&width=16&height=16'
curl -s 'http://127.0.0.1:8787/v0/h2/shell?R=1.4&bonding=1&grid=24&max_points=32'

# UI drive — GET query (easy curl) and POST JSON
curl -s -X POST http://127.0.0.1:8787/v0/ui/set -d '{"mode":"atom","n":2,"l":1,"m":0,"real":1,"vis":"cloud"}'
curl -s 'http://127.0.0.1:8787/v0/ui/set?mode=atom&method=hf&Z=6&mo=3'
curl -s 'http://127.0.0.1:8787/v0/ui/set?mode=atom&Z=8&n=2&l=1&m=0&method=zeff'
curl -s 'http://127.0.0.1:8787/v0/ui/set?mode=h2&bonding=1&R=1.4&reset_camera=1'
curl -s 'http://127.0.0.1:8787/v0/ui/set?mode=molecule&molecule=co3&mo=0'
curl -s http://127.0.0.1:8787/v0/ui/state

curl -s http://127.0.0.1:8787/v0/molecules
curl -s 'http://127.0.0.1:8787/v0/energy?mode=molecule&molecule=h2o'
# H2O RHF/STO-3G E_HF ≈ −74.96 Ha
curl -s 'http://127.0.0.1:8787/v0/energy?mode=molecule&molecule=o2'
# O2 UHF triplet ⟨S²⟩ ≈ 2.01
curl -s 'http://127.0.0.1:8787/v0/energy?mode=molecule&molecule=co3'
# CO3^2- charge -2, n_elec=32; not neutral CO3

# 400
curl -s http://127.0.0.1:8787/v0/energy
# {"error":"missing parameter n"}
```

Pretty-print: pipe through `python3 -m json.tool`.

## WASM `cwrap` (in-browser agents)

The page loads `hydrogen.js` / `hydrogen.wasm` via `HydrogenModule()`. After
`await HydrogenModule({ locateFile: p => p + '?v=0.5.0' })`, exports are on the
module both as **`Module._name`** (what `app.js` uses) and via **`Module.cwrap`**.
`cwrap` takes the name **without** the leading underscore.

Atomic WASM exports take **`Z` (1…8)** after the quantum numbers. H₂ stays Z = 1.

| `cwrap` name | C signature | Notes |
|--------------|-------------|--------|
| `hydro_zeff` | `double(int Z, int n, int l)` | Slater-type Z_eff table |
| `hydro_energy` | `double(int n, int l, int Z)` | Hartree, E = −Z_eff²/(2n²) |
| `hydro_energy_ev` | `double(int n, int l, int Z)` | eV |
| `hydro_rmax` | `double(int n, int l, int Z)` | view box, a₀; scales as 1/Z_eff |
| `hydro_expect_r` | `double(int n, int l, int Z)` | ⟨r⟩ a₀ |
| `hydro_last_absmax` | `float(void)` | last slice/shell abs max |
| `hydro_psi_re` | `double(n,l,m,real,Z,x,y,z)` | |
| `hydro_psi_im` | `double(n,l,m,real,Z,x,y,z)` | 0 for real orbitals |
| `hydro_cloud` | `int(n,l,m,real,square,Z,npoints,seed, float* xyz, float* aux)` | fill count |
| `hydro_shell` | `int(n,l,m,real,square,Z,grid,iso_frac,max_points, xyz, aux)` | isosurface |
| `hydro_slice` | `void(n,l,m,real,square,Z,plane,width,height, float* out)` | plane 0=xy,1=xz,2=yz |
| `h2_overlap` | `double(double R)` | S(R) = e^{−R}(1+R+R²/3) |
| `h2_rmax` | `double(double R)` | |
| `h2_req` | `double(void)` | 1.40 a₀ |
| `h2_rfar` | `double(void)` | 7.50 a₀ |
| `h2_psi_re` | `double(R, bonding, x, y, z)` | |
| `h2_psi2` | `double(R, bonding, x, y, z)` | |
| `h2_cloud` | `int(R, bonding, square, npoints, seed, xyz, aux)` | |
| `h2_shell` | `int(R, bonding, square, grid, iso_frac, max_points, xyz, aux)` | |
| `h2_slice` | `void(R, bonding, square, plane, width, height, extent, out)` | |
| `hf_atom_energy` | `double(int Z)` | E_HF (exact −0.5 for Z=1) |
| `hf_atom_eps` | `double(int Z, int mo)` | α orbital energy |
| `hf_atom_psi` | `double(Z, mo, x, y, z)` | HF MO |
| `hf_atom_cloud` / `_shell` / `_slice` | same pattern as hydro_* with `(Z, mo, …)` | |
| `hf_h2_energy` | `double(double R)` | RHF/STO-3G E_HF(R) |
| `hf_h2_psi` | `double(R, mo, x, y, z)` | mo 0 = bonding, 1 = antibonding |
| `hf_h2_cloud` / `_shell` / `_slice` | HF H₂ sampling | |
| `hf_mol_n` | `int(void)` | 4 (h2o, o2, co2, co3) |
| `hf_mol_energy` / `_eps` / `_occ` / `_psi` / `_s2` | `(int mol, …)` | mol 0=h2o, 1=o2, 2=co2, 3=co3 |
| `hf_mol_cloud` / `_shell` / `_slice` | same pattern as hf_atom_* with `(mol, mo, …)` | |
| `hf_mol_natom` / `_nZ` / `_nx` / `_ny` / `_nz` | nuclei | |
| `malloc` / `free` | `void*(size)` / `void(ptr)` | heap for cloud/slice buffers |

HF policy in the engine (`src/hf.hpp`): RHF for He, Be; UHF for Li, B, C, N, O
(visualize α); H is exact hydrogenic 1s. Honesty string is
`Hartree–Fock / STO-3G — not exact multi-e; no correlation.`

Example (browser console, after the app has loaded WASM):

```js
const M = /* the HydrogenModule instance */;
const energy = M.cwrap('hydro_energy', 'number', ['number','number','number']);
energy(1, 0, 1);  // -0.5   (n, l, Z)

const psi_re = M.cwrap('hydro_psi_re', 'number',
  ['number','number','number','number','number','number','number','number']);
psi_re(1, 0, 0, 1, 1, 0, 0, 0);  // 1/√π ≈ 0.56419  (n,l,m,real,Z,x,y,z)
```

Point-cloud buffers (same layout as the HTTP `points` arrays):

```js
const n = 500;
const xyzPtr = M._malloc(n * 3 * 4);
const auxPtr = M._malloc(n * 4);
const filled = M._hydro_cloud(2, 1, 0, 1, 1, 1, n, 1, xyzPtr, auxPtr);
const xyz = new Float32Array(M.HEAPF32.buffer, xyzPtr, filled * 3);
const aux = new Float32Array(M.HEAPF32.buffer, auxPtr, filled);
// …copy out, then:
M._free(xyzPtr);
M._free(auxPtr);
```

`app.js` calls `mod._hydro_*` / `mod._h2_*` directly rather than `cwrap`.
The HTTP API is the preferred surface for **native** agents; WASM is for
in-page / browser agents that already load the visualizer.
