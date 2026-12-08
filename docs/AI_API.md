# AI API v0 — hydrogen-orbitals

Local JSON HTTP API for the C++ orbital core. No auth. Binds **127.0.0.1** only.
Default origin: `http://127.0.0.1:8787`.

Web UI **v0.5.2**. API version **`0.6.1-api`**. Units: a₀ = 1, Hartree.

Default `method=hf` (Hartree–Fock / STO-3G) for Z = 1…8, H₂, and molecules
`h2o`, `o2`, `co2`. `method=zeff` is the legacy hydrogenic path (atoms and H₂
only). The `honesty` and `note` fields on `/health` and `/v0/hf/info` are the
labels the server actually returns.

## Build / run

```bash
make api && ./ho-api
./ho-api --port 8787
make check
```

`make check` runs `make test`, then `scripts/check-consistency.py`.
`make api` does not rebuild WASM. Sampling state in `src/hydrogen.cpp` is
process-global, so the server is single-threaded. CORS allows any origin; the
socket still accepts only localhost. Stop with Ctrl-C.

## Endpoints

Unknown path → 404. Bad or missing query → 400 `{"error":"…"}`. Methods other
than GET, POST, and CORS `OPTIONS` → 405. POST is only `/v0/ui/set` and
`/v0/ui/ack`.

| Method | Path | JSON |
|--------|------|------|
| GET | `/health` | `{ok, version, name, method_default, basis, honesty}` |
| GET | `/v0/modes` | modes `atom`, `h2`, `molecule` |
| GET | `/v0/molecules` | `h2o`, `o2`, `co2` |
| GET | `/v0/hf/info`, `/v0/hf` | basis, shell policy, molecule list |
| GET | `/v0/mos` | MO list; `Z=` or `mode=molecule&molecule=` |
| GET | `/v0/orbitals` | UI grid ids (same order as `app.js` `ORBITALS`) |
| GET | `/v0/elements` | Z = 1…8 |
| GET | `/v0/zeff` | Slater `Z_eff` for `Z`, `n`, `l` |
| GET | `/v0/energy` | `method=hf&Z=` or `method=zeff&n=`; molecules use `mode=molecule` |
| GET | `/v0/rmax` | view box (a₀) |
| GET | `/v0/expect_r` | closed-form ⟨r⟩ (`n`, `l`, optional `Z`) |
| GET | `/v0/psi` | `{re, im}` at `x,y,z` |
| GET | `/v0/density` | `|ψ|²` or `|ψ|` |
| GET | `/v0/cloud` | point cloud, cap 2000 |
| GET | `/v0/slice` | plane slice |
| GET | `/v0/shell`, `/v0/isosurface` | isosurface |
| GET | `/v0/h2/constants` | `R_eq`, `R_far` |
| GET | `/v0/h2/overlap` | LCAO S(R) |
| GET | `/v0/h2/energy` | H₂ energy at `R` |
| GET | `/v0/h2/psi2` | H₂ density at a point |
| GET | `/v0/h2/cloud` | H₂ cloud |
| GET | `/v0/h2/slice` | H₂ slice |
| GET | `/v0/h2/shell`, `/v0/h2/isosurface` | H₂ isosurface |
| GET | `/v0/ui/state` | `{rev, desired, applied}` |
| GET or POST | `/v0/ui/set` | partial desired-state update |
| GET or POST | `/v0/ui/ack` | browser reports applied `rev` |

### Flags

`basis` other than `sto-3g` → 400. `Z` is 1…8. For `method=zeff`, `1 ≤ n ≤ 8`,
`0 ≤ l < n`, `−l ≤ m ≤ l` (UI drive clamps `n` to 1…3). Cloud `npoints` and
isosurface `max_points` cap at 2000. Slice `width`/`height` cap at 128. `grid`
is clamped to 16…96. `iso` is a fraction of the max (0–1), or a percent when
1 < iso ≤ 100.
H₂ `R` is `0…40` for overlap and `(0,40]` otherwise (a₀). `molecule` is
`h2o`, `o2`, or `co2` (aliases `water`, `oxygen`, `carbon-dioxide`; `co3` → 400). `plane` is `0`/`xy`, `1`/`xz`, `2`/`yz`.
Other params: `method`, `mo` (default HOMO), `element`, `real`, `square`, `seed`, `bonding` (1 σ_g, 0 σ_u*), `extent`, `mode`.

## Z_eff

The 48 Slater values are `kZeffTable` in `src/wavefunction.hpp` (same numbers
as `ZEFF_TABLE` in `app.js`). The screening rule is the comment above that table.

## Molecules

Fixed experimental geometries, not optimized. Citations live in `geom_cite` in
`src/hf.cpp`: H₂O Benedict, Gailar, and Plyler (1956), r(OH)=0.9572 Å,
104.52°; O₂ Huber & Herzberg, r=1.20752 Å; CO₂ NIST CCCBDB, r(C–O)=1.1621 Å.
`co3` is not a molecule.

## UI drive

`app.js` polls `GET /v0/ui/state` about every 250 ms and applies a newer `rev`.
`reset_camera` is one-shot: cleared on the poll after it was served, or by
`POST /v0/ui/ack`. Partial updates go to `GET /v0/ui/set` or `POST /v0/ui/set`.
`mode=h2` forces Z = 1. `mode=molecule` forces `method=hf`. `npoints` here is
the on-screen count, not the HTTP cloud cap.

## curl examples

```bash
curl -s http://127.0.0.1:8787/health
curl -s 'http://127.0.0.1:8787/v0/energy?method=hf&Z=2'
curl -s 'http://127.0.0.1:8787/v0/energy?method=zeff&n=1&Z=2'
curl -s 'http://127.0.0.1:8787/v0/zeff?Z=6&n=2&l=1'
curl -s 'http://127.0.0.1:8787/v0/h2/energy?method=hf&R=1.4'
curl -s 'http://127.0.0.1:8787/v0/energy?mode=molecule&molecule=h2o'
curl -s 'http://127.0.0.1:8787/v0/energy?mode=molecule&molecule=co3'
curl -s -X POST http://127.0.0.1:8787/v0/ui/set -d '{"mode":"atom","method":"hf","Z":6,"mo":3}'
curl -s 'http://127.0.0.1:8787/v0/ui/set?mode=h2&bonding=1&R=1.4&reset_camera=1'
```

## WASM cwrap

The page loads `hydrogen.js`. `app.js` calls `Module._name` with `?v=` set to
the UI version (0.5.2). `cwrap` names omit the leading underscore. Argument
lists are the C++ definitions in `src/hydrogen.cpp`.

| | | | | | |
|--|--|--|--|--|--|
| `hydro_zeff` | `hydro_energy` | `hydro_energy_ev` | `hydro_rmax` | `hydro_expect_r` | `hydro_last_absmax` |
| `hydro_psi_re` | `hydro_psi_im` | `hydro_cloud` | `hydro_shell` | `hydro_slice` | `h2_overlap` |
| `h2_rmax` | `h2_req` | `h2_rfar` | `h2_psi_re` | `h2_psi2` | `h2_cloud` |
| `h2_shell` | `h2_slice` | `hf_atom_nmo` | `hf_atom_nbf` | `hf_atom_uhf` | `hf_atom_converged` |
| `hf_atom_homo` | `hf_atom_kind` | `hf_atom_na` | `hf_atom_nb` | `hf_atom_energy` | `hf_atom_energy_sto3g` |
| `hf_atom_s2` | `hf_atom_eps` | `hf_atom_occ` | `hf_atom_psi` | `hf_atom_rmax` | `hf_atom_cloud` |
| `hf_atom_shell` | `hf_atom_slice` | `hf_h2_energy` | `hf_h2_eps` | `hf_h2_psi` | `hf_h2_rmax` |
| `hf_h2_cloud` | `hf_h2_shell` | `hf_h2_slice` | `hf_mol_n` | `hf_mol_nmo` | `hf_mol_nbf` |
| `hf_mol_uhf` | `hf_mol_converged` | `hf_mol_homo` | `hf_mol_kind` | `hf_mol_na` | `hf_mol_nb` |
| `hf_mol_nelec` | `hf_mol_charge` | `hf_mol_mult` | `hf_mol_natom` | `hf_mol_nZ` | `hf_mol_nx` |
| `hf_mol_ny` | `hf_mol_nz` | `hf_mol_energy` | `hf_mol_s2` | `hf_mol_eps` | `hf_mol_occ` |
| `hf_mol_psi` | `hf_mol_rmax` | `hf_mol_cloud` | `hf_mol_shell` | `hf_mol_slice` | |

Heap buffers for a cloud use `_malloc` / `_free` (not orbital exports):

```js
const n = 500;
const xyzPtr = M._malloc(n * 3 * 4);
const auxPtr = M._malloc(n * 4);
const filled = M._hydro_cloud(2, 1, 0, 1, 1, 1, n, 1, xyzPtr, auxPtr);
M._free(auxPtr);
M._free(xyzPtr);
```
