# AI API v0 — hydrogen-orbitals

Local JSON HTTP API so agents can call the **C++ orbital core** without the
browser. **No authentication.** The process binds **127.0.0.1 only**.

The web UI remains **v0.2.3**. This API reports **`0.3.0-api`**.

Units are atomic units (a₀ = 1, Hartree). H₂ is the same LCAO illustration as
the UI — **not** full CI / not the exact two-electron H₂ wavefunction.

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
Unknown path → **404**. Non-GET (except CORS `OPTIONS`) → **405**.

| Method | Path | JSON |
|--------|------|------|
| GET | `/health` | `{ok, version, name}` |
| GET | `/v0/modes` | `{modes:["atom","h2"], descriptions:{…}}` |
| GET | `/v0/orbitals` | `{orbitals:[{n,l,m,id,name}, …]}` UI grid |
| GET | `/v0/energy?n=` | `{n, hartree, eV}` |
| GET | `/v0/rmax?n=&l=` | `{n, l, rmax_a0}` |
| GET | `/v0/psi?n=&l=&m=&real=1&x=&y=&z=` | `{re, im}` (`im` is 0 if `real=1`) |
| GET | `/v0/density?n=&l=&m=&real=1&square=1&x=&y=&z=` | `{value}` \|ψ\|² or \|ψ\| |
| GET | `/v0/cloud?n=&l=&m=&real=1&square=1&npoints=500&seed=` | `{count, npoints_requested, points:[[x,y,z,aux],…]}` max 2000 pts |
| GET | `/v0/h2/constants` | `{R_eq, R_far}` |
| GET | `/v0/h2/overlap?R=` | `{R, S}` |
| GET | `/v0/h2/psi2?R=&bonding=1&x=&y=&z=` | `{psi2}` |
| GET | `/v0/h2/cloud?R=&bonding=1&square=1&npoints=500&seed=` | same cloud shape + `nuclei` |

### Flags and ranges

| Param | Default | Notes |
|-------|---------|--------|
| `n` | required where used | integer 1..8 (`valid_nlm`; UI only uses n≤3) |
| `l`,`m` | required where used | `0 ≤ l < n`, `−l ≤ m ≤ l` |
| `real` | `1` | `0` or `1`. Chemistry real combinations vs complex Y_ℓm |
| `square` | `1` | `1` → \|ψ\|², `0` → \|ψ\| |
| `x`,`y`,`z` | required for ψ / density | finite Bohr radii |
| `npoints` | `500` | positive integer; **capped at 2000**. `npoints_requested` is the uncapped value |
| `seed` | core default | unsigned 32-bit; omit or `0` uses the same defaults as WASM |
| `R` | required for H₂ | overlap: `0 ≤ R ≤ 40`; ψ²/cloud: `0 < R ≤ 40` (a₀) |
| `bonding` | `1` | `1` σ_g, `0` σ_u* |

Cloud `aux`: real orbitals / H₂ → signed weight (`sign(ψ) · |ψ|²` or `|ψ|`);
complex atomic → `atan2(im, re)` phase. H₂ `nuclei` are A, B on z at `±R/2`.

Named orbitals in `/v0/orbitals` match `ORBITALS` in `app.js` (1s … 3d_xy).

## curl examples

```bash
curl -s http://127.0.0.1:8787/health
# {"ok":true,"version":"0.3.0-api","name":"hydrogen-orbitals"}

curl -s http://127.0.0.1:8787/v0/modes
curl -s http://127.0.0.1:8787/v0/orbitals

curl -s 'http://127.0.0.1:8787/v0/energy?n=1'
# {"n":1,"hartree":-0.5,"eV":-13.605693123}

curl -s 'http://127.0.0.1:8787/v0/rmax?n=2&l=1'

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

# 400
curl -s http://127.0.0.1:8787/v0/energy
# {"error":"missing parameter n"}
```

Pretty-print: pipe through `python3 -m json.tool`.

## WASM `cwrap` (in-browser agents)

The page loads `hydrogen.js` / `hydrogen.wasm` via `HydrogenModule()`. After
`await HydrogenModule({ locateFile: p => p + '?v=0.2.3' })`, exports are on the
module both as **`Module._name`** (what `app.js` uses) and via **`Module.cwrap`**.
`cwrap` takes the name **without** the leading underscore.

| `cwrap` name | C signature | Notes |
|--------------|-------------|--------|
| `hydro_energy` | `double(int n)` | Hartree, E = −1/(2n²) |
| `hydro_energy_ev` | `double(int n)` | eV |
| `hydro_rmax` | `double(int n, int l)` | view box, a₀ |
| `hydro_last_absmax` | `float(void)` | last slice/shell abs max |
| `hydro_psi_re` | `double(n,l,m,real,x,y,z)` | |
| `hydro_psi_im` | `double(n,l,m,real,x,y,z)` | 0 for real orbitals |
| `hydro_cloud` | `int(n,l,m,real,square,npoints,seed, float* xyz, float* aux)` | fill count |
| `hydro_shell` | `int(n,l,m,real,square,grid,iso_frac,max_points, xyz, aux)` | isosurface |
| `hydro_slice` | `void(n,l,m,real,square,plane,width,height, float* out)` | plane 0=xy,1=xz,2=yz |
| `h2_overlap` | `double(double R)` | S(R) = e^{−R}(1+R+R²/3) |
| `h2_rmax` | `double(double R)` | |
| `h2_req` | `double(void)` | 1.40 a₀ |
| `h2_rfar` | `double(void)` | 7.50 a₀ |
| `h2_psi_re` | `double(R, bonding, x, y, z)` | |
| `h2_psi2` | `double(R, bonding, x, y, z)` | |
| `h2_cloud` | `int(R, bonding, square, npoints, seed, xyz, aux)` | |
| `h2_shell` | `int(R, bonding, square, grid, iso_frac, max_points, xyz, aux)` | |
| `h2_slice` | `void(R, bonding, square, plane, width, height, extent, out)` | |
| `malloc` / `free` | `void*(size)` / `void(ptr)` | heap for cloud/slice buffers |

Example (browser console, after the app has loaded WASM):

```js
const M = /* the HydrogenModule instance */;
const energy = M.cwrap('hydro_energy', 'number', ['number']);
energy(1);  // -0.5

const psi_re = M.cwrap('hydro_psi_re', 'number',
  ['number','number','number','number','number','number','number']);
psi_re(1, 0, 0, 1, 0, 0, 0);  // 1/√π ≈ 0.56419
```

Point-cloud buffers (same layout as the HTTP `points` arrays):

```js
const n = 500;
const xyzPtr = M._malloc(n * 3 * 4);
const auxPtr = M._malloc(n * 4);
const filled = M._hydro_cloud(2, 1, 0, 1, 1, n, 1, xyzPtr, auxPtr);
const xyz = new Float32Array(M.HEAPF32.buffer, xyzPtr, filled * 3);
const aux = new Float32Array(M.HEAPF32.buffer, auxPtr, filled);
// …copy out, then:
M._free(xyzPtr);
M._free(auxPtr);
```

`app.js` calls `mod._hydro_*` / `mod._h2_*` directly rather than `cwrap`.
The HTTP API is the preferred surface for **native** agents; WASM is for
in-page / browser agents that already load the visualizer.
