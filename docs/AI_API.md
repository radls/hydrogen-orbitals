# AI API v0 — hydrogen-orbitals

Local JSON HTTP API so agents can call the **C++ orbital core** without the
browser. **No authentication.** The process binds **127.0.0.1 only**.

The web UI is **v0.2.4**. This API reports **`0.3.1-api`**.

Default origin (browser poller and curl): **`http://127.0.0.1:8787`**. Localhost
only — there is no remote endpoint.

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
Unknown path → **404**. Methods other than GET / POST / CORS `OPTIONS` → **405**.
POST is only accepted on `/v0/ui/set` and `/v0/ui/ack` (compute routes stay GET).

| Method | Path | JSON |
|--------|------|------|
| GET | `/health` | `{ok, version, name}` |
| GET | `/v0/modes` | `{modes:["atom","h2"], descriptions:{…}}` |
| GET | `/v0/orbitals` | `{orbitals:[{n,l,m,id,name}, …]}` UI grid |
| GET | `/v0/energy?n=` | `{n, hartree, eV}` |
| GET | `/v0/rmax?n=&l=` | `{n, l, rmax_a0}` |
| GET | `/v0/expect_r?n=&l=` | `{n, l, expect_r_a0}` ⟨r⟩ = [3n² − ℓ(ℓ+1)] / 2 |
| GET | `/v0/psi?n=&l=&m=&real=1&x=&y=&z=` | `{re, im}` (`im` is 0 if `real=1`) |
| GET | `/v0/density?n=&l=&m=&real=1&square=1&x=&y=&z=` | `{value}` \|ψ\|² or \|ψ\| |
| GET | `/v0/cloud?n=&l=&m=&real=1&square=1&npoints=500&seed=` | `{count, npoints_requested, points:[[x,y,z,aux],…]}` max 2000 pts |
| GET | `/v0/slice?n=&l=&m=&real=1&square=1&plane=1&width=64&height=64` | `{width,height,absmax,values:[…]}` row-major; width/height capped at 128 |
| GET | `/v0/shell?n=&l=&m=&real=1&square=1&grid=32&iso=0.08&max_points=500` | isosurface, same `points` shape as cloud; cap 2000. Alias: `/v0/isosurface` |
| GET | `/v0/h2/constants` | `{R_eq, R_far}` |
| GET | `/v0/h2/overlap?R=` | `{R, S}` |
| GET | `/v0/h2/psi2?R=&bonding=1&x=&y=&z=` | `{psi2}` |
| GET | `/v0/h2/cloud?R=&bonding=1&square=1&npoints=500&seed=` | same cloud shape + `nuclei` |
| GET | `/v0/h2/slice?R=&bonding=1&square=1&plane=1&width=64&height=64` | slice through the LCAO MO; optional `extent` |
| GET | `/v0/h2/shell?R=&bonding=1&square=1&grid=32&iso=0.08&max_points=500` | H₂ isosurface + `nuclei`. Alias: `/v0/h2/isosurface` |
| GET | `/v0/ui/state` | `{rev, desired:{…}, applied:{…}}` UI drive snapshot |
| GET or POST | `/v0/ui/set` | partial update of desired UI state (query and/or JSON body); returns the state |
| GET or POST | `/v0/ui/ack` | `{rev}` — browser reports the applied revision |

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
| `plane` | `1` (xz) | `0`/`xy`, `1`/`xz`, `2`/`yz` |
| `width`,`height` | `64` | positive integers; **capped at 128** |
| `grid` | `32` | isosurface sampling grid; clamped 16..96 (same as WASM) |
| `iso` | `0.08` | fraction of max for the isosurface (0–1). Values 1–100 are treated as percent |
| `max_points` | `500` | isosurface point cap; **capped at 2000**. `npoints` is accepted as an alias |
| `extent` | H₂ view box | optional H₂ slice half-width (a₀) |

Cloud `aux`: real orbitals / H₂ → signed weight (`sign(ψ) · |ψ|²` or `|ψ|`);
complex atomic → `atan2(im, re)` phase. H₂ `nuclei` are A, B on z at `±R/2`.

Named orbitals in `/v0/orbitals` match `ORBITALS` in `app.js` (1s … 3d_xy).

Slice `values` are row-major floats (`values[j * width + i]`), same signed
weight as the WASM `_hydro_slice` / `_h2_slice` fill. `absmax` is
`max |values|` (and equals `hydro_last_absmax()` after the call).

## UI drive (CR-009)

`ho-api` holds a **desired UI state**. The browser (when the page is served
from localhost) polls `GET /v0/ui/state` every ~250 ms and, when `rev` is
newer than the last applied revision, copies the desired fields onto the live
visualizer (mode, n/ℓ/m/real, H₂ bonding + R, vis, square, npoints, iso) and
calls `resetCamera()` if `reset_camera` is true. It then `POST /v0/ui/ack`
with that `rev`. If the API is down, polling fails quietly (chip **API drive:
off**); there is no console-spam loop.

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
    "n": 2, "l": 1, "m": 0, "real": 1,
    "bonding": 1, "R": 7.5, "h2t": 0,
    "vis": "cloud", "square": 1,
    "npoints": 22000, "iso": 0.08,
    "reset_camera": false, "rev": 3
  },
  "applied": { "…same keys…", "rev": 3 }
}
```

`rev` is a monotonic integer, bumped on every `/v0/ui/set` that includes at
least one recognized field. Partial updates are OK. `reset_camera` is
**one-shot**: the browser applies it, then clears the flag via `/v0/ui/ack`,
or the next poll after it has been served auto-clears it (no extra rev bump).

`POST /v0/ui/set` accepts a JSON object body. `GET /v0/ui/set?...` is the
query equivalent (easy curl). JSON `true`/`false` and `0`/`1` both work for
flags. Setting `R` also updates `h2t` (smoothstep inverse of the UI transport);
setting `h2t` (0–1) updates `R`. UI `n` is clamped to 1..3 (the visualizer
grid). `npoints` here is the **visualizer** point count (not the HTTP cloud
cap). Both set and ack return the same JSON as `/v0/ui/state`.

## curl examples

```bash
curl -s http://127.0.0.1:8787/health
# {"ok":true,"version":"0.3.1-api","name":"hydrogen-orbitals"}

curl -s http://127.0.0.1:8787/v0/modes
curl -s http://127.0.0.1:8787/v0/orbitals

curl -s 'http://127.0.0.1:8787/v0/energy?n=1'
# {"n":1,"hartree":-0.5,"eV":-13.605693123}

curl -s 'http://127.0.0.1:8787/v0/rmax?n=2&l=1'
curl -s 'http://127.0.0.1:8787/v0/expect_r?n=2&l=1'
# {"n":2,"l":1,"expect_r_a0":5}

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
curl -s 'http://127.0.0.1:8787/v0/ui/set?mode=h2&bonding=1&R=1.4&reset_camera=1'
curl -s http://127.0.0.1:8787/v0/ui/state

# 400
curl -s http://127.0.0.1:8787/v0/energy
# {"error":"missing parameter n"}
```

Pretty-print: pipe through `python3 -m json.tool`.

## WASM `cwrap` (in-browser agents)

The page loads `hydrogen.js` / `hydrogen.wasm` via `HydrogenModule()`. After
`await HydrogenModule({ locateFile: p => p + '?v=0.2.4' })`, exports are on the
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
