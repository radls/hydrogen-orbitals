> **Historical spec (CR-003).** Implemented. Current web UI **v0.2.4**, API **0.3.1-api**.
> Live contract: `docs/AI_API.md`. Do not treat this file as the current endpoint list.

# CR-003 — AI API v0

Implement in `/workspace/hydrogen-orbitals`. Land Mac + box. No push. Local-only. No auth invent.

## Goal
Small **local** API that AI/agents can call against the C++ orbital core.

## Prefer
**C++ native HTTP server** (reuse `src/wavefunction.hpp` + logic from `hydrogen.cpp` without requiring emscripten for the server). Optional: document existing WASM/cwrap exports in the same doc for browser use.

## Endpoints (JSON, CORS open for localhost)
Base default: `http://127.0.0.1:8787`

| Method | Path | Purpose |
|--------|------|---------|
| GET | `/health` | `{ok, version:"0.3.0-api", name}` |
| GET | `/v0/modes` | `["atom","h2"]` + short descriptions |
| GET | `/v0/orbitals` | list named orbitals (n,l,m,id,name) matching the UI grid |
| GET | `/v0/energy?n=` | `{n, hartree, eV}` |
| GET | `/v0/rmax?n=&l=` | `{n,l,rmax_a0}` |
| GET | `/v0/psi?n=&l=&m=&real=1&x=&y=&z=` | `{re, im}` (im 0 if real) |
| GET | `/v0/density?n=&l=&m=&real=1&square=1&x=&y=&z=` | `{value}` |ψ|² or |ψ| |
| GET | `/v0/cloud?n=&l=&m=&real=1&square=1&npoints=500&seed=` | capped sample: `{count, npoints_requested, points:[[x,y,z,aux],...]}` max 2000 pts |
| GET | `/v0/h2/constants` | `{R_eq, R_far}` |
| GET | `/v0/h2/overlap?R=` | `{R, S}` |
| GET | `/v0/h2/psi2?R=&bonding=1&x=&y=&z=` | `{psi2}` |
| GET | `/v0/h2/cloud?R=&bonding=1&square=1&npoints=500&seed=` | same cloud shape; include `nuclei` |

Invalid params → 400 JSON `{error}`.

## Build / run
- Native binary e.g. `ho-api` via Makefile target `api` using user-space g++ (`~/.local/bin/g++` or g++-14 wrappers).
- `./ho-api [--port 8787]` 
- Document in `docs/AI_API.md` (endpoints, examples with curl, how to build/run).
- Also document WASM cwrap names already in `hydrogen.js` for in-browser agents.

## Version
App display can stay 0.2.2; API reports `0.3.0-api` or bump app to **0.3.0** if you touch the web UI. Prefer bump README note only unless needed.

## CR log
Mark CR-003 in progress then done with commit when landed.

## Done when
`curl localhost:8787/health` works; energy + cloud + h2 endpoints smoke-tested; `docs/AI_API.md` complete; Mac landed; no push.
