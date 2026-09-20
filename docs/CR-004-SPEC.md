# CR-004 — Multi-element orbitals n≤3, Z=1…8 (H–O)

Implement in `/workspace/hydrogen-orbitals`. Land Mac + box. **No push.**
Scientist will EUT for accept — prioritize **theory honesty labels**.

## Scope
- Elements **Z = 1…8**: H, He, Li, Be, B, C, N, O
- Orbitals with **n ≤ 3** only (same nlm grid as today: 1s…3d)
- **Not** exact multi-electron atoms. Use **hydrogenic orbitals with Z_eff** (Slater-type screening). State this clearly everywhere.

## Physics (must implement)
1. Add Z_eff (or Z) into C++ hydrogenic evaluation:
   - Length scale: evaluate Z=1 functions at `r' = Z_eff * r` and multiply radial by `Z_eff^{3/2}` (standard hydrogenic Z scaling), OR equivalently ρ = 2 Z_eff r / n in radial_R.
   - Energy: `E = -Z_eff² / (2 n²)` Hartree; eV = ×27.211…
   - ⟨r⟩: `[3n² − l(l+1)] / (2 Z_eff)` a₀
   - rmax scales as `1/Z_eff`
2. **Z_eff table** (document in code + AI_API.md): Slater-style effective nuclear charge for the **orbital being shown** (n,ℓ) of element Z. Use a clear, fixed table for Z=1…8 and (n,ℓ) with n≤3 — no inventing per-frame. Include comment citing “Slater-type screening / hydrogenic Z_eff approximation”.
3. H₂ mode stays **H only** (Z=1 LCAO); element picker disabled or forced H in H₂ mode.
4. Rebuild WASM (`./build.sh`) and native `make api` / tests.

## UI (app.js + index.html + style)
- Element picker (H…O) above or beside orbital grid when mode=atom.
- HUD / facts / science copy: show **element, Z, Z_eff, “hydrogenic Z_eff approx — not exact multi-e”**.
- When Z>1, never imply exact Schrödinger H-atom for that element.
- Version bump **0.3.0** (feature). Cache-bust assets.
- Wire **element / Z / Z_eff** into CR-009 UI drive: `/v0/ui/state` + `/v0/ui/set` include `Z` or `element` (symbol or Z).

## API (`src/api.cpp`, docs/AI_API.md)
- Bump API version **0.4.0-api**
- All atomic endpoints take optional `Z=` (default 1) or `element=C`:
  energy, rmax, expect_r, psi, density, cloud, slice, shell
- `/v0/elements` → list `{Z, symbol, name}` for 1…8
- `/v0/zeff?Z=&n=&l=` → `{Z,n,l,Z_eff, note}`
- `/v0/modes` descriptions mention Z_eff approx for multi-e
- UI drive fields include `Z` / `element`

## CHANGE_REQUESTS.md
Mark CR-004 open→done when smoke-passed (Scientist accept separate). Note ACCEPT pending Scientist EUT.

## Verify (smoke only — not Scientist EUT)
```
./build.sh && make api
./ho-api --port 8787 &
curl 'http://127.0.0.1:8787/v0/zeff?Z=6&n=2&l=1'
curl 'http://127.0.0.1:8787/v0/energy?n=1&Z=1'   # -0.5
curl 'http://127.0.0.1:8787/v0/energy?n=1&Z=2'   # ~ -Z_eff^2/2 for He 1s
curl 'http://127.0.0.1:8787/v0/ui/set?mode=atom&Z=8&n=2&l=1&m=0'
```
Serve UI, confirm element picker + honesty label visible.

Summarize files changed.
