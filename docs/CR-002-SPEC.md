# CR-002 — Usability / visual barrier pass (v0.2.2)

Implement in `/workspace/hydrogen-orbitals`. Land-ready. No push. No invent credentials.

## Must fix (from UI audit + Richard)

### 1. Electron clouds clearly visible
- Point cloud: larger points, higher alpha, brighter copper/steel contrast (already partially bumped — push further if needed so clouds read clearly on `#08090c`).
- Isosurface: today ~1.4k pts with `grid=48` looks sparse/faint. Raise shell grid (e.g. 72–96) for atomic + H₂ shell calls; keep using npoints as max; larger shell point size / alpha so surfaces read as shells not dust.
- Canvas2d fallback: matching brighter opacities.
- Cache-bust assets in `index.html`: `style.css?v=0.2.2` and `app.js?v=0.2.2` (and wasm load URL if set in JS).

### 2. Camera framing
- Default framing too tight/low: lobes/nuclei clip after rotate/reset. Adjust `resetCamera()` defaults (slightly lower pitch, slightly larger `dist`, FOV if needed) so atom / H₂ midpoint stay comfortably in frame with margin after Reset.
- Keep origin-centered look-at (CR-001). Re-center still on mode/orbital/bonding changes.

### 3. H₂ antibonding copy
- When antibonding selected: banner/tagline must not say “σ bonding”; H₂ panel foot note must not say “Bonding density concentrates between the nuclei.” Update dynamically with bonding toggle (antibonding: density avoids the midplane / node between nuclei).
- Keep science honest (LCAO illustration).

### 4. Nice
- Hide/disable Points slider when Isosurface on; hide/disable Iso fraction when Point cloud on.
- Optional: one-line color legend near HUD (copper ψ>0, steel ψ<0).

## Version
Bump display to **0.2.2** everywhere user-facing.

## Verify
Do not need a browser MCP if unavailable — note what to verify. Summarize files changed.
