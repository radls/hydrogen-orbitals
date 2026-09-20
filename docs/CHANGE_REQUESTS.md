# Change requests — hydrogen-orbitals

Richard UI / bug / feature asks are logged here before or with the fix.
Commit messages reference the CR id (e.g. `fix(CR-001): …`).
Land Mac + box; no push unless asked.

**Standing bar:** App must be **usable and meaningful**. Fix visual issues / barriers to effective use as they appear (same CR process). Keep science honest (probability density, not planetary orbits).

## Product vision (long-term — document, not full build yet)

1. Orbitals for **all elements** (beyond H) — approximate / basis-set approach TBD (CR-004).
2. **Dynamic molecule building** UI + model (CR-005).
3. **API for AI** to leverage the compute/visualizer (CR-003 v0 now; expand later).

| id | date | status | commit | request |
|----|------|--------|--------|---------|
| CR-001 | 2026-09-19 | done | `42413b6` | Plot origin off the view screen; center it (atomic + H₂). |
| CR-002 | 2026-09-19 | done | `6ed46de` | Usability / visual barrier pass (v0.2.2). |
| CR-003 | 2026-09-19 | done | `352f3b5` | AI API v0 — local API for agents + `docs/AI_API.md`. |
| CR-004 | 2026-09-19 | deferred | — | Multi-element orbitals (roadmap). |
| CR-005 | 2026-09-19 | deferred | — | Dynamic molecule builder UI + model. |
| CR-007 | 2026-09-20 | done | `77f9cda` | Cloud density too high — reduce default so structure is readable. |
| CR-008 | 2026-09-20 | done | `77f9cda` | Origin still not centered in the viewport (re-debug camera). |

## CR-001 — Center plot origin
- **Opened:** 2026-09-19 (Richard via Alpha)
- **Closed:** 2026-09-19
- **Status:** done (UI verified atomic + H₂; fix commit `42413b6`)
- **Request:** The origin of the plot is off the view screen — it should be centered. Fix camera/viewport so the atom (or H₂ midpoint) origin stays centered in the WebGL view on load and after orbital/mode changes. Verify atomic + H₂.
- **Fix:** `#gl` absolute-fills `.view3d`; `resetCamera()` on load / Reset view / mode & orbital / H₂ bonding changes; column-major `lookAt`; camera targets world origin (+ pan). Version **0.2.1**.
- **Verify:** atomic 2p_z / 2p_x, H₂ σ_g, Reset view — origin centered; canvas fills panel. Shots: `shots/cr001-*.png`.

## CR-002 — Usability / visual barrier pass (v0.2.2)
- **Opened:** 2026-09-19 (Richard via Alpha)
- **Closed:** 2026-09-19
- **Status:** done (UI verified; fix commit `6ed46de`)
- **Verify:** atomic 2p_z cloud + rotate/zoom/reset; 3d_z² iso 4352 pts; H₂ antibonding copy; sliders hide. Shots: `shots/cr002-*.png`.
- **Request:** Interact with UI; fix anything that blocks understanding or use (layout, labels, camera, controls, mobile, performance). Keep science honest (probability density).
- **Test add (Richard via Alpha, 2026-09-19):** Physically move the object in the view — drag to rotate/orbit, zoom/pan if available, Reset view; confirm origin stays meaningful and nothing clips off-screen. Not only n/ℓ/m toggles.
- **Visibility (Richard via Alpha, 2026-09-19):** Electron clouds must be clearly visible. Point cloud / isosurface / density rendering must read clearly (contrast, opacity, point size, density, lighting). Verify by rotating the view. Close when UI-verified.
- **Fix:** denser shell grid 84 (C++ max 96) + rebuild WASM; brighter larger points (cloud α≈0.62 / shell α≈0.98); camera pitch 0.26 dist 3.55; bonding/antibonding tagline + h2-foot copy; syncVisControls hide unused sliders; HUD legend; asset `?v=0.2.2` cache-bust. Version **0.2.2**.

## CR-003 — AI API v0
- **Opened:** 2026-09-19 (Richard via Alpha)
- **Closed:** 2026-09-19
- **Status:** done (unpaused 2026-09-20 after Scientist ACCEPT on CR-007/008; box `352f3b5`; POSIX `ho-api` builds on Mac. No push.)
- **Accept:** Scientist ACCEPT (API) 2026-09-20 via Alpha.
- **Request:** Design + implement a small local API that AI/agents can call (list orbitals/modes, sample \|ψ\|² / cloud params, H₂ R, energy readouts). Prefer C++ core + thin HTTP or documented WASM/cwrap surface. Document endpoints in `docs/AI_API.md`. No auth invent; local-only OK for v0.
- **Fix:** Native C++ HTTP server `src/api.cpp` + `make api` → `./ho-api [--port 8787]`. Binds 127.0.0.1, CORS open, no auth. Reuses `wavefunction.hpp` and cloud sampling from `hydrogen.cpp` (no emscripten). App UI **0.2.3**; API version **0.3.0-api**. Doc: `docs/AI_API.md` (curl + WASM cwrap names).
- **Verify:** `curl http://127.0.0.1:8787/health` → `{ok, version:"0.3.0-api", name}`; energy n=1 (−0.5 Ha); 1s ψ(0)=1/√π; cloud cap 2000; H₂ S(2), σ_g/σ_u* midpoint, nuclei in cloud JSON.

## CR-004 — Multi-element orbitals (backlog)
- **Opened:** 2026-09-19 (Richard via Alpha)
- **Status:** deferred (roadmap only; no full build yet)
- **Request:** Orbitals for all elements beyond H; approximate/basis-set approach TBD.

## CR-005 — Dynamic molecule builder (backlog)
- **Opened:** 2026-09-19 (Richard via Alpha)
- **Status:** deferred (roadmap only; no full build yet)
- **Request:** Dynamic molecule builder UI + model.


## CR-007 — Cloud density too high
- **Opened:** 2026-09-20 (Richard via Alpha — re-test after CR-002)
- **Closed:** 2026-09-20
- **Status:** done (UI verified; fix commit `77f9cda`)
- **Request:** Reduce default point-cloud / sample density (and/or opacity) so structure is readable, not a solid blob. Keep a control if useful; default must look clear.
- **Fix:** Default points **22000** (slider still 8k–120k); cloud α≈0.30 / point size 3.2; shell α≈0.78. Version **0.2.3**.
- **Verify:** 2p_z readable structure, not opaque blob. Shot: `shots/cr007-density-default.png`. Hero: `shots/cr007-008-hero.png`.
- **Accept:** Scientist ACCEPT (physics + usability) 2026-09-20 via Alpha.

## CR-008 — Origin still not centered in the viewport
- **Opened:** 2026-09-20 (Richard via Alpha — re-test after CR-001/002)
- **Closed:** 2026-09-20
- **Status:** done (UI verified; fix commit `77f9cda`)
- **Request:** CR-001/002 did not satisfy. Re-debug camera/lookAt/canvas layout so the nucleus / H₂ midpoint is visually centered on load and after Reset view. Verify by rotating.
- **Fix:** Lock `.layout` to `height: calc(100vh - …)` with side panels scrolling internally so the WebGL canvas center matches the visible panel center (tall side content no longer stretches the canvas off-screen).
- **Verify:** origin on H/V midlines after load, rotate, Reset. Shots: `shots/cr008-centered-reset.png`, `shots/cr007-008-hero.png`.
- **Accept:** Scientist ACCEPT (physics + usability) 2026-09-20 via Alpha.

