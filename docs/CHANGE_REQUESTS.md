# Change requests — hydrogen-orbitals

Richard UI / bug / feature asks are logged here before or with the fix.
Commit messages reference the CR id (e.g. `fix(CR-001): …`).
Land Mac + box; no push unless asked.

**Standing bar:** App must be **usable and meaningful**. Fix visual issues / barriers to effective use as they appear (same CR process). Keep science honest (probability density, not planetary orbits).

## Product vision (long-term — document, not full build yet)

1. Orbitals for **all elements** (beyond H) — CR-004: n≤3, Z=1…8 Z_eff (**Scientist ACCEPT**). CR-017: HF/STO-3G default (**Scientist ACCEPT**). CR-018: H₂O, O₂, CO₂ (no CO₃).
2. **Dynamic molecule building** UI + model (CR-005).
3. **API for AI** to leverage the compute/visualizer (CR-003 v0 now; expand later).

| id | date | status | commit | request |
|----|------|--------|--------|---------|
| CR-001 | 2026-09-19 | done | `42413b6` | Plot origin off the view screen; center it (atomic + H₂). |
| CR-002 | 2026-09-19 | done | `6ed46de` | Usability / visual barrier pass (v0.2.2). |
| CR-003 | 2026-09-19 | done | `352f3b5` | AI API v0 — local API for agents + `docs/AI_API.md`. |
| CR-004 | 2026-09-20 | done | `a89cd86` | Multi-element n≤3 orbitals Z=1…8 (H–O); Z_eff honesty. Scientist ACCEPT. |
| CR-005 | 2026-09-19 | deferred | — | Dynamic molecule builder UI + model. |
| CR-007 | 2026-09-20 | done | `77f9cda` | Cloud density too high — reduce default so structure is readable. |
| CR-008 | 2026-09-20 | done | `77f9cda` | Origin still not centered in the viewport (re-debug camera). |
| CR-009 | 2026-09-20 | done | `34d534b` | UI↔API drive bridge — API drives live visualizer. |
| CR-010 | 2026-09-20 | done | `34d534b` | GET /v0/expect_r?n=&l= closed-form ⟨r⟩. |
| CR-011 | 2026-09-20 | done | `34d534b` | HTTP slice / isosurface (not only /v0/cloud). |
| CR-012 | 2026-09-20 | done | `34d534b` | Favicon 404. |
| CR-013 | 2026-09-20 | done | `34d534b` | Doc: unblock CR-004 after 009–011. |
| CR-014 | 2026-09-20 | done | `34d534b` | Doc nit: CR-003-SPEC.md historical / refresh versions. |
| CR-015 | 2026-09-20 | done | `34d534b` | UI: sidebar controls below fold. |
| CR-016 | 2026-09-20 | done | `34d534b` | Gate WebGL/debug probe readback. |
| CR-017 | 2026-09-20 | done | `7492c22` | Hartree–Fock / STO-3G for H–O + H₂. Scientist ACCEPT. |
| CR-018 | 2026-09-20 | done | `9d52b54` | Molecules H₂O, O₂, CO₂ under HF/STO-3G (no CO₃). Scientist ACCEPT. |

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

## CR-004 — Multi-element orbitals n≤3, Z=1…8 (H–O)

- **Opened:** 2026-09-19 (Richard via Alpha); **scoped 2026-09-20**
- **Closed (smoke):** 2026-09-20
- **Status:** done. **Scientist ACCEPT** 2026-09-20 via Alpha. Mac `a89cd86` (+ `4d12ed0` docs).
- **Request (scoped):** Electron orbitals with **n≤3** for **all elements up to oxygen** (Z=1…8: H, He, Li, Be, B, C, N, O).
  - UI: pick element + orbital (1s, 2s, 2p, 3s, 3p, 3d as applicable for n≤3)
  - Theory honesty: multi-electron is **not** exact H; use stated approximation (e.g. hydrogenic with Z_eff / Slater-type screening); label clearly in UI + `docs/AI_API.md` /modes
  - C++/WASM compute; API exposes element+orbital; UI↔API drive (CR-009) must work for element switch
  - Usable/meaningful visuals; Scientist does UI+API EUT for accept
- **Fix:** Slater-type Z_eff table in `wavefunction.hpp` (fixed, no per-frame invention). Hydrogenic ρ = 2 Z_eff r / n; E = −Z_eff²/(2n²); ⟨r⟩ and rmax scale as 1/Z_eff. Element picker H…O; H₂ forced Z=1. App **0.3.0**; API **0.4.0-api**. `/v0/elements`, `/v0/zeff`, optional `Z=` / `element=` on atomic endpoints and UI drive.
- **Verify (smoke, not Scientist EUT):** `./build.sh && make api`; `/v0/zeff?Z=6&n=2&l=1`; energy n=1 Z=1 → −0.5; energy n=1 Z=2 → −Z_eff²/2 (He 1s); `/v0/ui/set?mode=atom&Z=8&n=2&l=1&m=0`.
- **Accept:** Scientist ACCEPT (physics + UI/API EUT) 2026-09-20 via Alpha.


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



## CR-009 — UI↔API drive bridge (priority)

- **Accept:** Scientist ACCEPT 2026-09-20 via Alpha (with CR-010/011).

- **Opened:** 2026-09-20 (Scientist EUT via Alpha)
- **Closed:** 2026-09-20
- **Status:** done (box local; Scientist EUT pending)
- **Request:** HTTP API is compute-only; app.js never talks to :8787. Scientist must set mode/orbital/H₂ R+bonding/viz/reset camera (and get state) so API drives the live visualizer. Push or poll OK for v0.
- **Fix:** `ho-api` holds desired+applied UI state (`GET /v0/ui/state`, `GET|POST /v0/ui/set`, `GET|POST /v0/ui/ack`). POST support added. Browser polls `http://127.0.0.1:8787/v0/ui/state` every 250 ms (fail-soft), applies on `rev` bump, one-shot `reset_camera`, optional “API drive: on/off” chip. App **0.2.4**; API **0.3.1-api**.
- **Verify:** `curl` set/state/health (smoke). Scientist EUT for live visualizer.

## CR-010 — GET /v0/expect_r (nice)

- **Opened:** 2026-09-20 (Scientist EUT via Alpha)
- **Closed:** 2026-09-20
- **Status:** done (box local; Scientist EUT pending)
- **Request:** `GET /v0/expect_r?n=&l=` closed-form ⟨r⟩ parity with UI.
- **Fix:** `{n,l,expect_r_a0}` via `hydro::expect_r` = [3n² − ℓ(ℓ+1)] / 2.

## CR-011 — HTTP slice / isosurface (nice)

- **Opened:** 2026-09-20 (Scientist EUT via Alpha)
- **Closed:** 2026-09-20
- **Status:** done (box local; Scientist EUT pending)
- **Request:** HTTP slice and isosurface endpoints (not only `/v0/cloud`).
- **Fix:** `GET /v0/slice`, `/v0/shell` (`/v0/isosurface` alias), `/v0/h2/slice`, `/v0/h2/shell` reuse `hydro_slice` / `hydro_shell` / `h2_*`. Slice dim cap 128; shell points cap 2000.


## CR-009 — UI↔API drive bridge (priority)

Implemented: `GET/POST /v0/ui/state|set|ack`; browser polls :8787 ~250ms; chip “API drive”. API **0.3.1-api**, UI **0.2.4**. Scientist EUT for accept.

## CR-010 — GET /v0/expect_r

Implemented: `{n,l,expect_r_a0}` via `hydro::expect_r` = [3n²−ℓ(ℓ+1)]/2. Scientist EUT.

## CR-011 — HTTP slice / isosurface

Implemented: `/v0/slice`, `/v0/shell` (+ H₂ variants). Caps documented in `docs/AI_API.md`. Scientist EUT.

## CR-012 — Favicon 404

- **Opened:** 2026-09-20 (Scientist via Alpha)
- **Status:** done
- **Fix:** `favicon.svg` + `favicon.ico`; `<link rel="icon">` in `index.html`.

## CR-013 — Doc: unblock CR-004

- **Opened:** 2026-09-20 (Scientist via Alpha)
- **Status:** done
- **Fix:** CR-004 table/status → **ready** (Z_eff honesty bar unchanged). Start only when queued work after this land is requested / greenlit.

## CR-014 — Doc nit CR-003-SPEC.md

- **Opened:** 2026-09-20 (Scientist via Alpha)
- **Status:** done
- **Fix:** Historical banner; current contract is `docs/AI_API.md` (UI v0.2.4 / API 0.3.1-api).

## CR-015 — Sidebar controls below fold

- **Opened:** 2026-09-20 (Scientist via Alpha)
- **Status:** done
- **Fix:** Tighter panel padding/heading gaps; sticky “more controls ↓” when picker overflows.

## CR-016 — WebGL / debug readback (low)

- **Opened:** 2026-09-20 (Scientist via Alpha)
- **Status:** done
- **Fix:** Hidden `#probe` JSON (extra WASM evals each sample) only when `?probe=1`. No per-frame `readPixels` in app.js.

## CR-017 — Hartree–Fock orbitals for H–O + H₂ HF

- **Opened:** 2026-09-20 (Richard via Alpha)
- **Closed (smoke):** 2026-09-20
- **Status:** done. **Scientist ACCEPT** 2026-09-20 via Alpha. Mac `7492c22` (+ `32249b2` docs).
- **Request:** Replace Slater Z_eff hydrogenic cartoons with real HF/SCF for visualization + API.
  - Atoms Z=1…8 (n≤3 UI window): RHF closed shells; UHF open shells (policy documented). Basis STO-3G (name in UI/API). Canonical HF MOs as |ψ|²/sign(ψ). Report ε_i and E_HF. Honesty: “Hartree–Fock / STO-3G — not exact multi-e; no correlation.”
  - H₂: HF BO R-scan; bonding/antibonding from HF MOs; not full CI — say so. Element H-only.
  - API/drive: method, basis, Z/element, MO index, ε_i, E_HF; UI↔API drive.
  - Out of scope: CI/CCSD, DFT, heavy Z, CR-005 molecule builder.
- **Fix:** STO-3G SCF in `src/hf.cpp` (RHF He/Be; UHF Li,B,C,N,O; exact 1s for H). H₂ RHF. Default `method=hf`; `method=zeff` keeps CR-004 cartoons. App **0.4.0**; API **0.5.0-api**. Native tests: H −0.5, He E_HF ≈ −2.8078, Be 2s node, C 2p node, H₂ E(1.4) ≈ −1.117 below 2E(H).
- **Verify (smoke, not Scientist EUT):** `./build.sh && make test && make api`; `/health` 0.5.0-api; `/v0/energy?method=hf&Z=2`; `/v0/ui/set?mode=atom&method=hf&Z=6&mo=3`.
- **Accept bar:** Scientist theory spot-checks + live EUT + API drive.
- **Accept:** Scientist ACCEPT (physics + UI/API EUT) 2026-09-20 via Alpha.
- **Land:** box local (no push); Mac + box; no push unless asked.

## CR-018 — Molecules H₂O, O₂, CO₂ (HF/STO-3G)

- **Opened:** 2026-09-20 (Richard via Alpha)
- **Closed (smoke):** 2026-09-20
- **Status:** done. **Scientist ACCEPT** 2026-09-20 via Alpha (amend, no CO₃; HEAD pin b4b4256). CR-017 remains Scientist ACCEPT.
- **Request:** Add fixed-geometry molecules under existing HF/STO-3G (CR-017):
  - H₂O (neutral), O₂ (neutral open-shell UHF), CO₂ (neutral)
  - Canonical HF MOs; ε_i, E_HF, ⟨S²⟩ if UHF; UI molecule picker + API/drive
  - Honesty: HF/STO-3G — not exact; no correlation; not full CI
  - **Amend:** no CO₃ / carbonate (Richard correction)
- **Fix:** Multi-center STO-3G SCF in `src/hf.cpp` (`MolHF`). H₂O RHF singlet (E ≈ −74.96 Ha); O₂ UHF triplet ⟨S²⟩ ≈ 2.01; CO₂ RHF. App **0.5.1** (CO₂ D∞h nit → **0.5.2**); API **0.6.1-api**. `/v0/molecules`; `mode=molecule&molecule=h2o|o2|co2` on energy/cloud/slice/shell/psi; UI drive `molecule` + `mo`. `molecule=co3` → 400 JSON. First land (`ae43907`) included CO₃²⁻; amend removes it.
- **Geometries (cited in `hf.cpp` + `docs/AI_API.md`):** H₂O Benedict/Gailar/Plyler 1956 r(OH)=0.9572 Å, 104.52°; O₂ Huber/Herzberg r_e=1.20752 Å; CO₂ CCCBDB r(C–O)=1.1621 Å linear.
- **Out of scope:** CR-005 builder, DFT/CI, geometry opt UI, CO₃
- **Verify (smoke, not Scientist EUT):** `make test && make api && ./build.sh`; `/health` 0.6.1-api; `/v0/molecules` lists only h2o, o2, co2; `/v0/energy?mode=molecule&molecule=h2o`; `/v0/energy?mode=molecule&molecule=co3` → 400.
- **Accept bar:** Scientist theory spot-checks + live EUT + API drive.
- **Accept:** Scientist ACCEPT (physics + UI/API EUT) 2026-09-20 via Alpha (amend, no CO₃). Optional nit: CO₂ UI strip notes **linear D∞h** (app **0.5.2**).
- **Land:** Mac `9d52b54` drop-CO₃ (+ docs); CO₂ D∞h nit follow-up; no push unless asked.
- **Known limitations:** STO-3G / no correlation / not full CI; geometries not HF-optimized; O₂ UHF has mild spin contamination (⟨S²⟩ ≈ 2.01 vs 2).
