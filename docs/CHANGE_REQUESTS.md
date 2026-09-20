# Change requests — hydrogen-orbitals

Richard UI / bug / feature asks are logged here before or with the fix.
Commit messages reference the CR id (e.g. `fix(CR-001): …`).
Land Mac + box; no push unless asked.

| id | date | status | commit | request |
|----|------|--------|--------|---------|
| CR-001 | 2026-09-19 | done | `42413b6` | Plot origin off the view screen; center it (atomic + H₂). |

## CR-001 — Center plot origin

- **Opened:** 2026-09-19 (Richard via Alpha)
- **Closed:** 2026-09-19
- **Status:** done (UI verified atomic + H₂; fix commit `42413b6`)
- **Request:** The origin of the plot is off the view screen — it should be centered. Fix camera/viewport so the atom (or H₂ midpoint) origin stays centered in the WebGL view on load and after orbital/mode changes. Verify atomic + H₂.
- **Fix:** `#gl` absolute-fills `.view3d`; `resetCamera()` on load / Reset view / mode & orbital / H₂ bonding changes; column-major `lookAt`; camera targets world origin (+ pan). Version **0.2.1**.
- **Verify:** atomic 2p_z / 2p_x, H₂ σ_g, Reset view — origin centered; canvas fills panel. Shots: `shots/cr001-*.png`.
