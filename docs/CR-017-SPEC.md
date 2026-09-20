# CR-017 — Hartree–Fock orbitals for H–O + H₂ HF

Implement in `/workspace/hydrogen-orbitals`. Land Mac + box. **No push.**
Scientist will EUT. Prefer **correct small HF** over a fancy incomplete engine.

## Goal
Replace Slater **Z_eff hydrogenic cartoons** as the **default atomic visualization** with real **Hartree–Fock / SCF** MOs for Z=1…8 and **H₂ HF**. Keep the existing Z_eff path as `method=zeff` (legacy / comparison), default `method=hf`.

## Policy (document in UI + AI_API.md + code comments)
- **Closed shells** (He, Be): **RHF** (Roothaan–Hall).
- **Open shells** (Li, B, C, N, O): **UHF** (unrestricted; visualize α MOs by default; report E_HF and ⟨S²⟩).
- **H (Z=1)**: one-electron — may use exact hydrogenic **or** HF/STO-3G (1 AO); label method clearly. Prefer exact hydrogenic when `method=hf` and Z=1 for energy/ψ match to known H, OR run HF and show it matches.
- **Basis:** **STO-3G** only for v0 (name everywhere). Optional note that 3-21G is future.
- **Honesty string (required):** `Hartree–Fock / STO-3G — not exact multi-e; no correlation.`
- H₂: HF under Born–Oppenheimer; R scan; bonding/antibonding = occupied/virtual HF MOs. **Not full CI** — say so. Element picker H-only.

## Out of scope
Full CI/CCSD, DFT, Z>8, dynamic molecule builder (CR-005), relativistic.

## C++ architecture (new modules OK)
Suggested layout (adapt as needed):
- `src/hf/` or `src/scf.hpp` + `.cpp`: basis (STO-3G exponents/coeffs for H–O), overlap S, kinetic T, nuclear V, two-electron (or density-fitted / naive O(N^4) for tiny N), DIIS optional, SCF converge.
- Atomic SCF for Z=1…8 ground config; return MO coefficients C, orbital energies ε, E_HF, occupation.
- Evaluate MO ψ_i(r) on grids for cloud / slice / shell (reuse sampling patterns from `hydrogen.cpp`).
- H₂: two H STO-3G, RHF for singlet; R parameter; σ_g / σ_u* from HF MOs.

Native tests (`make test`) must cover:
- H limit: energy ~ −0.5 Ha (exact or HF/STO-3G documented ballpark).
- He HF/STO-3G E_HF in textbook ballpark (~ −2.81 Ha; allow ±0.05 or document exact target you match).
- Nodal: He 1s no node; Be 2s has radial node; C 2p has angular node — spot checks on ψ.
- H₂: at R≈1.4 a0, E_HF below 2×E(H); antibonding has node between nuclei.

Rebuild WASM (`./build.sh`) exporting HF evaluate/sample entry points needed by UI. Rebuild `make api`.

## UI (app.js / index.html / style)
- Method toggle or default HF: `HF (STO-3G)` vs legacy `Z_eff hydrogenic`.
- Element picker H…O; MO picker (occupied + a few virtuals) with ε_i labels.
- HUD: element, basis, method, E_HF, ε_i, honesty string.
- Version bump **0.4.0**. Cache-bust.
- H₂ mode: HF R scrub; bonding/antibonding from HF MOs; honesty “HF BO — not full CI”.

## API (`src/api.cpp`, docs/AI_API.md)
- Bump API **0.5.0-api**
- `/v0/modes` mentions HF default + honesty.
- `/v0/hf/info` or extend health: method, basis, policy (RHF/UHF).
- Atomic: `method=hf|zeff`, `basis=sto-3g`, `Z`/`element`, `mo=` index; return ε, E_HF, occupations.
- Cloud/slice/shell/psi work under HF with `mo=`.
- H₂ HF endpoints for energy(R), MO sample.
- UI drive (CR-009): `method`, `basis`, `Z`/`element`, `mo`, keep existing fields. Drive must switch element/MO under HF.

## CHANGE_REQUESTS.md
Mark CR-017 open→done (smoke) when verified; **ACCEPT pending Scientist EUT**.

## Verify (smoke — not Scientist EUT)
```
./build.sh && make test && make api
./ho-api --port 8787 &
curl -s localhost:8787/health   # 0.5.0-api
curl -s 'localhost:8787/v0/energy?method=hf&Z=2'   # He E_HF ballpark
curl -s 'localhost:8787/v0/ui/set?mode=atom&method=hf&Z=6&mo=3'
```
UI: element C, HF MO with honesty visible.

Summarize files + any known limitations (convergence failures, which virtuals).
