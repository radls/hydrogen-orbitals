# CR-018 — Molecules H₂O, O₂, CO₂ under HF/STO-3G

> **Amend 2026-09-20 (Richard):** CO₃ dropped. Molecules are **H₂O, O₂, CO₂**
> only. See `docs/CR-018-DROP-CO3-SPEC.md`. App **0.5.1**, API **0.6.1-api**.

Implement in `/workspace/hydrogen-orbitals` on top of CR-017 HF engine (`src/hf.hpp` / `hf.cpp`). Land Mac + box. **No push.**

## Molecules (fixed geometries — document sources in code + AI_API.md)
| id | formula | charge | multiplicity / policy | notes |
|----|---------|--------|------------------------|-------|
| h2o | H₂O | 0 | RHF singlet | experimental/eq geometry (e.g. r(OH)≈0.957 Å, ∠≈104.5°) — cite |
| o2 | O₂ | 0 | **UHF** triplet (³Σ_g⁻ ground) | experimental r(O–O)≈1.208 Å — cite; report ⟨S²⟩ |
| co2 | CO₂ | 0 | RHF singlet | linear; r(C–O)≈1.162 Å — cite |

Richard dropped **CO₃** / carbonate. `molecule=co3` must 400.

Also keep existing **H₂** HF from CR-017.

## Physics / code
- Reuse CR-017 STO-3G + RHF/UHF SCF path; generalize atom/H₂ → multi-center molecules.
- Canonical HF MOs; evaluate ψ_i(r) for cloud/slice/shell like atoms.
- Report E_HF, ε_i, occupations, ⟨S²⟩ when UHF, charge, multiplicity.
- Honesty: `Hartree–Fock / STO-3G — not exact; no correlation; not full CI.`
- Native tests: SCF converges for H₂O, O₂, CO₂; O₂ ⟨S²⟩~2; H₂O HOMO/LUMO sane; nodal spot-check where cheap. No CO₃ tests.

## UI
- Mode or picker: **Atom | H₂ | Molecule** (or molecule list including H₂).
- Molecule picker: H₂O, O₂, CO₂ (no CO₃²⁻ button/label).
- MO picker with ε_i; HUD: formula, charge, E_HF, basis, honesty.
- Element picker only in atom mode.
- Version **0.5.1**. Cache-bust.

## API (bump **0.6.1-api**)
- `/v0/molecules` list ids/formulas/charge/multiplicity — **not** co3
- `mode=molecule&molecule=h2o|o2|co2` (+ `mo=`); `molecule=co3` → 400 JSON
- energy / cloud / slice / shell / psi under molecule
- UI drive includes `molecule`, `mo`, `method=hf`
- Document in `docs/AI_API.md`

## Out of scope
CR-005 free builder, DFT/CI, geometry optimization UI, CO₃.

## CHANGE_REQUESTS
Mark CR-018 done (smoke); ACCEPT pending Scientist EUT. Note amend: no CO₃. CR-017 already Scientist ACCEPT.

## Verify
```
make test && make api && ./build.sh
curl -s localhost:8787/health   # 0.6.1-api
curl -s 'localhost:8787/v0/molecules'   # only h2o, o2, co2
curl -s 'localhost:8787/v0/energy?mode=molecule&molecule=h2o'
curl -s 'localhost:8787/v0/energy?mode=molecule&molecule=o2'
curl -s 'localhost:8787/v0/energy?mode=molecule&molecule=co3'  # 400
```

Summarize files + geometry citations + known limitations.
