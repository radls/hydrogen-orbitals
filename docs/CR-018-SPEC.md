# CR-018 — Molecules H₂O, O₂, CO₂, CO₃²⁻ under HF/STO-3G

Implement in `/workspace/hydrogen-orbitals` on top of CR-017 HF engine (`src/hf.hpp` / `hf.cpp`). Land Mac + box. **No push.**

## Molecules (fixed geometries — document sources in code + AI_API.md)
| id | formula | charge | multiplicity / policy | notes |
|----|---------|--------|------------------------|-------|
| h2o | H₂O | 0 | RHF singlet | experimental/eq geometry (e.g. r(OH)≈0.957 Å, ∠≈104.5°) — cite |
| o2 | O₂ | 0 | **UHF** triplet (³Σ_g⁻ ground) | experimental r(O–O)≈1.208 Å — cite; report ⟨S²⟩ |
| co2 | CO₂ | 0 | RHF singlet | linear; r(C–O)≈1.162 Å — cite |
| co3 | **CO₃²⁻** | **−2** | RHF singlet | **carbonate anion** (not neutral CO₃). Document charge in UI/API honesty. Use a standard planar D3h-ish geometry (cite NIST/CCCBDB or textbook). |

Also keep existing **H₂** HF from CR-017.

## Physics / code
- Reuse CR-017 STO-3G + RHF/UHF SCF path; generalize atom/H₂ → multi-center molecules.
- Canonical HF MOs; evaluate ψ_i(r) for cloud/slice/shell like atoms.
- Report E_HF, ε_i, occupations, ⟨S²⟩ when UHF, charge, multiplicity.
- Honesty: `Hartree–Fock / STO-3G — not exact; no correlation; not full CI.` Plus charge note for CO₃²⁻.
- Native tests: SCF converges for all four; O₂ ⟨S²⟩~2; CO₃ charge −2 in energy formula (nuclear + electron count); H₂O HOMO/LUMO sane; nodal spot-check where cheap.

## UI
- Mode or picker: **Atom | H₂ | Molecule** (or molecule list including H₂).
- Molecule picker: H₂O, O₂, CO₂, CO₃²⁻ (label charge).
- MO picker with ε_i; HUD: formula, charge, E_HF, basis, honesty.
- Element picker only in atom mode.
- Version **0.5.0**. Cache-bust.

## API (bump **0.6.0-api**)
- `/v0/molecules` list ids/formulas/charge/multiplicity
- `mode=molecule&molecule=h2o|o2|co2|co3` (+ `mo=`)
- energy / cloud / slice / shell / psi under molecule
- UI drive includes `molecule`, `mo`, `method=hf`
- Document in `docs/AI_API.md`

## Out of scope
CR-005 free builder, DFT/CI, geometry optimization UI.

## CHANGE_REQUESTS
Mark CR-018 done (smoke); ACCEPT pending Scientist EUT. CR-017 already Scientist ACCEPT.

## Verify
```
make test && make api && ./build.sh
curl -s localhost:8787/health   # 0.6.0-api
curl -s 'localhost:8787/v0/molecules'
curl -s 'localhost:8787/v0/energy?mode=molecule&molecule=h2o'
curl -s 'localhost:8787/v0/energy?mode=molecule&molecule=o2'
curl -s 'localhost:8787/v0/ui/set?mode=molecule&molecule=co3&mo=0'
```

Summarize files + geometry citations + known limitations.
