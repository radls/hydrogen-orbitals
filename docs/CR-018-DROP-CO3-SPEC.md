# CR-018 amend — Drop CO₃ (Richard correction)

Implemented: app **0.5.1**, API **0.6.1-api**. Molecules are H₂O, O₂, CO₂ only.

In `/workspace/hydrogen-orbitals`, remove **all CO₃ / carbonate / co3** support. Keep **H₂O, O₂, CO₂** (+ existing H₂). Land Mac; **no push.**

## Must remove
- SCF geometry, SCF solve, caches for `co3` / CO₃²⁻ in `src/hf.cpp` / `hf.hpp`
- API: `/v0/molecules` must not list co3; reject `molecule=co3` with clear 400 JSON
- UI molecule picker: no CO₃²⁻ button/label
- Tests for CO3 in `src/test_native.cpp`
- Docs: AI_API.md, CHANGE_REQUESTS.md, README, CR-018-SPEC — note Richard dropped CO₃; molecules are H₂O, O₂, CO₂ only
- WASM rebuild + `make api` + `make test`

## Keep unchanged
- H₂O RHF, O₂ UHF triplet, CO₂ RHF, H₂ HF, atoms HF/Z_eff
- Honesty strings, UI drive for remaining molecules
- Version: bump app to **0.5.1** (patch) and API **0.6.1-api** (or keep 0.6.0 if you prefer — prefer patch bump)

## CHANGE_REQUESTS
Mark CR-018 done (smoke) after removal; ACCEPT pending Scientist EUT. Note amend: no CO₃.

## Verify
```
make test && make api && ./build.sh
curl -s localhost:8787/v0/molecules   # only h2o,o2,co2
curl -s 'localhost:8787/v0/energy?mode=molecule&molecule=co3'  # error
curl -s 'localhost:8787/v0/energy?mode=molecule&molecule=h2o'
```
Summarize files changed.
