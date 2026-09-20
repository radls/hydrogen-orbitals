# Hydrogen orbitals v0.5.0 (API reports 0.6.0-api)
# WASM: source /home/box/.local/emsdk/emsdk_env.sh
# Native API: user-space g++ (~/.local/bin/g++) — no emscripten.
EMCC ?= em++
ifneq ($(wildcard $(HOME)/.local/bin/g++),)
  CXX ?= $(HOME)/.local/bin/g++
else
  CXX ?= g++
endif

EXPORTS = ["_malloc","_free","_hydro_zeff","_hydro_energy","_hydro_energy_ev","_hydro_rmax","_hydro_expect_r","_hydro_last_absmax","_hydro_psi_re","_hydro_psi_im","_hydro_cloud","_hydro_shell","_hydro_slice","_h2_overlap","_h2_rmax","_h2_req","_h2_rfar","_h2_psi_re","_h2_psi2","_h2_cloud","_h2_shell","_h2_slice","_hf_atom_nmo","_hf_atom_nbf","_hf_atom_uhf","_hf_atom_converged","_hf_atom_homo","_hf_atom_kind","_hf_atom_na","_hf_atom_nb","_hf_atom_energy","_hf_atom_energy_sto3g","_hf_atom_s2","_hf_atom_eps","_hf_atom_occ","_hf_atom_psi","_hf_atom_rmax","_hf_atom_cloud","_hf_atom_shell","_hf_atom_slice","_hf_h2_energy","_hf_h2_eps","_hf_h2_psi","_hf_h2_rmax","_hf_h2_cloud","_hf_h2_shell","_hf_h2_slice","_hf_mol_n","_hf_mol_nmo","_hf_mol_nbf","_hf_mol_uhf","_hf_mol_converged","_hf_mol_homo","_hf_mol_kind","_hf_mol_na","_hf_mol_nb","_hf_mol_nelec","_hf_mol_charge","_hf_mol_mult","_hf_mol_natom","_hf_mol_nZ","_hf_mol_nx","_hf_mol_ny","_hf_mol_nz","_hf_mol_energy","_hf_mol_s2","_hf_mol_eps","_hf_mol_occ","_hf_mol_psi","_hf_mol_rmax","_hf_mol_cloud","_hf_mol_shell","_hf_mol_slice"]

EMFLAGS = -O3 -std=c++17 -ffast-math \
	-s WASM=1 \
	-s MODULARIZE=1 \
	-s EXPORT_NAME=HydrogenModule \
	-s ALLOW_MEMORY_GROWTH=1 \
	-s ENVIRONMENT=web \
	-s FILESYSTEM=0 \
	-s EXPORTED_FUNCTIONS='$(EXPORTS)' \
	-s EXPORTED_RUNTIME_METHODS='["ccall","cwrap","HEAPF32","wasmMemory"]'

.PHONY: all wasm test api clean serve

all: wasm

wasm: hydrogen.js hydrogen.wasm

hydrogen.js hydrogen.wasm: src/hydrogen.cpp src/wavefunction.hpp src/hf.hpp src/hf.cpp
	$(EMCC) $(EMFLAGS) src/hydrogen.cpp src/hf.cpp -o hydrogen.js

test: src/test_native.cpp src/wavefunction.hpp src/hf.hpp src/hf.cpp
	$(CXX) -O2 -std=c++17 -o /tmp/hydro_test src/test_native.cpp src/hf.cpp
	/tmp/hydro_test

# Native local JSON API (POSIX sockets; Mac + Linux). Does not need emscripten.
api: ho-api

ho-api: src/api.cpp src/hydrogen.cpp src/hf.cpp src/wavefunction.hpp src/hf.hpp
	$(CXX) -O2 -std=c++17 -Wall -Wextra -o ho-api src/api.cpp src/hydrogen.cpp src/hf.cpp

serve: wasm
	python3 -m http.server 8080

clean:
	rm -f hydrogen.js hydrogen.wasm /tmp/hydro_test ho-api
