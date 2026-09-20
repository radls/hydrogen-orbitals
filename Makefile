# Hydrogen orbitals v0.2.0
# Requires: source /home/box/.local/emsdk/emsdk_env.sh
EMCC ?= emcc
CXX  ?= g++

EXPORTS = ["_malloc","_free","_hydro_energy","_hydro_energy_ev","_hydro_rmax","_hydro_last_absmax","_hydro_psi_re","_hydro_psi_im","_hydro_cloud","_hydro_shell","_hydro_slice","_h2_overlap","_h2_rmax","_h2_req","_h2_rfar","_h2_psi_re","_h2_psi2","_h2_cloud","_h2_shell","_h2_slice"]

EMFLAGS = -O3 -std=c++17 -ffast-math \
	-s WASM=1 \
	-s MODULARIZE=1 \
	-s EXPORT_NAME=HydrogenModule \
	-s ALLOW_MEMORY_GROWTH=1 \
	-s ENVIRONMENT=web \
	-s FILESYSTEM=0 \
	-s EXPORTED_FUNCTIONS='$(EXPORTS)' \
	-s EXPORTED_RUNTIME_METHODS='["ccall","cwrap","HEAPF32","wasmMemory"]'

.PHONY: all wasm test clean serve

all: wasm

wasm: hydrogen.js hydrogen.wasm

hydrogen.js hydrogen.wasm: src/hydrogen.cpp src/wavefunction.hpp
	$(EMCC) $(EMFLAGS) src/hydrogen.cpp -o hydrogen.js

test: src/test_native.cpp src/wavefunction.hpp
	$(CXX) -O2 -std=c++17 -o /tmp/hydro_test src/test_native.cpp
	/tmp/hydro_test

serve: wasm
	python3 -m http.server 8080

clean:
	rm -f hydrogen.js hydrogen.wasm /tmp/hydro_test
