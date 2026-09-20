/* Atomic orbitals v0.5.0 — HF/STO-3G atoms + H₂ + molecules. WASM front end. */
(() => {
  "use strict";

  const ELEMENTS = [
    { Z: 1, symbol: "H", name: "Hydrogen" },
    { Z: 2, symbol: "He", name: "Helium" },
    { Z: 3, symbol: "Li", name: "Lithium" },
    { Z: 4, symbol: "Be", name: "Beryllium" },
    { Z: 5, symbol: "B", name: "Boron" },
    { Z: 6, symbol: "C", name: "Carbon" },
    { Z: 7, symbol: "N", name: "Nitrogen" },
    { Z: 8, symbol: "O", name: "Oxygen" },
  ];

  const ORBITALS = [
    { id: "1s", n: 1, l: 0, m: 0, name: "1s", plane: 1 },
    { id: "2s", n: 2, l: 0, m: 0, name: "2s", plane: 1 },
    { id: "2pz", n: 2, l: 1, m: 0, name: "2p_z", plane: 1 },
    { id: "2px", n: 2, l: 1, m: 1, name: "2p_x", plane: 1 },
    { id: "2py", n: 2, l: 1, m: -1, name: "2p_y", plane: 2 },
    { id: "3s", n: 3, l: 0, m: 0, name: "3s", plane: 1 },
    { id: "3pz", n: 3, l: 1, m: 0, name: "3p_z", plane: 1 },
    { id: "3px", n: 3, l: 1, m: 1, name: "3p_x", plane: 1 },
    { id: "3py", n: 3, l: 1, m: -1, name: "3p_y", plane: 2 },
    { id: "3dz2", n: 3, l: 2, m: 0, name: "3d_z²", plane: 1 },
    { id: "3dxz", n: 3, l: 2, m: 1, name: "3d_xz", plane: 1 },
    { id: "3dyz", n: 3, l: 2, m: -1, name: "3d_yz", plane: 2 },
    { id: "3dx2y2", n: 3, l: 2, m: 2, name: "3d_x²−y²", plane: 0 },
    { id: "3dxy", n: 3, l: 2, m: -2, name: "3d_xy", plane: 0 },
  ];

  const L_NAME = ["s", "p", "d", "f"];
  const H2_R_FAR = 7.5;
  const H2_R_EQ = 1.4;
  const H2_DURATION_MS = 5500;
  const SHELL_GRID = 84;
  const ASSET_VER = "0.5.0";
  const API_ORIGIN = "http://127.0.0.1:8787";
  const API_POLL_MS = 250;
  const HONESTY = "hydrogenic Z_eff approx — not exact multi-e";
  const HONESTY_HF = "Hartree–Fock / STO-3G — not exact multi-e; no correlation.";
  const HONESTY_H2_HF = "HF BO — not full CI";
  const HONESTY_MOL = "Hartree–Fock / STO-3G — not exact; no correlation; not full CI.";
  const MOLECULES = [
    { id: "h2o", idx: 0, formula: "H₂O", charge: 0, multiplicity: 1, policy: "RHF" },
    { id: "o2", idx: 1, formula: "O₂", charge: 0, multiplicity: 3, policy: "UHF" },
    { id: "co2", idx: 2, formula: "CO₂", charge: 0, multiplicity: 1, policy: "RHF" },
    { id: "co3", idx: 3, formula: "CO₃²⁻", charge: -2, multiplicity: 1, policy: "RHF" },
  ];
  const MO_KIND = ["1s", "2s", "2p_x", "2p_y", "2p_z", "σ_g", "σ_u*"];
  // Same fixed Slater-type table as src/wavefunction.hpp (1s,2s,2p,3s,3p,3d).
  const ZEFF_TABLE = {
    1: [1.00, 1.00, 1.00, 1.00, 1.00, 1.00],
    2: [1.70, 1.00, 1.00, 1.00, 1.00, 1.00],
    3: [2.70, 1.30, 1.00, 1.00, 1.00, 1.00],
    4: [3.70, 1.95, 1.60, 1.00, 1.00, 1.00],
    5: [4.70, 2.60, 2.60, 1.00, 1.00, 1.00],
    6: [5.70, 3.25, 3.25, 1.00, 1.00, 1.00],
    7: [6.70, 3.90, 3.90, 1.00, 1.00, 1.00],
    8: [7.70, 4.55, 4.55, 1.00, 1.00, 1.00],
  };
  const TAGLINE_ATOM =
    'Hartree–Fock / STO-3G |ψ<sub>i</sub>|² (H–O) — not Bohr orbits; not exact multi-e; no correlation.';
  const TAGLINE_ATOM_H =
    'Exact one-electron H 1s (method=hf). Other elements: Hartree–Fock / STO-3G MOs.';
  const TAGLINE_ATOM_ZEFF =
    'Hydrogenic |ψ<sub>nlm</sub>|² with Slater-type Z_eff (H–O, n≤3) — not Bohr orbits; not exact multi-e.';
  const TAGLINE_H2_BOND =
    'H<sub>2</sub> σ bonding. Hartree–Fock / STO-3G under Born–Oppenheimer — HF BO, not full CI.';
  const TAGLINE_H2_ANTI =
    'H<sub>2</sub> σ* antibonding. Hartree–Fock / STO-3G under Born–Oppenheimer — HF BO, not full CI.';
  const TAGLINE_H2_BOND_LCAO =
    'Two H atoms forming H<sub>2</sub> (σ bonding). LCAO illustration of the MO probability density <span class="math">|ψ|²</span> — not full CI / exact H<sub>2</sub>.';
  const TAGLINE_H2_ANTI_LCAO =
    'Two H atoms forming H<sub>2</sub> (σ* antibonding). LCAO illustration of the MO probability density <span class="math">|ψ|²</span> — not full CI / exact H<sub>2</sub>.';
  const TAGLINE_MOL =
    'Hartree–Fock / STO-3G molecular orbitals — not exact; no correlation; not full CI.';
  const H2_FOOT_BOND =
    "Nuclei A, B on z at ±R/2. Play: R from ~7.5 a₀ → 1.40 a₀. Bonding = occupied HF MO. Density concentrates between the nuclei.";
  const H2_FOOT_ANTI =
    "Nuclei A, B on z at ±R/2. Play: R from ~7.5 a₀ → 1.40 a₀. Antibonding = virtual HF MO. Nodal midplane between the nuclei.";

  const state = {
    mode: "atom",
    method: "hf",
    basis: "sto-3g",
    Z: 1,
    n: 2,
    l: 1,
    m: 0,
    mo: 0,
    real: 1,
    square: 1,
    vis: "cloud",
    plane: 1,
    npoints: 22000,
    iso: 0.08,
    yaw: 0.55,
    pitch: 0.32,
    dist: 3.2,
    panX: 0,
    panY: 0,
    rmax: 8,
    named: "2pz",
    bonding: 1,
    molecule: "h2o",
    h2t: 0,
    playing: false,
    speed: 1,
    atomPlane: 1,
  };

  let mod = null;
  let renderer = null;
  let cloud = { xyz: new Float32Array(0), aux: new Float32Array(0), count: 0, complex: false, nuclei: null };
  let dirty = true;
  let sampling = false;
  let lastSampleAt = 0;
  let lastFrameAt = 0;

  function $(id) { return document.getElementById(id); }

  function heapF32(ptr, count) {
    const mem = mod.wasmMemory || (mod.HEAPF32 && mod.HEAPF32.buffer ? { buffer: mod.HEAPF32.buffer } : null);
    const buf = mem ? mem.buffer : mod.HEAPF32.buffer;
    return new Float32Array(buf, ptr, count);
  }

  function currentElement() {
    return ELEMENTS.find((e) => e.Z === state.Z) || ELEMENTS[0];
  }

  function zeffCol(n, l) {
    if (n === 1 && l === 0) return 0;
    if (n === 2 && l === 0) return 1;
    if (n === 2 && l === 1) return 2;
    if (n === 3 && l === 0) return 3;
    if (n === 3 && l === 1) return 4;
    if (n === 3 && l === 2) return 5;
    return -1;
  }

  function zeffValue() {
    if (mod && typeof mod._hydro_zeff === "function") {
      const z = mod._hydro_zeff(state.Z, state.n, state.l);
      if (Number.isFinite(z) && z > 0) return z;
    }
    const col = zeffCol(state.n, state.l);
    const row = ZEFF_TABLE[state.Z];
    if (row && col >= 0) return row[col];
    return 1;
  }

  function prettyOrbital() {
    const hit = ORBITALS.find(
      (o) => o.n === state.n && o.l === state.l && o.m === state.m && state.real,
    );
    if (hit && state.real) return hit.name;
    const ell = L_NAME[state.l] || String(state.l);
    if (state.real) return `${state.n}${ell} (m̃=${state.m})`;
    return `${state.n}${ell}, m=${state.m}`;
  }

  function hfKindName(kind) {
    return MO_KIND[kind] || `MO ${kind}`;
  }

  function currentMol() {
    return MOLECULES.find((m) => m.id === state.molecule) || MOLECULES[0];
  }

  function molIdx() {
    return currentMol().idx;
  }

  function molNmo() {
    if (!mod || typeof mod._hf_mol_nmo !== "function") return 1;
    return mod._hf_mol_nmo(molIdx()) | 0;
  }

  function molClampMo(mo) {
    const n = Math.max(1, molNmo());
    mo = mo | 0;
    if (mo < 0) return 0;
    if (mo >= n) return n - 1;
    return mo;
  }

  function molHomo() {
    if (!mod || typeof mod._hf_mol_homo !== "function") return 0;
    return mod._hf_mol_homo(molIdx()) | 0;
  }

  function molNuclei() {
    if (!mod || typeof mod._hf_mol_natom !== "function") return [];
    const n = mod._hf_mol_natom(molIdx()) | 0;
    const out = [];
    for (let i = 0; i < n; i++) {
      out.push([
        mod._hf_mol_nx(molIdx(), i),
        mod._hf_mol_ny(molIdx(), i),
        mod._hf_mol_nz(molIdx(), i),
        mod._hf_mol_nZ(molIdx(), i),
      ]);
    }
    return out;
  }

  function hfNmo() {
    if (!mod || typeof mod._hf_atom_nmo !== "function") return 1;
    return mod._hf_atom_nmo(state.Z) | 0;
  }

  function hfClampMo(mo) {
    const n = Math.max(1, hfNmo());
    mo = mo | 0;
    if (mo < 0) return 0;
    if (mo >= n) return n - 1;
    return mo;
  }

  function hfHomo() {
    if (!mod || typeof mod._hf_atom_homo !== "function") return 0;
    return mod._hf_atom_homo(state.Z) | 0;
  }

  function prettyName() {
    if (state.mode === "molecule") {
      const mol = currentMol();
      const kind = (mod && typeof mod._hf_mol_kind === "function")
        ? hfKindName(mod._hf_mol_kind(mol.idx, state.mo))
        : "MO";
      const ch = mol.charge === 0 ? "" : (mol.charge < 0 ? ` (${mol.charge})` : ` (+${mol.charge})`);
      return `${mol.formula}${ch}  ${kind}  (MO ${state.mo})`;
    }
    if (state.mode === "h2") {
      if (state.method === "hf") {
        return state.bonding ? "H₂ σ_g (HF/STO-3G)" : "H₂ σ_u* (HF/STO-3G)";
      }
      return state.bonding ? "H₂ σ_g (LCAO)" : "H₂ σ_u* (LCAO)";
    }
    if (state.method === "hf") {
      const kind = (mod && typeof mod._hf_atom_kind === "function")
        ? mod._hf_atom_kind(state.Z, state.mo)
        : 0;
      return `${currentElement().symbol} ${hfKindName(kind)}  (MO ${state.mo})`;
    }
    return `${currentElement().symbol} ${prettyOrbital()}`;
  }

  function setStatus(msg) {
    const el = $("status");
    if (el) el.textContent = msg;
  }

  function fillSelect(sel, from, to) {
    sel.innerHTML = "";
    for (let i = from; i <= to; i++) {
      const o = document.createElement("option");
      o.value = String(i);
      o.textContent = String(i);
      sel.appendChild(o);
    }
  }

  function syncNlmSelects() {
    const sn = $("sel-n");
    const sl = $("sel-l");
    const sm = $("sel-m");
    fillSelect(sn, 1, 3);
    sn.value = String(state.n);
    fillSelect(sl, 0, state.n - 1);
    if (state.l >= state.n) state.l = state.n - 1;
    sl.value = String(state.l);
    fillSelect(sm, -state.l, state.l);
    if (state.m < -state.l) state.m = -state.l;
    if (state.m > state.l) state.m = state.l;
    sm.value = String(state.m);
  }

  function setElement(Z, opts) {
    const el = ELEMENTS.find((e) => e.Z === (Z | 0));
    if (!el) return;
    const resetCam = !opts || opts.resetCam !== false;
    if (state.mode === "h2") {
      state.Z = 1;
      markElement();
      return;
    }
    state.Z = el.Z;
    if (state.method === "hf") state.mo = hfHomo();
    markElement();
    renderMoGrid();
    syncModeCopy();
    if (resetCam) resetCamera();
    dirty = true;
  }

  function setMethod(method, opts) {
    if (method !== "hf" && method !== "zeff") return;
    if (state.mode === "molecule") method = "hf";
    const resetCam = !opts || opts.resetCam !== false;
    state.method = method;
    if (method === "hf") {
      state.mo = hfClampMo(state.mo);
      if (mod) state.mo = hfHomo();
    }
    document.querySelectorAll("#method-seg button").forEach((b) => {
      b.classList.toggle("on", b.dataset.method === method);
    });
    const hfWrap = $("hf-orbital-wrap");
    const zeffWrap = $("zeff-orbital-wrap");
    if (hfWrap) hfWrap.hidden = method !== "hf";
    if (zeffWrap) zeffWrap.hidden = method !== "zeff";
    renderMoGrid();
    syncModeCopy();
    if (resetCam) resetCamera();
    dirty = true;
  }

  function markElement() {
    document.querySelectorAll("#element-grid button").forEach((b) => {
      b.classList.toggle("on", Number(b.dataset.z) === state.Z);
    });
  }

  function renderElementGrid() {
    const root = $("element-grid");
    if (!root) return;
    root.innerHTML = "";
    for (const e of ELEMENTS) {
      const b = document.createElement("button");
      b.type = "button";
      b.dataset.z = String(e.Z);
      b.innerHTML = `${e.symbol}<small>Z=${e.Z}</small>`;
      b.title = `${e.name} (Z=${e.Z})`;
      if (e.Z === state.Z) b.classList.add("on");
      b.addEventListener("click", () => setElement(e.Z));
      root.appendChild(b);
    }
  }

  function renderMoGrid() {
    const root = $("mo-grid");
    if (!root) return;
    root.innerHTML = "";
    if (!mod || typeof mod._hf_atom_nmo !== "function") {
      const b = document.createElement("button");
      b.type = "button";
      b.textContent = "1s";
      b.classList.add("on");
      root.appendChild(b);
      return;
    }
    const nmo = hfNmo();
    state.mo = hfClampMo(state.mo);
    for (let i = 0; i < nmo; i++) {
      const kind = mod._hf_atom_kind(state.Z, i);
      const eps = mod._hf_atom_eps(state.Z, i);
      const occ = mod._hf_atom_occ(state.Z, i);
      const b = document.createElement("button");
      b.type = "button";
      b.dataset.mo = String(i);
      const occTag = occ > 0.5 ? "occ" : "virt";
      b.innerHTML = `${hfKindName(kind)}<small>ε=${eps.toFixed(2)} ${occTag}</small>`;
      b.title = `MO ${i}  ${hfKindName(kind)}  ε=${eps.toFixed(4)} Ha  ${occTag}`;
      if (i === state.mo) b.classList.add("on");
      b.addEventListener("click", () => {
        state.mo = i;
        document.querySelectorAll("#mo-grid button").forEach((x) => {
          x.classList.toggle("on", Number(x.dataset.mo) === state.mo);
        });
        resetCamera();
        dirty = true;
      });
      root.appendChild(b);
    }
  }

  function renderOrbitalGrid() {
    const root = $("orbital-grid");
    root.innerHTML = "";
    for (const o of ORBITALS) {
      const b = document.createElement("button");
      b.type = "button";
      b.textContent = o.name.replace("_", "");
      b.dataset.id = o.id;
      if (o.id === state.named && state.real) b.classList.add("on");
      b.addEventListener("click", () => {
        state.n = o.n;
        state.l = o.l;
        state.m = o.m;
        state.real = 1;
        state.named = o.id;
        state.plane = o.plane;
        $("real-mode").checked = true;
        document.querySelectorAll("#plane-seg button").forEach((btn) => {
          btn.classList.toggle("on", Number(btn.dataset.plane) === state.plane);
        });
        syncNlmSelects();
        markNamed();
        resetCamera();
        dirty = true;
      });
      root.appendChild(b);
    }
  }

  function markNamed() {
    const hit = ORBITALS.find(
      (o) => o.n === state.n && o.l === state.l && o.m === state.m && state.real,
    );
    state.named = hit ? hit.id : "";
    document.querySelectorAll("#orbital-grid button").forEach((b) => {
      b.classList.toggle("on", b.dataset.id === state.named);
    });
  }

  function energyCopy(n, zeff) {
    const z = zeff;
    const Eh = -(z * z) / (2 * n * n);
    const eV = Eh * 27.211386245988;
    const html = state.Z === 1
      ? `E<sub>n</sub> = −½ n<sup>−2</sup> = ${Eh.toFixed(4)} Ha ≈ ${eV.toFixed(2)} eV`
      : `E = −Z<sub>eff</sub>²/(2n²) = ${Eh.toFixed(4)} Ha ≈ ${eV.toFixed(2)} eV`;
    return { hartree: Eh, eV, html };
  }

  function h2R() {
    const t = Math.max(0, Math.min(1, state.h2t));
    const s = t * t * (3 - 2 * t);
    return H2_R_FAR + (H2_R_EQ - H2_R_FAR) * s;
  }

  function h2ViewRmax() {
    const a1s = mod ? mod._hydro_rmax(1, 0, 1) : 6.8;
    return 0.5 * H2_R_FAR + a1s;
  }

  function h2Overlap(R) {
    return mod ? mod._h2_overlap(R) : Math.exp(-R) * (1 + R + R * R / 3);
  }

  function syncH2Readout() {
    const R = h2R();
    const el = $("h2-r-val");
    if (el) el.textContent = `${R.toFixed(2)} a₀`;
    const slider = $("h2-t");
    if (slider && document.activeElement !== slider) {
      slider.value = String(Math.round(state.h2t * 1000));
    }
    const play = $("h2-play");
    if (play) {
      play.textContent = state.playing ? "Pause" : (state.h2t >= 1 ? "Replay" : "Play");
      play.classList.toggle("on", state.playing);
    }
  }

  function setMode(mode, opts) {
    if (mode !== "atom" && mode !== "h2" && mode !== "molecule") return;
    const resetCam = !opts || opts.resetCam !== false;
    if (mode === state.mode) return;
    if (mode === "h2") {
      state.atomPlane = state.plane;
      state.plane = 1;
      state.playing = false;
      if (state.h2t > 0.999) state.h2t = 0;
      // H₂ stays H-only (Z=1 LCAO); picker lives in atom-panel (hidden).
    } else {
      state.playing = false;
      if (mode !== "molecule") state.plane = state.atomPlane;
    }
    state.mode = mode;
    if (mode === "molecule") {
      state.method = "hf";
      if (mod) state.mo = molHomo();
    }
    $("atom-panel").hidden = mode !== "atom";
    $("h2-panel").hidden = mode !== "h2";
    const molPanel = $("mol-panel");
    if (molPanel) molPanel.hidden = mode !== "molecule";
    $("science-atom").hidden = mode !== "atom";
    $("science-h2").hidden = mode !== "h2";
    const sciMol = $("science-mol");
    if (sciMol) sciMol.hidden = mode !== "molecule";
    renderMolGrid();
    renderMolMoGrid();
    syncModeCopy();
    document.querySelectorAll("#mode-seg button").forEach((b) => {
      b.classList.toggle("on", b.dataset.mode === mode);
    });
    document.querySelectorAll("#plane-seg button").forEach((btn) => {
      btn.classList.toggle("on", Number(btn.dataset.plane) === state.plane);
    });
    syncH2Readout();
    if (resetCam) resetCamera();
    dirty = true;
  }

  function setMolecule(id, opts) {
    const mol = MOLECULES.find((m) => m.id === id);
    if (!mol) return;
    const resetCam = !opts || opts.resetCam !== false;
    state.molecule = mol.id;
    state.method = "hf";
    if (mod) state.mo = molHomo();
    renderMolGrid();
    renderMolMoGrid();
    syncModeCopy();
    if (resetCam) resetCamera();
    dirty = true;
  }

  function renderMolGrid() {
    const root = $("mol-grid");
    if (!root) return;
    root.innerHTML = "";
    for (const m of MOLECULES) {
      const b = document.createElement("button");
      b.type = "button";
      b.dataset.mol = m.id;
      const ch = m.charge === 0 ? "neutral" : `charge ${m.charge}`;
      b.innerHTML = `${m.formula}<small>${ch} · ${m.policy}</small>`;
      b.title = `${m.formula}  ${ch}  ${m.policy}  ${m.multiplicity === 1 ? "singlet" : "triplet"}`;
      if (m.id === state.molecule) b.classList.add("on");
      b.addEventListener("click", () => setMolecule(m.id));
      root.appendChild(b);
    }
  }

  function renderMolMoGrid() {
    const root = $("mol-mo-grid");
    if (!root) return;
    root.innerHTML = "";
    if (!mod || typeof mod._hf_mol_nmo !== "function") {
      const b = document.createElement("button");
      b.type = "button";
      b.textContent = "MO";
      b.classList.add("on");
      root.appendChild(b);
      return;
    }
    const nmo = molNmo();
    state.mo = molClampMo(state.mo);
    for (let i = 0; i < nmo; i++) {
      const kind = hfKindName(mod._hf_mol_kind(molIdx(), i));
      const eps = mod._hf_mol_eps(molIdx(), i);
      const occ = mod._hf_mol_occ(molIdx(), i);
      const b = document.createElement("button");
      b.type = "button";
      b.dataset.mo = String(i);
      const occTag = occ > 0.5 ? "occ" : "virt";
      b.innerHTML = `${i} ${kind}<small>ε=${eps.toFixed(2)} ${occTag}</small>`;
      b.title = `MO ${i}  ${kind}  ε=${eps.toFixed(4)} Ha  ${occTag}`;
      if (i === state.mo) b.classList.add("on");
      b.addEventListener("click", () => {
        state.mo = i;
        document.querySelectorAll("#mol-mo-grid button").forEach((x) => {
          x.classList.toggle("on", Number(x.dataset.mo) === state.mo);
        });
        resetCamera();
        dirty = true;
      });
      root.appendChild(b);
    }
  }

  function resetCamera() {
    // Slightly lower pitch + longer dist so lobes / H₂ nuclei keep margin after Reset.
    state.yaw = 0.55;
    state.pitch = 0.32;
    state.dist = 3.2;
    state.panX = 0;
    state.panY = 0;
  }

  function syncModeCopy() {
    const h2 = state.mode === "h2";
    const mol = state.mode === "molecule";
    const bonding = !!state.bonding;
    const hf = state.method === "hf";
    $("tagline").innerHTML = mol
      ? TAGLINE_MOL
      : h2
      ? (hf
        ? (bonding ? TAGLINE_H2_BOND : TAGLINE_H2_ANTI)
        : (bonding ? TAGLINE_H2_BOND_LCAO : TAGLINE_H2_ANTI_LCAO))
      : (hf
        ? (state.Z === 1 ? TAGLINE_ATOM_H : TAGLINE_ATOM)
        : (state.Z === 1 ? TAGLINE_ATOM_H : TAGLINE_ATOM_ZEFF));
    $("foot-note").textContent = mol
      ? `Sampled from the HF/STO-3G MO density |ψ|² (or |ψ|). ${HONESTY_MOL} Gold markers: nuclei.`
      : h2
      ? (hf
        ? `Sampled from the HF/STO-3G MO density |ψ|² (or |ψ|). ${HONESTY_H2_HF}. Colour is the sign of ψ. Gold markers: nuclei A, B. H only.`
        : "Sampled from the LCAO MO density |ψ|² (or |ψ|). Colour is the sign of ψ_MO. Gold markers: nuclei A, B. H only (Z=1).")
      : (hf
        ? (state.Z === 1
          ? "Exact hydrogenic 1s (one-electron). Colour is the sign of ψ."
          : `Sampled from the HF/STO-3G α MO of ${currentElement().symbol}. ${HONESTY_HF}`)
        : (state.Z === 1
          ? "Sampled from the exact hydrogenic |ψ|² (or |ψ|). Colour on real orbitals is the sign of ψ; point placement is the probability density."
          : `Sampled from hydrogenic |ψ|² with Slater-type Z_eff for ${currentElement().symbol}. ${HONESTY}. Colour is the sign of ψ.`));
    const honesty = $("element-honesty");
    if (honesty) {
      if (hf) {
        const pol = (state.Z === 1)
          ? "exact hydrogenic (one-electron)"
          : ((state.Z === 2 || state.Z === 4) ? "RHF" : "UHF (α MOs)");
        honesty.innerHTML = `<strong>${HONESTY_HF}</strong> ${currentElement().name} (Z=${state.Z}): ${pol}. Basis STO-3G. 3-21G is future.`;
      } else {
        honesty.innerHTML = state.Z === 1
          ? `<strong>exact one-electron H</strong> (Z_eff = 1). Other elements use Slater-type Z_eff — ${HONESTY}.`
          : `<strong>${HONESTY}.</strong> ${currentElement().name} (Z=${state.Z}) shown as a hydrogenic orbital with Slater-type screening, not an exact multi-electron eigenfunction.`;
      }
    }
    const kind = $("h2-kind");
    if (kind) kind.textContent = bonding ? "σ bonding" : "σ* antibonding";
    const h2foot = $("h2-foot");
    if (h2foot) h2foot.textContent = bonding ? H2_FOOT_BOND : H2_FOOT_ANTI;
    const h2disc = $("h2-disclaimer");
    if (h2disc) {
      h2disc.innerHTML = hf
        ? `<strong>${HONESTY_H2_HF}.</strong> Hartree–Fock / STO-3G under Born–Oppenheimer (<span id="h2-kind">${bonding ? "σ bonding" : "σ* antibonding"}</span>). Bonding / antibonding are the occupied / virtual HF MOs, <em>not</em> exact H₂. Element picker H-only.`
        : `<strong>LCAO illustration</strong> of two H atoms forming H₂ (<span id="h2-kind">${bonding ? "σ bonding" : "σ* antibonding"}</span>) — the probability density |ψ<sub>MO</sub>|² of a one-electron molecular orbital, <em>not</em> full CI / exact H₂.`;
    }
    const hfWrap = $("hf-orbital-wrap");
    const zeffWrap = $("zeff-orbital-wrap");
    if (hfWrap) hfWrap.hidden = !hf;
    if (zeffWrap) zeffWrap.hidden = hf;
    document.querySelectorAll("#method-seg button").forEach((b) => {
      b.classList.toggle("on", b.dataset.method === state.method);
      if (b.dataset.method === "zeff") b.disabled = mol;
    });
    const molHonesty = $("mol-honesty");
    if (molHonesty) {
      const cm = currentMol();
      const extra = cm.id === "co3"
        ? " CO₃²⁻ is the carbonate anion (charge −2), not neutral CO₃."
        : "";
      molHonesty.innerHTML =
        `<strong>${HONESTY_MOL}</strong> ${cm.formula}: ${cm.policy}` +
        `${cm.multiplicity === 3 ? " triplet" : " singlet"}. Basis STO-3G. Fixed geometry.${extra}`;
    }
  }

  function syncVisControls() {
    const isShell = state.vis === "shell";
    const np = $("npoints-wrap");
    const iso = $("iso-wrap");
    if (np) {
      np.hidden = isShell;
      const input = $("npoints");
      if (input) input.disabled = isShell;
    }
    if (iso) {
      iso.hidden = !isShell;
      const input = $("iso");
      if (input) input.disabled = !isShell;
    }
  }

  function syncLegend() {
    const el = $("hud-legend");
    if (!el) return;
    const showSign = state.mode === "h2" || state.mode === "molecule" || !!state.real;
    el.hidden = !showSign;
  }

  function updateFacts() {
    syncLegend();
    const approx = $("hud-approx");
    if (state.mode === "molecule" && mod && typeof mod._hf_mol_energy === "function") {
      const mol = currentMol();
      state.mo = molClampMo(state.mo);
      const E = mod._hf_mol_energy(mol.idx);
      const eps = mod._hf_mol_eps(mol.idx, state.mo);
      const s2 = mod._hf_mol_s2(mol.idx);
      const uhf = mod._hf_mol_uhf(mol.idx);
      const occ = mod._hf_mol_occ(mol.idx, state.mo);
      const rmax = mod._hf_mol_rmax(mol.idx, state.mo);
      const kind = hfKindName(mod._hf_mol_kind(mol.idx, state.mo));
      const charge = mod._hf_mol_charge(mol.idx);
      const mult = mod._hf_mol_mult(mol.idx);
      const ne = mod._hf_mol_nelec(mol.idx);
      state.rmax = rmax;
      const chs = charge === 0 ? "0" : String(charge);
      $("hud-name").textContent = prettyName();
      $("hud-en").innerHTML =
        `${mol.formula}  charge ${chs} · E<sub>HF</sub> = ${E.toFixed(4)} Ha · ε<sub>i</sub> = ${eps.toFixed(3)} Ha`;
      if (approx) {
        approx.textContent = `${mol.formula}  ${mol.policy} / STO-3G  ·  ${HONESTY_MOL}`;
      }
      $("facts").innerHTML = `
        <dt>formula</dt><dd>${mol.formula}</dd>
        <dt>charge</dt><dd>${chs}${mol.id === "co3" ? " (carbonate anion, not neutral CO₃)" : ""}</dd>
        <dt>multiplicity</dt><dd>${mult} (${uhf ? "UHF" : "RHF"})</dd>
        <dt>n<sub>e</sub></dt><dd>${ne}</dd>
        <dt>method</dt><dd>${mol.policy} / STO-3G</dd>
        <dt>basis</dt><dd>STO-3G</dd>
        <dt>theory</dt><dd>${HONESTY_MOL}</dd>
        <dt>MO</dt><dd>${kind} (index ${state.mo}, ${occ > 0.5 ? "occupied" : "virtual"})</dd>
        <dt>shown</dt><dd>${state.square ? "probability density |ψ|²" : "magnitude |ψ|"}</dd>
        <dt>E<sub>HF</sub></dt><dd>${E.toFixed(6)} Ha</dd>
        <dt>ε<sub>i</sub></dt><dd>${eps.toFixed(6)} Ha</dd>
        <dt>⟨S²⟩</dt><dd>${s2.toFixed(4)}</dd>
        <dt>box</dt><dd>±${rmax.toFixed(1)} a₀</dd>
      `;
      const lead = $("science-mol-lead");
      if (lead) {
        lead.innerHTML = `<strong>${mol.formula}</strong> charge ${chs}, ${mol.policy}` +
          `${mult === 3 ? " triplet" : " singlet"} / STO-3G. Canonical MO ` +
          `<span class="math">ψ<sub>i</sub> = Σ_μ C<sub>μi</sub> χ_μ</span>. ${HONESTY_MOL}` +
          (mol.id === "co3" ? " Carbonate anion CO₃²⁻ — not neutral CO₃." : "");
      }
      const en = $("science-mol-energy");
      if (en) {
        en.innerHTML = `E<sub>HF</sub> = ${E.toFixed(4)} Ha, ε<sub>i</sub> = ${eps.toFixed(4)} Ha` +
          (uhf ? `, ⟨S²⟩ = ${s2.toFixed(3)}` : "") +
          ` — ${HONESTY_MOL}`;
      }
      return;
    }
    if (state.mode === "h2") {
      const R = h2R();
      const hf = state.method === "hf";
      const rmax = h2ViewRmax();
      state.rmax = rmax;
      const mo = state.bonding ? "σ_g bonding" : "σ_u* antibonding";
      $("hud-name").textContent = prettyName();
      if (hf && mod && typeof mod._hf_h2_energy === "function") {
        const E = mod._hf_h2_energy(R);
        const eps = mod._hf_h2_eps(R, state.bonding ? 0 : 1);
        $("hud-en").innerHTML =
          `R = ${R.toFixed(2)} a₀ · E<sub>HF</sub> = ${E.toFixed(4)} Ha · ε = ${eps.toFixed(3)} Ha`;
        if (approx) approx.textContent = `${HONESTY_H2_HF} · STO-3G RHF`;
        $("facts").innerHTML = `
          <dt>picture</dt><dd>HF / STO-3G (BO — not full CI)</dd>
          <dt>element</dt><dd>H only (Z=1)</dd>
          <dt>basis</dt><dd>STO-3G</dd>
          <dt>MO</dt><dd>${mo}</dd>
          <dt>shown</dt><dd>${state.square ? "probability density |ψ|²" : "magnitude |ψ|"}</dd>
          <dt>R</dt><dd>${R.toFixed(3)} a₀</dd>
          <dt>E<sub>HF</sub></dt><dd>${E.toFixed(6)} Ha</dd>
          <dt>ε<sub>i</sub></dt><dd>${eps.toFixed(6)} Ha</dd>
          <dt>nucleus A</dt><dd>(0, 0, ${(-0.5 * R).toFixed(3)}) a₀</dd>
          <dt>nucleus B</dt><dd>(0, 0, ${(0.5 * R).toFixed(3)}) a₀</dd>
          <dt>R<sub>eq</sub></dt><dd>${H2_R_EQ.toFixed(2)} a₀</dd>
          <dt>box</dt><dd>±${rmax.toFixed(1)} a₀</dd>
        `;
      } else {
        const S = h2Overlap(R);
        const nrm = state.bonding ? `1/√(2(1+S))` : `1/√(2(1−S))`;
        $("hud-en").innerHTML =
          `R = ${R.toFixed(2)} a₀ · S = ${S.toFixed(3)} · |ψ<sub>MO</sub>|²`;
        if (approx) {
          approx.textContent = "H₂ LCAO from H 1s (Z=1) — not full CI / not exact H₂";
        }
        $("facts").innerHTML = `
          <dt>picture</dt><dd>LCAO-MO (not full CI)</dd>
          <dt>element</dt><dd>H only (Z=1)</dd>
          <dt>MO</dt><dd>${mo}</dd>
          <dt>shown</dt><dd>${state.square ? "probability density |ψ|²" : "magnitude |ψ|"}</dd>
          <dt>R</dt><dd>${R.toFixed(3)} a₀</dd>
          <dt>S overlap</dt><dd>${S.toFixed(4)}</dd>
          <dt>norm</dt><dd>${nrm}</dd>
          <dt>nucleus A</dt><dd>(0, 0, ${(-0.5 * R).toFixed(3)}) a₀</dd>
          <dt>nucleus B</dt><dd>(0, 0, ${(0.5 * R).toFixed(3)}) a₀</dd>
          <dt>R<sub>eq</sub></dt><dd>${H2_R_EQ.toFixed(2)} a₀</dd>
          <dt>box</dt><dd>±${rmax.toFixed(1)} a₀</dd>
        `;
      }
      return;
    }
    if (state.method === "hf" && mod && typeof mod._hf_atom_energy === "function") {
      const el = currentElement();
      state.mo = hfClampMo(state.mo);
      const E = mod._hf_atom_energy(state.Z);
      const eps = mod._hf_atom_eps(state.Z, state.mo);
      const s2 = mod._hf_atom_s2(state.Z);
      const uhf = mod._hf_atom_uhf(state.Z);
      const kind = hfKindName(mod._hf_atom_kind(state.Z, state.mo));
      const occ = mod._hf_atom_occ(state.Z, state.mo);
      const rmax = mod._hf_atom_rmax(state.Z, state.mo);
      state.rmax = rmax;
      const pol = state.Z === 1 ? "exact 1s" : (uhf ? "UHF" : "RHF");
      $("hud-name").textContent = prettyName();
      $("hud-en").innerHTML =
        `E<sub>HF</sub> = ${E.toFixed(4)} Ha · ε<sub>i</sub> = ${eps.toFixed(3)} Ha`;
      if (approx) approx.textContent = `${el.symbol}  ${pol} / STO-3G  ·  ${HONESTY_HF}`;
      $("facts").innerHTML = `
        <dt>element</dt><dd>${el.name} (${el.symbol})</dd>
        <dt>Z</dt><dd>${el.Z}</dd>
        <dt>method</dt><dd>${pol}</dd>
        <dt>basis</dt><dd>STO-3G</dd>
        <dt>theory</dt><dd>${HONESTY_HF}</dd>
        <dt>MO</dt><dd>${kind} (index ${state.mo}, ${occ > 0.5 ? "occupied" : "virtual"})</dd>
        <dt>shown</dt><dd>${state.square ? "probability density |ψ|²" : "magnitude |ψ|"}</dd>
        <dt>E<sub>HF</sub></dt><dd>${E.toFixed(6)} Ha</dd>
        <dt>ε<sub>i</sub></dt><dd>${eps.toFixed(6)} Ha</dd>
        <dt>⟨S²⟩</dt><dd>${s2.toFixed(4)}</dd>
        <dt>box</dt><dd>±${rmax.toFixed(1)} a₀</dd>
      `;
      const lead = $("science-atom-lead");
      if (lead) {
        lead.innerHTML = state.Z === 1
          ? `One-electron hydrogen: exact 1s Coulomb eigenfunction (HF would match in a complete basis). STO-3G HF E ≈ −0.4666 Ha vs exact −0.5.`
          : `<strong>${el.name}</strong> (Z=${el.Z}) ${pol} / STO-3G. Canonical MO <span class="math">ψ<sub>i</sub> = Σ_μ C<sub>μi</sub> χ_μ</span>. ${HONESTY_HF}`;
      }
      const en = $("science-atom-energy");
      if (en) {
        en.innerHTML = `E<sub>HF</sub> = ${E.toFixed(4)} Ha, ε<sub>i</sub> = ${eps.toFixed(4)} Ha, ⟨S²⟩ = ${s2.toFixed(3)} — ${HONESTY_HF}`;
      }
      return;
    }
    const el = currentElement();
    const zeff = zeffValue();
    const E = energyCopy(state.n, zeff);
    $("hud-name").textContent = prettyName();
    $("hud-en").innerHTML = E.html;
    if (approx) {
      approx.textContent = `${el.symbol}  Z=${el.Z}  Z_eff=${zeff.toFixed(2)}  ·  ${HONESTY}`;
    }
    const rmax = mod ? mod._hydro_rmax(state.n, state.l, state.Z) : state.rmax;
    state.rmax = rmax;
    const expectR = (3 * state.n * state.n - state.l * (state.l + 1)) / (2 * zeff);
    $("facts").innerHTML = `
      <dt>element</dt><dd>${el.name} (${el.symbol})</dd>
      <dt>Z</dt><dd>${el.Z}</dd>
      <dt>Z_eff</dt><dd>${zeff.toFixed(2)}</dd>
      <dt>theory</dt><dd>${HONESTY}</dd>
      <dt>n, ℓ, m</dt><dd>${state.n}, ${state.l}, ${state.m}</dd>
      <dt>orbital</dt><dd>${prettyName()}</dd>
      <dt>angular</dt><dd>${state.real ? "real Y (chemistry)" : "complex Y_ℓm"}</dd>
      <dt>shown</dt><dd>${state.square ? "probability density |ψ|²" : "magnitude |ψ|"}</dd>
      <dt>E</dt><dd>${E.hartree.toFixed(6)} Ha</dd>
      <dt>E</dt><dd>${E.eV.toFixed(3)} eV</dd>
      <dt>⟨r⟩</dt><dd>${expectR.toFixed(2)} a₀</dd>
      <dt>box</dt><dd>±${rmax.toFixed(1)} a₀</dd>
    `;
    const lead = $("science-atom-lead");
    if (lead) {
      lead.innerHTML = state.Z === 1
        ? `Stationary states of the <strong>hydrogen</strong> atom (one electron, Coulomb potential) in atomic units. The wavefunction is <span class="math">ψ<sub>nlm</sub> = R<sub>nℓ</sub>(r) Y<sub>ℓm</sub>(θ,φ)</span> with associated Laguerre radial functions and spherical harmonics.`
        : `<strong>${el.name}</strong> (Z=${el.Z}) shown as a <em>hydrogenic</em> orbital with Slater-type Z_eff = ${zeff.toFixed(2)} for this (n,ℓ). <span class="math">ψ<sub>nlm</sub> = R<sub>nℓ</sub>(r; Z_eff) Y<sub>ℓm</sub>(θ,φ)</span>, ρ = 2 Z_eff r / n. This is <strong>not</strong> an exact multi-electron eigenfunction.`;
    }
    const en = $("science-atom-energy");
    if (en) {
      en.innerHTML = state.Z === 1
        ? `Energy depends only on n: <span class="math">E<sub>n</sub> = −½ n<sup>−2</sup></span> Hartree <span class="math">= −13.6&nbsp;eV / n²</span>.`
        : `Hydrogenic energy <span class="math">E = −Z_eff² / (2 n²)</span> = ${E.hartree.toFixed(4)} Ha ≈ ${E.eV.toFixed(2)} eV, with Z_eff = ${zeff.toFixed(2)} — ${HONESTY}.`;
    }
  }

  function sampleCloud() {
    if (!mod) return;
    sampling = true;
    setStatus("Sampling |ψ|²…");
    const want = state.npoints | 0;
    const npoints = (state.mode === "h2" && state.playing)
      ? Math.min(want, 36000)
      : want;
    const xyzPtr = mod._malloc(npoints * 3 * 4);
    const auxPtr = mod._malloc(npoints * 4);
    let count = 0;
    let nuclei = null;
    try {
      if (state.mode === "molecule" && typeof mod._hf_mol_cloud === "function") {
        state.mo = molClampMo(state.mo);
        nuclei = molNuclei();
        if (state.vis === "shell") {
          count = mod._hf_mol_shell(
            molIdx(), state.mo, state.square,
            SHELL_GRID, state.iso, npoints, xyzPtr, auxPtr,
          );
        } else {
          count = mod._hf_mol_cloud(
            molIdx(), state.mo, state.square,
            npoints, (Math.random() * 1e9) | 0, xyzPtr, auxPtr,
          );
        }
      } else if (state.mode === "h2") {
        const R = h2R();
        nuclei = [[0, 0, -0.5 * R], [0, 0, 0.5 * R]];
        const mo = state.bonding ? 0 : 1;
        if (state.method === "hf" && typeof mod._hf_h2_cloud === "function") {
          if (state.vis === "shell") {
            count = mod._hf_h2_shell(
              R, mo, state.square,
              SHELL_GRID, state.iso, npoints, xyzPtr, auxPtr,
            );
          } else {
            count = mod._hf_h2_cloud(
              R, mo, state.square,
              npoints, (Math.random() * 1e9) | 0, xyzPtr, auxPtr,
            );
          }
        } else if (state.vis === "shell") {
          count = mod._h2_shell(
            R, state.bonding, state.square,
            SHELL_GRID, state.iso, npoints, xyzPtr, auxPtr,
          );
        } else {
          count = mod._h2_cloud(
            R, state.bonding, state.square,
            npoints, (Math.random() * 1e9) | 0, xyzPtr, auxPtr,
          );
        }
      } else if (state.method === "hf" && typeof mod._hf_atom_cloud === "function") {
        state.mo = hfClampMo(state.mo);
        if (state.vis === "shell") {
          count = mod._hf_atom_shell(
            state.Z, state.mo, state.square,
            SHELL_GRID, state.iso, npoints, xyzPtr, auxPtr,
          );
        } else {
          count = mod._hf_atom_cloud(
            state.Z, state.mo, state.square,
            npoints, (Math.random() * 1e9) | 0, xyzPtr, auxPtr,
          );
        }
      } else if (state.vis === "shell") {
        count = mod._hydro_shell(
          state.n, state.l, state.m, state.real, state.square, state.Z,
          SHELL_GRID, state.iso, npoints, xyzPtr, auxPtr,
        );
      } else {
        count = mod._hydro_cloud(
          state.n, state.l, state.m, state.real, state.square, state.Z,
          npoints, (Math.random() * 1e9) | 0, xyzPtr, auxPtr,
        );
      }
      const xyz = new Float32Array(count * 3);
      const aux = new Float32Array(count);
      if (count > 0) {
        xyz.set(heapF32(xyzPtr, count * 3));
        aux.set(heapF32(auxPtr, count));
      }
      cloud = { xyz, aux, count, complex: state.mode !== "h2" && state.mode !== "molecule" && !state.real, nuclei };
      if (renderer) renderer.upload(cloud);
    } finally {
      mod._free(xyzPtr);
      mod._free(auxPtr);
      sampling = false;
      lastSampleAt = performance.now();
    }
    setStatus(count ? `${prettyName()} · ${count.toLocaleString()} pts` : "no points");
    if (new URLSearchParams(location.search).has("probe")) {
      const probe = $("probe") || Object.assign(document.createElement("pre"), { id: "probe" });
      if (!probe.parentNode) {
        probe.hidden = true;
        document.body.appendChild(probe);
      }
      const R = state.mode === "h2" ? h2R() : 0;
      probe.textContent = JSON.stringify({
        status: $("status").textContent,
        name: prettyName(),
        count,
        mode: state.mode,
        bonding: state.bonding,
        R,
        vis: state.vis,
        nlm: [state.n, state.l, state.m],
        Z: state.Z,
        Z_eff: zeffValue(),
      });
    }
  }

  function drawSliceNucleiList(ctx, w, h, nuclei, extent) {
    if (!nuclei || !nuclei.length || !(extent > 0)) return;
    ctx.save();
    for (const p of nuclei) {
      let u = 0, v = 0, on = true;
      if (state.plane === 0) { u = p[0] / extent; v = p[1] / extent; on = Math.abs(p[2]) < 0.35; }
      else if (state.plane === 1) { u = p[0] / extent; v = p[2] / extent; on = Math.abs(p[1]) < 0.35; }
      else { u = p[1] / extent; v = p[2] / extent; on = Math.abs(p[0]) < 0.35; }
      if (!on) continue;
      const x = (u * 0.5 + 0.5) * w;
      const y = (0.5 - v * 0.5) * h;
      ctx.beginPath();
      ctx.arc(x, y, 4.5, 0, Math.PI * 2);
      ctx.fillStyle = "#e6d39a";
      ctx.fill();
      ctx.lineWidth = 1.2;
      ctx.strokeStyle = "#6a5420";
      ctx.stroke();
    }
    ctx.restore();
  }

  function drawSliceNuclei(ctx, w, h, R, extent) {
    const half = 0.5 * R;
    const dots = [];
    if (state.plane === 0) {
      dots.push([0, 0], [0, 0]);
    } else {
      // xz or yz: internuclear axis is vertical (z = v)
      dots.push([0, -half / extent], [0, half / extent]);
    }
    ctx.save();
    for (const [u, v] of dots) {
      const x = (u * 0.5 + 0.5) * w;
      const y = (0.5 - v * 0.5) * h;
      ctx.beginPath();
      ctx.arc(x, y, 4.5, 0, Math.PI * 2);
      ctx.fillStyle = "#e6d39a";
      ctx.fill();
      ctx.lineWidth = 1.2;
      ctx.strokeStyle = "#6a5420";
      ctx.stroke();
    }
    if (state.plane !== 0) {
      const yA = (0.5 - (-half / extent) * 0.5) * h;
      const yB = (0.5 - (half / extent) * 0.5) * h;
      ctx.beginPath();
      ctx.moveTo(w / 2, yA);
      ctx.lineTo(w / 2, yB);
      ctx.strokeStyle = "rgba(196,163,90,0.55)";
      ctx.lineWidth = 1;
      ctx.stroke();
    }
    ctx.restore();
  }

  function drawSlice() {
    if (!mod) return;
    const canvas = $("slice");
    const w = canvas.width;
    const h = canvas.height;
    const ptr = mod._malloc(w * h * 4);
    try {
      if (state.mode === "molecule" && typeof mod._hf_mol_slice === "function") {
        state.mo = molClampMo(state.mo);
        mod._hf_mol_slice(
          molIdx(), state.mo, state.square,
          state.plane, w, h, ptr,
        );
      } else if (state.mode === "h2") {
        const R = h2R();
        const extent = h2ViewRmax();
        if (state.method === "hf" && typeof mod._hf_h2_slice === "function") {
          mod._hf_h2_slice(
            R, state.bonding ? 0 : 1, state.square,
            state.plane, w, h, extent, ptr,
          );
        } else {
          mod._h2_slice(
            R, state.bonding, state.square,
            state.plane, w, h, extent, ptr,
          );
        }
      } else if (state.method === "hf" && typeof mod._hf_atom_slice === "function") {
        state.mo = hfClampMo(state.mo);
        mod._hf_atom_slice(
          state.Z, state.mo, state.square,
          state.plane, w, h, ptr,
        );
      } else {
        mod._hydro_slice(
          state.n, state.l, state.m, state.real, state.square, state.Z,
          state.plane, w, h, ptr,
        );
      }
      const data = heapF32(ptr, w * h);
      const absmax = Math.max(mod._hydro_last_absmax(), 1e-12);
      const ctx = canvas.getContext("2d");
      const img = ctx.createImageData(w, h);
      const px = img.data;
      const real = state.mode === "h2" || state.mode === "molecule" || !!state.real;
      for (let i = 0; i < w * h; i++) {
        const v = data[i] / absmax;
        const a = Math.min(1, Math.abs(v));
        let r, g, b;
        if (real) {
          if (v >= 0) {
            r = 210 + 40 * a;
            g = 90 + 40 * a;
            b = 60 * (1 - a);
          } else {
            r = 40 * (1 - a);
            g = 90 + 50 * a;
            b = 150 + 70 * a;
          }
        } else {
          const t = a;
          r = 20 + 200 * t;
          g = 18 + 140 * t * t;
          b = 30 + 40 * (1 - t);
        }
        const k = i * 4;
        px[k] = r;
        px[k + 1] = g;
        px[k + 2] = b;
        px[k + 3] = 255;
      }
      ctx.putImageData(img, 0, 0);
      ctx.strokeStyle = "rgba(231,226,214,0.28)";
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(w / 2, 0); ctx.lineTo(w / 2, h);
      ctx.moveTo(0, h / 2); ctx.lineTo(w, h / 2);
      ctx.stroke();
      if (state.mode === "h2") {
        drawSliceNuclei(ctx, w, h, h2R(), h2ViewRmax());
      } else if (state.mode === "molecule") {
        const rmax = (mod && typeof mod._hf_mol_rmax === "function")
          ? mod._hf_mol_rmax(molIdx(), state.mo)
          : state.rmax;
        drawSliceNucleiList(ctx, w, h, molNuclei(), rmax);
      }
      ctx.fillStyle = "#c4a35a";
      ctx.font = "12px ui-monospace, monospace";
      const axes = state.plane === 0 ? ["x", "y"] : state.plane === 1 ? ["x", "z"] : ["y", "z"];
      ctx.fillText(axes[0], w - 18, h / 2 - 6);
      ctx.fillText(axes[1], w / 2 + 6, 14);
    } finally {
      mod._free(ptr);
    }
    const planeName = ["xy (z=0)", "xz (y=0)", "yz (x=0)"][state.plane];
    if (state.mode === "molecule") {
      $("slice-cap").textContent =
        `${state.square ? "|ψ|²" : "|ψ|"} slice through ${planeName}` +
        ` · ${currentMol().formula} HF/STO-3G MO ${state.mo}. ${HONESTY_MOL} ` +
        "Gold dots: nuclei. Copper = ψ > 0, steel = ψ < 0.";
    } else if (state.mode === "h2") {
      $("slice-cap").textContent =
        `${state.square ? "|ψ_MO|²" : "|ψ_MO|"} slice through ${planeName}. ` +
        "Gold dots: nuclei. Copper = ψ > 0, steel = ψ < 0. " +
        (state.method === "hf" ? `${HONESTY_H2_HF}.` : "LCAO, not exact H₂.");
    } else if (state.method === "hf") {
      $("slice-cap").textContent =
        `${state.square ? "|ψ|²" : "|ψ|"} slice through ${planeName}` +
        ` · ${currentElement().symbol} HF/STO-3G MO ${state.mo}. ${HONESTY_HF} ` +
        "Copper = ψ > 0, steel = ψ < 0.";
    } else {
      $("slice-cap").textContent =
        `${state.square ? "|ψ|²" : "|ψ|"} slice through ${planeName}` +
        ` · ${currentElement().symbol} Z=${state.Z} Z_eff=${zeffValue().toFixed(2)}. ` +
        (state.Z > 1 ? `${HONESTY}. ` : "Exact H-atom. ") +
        (state.real ? "Copper = ψ > 0, steel = ψ < 0." : "Brightness ∝ density (axisymmetric for complex m).");
    }
  }

  function refresh() {
    if (!mod || sampling) return;
    updateFacts();
    sampleCloud();
    drawSlice();
    dirty = false;
  }

  /* ---------- WebGL / canvas 2D renderer ---------- */

  function createRenderer(canvas) {
    const gl = canvas.getContext("webgl", { antialias: false, alpha: false, premultipliedAlpha: false });
    if (gl) return createGLRenderer(canvas, gl);
    return createCanvasRenderer(canvas);
  }

  function resizeCanvas(canvas) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const w = Math.max(1, canvas.clientWidth);
    const h = Math.max(1, canvas.clientHeight);
    const pw = Math.round(w * dpr);
    const ph = Math.round(h * dpr);
    if (canvas.width !== pw || canvas.height !== ph) {
      canvas.width = pw;
      canvas.height = ph;
    }
    return { w: pw, h: ph, aspect: pw / ph };
  }

  function mul4(a, b) {
    const o = new Float32Array(16);
    for (let c = 0; c < 4; c++) {
      for (let r = 0; r < 4; r++) {
        o[c * 4 + r] =
          a[0 * 4 + r] * b[c * 4 + 0] +
          a[1 * 4 + r] * b[c * 4 + 1] +
          a[2 * 4 + r] * b[c * 4 + 2] +
          a[3 * 4 + r] * b[c * 4 + 3];
      }
    }
    return o;
  }

  function perspective(fovy, aspect, near, far) {
    const f = 1 / Math.tan(fovy / 2);
    const m = new Float32Array(16);
    m[0] = f / aspect;
    m[5] = f;
    m[10] = (far + near) / (near - far);
    m[11] = -1;
    m[14] = (2 * far * near) / (near - far);
    return m;
  }

  function lookAt(eye, target, up) {
    // Column-major view matrix (WebGL): col0=right, col1=up, col2=back (eye-target).
    let z0 = eye[0] - target[0];
    let z1 = eye[1] - target[1];
    let z2 = eye[2] - target[2];
    let zl = Math.hypot(z0, z1, z2) || 1;
    z0 /= zl; z1 /= zl; z2 /= zl;
    let x0 = up[1] * z2 - up[2] * z1;
    let x1 = up[2] * z0 - up[0] * z2;
    let x2 = up[0] * z1 - up[1] * z0;
    let xl = Math.hypot(x0, x1, x2) || 1;
    x0 /= xl; x1 /= xl; x2 /= xl;
    const y0 = z1 * x2 - z2 * x1;
    const y1 = z2 * x0 - z0 * x2;
    const y2 = z0 * x1 - z1 * x0;
    const m = new Float32Array(16);
    m[0] = x0; m[1] = x1; m[2] = x2; m[3] = 0;
    m[4] = y0; m[5] = y1; m[6] = y2; m[7] = 0;
    m[8] = z0; m[9] = z1; m[10] = z2; m[11] = 0;
    m[12] = -(x0 * eye[0] + x1 * eye[1] + x2 * eye[2]);
    m[13] = -(y0 * eye[0] + y1 * eye[1] + y2 * eye[2]);
    m[14] = -(z0 * eye[0] + z1 * eye[1] + z2 * eye[2]);
    m[15] = 1;
    return m;
  }

  function cameraMVP(aspect) {
    const cp = Math.cos(state.pitch), sp = Math.sin(state.pitch);
    const cy = Math.cos(state.yaw), sy = Math.sin(state.yaw);
    const d = state.dist;
    // Nucleus / H₂ midpoint sit at world origin; pan offsets the look target.
    const target = [state.panX, state.panY, 0];
    const eye = [
      target[0] + d * cp * sy,
      target[1] + d * sp,
      target[2] + d * cp * cy,
    ];
    const P = perspective(48 * Math.PI / 180, aspect, 0.05, 40);
    const V = lookAt(eye, target, [0, 1, 0]);
    return mul4(P, V);
  }

  function compile(gl, type, src) {
    const s = gl.createShader(type);
    gl.shaderSource(s, src);
    gl.compileShader(s);
    if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) {
      throw new Error(gl.getShaderInfoLog(s));
    }
    return s;
  }

  function createGLRenderer(canvas, gl) {
    const vs = compile(gl, gl.VERTEX_SHADER, `
      attribute vec3 aPos;
      attribute float aAux;
      uniform mat4 uMVP;
      uniform float uInvR;
      uniform float uPoint;
      varying float vAux;
      void main() {
        vec4 p = uMVP * vec4(aPos * uInvR, 1.0);
        gl_Position = p;
        float att = 4.4 / max(0.40, p.w);
        gl_PointSize = clamp(uPoint * att, 2.0, 22.0);
        vAux = aAux;
      }
    `);
    const fs = compile(gl, gl.FRAGMENT_SHADER, `
      precision mediump float;
      varying float vAux;
      uniform float uMode;
      uniform float uAlpha;
      void main() {
        vec2 c = gl_PointCoord * 2.0 - 1.0;
        float r2 = dot(c, c);
        if (r2 > 1.0) discard;
        float a = uAlpha * (1.0 - r2 * 0.92);
        vec3 col;
        if (uMode < 0.5) {
          col = vAux >= 0.0 ? vec3(1.0, 0.62, 0.28) : vec3(0.38, 0.82, 1.0);
        } else {
          float t = vAux * 0.15915494 + 0.5;
          col = vec3(0.65 + 0.35 * sin(6.2832 * t),
                     0.42 + 0.30 * sin(6.2832 * t + 2.1),
                     0.65 + 0.35 * sin(6.2832 * t + 4.2));
        }
        gl_FragColor = vec4(col * a, a);
      }
    `);
    const prog = gl.createProgram();
    gl.attachShader(prog, vs);
    gl.attachShader(prog, fs);
    gl.linkProgram(prog);
    if (!gl.getProgramParameter(prog, gl.LINK_STATUS)) {
      throw new Error(gl.getProgramInfoLog(prog));
    }

    const vsA = compile(gl, gl.VERTEX_SHADER, `
      attribute vec3 aPos;
      attribute vec3 aCol;
      uniform mat4 uMVP;
      varying vec3 vCol;
      void main() {
        gl_Position = uMVP * vec4(aPos, 1.0);
        vCol = aCol;
      }
    `);
    const fsA = compile(gl, gl.FRAGMENT_SHADER, `
      precision mediump float;
      varying vec3 vCol;
      void main() { gl_FragColor = vec4(vCol, 0.7); }
    `);
    const progA = gl.createProgram();
    gl.attachShader(progA, vsA);
    gl.attachShader(progA, fsA);
    gl.linkProgram(progA);

    const vsN = compile(gl, gl.VERTEX_SHADER, `
      attribute vec3 aPos;
      uniform mat4 uMVP;
      uniform float uInvR;
      uniform float uSize;
      void main() {
        vec4 p = uMVP * vec4(aPos * uInvR, 1.0);
        gl_Position = p;
        gl_PointSize = uSize / max(0.45, p.w);
      }
    `);
    const fsN = compile(gl, gl.FRAGMENT_SHADER, `
      precision mediump float;
      void main() {
        vec2 c = gl_PointCoord * 2.0 - 1.0;
        float r2 = dot(c, c);
        if (r2 > 1.0) discard;
        float core = exp(-r2 * 3.2);
        vec3 col = mix(vec3(0.42, 0.30, 0.10), vec3(0.96, 0.88, 0.55), core);
        gl_FragColor = vec4(col, 0.95);
      }
    `);
    const progN = gl.createProgram();
    gl.attachShader(progN, vsN);
    gl.attachShader(progN, fsN);
    gl.linkProgram(progN);

    const axis = new Float32Array([
      0, 0, 0,  0.85, 0.25, 0.2,  0.9, 0, 0,  0.85, 0.25, 0.2,
      0, 0, 0,  0.3, 0.75, 0.35, 0, 0.9, 0,  0.3, 0.75, 0.35,
      0, 0, 0,  0.3, 0.5, 0.85,  0, 0, 0.9, 0.3, 0.5, 0.85,
    ]);
    const axisBuf = gl.createBuffer();
    gl.bindBuffer(gl.ARRAY_BUFFER, axisBuf);
    gl.bufferData(gl.ARRAY_BUFFER, axis, gl.STATIC_DRAW);

    const bufPos = gl.createBuffer();
    const bufAux = gl.createBuffer();
    const bufNuc = gl.createBuffer();
    const bufBond = gl.createBuffer();
    let count = 0;
    let complex = false;
    let nNuc = 0;
    let nBondVerts = 0;

    const locPos = gl.getAttribLocation(prog, "aPos");
    const locAux = gl.getAttribLocation(prog, "aAux");
    const locAPos = gl.getAttribLocation(progA, "aPos");
    const locACol = gl.getAttribLocation(progA, "aCol");
    const locNPos = gl.getAttribLocation(progN, "aPos");

    return {
      kind: "webgl",
      upload(c) {
        count = c.count;
        complex = c.complex;
        gl.bindBuffer(gl.ARRAY_BUFFER, bufPos);
        gl.bufferData(gl.ARRAY_BUFFER, c.xyz, gl.DYNAMIC_DRAW);
        gl.bindBuffer(gl.ARRAY_BUFFER, bufAux);
        gl.bufferData(gl.ARRAY_BUFFER, c.aux, gl.DYNAMIC_DRAW);
        if (c.nuclei && c.nuclei.length >= 1) {
          nNuc = c.nuclei.length;
          const pos = new Float32Array(nNuc * 3);
          const gold = [0.82, 0.68, 0.32];
          for (let i = 0; i < nNuc; i++) {
            pos[i * 3] = c.nuclei[i][0];
            pos[i * 3 + 1] = c.nuclei[i][1];
            pos[i * 3 + 2] = c.nuclei[i][2];
          }
          const invR = 1 / Math.max(state.rmax, 1e-3);
          const pairs = [];
          for (let i = 0; i < nNuc; i++) {
            for (let j = i + 1; j < nNuc; j++) {
              const a = c.nuclei[i], b = c.nuclei[j];
              const dx = a[0] - b[0], dy = a[1] - b[1], dz = a[2] - b[2];
              const d = Math.hypot(dx, dy, dz);
              if (d > 0.4 && d < 2.7) pairs.push([a, b]);
            }
          }
          nBondVerts = pairs.length * 2;
          const bond = new Float32Array(Math.max(1, pairs.length) * 12);
          pairs.forEach((pair, k) => {
            const a = pair[0], b = pair[1];
            const o = k * 12;
            bond[o] = a[0] * invR; bond[o + 1] = a[1] * invR; bond[o + 2] = a[2] * invR;
            bond[o + 3] = gold[0]; bond[o + 4] = gold[1]; bond[o + 5] = gold[2];
            bond[o + 6] = b[0] * invR; bond[o + 7] = b[1] * invR; bond[o + 8] = b[2] * invR;
            bond[o + 9] = gold[0]; bond[o + 10] = gold[1]; bond[o + 11] = gold[2];
          });
          gl.bindBuffer(gl.ARRAY_BUFFER, bufNuc);
          gl.bufferData(gl.ARRAY_BUFFER, pos, gl.DYNAMIC_DRAW);
          gl.bindBuffer(gl.ARRAY_BUFFER, bufBond);
          gl.bufferData(gl.ARRAY_BUFFER, bond, gl.DYNAMIC_DRAW);
        } else {
          nNuc = 0;
          nBondVerts = 0;
        }
      },
      draw() {
        const { w, h, aspect } = resizeCanvas(canvas);
        gl.viewport(0, 0, w, h);
        gl.clearColor(0.031, 0.035, 0.047, 1);
        gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
        gl.disable(gl.DEPTH_TEST);
        gl.enable(gl.BLEND);
        gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);

        const mvp = cameraMVP(aspect);

        gl.useProgram(progA);
        gl.uniformMatrix4fv(gl.getUniformLocation(progA, "uMVP"), false, mvp);
        gl.bindBuffer(gl.ARRAY_BUFFER, axisBuf);
        gl.enableVertexAttribArray(locAPos);
        gl.vertexAttribPointer(locAPos, 3, gl.FLOAT, false, 24, 0);
        gl.enableVertexAttribArray(locACol);
        gl.vertexAttribPointer(locACol, 3, gl.FLOAT, false, 24, 12);
        gl.drawArrays(gl.LINES, 0, 6);

        if (count > 0) {
          gl.useProgram(prog);
          gl.uniformMatrix4fv(gl.getUniformLocation(prog, "uMVP"), false, mvp);
          gl.uniform1f(gl.getUniformLocation(prog, "uInvR"), 1 / Math.max(state.rmax, 1e-3));
          gl.uniform1f(gl.getUniformLocation(prog, "uPoint"), state.vis === "shell" ? 5.5 : 3.2);
          gl.uniform1f(gl.getUniformLocation(prog, "uMode"), complex ? 1 : 0);
          gl.uniform1f(gl.getUniformLocation(prog, "uAlpha"), state.vis === "shell" ? 0.78 : 0.30);
          gl.bindBuffer(gl.ARRAY_BUFFER, bufPos);
          gl.enableVertexAttribArray(locPos);
          gl.vertexAttribPointer(locPos, 3, gl.FLOAT, false, 0, 0);
          gl.bindBuffer(gl.ARRAY_BUFFER, bufAux);
          gl.enableVertexAttribArray(locAux);
          gl.vertexAttribPointer(locAux, 1, gl.FLOAT, false, 0, 0);
          gl.drawArrays(gl.POINTS, 0, count);
        }

        if (nNuc >= 1) {
          gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
          if (nBondVerts >= 2) {
            gl.useProgram(progA);
            gl.uniformMatrix4fv(gl.getUniformLocation(progA, "uMVP"), false, mvp);
            gl.bindBuffer(gl.ARRAY_BUFFER, bufBond);
            gl.enableVertexAttribArray(locAPos);
            gl.vertexAttribPointer(locAPos, 3, gl.FLOAT, false, 24, 0);
            gl.enableVertexAttribArray(locACol);
            gl.vertexAttribPointer(locACol, 3, gl.FLOAT, false, 24, 12);
            gl.drawArrays(gl.LINES, 0, nBondVerts);
          }

          gl.useProgram(progN);
          gl.uniformMatrix4fv(gl.getUniformLocation(progN, "uMVP"), false, mvp);
          gl.uniform1f(gl.getUniformLocation(progN, "uInvR"), 1 / Math.max(state.rmax, 1e-3));
          gl.uniform1f(gl.getUniformLocation(progN, "uSize"), 16.0);
          gl.bindBuffer(gl.ARRAY_BUFFER, bufNuc);
          gl.enableVertexAttribArray(locNPos);
          gl.vertexAttribPointer(locNPos, 3, gl.FLOAT, false, 0, 0);
          gl.drawArrays(gl.POINTS, 0, nNuc);
          gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
        }
      },
    };
  }

  function createCanvasRenderer(canvas) {
    const ctx = canvas.getContext("2d");
    let local = cloud;
    return {
      kind: "canvas2d",
      upload(c) { local = c; },
      draw() {
        const { w, h, aspect } = resizeCanvas(canvas);
        ctx.setTransform(1, 0, 0, 1, 0, 0);
        ctx.fillStyle = "#08090c";
        ctx.fillRect(0, 0, w, h);
        const mvp = cameraMVP(aspect);
        const invR = 1 / Math.max(state.rmax, 1e-3);
        const xyz = local.xyz;
        const aux = local.aux;
        const n = local.count;
        ctx.globalCompositeOperation = "lighter";
        const step = Math.max(1, Math.floor(n / 25000));
        const shell = state.vis === "shell";
        const pt = shell ? 3.4 : 2.6;
        for (let i = 0; i < n; i += step) {
          const x = xyz[i * 3] * invR;
          const y = xyz[i * 3 + 1] * invR;
          const z = xyz[i * 3 + 2] * invR;
          const clipx = mvp[0] * x + mvp[4] * y + mvp[8] * z + mvp[12];
          const clipy = mvp[1] * x + mvp[5] * y + mvp[9] * z + mvp[13];
          const clipw = mvp[3] * x + mvp[7] * y + mvp[11] * z + mvp[15];
          if (clipw <= 0.05) continue;
          const sx = (clipx / clipw * 0.5 + 0.5) * w;
          const sy = (1 - (clipy / clipw * 0.5 + 0.5)) * h;
          const s = local.complex || aux[i] >= 0;
          ctx.fillStyle = local.complex
            ? (shell ? "rgba(230,190,110,0.40)" : "rgba(210,120,80,0.22)")
            : (s
              ? (shell ? "rgba(255,150,70,0.70)" : "rgba(255,148,70,0.52)")
              : (shell ? "rgba(80,180,230,0.38)" : "rgba(80,160,210,0.22)"));
          ctx.fillRect(sx, sy, pt, pt);
        }
        ctx.globalCompositeOperation = "source-over";
        if (local.nuclei) {
          for (const p of local.nuclei) {
            const x = p[0] * invR, y = p[1] * invR, z = p[2] * invR;
            const clipx = mvp[0] * x + mvp[4] * y + mvp[8] * z + mvp[12];
            const clipy = mvp[1] * x + mvp[5] * y + mvp[9] * z + mvp[13];
            const clipw = mvp[3] * x + mvp[7] * y + mvp[11] * z + mvp[15];
            if (clipw <= 0.05) continue;
            const sx = (clipx / clipw * 0.5 + 0.5) * w;
            const sy = (1 - (clipy / clipw * 0.5 + 0.5)) * h;
            ctx.fillStyle = "#e6d39a";
            ctx.beginPath();
            ctx.arc(sx, sy, 4, 0, Math.PI * 2);
            ctx.fill();
          }
        }
      },
    };
  }

  function clamp(v, lo, hi) {
    return Math.max(lo, Math.min(hi, v));
  }

  function invertSmoothstep(s) {
    s = clamp(s, 0, 1);
    let lo = 0, hi = 1;
    for (let i = 0; i < 40; i++) {
      const mid = 0.5 * (lo + hi);
      const sm = mid * mid * (3 - 2 * mid);
      if (sm < s) lo = mid;
      else hi = mid;
    }
    return 0.5 * (lo + hi);
  }

  function h2tFromR(R) {
    const s = (Number(R) - H2_R_FAR) / (H2_R_EQ - H2_R_FAR);
    return invertSmoothstep(s);
  }

  function flag01(v) {
    if (v === true || v === 1 || v === "1" || v === "true") return 1;
    return 0;
  }

  let lastDriveRev = 0;
  let driveOn = false;
  let driveBusy = false;

  function setDriveChip(on) {
    const el = $("api-drive");
    if (!el) return;
    driveOn = !!on;
    el.textContent = driveOn ? "API drive: on" : "API drive: off";
    el.classList.toggle("on", driveOn);
    el.hidden = false;
  }

  function applyDriveState(d) {
    if (!d || typeof d !== "object") return;
    if (d.molecule != null && String(d.molecule).length) {
      const raw = String(d.molecule).trim().toLowerCase();
      const hit = MOLECULES.find((m) => m.id === raw || m.formula.toLowerCase() === raw);
      if (hit) state.molecule = hit.id;
    }
    if (d.mode === "atom" || d.mode === "h2" || d.mode === "molecule") {
      setMode(d.mode, { resetCam: false });
    } else if (d.molecule != null && String(d.molecule).length) {
      setMode("molecule", { resetCam: false });
    }
    if (d.method === "hf" || d.method === "zeff") {
      setMethod(d.method, { resetCam: false });
    }
    if (d.basis != null && String(d.basis).length) {
      state.basis = "sto-3g";
    }
    if (d.element != null && String(d.element).length) {
      const raw = String(d.element).trim();
      const hit = ELEMENTS.find(
        (e) => e.symbol.toLowerCase() === raw.toLowerCase()
          || e.name.toLowerCase() === raw.toLowerCase()
          || String(e.Z) === raw,
      );
      if (hit) state.Z = hit.Z;
    }
    if (d.Z != null) {
      const Z = Number(d.Z) | 0;
      if (Z >= 1 && Z <= 8) state.Z = Z;
    }
    if (state.mode === "h2") state.Z = 1;
    if (state.mode === "molecule") state.method = "hf";
    if (d.mo != null) {
      state.mo = state.mode === "molecule"
        ? molClampMo(Number(d.mo) | 0)
        : hfClampMo(Number(d.mo) | 0);
    }
    if (d.n != null) state.n = clamp(Number(d.n) | 0, 1, 3);
    if (d.l != null) state.l = Number(d.l) | 0;
    if (d.m != null) state.m = Number(d.m) | 0;
    if (state.l < 0) state.l = 0;
    if (state.l >= state.n) state.l = state.n - 1;
    if (state.m < -state.l) state.m = -state.l;
    if (state.m > state.l) state.m = state.l;
    if (d.real != null) state.real = flag01(d.real);
    if (d.bonding != null) state.bonding = flag01(d.bonding);
    if (d.R != null && Number.isFinite(Number(d.R))) {
      state.h2t = h2tFromR(Number(d.R));
      state.playing = false;
    } else if (d.h2t != null && Number.isFinite(Number(d.h2t))) {
      state.h2t = clamp(Number(d.h2t), 0, 1);
      state.playing = false;
    }
    if (d.vis === "cloud" || d.vis === "shell") state.vis = d.vis;
    if (d.square != null) state.square = flag01(d.square);
    if (d.npoints != null) {
      const np = Number(d.npoints);
      if (Number.isFinite(np) && np >= 1) {
        state.npoints = Math.round(clamp(np, 1000, 120000));
      }
    }
    if (d.iso != null) {
      let iso = Number(d.iso);
      if (Number.isFinite(iso)) {
        if (iso > 1 && iso <= 100) iso *= 0.01;
        state.iso = clamp(iso, 0.02, 0.25);
      }
    }

    const realEl = $("real-mode");
    if (realEl) realEl.checked = !!state.real;
    syncNlmSelects();
    markNamed();
    markElement();
    renderMoGrid();
    renderMolGrid();
    renderMolMoGrid();
    document.querySelectorAll("#h2-mo-seg button").forEach((b) => {
      b.classList.toggle("on", Number(b.dataset.bonding) === state.bonding);
    });
    document.querySelectorAll("#square-seg button").forEach((b) => {
      b.classList.toggle("on", Number(b.dataset.square) === state.square);
    });
    document.querySelectorAll("#vis-seg button").forEach((b) => {
      b.classList.toggle("on", b.dataset.vis === state.vis);
    });
    const np = $("npoints");
    if (np) {
      np.value = String(state.npoints);
      const lab = $("npoints-val");
      if (lab) lab.textContent = String(state.npoints);
    }
    const isoEl = $("iso");
    if (isoEl) {
      isoEl.value = String(Math.round(state.iso * 100));
      const lab = $("iso-val");
      if (lab) lab.textContent = state.iso.toFixed(2);
    }
    syncVisControls();
    const picker = document.querySelector(".picker");
    if (picker) {
      const mark = () => picker.classList.toggle("overflowing", picker.scrollHeight > picker.clientHeight + 8);
      mark();
      picker.addEventListener("scroll", mark, { passive: true });
      window.addEventListener("resize", mark);
    }
    syncModeCopy();
    syncH2Readout();
    if (d.reset_camera) resetCamera();
    dirty = true;
  }

  function ackDrive(rev) {
    const body = JSON.stringify({ rev });
    const post = fetch(`${API_ORIGIN}/v0/ui/ack`, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body,
      cache: "no-store",
      mode: "cors",
      credentials: "omit",
    });
    post.catch(() => {
      fetch(`${API_ORIGIN}/v0/ui/ack?rev=${encodeURIComponent(rev)}`, {
        cache: "no-store",
        mode: "cors",
        credentials: "omit",
      }).catch(() => {});
    });
  }

  async function pollUiDrive() {
    if (driveBusy) return;
    driveBusy = true;
    const ac = new AbortController();
    const timer = setTimeout(() => ac.abort(), 400);
    try {
      const res = await fetch(`${API_ORIGIN}/v0/ui/state`, {
        cache: "no-store",
        mode: "cors",
        credentials: "omit",
        signal: ac.signal,
      });
      if (!res.ok) throw new Error("drive");
      const data = await res.json();
      setDriveChip(true);
      const rev = Number(data.rev);
      if (!Number.isFinite(rev)) return;
      if (rev < lastDriveRev) lastDriveRev = rev;
      if (rev > lastDriveRev) {
        applyDriveState(data.desired || data);
        lastDriveRev = rev;
        ackDrive(rev);
      }
    } catch {
      setDriveChip(false);
    } finally {
      clearTimeout(timer);
      driveBusy = false;
    }
  }

  function startUiDrive() {
    pollUiDrive();
    setInterval(pollUiDrive, API_POLL_MS);
  }

  function bindControls() {
    document.querySelectorAll("#mode-seg button").forEach((b) => {
      b.addEventListener("click", () => setMode(b.dataset.mode));
    });
    document.querySelectorAll("#method-seg button").forEach((b) => {
      b.addEventListener("click", () => setMethod(b.dataset.method));
    });
    document.querySelectorAll("#h2-mo-seg button").forEach((b) => {
      b.addEventListener("click", () => {
        state.bonding = Number(b.dataset.bonding);
        document.querySelectorAll("#h2-mo-seg button").forEach((x) => x.classList.toggle("on", x === b));
        syncModeCopy();
        resetCamera();
        dirty = true;
      });
    });
    $("h2-play").addEventListener("click", () => {
      if (state.mode !== "h2") setMode("h2");
      if (state.playing) {
        state.playing = false;
      } else {
        if (state.h2t >= 0.999) state.h2t = 0;
        state.playing = true;
        lastFrameAt = 0;
      }
      syncH2Readout();
    });
    $("h2-reset").addEventListener("click", () => {
      state.playing = false;
      state.h2t = 0;
      syncH2Readout();
      dirty = true;
    });
    $("h2-t").addEventListener("input", (e) => {
      state.playing = false;
      state.h2t = Number(e.target.value) / 1000;
      syncH2Readout();
      updateFacts();
    });
    $("h2-t").addEventListener("change", () => { dirty = true; });
    $("h2-speed").addEventListener("input", (e) => {
      state.speed = Number(e.target.value) / 100;
      $("h2-speed-val").textContent = `${state.speed.toFixed(2)}×`;
    });

    $("sel-n").addEventListener("change", (e) => {
      state.n = Number(e.target.value);
      if (state.l >= state.n) state.l = state.n - 1;
      syncNlmSelects();
      markNamed();
      resetCamera();
      dirty = true;
    });
    $("sel-l").addEventListener("change", (e) => {
      state.l = Number(e.target.value);
      syncNlmSelects();
      markNamed();
      resetCamera();
      dirty = true;
    });
    $("sel-m").addEventListener("change", (e) => {
      state.m = Number(e.target.value);
      markNamed();
      resetCamera();
      dirty = true;
    });
    $("real-mode").addEventListener("change", (e) => {
      state.real = e.target.checked ? 1 : 0;
      markNamed();
      resetCamera();
      dirty = true;
    });
    document.querySelectorAll("#square-seg button").forEach((b) => {
      b.addEventListener("click", () => {
        state.square = Number(b.dataset.square);
        document.querySelectorAll("#square-seg button").forEach((x) => x.classList.toggle("on", x === b));
        dirty = true;
      });
    });
    document.querySelectorAll("#vis-seg button").forEach((b) => {
      b.addEventListener("click", () => {
        state.vis = b.dataset.vis;
        document.querySelectorAll("#vis-seg button").forEach((x) => x.classList.toggle("on", x === b));
        syncVisControls();
        dirty = true;
      });
    });
    document.querySelectorAll("#plane-seg button").forEach((b) => {
      b.addEventListener("click", () => {
        state.plane = Number(b.dataset.plane);
        document.querySelectorAll("#plane-seg button").forEach((x) => x.classList.toggle("on", x === b));
        if (mod) drawSlice();
      });
    });
    $("npoints").addEventListener("input", (e) => {
      state.npoints = Number(e.target.value);
      $("npoints-val").textContent = String(state.npoints);
    });
    $("npoints").addEventListener("change", () => { dirty = true; });
    $("iso").addEventListener("input", (e) => {
      state.iso = Number(e.target.value) / 100;
      $("iso-val").textContent = state.iso.toFixed(2);
    });
    $("iso").addEventListener("change", () => { if (state.vis === "shell") dirty = true; });
    $("reset-cam").addEventListener("click", () => {
      resetCamera();
    });

    const canvas = $("gl");
    let dragging = false;
    let lastX = 0, lastY = 0;
    let shifted = false;
    canvas.addEventListener("pointerdown", (e) => {
      dragging = true;
      shifted = e.shiftKey;
      lastX = e.clientX;
      lastY = e.clientY;
      canvas.setPointerCapture(e.pointerId);
    });
    canvas.addEventListener("pointermove", (e) => {
      if (!dragging) return;
      const dx = e.clientX - lastX;
      const dy = e.clientY - lastY;
      lastX = e.clientX;
      lastY = e.clientY;
      if (shifted || e.shiftKey) {
        state.panX -= dx * 0.003 * state.dist;
        state.panY += dy * 0.003 * state.dist;
      } else {
        state.yaw += dx * 0.008;
        state.pitch += dy * 0.008;
        state.pitch = Math.max(-1.2, Math.min(1.2, state.pitch));
      }
    });
    canvas.addEventListener("pointerup", () => { dragging = false; });
    canvas.addEventListener("pointercancel", () => { dragging = false; });
    canvas.addEventListener("wheel", (e) => {
      e.preventDefault();
      state.dist *= Math.exp(e.deltaY * 0.0015);
      state.dist = Math.max(1.1, Math.min(8, state.dist));
    }, { passive: false });

    let pinch = null;
    canvas.addEventListener("touchstart", (e) => {
      if (e.touches.length === 2) {
        const a = e.touches[0], b = e.touches[1];
        pinch = Math.hypot(a.clientX - b.clientX, a.clientY - b.clientY);
      }
    }, { passive: true });
    canvas.addEventListener("touchmove", (e) => {
      if (e.touches.length === 2 && pinch) {
        const a = e.touches[0], b = e.touches[1];
        const d = Math.hypot(a.clientX - b.clientX, a.clientY - b.clientY);
        state.dist *= pinch / d;
        state.dist = Math.max(1.1, Math.min(8, state.dist));
        pinch = d;
      }
    }, { passive: true });
  }

  function loop(now) {
    if (state.mode === "h2" && state.playing) {
      const dt = lastFrameAt ? Math.min(64, now - lastFrameAt) : 16;
      state.h2t += (dt / H2_DURATION_MS) * state.speed;
      if (state.h2t >= 1) {
        state.h2t = 1;
        state.playing = false;
      }
      syncH2Readout();
      updateFacts();
      if (!sampling && now - lastSampleAt > 70) dirty = true;
    }
    lastFrameAt = now;
    if (dirty && mod && !sampling) refresh();
    if (renderer) renderer.draw();
    requestAnimationFrame(loop);
  }

  async function main() {
    renderElementGrid();
    renderOrbitalGrid();
    renderMoGrid();
    renderMolGrid();
    syncNlmSelects();
    bindControls();
    syncVisControls();
    setMethod("hf", { resetCam: false });
    syncModeCopy();
    resetCamera();
    startUiDrive();
    renderer = createRenderer($("gl"));
    if (typeof HydrogenModule !== "function") {
      setStatus("hydrogen.js missing — run make");
      return;
    }
    try {
      mod = await HydrogenModule({
        locateFile: (path) => `${path}?v=${ASSET_VER}`,
      });
    } catch (err) {
      setStatus("WASM failed: " + err);
      throw err;
    }
    setStatus("WASM ready");
    renderMoGrid();
    if (state.mode === "molecule") renderMolMoGrid();
    dirty = true;
    requestAnimationFrame(loop);
  }

  window.addEventListener("load", main);
})();
