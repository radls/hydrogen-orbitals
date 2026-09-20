/* Hydrogen orbitals v0.1.0 — thin JS + WebGL front end over the WASM module. */
(() => {
  "use strict";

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

  const state = {
    n: 2,
    l: 1,
    m: 0,
    real: 1,
    square: 1,
    vis: "cloud",
    plane: 1,
    npoints: 50000,
    iso: 0.08,
    yaw: 0.55,
    pitch: 0.38,
    dist: 2.7,
    panX: 0,
    panY: 0,
    rmax: 8,
    named: "2pz",
  };

  let mod = null;
  let renderer = null;
  let cloud = { xyz: new Float32Array(0), aux: new Float32Array(0), count: 0, complex: false };
  let dirty = true;
  let sampling = false;

  function $(id) { return document.getElementById(id); }

  function heapF32(ptr, count) {
    const mem = mod.wasmMemory || (mod.HEAPF32 && mod.HEAPF32.buffer ? { buffer: mod.HEAPF32.buffer } : null);
    const buf = mem ? mem.buffer : mod.HEAPF32.buffer;
    return new Float32Array(buf, ptr, count);
  }

  function prettyName() {
    const hit = ORBITALS.find(
      (o) => o.n === state.n && o.l === state.l && o.m === state.m && state.real,
    );
    if (hit && state.real) return hit.name;
    const ell = L_NAME[state.l] || String(state.l);
    if (state.real) return `${state.n}${ell} (m̃=${state.m})`;
    return `${state.n}${ell}, m=${state.m}`;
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

  function energyCopy(n) {
    const Eh = -0.5 / (n * n);
    const eV = Eh * 27.211386245988;
    return {
      hartree: Eh,
      eV,
      html: `E<sub>n</sub> = −½ n<sup>−2</sup> = ${Eh.toFixed(4)} Ha ≈ ${eV.toFixed(2)} eV`,
    };
  }

  function updateFacts() {
    const E = energyCopy(state.n);
    $("hud-name").textContent = prettyName();
    $("hud-en").innerHTML = E.html;
    const rmax = mod ? mod._hydro_rmax(state.n, state.l) : state.rmax;
    state.rmax = rmax;
    $("facts").innerHTML = `
      <dt>n, ℓ, m</dt><dd>${state.n}, ${state.l}, ${state.m}</dd>
      <dt>orbital</dt><dd>${prettyName()}</dd>
      <dt>angular</dt><dd>${state.real ? "real Y (chemistry)" : "complex Y_ℓm"}</dd>
      <dt>shown</dt><dd>${state.square ? "probability density |ψ|²" : "magnitude |ψ|"}</dd>
      <dt>E_n</dt><dd>${E.hartree.toFixed(6)} Ha</dd>
      <dt>E_n</dt><dd>${E.eV.toFixed(3)} eV</dd>
      <dt>⟨r⟩</dt><dd>${(0.5 * (3 * state.n * state.n - state.l * (state.l + 1))).toFixed(2)} a₀</dd>
      <dt>box</dt><dd>±${rmax.toFixed(1)} a₀</dd>
    `;
  }

  function sampleCloud() {
    if (!mod) return;
    sampling = true;
    setStatus("Sampling |ψ|²…");
    const npoints = state.npoints | 0;
    const xyzPtr = mod._malloc(npoints * 3 * 4);
    const auxPtr = mod._malloc(npoints * 4);
    let count = 0;
    try {
      if (state.vis === "shell") {
        count = mod._hydro_shell(
          state.n, state.l, state.m, state.real, state.square,
          48, state.iso, npoints, xyzPtr, auxPtr,
        );
      } else {
        count = mod._hydro_cloud(
          state.n, state.l, state.m, state.real, state.square,
          npoints, (Math.random() * 1e9) | 0, xyzPtr, auxPtr,
        );
      }
      const xyz = new Float32Array(count * 3);
      const aux = new Float32Array(count);
      if (count > 0) {
        xyz.set(heapF32(xyzPtr, count * 3));
        aux.set(heapF32(auxPtr, count));
      }
      cloud = { xyz, aux, count, complex: !state.real };
      if (renderer) renderer.upload(cloud);
    } finally {
      mod._free(xyzPtr);
      mod._free(auxPtr);
      sampling = false;
    }
    setStatus(count ? `${prettyName()} · ${count.toLocaleString()} pts` : "no points");
    const probe = $("probe") || Object.assign(document.createElement("pre"), { id: "probe" });
    if (!probe.parentNode) {
      probe.hidden = true;
      document.body.appendChild(probe);
    }
    probe.textContent = JSON.stringify({
      status: $("status").textContent,
      name: prettyName(),
      count,
      psi100: mod._hydro_psi_re(1, 0, 0, 1, 0, 0, 0),
      E1: mod._hydro_energy(1),
      renderer: renderer && renderer.kind,
      vis: state.vis,
      nlm: [state.n, state.l, state.m],
    });
  }

  function drawSlice() {
    if (!mod) return;
    const canvas = $("slice");
    const w = canvas.width;
    const h = canvas.height;
    const ptr = mod._malloc(w * h * 4);
    try {
      mod._hydro_slice(
        state.n, state.l, state.m, state.real, state.square,
        state.plane, w, h, ptr,
      );
      const data = heapF32(ptr, w * h);
      const absmax = Math.max(mod._hydro_last_absmax(), 1e-12);
      const ctx = canvas.getContext("2d");
      const img = ctx.createImageData(w, h);
      const px = img.data;
      const real = !!state.real;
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
      ctx.fillStyle = "#c4a35a";
      ctx.font = "12px ui-monospace, monospace";
      const axes = state.plane === 0 ? ["x", "y"] : state.plane === 1 ? ["x", "z"] : ["y", "z"];
      ctx.fillText(axes[0], w - 18, h / 2 - 6);
      ctx.fillText(axes[1], w / 2 + 6, 14);
    } finally {
      mod._free(ptr);
    }
    const planeName = ["xy (z=0)", "xz (y=0)", "yz (x=0)"][state.plane];
    $("slice-cap").textContent =
      `${state.square ? "|ψ|²" : "|ψ|"} slice through ${planeName}. ` +
      (state.real ? "Copper = ψ > 0, steel = ψ < 0." : "Brightness ∝ density (axisymmetric for complex m).");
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
    const zx = eye[0] - target[0], zy = eye[1] - target[1], zz = eye[2] - target[2];
    let zl = Math.hypot(zx, zy, zz) || 1;
    const z0 = zx / zl, z1 = zy / zl, z2 = zz / zl;
    let xx = up[1] * z2 - up[2] * z1;
    let xy = up[2] * z0 - up[0] * z2;
    let xz = up[0] * z1 - up[1] * z0;
    let xl = Math.hypot(xx, xy, xz) || 1;
    xx /= xl; xy /= xl; xz /= xl;
    const y0 = z1 * xz - z2 * xy;
    const y1 = z2 * xx - z0 * xz;
    const y2 = z0 * xy - z1 * xx;
    const m = new Float32Array(16);
    m[0] = xx; m[1] = y0; m[2] = z0; m[3] = 0;
    m[4] = xy; m[5] = y1; m[6] = z1; m[7] = 0;
    m[8] = xz; m[9] = y2; m[10] = z2; m[11] = 0;
    m[12] = -(xx * eye[0] + xy * eye[1] + xz * eye[2]);
    m[13] = -(y0 * eye[0] + y1 * eye[1] + y2 * eye[2]);
    m[14] = -(z0 * eye[0] + z1 * eye[1] + z2 * eye[2]);
    m[15] = 1;
    return m;
  }

  function cameraMVP(aspect) {
    const cp = Math.cos(state.pitch), sp = Math.sin(state.pitch);
    const cy = Math.cos(state.yaw), sy = Math.sin(state.yaw);
    const d = state.dist;
    const eye = [d * cp * sy + state.panX, d * sp + state.panY, d * cp * cy];
    const target = [state.panX, state.panY, 0];
    const P = perspective(50 * Math.PI / 180, aspect, 0.05, 40);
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
        float att = 2.2 / max(0.55, p.w);
        gl_PointSize = clamp(uPoint * att, 1.2, 18.0);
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
        float a = uAlpha * (1.0 - r2) * (1.0 - r2);
        vec3 col;
        if (uMode < 0.5) {
          col = vAux >= 0.0 ? vec3(0.84, 0.40, 0.28) : vec3(0.24, 0.50, 0.67);
        } else {
          float t = vAux * 0.15915494 + 0.5;
          col = vec3(0.55 + 0.4 * sin(6.2832 * t),
                     0.35 + 0.25 * sin(6.2832 * t + 2.1),
                     0.55 + 0.4 * sin(6.2832 * t + 4.2));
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
    let count = 0;
    let complex = false;

    const locPos = gl.getAttribLocation(prog, "aPos");
    const locAux = gl.getAttribLocation(prog, "aAux");
    const locAPos = gl.getAttribLocation(progA, "aPos");
    const locACol = gl.getAttribLocation(progA, "aCol");

    return {
      kind: "webgl",
      upload(c) {
        count = c.count;
        complex = c.complex;
        gl.bindBuffer(gl.ARRAY_BUFFER, bufPos);
        gl.bufferData(gl.ARRAY_BUFFER, c.xyz, gl.DYNAMIC_DRAW);
        gl.bindBuffer(gl.ARRAY_BUFFER, bufAux);
        gl.bufferData(gl.ARRAY_BUFFER, c.aux, gl.DYNAMIC_DRAW);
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
          gl.uniform1f(gl.getUniformLocation(prog, "uPoint"), state.vis === "shell" ? 2.6 : 2.1);
          gl.uniform1f(gl.getUniformLocation(prog, "uMode"), complex ? 1 : 0);
          gl.uniform1f(gl.getUniformLocation(prog, "uAlpha"), state.vis === "shell" ? 0.85 : 0.22);
          gl.bindBuffer(gl.ARRAY_BUFFER, bufPos);
          gl.enableVertexAttribArray(locPos);
          gl.vertexAttribPointer(locPos, 3, gl.FLOAT, false, 0, 0);
          gl.bindBuffer(gl.ARRAY_BUFFER, bufAux);
          gl.enableVertexAttribArray(locAux);
          gl.vertexAttribPointer(locAux, 1, gl.FLOAT, false, 0, 0);
          gl.drawArrays(gl.POINTS, 0, count);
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
            ? "rgba(180,140,90,0.12)"
            : (s ? "rgba(210,100,70,0.12)" : "rgba(60,130,170,0.12)");
          ctx.fillRect(sx, sy, 1.5, 1.5);
        }
        ctx.globalCompositeOperation = "source-over";
      },
    };
  }

  function bindControls() {
    $("sel-n").addEventListener("change", (e) => {
      state.n = Number(e.target.value);
      if (state.l >= state.n) state.l = state.n - 1;
      syncNlmSelects();
      markNamed();
      dirty = true;
    });
    $("sel-l").addEventListener("change", (e) => {
      state.l = Number(e.target.value);
      syncNlmSelects();
      markNamed();
      dirty = true;
    });
    $("sel-m").addEventListener("change", (e) => {
      state.m = Number(e.target.value);
      markNamed();
      dirty = true;
    });
    $("real-mode").addEventListener("change", (e) => {
      state.real = e.target.checked ? 1 : 0;
      markNamed();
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
      state.yaw = 0.55;
      state.pitch = 0.38;
      state.dist = 2.7;
      state.panX = 0;
      state.panY = 0;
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

  function loop() {
    if (dirty && mod && !sampling) refresh();
    if (renderer) renderer.draw();
    requestAnimationFrame(loop);
  }

  async function main() {
    renderOrbitalGrid();
    syncNlmSelects();
    bindControls();
    renderer = createRenderer($("gl"));
    if (typeof HydrogenModule !== "function") {
      setStatus("hydrogen.js missing — run make");
      return;
    }
    try {
      mod = await HydrogenModule({
        locateFile: (path) => path,
      });
    } catch (err) {
      setStatus("WASM failed: " + err);
      throw err;
    }
    setStatus("WASM ready");
    dirty = true;
    requestAnimationFrame(loop);
  }

  window.addEventListener("load", main);
})();
