# BUG: plot origin off the view screen

## Symptom
Richard: the origin of the 3D plot is off the view screen — it should be centered.

## Required fix in /workspace/hydrogen-orbitals
1. **Canvas fills the view panel**: Make `#gl` fill all of `.view3d` (position absolute; inset 0; width/height 100%). Ensure `.view3d` stretches to the full grid cell height (`height: 100%`) so clientWidth/clientHeight match the visible stage. Keep HUD / status / Reset view overlaid on top.

2. **Camera targets world origin**: Atom nucleus and H₂ bond midpoint are at (0,0,0). cameraMVP must look at that origin (plus pan). Fix lookAt to standard WebGL column-major form if currently transposed. Default panX=panY=0.

3. **Re-center on changes**: Extract resetCamera() matching Reset view. Call on initial load, Reset view click, and whenever mode (atom/H₂) or orbital (n,l,m,real) or H₂ bonding changes. Keep shift-drag pan and scroll zoom.

4. Do NOT change WASM/C++ unless necessary. No push. Bump display version to 0.2.1 in index.html.

Implement now. Summarize files changed when done.
