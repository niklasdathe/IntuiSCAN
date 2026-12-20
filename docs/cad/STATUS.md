# CAD workstream: status

Tool: SolidCraft CLI 0.68.0 (`solidcraft-cli run/snapshot`), driven from `cad/gen/*.py`.
Parameters: `params/tls1.yaml` (optics, read at every build) + `cad/gen/cad_params.yaml` (mechanics).

## Done
- Generator resumed from the cut-off first agent: it runs end to end (parts, assemblies, interference, STL, renders).
- `build.py` driver, `checks.py` (interference: solid/solid, beam/solid, head/lathe), `stl.py` (31 printable parts +
  `docs/cad/printed-parts.md`), `render.py` (figures in `docs/figures/cad/`).
- Rework for tls1.yaml 0.2.0 (optics workstream): L1 now at Y 149.1 (object at its front focal plane), source aperture at
  -219.5, L2 = pair of D50 f150 PCX (EFL 75), stop and sensor derived from the 4f chain (image plane about Y 448,
  not 350). Rx window moved to its own holder; rx fold moved behind L1 (Y 200); tx fold stays at -115.
- Found and fixed by the interference check: cover end walls cutting the rail/foot, stop focus stop against the L2 cell,
  collimator rib inside the beam, window frames of the P2 head inside the D125 chuck (beam plane moved from Z 36 to 52).

## Open
- See docs/cad/README.md "Unverified / gaps".

## Final state of this resume (tls1.yaml 0.2.0 build)
- All four assemblies build; STEP (5.9 MB), 35 STL (12 MB), `.sc` (7 MB), 18 figures (each under 400 kB).
- Interference: 0 unintended overlaps in P1 (both stage variants), P2 (head against the ModuLathe boxes and chuck) and the mould.
- Not done / next: sweep clearance over the carriage and cross slide travel, narrower window frames, mirror size in the BOM,
  cover screws and cleaning access modelled, SolidCraft 2D drawing sheets (the dimensioned drawings are matplotlib).
